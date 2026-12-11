"""Client of the BASECOL JSON API (``https://basecol.vamdc.eu/api/``).

The API has no documentation and can change without notice. Every failure (network,
HTTP status, invalid JSON, unexpected type of the answer) raises
:class:`~astrolinedata.net.DownloadError` with a message that names the API and the URL.

JSON answers are cached in files (7 days); the rates and level tables are not cached
here, because the ``basecol`` backend stores them with the data.
"""

from __future__ import annotations

import json
import time
from collections.abc import Callable
from pathlib import Path

from ..log import logger
from ..net import TIMEOUT, DownloadError, get_json, get_text, post_json

#: Base URL of the BASECOL API.
API_URL = "https://basecol.vamdc.eu/api/"
#: Maximum age of cached JSON answers [days].
CACHE_MAX_AGE_DAYS = 7


def _error(url: str, reason: object) -> DownloadError:
    """Error for a failed or unexpected API answer."""
    return DownloadError(f"BASECOL API {url}: {reason} (the API may have changed)")


def _reason(exc: DownloadError, url: str) -> str:
    """Reason of a failed request, without the URL that :mod:`~astrolinedata.net` adds."""
    text = str(exc)
    for prefix in (f"cannot fetch JSON from {url}:", f"cannot fetch {url}:"):
        text = text.removeprefix(prefix)
    return text.strip()


def _cached_json(
    url: str, path: Path, expected: type, fetch: Callable[[], object], refresh: bool
) -> object:
    """JSON answer of the API, with a file cache.

    Parameters
    ----------
    url : str
        URL of the request (for messages).
    path : pathlib.Path
        Cache file; its directory is created if necessary.
    expected : type
        Required type of the decoded value (``list`` or ``dict``).
    fetch : callable
        Makes the request and returns the decoded JSON value.
    refresh : bool
        Request the API even if the cache file is recent.

    Returns
    -------
    object
        The decoded value. A stale cache file is used (with a warning) if the request
        fails.

    Raises
    ------
    DownloadError
        If the request fails and no cache file exists, or the answer has the wrong type.
    """
    cached: object = None
    if path.is_file():
        try:
            cached = json.loads(path.read_text(encoding="utf-8"))
        except ValueError:
            cached = None
        if not isinstance(cached, expected):
            cached = None
    if cached is not None and not refresh:
        if (time.time() - path.stat().st_mtime) / 86400.0 <= CACHE_MAX_AGE_DAYS:
            return cached
    try:
        value = fetch()
    except DownloadError as exc:
        if cached is None:
            raise _error(url, _reason(exc, url)) from exc
        logger.warning("%s; using cached copy %s", exc, path)
        return cached
    if not isinstance(value, expected):
        raise _error(url, f"expected a JSON {expected.__name__}, got {type(value).__name__}")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(value), encoding="utf-8")
    tmp.replace(path)
    return value


def elements(cache_dir: Path, refresh: bool = False) -> list[dict]:
    """All targets and colliders of BASECOL.

    Parameters
    ----------
    cache_dir : pathlib.Path
        Cache directory (file ``elements.json``, kept 7 days).
    refresh : bool, optional
        Request the API even if the cache is recent. Default: False.

    Returns
    -------
    list of dict
        One entry per element: ``designation``, ``stoichiometricFormula``, ``inchi``,
        ``charge``, ``elementID``, ...

    Raises
    ------
    DownloadError
        If the API fails or answers something unexpected.
    """
    url = API_URL + "elements"
    return _cached_json(url, cache_dir / "elements.json", list, lambda: get_json(url, TIMEOUT), refresh)  # type: ignore[return-value]


def search_target(designation: str, cache_dir: Path, refresh: bool = False) -> list[dict]:
    """All collision sets of a target (also old versions and hidden sets).

    Parameters
    ----------
    designation : str
        BASECOL designation of the target, e.g. ``"CO+"``.
    cache_dir : pathlib.Path
        Cache directory (file ``search/<designation>.json``, kept 7 days).
    refresh : bool, optional
        Request the API even if the cache is recent. Default: False.

    Returns
    -------
    list of dict
        One entry per set: ``collisionID``, ``title``, ``year``, ``rateType``,
        ``isRecommended``, ``isLastVersion``, ``isVisible``, ``version``, ``references``.

    Raises
    ------
    DownloadError
        If the API fails or answers something unexpected.
    """
    url = API_URL + "collisions/search"
    body = {
        "yearMin": "",
        "yearMax": "",
        "targets": [{"value": designation, "operator": "OR"}],
        "colliders": [],
        "targetSymmetries": [],
        "colliderSymmetries": [],
        "processes": [],
        "authors": [],
    }
    path = cache_dir / "search" / f"{designation.replace('/', '_')}.json"
    return _cached_json(url, path, list, lambda: post_json(url, body, TIMEOUT), refresh)  # type: ignore[return-value]


def information(collision_id: int, cache_dir: Path, refresh: bool = False) -> dict:
    """Metadata of a collision set: references, energy tables of target and collider, version.

    Parameters
    ----------
    collision_id : int
        BASECOL ID of the set.
    cache_dir : pathlib.Path
        Cache directory (file ``information/<id>.json``, kept 7 days).
    refresh : bool, optional
        Request the API even if the cache is recent. Default: False.

    Returns
    -------
    dict
        The ``information`` answer of the API.

    Raises
    ------
    DownloadError
        If the API fails or answers something unexpected.
    """
    url = information_url(collision_id)
    path = cache_dir / "information" / f"{collision_id}.json"
    return _cached_json(url, path, dict, lambda: get_json(url, TIMEOUT), refresh)  # type: ignore[return-value]


def information_url(collision_id: int) -> str:
    """URL of the ``information`` of a collision set."""
    return f"{API_URL}collision/id/{collision_id}/information"


def rates_url(collision_id: int) -> str:
    """URL of the rate coefficients of a collision set (BASECOL text format)."""
    return f"{API_URL}collision/id/{collision_id}/rates/basecoltext"


def levels_url(energy_table_id: int) -> str:
    """URL of the levels of an energy table (BASECOL text format)."""
    return f"{API_URL}energytable/id/{energy_table_id}/levels/basecoltext"


def _text(url: str) -> str:
    """Text answer of the API; failures name the API."""
    try:
        return get_text(url, TIMEOUT)
    except DownloadError as exc:
        raise _error(url, _reason(exc, url)) from exc


def rates_text(collision_id: int) -> str:
    """Rate coefficients of a set in the BASECOL text format (not cached).

    Parameters
    ----------
    collision_id : int
        BASECOL ID of the set.

    Returns
    -------
    str
        Header, temperature grid and one row per transition.

    Raises
    ------
    DownloadError
        If the API fails.
    """
    return _text(rates_url(collision_id))


def levels_text(energy_table_id: int) -> str:
    """Energy levels of an energy table in the BASECOL text format (not cached).

    Parameters
    ----------
    energy_table_id : int
        ID of the energy table (``energyTableID`` of the target or collider).

    Returns
    -------
    str
        Header and one row per level.

    Raises
    ------
    DownloadError
        If the API fails.
    """
    return _text(levels_url(energy_table_id))
