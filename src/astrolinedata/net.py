"""Small HTTP helpers with a simple file cache.

All requests use ``requests`` with the user agent :data:`USER_AGENT`. Failed
requests raise :class:`DownloadError`.
"""

from __future__ import annotations

import time
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlsplit

import requests

from ._version import __version__
from .log import logger

#: User-Agent header sent with every request.
USER_AGENT = f"astrolinedata/{__version__}"
#: Default timeout of a request [s].
TIMEOUT = 60


#: End time (``time.monotonic``) of the last download per host, for :func:`polite_download`.
_LAST_DOWNLOAD: dict[str, float] = {}


@contextmanager
def polite_download(url: str, delay: float) -> Iterator[None]:
    """Wait between two downloads from the same server.

    Before the download, waits until ``delay`` seconds have passed since the end of the
    last download from the same host (in this process); a first download does not wait.
    The end time is recorded also if the download fails.

    Parameters
    ----------
    url : str
        URL of the download; only its host counts.
    delay : float
        Minimum pause between two downloads from the host [s]; 0 = no pause.

    Examples
    --------
    ::

        with polite_download(url, cfg.download_delay):
            resp = requests.get(url, timeout=TIMEOUT)
    """
    host = urlsplit(url).netloc
    last = _LAST_DOWNLOAD.get(host)
    if last is not None and delay > 0:
        wait = delay - (time.monotonic() - last)
        if wait > 0:
            logger.debug("waiting %.2f s before the next download from %s", wait, host)
            time.sleep(wait)
    try:
        yield
    finally:
        _LAST_DOWNLOAD[host] = time.monotonic()


class DownloadError(RuntimeError):
    """A remote resource could not be fetched.

    Raised for network errors, HTTP error status codes and unparsable answers.
    Subclass of :class:`RuntimeError`.
    """


def get_text(url: str, timeout: float = TIMEOUT) -> str:
    """GET a URL and return the body as text.

    The encoding given by the server is used, otherwise UTF-8.

    Parameters
    ----------
    url : str
        The URL.
    timeout : float, optional
        Request timeout [s]. Default: :data:`TIMEOUT`.

    Returns
    -------
    str
        The response body.

    Raises
    ------
    DownloadError
        If the request fails or the server returns an HTTP error status.
    """
    try:
        resp = requests.get(url, timeout=timeout, headers={"User-Agent": USER_AGENT})
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise DownloadError(f"cannot fetch {url}: {exc}") from exc
    resp.encoding = resp.encoding or "utf-8"
    return resp.text


def get_json(url: str, timeout: float = TIMEOUT):
    """GET a URL and decode the body as JSON.

    Parameters
    ----------
    url : str
        The URL.
    timeout : float, optional
        Request timeout [s]. Default: :data:`TIMEOUT`.

    Returns
    -------
    object
        The decoded JSON value.

    Raises
    ------
    DownloadError
        If the request fails, the server returns an HTTP error status, or the body
        is not valid JSON.
    """
    try:
        resp = requests.get(url, timeout=timeout, headers={"User-Agent": USER_AGENT})
        resp.raise_for_status()
        return resp.json()
    except (requests.RequestException, ValueError) as exc:
        raise DownloadError(f"cannot fetch JSON from {url}: {exc}") from exc


def post_json(url: str, body: dict, timeout: float = TIMEOUT):
    """POST a JSON body to a URL and decode the answer as JSON.

    Parameters
    ----------
    url : str
        The URL.
    body : dict
        The request body, sent as JSON.
    timeout : float, optional
        Request timeout [s]. Default: :data:`TIMEOUT`.

    Returns
    -------
    object
        The decoded JSON value.

    Raises
    ------
    DownloadError
        If the request fails, the server returns an HTTP error status, or the answer
        is not valid JSON.
    """
    try:
        resp = requests.post(url, json=body, timeout=timeout, headers={"User-Agent": USER_AGENT})
        resp.raise_for_status()
        return resp.json()
    except (requests.RequestException, ValueError) as exc:
        raise DownloadError(f"cannot fetch JSON from {url}: {exc}") from exc


def content_length(url: str, timeout: float = TIMEOUT) -> int | None:
    """Size of a remote file [bytes] from a HEAD request, without downloading it.

    Parameters
    ----------
    url : str
        The URL.
    timeout : float, optional
        Request timeout [s]. Default: :data:`TIMEOUT`.

    Returns
    -------
    int or None
        The ``Content-Length`` the server reports; None if it reports none.

    Raises
    ------
    DownloadError
        If the request fails or the server returns an HTTP error status.
    """
    try:
        resp = requests.head(url, timeout=timeout, headers={"User-Agent": USER_AGENT}, allow_redirects=True)
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise DownloadError(f"cannot fetch {url}: {exc}") from exc
    value = resp.headers.get("Content-Length")
    return int(value) if value and value.isdigit() else None


def cached_text(url: str, path: Path, max_age_days: float, refresh: bool = False, fallback: bool = True) -> str:
    """Return the text at a URL, using a local file as cache.

    The cached file is used while it is not older than ``max_age_days`` (by
    modification time), unless ``refresh`` is True. Otherwise the URL is fetched and
    the cache file is (re)written; its directory is created if necessary. If
    fetching fails and a cache file exists, the stale copy is returned and a
    warning is logged (unless ``fallback`` is False).

    Parameters
    ----------
    url : str
        The URL.
    path : pathlib.Path
        Cache file.
    max_age_days : float
        Maximum age of the cache file [days].
    refresh : bool, optional
        Fetch the URL even if the cache file is recent. Default: False.
    fallback : bool, optional
        Return a stale cache file if fetching fails. Default: True; False for
        update checks, which must not compare with old data.

    Returns
    -------
    str
        The text.

    Raises
    ------
    DownloadError
        If fetching fails and no cache file exists (or ``fallback`` is False).
    """
    if path.is_file() and not refresh:
        age_days = (time.time() - path.stat().st_mtime) / 86400.0
        if age_days <= max_age_days:
            return path.read_text(encoding="utf-8")
    try:
        text = get_text(url)
    except DownloadError as exc:
        if fallback and path.is_file():
            logger.warning("%s; using cached copy %s", exc, path)
            return path.read_text(encoding="utf-8")
        raise
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)
    return text
