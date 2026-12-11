"""Records of BASECOL collision sets.

A BASECOL set is one collision data set: one target molecule, one collider and one
level scheme of the target. The search answer of the API has the title, year, version
and references of a set; the partner and the level scheme come from its ``information``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from ..net import DownloadError
from .client import API_URL

#: LAMDA collision partners by BASECOL collider (``designation``, ``symmetryName``):
#: LAMDA partner ID and name.
LAMDA_PARTNERS: dict[tuple[str, str], tuple[int, str]] = {
    ("H2", "none"): (1, "H2"),
    ("H2", "para"): (2, "p-H2"),
    ("H2", "ortho"): (3, "o-H2"),
    ("electron", "none"): (4, "e"),
    ("H", "none"): (5, "H"),
    ("He", "none"): (6, "He"),
    ("H+", "none"): (7, "H+"),
}

#: ``(<n> levels, <a>K<T<<b>K)`` in the title of a set.
_TITLE_RANGE = re.compile(r"\(\s*(\d+)\s+levels?\s*,\s*([\d.]+)\s*K\s*<\s*T\s*<\s*([\d.]+)\s*K\s*\)", re.IGNORECASE)


@dataclass(frozen=True)
class BasecolSet:
    """Summary of one BASECOL collision set.

    Attributes
    ----------
    id : int
        BASECOL collision ID.
    title : str
        Title of the set.
    year : int or None
        Year of the data.
    recommended : bool
        BASECOL marks the set as recommended.
    current : bool
        Visible and the last version of the set.
    partner : str
        LAMDA name of the collider (e.g. ``"p-H2"``); the BASECOL designation if the
        collider is not a LAMDA partner.
    partner_id : int or None
        LAMDA partner ID; None if the collider is not a LAMDA partner.
    scheme : str
        Level scheme of the target: ``"rotational"``, ``"fine"`` or ``"hyperfine"``.
    case : str
        Designation of the quantum-number case of the target energy table.
    n_levels : int or None
        Number of levels from the title; None if the title has none.
    t_range : tuple of float or None
        Lowest and highest temperature [K] from the title; None if the title has none.
    target_table : int
        ID of the energy table of the target.
    collider_table : int
        ID of the energy table of the collider.
    rate_type : str
        Type of the rates (e.g. ``"state to state"``).
    version_date : str or None
        Date of this version of the set.
    previous : int or None
        ID of the set that this set replaces.
    dois : tuple of str
        DOIs of the references of the set.
    """

    id: int
    title: str
    year: int | None
    recommended: bool
    current: bool
    partner: str
    partner_id: int | None
    scheme: str
    case: str
    n_levels: int | None
    t_range: tuple[float, float] | None
    target_table: int
    collider_table: int
    rate_type: str
    version_date: str | None
    previous: int | None
    dois: tuple[str, ...]


def partner_of(symmetric_element: dict) -> tuple[str, int | None]:
    """LAMDA collision partner of a BASECOL collider.

    Parameters
    ----------
    symmetric_element : dict
        ``symmetricElement`` of the collider energy table (``designation`` and
        ``symmetryName``).

    Returns
    -------
    tuple of (str, int or None)
        LAMDA name and ID of the partner; the BASECOL designation and None if the
        collider is not a LAMDA partner.
    """
    designation = symmetric_element["designation"]
    found = LAMDA_PARTNERS.get((designation, symmetric_element.get("symmetryName", "none")))
    if found is None:
        return designation, None
    return found[1], found[0]


def scheme_of(info: dict) -> str:
    """Level scheme of the target of a set.

    Parameters
    ----------
    info : dict
        The ``information`` answer of the set.

    Returns
    -------
    str
        ``"hyperfine"`` if the title or comment of the target energy table says
        "hyperfine", ``"fine"`` for "fine structure" or "fine-structure", otherwise
        ``"rotational"``. Case does not matter.
    """
    table = info["energyTableTarget"]
    text = f"{table.get('title') or ''} {table.get('comment') or ''}".lower()
    if "hyperfine" in text:
        return "hyperfine"
    if "fine structure" in text or "fine-structure" in text:
        return "fine"
    return "rotational"


def basecol_set(entry: dict, info: dict) -> BasecolSet:
    """Record of a set from its search result and its ``information``.

    Parameters
    ----------
    entry : dict
        One result of :func:`~astrolinedata.basecol.client.search_target`.
    info : dict
        The ``information`` answer of the same set
        (:func:`~astrolinedata.basecol.client.information`).

    Returns
    -------
    BasecolSet
        The record.

    Raises
    ------
    DownloadError
        If a key that the code needs is missing (the API may have changed).
    """
    try:
        return _basecol_set(entry, info)
    except (KeyError, TypeError, AttributeError) as exc:
        ident = entry.get("collisionID") if isinstance(entry, dict) else None
        raise DownloadError(
            f"BASECOL API {API_URL}collision/id/{ident}/information: unexpected data for set {ident}: "
            f"{exc!r} (the API may have changed)"
        ) from exc


def _basecol_set(entry: dict, info: dict) -> BasecolSet:
    """:func:`basecol_set` without the error translation."""
    target = info["energyTableTarget"]
    partner, partner_id = partner_of(info["energyTableCollider"]["symmetricElement"])
    n_levels = t_range = None
    match = _TITLE_RANGE.search(entry["title"])
    if match:
        n_levels = int(match.group(1))
        t_range = (float(match.group(2)), float(match.group(3)))
    version = entry.get("version") or {}
    references = entry.get("references") or {}
    articles = list(references.get("articles") or [])
    if references.get("mainArticle"):
        articles.append(references["mainArticle"])
    dois = tuple(dict.fromkeys(a["doi"] for a in articles if a.get("doi")))
    return BasecolSet(
        id=entry["collisionID"],
        title=entry["title"],
        year=entry.get("year"),
        recommended=bool(entry["isRecommended"]),
        current=bool(entry["isVisible"] and entry["isLastVersion"]),
        partner=partner,
        partner_id=partner_id,
        scheme=scheme_of(info),
        case=target["case"]["designation"],
        n_levels=n_levels,
        t_range=t_range,
        target_table=target["energyTableID"],
        collider_table=info["energyTableCollider"]["energyTableID"],
        rate_type=entry["rateType"],
        version_date=version.get("modifDate"),
        previous=version.get("prevVersionObjectID"),
        dois=dois,
    )
