"""CDMS backend (Cologne Database for Molecular Spectroscopy, classic catalogue).

CDMS (https://cdms.astro.uni-koeln.de) has a catalogue of rotational (and some
ro-vibrational and atomic fine-structure) lines in the format of the JPL catalogue,
one entry per species and state, identified by a tag (e.g. 28513 = CO+, v=0). There
are no collision data: the LAMDA files of this backend have levels and radiative
transitions only (:mod:`~astrolinedata.backends.catbackend`).

* Species list: ``classic/entries/partition_function.html`` (tag, name, number of
  lines, lg Q at 11 temperatures).
* Entry: ``classic/entries/c<tag>.cat`` (lines) and ``e<tag>.cat`` (documentation, an
  HTML table of ``key|value`` lines: version, date, dipole moments, Q(T), references).

References: Müller et al. 2005 and Endres et al. 2016 (database), plus the references
of each entry (in the documentation text of the metadata).
"""

from __future__ import annotations

import html as htmllib
import json
import re
from importlib import resources

from ..log import logger
from ..net import DownloadError, cached_text, get_text
from ..species import Isotopologue
from ..spectro.names import parse_species_name
from .catbackend import CATALOGUE_MAX_AGE_DAYS, CatalogueBackend, EntryDoc

#: Base URL of the classic CDMS catalogue.
BASE_URL = "https://cdms.astro.uni-koeln.de/classic/entries/"
#: Species list with partition functions.
SPECIES_URL = BASE_URL + "partition_function.html"

_ROW = re.compile(r"^\s*(\d{4,6})\s(.+?)\s+(\d+)((?:\s+(?:---|-?\d+\.\d+)){3,})\s*$")
#: Temperatures [K] of the lg Q columns of the species list.
SPECIES_LIST_TEMPERATURES = (1000.0, 500.0, 300.0, 225.0, 150.0, 75.0, 37.5, 18.75, 9.375, 5.0, 2.725)


def _plain(fragment: str) -> str:
    """HTML fragment -> plain text (tags removed, entities decoded, spaces collapsed)."""
    text = re.sub(r"<[^>]*>", "", fragment)
    return re.sub(r"\s+", " ", htmllib.unescape(text).replace("\xa0", " ")).strip()


def parse_species_list(text: str) -> list[dict]:
    """Read the CDMS species list (``partition_function.html``).

    Parameters
    ----------
    text : str
        The HTML page.

    Returns
    -------
    list of dict
        Per entry: ``tag`` (int), ``name`` (str), ``n_lines`` (int) and ``q300``
        (float or None).

    Raises
    ------
    ValueError
        If the page has no entries.
    """
    start, end = text.find("<pre>"), text.find("</pre>")
    body = text[start + 5:end] if start >= 0 and end > start else text
    out = []
    for line in htmllib.unescape(re.sub(r"<[^>]*>", "", body)).splitlines():
        m = _ROW.match(line)
        if m is None:
            continue
        values = m.group(4).split()
        q300 = None
        if len(values) == len(SPECIES_LIST_TEMPERATURES) and values[2] != "---":
            q300 = 10.0 ** float(values[2])
        out.append({"tag": int(m.group(1)), "name": m.group(2).strip(), "n_lines": int(m.group(3)), "q300": q300})
    if not out:
        raise ValueError("no entries in the CDMS species list")
    return out


def dipole_table() -> dict[str, dict]:
    """Reviewed dipole moments of entries computed with a unit dipole moment.

    Read from ``cdms_dipoles.json`` (shipped with the package).

    Returns
    -------
    dict
        ``{"<tag>": {"mu": <dipole moment [D]>, "reference": "<text>"}}``.
    """
    text = resources.files("astrolinedata.backends").joinpath("cdms_dipoles.json").read_text(encoding="utf-8")
    return json.loads(text)


def parse_entry_doc(text: str) -> EntryDoc:
    """Read the documentation of a CDMS entry (``e<tag>.cat``).

    Parameters
    ----------
    text : str
        The file (``key|value`` lines with HTML).

    Returns
    -------
    EntryDoc
        Version, date, Q(300 K), dipole moments, free text. ``unit_dipole`` is True if
        the text says that a unit dipole moment was used.
    """
    doc = EntryDoc()
    comments = []
    for line in text.splitlines():
        if "|" not in line:
            continue
        key, _, value = line.partition("|")
        key, value = _plain(key), _plain(value)
        if key == "Version":
            doc.version = value or None
        elif key == "Date of Entry":
            doc.date = value or None
        elif key == "comments":
            comments.append(value)
        elif key == "Q(300.0)" and value:
            doc.q300 = float(value)
        else:
            m = re.fullmatch(r"[µμ]\s*([abc])\s*/\s*D", key)
            if m and value:
                try:
                    doc.dipole[m.group(1)] = float(value)
                except ValueError:
                    logger.debug("CDMS: dipole moment %r not a number", value)
    doc.text = " ".join(comments)
    doc.unit_dipole = re.search(r"unit\s+dipole", doc.text, re.IGNORECASE) is not None
    return doc


class CdmsBackend(CatalogueBackend):
    """Backend of the CDMS catalogue (levels and lines -> LAMDA, no collision data).

    Parameters
    ----------
    config : Config
        Configuration; this backend uses the directories and ``[network] delay``.

    Attributes
    ----------
    name : str
        ``"cdms"``.
    """

    name = "cdms"
    title = "CDMS"
    entry_url = BASE_URL
    state_separator = ","
    database_references = ("Muller2005", "Endres2016")

    def _species_list(self, refresh: bool) -> list[Isotopologue]:
        text = cached_text(SPECIES_URL, self.cache_dir / "partition_function.html", CATALOGUE_MAX_AGE_DAYS,
                           refresh=refresh)
        entries = []
        for row in parse_species_list(text):
            sp = parse_species_name(row["name"], self.state_separator)
            entries.append(Isotopologue(
                database=self.name, molecule=sp.molecule, iso_slug=sp.iso_slug, dataset=f"c{row['tag']:06d}",
                formula=sp.name, mass=float(row["tag"] // 1000),
                extra={"tag": row["tag"], "formula": sp.formula, "state": sp.state, "q300": row["q300"],
                       "n_lines": row["n_lines"]},
            ))
        return entries

    def doc_url(self, tag: int) -> str:
        """URL of the documentation of an entry (``e<tag>.cat``)."""
        return f"{BASE_URL}e{tag:06d}.cat"

    def parse_doc(self, text: str) -> EntryDoc:
        """Read the documentation of an entry (see :func:`parse_entry_doc`)."""
        return parse_entry_doc(text)

    def dipole_factor(self, iso: Isotopologue, doc: EntryDoc) -> tuple[float, list[str]]:
        """Factor for the Einstein A: mu^2 from the dipole table, else 1.

        If the documentation says that a unit dipole moment was used and the reviewed
        table (:func:`dipole_table`) has the tag, the factor is ``(mu / 1 D)^2`` and
        differs from 1. Without a table entry the factor is 1 (A not fixed) and a
        warning is logged.
        """
        if doc.unit_dipole:
            entry = dipole_table().get(str(iso.extra.get("tag")))
            if entry is not None:
                mu = float(entry["mu"])
                return mu**2, [f"The documentation says a unit dipole moment was used: A scaled with "
                               f"mu^2, mu = {mu} D ({entry['reference']})."]
            logger.warning("CDMS %s: the documentation says a unit dipole moment was used; "
                           "the Einstein A values scale with mu^2", iso.name)
            return 1.0, ["The documentation says a unit dipole moment was used: A scale with (mu / 1 D)^2."]
        if doc.dipole:
            return 1.0, ["Dipole moment [D]: " + ", ".join(f"mu_{k} = {v}" for k, v in doc.dipole.items()) + "."]
        return 1.0, []

    def remote_versions(self, tags: list[int]) -> dict[int, str | None]:
        """Current version of each entry (one documentation page per tag).

        Parameters
        ----------
        tags : list of int
            The tags.

        Returns
        -------
        dict
            Version per tag; None if the entry has no documentation any more.

        Raises
        ------
        DownloadError
            If a page cannot be fetched for another reason than a missing entry.
        """
        out: dict[int, str | None] = {}
        for tag in tags:
            try:
                out[tag] = parse_entry_doc(get_text(self.doc_url(tag))).version
            except DownloadError as exc:
                if "404" not in str(exc):
                    raise
                out[tag] = None
        return out
