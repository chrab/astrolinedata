"""EMAA backend (Excitation of Molecules and Atoms for Astrophysics).

EMAA (https://emaa.osug.fr) offers NLTE data in the LAMDA format through web pages;
there is no documented API. This backend uses what the EMAA pages use themselves:

* ``/species-list``: one link ``details/<species>`` per species (141 in 2026). Spin
  isomers are separate species (``ortho-H2O``), rare isotopes are in brackets
  (``H2[18O]``); :func:`parse_species_name` turns a name into molecule, iso slug and
  spin isomer.
* ``/details/<species>``: the *transition types* (Rotation, Hyperfine Structure, Fine
  Structure, Rovibration, Rotation-hot, Hyperfine-hot), each a dated version with an
  8-hex id; older versions are under "Archives" (:func:`parse_details`).
* ``/API/details/getColliders/<id>`` (JSON): the collision partners of a version, with
  temperatures, references, DOI and BibTeX links.
* ``POST /details/<species>`` (form fields ``target-search``, ``file-import``,
  ``colliders``, ``send-mode``, ``action=download``): the datafile.
* ``/whatsnew``: dated news (:func:`parse_whatsnew`).

Datasets are the transition types, named by short names (:data:`TYPE_NAMES`: ``rot``,
``hfs``, ...); the current version has no date in its name, an archived one has
(``rot-2021-12-21``). Only the standard collision partners of the LAMDA format are
requested (EMAA's p-H2O, o-H2O and CO are not). The version is the date of the
transition type. Design: ``docs/design_nlte.md``.
"""

from __future__ import annotations

import html as htmllib
import json
import re
import tempfile
from dataclasses import dataclass, replace
from datetime import date, datetime
from pathlib import Path
from urllib.parse import quote, unquote

import requests

from pylamda import STANDARD_PARTNERS, partner_name
from pylamda import compare as compare_lamda
from pylamda import read as read_lamda

from ..log import logger
from ..metadata import now_iso
from ..net import TIMEOUT, USER_AGENT, DownloadError, cached_text, get_text, polite_download
from ..references import dataset_reference, reference
from ..species import DEFAULT_MASS_NUMBER, Isotopologue, molecule_matches, molecule_matches_casefold
from .base import DatasetChoiceError, NotFoundError, NuRange, UpdateInfo
from .nlte import (
    DatasetOption,
    NlteBackend,
    data_references,
    format_options,
    isomer_matches,
    log_issues,
    parse_spin_isomer,
    split_spin_isomer,
)

#: EMAA home page.
BASE_URL = "https://emaa.osug.fr"
#: Maximum age [days] of the cached species list, detail pages and partner lists.
CATALOGUE_MAX_AGE_DAYS = 7.0
#: EMAA transition type -> dataset name.
TYPE_NAMES = {
    "Rotation": "rot",
    "Hyperfine Structure": "hfs",
    "Fine Structure": "fs",
    "Rovibration": "rovib",
    "Rotation-hot": "rot-hot",
    "Hyperfine-hot": "hfs-hot",
}
_ISOMER_PREFIXES = {"ortho": "ortho", "para": "para", "meta": "meta", "A": "A", "E": "E"}


def type_name(label: str) -> str:
    """Dataset name of an EMAA transition type (``"Hyperfine Structure"`` -> ``"hfs"``).

    Parameters
    ----------
    label : str
        EMAA transition type, e.g. ``"Rotation"``.

    Returns
    -------
    str
        The short name of :data:`TYPE_NAMES`; for other types the label in lower case
        with runs of other characters replaced by ``-`` (``"some-new-type"``).
    """
    return TYPE_NAMES.get(label.strip(), re.sub(r"[^a-z0-9]+", "-", label.strip().lower()).strip("-"))


# ------------------------------------------------------------------- species names
_ATOM = re.compile(r"\[(\d+)([A-Z][a-z]?)\](\d*)|([A-Z][a-z]?)(\d*)")


@dataclass
class EmaaSpecies:
    """An EMAA species name, parsed.

    Attributes
    ----------
    name : str
        The EMAA name, e.g. ``"ortho-H2[18O]"``.
    spin_isomer : str or None
        ``"ortho"``, ``"para"``, ``"meta"``, ``"A"``, ``"E"`` or None.
    formula : str
        The name without isomer prefix and isotope brackets, structural prefix kept:
        ``"H218O"`` is not produced; brackets are dropped with their mass number
        (``"H2O"``, ``"c-C3H2"``, ``"CCS"``).
    key : str
        :attr:`formula` with D -> H and repeated elements merged (``"HDO"`` -> ``"H2O"``,
        ``"CC[33S]"`` -> ``"C2S"``); species with the same key are isotopologues of
        one molecule.
    iso_slug : str
        ExoMol-style slug in the order of the name, adjacent equal isotopes merged:
        ``"1H2-18O"``, ``"12C2-33S"``, ``"1H-12C-16O2-12C-1H3"``.
    main : bool
        Whether only the main isotope of each element occurs (no brackets, no D).
    """

    name: str
    spin_isomer: str | None
    formula: str
    key: str
    iso_slug: str
    main: bool


def parse_species_name(name: str) -> EmaaSpecies:
    """Parse an EMAA species name (``ortho-c-[13C]C2H2``, ``D[13C]O+``, ``meta-ND3``).

    Parameters
    ----------
    name : str
        EMAA species name: optional spin isomer prefix, optional structure prefix
        (``c-``), isotopes in brackets, ``D`` for deuterium, charge at the end.

    Returns
    -------
    EmaaSpecies
        Spin isomer, formula, molecule key and iso slug of the species.

    Raises
    ------
    ValueError
        If the formula cannot be parsed.
    """
    rest = name.strip()
    isomer = None
    head, sep, tail = rest.partition("-")
    if sep and head in _ISOMER_PREFIXES and tail:
        isomer, rest = _ISOMER_PREFIXES[head], tail
    struct = ""
    m = re.match(r"([a-z])-", rest)
    if m:
        struct, rest = m.group(0), rest[2:]
    charge = ""
    m = re.search(r"[+-]+$", rest)
    if m:
        charge, rest = m.group(0), rest[: m.start()]
    parts: list[tuple[int, str, int]] = []  # (mass number, element, count)
    pos = 0
    for m in _ATOM.finditer(rest):
        if m.start() != pos:
            raise ValueError(f"cannot parse the EMAA species {name!r}")
        pos = m.end()
        if m.group(1):
            parts.append((int(m.group(1)), m.group(2), int(m.group(3) or 1)))
        else:
            el, n = m.group(4), int(m.group(5) or 1)
            if el in ("D", "T"):
                parts.append((2 if el == "D" else 3, "H", n))
            elif el in DEFAULT_MASS_NUMBER:
                parts.append((DEFAULT_MASS_NUMBER[el], el, n))
            else:
                raise ValueError(f"unknown element {el!r} in the EMAA species {name!r}")
    if pos != len(rest) or not parts:
        raise ValueError(f"cannot parse the EMAA species {name!r}")
    merged: list[list] = []
    for a, el, n in parts:
        if merged and merged[-1][0] == a and merged[-1][1] == el:
            merged[-1][2] += n
        else:
            merged.append([a, el, n])
    slug = "-".join(f"{a}{el}{n if n > 1 else ''}" for a, el, n in merged)
    sign = {"+": "_p", "-": "_m"}.get(charge[:1], "")
    slug += sign + (str(len(charge)) if len(charge) > 1 else "")
    formula = struct + re.sub(r"\[\d+([A-Z][a-z]?)\]", r"\1", rest) + charge
    elements: list[list] = []
    for _, el, n in parts:
        if elements and elements[-1][0] == el:
            elements[-1][1] += n
        else:
            elements.append([el, n])
    key = struct + "".join(f"{el}{n if n > 1 else ''}" for el, n in elements) + charge
    main = all(DEFAULT_MASS_NUMBER.get(el) == a for a, el, _ in parts)
    return EmaaSpecies(name, isomer, formula, key, slug, main)


def parse_species_list(text: str) -> list[str]:
    """Species names linked from the EMAA species list.

    Parameters
    ----------
    text : str
        HTML of the species-list page.

    Returns
    -------
    list of str
        EMAA species names from the ``details/<name>`` links (URL-decoded), in page
        order, each once.
    """
    names = re.findall(r'href=["\'](?:https?://[^"\']*)?/?details/([^"\'?#]+)["\']', text)
    return list(dict.fromkeys(unquote(n) for n in names))


@dataclass
class EmaaType:
    """One transition type (version) of an EMAA species, from its details page.

    Attributes
    ----------
    id : str
        EMAA id of the version (8 hex digits), used for downloads.
    doi_id : str
        Suffix of the dataset DOI (``EMAA_CO_Rotation_3d0e1a5c``; DOI prefix 10.17178).
    label : str
        Transition type, e.g. ``"Rotation"``.
    date : str
        Version date, ``YYYY-MM-DD``.
    archived : bool
        Whether this is an older version ("Archives").
    reference : str
        Reference of the spectroscopic data.
    bibtex_url : str or None
        EMAA link to the BibTeX of that reference.
    """

    id: str
    doi_id: str
    label: str
    date: str
    archived: bool
    reference: str = ""
    bibtex_url: str | None = None

    @property
    def dataset(self) -> str:
        """str: Dataset name: short type name, plus ``-<date>`` for archived versions."""
        return type_name(self.label) + (f"-{self.date}" if self.archived else "")


def parse_details(text: str) -> list[EmaaType]:
    """Transition types (current and archived versions) on an EMAA details page.

    Parameters
    ----------
    text : str
        HTML of the details page of one species.

    Returns
    -------
    list of EmaaType
        One entry per version in page order; versions after the "Archives" heading
        have ``archived`` set.
    """
    archives = text.find('id="archives"')
    out = []
    for block in re.finditer(r'class="trans-block">(.*?)</p>\s*</div>', text, flags=re.S):
        body = block.group(1)
        m = re.search(r'data-doi-id="([^"]+)"[^>]*?value="([^"]+)"', body, flags=re.S)
        label = re.search(r"<label[^>]*>(.*?)</label>", body, flags=re.S)
        if not m or not label:
            continue
        text_label = re.sub(r"\s+", " ", htmllib.unescape(re.sub(r"<[^>]+>", "", label.group(1)))).strip()
        lm = re.match(r"(.*?)\s*\((\d{4}-\d{2}-\d{2})\)$", text_label)
        typ, day = (lm.group(1), lm.group(2)) if lm else (text_label, "")
        bib = re.search(r'href="([^"]*details-bibtex/\d+)"', body)
        ref = re.search(r'class="reference"><a[^>]*>(.*?)</a>', body, flags=re.S)
        out.append(EmaaType(
            id=m.group(2), doi_id=m.group(1), label=typ.strip(), date=day,
            archived=archives != -1 and block.start() > archives,
            reference=htmllib.unescape(re.sub(r"\s+", " ", ref.group(1))).strip() if ref else "",
            bibtex_url=bib.group(1) if bib else None,
        ))
    return out


@dataclass
class NewsEntry:
    """One entry of the EMAA news page.

    Attributes
    ----------
    date : datetime.date
        Date of the entry.
    text : str
        The entry text without HTML tags.
    """

    date: date
    text: str


def parse_whatsnew(text: str) -> list[NewsEntry]:
    """Entries of the EMAA news page (https://emaa.osug.fr/whatsnew).

    Parameters
    ----------
    text : str
        HTML of the page: ``<div class="news"><h2>October 12th, 2026</h2><p>...</p>``
        per entry.

    Returns
    -------
    list of NewsEntry
        The entries in page order; entries with an unreadable date are skipped.
    """
    out = []
    for day, body in re.findall(r'<div class="news">\s*<h2>(.*?)</h2>\s*<p>(.*?)</p>', text, flags=re.S | re.I):
        clean = re.sub(r"(\d+)(st|nd|rd|th),", r"\1,", re.sub(r"\s+", " ", day.strip()))
        try:
            d = datetime.strptime(clean, "%B %d, %Y").date()
        except ValueError:
            continue
        out.append(NewsEntry(d, re.sub(r"\s+", " ", htmllib.unescape(re.sub(r"<[^>]+>", "", body))).strip()))
    return out


def crossref_reference(bibtex: str, note: str) -> dict | None:
    """A metadata reference from a Crossref BibTeX entry, with a unique, stable key.

    Crossref keys (``Faure_2007``, ``M_ller_2005``) are not unique across papers; the
    key gets the first 6 hex digits of the SHA-1 of the DOI appended (also in the
    BibTeX text), so that :func:`~astrolinedata.references.export_bibtex` never drops a
    different paper with the same key.

    Parameters
    ----------
    bibtex : str
        One BibTeX entry as returned by Crossref.
    note : str
        What the reference is for (stored as ``note``).

    Returns
    -------
    dict or None
        ``key``, ``doi`` (or None), ``note`` and ``bibtex`` (with the new key); None if
        the entry has no key.
    """
    import hashlib

    m = re.match(r"\s*@(\w+)\s*\{\s*([^,\s]+)\s*,", bibtex)
    if not m:
        return None
    d = re.search(r"\bdoi\s*=\s*[{\"]([^}\"]+)", bibtex, flags=re.I)
    doi = d.group(1).strip() if d else None
    key = m.group(2)
    if doi:
        key = f"{key}_{hashlib.sha1(doi.lower().encode()).hexdigest()[:6]}"
        bibtex = bibtex[: m.start(2)] + key + bibtex[m.end(2):]
    return {"key": key, "doi": doi, "note": note, "bibtex": bibtex.strip()}


def _mentions(text: str, name: str) -> bool:
    return bool(name) and re.search(rf"(?<![\w+]){re.escape(name)}(?![\w+])", text) is not None


# ------------------------------------------------------------------- backend
class EmaaBackend(NlteBackend):
    """Backend for EMAA (Excitation of Molecules and Atoms for Astrophysics).

    Parameters
    ----------
    config : Config
        Configuration; this backend uses the directories.

    Attributes
    ----------
    name : str
        ``"emaa"``.
    """

    name = "emaa"
    database_references = ("Faure2025", "EMAA")

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None

    # HTTP helpers (one place, so that tests can serve saved pages)
    def _post(self, url: str, data: dict) -> str:
        try:
            resp = requests.post(url, data=data, timeout=TIMEOUT, headers={"User-Agent": USER_AGENT})
            resp.raise_for_status()
        except requests.RequestException as exc:
            raise DownloadError(f"cannot fetch {url}: {exc}") from exc
        resp.encoding = resp.encoding or "utf-8"
        return resp.text

    def _cached(self, url: str, relpath: str, refresh: bool = False, fallback: bool = True) -> str:
        return cached_text(url, self.cache_dir / relpath, CATALOGUE_MAX_AGE_DAYS, refresh, fallback)

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """One :class:`Isotopologue` per EMAA species (``dataset`` empty).

        The molecule of an isotopologue is the EMAA name of its main species (``CCS``
        for ``CC[33S]``), or the merged formula if EMAA has no main species (``H3+``
        for ``ortho-H2D+``). ``extra["species"]`` is the EMAA name. The species list is
        cached for :data:`CATALOGUE_MAX_AGE_DAYS`.

        Parameters
        ----------
        refresh : bool, optional
            Read the species list again even if the cached copy is recent.

        Returns
        -------
        list of Isotopologue
            One entry per species, with molecule, iso slug, spin isomer and
            ``extra["species"]``.

        Raises
        ------
        DownloadError
            If the species list cannot be fetched and is not cached.
        """
        if self._catalogue is not None and not refresh:
            return self._catalogue
        names = parse_species_list(self._cached(f"{BASE_URL}/species-list", "species-list.html", refresh))
        parsed = []
        for n in names:
            try:
                parsed.append(parse_species_name(n))
            except ValueError as exc:
                logger.warning("EMAA: %s; species skipped", exc)
        mains = {p.key: p.formula for p in parsed if p.main}
        out = []
        for p in parsed:
            molecule = mains.get(p.key) or p.key
            out.append(Isotopologue(database=self.name, molecule=molecule, iso_slug=p.iso_slug, dataset="",
                                    spin_isomer=p.spin_isomer, extra={"species": p.name, "main": p.main}))
        self._catalogue = out
        return out

    def types(self, species: str, refresh: bool = False, fallback: bool = True) -> list[EmaaType]:
        """Transition types of an EMAA species (details page, cached).

        Parameters
        ----------
        species : str
            EMAA species name (``"HCN"``, ``"ortho-H2O"``).
        refresh : bool, optional
            Read the page again even if the cached copy is recent.
        fallback : bool, optional
            Use the cached page if it cannot be read (default); False raises instead.

        Returns
        -------
        list of EmaaType
            The transition types and versions on the page.

        Raises
        ------
        DownloadError
            If the page cannot be read (and is not cached, or ``fallback`` is False).
        """
        text = self._cached(f"{BASE_URL}/details/{quote(species)}", f"details/{species}.html", refresh, fallback)
        return parse_details(text)

    def colliders(self, type_id: str, refresh: bool = False) -> dict:
        """The ``getColliders`` answer of a version (colliders, temperatures, references).

        Parameters
        ----------
        type_id : str
            EMAA id of the version (:attr:`EmaaType.id`).
        refresh : bool, optional
            Ask EMAA again even if the cached answer is recent.

        Returns
        -------
        dict
            The JSON answer of ``/API/details/getColliders/<type_id>``.

        Raises
        ------
        DownloadError
            If the answer cannot be fetched (and is not cached) or is not JSON.
        """
        text = self._cached(f"{BASE_URL}/API/details/getColliders/{type_id}", f"api/{type_id}.json", refresh)
        try:
            return json.loads(text)
        except ValueError as exc:
            raise DownloadError(f"EMAA: unreadable partner list for {type_id}: {exc}") from exc

    def _datasets(self, entry: Isotopologue, refresh: bool = False) -> list[Isotopologue]:
        """The entry once per transition type (current versions first, then archived)."""
        out = []
        for t in sorted(self.types(entry.extra["species"], refresh), key=lambda t: t.archived):
            out.append(replace(entry, dataset=t.dataset, version=t.date or None, extra={
                **entry.extra, "type": t.label, "type_id": t.id, "doi_id": t.doi_id, "archived": t.archived,
                "reference": t.reference, "bibtex_url": t.bibtex_url}))
        return out

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Species of a molecule, once per current transition type (all species: no types).

        The molecule matches our molecule name (``H3+``) or the EMAA name without spin
        isomer (``H2D+``). With a molecule, the details pages of the matching species
        are read (cached) to list their transition types.

        Parameters
        ----------
        molecule : str or None, optional
            Molecule or EMAA name without spin isomer. None lists all species, without
            transition types (no details page is read).
        refresh : bool, optional
            Read the species list and details pages again even if cached copies are
            recent.

        Returns
        -------
        list of Isotopologue
            One entry per species and current transition type (``dataset`` = type
            name); species whose details page cannot be read are skipped with a
            warning. Empty if the molecule is unknown.
        """
        entries = self.catalogue(refresh)
        if molecule is None:
            return entries
        hits = self._species(molecule)
        out = []
        for e in hits:
            try:
                out += [d for d in self._datasets(e, refresh) if not d.extra["archived"]]
            except DownloadError as exc:
                logger.warning("EMAA %s: %s", e.extra["species"], exc)
        return out

    def search(self, query: str) -> list[Isotopologue]:
        """Species matching a molecule or an iso slug (with or without spin isomer prefix).

        For a slug, only the species with that slug are expanded into their transition
        types, so that no other details page is read.

        Parameters
        ----------
        query : str
            Molecule (as for :meth:`list_species`) or iso slug, optionally with spin
            isomer prefix (``"ortho-1H2-16O"``).

        Returns
        -------
        list of Isotopologue
            One entry per matching species and current transition type; empty if
            nothing matches.
        """
        hits = self.list_species(query)
        if hits:
            return hits
        slug, isomer = split_spin_isomer(query)
        if slug is None:
            return []
        out = []
        for e in self.catalogue():
            if e.iso_slug.casefold() == slug.casefold() and isomer_matches(e.spin_isomer, isomer):
                try:
                    out += [d for d in self._datasets(e) if not d.extra["archived"]]
                except DownloadError as exc:
                    logger.warning("EMAA %s: %s", e.extra["species"], exc)
        return out

    def _species(self, molecule: str) -> list[Isotopologue]:
        entries = self.catalogue()
        for match in (molecule_matches, molecule_matches_casefold):
            hits = [e for e in entries if match(molecule, e.molecule)
                    or match(molecule, parse_species_name(e.extra["species"]).formula)]
            if hits:
                return hits
        return []

    def find(self, molecule, isotopologue=None, dataset=None, spin_isomer=None) -> Isotopologue:
        """Select one EMAA species and transition type.

        Parameters
        ----------
        molecule : str
            Molecule (``"H2O"``, ``"H3+"``) or EMAA formula without isomer (``"H2D+"``).
        isotopologue : str or None, optional
            Iso slug, optionally with the spin isomer as prefix (``"ortho-1H2-16O"``).
            Default: the main isotopologue.
        dataset : str or None, optional
            Transition type: short name (``"hfs"``), EMAA label
            (``"Hyperfine Structure"``), archived version (``"rot-2021-12-21"``) or EMAA
            id. Default: the only current type.
        spin_isomer : str or None, optional
            ``"ortho"``, ``"para"``, ``"meta"``, ``"A"``, ``"E"`` (or ``o``, ``p``, ...),
            or ``"none"``: only datasets without spin isomer. Default: any.

        Returns
        -------
        Isotopologue
            ``dataset`` = type name, ``version`` = type date, ``extra`` with the EMAA
            ``species``, ``type``, ``type_id``, ``doi_id``.

        Raises
        ------
        NotFoundError
            If nothing matches or the spin isomer is unknown.
        DatasetChoiceError
            If several spin isomers or several transition types match.
        """
        slug, prefix_isomer = split_spin_isomer(isotopologue)
        isomer = prefix_isomer or parse_spin_isomer(spin_isomer)
        species = self._species(molecule)
        if not species:
            raise NotFoundError(f"EMAA has no molecule {molecule!r}; molecules: {', '.join(self.molecules())}")
        if slug is None:
            mains = [e for e in species if e.extra["main"]]
            slug = (mains or species)[0].iso_slug
        cands = [e for e in species if e.iso_slug.casefold() == slug.casefold()]
        cands = [e for e in cands if isomer_matches(e.spin_isomer, isomer)]
        if not cands:
            avail = ", ".join(f"{e.spin_isomer}-{e.iso_slug}" if e.spin_isomer else e.iso_slug for e in species)
            raise NotFoundError(f"EMAA has no {isomer + '-' if isomer else ''}{slug} for {molecule} (has: {avail})")
        if len(cands) > 1:
            options = [DatasetOption(f"{e.spin_isomer}-{e.iso_slug}", f"EMAA species {e.extra['species']}")
                       for e in cands]
            raise DatasetChoiceError(
                f"EMAA has several spin isomers of {slug}:\n{format_options(options)}\n"
                f"Choose one with the isotopologue (e.g. {options[0].name}) or --isomer.",
                options,
            )
        datasets = self._datasets(cands[0])
        if dataset is not None:
            key = str(dataset).strip().casefold()
            hits = [d for d in datasets if key in (d.dataset.casefold(), d.extra["type_id"].casefold())
                    or (not d.extra["archived"] and key == d.extra["type"].casefold())]
            if not hits:
                raise NotFoundError(
                    f"EMAA has no dataset {dataset!r} for {cands[0].extra['species']}. "
                    f"Datasets:\n{format_options(self._options(datasets))}"
                )
            return hits[0]
        current = [d for d in datasets if not d.extra["archived"]]
        if len(current) == 1:
            return current[0]
        if not current:
            raise NotFoundError(f"EMAA lists no datafile for {cands[0].extra['species']}")
        options = self._options(current)
        raise DatasetChoiceError(
            f"EMAA has several transition types for {cands[0].extra['species']}:\n{format_options(options)}\n"
            f"Choose one with --dataset NAME (Python: dataset=\"NAME\"), or all with --dataset all.",
            options,
        )

    def _options(self, datasets: list[Isotopologue]) -> list[DatasetOption]:
        out = []
        for d in datasets:
            desc = f"{d.extra['type']} ({d.version})" + (", archived" if d.extra["archived"] else "")
            try:
                info = self.colliders(d.extra["type_id"])
                std = [c for c in info.get("colliders", []) if partner_name(c["code"]) in STANDARD_PARTNERS]
                temps = [t for c in std for t in c.get("temps", [])]
                desc += f"; {len(info.get('e_levels', [[]])[0])} levels"
                if std:
                    desc += f"; partners {', '.join(partner_name(c['code']) for c in std)}"
                    desc += f"; T {min(temps):g}-{max(temps):g} K" if temps else ""
            except (DownloadError, KeyError, TypeError, ValueError):
                pass
            out.append(DatasetOption(d.dataset, desc))
        return out

    # ------------------------------------------------------------ download
    def _raw_dir(self, iso: Isotopologue) -> Path:
        return self.cache_dir / "data" / iso.extra["species"]

    def _fetch_file(self, iso: Isotopologue, info: dict) -> tuple[str, list[str]]:
        """POST download of a version with its standard partners: (text, partner codes)."""
        codes = [c["code"] for c in info.get("colliders", []) if partner_name(c["code"]) in STANDARD_PARTNERS]
        if not codes:
            raise NotFoundError(f"EMAA {iso.extra['species']} {iso.extra['type']}: no standard collision partner")
        species = iso.extra["species"]
        url = f"{BASE_URL}/details/{quote(species)}"
        with polite_download(url, self.config.download_delay):
            text = self._post(url, {
                "target-search": species, "file-import": iso.extra["type_id"], "colliders": codes,
                "send-mode": "all", "action": "download"})
        if "!" not in text[:200]:
            raise DownloadError(f"EMAA {species}: the download is not a datafile (starts {text[:60]!r})")
        return text, codes

    def _bibtex(self, url: str) -> str | None:
        """BibTeX behind an EMAA ``details-bibtex`` link (cached; None if not available)."""
        n = url.rsplit("/", 1)[-1]
        path = self.cache_dir / "bibtex" / f"{n}.bib"
        if path.is_file():
            return path.read_text(encoding="utf-8")
        try:
            text = get_text(url)
        except DownloadError as exc:
            logger.warning("EMAA: BibTeX %s not available: %s", url, exc)
            return None
        if "@" not in text:
            return None
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text.strip() + "\n", encoding="utf-8")
        return text.strip()

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download a version with all its standard collision partners (skipped if cached).

        Writes ``<cache>/emaa/data/<species>/<id>.radex`` and ``<id>.json`` (URL, date,
        partner codes, the ``getColliders`` answer, the BibTeX of the references).

        Parameters
        ----------
        iso : Isotopologue
            The version (from :meth:`find`).
        force : bool, optional
            Download again even if the file is cached.
        nu_range : None
            Not available for NLTE data.

        Raises
        ------
        DownloadError
            If a page or the file cannot be fetched.
        NotFoundError
            If the version has no standard collision partner.
        ValueError
            If ``nu_range`` is given (not available for NLTE data).
        """
        self._no_selection(nu_range, None)
        raw = self._raw_dir(iso) / f"{iso.extra['type_id']}.radex"
        meta_path = raw.with_suffix(".json")
        if raw.is_file() and meta_path.is_file() and not force:
            logger.info("EMAA %s: using cached %s", iso.name, raw)
            return
        info = self.colliders(iso.extra["type_id"], refresh=force)
        logger.info("EMAA %s: downloading %s %s", iso.name, iso.extra["species"], iso.extra["type"])
        text, codes = self._fetch_file(iso, info)
        bib_urls = ([iso.extra["bibtex_url"]] if iso.extra.get("bibtex_url") else []) + [
            c["bibtex"] for c in info.get("colliders", []) if c["code"] in codes and c.get("bibtex")]
        bibtex = {u: b for u in dict.fromkeys(bib_urls) if (b := self._bibtex(u))}
        raw.parent.mkdir(parents=True, exist_ok=True)
        raw.with_suffix(".part").write_text(text, encoding="utf-8")
        raw.with_suffix(".part").replace(raw)
        meta_path.write_text(json.dumps({
            "url": f"{BASE_URL}/details/{quote(iso.extra['species'])}", "date": now_iso(),
            "species": iso.extra["species"], "type": iso.extra["type"], "type_id": iso.extra["type_id"],
            "doi_id": iso.extra["doi_id"], "version": iso.version, "colliders": codes,
            "dropped_colliders": [c["code"] for c in info.get("colliders", []) if c["code"] not in codes],
            "bibtex": bibtex,
        }, indent=1), encoding="utf-8")

    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Write the normalised ``.dat``, ``.json`` and ``.kv`` of a downloaded version.

        The file is read with collision partners identified by name (EMAA reuses IDs).

        Parameters
        ----------
        iso : Isotopologue
            The version (from :meth:`find`).
        nu_range, smin : None
            Not available for NLTE data.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the version is not in the cache.
        ValueError
            If a selection is given, or the file cannot be read.
        """
        self._no_selection(nu_range, smin)
        raw = self._raw_dir(iso) / f"{iso.extra['type_id']}.radex"
        if not raw.is_file():
            raise FileNotFoundError(f"EMAA file {raw} not in the cache; download first")
        info = json.loads(raw.with_suffix(".json").read_text(encoding="utf-8"))
        data = read_lamda(raw)  # partners by ID, as the format says
        log_issues(raw.name, data)
        data.source = (f"EMAA {info['url']}, {info['type']} {info.get('version') or ''} (id {info['type_id']}), "
                       f"retrieved {info['date'][:10]}")
        refs = [reference(k) for k in self.database_references]
        with_bib = set()
        for bib in info.get("bibtex", {}).values():
            ref = crossref_reference(bib, f"emaa {iso.name}: data source")
            if ref is not None:
                refs.append(ref)
                with_bib.add((ref["doi"] or "").lower())
        refs += [r for r in data_references(iso, data) if r["doi"].lower() not in with_bib]
        extra = {
            "download": {"date": info["date"], "url": info["url"]},
            "emaa": {k: info.get(k) for k in ("species", "type", "type_id", "doi_id", "version", "colliders",
                                              "dropped_colliders")},
            "references": refs,
        }
        return self._write_nlte(iso, data, extra)

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        """Report EMAA changes since the local data was downloaded.

        Per local dataset, the details page is read again: a different current version
        of the same transition type is reported with a summary of the differences (the
        new file is downloaded to a temporary file and compared), and transition types
        not downloaded are listed. The news page entries after the download that name a
        local species are reported too. Empty if there is no local EMAA data.

        Returns
        -------
        list of UpdateInfo
            One report per finding; details pages or the news page that cannot be read
            are reported as "Could not ..." (never compared with cached copies).
        """
        local = self.local_metadata()
        if not local:
            return []
        reports: list[UpdateInfo] = []
        seen_species: dict[str, set[str]] = {}
        # details page per species, read once and never from a stale cache (or the error)
        pages: dict[str, list[EmaaType] | DownloadError] = {}
        for json_path, meta in local:
            emaa = meta.get("emaa") or {}
            species, label = emaa.get("species"), emaa.get("type")
            if not species:
                continue
            name = json_path.stem
            seen_species.setdefault(species, set()).add(label)
            if species not in pages:
                try:
                    pages[species] = self.types(species, refresh=True, fallback=False)
                except DownloadError as exc:
                    pages[species] = exc
            types = pages[species]
            if isinstance(types, DownloadError):
                reports.append(UpdateInfo(database=self.name, title=f"Could not check {species}", details=str(types),
                                          species=[name]))
                continue
            current = next((t for t in types if t.label == label and not t.archived), None)
            if current is None:
                reports.append(UpdateInfo(database=self.name, title=f"EMAA {species}: no current {label} version",
                                          species=[name]))
            elif current.id != emaa.get("type_id"):
                reports.append(UpdateInfo(
                    database=self.name,
                    title=f"New EMAA version of {species} {label}",
                    date=current.date or None,
                    details=self._diff_text(json_path.with_suffix(".dat"), meta, current),
                    species=[name],
                    local_version=emaa.get("version"),
                    remote_version=current.date or None,
                ))
        for species, labels in seen_species.items():
            types = pages[species]
            if isinstance(types, DownloadError):
                continue
            others = sorted({t.label for t in types if not t.archived and t.label not in labels})
            if others:
                reports.append(UpdateInfo(database=self.name, title=f"EMAA {species} has more transition types",
                                          details="not downloaded: " + ", ".join(others)))
        reports += self._news_reports(local)
        return reports

    def _diff_text(self, local_dat: Path, meta: dict, current: EmaaType) -> str:
        species = meta["emaa"]["species"]
        entry = Isotopologue(database=self.name, molecule=meta["molecule"], iso_slug=meta["isotopologue"],
                             dataset=type_name(current.label), extra={
                                 "species": species, "type": current.label, "type_id": current.id})
        try:
            text, _ = self._fetch_file(entry, self.colliders(current.id, refresh=True))
        except (DownloadError, NotFoundError) as exc:
            return f"new version not readable: {exc}"
        with tempfile.TemporaryDirectory() as tmp:
            new = Path(tmp) / "new.dat"
            new.write_text(text, encoding="utf-8")
            try:
                new_data = read_lamda(new)
                diff = compare_lamda(read_lamda(local_dat), new_data)
            except (OSError, ValueError) as exc:
                return f"could not compare with the local data: {exc}"
        return "\n".join(diff.summary()) or "no change in the data"

    def _news_reports(self, local: list[tuple[Path, dict]]) -> list[UpdateInfo]:
        try:
            entries = parse_whatsnew(get_text(f"{BASE_URL}/whatsnew"))
        except DownloadError as exc:
            return [UpdateInfo(database=self.name, title="Could not read the EMAA news", details=str(exc))]
        out = []
        for entry in entries:
            species = []
            for json_path, meta in local:
                emaa = meta.get("emaa") or {}
                downloaded = (meta.get("download") or {}).get("date")
                if not emaa.get("species") or (downloaded and entry.date <= datetime.fromisoformat(downloaded).date()):
                    continue
                parsed = parse_species_name(emaa["species"])
                plain = re.sub(r"\[(\d+)([A-Z][a-z]?)\]", r"\1\2", emaa["species"].split("-", 1)[-1]
                               if parsed.spin_isomer else emaa["species"])
                if _mentions(entry.text, plain) or _mentions(entry.text, parsed.formula):
                    species.append(json_path.stem)
            if species:
                out.append(UpdateInfo(database=self.name, title=f"EMAA news: {entry.text[:100]}",
                                      date=entry.date.isoformat(), details=entry.text, species=species))
        return out
