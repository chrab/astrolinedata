"""Common base of the CDMS and JPL backends (catalogue files -> LAMDA, no collisions).

CDMS and JPL publish one catalogue file per species (``c<tag>.cat``, the format of
:mod:`~astrolinedata.spectro.catfile`) and one documentation file (version, date,
partition function, dipole moment, references). Both have no collision data, so the
LAMDA files written here have levels and radiative transitions only (0 collision
partners); collision rates can be added later from other files.

Data flow (per entry, tag e.g. 28513):

* Catalogue: the species list of the database (cached for :data:`CATALOGUE_MAX_AGE_DAYS`);
  one dataset per tag, ``dataset = "c028513"``. Names are parsed with
  :func:`~astrolinedata.spectro.names.parse_species_name`; species in other notations
  are listed without iso slug.
* Download: ``c<tag>.cat`` and the documentation into ``<cache>/<db>/entries/``, with a
  JSON sidecar (URLs, date).
* Conversion: :func:`~astrolinedata.spectro.catfile.cat_to_lamda` with Q(300 K) and
  the dipole factor from the documentation; optional level limit (``numax`` [cm-1]).
* Updates: the version of each local entry against the database.
"""

from __future__ import annotations

import json
import math
import re
from abc import abstractmethod
from dataclasses import dataclass, field, replace
from pathlib import Path

import requests

from ..log import logger
from ..metadata import now_iso
from ..net import TIMEOUT, USER_AGENT, DownloadError, polite_download
from ..species import Isotopologue, molecule_matches_casefold
from ..spectro.catfile import cat_to_lamda, quanta_names, read_cat
from .base import DatasetChoiceError, NotFoundError, NuRange, UpdateInfo
from .nlte import DatasetOption, NlteBackend, format_options, is_main_slug, parse_spin_isomer, split_spin_isomer

#: Maximum age [days] of the cached species list.
CATALOGUE_MAX_AGE_DAYS = 7.0

_GROUND_STATE = re.compile(r"v[a-z0-9]*\s*=\s*0")


@dataclass
class EntryDoc:
    """The documentation of one catalogue entry.

    Attributes
    ----------
    version : str or None
        Version of the entry (``"2*"``; the ``*`` marks a changed entry).
    date : str or None
        Date of the entry as given (``"Aug. 2013"``).
    q300 : float or None
        Partition function at 300 K.
    dipole : dict
        Dipole moment components [D] that are given (``{"a": 2.61}``).
    text : str
        The free text (references, comments), as plain text.
    unit_dipole : bool
        The documentation says that a unit dipole moment was used for the intensities.
    """

    version: str | None = None
    date: str | None = None
    q300: float | None = None
    dipole: dict[str, float] = field(default_factory=dict)
    text: str = ""
    unit_dipole: bool = False


def is_ground_state(state: str) -> bool:
    """Check whether a state text names the vibrational ground state (``""``, ``v=0``, ``vt=0``)."""
    return not state or _GROUND_STATE.fullmatch(state.strip()) is not None


def level_limit(nu_range: NuRange | None, smin: float | None, database: str) -> float | None:
    """Highest level energy [cm-1] from a wavenumber range (``numax`` only).

    Parameters
    ----------
    nu_range : tuple of float or None
        ``(numin, numax)`` [cm-1].
    smin : float or None
        Must be None (no intensity cutoff for NLTE data).
    database : str
        Name for the messages.

    Returns
    -------
    float or None
        ``numax``; None without limit.

    Raises
    ------
    ValueError
        If ``numin`` (> 0) or ``smin`` is given.
    """
    if smin is not None:
        raise ValueError("an intensity cutoff is not available for NLTE data")
    if nu_range is None:
        return None
    lo, hi = nu_range
    if lo > 0:
        raise ValueError(f"{database}: only numax (the highest level energy [cm-1]) is available, not numin")
    return None if math.isinf(hi) else float(hi)


class CatalogueBackend(NlteBackend):
    """Base class of the CDMS and JPL backends.

    Subclasses set :attr:`name`, :attr:`title`, :attr:`entry_url` and
    :attr:`database_references` and implement :meth:`_species_list`,
    :meth:`doc_url`, :meth:`parse_doc` and :meth:`remote_versions`; they may
    override :meth:`dipole_factor`.
    """

    #: Name of the database in messages (``"CDMS"``).
    title: str = ""
    #: Base URL of the entry files (``c<tag>.cat``).
    entry_url: str = ""
    #: The ``numax`` of a download is the highest level energy [cm-1].
    numax_levels = True
    #: Separator of formula and state in the species names (``","`` or ``" "``).
    state_separator: str = ","

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None

    # ------------------------------------------------------------ subclass hooks
    @abstractmethod
    def _species_list(self, refresh: bool) -> list[Isotopologue]:
        """Read the species list of the database (one entry per tag)."""

    @abstractmethod
    def doc_url(self, tag: int) -> str:
        """URL of the documentation of an entry."""

    @abstractmethod
    def parse_doc(self, text: str) -> EntryDoc:
        """Read the documentation of an entry."""

    @abstractmethod
    def remote_versions(self, tags: list[int]) -> dict[int, str | None]:
        """Current version per tag (network access; for :meth:`check_updates`)."""

    def dipole_factor(self, iso: Isotopologue, doc: EntryDoc) -> tuple[float, list[str]]:
        """Factor for all Einstein A, with notes (default 1: the catalogue's dipole moment)."""
        return 1.0, []

    @staticmethod
    def data_file(tag: int) -> str:
        """Name of the catalogue file of a tag (``c028513.cat``)."""
        return f"c{tag:06d}.cat"

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """All entries of the database, one dataset per tag.

        Parameters
        ----------
        refresh : bool, optional
            Read the species list again even if the cached copy is recent.

        Returns
        -------
        list of Isotopologue
            ``molecule`` = parent molecule, ``iso_slug`` (``""`` if the name cannot be
            parsed), ``dataset`` = ``c<tag>`` (6 digits), ``formula`` = the name of the
            database, ``extra`` = ``tag``, ``formula`` part, ``state``.

        Raises
        ------
        DownloadError
            If the species list cannot be fetched and is not cached.
        """
        if self._catalogue is None or refresh:
            self._catalogue = self._species_list(refresh)
        return self._catalogue

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Entries of a molecule; also matches the database's name of a species.

        Parameters
        ----------
        molecule : str or None, optional
            Parent molecule (``"CO"``), or the formula part of a name (``"C-13-O"``,
            ``"c-C3H2"``); None lists all entries.
        refresh : bool, optional
            Passed to :meth:`catalogue`.

        Returns
        -------
        list of Isotopologue
            The matching entries.
        """
        hits = super().list_species(molecule, refresh)
        if hits or molecule is None:
            return hits
        query = molecule.strip()
        return [e for e in self.catalogue() if molecule_matches_casefold(query, e.extra.get("formula", ""))
                or e.formula.casefold() == query.casefold()]

    def find(self, molecule, isotopologue=None, dataset=None, spin_isomer=None) -> Isotopologue:
        """Select one entry.

        Parameters
        ----------
        molecule : str
            Parent molecule or name of the database (see :meth:`list_species`).
        isotopologue : str or None, optional
            Iso slug (``"13C-16O"``); default: the main isotopologue.
        dataset : str or None, optional
            ``c<tag>`` or the tag (``"c028513"``, ``"28513"``); default: the entry of the
            vibrational ground state, if there is exactly one.
        spin_isomer : str or None, optional
            Only None or ``"none"`` (the entries are not split into spin isomers).

        Returns
        -------
        Isotopologue
            The catalogue entry.

        Raises
        ------
        NotFoundError
            If nothing matches.
        DatasetChoiceError
            If several entries fit and none is the ground state.
        """
        slug, prefix = split_spin_isomer(isotopologue)
        if prefix or parse_spin_isomer(spin_isomer):
            raise NotFoundError(f"{self.title} entries are not split into spin isomers")
        hits = self.list_species(molecule)
        if not hits:
            raise NotFoundError(f"{self.title} has no species {molecule!r} "
                                f"(see: astrolinedata list {self.name} --molecules)")
        if dataset is not None and str(dataset).strip().lower() != "all":
            want = str(dataset).strip().lower()
            for e in hits:
                if want in (e.dataset, str(e.extra.get("tag"))):
                    return e
            raise NotFoundError(f"{self.title}: {molecule} has no dataset {dataset!r}; datasets:\n"
                                + format_options(self._options(hits)))
        if slug is not None:
            hits = [e for e in hits if e.iso_slug.casefold() == slug.casefold()]
            if not hits:
                raise NotFoundError(f"{self.title}: no {slug} entry for {molecule}")
        elif NlteBackend.list_species(self, molecule):  # a molecule, not a name of the database
            mains = [e for e in hits if e.iso_slug and is_main_slug(e.iso_slug)]
            if not mains and all(e.iso_slug for e in hits):
                raise NotFoundError(f"{self.title} has no entry of the main isotopologue of {molecule}; give one of: "
                                    + ", ".join(sorted({e.iso_slug for e in hits})))
            hits = mains or hits
        if len(hits) == 1:
            return hits[0]
        ground = [e for e in hits if is_ground_state(e.extra.get("state", ""))]
        if len(ground) == 1:
            return ground[0]
        options = self._options(ground or hits)
        raise DatasetChoiceError(
            f"{self.title}: several entries for {molecule}; choose one with --dataset NAME:\n"
            + format_options(options), options)

    def _options(self, entries: list[Isotopologue]) -> list[DatasetOption]:
        return [DatasetOption(e.dataset, f"{e.formula} ({e.iso_slug or 'not mapped'})") for e in entries]

    # ------------------------------------------------------------ download
    def _raw_dir(self) -> Path:
        return self.cache_dir / "entries"

    def _paths(self, iso: Isotopologue) -> tuple[Path, Path, Path]:
        tag = iso.extra["tag"]
        d = self._raw_dir()
        return d / self.data_file(tag), d / f"doc_{tag:06d}.txt", d / f"c{tag:06d}.json"

    def _get(self, url: str) -> str:
        try:
            with polite_download(url, self.config.download_delay):
                resp = requests.get(url, timeout=TIMEOUT, headers={"User-Agent": USER_AGENT})
            resp.raise_for_status()
        except requests.RequestException as exc:
            raise DownloadError(f"cannot fetch {url}: {exc}") from exc
        resp.encoding = resp.encoding or "latin-1"
        return resp.text

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download the catalogue file and the documentation of an entry (skipped if cached).

        Parameters
        ----------
        iso : Isotopologue
            The entry (from :meth:`find`).
        force : bool, optional
            Download again even if the files are cached.
        nu_range : tuple of float or None
            Not used (the level limit is applied in :meth:`convert`).

        Raises
        ------
        DownloadError
            If a file cannot be fetched.
        """
        cat, doc, info = self._paths(iso)
        if cat.is_file() and doc.is_file() and info.is_file() and not force:
            logger.info("%s %s: using cached %s", self.title, iso.name, cat)
            return
        tag = iso.extra["tag"]
        urls = {"url": self.entry_url + self.data_file(tag), "doc_url": self.doc_url(tag)}
        logger.info("%s %s: downloading %s", self.title, iso.name, urls["url"])
        texts = {k: self._get(u) for k, u in urls.items()}
        if not texts["url"].strip():
            raise DownloadError(f"{urls['url']} is empty")
        cat.parent.mkdir(parents=True, exist_ok=True)
        for path, text in ((cat, texts["url"]), (doc, texts["doc_url"])):
            part = path.with_name(path.name + ".part")
            part.write_text(text, encoding="utf-8")
            part.replace(path)
        info.write_text(json.dumps({**urls, "date": now_iso()}, indent=1), encoding="utf-8")

    # ------------------------------------------------------------ conversion
    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Write the ``.dat``, ``.json`` and ``.kv`` of a downloaded entry.

        Parameters
        ----------
        iso : Isotopologue
            The entry (from :meth:`find`).
        nu_range : tuple of float or None, optional
            ``(0, numax)``: keep the levels up to ``numax`` [cm-1].
        smin : None
            Not available for NLTE data.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the entry is not in the cache.
        ValueError
            If the catalogue file cannot be converted (e.g. mixed quantum number
            formats), Q(300 K) is unknown, or a selection other than ``numax`` is given.
        """
        e_max = level_limit(nu_range, smin, self.title)
        cat, doc_path, info_path = self._paths(iso)
        if not cat.is_file() or not doc_path.is_file():
            raise FileNotFoundError(f"{self.title} entry {cat.name} not in the cache; download first")
        info = json.loads(info_path.read_text(encoding="utf-8")) if info_path.is_file() else {}
        doc = self.parse_doc(doc_path.read_text(encoding="utf-8"))
        q300 = doc.q300 if doc.q300 is not None else iso.extra.get("q300")
        if q300 is None:
            raise ValueError(f"{self.title} {iso.name}: no Q(300 K) in the documentation or the species list")
        factor, dipole_notes = self.dipole_factor(iso, doc)
        tag = iso.extra["tag"]
        mass = float(tag // 1000)
        lines = read_cat(cat.read_text(encoding="utf-8"))
        data = cat_to_lamda(lines, iso.extra.get("formula") or iso.molecule,
                            mass, q300, dipole_factor=factor, e_max=e_max)
        qnfmt = lines[0].qnfmt
        names = quanta_names(qnfmt)
        data.title = iso.extra.get("state", "")
        when = f"version {doc.version}" + (f", {doc.date}" if doc.date else "") if doc.version else ""
        data.level_reference = f"{self.title} {iso.formula} (tag {tag}{', ' + when if when else ''})"
        data.source = (f"{self.title} {info.get('url', self.entry_url + cat.name)}"
                       + (f", retrieved {info['date'][:10]}" if info.get("date") else ""))
        data.notes = [
            "No collision data: levels and radiative transitions only.",
            f"Einstein A from the 300 K intensities with Q(300 K) = {q300}.",
            *dipole_notes,
            f"Documentation: {info.get('doc_url', self.doc_url(tag))}",
        ]
        iso = replace(iso, version=doc.version, mass=mass)
        extra = {
            "download": {"date": info.get("date"), "url": info.get("url"), "doc_url": info.get("doc_url")},
            self.name: {"tag": tag, "name": iso.formula, "state": iso.extra.get("state", ""),
                        "version": doc.version, "date": doc.date, "q300": q300, "dipole": doc.dipole,
                        "unit_dipole": doc.unit_dipole, "dipole_factor": factor, "e_max": e_max,
                        "qnfmt": qnfmt, "quanta": list(names) if names else None,
                        "documentation": doc.text},
        }
        return self._write_nlte(iso, data, extra)

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        """Compare the version of each local entry with the database.

        Returns
        -------
        list of UpdateInfo
            One item per entry with a new version (or that is gone), or one item if
            the check failed. Empty without local data (no network access then).
        """
        local = self.local_metadata()
        if not local:
            return []
        tags: dict[int, list[tuple[Path, dict]]] = {}
        for path, meta in local:
            tag = (meta.get(self.name) or {}).get("tag")
            if tag is not None:
                tags.setdefault(int(tag), []).append((path, meta))
        try:
            remote = self.remote_versions(sorted(tags))
        except (DownloadError, ValueError) as exc:
            return [UpdateInfo(self.name, f"{self.title}: update check failed", details=str(exc))]
        out = []
        for tag, items in tags.items():
            new = remote.get(tag)
            for path, meta in items:
                old = meta.get("database_version")
                name = path.stem
                if new is None:
                    out.append(UpdateInfo(self.name, f"{self.title} entry {tag} not found any more",
                                          species=[name], local_version=old))
                elif _version_number(new) != _version_number(old):
                    out.append(UpdateInfo(self.name, f"{self.title} entry {tag} ({meta.get('formula')}): "
                                          f"version {old} -> {new}", species=[name],
                                          local_version=old, remote_version=new))
        return out


def _version_number(version: str | None) -> str | None:
    """Version without the change mark (``"2*"`` -> ``"2"``)."""
    return None if version is None else str(version).strip().rstrip("*").strip()
