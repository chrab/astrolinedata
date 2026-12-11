"""BASECOL backend (collision data of the BASECOL database, https://basecol.vamdc.eu).

BASECOL (Dubernet et al. 2024) has collision rate coefficients for molecules and atoms.
It has no levels or radiative data of its own that astrolinedata uses: the files of this
backend are the *original BASECOL files* of collision sets, to be combined later with a
CDMS file (levels and lines). See ``docs/design_basecol.md``.

The backend works with the JSON API of :mod:`astrolinedata.basecol.client`:

* **Catalogue**: the *targets* (molecules and atoms, no colliders such as the electron),
  one entry per target with ``dataset = "recommended"``.
* **Sets**: one entry per collision set (:class:`~astrolinedata.basecol.sets.BasecolSet`),
  ``dataset`` = the BASECOL ID of the set (``"384"``). A set has one collider and one
  level scheme of the target. A target can have several recommended sets per collider
  (HCN: rotational and hyperfine), so the selection is visible: without ``--dataset`` all
  current, recommended sets with a LAMDA collision partner; ``--dataset all``: all current
  sets with a LAMDA partner; ``--dataset 384,526``: these sets (any version).

Output layout and downloads: see :meth:`BasecolBackend.set_dir`.
"""

from __future__ import annotations

import json
from dataclasses import asdict, replace
from datetime import datetime, timezone
from pathlib import Path

from ..basecol import client
from ..basecol.files import read_levels_text, read_rates_text
from ..basecol.sets import BasecolSet, basecol_set
from ..log import logger
from ..metadata import base_metadata, now_iso, write_metadata
from ..net import DownloadError, polite_download
from ..references import dataset_reference, reference
from ..species import Isotopologue, formula_composition, molecule_dirname, slug_composition
from ..spectro.names import parse_species_name
from .base import NotFoundError, NuRange, UpdateInfo
from .nlte import NlteBackend, parse_spin_isomer, split_spin_isomer

#: Files of a set in :meth:`BasecolBackend.set_dir` (the original API answers), by key.
FILES = {
    "information": "information.json",
    "rates": "rates.txt",
    "levels_target": "levels_target.txt",
    "levels_collider": "levels_collider.txt",
}

#: Readers that check a text file of a set before it is stored, by file key.
_CHECKS = {
    "rates": (read_rates_text, "rate table"),
    "levels_target": (read_levels_text, "level table"),
    "levels_collider": (read_levels_text, "level table"),
}

#: Types of the BASECOL ``elements`` that are targets (the others are colliders).
TARGET_TYPES = ("molecule", "atom")


def target_identity(element: dict) -> tuple[str, str]:
    """Molecule and iso slug of a BASECOL target.

    Parameters
    ----------
    element : dict
        One entry of the BASECOL ``elements`` list (``designation``, ``inchi``).

    Returns
    -------
    tuple of (str, str)
        Without isotope layer (``/i``) in the InChI, the name is parsed as the main
        isotopologue (``CO+`` -> ``("CO+", "12C-16O_p")``); if the name gives no iso
        slug, the designation is the molecule. With an isotope layer (``HDO``), or if
        the name cannot be parsed: ``(designation, "")``.
    """
    designation = element["designation"]
    if "/i" in (element.get("inchi") or ""):
        return designation, ""
    parsed = parse_species_name(designation)
    if parsed.iso_slug:
        return parsed.molecule, parsed.iso_slug
    return designation, ""


def _is_current(entry: dict) -> bool:
    """Whether a search result is a current set (visible and the last version)."""
    return bool(entry["isVisible"] and entry["isLastVersion"])


def _sort_key(s: BasecolSet) -> tuple[int, int]:
    """Sort order of sets: LAMDA partner ID (others last), then BASECOL ID."""
    return (s.partner_id if s.partner_id is not None else 99, s.id)


class BasecolBackend(NlteBackend):
    """Backend of the BASECOL collision database (list and select collision sets).

    Parameters
    ----------
    config : Config
        Configuration; this backend uses the directories and ``[network] delay``.

    Attributes
    ----------
    name : str
        ``"basecol"``.
    """

    name = "basecol"
    title = "BASECOL"
    database_references = ("Dubernet2024",)

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None
        #: Set directories with files fetched by :meth:`download` (for the record date).
        self._downloaded: set[Path] = set()

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """The targets of BASECOL: molecules and atoms, one entry each.

        Parameters
        ----------
        refresh : bool, optional
            Request the API again even if the cached list is recent.

        Returns
        -------
        list of Isotopologue
            ``molecule`` and ``iso_slug`` from :func:`target_identity`, ``dataset`` =
            ``"recommended"``, ``formula`` = BASECOL designation, ``extra`` =
            ``element_id``, ``inchi``, ``charge``, ``formula`` (stoichiometric formula).
            Colliders without structure (the electron) are not listed.

        Raises
        ------
        DownloadError
            If the API fails and nothing is cached, or the list has an unexpected form.
        """
        if self._catalogue is None or refresh:
            try:
                self._catalogue = [self._target(e) for e in client.elements(self.cache_dir, refresh)
                                   if e["elementType"] in TARGET_TYPES]
            except (KeyError, TypeError) as exc:
                raise DownloadError(
                    f"BASECOL API {client.API_URL}elements: unexpected data: {exc!r} (the API may have changed)"
                ) from exc
        return self._catalogue

    def _target(self, element: dict) -> Isotopologue:
        """Catalogue entry of one target."""
        molecule, slug = target_identity(element)
        return Isotopologue(
            database=self.name, molecule=molecule, iso_slug=slug, dataset="recommended",
            formula=element["designation"], mass=element.get("molecularMass") or None,
            extra={"element_id": element["elementID"], "inchi": element.get("inchi", ""),
                   "charge": element.get("charge", 0), "formula": element.get("stoichiometricFormula", "")},
        )

    def _targets(self, molecule: str, slug: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Targets of a molecule (and iso slug); raises :class:`NotFoundError` if there is none."""
        hits = super().list_species(molecule, refresh)
        if not hits:
            raise NotFoundError(f"BASECOL has no target {molecule!r} (see: astrolinedata list {self.name})")
        if slug is not None:
            found = [e for e in hits if e.iso_slug.casefold() == slug.casefold()]
            if not found:
                raise NotFoundError(f"BASECOL has no {slug} target for {molecule}; targets: "
                                    + ", ".join(e.iso_slug or e.formula for e in hits))
            hits = found
        return hits

    def find(
        self, molecule: str, isotopologue: str | None = None, dataset: str | None = None,
        spin_isomer: str | None = None,
    ) -> Isotopologue:
        """The catalogue entry of a target (used by ``search`` and ``resolve``).

        Parameters
        ----------
        molecule : str
            Molecule or atom (``"CO+"``, ``"HCN"``); case is ignored if nothing matches
            exactly.
        isotopologue : str or None, optional
            Iso slug; default: any.
        dataset : None
            Not used: the sets of a target are chosen by :meth:`select`.
        spin_isomer : None
            BASECOL targets have no spin isomers (``"none"`` is accepted).

        Returns
        -------
        Isotopologue
            The target (``dataset = "recommended"``).

        Raises
        ------
        NotFoundError
            If BASECOL has no such target, or a spin isomer is requested.
        """
        slug = self._no_spin_isomer(isotopologue, spin_isomer)
        return self._targets(molecule, slug)[0]

    @staticmethod
    def _no_spin_isomer(isotopologue: str | None, spin_isomer: str | None) -> str | None:
        """The iso slug of a request; raise :class:`NotFoundError` if it names a spin isomer."""
        slug, prefix = split_spin_isomer(isotopologue)
        if prefix or parse_spin_isomer(spin_isomer):
            raise NotFoundError("BASECOL targets have no spin isomers")
        return slug

    def knows(self, molecule: str) -> bool:
        """Whether BASECOL has the target (catalogue only, no request per set).

        Parameters
        ----------
        molecule : str
            Molecule or atom.

        Returns
        -------
        bool
            True if the catalogue has the target.
        """
        return bool(super().list_species(molecule))

    def search(self, query: str) -> list[Isotopologue]:
        """Targets matching a molecule or iso slug (no request per target).

        Parameters
        ----------
        query : str
            Molecule (``"HCN"``) or iso slug (``"12C-16O_p"``).

        Returns
        -------
        list of Isotopologue
            The matching catalogue entries (not the sets); empty if nothing matches.
        """
        hits = super().list_species(query)
        if hits:
            return hits
        comp = slug_composition(query)
        if comp is None:
            return []
        key = query.strip().casefold()
        return [e for e in self.catalogue() if e.iso_slug.casefold() == key
                and formula_composition(e.molecule) == comp]

    # ------------------------------------------------------------ sets
    def _entries(self, target: Isotopologue, refresh: bool = False) -> list[dict]:
        """Search results of a target: all sets, also old versions and hidden sets.

        Raises
        ------
        DownloadError
            If an entry is not a dict with the keys that this backend reads (the API may
            have changed).
        """
        entries = client.search_target(target.formula, self.cache_dir, refresh)
        for entry in entries:
            try:
                keys = (entry["collisionID"], entry["isVisible"], entry["isLastVersion"], entry["isRecommended"])
            except (KeyError, TypeError, AttributeError) as exc:
                raise DownloadError(
                    f"BASECOL API {client.API_URL}collisions/search: unexpected data for {target.formula}: "
                    f"{exc!r} (the API may have changed)") from exc
            if not isinstance(keys[0], int):
                raise DownloadError(
                    f"BASECOL API {client.API_URL}collisions/search: unexpected data for {target.formula}: "
                    f"collisionID {keys[0]!r} is not an integer (the API may have changed)")
        return entries

    def _set(self, entry: dict, refresh: bool = False) -> BasecolSet:
        """The record of one set (one ``information`` request, cached)."""
        return basecol_set(entry, client.information(entry["collisionID"], self.cache_dir, refresh))

    def _target_sets(
        self, target: Isotopologue, all_versions: bool = False, refresh: bool = False, recommended: bool = False
    ) -> list[BasecolSet]:
        """The sets of one target (only current ones unless ``all_versions``).

        With ``recommended`` only recommended sets, and only for these the ``information``
        is requested.
        """
        entries = [e for e in self._entries(target, refresh)
                   if (all_versions or _is_current(e)) and (e["isRecommended"] or not recommended)]
        return [self._set(e, refresh) for e in entries]

    def list_sets(self, molecule: str, all_versions: bool = False, refresh: bool = False) -> list[BasecolSet]:
        """The collision sets of a target.

        One search request and one ``information`` request per set (both cached).

        Parameters
        ----------
        molecule : str
            Molecule or atom (``"HCN"``).
        all_versions : bool, optional
            Also old versions and hidden sets. Default: only current sets (visible and
            the last version).
        refresh : bool, optional
            Request the API again even if the cache is recent.

        Returns
        -------
        list of BasecolSet
            Sorted by LAMDA partner ID (sets with another collider last), then by ID.

        Raises
        ------
        NotFoundError
            If BASECOL has no such target.
        DownloadError
            If the API fails or answers something unexpected.
        """
        sets = [s for t in self._targets(molecule, refresh=refresh)
                for s in self._target_sets(t, all_versions, refresh)]
        return sorted(sets, key=_sort_key)

    def set_entries(self, molecule: str, all_versions: bool = False, refresh: bool = False) -> list[Isotopologue]:
        """The sets of a target as entries, like :meth:`list_species`, optionally with old versions.

        Parameters
        ----------
        molecule : str
            Molecule or atom.
        all_versions : bool, optional
            Also old versions and hidden sets.
        refresh : bool, optional
            Request the API again even if the cache is recent.

        Returns
        -------
        list of Isotopologue
            One entry per set, sorted as in :meth:`list_sets`; ``extra`` = ``set``,
            ``downloaded`` and ``newer`` (ID of the set that replaces an old version,
            else None).

        Raises
        ------
        NotFoundError
            If BASECOL has no such target.
        """
        out = []
        for target in self._targets(molecule, refresh=refresh):
            sets = self._target_sets(target, all_versions, refresh)
            for s in sorted(sets, key=_sort_key):
                iso = self._set_isotopologue(target, s)
                iso.extra["newer"] = next((o.id for o in sets if o.previous == s.id), None)
                out.append(iso)
        return out

    def _set_isotopologue(self, target: Isotopologue, s: BasecolSet) -> Isotopologue:
        """Entry of one set: the target with ``dataset`` = ID of the set."""
        iso = replace(target, dataset=str(s.id), version=s.version_date, extra={"set": s})
        iso.extra["downloaded"] = self.record_path(iso).is_file()
        return iso

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """The targets of BASECOL, or the current sets of one target.

        Parameters
        ----------
        molecule : str or None, optional
            Molecule or atom. None: the catalogue (one entry per target, no request per
            target).
        refresh : bool, optional
            Request the API again even if the cache is recent.

        Returns
        -------
        list of Isotopologue
            Without ``molecule`` the catalogue; with it one entry per current set
            (``dataset`` = ID, ``extra`` = ``set`` (:class:`~astrolinedata.basecol.sets.BasecolSet`),
            ``downloaded``). Empty if the molecule is unknown.
        """
        if molecule is None:
            return self.catalogue(refresh)
        if not super().list_species(molecule, refresh):
            return []
        return self.set_entries(molecule, refresh=refresh)

    def select(
        self,
        molecule: str,
        isotopologue: str | None = None,
        dataset: str | None = None,
        spin_isomer: str | None = None,
        all_isotopologues: bool = False,
    ) -> list[Isotopologue]:
        """The sets to download for a request (used by :func:`astrolinedata.api.download`).

        Only sets with a LAMDA collision partner can be selected.

        Parameters
        ----------
        molecule : str
            Molecule or atom.
        isotopologue : str or None, optional
            Iso slug of the target.
        dataset : str or None, optional
            None: all current, recommended sets. ``"all"``: all current sets. A list
            of IDs (``"384"``, ``"345,526"``): these sets, any version.
        spin_isomer : None
            BASECOL targets have no spin isomers (``"none"`` is accepted).
        all_isotopologues : bool, optional
            Not used (all targets of the molecule are selected anyway).

        Returns
        -------
        list of Isotopologue
            One entry per set, sorted by LAMDA partner ID, then by ID.

        Raises
        ------
        NotFoundError
            If the target is unknown, an ID is not a set of the target or its collider
            is not a LAMDA partner, ``dataset`` is not understood, or no set is left.
        """
        slug = self._no_spin_isomer(isotopologue, spin_isomer)
        targets = self._targets(molecule, slug)
        what = (str(dataset).strip().casefold() if dataset is not None else "recommended") or "recommended"
        if what in ("recommended", "all"):
            out = [self._set_isotopologue(t, s) for t in targets
                   for s in self._target_sets(t, recommended=what == "recommended") if s.partner_id is not None]
            if not out:
                raise NotFoundError(
                    f"BASECOL: {molecule} has no current{' recommended' if what == 'recommended' else ''} set "
                    f"with a LAMDA collision partner (see: astrolinedata list {self.name} {molecule})")
        else:
            out = self._select_ids(molecule, targets, dataset or "")
        return sorted(out, key=lambda i: _sort_key(i.extra["set"]))

    def _select_ids(self, molecule: str, targets: list[Isotopologue], dataset: str) -> list[Isotopologue]:
        """Entries of the sets named by IDs (``"384,526"``)."""
        tokens = [t.strip() for t in dataset.split(",")]
        if not all(t.isdigit() for t in tokens):
            raise NotFoundError(f"BASECOL: --dataset must be 'all' or set IDs such as 384,526 (got {dataset!r})")
        wanted = list(dict.fromkeys(int(t) for t in tokens))
        out: list[Isotopologue] = []
        for target in targets:
            for entry in self._entries(target):
                if entry["collisionID"] in wanted:
                    out.append(self._set_isotopologue(target, self._set(entry)))
        missing = [i for i in wanted if i not in {o.extra["set"].id for o in out}]
        if missing:
            raise NotFoundError(f"BASECOL: {molecule} has no set {', '.join(map(str, missing))} "
                                f"(see: astrolinedata list {self.name} {molecule} --all-versions)")
        for iso in out:
            s = iso.extra["set"]
            if s.partner_id is None:
                raise NotFoundError(f"BASECOL set {s.id} of {molecule} has the collider {s.partner}, "
                                    "which is not a LAMDA collision partner")
        return out

    # ------------------------------------------------------------ files
    def set_dir(self, iso: Isotopologue) -> Path:
        """Directory of the files of a set: ``<output_dir>/<molecule_dir>/<id>_<partner>``.

        Parameters
        ----------
        iso : Isotopologue
            A set entry (``extra["set"]``).

        Returns
        -------
        pathlib.Path
            The directory (not created here); ``<partner>`` is the LAMDA name of the
            collider as a directory name (``e``, ``p-H2``).
        """
        s: BasecolSet = iso.extra["set"]
        return self.output_dir / iso.molecule_dir / f"{s.id}_{molecule_dirname(s.partner)}"

    def record_path(self, iso: Isotopologue) -> Path:
        """The record of a downloaded set (``.json``) next to its directory (:meth:`set_dir`)."""
        directory = self.set_dir(iso)
        return directory.with_name(directory.name + ".json")

    # ------------------------------------------------------------ data flow
    def _urls(self, s: BasecolSet) -> dict[str, str]:
        """URLs of the original files of a set, by file key (see :data:`FILES`)."""
        return {
            "information": client.information_url(s.id),
            "rates": client.rates_url(s.id),
            "levels_target": client.levels_url(s.target_table),
            "levels_collider": client.levels_url(s.collider_table),
        }

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download the original BASECOL files of a set into :meth:`set_dir`.

        Only missing files are downloaded (all with ``force``), so that an interrupted
        download is completed by the next call. Each text file is read before it is
        stored; an answer that is not a BASECOL table (an HTML error page) is not stored.
        The record (``.json``) is written by :meth:`convert`.

        Parameters
        ----------
        iso : Isotopologue
            A set entry (from :meth:`select`).
        force : bool, optional
            Download all files again, also the ``information`` (not from the cache).
        nu_range : None
            Not used (a wavenumber range is not available for NLTE data).

        Raises
        ------
        DownloadError
            If a file cannot be fetched, is empty or is not a BASECOL table; files
            written before stay.
        """
        self._no_selection(nu_range, None)
        s: BasecolSet = iso.extra["set"]
        directory = self.set_dir(iso)
        urls = self._urls(s)
        todo = [key for key, name in FILES.items() if force or not (directory / name).is_file()]
        self._downloaded.discard(directory)
        if not todo:
            logger.info("%s %s: using downloaded files in %s", self.title, iso.name, directory)
            return
        self._downloaded.add(directory)
        fetch = {
            "information": lambda: json.dumps(client.information(s.id, self.cache_dir, refresh=force), indent=1),
            "rates": lambda: client.rates_text(s.id),
            "levels_target": lambda: client.levels_text(s.target_table),
            "levels_collider": lambda: client.levels_text(s.collider_table),
        }
        directory.mkdir(parents=True, exist_ok=True)
        for key in todo:
            logger.info("%s %s: downloading %s", self.title, iso.name, urls[key])
            with polite_download(urls[key], self.config.download_delay):
                text = fetch[key]()
            if not text.strip():
                raise DownloadError(f"BASECOL API {urls[key]}: empty answer (the API may have changed)")
            if key in _CHECKS:
                reader, what = _CHECKS[key]
                try:
                    reader(text)
                except ValueError as exc:
                    raise DownloadError(f"BASECOL API {urls[key]}: the answer is not a BASECOL {what} ({exc}); "
                                        "nothing stored (the API may have changed)") from exc
            path = directory / FILES[key]
            part = path.with_name(path.name + ".part")
            part.write_text(text, encoding="utf-8")
            part.replace(path)

    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Write the record (``.json``) of a downloaded set; the data files stay as downloaded.

        Parameters
        ----------
        iso : Isotopologue
            A set entry (from :meth:`select`).
        nu_range, smin : None
            Not available for NLTE data (ValueError otherwise).

        Returns
        -------
        pathlib.Path
            The record, :meth:`record_path`.

        Raises
        ------
        FileNotFoundError
            If a file of the set is missing (run the download first).
        """
        self._no_selection(nu_range, smin)
        s: BasecolSet = iso.extra["set"]
        directory = self.set_dir(iso)
        missing = [name for name in FILES.values() if not (directory / name).is_file()]
        if missing:
            raise FileNotFoundError(
                f"BASECOL set {s.id}: {', '.join(missing)} missing in {directory} "
                f"(run: astrolinedata download {iso.molecule} --db {self.name} --dataset {s.id})")
        meta = base_metadata(iso)
        meta.update(
            database=self.name, dataset=str(s.id), database_version=s.version_date,
            basecol={**asdict(s), "directory": directory.name, "urls": self._urls(s),
                     "date": self._download_date(iso)},
            references=[reference(k) for k in self.database_references] + [
                dataset_reference(f"basecol{s.id}_{i}", doi, f"BASECOL set {s.id}: {s.title}")
                for i, doi in enumerate(s.dois, 1)],
            files={"directory": directory.name},
        )
        path = self.record_path(iso)
        write_metadata(path, meta)
        logger.info("%s %s: wrote %s", self.title, iso.name, path)
        return path

    def _download_date(self, iso: Isotopologue) -> str:
        """Date of the download of a set's files (ISO 8601, UTC).

        Now if :meth:`download` fetched files of the set in this run; else the date of the
        existing record, or the time of the newest file of the set if there is no record.
        """
        directory = self.set_dir(iso)
        if directory in self._downloaded:
            return now_iso()
        try:
            old = json.loads(self.record_path(iso).read_text(encoding="utf-8"))
            date = (old.get("basecol") or {}).get("date")
            if isinstance(date, str) and date:
                return date
        except (OSError, ValueError, AttributeError):
            pass
        newest = max((directory / name).stat().st_mtime for name in FILES.values())
        return datetime.fromtimestamp(newest, timezone.utc).replace(microsecond=0).isoformat()

    def check_updates(self) -> list[UpdateInfo]:
        """Compare the downloaded sets with BASECOL (one search request per target).

        Returns
        -------
        list of UpdateInfo
            One item per downloaded set that is no longer current (``remote_version`` =
            ID of the set that replaces it, if there is one), and one item per current,
            recommended set with a LAMDA partner that a downloaded molecule has but
            that is not downloaded. One item, with the error, per target that could not
            be checked. Empty without local data (no network access then).
        """
        local = self.local_metadata()
        by_target: dict[tuple[str, str], list[tuple[Path, dict]]] = {}
        for path, meta in local:
            by_target.setdefault((meta.get("molecule", ""), meta.get("isotopologue") or ""), []).append((path, meta))
        out: list[UpdateInfo] = []
        for (molecule, slug), items in by_target.items():
            try:
                out.extend(self._target_updates(molecule, slug, items))
            except (DownloadError, NotFoundError) as exc:
                out.append(UpdateInfo(self.name, f"{self.title}: update check failed for {molecule}",
                                      species=[p.stem for p, _ in items], details=str(exc)))
        return out

    def _target_updates(self, molecule: str, slug: str, items: list[tuple[Path, dict]]) -> list[UpdateInfo]:
        """Updates of the downloaded sets of one target (see :meth:`check_updates`)."""
        entries: list[dict] = []
        for target in self._targets(molecule, slug, refresh=True):
            entries.extend(self._entries(target, refresh=True))
        by_id = {e["collisionID"]: e for e in entries}
        local_ids = {int((meta.get("basecol") or {}).get("id", meta.get("dataset"))): (path, meta)
                     for path, meta in items}
        current = [self._set(e) for e in entries if _is_current(e) and e["isRecommended"]]
        out: list[UpdateInfo] = []
        replaced: set[int] = set()
        for set_id, (path, meta) in local_ids.items():
            entry = by_id.get(set_id)
            if entry is not None and _is_current(entry):
                continue
            newer = next((c.id for c in current if c.previous == set_id), None)
            if newer is not None:
                replaced.add(newer)
            old = meta.get("database_version")
            if entry is None:
                title = f"{self.title} set {set_id} ({molecule}) not found any more"
            elif newer is None:
                title = f"{self.title} set {set_id} ({molecule}) is no longer current"
            else:
                title = f"{self.title} set {set_id} ({molecule}) is replaced by set {newer}"
            out.append(UpdateInfo(self.name, title, species=[path.stem], local_version=old,
                                  remote_version=None if newer is None else str(newer)))
        for s in current:
            if s.partner_id is not None and s.id not in local_ids and s.id not in replaced:
                out.append(UpdateInfo(
                    self.name, f"{self.title} {molecule}: new recommended set {s.id} ({s.partner}, {s.scheme}), "
                    "not downloaded", date=s.version_date, remote_version=str(s.id)))
        return out
