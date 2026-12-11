"""Common interface of all database backends.

This module defines the abstract base class :class:`Backend`, which every database
backend (HITRAN, ExoMol, ...) implements, the exceptions :class:`NotFoundError` and
:class:`DatasetChoiceError`, the update-report record :class:`UpdateInfo` and the
mapping :data:`FORMAT_FILES` from output format to the files written.

Directory layout (see :class:`~astrolinedata.config.Config`):

* raw downloads: ``<cache_dir>/<database>/`` (:attr:`Backend.cache_dir`), disposable;
* converted files: ``<output_dir>/<database>/<molecule>/<iso_slug>__<dataset>.<ext>``
  (:attr:`Backend.output_dir`, :meth:`Backend.output_paths`).
"""

from __future__ import annotations

import math
import shutil
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

from ..config import Config
from ..log import logger, new_log_path
from ..metadata import read_metadata, write_kv, write_metadata
from ..species import (
    Isotopologue,
    formula_composition,
    molecule_matches,
    molecule_matches_casefold,
    slug_composition,
)


class NotFoundError(LookupError):
    """Molecule, isotopologue or dataset not found in a database.

    Raised by :meth:`Backend.find` and the backends' lookup methods. The message names
    what was not found and, where possible, what is available.
    """


class TooLargeError(RuntimeError):
    """A dataset has more transitions than the configured limit.

    Raised before a download (ExoMol: ``Config.exomol_max_transitions``). The message
    gives the size and how to proceed: a wavenumber range or ``allow_large``.
    """


#: A wavenumber range ``(numin, numax)`` [cm-1]; ``numax`` may be ``math.inf``.
NuRange = tuple[float, float]


def make_nu_range(numin: float | None = None, numax: float | None = None) -> NuRange | None:
    """Check a wavenumber selection and return it as ``(numin, numax)``.

    Parameters
    ----------
    numin, numax : float or None, optional
        Lower and upper limit [cm-1]. A missing limit means 0 or no upper limit.

    Returns
    -------
    tuple of float or None
        ``(numin, numax)`` with ``numax = math.inf`` if not given; None if neither
        limit is given (no selection).

    Raises
    ------
    ValueError
        If ``numin < 0`` or ``numax <= numin``.
    """
    if numin is None and numax is None:
        return None
    lo = 0.0 if numin is None else float(numin)
    hi = math.inf if numax is None else float(numax)
    if lo < 0 or not hi > lo:
        raise ValueError(f"wavenumber range needs 0 <= numin < numax (got {lo:g}, {hi:g})")
    return lo, hi


def nu_range_suffix(nu_range: NuRange | None) -> str:
    """File-name suffix of a wavenumber selection, e.g. ``"__0-2000"``.

    ``""`` without a selection; an open upper limit is written as ``inf``
    (``"__1000-inf"``).
    """
    if nu_range is None:
        return ""
    lo, hi = nu_range
    return f"__{lo:.10g}-{'inf' if math.isinf(hi) else format(hi, '.10g')}"


def nu_range_metadata(nu_range: NuRange | None) -> list | None:
    """The selection as stored in the metadata: ``[numin, numax]`` (None = open), or None."""
    if nu_range is None:
        return None
    lo, hi = nu_range
    return [lo, None if math.isinf(hi) else hi]


def make_smin(smin: float | None) -> float | None:
    """Check an intensity cutoff and return it as float (None = no cutoff).

    ``smin`` is the lowest line intensity S to keep [cm-1/(molecule cm-2)] at the HITRAN
    reference temperature 296 K, compared with the S column of the ``.par`` file as
    the database gives it (HITRAN: scaled with the natural abundance; ExoMol: not
    scaled).

    Raises
    ------
    ValueError
        If ``smin`` is not a positive finite number.
    """
    if smin is None:
        return None
    value = float(smin)
    if not (value > 0 and math.isfinite(value)):
        raise ValueError(f"smin must be a positive number (got {smin!r})")
    return value


def selection_suffix(nu_range: NuRange | None = None, smin: float | None = None) -> str:
    """File-name suffix of a selection: :func:`nu_range_suffix` plus ``"__Smin<smin>"``.

    For example ``"__0-2000__Smin1e-29"``; ``""`` without a selection.
    """
    suffix = nu_range_suffix(nu_range)
    if smin is not None:
        suffix += f"__Smin{smin:.4g}"
    return suffix


def describe_selection(nu_range: NuRange | None = None, smin: float | None = None) -> str:
    """A selection in words for messages, e.g. ``"in 0-2000 cm-1 with S(296 K) >= 1e-29"``."""
    parts = []
    if nu_range is not None:
        parts.append(f"in {nu_range_suffix(nu_range)[2:]} cm-1")
    if smin is not None:
        parts.append(f"with S(296 K) >= {smin:.4g}")
    return " ".join(parts)


def tabulated_pf_on_grid(
    t_native: Sequence[float], q_native: Sequence[float], grid: Sequence[float]
) -> tuple[list[float], list[float]]:
    """Interpolate a tabulated Q(T) linearly onto the grid temperatures in its range.

    Used for the HITRAN q files and the ExoMol ``.pf`` files (both in 1 K steps as a
    rule, so grid temperatures on whole kelvins get the tabulated values unchanged).
    Nothing is extrapolated: grid points outside ``[t_native[0], t_native[-1]]`` are
    left out.

    Parameters
    ----------
    t_native, q_native : sequence of float
        Tabulated temperatures [K] (increasing) and partition function.
    grid : sequence of float
        Requested temperatures [K] (``Config.pf_grid()``).

    Returns
    -------
    temperatures, q : list of float
        The grid temperatures within the tabulated range and Q at them (may be empty).
    """
    t_native = np.asarray(t_native, dtype=float)
    temps = [float(t) for t in grid if t_native[0] <= t <= t_native[-1]]
    return temps, [float(v) for v in np.interp(temps, t_native, np.asarray(q_native, dtype=float))]


#: Data files written per output format (``Config.output_format``: ``"par"``, ``"fits"``,
#: ``"both"`` or ``"fits-reduced"``), as file extensions. The ``.json`` metadata is always
#: written in addition. ``par``: line list, partition function and ``key = value``
#: metadata; ``fits``: one FITS file per isotopologue; ``fits-reduced``: one FITS file with
#: only the LINES columns ProDiMo needs (``<name>.red.fits``).
FORMAT_FILES = {
    "par": ("par", "pf", "kv"),
    "fits": ("fits",),
    "both": ("par", "pf", "kv", "fits"),
    "fits-reduced": ("red.fits",),
}
_DATA_FILES = ("par", "pf", "kv", "fits", "red.fits")
#: The file groups that a format is made of; the first file of a group is its data file.
_FORMAT_GROUPS = {"par": ("par", "pf", "kv"), "fits": ("fits",), "fits-reduced": ("red.fits",)}


def format_name(files) -> str:
    """Name of the output format of a set of data files.

    Parameters
    ----------
    files : iterable of str
        File extensions (``"par"``, ``"pf"``, ``"kv"``, ``"fits"``, ``"red.fits"``).

    Returns
    -------
    str
        A name of :data:`FORMAT_FILES`, or several joined by ``+`` for combinations
        that have no name of their own, e.g. ``"par+fits-reduced"``,
        ``"both+fits-reduced"``; ``""`` if no group is complete.
    """
    present = set(files)
    parts = [group for group, exts in _FORMAT_GROUPS.items() if set(exts) <= present]
    if "par" in parts and "fits" in parts:
        parts = ["both"] + [p for p in parts if p not in ("par", "fits")]
    return "+".join(parts)


class DatasetChoiceError(NotFoundError):
    """Several datasets exist and none is recommended: the user has to choose one.

    Raised by :meth:`Backend.find` when no dataset was given and the database has no
    default for the isotopologue. It is a subclass of :class:`NotFoundError`.

    Parameters
    ----------
    message : str
        Error message, usually including a formatted list of the datasets.
    options : list
        The available datasets, objects with ``name`` and ``description`` attributes
        (for ExoMol: :class:`~astrolinedata.backends.exomol.DatasetInfo`).

    Attributes
    ----------
    options : list
        The available datasets, as passed to the constructor.
    """

    def __init__(self, message: str, options: list):
        super().__init__(message)
        self.options = options


@dataclass
class UpdateInfo:
    """One item of an update report.

    Returned by :meth:`Backend.check_updates`. An item reports either a remote change
    (new edition, new dataset version, news entry, different recommended dataset) or a
    problem during the check (e.g. a page that could not be read); in the latter case
    ``title`` says so and ``details`` holds the error.

    Attributes
    ----------
    database : str
        Name of the database (``"hitran"``, ``"exomol"``).
    title : str
        One-line description of the change.
    date : str or None
        Date of the change as given by the database, e.g. ``"2026-09"`` (HITRAN news
        entry) or the remote dataset version ``"20261107"`` (ExoMol); None if unknown.
    details : str
        Longer description (e.g. the text of a HITRAN news entry); empty if none.
    species : list of str
        Local files affected, as ``<iso_slug>__<dataset>`` names. May be empty, e.g. for
        a HITRAN news entry that could not be matched to a local molecule.
    local_version : str or None
        Version of the local data, if known.
    remote_version : str or None
        Version of the remote data, if known.
    """

    database: str
    title: str
    date: str | None = None  # e.g. "2026-09" or "20261107"
    details: str = ""
    species: list[str] = field(default_factory=list)  # affected local files (names)
    local_version: str | None = None
    remote_version: str | None = None


class Backend(ABC):
    """A database such as HITRAN or ExoMol.

    Raw downloads go to ``config.cache_for(name)``; converted files go to
    ``config.output_for(name)/<molecule>/<iso_slug>__<dataset>.<ext>`` with the
    extensions of ``config.output_format`` (see :data:`FORMAT_FILES`) plus ``.json``.

    A backend's ``convert()`` writes the ``.par`` and ``.pf`` files and the metadata,
    then calls :meth:`_write_outputs`, which writes the configured format.

    Parameters
    ----------
    config : Config
        Configuration (:class:`~astrolinedata.config.Config`): directories, partition
        function grid, output format, verbosity.

    Attributes
    ----------
    name : str
        Database name in lower case (class attribute, e.g. ``"hitran"``). It names the
        cache and output directories, is the key in
        :data:`~astrolinedata.backends.BACKENDS` and must equal the ``database`` field
        of the metadata written by :meth:`convert` (:meth:`local_metadata` filters on
        it).
    config : Config
        The configuration passed to the constructor.

    Notes
    -----
    To add a database, subclass :class:`Backend`, set :attr:`name`, register the class
    in :data:`~astrolinedata.backends.BACKENDS` and implement the abstract methods:

    * :meth:`catalogue`: all isotopologues of the database as
      :class:`~astrolinedata.species.Isotopologue` records (``database`` = :attr:`name`,
      ``iso_slug`` in ExoMol style as the shared identifier, ``dataset``, and whatever
      else is known). :meth:`molecules`, :meth:`list_species` and :meth:`search` are
      built on it and may be overridden.
    * :meth:`find`: resolve a user request (molecule, isotopologue, dataset) to one
      record, with sensible defaults; raise :class:`NotFoundError` or
      :class:`DatasetChoiceError`.
    * :meth:`download`: fetch the raw data into :attr:`cache_dir`; do nothing if it is
      already there, unless ``force``; raise :class:`~astrolinedata.net.DownloadError`
      on failure.
    * :meth:`convert`: from the cached raw data, write the 160-character ``.par`` line
      list and the ``.pf`` partition function (count header, then ``T [K]  Q(T)``) to
      the paths from :meth:`output_paths`, build the metadata (start from
      :func:`~astrolinedata.metadata.base_metadata`), then call :meth:`_write_outputs`
      with the temperatures and Q values and return its result (the ``.json`` path).
      The ``.par`` and ``.pf`` must come from the same source (same g_i convention).
    * :meth:`check_updates`: compare the remote database with the local metadata
      (:meth:`local_metadata`) and return :class:`UpdateInfo` items.

    :meth:`fetch` (download, then convert) is what the high-level API calls.

    Files written per isotopologue, by output format (``config.output_format``):

    * ``par`` (default): ``.par``, ``.pf``, ``.kv``, ``.json``
    * ``fits``: ``.fits``, ``.json``
    * ``both``: ``.par``, ``.pf``, ``.kv``, ``.fits``, ``.json``

    Backends may write extra files next to them and list them in ``meta["files"]``
    (ExoMol: the ``.def.json``).
    """

    name: str = ""
    #: ``"lines"`` (line lists: HITRAN, ExoMol) or ``"nlte"`` (levels, Einstein A and
    #: collision rates in the LAMDA format: LAMDA, EMAA).
    kind: str = "lines"

    def __init__(self, config: Config):
        self.config = config

    # ------------------------------------------------------------------ paths
    @property
    def cache_dir(self) -> Path:
        """Raw-data cache directory of this database, ``config.cache_for(name)``.

        Returns
        -------
        pathlib.Path
            The directory (not created here).
        """
        return self.config.cache_for(self.name)

    @property
    def output_dir(self) -> Path:
        """Directory of the converted files of this database, ``config.output_for(name)``.

        Returns
        -------
        pathlib.Path
            The directory (not created here).
        """
        return self.config.output_for(self.name)

    def log_path(self, tag: str) -> Path | None:
        """Log file for captured third-party output (None in verbose mode).

        Parameters
        ----------
        tag : str
            Short label that becomes part of the file name, e.g. ``"download_<name>"``.

        Returns
        -------
        pathlib.Path or None
            A new path ``<cache_dir>/logs/<YYYYmmdd-HHMMSS>_<tag>.log`` (the file and
            directory are not created here), or None if ``config.verbose`` is set, so
            that third-party output goes to the terminal.
        """
        if self.config.verbose:
            return None
        return new_log_path(self.cache_dir / "logs", tag)

    def output_paths(
        self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None
    ) -> dict[str, Path]:
        """Paths of all possible output files of one isotopologue.

        Parameters
        ----------
        iso : Isotopologue
            The isotopologue (:class:`~astrolinedata.species.Isotopologue`).
        nu_range : tuple of float or None, optional
            Wavenumber selection (:func:`make_nu_range`).
        smin : float or None, optional
            Intensity cutoff (:func:`make_smin`). A selection is added to the file
            names (:func:`selection_suffix`, e.g.
            ``12C-1H3__AYYJ__0-2000__Smin1e-29.par``), so it never overwrites the
            full line list.

        Returns
        -------
        dict of str to pathlib.Path
            Path per extension (``"par"``, ``"pf"``, ``"json"``, ``"kv"``, ``"fits"``,
            ``"red.fits"``):
            ``<output_dir>/<molecule_dir>/<iso_slug>__<dataset>.<ext>``, where
            ``molecule_dir`` is the molecule with charges written as ``_p``/``_m``.
            Nothing is created; which files are written depends on the output format
            (:data:`FORMAT_FILES`).
        """
        name = iso.name + selection_suffix(nu_range, smin)
        directory = self.output_dir / iso.molecule_dir
        return {ext: directory / f"{name}.{ext}" for ext in ("par", "pf", "json", "kv", "fits", "red.fits")}

    @staticmethod
    def _existing_outputs(paths: dict[str, Path]) -> frozenset[str]:
        """Data files (``par``, ``pf``, ``kv``, ``fits``, ``red.fits``) that exist before a conversion.

        Backends call this before they write the ``.par`` file and pass the result to
        :meth:`_write_outputs`, so that files of an earlier download are kept.

        Parameters
        ----------
        paths : dict of str to pathlib.Path
            The output paths (:meth:`output_paths`).

        Returns
        -------
        frozenset of str
            The extensions of the files that exist.
        """
        return frozenset(ext for ext in _DATA_FILES if paths[ext].is_file())

    def _write_outputs(
        self,
        paths: dict[str, Path],
        meta: dict,
        temperatures: Sequence[float],
        q_values: Sequence[float],
        existing: frozenset[str] = frozenset(),
    ) -> Path:
        """Write the configured output format from the .par/.pf files just written.

        Sets ``meta["output_format"]`` and ``meta["files"]`` (backend entries already in
        ``meta["files"]``, e.g. ExoMol ``def``, are kept), writes the ``.fits``
        (adding ``meta["fits_format_version"]``) and/or ``.kv`` file, deletes the data
        files not in the format (the intermediate ``.par``/``.pf`` for ``fits``), then
        writes the ``.json`` and returns its path.

        Files of another format that existed before the conversion (``existing``) are
        not deleted: they are written again from the same data, and the output format
        becomes the combination (:func:`format_name`, e.g. ``both`` or
        ``par+fits-reduced``). So ``--format fits`` after a ``.par`` download (or
        ``--format par`` after a FITS download) adds the new file and keeps the old one.
        """
        keep = set(FORMAT_FILES[self.config.output_format])
        for exts in _FORMAT_GROUPS.values():
            if exts[0] in existing and not set(exts) <= keep:
                logger.info("keeping the existing .%s of an earlier download", exts[0])
                keep |= set(exts)
        fmt = format_name(keep)
        meta["output_format"] = fmt
        meta["files"] = {
            **{ext: paths[ext].name for ext in (*_DATA_FILES, "json") if ext in keep or ext == "json"},
            **meta.get("files", {}),
        }
        if "fits" in keep or "red.fits" in keep:
            from ..formats.fits import FITS_FORMAT_VERSION, write_fits

            meta["fits_format_version"] = FITS_FORMAT_VERSION
            if "fits" in keep:
                write_fits(paths["fits"], paths["par"], temperatures, q_values, meta)
            if "red.fits" in keep:
                write_fits(paths["red.fits"], paths["par"], temperatures, q_values, meta, reduced=True)
        if "kv" in keep:
            write_kv(paths["kv"], meta)
        for ext in _DATA_FILES:
            if ext not in keep:
                paths[ext].unlink(missing_ok=True)
        write_metadata(paths["json"], meta)
        return paths["json"]

    # -------------------------------------------------------------- catalogue
    @abstractmethod
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """All isotopologues available in the database.

        Implementations read the database's species list (usually a cached remote
        page or file, so the first call may need network access) and keep the result
        in memory.

        Parameters
        ----------
        refresh : bool, optional
            Fetch the remote list again instead of using the cached copy.

        Returns
        -------
        list of Isotopologue
            One :class:`~astrolinedata.species.Isotopologue` per isotopologue (and
            dataset), in the order of the database.

        Raises
        ------
        astrolinedata.net.DownloadError
            If the list cannot be fetched and no cached copy exists, or contains no
            entries.
        """

    def molecules(self, refresh: bool = False) -> list[str]:
        """Names of all molecules in the database.

        Parameters
        ----------
        refresh : bool, optional
            Passed to :meth:`catalogue`.

        Returns
        -------
        list of str
            The distinct ``molecule`` values of :meth:`catalogue`, in catalogue order.
        """
        seen: dict[str, None] = {}
        for iso in self.catalogue(refresh):
            seen.setdefault(iso.molecule, None)
        return list(seen)

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Isotopologues of one molecule, or of all molecules.

        The molecule is matched exactly against the catalogue formula, ignoring the
        charge notation (``NO+`` matches ``NO_p``); if nothing matches, the match is
        repeated ignoring case.

        Parameters
        ----------
        molecule : str or None, optional
            Molecule formula as used by the database. None lists all isotopologues.
        refresh : bool, optional
            Passed to :meth:`catalogue`.

        Returns
        -------
        list of Isotopologue
            Matching catalogue entries; empty if the molecule is unknown.
        """
        entries = self.catalogue(refresh)
        if molecule is None:
            return entries
        hits = [e for e in entries if molecule_matches(molecule, e.molecule)]
        if not hits:
            hits = [e for e in entries if molecule_matches_casefold(molecule, e.molecule)]
        return hits

    def knows(self, molecule: str) -> bool:
        """Whether the database has the molecule (name as in the catalogue, see :meth:`list_species`).

        Subclasses override this if :meth:`list_species` is expensive (BASECOL: one
        request per set).

        Parameters
        ----------
        molecule : str
            Molecule formula or name.

        Returns
        -------
        bool
            True if :meth:`list_species` finds entries.
        """
        return bool(self.list_species(molecule))

    def search(self, query: str) -> list[Isotopologue]:
        """Isotopologues matching a molecule (formula/name) or an iso slug (``29Si-16O``).

        The query is first passed to :meth:`list_species`. If that finds nothing and
        the query is an iso slug, the molecules with the same element composition are
        searched for isotopologues with that slug (ignoring case).

        Parameters
        ----------
        query : str
            Molecule (e.g. ``"SiO"``) or iso slug (e.g. ``"29Si-16O"``).

        Returns
        -------
        list of Isotopologue
            Matching entries; empty if nothing matches.
        """
        hits = self.list_species(query)
        if hits:
            return hits
        comp = slug_composition(query)
        if comp is None:
            return []
        key = query.strip().casefold()
        out: list[Isotopologue] = []
        for molecule in self.molecules():
            if formula_composition(molecule) == comp:
                out.extend(e for e in self.list_species(molecule) if e.iso_slug.casefold() == key)
        return out

    @abstractmethod
    def find(
        self, molecule: str, isotopologue: str | int | None = None, dataset: str | None = None
    ) -> Isotopologue:
        """Resolve one isotopologue (default: the main isotopologue / recommended dataset).

        Parameters
        ----------
        molecule : str
            Molecule as known to the database.
        isotopologue : str or int or None, optional
            Isotopologue, e.g. an iso slug (``"13C-16O"``) or a database-specific id.
            None selects the backend's default (e.g. the main isotopologue).
        dataset : str or None, optional
            Dataset / line-list name. None selects the backend's default (e.g. the
            recommended dataset).

        Returns
        -------
        Isotopologue
            The selected :class:`~astrolinedata.species.Isotopologue`, ready for
            :meth:`download`, :meth:`convert` or :meth:`fetch`.

        Raises
        ------
        NotFoundError
            If the molecule, isotopologue or dataset is not in the database.
        DatasetChoiceError
            If no dataset was given and the backend cannot choose one.
        """

    # -------------------------------------------------------------- data flow
    @abstractmethod
    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download the raw data of ``iso`` into the cache.

        Implementations store the raw data below :attr:`cache_dir` and do nothing if
        it is already cached, unless ``force`` is set.

        Parameters
        ----------
        iso : Isotopologue
            Isotopologue from :meth:`find`.
        force : bool, optional
            Download again even if the data is cached.
        nu_range : tuple of float or None, optional
            Wavenumber selection (:func:`make_nu_range`). A backend may download only
            the raw data needed for it (ExoMol: the transition files of the range) or
            everything (HITRAN).

        Raises
        ------
        astrolinedata.net.DownloadError
            If the download fails or is incomplete.
        """

    @abstractmethod
    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Convert cached raw data to the common format. Returns the .json path.

        Implementations write the ``.par`` and ``.pf`` files to :meth:`output_paths`,
        build the metadata and call :meth:`_write_outputs`, which writes the files of
        the configured output format (:data:`FORMAT_FILES`) and the ``.json``.

        Parameters
        ----------
        iso : Isotopologue
            Isotopologue whose raw data has been downloaded with :meth:`download`.
        nu_range : tuple of float or None, optional
            Wavenumber selection: only lines with ``numin <= nu <= numax`` are written,
            to the file names of :meth:`output_paths` with this range; the metadata
            records it as ``nu_range``.
        smin : float or None, optional
            Intensity cutoff (:func:`make_smin`): only lines with S(296 K) >= ``smin``
            are written; the file names get it too and the metadata records it as
            ``smin``.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the raw data is not in the cache.
        """

    def fetch(
        self,
        iso: Isotopologue,
        force: bool = False,
        nu_range: NuRange | None = None,
        smin: float | None = None,
    ) -> Path:
        """Download (if needed) and convert. Returns the .json metadata path.

        Calls :meth:`download` and then :meth:`convert`. If the output format includes
        FITS and the backend writes line lists (:attr:`kind` ``"lines"``; NLTE data
        have no FITS output), the availability of astropy is checked first, so that a
        missing dependency does not fail only after a long download.

        Parameters
        ----------
        iso : Isotopologue
            Isotopologue from :meth:`find`.
        force : bool, optional
            Download again even if the raw data is cached.
        nu_range : tuple of float or None, optional
            Wavenumber selection (:func:`make_nu_range`), passed to :meth:`download`
            and :meth:`convert`.
        smin : float or None, optional
            Intensity cutoff (:func:`make_smin`), passed to :meth:`convert`.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        ImportError
            If FITS output is configured for a line list and astropy is not installed.
        """
        if self.kind == "lines" and any(ext.endswith("fits") for ext in FORMAT_FILES[self.config.output_format]):
            from ..formats.fits import _require_astropy

            _require_astropy()  # fail before a long download/conversion
        self.download(iso, force=force, nu_range=nu_range)
        return self.convert(iso, nu_range=nu_range, smin=smin)

    # ---------------------------------------------------------------- library
    def local_metadata(self) -> list[tuple[Path, dict]]:
        """Metadata of all converted isotopologues of this database.

        Reads every ``<output_dir>/*/*.json`` file (except ``*.def.json``) whose
        ``database`` field equals :attr:`name`. Files that cannot be read are skipped
        with a warning. Other JSON files in these directories (no JSON object, e.g. the
        list in a ``references_review.json`` of pylamda) are not metadata and are
        skipped.

        Returns
        -------
        list of tuple (pathlib.Path, dict)
            ``(path, metadata)`` pairs sorted by path; empty if the output directory
            does not exist.
        """
        out = []
        if not self.output_dir.is_dir():
            return out
        for path in sorted(self.output_dir.glob("*/*.json")):
            if path.name.endswith(".def.json"):
                continue
            try:
                meta = read_metadata(path)
            except (OSError, ValueError) as exc:
                logger.warning("cannot read %s: %s", path, exc)
                continue
            if isinstance(meta, dict) and meta.get("database") == self.name:
                out.append((path, meta))
        return out

    @abstractmethod
    def check_updates(self) -> list[UpdateInfo]:
        """Report remote changes since the local data was downloaded.

        Implementations compare the remote database (network access) with the local
        metadata from :meth:`local_metadata`. The backends of this package return an
        empty list without contacting the server when there is no local data.

        Returns
        -------
        list of UpdateInfo
            One :class:`UpdateInfo` per change found (or per problem during the check).
        """

    def clear_cache(self) -> None:
        """Delete the raw-data cache of this database (converted files are kept).

        Removes :attr:`cache_dir` with all its contents, if it exists.
        """
        if self.cache_dir.is_dir():
            shutil.rmtree(self.cache_dir)
            logger.info("removed cache %s", self.cache_dir)
