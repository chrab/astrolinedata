"""Common interface of all database backends."""

from __future__ import annotations

import shutil
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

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
    """Molecule, isotopologue or dataset not found in a database."""


#: output files per format (the .json metadata is always written)
FORMAT_FILES = {"par": ("par", "pf", "kv"), "fits": ("fits",), "both": ("par", "pf", "kv", "fits")}
_DATA_FILES = ("par", "pf", "kv", "fits")


class DatasetChoiceError(NotFoundError):
    """Several datasets exist and none is recommended: the user has to choose one.

    ``options`` holds the available datasets (objects with ``name`` and ``description``).
    """

    def __init__(self, message: str, options: list):
        super().__init__(message)
        self.options = options


@dataclass
class UpdateInfo:
    """One item of an update report."""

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
    """

    name: str = ""

    def __init__(self, config: Config):
        self.config = config

    # ------------------------------------------------------------------ paths
    @property
    def cache_dir(self) -> Path:
        return self.config.cache_for(self.name)

    @property
    def output_dir(self) -> Path:
        return self.config.output_for(self.name)

    def log_path(self, tag: str) -> Path | None:
        """Log file for captured third-party output (None in verbose mode)."""
        if self.config.verbose:
            return None
        return new_log_path(self.cache_dir / "logs", tag)

    def output_paths(self, iso: Isotopologue) -> dict[str, Path]:
        stem = self.output_dir / iso.molecule_dir / iso.name
        return {ext: stem.with_name(f"{iso.name}.{ext}") for ext in ("par", "pf", "json", "kv", "fits")}

    def _write_outputs(
        self,
        paths: dict[str, Path],
        meta: dict,
        temperatures: Sequence[float],
        q_values: Sequence[float],
    ) -> Path:
        """Write the configured output format from the .par/.pf files just written.

        ``meta["files"]`` may hold extra files of the backend (e.g. ExoMol ``def``);
        the data files are added here. Files of other formats left over from an
        earlier conversion are removed, so the directory matches the metadata.
        Returns the .json path.
        """
        fmt = self.config.output_format
        keep = FORMAT_FILES[fmt]
        meta["output_format"] = fmt
        meta["files"] = {
            **{ext: paths[ext].name for ext in ("par", "pf", "json", "kv", "fits") if ext in keep or ext == "json"},
            **meta.get("files", {}),
        }
        if "fits" in keep:
            from ..formats.fits import FITS_FORMAT_VERSION, write_fits

            meta["fits_format_version"] = FITS_FORMAT_VERSION
            write_fits(paths["fits"], paths["par"], temperatures, q_values, meta)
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
        """All isotopologues available in the database."""

    def molecules(self, refresh: bool = False) -> list[str]:
        seen: dict[str, None] = {}
        for iso in self.catalogue(refresh):
            seen.setdefault(iso.molecule, None)
        return list(seen)

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        entries = self.catalogue(refresh)
        if molecule is None:
            return entries
        hits = [e for e in entries if molecule_matches(molecule, e.molecule)]
        if not hits:
            hits = [e for e in entries if molecule_matches_casefold(molecule, e.molecule)]
        return hits

    def search(self, query: str) -> list[Isotopologue]:
        """Isotopologues matching a molecule (formula/name) or an iso slug (``29Si-16O``)."""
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
        """Resolve one isotopologue (default: the main isotopologue / recommended dataset)."""

    # -------------------------------------------------------------- data flow
    @abstractmethod
    def download(self, iso: Isotopologue, force: bool = False) -> None:
        """Download the raw data of ``iso`` into the cache."""

    @abstractmethod
    def convert(self, iso: Isotopologue) -> Path:
        """Convert cached raw data to the common format. Returns the .json path."""

    def fetch(self, iso: Isotopologue, force: bool = False) -> Path:
        """Download (if needed) and convert. Returns the .json metadata path."""
        if "fits" in FORMAT_FILES[self.config.output_format]:
            from ..formats.fits import _require_astropy

            _require_astropy()  # fail before a long download/conversion
        self.download(iso, force=force)
        return self.convert(iso)

    # ---------------------------------------------------------------- library
    def local_metadata(self) -> list[tuple[Path, dict]]:
        """Metadata of all converted isotopologues of this database."""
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
            if meta.get("database") == self.name:
                out.append((path, meta))
        return out

    @abstractmethod
    def check_updates(self) -> list[UpdateInfo]:
        """Report remote changes since the local data was downloaded."""

    def clear_cache(self) -> None:
        """Delete the raw-data cache of this database (converted files are kept)."""
        if self.cache_dir.is_dir():
            shutil.rmtree(self.cache_dir)
            logger.info("removed cache %s", self.cache_dir)
