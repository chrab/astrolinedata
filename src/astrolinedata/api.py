"""High-level functions (used by the CLI and from scripts/notebooks).

Example::

    import astrolinedata as ald

    ald.search("SiO")
    ald.download("CO")                       # HITRAN, main isotopologue
    ald.download("CO", 2)                    # HITRAN local id -> HITRAN
    ald.download("SiO", "28Si-16O")          # iso slug -> ExoMol, recommended dataset
    ald.download("SiO", "28Si-16O", dataset="EBJT")
    ald.download("CO", output_format="fits")  # one .fits file instead of .par/.pf/.kv
    for meta in ald.local_species():
        print(meta["database"], meta["isotopologue"], meta["n_lines"])
"""

from __future__ import annotations

import dataclasses
import os
import re
from pathlib import Path

from .backends import BACKENDS, Backend, DatasetChoiceError, NotFoundError, UpdateInfo, get_backend
from .backends.exomol import DatasetInfo
from .config import Config, load_config
from .fortran import write_fortran_module
from .log import logger
from .net import DownloadError
from .references import export_bibtex
from .species import Isotopologue


def _config(config: Config | None) -> Config:
    return config if config is not None else load_config()


def _databases(databases: str | list[str] | None) -> list[str]:
    if databases is None:
        return list(BACKENDS)
    if isinstance(databases, str):
        return [databases.lower()]
    return [d.lower() for d in databases]


def backend(database: str, *, config: Config | None = None) -> Backend:
    """The backend object of one database (for advanced use)."""
    return get_backend(database, _config(config))


def list_species(
    database: str, molecule: str | None = None, *, refresh: bool = False, config: Config | None = None
) -> list[Isotopologue]:
    """All isotopologues of a database, optionally only those of one molecule."""
    return get_backend(database, _config(config)).list_species(molecule, refresh=refresh)


def search(
    query: str, databases: str | list[str] | None = None, *, config: Config | None = None
) -> dict[str, list[Isotopologue]]:
    """Find a molecule (formula, name or iso slug) in several databases."""
    cfg = _config(config)
    results: dict[str, list[Isotopologue]] = {}
    for db in _databases(databases):
        be = get_backend(db, cfg)
        try:
            hits = be.search(query)
        except DownloadError as exc:
            logger.warning("%s: %s", db, exc)
            hits = []
        results[db] = hits
    return results


#: ExoMol-style iso slug: mass number + element (+ count), joined by "-", e.g. 1H2-16O, 14N-16O_p
_SLUG_RE = re.compile(r"\d+[A-Z][a-z]?\d*(-\d+[A-Z][a-z]?\d*)*(_[pm])?")


def _guess_databases(isotopologue, dataset) -> tuple[list[str], str]:
    """Databases to try, in order, and the reason (when ``database`` is not given)."""
    if dataset is not None:
        if str(dataset).upper().startswith("HITRAN"):
            return ["hitran"], f"dataset {dataset}"
        return ["exomol"], f"dataset {dataset}"
    if isotopologue is None:
        return ["hitran", "exomol"], "molecule only: HITRAN if it has the molecule"
    key = str(isotopologue).strip()
    if _SLUG_RE.fullmatch(key):
        return ["exomol", "hitran"], f"isotopologue given as iso slug ({key})"
    return ["hitran"], f"isotopologue given as HITRAN id/AFGL code/formula ({key})"


def resolve(
    molecule: str,
    isotopologue: str | int | None = None,
    database: str | None = None,
    *,
    dataset: str | None = None,
    config: Config | None = None,
) -> Isotopologue:
    """Find an isotopologue, guessing the database if ``database`` is None.

    Guess: a dataset name selects ExoMol (HITRAN for "HITRAN..."); an iso slug
    (``28Si-16O``) selects ExoMol, with HITRAN as fallback if ExoMol does not have
    it; a number (local id, AFGL code) or a HITRAN formula selects HITRAN; a
    molecule alone selects HITRAN if it has the molecule, else ExoMol.
    """
    cfg = _config(config)
    if database is not None:
        return get_backend(database, cfg).find(molecule, isotopologue, dataset)
    order, reason = _guess_databases(isotopologue, dataset)
    errors: list[str] = []
    for db in order:
        try:
            iso = get_backend(db, cfg).find(molecule, isotopologue, dataset)
        except DatasetChoiceError:
            raise  # the database is right, the user has to pick a dataset
        except NotFoundError as exc:
            errors.append(str(exc))
            continue
        why = reason if db == order[0] else f"not found in {order[0]}"
        logger.info("database: %s (%s)", db, why)
        return iso
    raise NotFoundError("\n".join(errors))


def datasets(
    molecule: str, isotopologue: str | None = None, *, refresh: bool = False, config: Config | None = None
) -> dict[str, list[DatasetInfo]]:
    """ExoMol line-list datasets of a molecule per iso slug (optionally only one isotopologue)."""
    by_iso = get_backend("exomol", _config(config)).datasets(molecule, refresh=refresh)
    if isotopologue is not None:
        key = str(isotopologue).strip().casefold()
        by_iso = {s: d for s, d in by_iso.items() if s.casefold() == key}
    return by_iso


def download(
    molecule: str,
    isotopologue: str | int | None = None,
    database: str | None = None,
    *,
    dataset: str | None = None,
    all_isotopologues: bool = False,
    force: bool = False,
    output_format: str | None = None,
    config: Config | None = None,
) -> list[Path]:
    """Download and convert isotopologues to the common format.

    ``isotopologue``: HITRAN local id (1 = most abundant), AFGL code or iso slug
    (``"28Si-16O"``); ``None`` selects the main isotopologue (HITRAN) or the first
    listed one (ExoMol). ``database=None`` guesses the database (see :func:`resolve`).
    ``dataset``: ExoMol dataset; default is the recommended one.
    ``output_format``: ``"par"``, ``"fits"`` or ``"both"``; default from the config.
    Returns the paths of the written ``.json`` metadata files.
    """
    cfg = _config(config)
    if output_format is not None:
        cfg = dataclasses.replace(cfg, output_format=output_format)
    if all_isotopologues:
        if database is None:
            database = resolve(molecule, None, None, dataset=dataset, config=cfg).database
        be = get_backend(database, cfg)
        slugs = list(dict.fromkeys(e.iso_slug for e in be.list_species(molecule)))
        if not slugs:
            be.find(molecule)  # raises a helpful NotFoundError
        # one dataset per isotopologue: the given one, else the recommended/only one
        isos = list({iso.name: iso for iso in (be.find(molecule, s, dataset) for s in slugs)}.values())
    else:
        isos = [resolve(molecule, isotopologue, database, dataset=dataset, config=cfg)]
    return [get_backend(iso.database, cfg).fetch(iso, force=force) for iso in isos]


def local_species(
    databases: str | list[str] | None = None, *, config: Config | None = None
) -> list[dict]:
    """Metadata of all converted isotopologues (``_path`` holds the .json path)."""
    cfg = _config(config)
    out = []
    for db in _databases(databases):
        for path, meta in get_backend(db, cfg).local_metadata():
            out.append({**meta, "_path": str(path)})
    return out


def check_updates(
    databases: str | list[str] | None = None, *, config: Config | None = None
) -> list[UpdateInfo]:
    """Remote changes since the local data was downloaded."""
    cfg = _config(config)
    reports: list[UpdateInfo] = []
    for db in _databases(databases):
        try:
            reports.extend(get_backend(db, cfg).check_updates())
        except DownloadError as exc:
            reports.append(UpdateInfo(database=db, title="Update check failed", details=str(exc)))
    return reports


def export_references(
    path: str | os.PathLike,
    databases: str | list[str] | None = None,
    *,
    config: Config | None = None,
) -> int:
    """Write the references of all local species to one BibTeX file. Returns the count."""
    return export_bibtex(local_species(databases, config=config), path)


def clear_cache(databases: str | list[str] | None = None, *, config: Config | None = None) -> None:
    """Delete raw-data caches (converted files are kept)."""
    cfg = _config(config)
    for db in _databases(databases):
        get_backend(db, cfg).clear_cache()


__all__ = [
    "backend",
    "check_updates",
    "clear_cache",
    "datasets",
    "download",
    "export_references",
    "list_species",
    "local_species",
    "resolve",
    "search",
    "write_fortran_module",
]
