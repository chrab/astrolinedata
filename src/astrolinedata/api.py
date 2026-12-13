"""High-level functions for scripts, notebooks and the command line.

Every feature of astrolinedata is a function in this module; the command-line
interface (:mod:`astrolinedata.cli`) is a thin layer on top. The functions are also
available directly from the package namespace (``astrolinedata.download`` etc.).
Each function takes an optional ``config`` argument; without it the configuration
is read with :func:`~astrolinedata.config.load_config`.

Examples
--------
::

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
import logging
import math
import os
import re
from pathlib import Path
from typing import TYPE_CHECKING

from .backends import BACKENDS, Backend, DatasetChoiceError, NotFoundError, UpdateInfo, get_backend
from .backends.base import make_nu_range, make_smin
from .backends.chianti import NoDatabaseError
from .backends.exomol import DatasetInfo
from .config import Config, load_config
from .fortran import write_fortran_module
from .log import logger
from .net import DownloadError
from .references import export_bibtex
from .species import Isotopologue, formula_composition, isotope_formula_readings, slug_composition, slug_isotopes

if TYPE_CHECKING:
    from .combine import CombineReport
    from .formats.fits import FitsCheck


def _config(config: Config | None) -> Config:
    """Return ``config``, or the configuration from :func:`load_config` if it is None."""
    return config if config is not None else load_config()


def _databases(databases: str | list[str] | None) -> list[str]:
    """Normalise a database selection to a list of lower-case names (None = all)."""
    if databases is None:
        return list(BACKENDS)
    if isinstance(databases, str):
        return [databases.lower()]
    return [d.lower() for d in databases]


def backend(database: str, *, config: Config | None = None) -> Backend:
    """Return the backend object of one database (for advanced use).

    Parameters
    ----------
    database : str
        Database name, ``"hitran"`` or ``"exomol"`` (case-insensitive).
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    Backend
        A new :class:`~astrolinedata.backends.base.Backend` instance for the database.

    Raises
    ------
    ValueError
        If the database is unknown.
    """
    return get_backend(database, _config(config))


def list_species(
    database: str, molecule: str | None = None, *, refresh: bool = False, config: Config | None = None
) -> list[Isotopologue]:
    """List the isotopologues of a database, optionally only those of one molecule.

    The database catalogue (HITRAN iso-meta page, ExoMol ``exomol.all``) is
    downloaded on first use and cached in the cache directory.

    Parameters
    ----------
    database : str
        Database name, ``"hitran"`` or ``"exomol"``.
    molecule : str or None, optional
        Only isotopologues of this molecule (formula as used by the database, e.g.
        ``"H2O"``; ``NO+`` and ``NO_p`` are equivalent). If no exact match exists, a
        case-insensitive match is used. HITRAN also accepts a HITRAN molecule id
        (e.g. ``"1"``), ExoMol also a molecule name (e.g. ``"water"``).
        Default: all isotopologues of the database.
    refresh : bool, optional
        Download the catalogue again even if the cached copy is recent.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    list of Isotopologue
        The matching isotopologues; empty if the molecule is not found. For ExoMol
        and a given molecule the list also contains isotopologues without a
        recommended dataset (one entry per dataset, from the ExoMol API).

    Raises
    ------
    ValueError
        If the database is unknown.
    DownloadError
        If the catalogue cannot be downloaded and no cached copy exists.
    """
    return get_backend(database, _config(config)).list_species(molecule, refresh=refresh)


def search(
    query: str, databases: str | list[str] | None = None, *, config: Config | None = None
) -> dict[str, list[Isotopologue]]:
    """Search a molecule or isotopologue in several databases.

    Parameters
    ----------
    query : str
        Molecule formula (``"CO"``), molecule name (``"water"``, ExoMol only) or
        iso slug (``"29Si-16O"``).
    databases : str, list of str or None, optional
        Database(s) to search. Default: all databases.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    dict of str to list of Isotopologue
        The matching isotopologues per database name. A database that cannot be
        reached gives an empty list and a logged warning. A local database that is
        not installed (CHIANTI) gives an empty list and an INFO message if the
        database was named in ``databases``, else only a DEBUG message.

    Raises
    ------
    ValueError
        If a database name is unknown.

    See Also
    --------
    list_species : All isotopologues of one database.
    """
    cfg = _config(config)
    results: dict[str, list[Isotopologue]] = {}
    explicit = databases is not None
    for db in _databases(databases):
        be = get_backend(db, cfg)
        try:
            hits = be.search(query)
            if not hits:  # a formula with mass numbers: H13CO+, 13CO, HDO, 12CH213CH2
                for molecule, slug in _formula_matches(be, query):
                    hits += [e for e in be.list_species(molecule) if e.iso_slug == slug and e not in hits]
        except DownloadError as exc:
            logger.warning("%s: %s", db, exc)
            hits = []
        except NoDatabaseError as exc:  # local database not installed (CHIANTI)
            logger.log(logging.INFO if explicit else logging.DEBUG, "%s: %s", db, exc)
            hits = []
        results[db] = hits
    return results


#: ExoMol-style iso slug: mass number + element (+ count), joined by "-", e.g. 1H2-16O, 14N-16O_p
_SLUG_RE = re.compile(r"\d+[A-Z][a-z]?\d*(-\d+[A-Z][a-z]?\d*)*(_[pm])?")


def _slug_molecule(be: Backend, slug: str) -> str | None:
    """The parent molecule of an iso slug (``26Al-16O`` -> ``AlO``) in a database.

    A molecule is used only if it is clear: the molecule of the catalogue entry with
    this iso slug, else the only molecule of the catalogue with the same elements and
    counts (e.g. ``29Si-16O`` -> ``SiO`` if the catalogue lists only ``28Si-16O``).

    Parameters
    ----------
    be : Backend
        The database.
    slug : str
        The iso slug.

    Returns
    -------
    str or None
        The molecule, or None if ``slug`` is not an iso slug or no molecule matches.

    Raises
    ------
    NotFoundError
        If several molecules match (e.g. isomers such as HCN and HNC).
    """
    composition = slug_composition(slug) if _SLUG_RE.fullmatch(slug) else None
    if composition is None:
        return None
    entries = be.catalogue()
    listed = sorted({e.molecule for e in entries if e.iso_slug.casefold() == slug.casefold()})
    if not listed:
        listed = sorted({e.molecule for e in entries if formula_composition(e.molecule) == composition})
    if len(listed) > 1:
        raise NotFoundError(f"{be.name}: {slug!r} can be an isotopologue of " + " or ".join(listed)
                            + "; give the molecule and the iso slug")
    return listed[0] if listed else None


def _parent_molecules(be: Backend, entries: list[Isotopologue], name: str) -> list[str]:
    """Molecules of the database for a molecule name read from a formula.

    ``name`` itself if the database knows it, else all catalogue molecules with the same
    elements and counts (``CH2CH2`` -> ``C2H4``).
    """
    if be.knows(name):
        return [name]
    composition = formula_composition(name)
    if composition is None:
        return []
    return sorted({e.molecule for e in entries if formula_composition(e.molecule) == composition})


def _formula_matches(be: Backend, text: str) -> list[tuple[str, str]]:
    """The isotopologues of a database that a formula with mass numbers can mean.

    In this order, the first step that finds something decides:

    1. the database's own formula of an isotopologue, exactly as written
       (HITRAN ``12CH213CH2``, ``14N15N16O``);
    2. a reading of :func:`~astrolinedata.species.isotope_formula_readings` with the
       iso slug of the database (the order of the atoms counts: ``15NNO`` is
       ``15N-14N-16O``, ``N15NO`` is ``14N-15N-16O``);
    3. a reading with the same isotopes in another order
       (:func:`~astrolinedata.species.slug_isotopes`: ``13CCH4`` is ``12C-1H2-13C-1H2``).

    The parent molecule of a reading may have another name in the database
    (``CH2CH2`` -> ``C2H4``, see :func:`_parent_molecules`).

    Parameters
    ----------
    be : Backend
        The database.
    text : str
        The formula as given by the user.

    Returns
    -------
    list of (str, str)
        ``(molecule, iso slug)`` pairs, sorted; empty if nothing matches. More than one
        pair means the formula is not unique (e.g. ``NO15N``: 456 or 546 of N2O).
    """
    text = text.strip()
    entries = be.catalogue()
    exact = sorted({(e.molecule, e.iso_slug) for e in entries if e.formula and e.formula == text})
    if exact:
        return exact
    same_slug: set[tuple[str, str]] = set()
    same_isotopes: set[tuple[str, str]] = set()
    for reading in isotope_formula_readings(text):
        isotopes = slug_isotopes(reading.iso_slug)
        for parent in _parent_molecules(be, entries, reading.molecule):
            for e in be.list_species(parent):
                if e.iso_slug.casefold() == reading.iso_slug.casefold():
                    same_slug.add((parent, e.iso_slug))
                elif isotopes is not None and slug_isotopes(e.iso_slug) == isotopes:
                    same_isotopes.add((parent, e.iso_slug))
    return sorted(same_slug or same_isotopes)


def _isotope_formula(be: Backend, molecule: str, isotopologue) -> tuple[str, object]:
    """Turn an iso slug (``26Al-16O``) or a formula with mass numbers (``H13CO+``,
    ``12CH213CH2``, ``13CCH4``) into parent molecule and iso slug.

    Only if no isotopologue is given and the database does not know ``molecule`` as it
    is (known names always win). An iso slug gives its molecule with
    :func:`_slug_molecule`, a formula its isotopologue with :func:`_formula_matches`.

    Parameters
    ----------
    be : Backend
        The database.
    molecule : str
        Molecule as given by the user.
    isotopologue : str, int or None
        Isotopologue as given by the user.

    Returns
    -------
    tuple
        ``(molecule, isotopologue)``, unchanged if nothing applies.

    Raises
    ------
    NotFoundError
        If the formula or iso slug fits several isotopologues or molecules.
    """
    if isotopologue is not None:
        return molecule, isotopologue
    text = molecule.strip()
    if be.knows(text):
        return molecule, isotopologue
    if _SLUG_RE.fullmatch(text):
        parent = _slug_molecule(be, text)
        if parent is None:
            return molecule, isotopologue
        logger.info("%s: %s = %s, isotopologue %s", be.name, text, parent, text)
        return parent, text
    found = _formula_matches(be, text)
    if len(found) > 1:
        raise NotFoundError(f"{be.name}: {text!r} can mean " + " or ".join(f"{m} {s}" for m, s in found)
                            + "; give the molecule and the iso slug")
    if not found:
        return molecule, isotopologue
    logger.info("%s: %s = %s, isotopologue %s", be.name, text, *found[0])
    return found[0]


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
    spin_isomer: str | None = None,
    config: Config | None = None,
) -> Isotopologue:
    """Find one isotopologue, guessing the database if ``database`` is None.

    Nothing is downloaded except the database catalogues (and, for ExoMol, the
    dataset list of the molecule when needed). The chosen database and the reason
    are logged.

    Parameters
    ----------
    molecule : str
        Molecule formula as used by the database, e.g. ``"CO"`` or ``"SiO"``.
    isotopologue : str, int or None, optional
        HITRAN local id (1 = most abundant), AFGL code, HITRAN formula or iso slug
        (``"28Si-16O"``). Default: the main isotopologue.
    database : str or None, optional
        ``"hitran"``, ``"exomol"``, ``"lamda"``, ``"emaa"``, ``"chianti"`` or ``"cdms"``. Default:
        guessed, see Notes (only HITRAN or ExoMol; NLTE databases must be given).
    dataset : str or None, optional
        Dataset name, e.g. ``"EBJT"``, ``"HITRAN2024"``, ``"oh2o@daniel"`` (LAMDA
        file) or ``"hfs"`` (EMAA transition type). Default: the recommended dataset
        (ExoMol), the current HITRAN edition, or the only NLTE dataset.
    spin_isomer : str or None, optional
        NLTE data only: ``"ortho"``, ``"para"``, ``"meta"``, ``"A"``, ``"E"``, or
        ``"none"`` for datasets without spin isomer.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    Isotopologue
        The selected isotopologue and dataset.

    Raises
    ------
    NotFoundError
        If no database has the isotopologue (the message collects the errors of all
        databases tried).
    DatasetChoiceError
        If ExoMol has several datasets for the isotopologue and none is recommended.
    ValueError
        If ``database`` is unknown.
    DownloadError
        If a catalogue cannot be downloaded and no cached copy exists.

    Notes
    -----
    Without ``database`` the database is guessed from the other arguments:

    - a dataset name selects ExoMol (HITRAN if the name starts with ``HITRAN``);
    - an iso slug (``28Si-16O``) selects ExoMol, with HITRAN as fallback if ExoMol
      does not have it;
    - a number (local id, AFGL code) or a HITRAN formula selects HITRAN;
    - a molecule alone selects HITRAN if it has the molecule, otherwise ExoMol.

    HITRAN reads numbers up to 35 as local isotopologue ids, so small AFGL codes are
    ambiguous.
    """
    cfg = _config(config)
    if database is not None:
        be = get_backend(database, cfg)
        molecule, isotopologue = _isotope_formula(be, molecule, isotopologue)
        if be.kind == "nlte":
            return be.find(molecule, isotopologue, dataset, spin_isomer=spin_isomer)
        if spin_isomer is not None:
            raise ValueError(f"spin isomers are only available for NLTE data (lamda, emaa), not {database}")
        return be.find(molecule, isotopologue, dataset)
    if spin_isomer is not None:
        raise ValueError("a spin isomer needs an NLTE database: database='lamda' or 'emaa'")
    order, reason = _guess_databases(isotopologue, dataset)
    errors: list[str] = []
    for db in order:
        try:
            be = get_backend(db, cfg)
            iso = be.find(*_isotope_formula(be, molecule, isotopologue), dataset)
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
    """List the ExoMol line-list datasets of a molecule per isotopologue.

    The list comes from the ExoMol API and is cached (see ``refresh``).

    Parameters
    ----------
    molecule : str
        Molecule formula or name known to ExoMol, e.g. ``"SiO"``.
    isotopologue : str or None, optional
        Only this isotopologue (iso slug, compared case-insensitively). Default: all.
    refresh : bool, optional
        Query the ExoMol API again even if the cached answer is recent.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    dict of str to list of DatasetInfo
        The datasets (:class:`~astrolinedata.backends.exomol.DatasetInfo`) per iso
        slug. Empty if the isotopologue has no line list.

    Raises
    ------
    NotFoundError
        If ExoMol does not have the molecule.
    DownloadError
        If the ExoMol API cannot be reached and no cached answer exists, or its
        answer cannot be parsed.
    """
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
    allow_large: bool = False,
    numin: float | None = None,
    numax: float | None = None,
    smin: float | None = None,
    spin_isomer: str | None = None,
    config: Config | None = None,
) -> list[Path]:
    """Download isotopologues and convert them to the common format.

    The raw data is downloaded into the cache directory (skipped if it is already
    cached, unless ``force``) and converted into
    ``<output_dir>/<database>/<molecule>/<iso_slug>__<dataset>.<ext>``. The files
    written depend on ``output_format``; the ``.json`` metadata file is always
    written.

    Parameters
    ----------
    molecule : str
        Molecule formula, e.g. ``"H2O"``, ``"CO"``, ``"SiO"``.
    isotopologue : str, int or None, optional
        HITRAN local id (1 = most abundant), AFGL code or iso slug (``"28Si-16O"``).
        Default: the main isotopologue.
        Ignored if ``all_isotopologues`` is True.
    database : str or None, optional
        ``"hitran"``, ``"exomol"``, ``"lamda"``, ``"emaa"``, ``"chianti"`` or ``"cdms"``. Default:
        guessed (see :func:`resolve`; NLTE databases are never guessed).
    dataset : str or None, optional
        Dataset name. Default: the recommended ExoMol dataset, the current HITRAN
        edition, or the only NLTE dataset. NLTE databases also accept ``"all"``: all
        current datasets (LAMDA files, EMAA transition types) of the selected
        isotopologue, or of all isotopologues with ``all_isotopologues``.
    all_isotopologues : bool, optional
        Download all isotopologues of the molecule in the database (one dataset per
        isotopologue: ``dataset`` if given, otherwise the recommended or only one).
        Isotopologues without such a dataset (``dataset`` not available, or several
        datasets and none recommended) are skipped with a warning. For NLTE data this
        includes all spin isomers.
    force : bool, optional
        Download the raw data again even if it is cached.
    output_format : str or None, optional
        ``"par"`` (``.par``, ``.pf``, ``.kv``), ``"fits"`` (one ``.fits`` file) or
        ``"both"``. Default: from the configuration.
    allow_large : bool, optional
        Download ExoMol datasets with more transitions than
        ``config.exomol_max_transitions`` (default 1 million). Default: False.
    numin, numax : float or None, optional
        Wavenumber range [cm-1]: only lines with ``numin <= nu <= numax`` are
        converted. ExoMol datasets split into wavenumber segments are downloaded only
        for the range; HITRAN downloads the whole (small) line list and selects the
        range. The output files get the range in their name, e.g.
        ``12C-1H3__AYYJ__0-2000.par``. Default: no selection; a missing limit means
        0 or no upper limit.

        CHIANTI: ``numax`` is the highest level energy [cm-1] to keep. It is converted to
        E/k [K] and replaces ``[chianti] e_max`` for this download; the lines then have
        wavenumbers up to ``numax`` too. ``numin`` is not available (the lowest levels
        are always needed). The file name does not change; the ``.json`` records the
        limit (``chianti.e_max`` [K]). CDMS: ``numax`` is the highest level energy
        [cm-1] too (``cdms.e_max`` in the ``.json``). LAMDA and EMAA accept no range.
    smin : float or None, optional
        Intensity cutoff: only lines with S >= ``smin`` [cm-1/(molecule cm-2)] at
        296 K are converted, S as in the line list (HITRAN: scaled with the natural
        abundance; ExoMol: not scaled). The output becomes small, but for ExoMol the
        whole range is still downloaded and read by PyExoCross (about the same time
        and memory as without a cutoff). The file names get the cutoff, e.g.
        ``12C-1H3__AYYJ__0-2000__Smin1e-29.par``. Default: no cutoff.
    spin_isomer : str or None, optional
        NLTE data only: ``"ortho"``, ``"para"``, ``"meta"``, ``"A"`` or ``"E"`` (or
        ``o``, ``p``, ...), or ``"none"`` for datasets without spin isomer. The isomer
        can also be given as prefix of the iso slug, ``"ortho-1H2-16O"``.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    list of pathlib.Path
        Paths of the written ``.json`` metadata files, one per isotopologue.

    Raises
    ------
    NotFoundError
        If the molecule, isotopologue or dataset is not found (with
        ``all_isotopologues``: only if no isotopologue is left to download).
    DatasetChoiceError
        If ExoMol has several datasets for an isotopologue and none is recommended
        (with ``all_isotopologues``: only if no isotopologue is left to download).
    ValueError
        If ``database``, ``output_format``, the wavenumber range or ``smin`` is
        invalid, or no line is selected. For CHIANTI: if ``numin`` is given.
    ImportError
        If FITS output is requested and astropy is not installed.
    TooLargeError
        If an ExoMol dataset has more transitions than the limit and ``allow_large``
        is False (checked before its download).
    DownloadError
        If a download fails.

    See Also
    --------
    resolve : How the database is guessed.
    astrolinedata.formats.fits.read_fits : Read a ``.fits`` output file.
    """
    nu_range = make_nu_range(numin, numax)
    smin = make_smin(smin)
    cfg = _config(config)
    if output_format is not None:
        cfg = dataclasses.replace(cfg, output_format=output_format)
    if allow_large:
        cfg = dataclasses.replace(cfg, exomol_max_transitions=0)
    nlte = database is not None and get_backend(database, cfg).kind == "nlte"
    if nlte and get_backend(database, cfg).name == "chianti" and nu_range is not None:
        cfg, nu_range = _chianti_level_limit(cfg, nu_range)
    if nlte and nu_range is not None and getattr(get_backend(database, cfg), "numax_levels", False):
        nu_range = _level_limit_range(nu_range, database)
    if not nlte:
        if spin_isomer is not None:
            raise ValueError("a spin isomer needs an NLTE database: database='lamda' or 'emaa'")
        if dataset is not None and str(dataset).strip().lower() == "all":
            raise ValueError("dataset='all' is only available for NLTE databases (lamda, emaa, chianti, cdms)")
    if nlte:
        be = get_backend(database, cfg)
        if smin is not None or (nu_range is not None and not be.numax_levels):
            raise ValueError("a wavenumber range or intensity cutoff is not available for NLTE data")
        molecule, isotopologue = _isotope_formula(be, molecule, isotopologue)
        isos = be.select(molecule, None if isotopologue is None else str(isotopologue), dataset,
                         spin_isomer=spin_isomer, all_isotopologues=all_isotopologues)
        logger.info("%s: %d dataset(s): %s", database, len(isos), ", ".join(i.name for i in isos))
    elif all_isotopologues:
        if database is None:
            database = resolve(molecule, None, None, dataset=dataset, config=cfg).database
        be = get_backend(database, cfg)
        molecule, _ = _isotope_formula(be, molecule, None)  # H13CO+ -> all isotopologues of HCO+
        slugs = list(dict.fromkeys(e.iso_slug for e in be.list_species(molecule)))
        if not slugs:
            be.find(molecule)  # raises a helpful NotFoundError
        # one dataset per isotopologue: the given one, else the recommended/only one.
        # An isotopologue without such a dataset is skipped, not the whole download.
        found: dict[str, Isotopologue] = {}
        skipped: list[Exception] = []
        for slug in slugs:
            try:
                iso = be.find(molecule, slug, dataset)
            except (DatasetChoiceError, NotFoundError) as exc:
                logger.warning("skipping %s: %s", slug, exc)
                skipped.append(exc)
                continue
            found.setdefault(iso.name, iso)
        if not found:
            raise skipped[0]
        if skipped:
            logger.warning(
                "%d of %d isotopologues skipped (see above); download them one by one, "
                "with a dataset if needed", len(skipped), len(slugs)
            )
        isos = list(found.values())
    else:
        isos = [resolve(molecule, isotopologue, database, dataset=dataset, config=cfg)]
    return [get_backend(iso.database, cfg).fetch(iso, force=force, nu_range=nu_range, smin=smin) for iso in isos]


def download_all(
    database: str,
    *,
    force: bool = False,
    numax: float | None = None,
    refresh: bool = False,
    config: Config | None = None,
) -> tuple[list[Path], list[tuple[str, str]]]:
    """Download and convert all current datasets of an NLTE database.

    For every molecule of the catalogue, all datasets of all isotopologues and spin
    isomers are taken, as ``download(molecule, database=database, dataset="all",
    all_isotopologues=True)`` gives them. A dataset that fails (download error, a file
    that is not supported, ...) is skipped with a warning; the others continue.

    Parameters
    ----------
    database : str
        ``"lamda"``, ``"emaa"``, ``"chianti"`` or ``"cdms"`` (CHIANTI: all ions of the local
        database).
    force : bool, optional
        Download again even if the data is cached.
    numax : float or None, optional
        CHIANTI and CDMS: highest level energy [cm-1] (CHIANTI: replaces
        ``[chianti] e_max``, see :func:`download`).
    refresh : bool, optional
        Read the catalogue (index and molecule pages) again even if the cached copy is
        recent.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    tuple
        The paths of the written ``.json`` metadata files, and the failures as
        ``(name, error message)`` pairs (name: dataset, or molecule if its datasets
        could not be selected).

    Raises
    ------
    ValueError
        If ``database`` is not an NLTE database, or ``numax`` is given for another
        database than CHIANTI.
    ImportError
        If a required package is missing (CHIANTI: ChiantiPy); then nothing can be
        converted.
    """
    cfg = _config(config)
    be = get_backend(database, cfg)
    if be.name == "basecol":
        raise ValueError("download_all is not available for basecol: download BASECOL sets per molecule "
                         "(astrolinedata download MOLECULE --db basecol)")
    if be.kind != "nlte":
        raise ValueError(f"download_all is only available for NLTE databases (lamda, emaa, chianti, cdms), not {database}")
    nu_range = None
    if numax is not None:
        if be.name == "chianti":
            cfg, _ = _chianti_level_limit(cfg, make_nu_range(None, numax))
            be = get_backend(database, cfg)
        elif be.numax_levels:
            nu_range = _level_limit_range(make_nu_range(None, numax), database)
        else:
            raise ValueError(f"numax (highest level energy) is not available for {database}")
    molecules = list(dict.fromkeys(e.molecule for e in be.list_species(refresh=refresh)))
    datasets: dict[str, Isotopologue] = {}
    failed: list[tuple[str, str]] = []
    for molecule in molecules:
        try:
            for iso in be.select(molecule, None, "all", all_isotopologues=True):
                datasets.setdefault(iso.name, iso)
        except (NotFoundError, DatasetChoiceError, DownloadError, OSError, ValueError) as exc:
            logger.warning("%s %s: no datasets selected: %s", database, molecule, str(exc).splitlines()[0])
            failed.append((molecule, str(exc)))
    logger.info("%s: %d datasets of %d molecules", database, len(datasets), len(molecules))
    paths: list[Path] = []
    for i, (name, iso) in enumerate(datasets.items(), 1):
        logger.info("%s: %d/%d %s", database, i, len(datasets), name)
        try:
            paths.append(be.fetch(iso, force=force, nu_range=nu_range))
        except (NotFoundError, DownloadError, OSError, ValueError, RuntimeError) as exc:
            logger.warning("%s %s: skipped: %s", database, name, str(exc).splitlines()[0])
            failed.append((name, str(exc)))
    return paths, failed


def _level_limit_range(nu_range: tuple[float, float], database: str) -> tuple[float, float] | None:
    """Check a wavenumber range used as level limit (``numax`` only).

    For the NLTE backends with ``numax_levels`` (CDMS, ...), ``numax`` is the highest
    level energy [cm-1].

    Parameters
    ----------
    nu_range : tuple of float
        ``(numin, numax)`` [cm-1].
    database : str
        Database name for the messages.

    Returns
    -------
    tuple of float or None
        ``(0, numax)``, or None without an upper limit.

    Raises
    ------
    ValueError
        If ``numin`` is given (> 0).
    """
    lo, hi = nu_range
    if lo > 0:
        raise ValueError(f"{database}: only numax (the highest level energy [cm-1]) is available, not numin")
    if math.isinf(hi):
        return None
    logger.info("%s: levels up to %g cm-1", database, hi)
    return (0.0, hi)


def _chianti_level_limit(cfg: Config, nu_range: tuple[float, float]) -> tuple[Config, None]:
    """Turn a wavenumber limit into the CHIANTI level limit ``[chianti] e_max``.

    Parameters
    ----------
    cfg : Config
        The configuration.
    nu_range : tuple of float
        ``(numin, numax)`` [cm-1] from :func:`~astrolinedata.backends.base.make_nu_range`.

    Returns
    -------
    tuple
        The configuration with ``chianti_e_max = numax * C2`` [K] (unchanged without
        ``numax``), and None: no wavenumber selection is left for the backend.

    Raises
    ------
    ValueError
        If ``numin`` is given (> 0).
    """
    from .backends.chianti import C2

    lo, hi = nu_range
    if lo > 0:
        raise ValueError("CHIANTI: only numax (the highest level energy [cm-1]) is available, not numin")
    if math.isinf(hi):
        return cfg, None
    e_max = hi * C2
    logger.info("CHIANTI: levels up to %g cm-1 (E/k = %g K)", hi, e_max)
    return dataclasses.replace(cfg, chianti_e_max=e_max), None


def local_species(
    databases: str | list[str] | None = None, *, config: Config | None = None
) -> list[dict]:
    """Return the metadata of all converted isotopologues in the output directory.

    Reads every ``<output_dir>/<database>/<molecule>/*.json`` file (except the
    ExoMol ``.def.json`` files). Files that cannot be read are skipped with a logged
    warning. No network access.

    Parameters
    ----------
    databases : str, list of str or None, optional
        Database(s) to include. Default: all databases.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    list of dict
        The contents of the ``.json`` files, each with an added key ``"_path"``
        holding the path of the ``.json`` file as a string.
    """
    cfg = _config(config)
    out = []
    for db in _databases(databases):
        for path, meta in get_backend(db, cfg).local_metadata():
            out.append({**meta, "_path": str(path)})
    return out


def check_updates(
    databases: str | list[str] | None = None, *, config: Config | None = None
) -> list[UpdateInfo]:
    """Check the databases for changes since the local data was downloaded.

    Needs network access. A database whose check fails gives one report with the
    title ``"Update check failed"`` instead of raising.

    Parameters
    ----------
    databases : str, list of str or None, optional
        Database(s) to check. Default: all databases.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    list of UpdateInfo
        The report items (:class:`~astrolinedata.backends.base.UpdateInfo`) of all
        databases; empty if nothing was found.
    """
    cfg = _config(config)
    reports: list[UpdateInfo] = []
    for db in _databases(databases):
        try:
            reports.extend(get_backend(db, cfg).check_updates())
        except DownloadError as exc:
            reports.append(UpdateInfo(database=db, title="Update check failed", details=str(exc)))
    return reports


def _combined_metadata(cfg: Config) -> list[dict]:
    """Return the metadata of the files made by :func:`combine`.

    Reads every ``<output_dir>/combined/<molecule>/*.json`` file. Files that cannot be
    read, and JSON files that are not a metadata object, are skipped (the first with a
    logged warning). No network access.

    Parameters
    ----------
    cfg : Config
        Configuration.

    Returns
    -------
    list of dict
        The contents of the ``.json`` files, each with an added key ``"_path"``.
    """
    from .metadata import read_metadata

    out = []
    for path in sorted((cfg.output_dir / "combined").glob("*/*.json")):
        try:
            meta = read_metadata(path)
        except (OSError, ValueError) as exc:
            logger.warning("cannot read %s: %s", path, exc)
            continue
        if isinstance(meta, dict):
            out.append({**meta, "_path": str(path)})
    return out


def export_references(
    path: str | os.PathLike,
    databases: str | list[str] | None = None,
    *,
    config: Config | None = None,
) -> int:
    """Write the references of all local species to one BibTeX file.

    Collects the ``references`` entries of the metadata of all converted
    isotopologues (see :func:`local_species`) and of the files made by
    :func:`combine`, removes duplicates (by BibTeX key) and writes them to ``path``.
    An existing file is overwritten.

    Parameters
    ----------
    path : str or os.PathLike
        Output ``.bib`` file.
    databases : str, list of str or None, optional
        Database(s) to include. ``"combined"`` selects the files made by
        :func:`combine` (in ``<output_dir>/combined``). Default: all databases and the
        combined files.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    int
        Number of references written.
    """
    cfg = _config(config)
    if databases is None:
        names, with_combined = None, True
    else:
        names = _databases(databases)
        with_combined = "combined" in names
        names = [d for d in names if d != "combined"]
    metadata = local_species(names, config=cfg)
    if with_combined:
        metadata += _combined_metadata(cfg)
    return export_bibtex(metadata, path)


def add_partner(
    target: str | os.PathLike,
    source: str | os.PathLike,
    partner: str,
    output: str | os.PathLike | None = None,
    *,
    match: str = "auto",
    atol: float | None = None,
    rtol_e: float | None = None,
    replace_existing: bool = False,
) -> Path:
    """Add the collision rates of one partner from another LAMDA file of the same species.

    For example the electron rates of a CHIANTI conversion to a LAMDA file without
    them. The levels are matched and only the transitions between levels of ``target``
    are added, unchanged (``pylamda.add_partner``). The result
    is written as a new file with ``.json`` and ``.kv``:

    * ``.dat``: the target data with the partner and a note line naming the source;
    * ``.json``: the target's metadata (if it has a ``.json``), with ``dataset`` =
      ``<dataset>+<partner>``, the collision partners updated, ``added_partners`` (one
      record per call: partner, level matching and map, number of transitions, source
      file name and the source's database, dataset and version) and the source's
      references added;
    * ``.kv``: the scalar part for Fortran.

    Parameters
    ----------
    target : str or os.PathLike
        The LAMDA file to extend (not changed).
    source : str or os.PathLike
        The LAMDA file with the partner, e.g. a CHIANTI conversion.
    partner : str
        Partner name, e.g. ``"e"``, ``"H"``, ``"p-H2"``.
    output : str or os.PathLike or None, optional
        Output ``.dat`` file. Default: ``<target stem>+<partner>.dat`` next to the
        target, e.g. ``16O__oatom@lique+e.dat``. Existing files are overwritten.
    match : str, optional
        Level matching (``"auto"``, ``"quanta"``, ``"energy"``, ``"index"``).
    atol, rtol_e : float or None, optional
        Energy tolerances [cm-1] and relative; default ``pylamda.combine.ADD_PARTNER_ATOL``
        and ``ADD_PARTNER_RTOL_E``.
    replace_existing : bool, optional
        Replace the partner if the target has it already.

    Returns
    -------
    pathlib.Path
        The ``.dat`` file written.

    Raises
    ------
    ValueError
        As ``pylamda.add_partner`` (``pylamda.CombineError``, a ValueError), or if
        ``output`` is the target or the source.
    OSError
        If a file cannot be read or written.
    """
    from .backends.nlte import nlte_metadata
    from pylamda import add_partner as add_partner_data
    from pylamda import read as read_lamda
    from pylamda import write as write_lamda
    from pylamda.combine import ADD_PARTNER_ATOL, ADD_PARTNER_RTOL_E

    from .metadata import now_iso, read_metadata, write_kv, write_metadata
    from .species import molecule_dirname

    target, source = Path(target), Path(source)
    a, b = read_lamda(target), read_lamda(source)
    source_meta = read_metadata(source.with_suffix(".json")) if source.with_suffix(".json").is_file() else {}
    label = " ".join(x for x in (source_meta.get("database"), source_meta.get("dataset"),
                                 source_meta.get("database_version")) if x) or source.name
    data, added = add_partner_data(
        a, b, partner, match=match, atol=ADD_PARTNER_ATOL if atol is None else atol,
        rtol_e=ADD_PARTNER_RTOL_E if rtol_e is None else rtol_e, replace_existing=replace_existing,
        source_label=label,
    )
    for warning in added.warnings:
        logger.warning("%s", warning)
    out = Path(output) if output is not None else target.with_name(
        f"{target.stem}+{molecule_dirname(added.partner)}.dat")
    if out.resolve() in (target.resolve(), source.resolve()):
        raise ValueError(f"output {out} must differ from the target and the source")
    out.parent.mkdir(parents=True, exist_ok=True)
    write_lamda(data, out)

    target_json = target.with_suffix(".json")
    meta = read_metadata(target_json) if target_json.is_file() else {
        "schema_version": 1, "molecule": data.molecule, "mass": data.mass, "source_file": target.name}
    meta["created"] = now_iso()
    if meta.get("dataset"):
        meta["dataset"] = f"{meta['dataset']}+{added.partner}"
    meta.update(nlte_metadata(data))
    meta.setdefault("added_partners", []).append({
        **added.as_dict(), "source_file": source.name,
        **{f"source_{k}": source_meta.get(k) for k in ("database", "dataset", "database_version")},
    })
    keys = {r.get("key") for r in meta.get("references", [])}
    meta["references"] = meta.get("references", []) + [
        r for r in source_meta.get("references", []) if r.get("key") not in keys]
    meta["files"] = {ext: out.with_suffix(f".{ext}").name for ext in ("dat", "json", "kv")}
    write_kv(out.with_suffix(".kv"), meta)
    write_metadata(out.with_suffix(".json"), meta)
    logger.info("added %d %s transitions from %s to %s: %s", added.n_transitions, added.partner, source.name,
                target.name, out)
    return out


def _set_specs(sets: list[str | os.PathLike | int]) -> list[str | Path]:
    """Flatten the sets of :func:`combine`: IDs may be separated by commas or spaces.

    Text with a comma (``"384,526"``) is split and empty parts are dropped; paths and
    integers are kept (integers as text).
    """
    out: list[str | Path] = []
    for item in sets:
        if isinstance(item, os.PathLike):
            out.append(Path(item))
        else:
            out.extend(part.strip() for part in str(item).split(",") if part.strip())
    return out


def combine_with_report(
    cdms: str | os.PathLike,
    sets: list[str | os.PathLike | int],
    *,
    split: str = "statistical",
    numax: float | None = None,
    all_levels: bool = False,
    allow_unit_dipole: bool = False,
    cdms_quanta: tuple[str, ...] | None = None,
    output: str | os.PathLike | None = None,
    force: bool = False,
    config: Config | None = None,
) -> tuple[Path, CombineReport]:
    """As :func:`combine`, but also return the report; nothing is logged.

    Parameters
    ----------
    cdms, sets, split, numax, all_levels, allow_unit_dipole, cdms_quanta, output, force, config
        See :func:`combine`.

    Returns
    -------
    path : pathlib.Path
        The ``.dat`` file written.
    report : astrolinedata.combine.CombineReport
        The summary lines and the warnings of the combination.

    Raises
    ------
    astrolinedata.combine.CombineError
        See :func:`combine`.
    FileExistsError
        If an output file exists and ``force`` is false.
    ValueError
        If an output file (``.dat``, ``.json``, ``.kv``) would replace a file of the CDMS
        input, also with ``force``.
    OSError
        If a file cannot be read or written.
    """
    from pylamda import read as read_lamda

    from .combine import CombineError, combine_data, read_set, set_id_text, write_combined
    from .metadata import read_metadata
    from .species import molecule_dirname

    cfg = _config(config)
    cdms = Path(cdms)
    cdms_json = cdms.with_suffix(".json")
    if not cdms.is_file():
        raise CombineError(f"CDMS file {cdms} not found")
    if not cdms_json.is_file():
        raise CombineError(
            f"CDMS file {cdms}: the metadata file {cdms_json.name} is missing; combine needs the names of the "
            "quantum numbers. Convert the entry again: ald download <molecule> --db cdms --force")
    cdms_meta = read_metadata(cdms_json)
    molecule = cdms_meta.get("molecule") or cdms.parent.name
    sets_dir = cfg.output_dir / "basecol" / molecule_dirname(molecule)
    inputs = [read_set(spec, sets_dir) for spec in _set_specs(sets)]
    ids = set_id_text(inputs)
    if output is None:
        cmeta = cdms_meta.get("cdms") if isinstance(cdms_meta.get("cdms"), dict) else {}
        name = f"{cdms_meta.get('isotopologue') or cdms.stem}__cdms{cmeta.get('tag', '')}__basecol{ids}.dat"
        out = cfg.output_dir / "combined" / molecule_dirname(molecule) / name
    else:
        out = Path(output)
    written = [out, out.with_suffix(".json"), out.with_suffix(".kv")]
    protected = {p.resolve(): p for p in (cdms, cdms.with_suffix(".dat"), cdms_json, cdms.with_suffix(".kv"))}
    clash = [(w, protected[w.resolve()]) for w in written if w.resolve() in protected]
    if clash:
        raise ValueError(f"output {out} must differ from the CDMS file: {clash[0][0]} would replace the CDMS file "
                         f"{clash[0][1]} (also with --force); choose another name with -o")
    existing = [w for w in [*written, out.with_suffix(".dat")] if w.exists()]
    if existing and not force:
        raise FileExistsError(f"{existing[0]} exists; use force=True (--force) to overwrite it")
    data, report = combine_data(
        read_lamda(cdms), cdms_meta, inputs, split=split, numax=numax, all_levels=all_levels,
        allow_unit_dipole=allow_unit_dipole, cdms_quanta=cdms_quanta)
    options = {"split": split, "numax": numax, "all_levels": all_levels,
               "allow_unit_dipole": allow_unit_dipole, "cdms_quanta": cdms_quanta}
    return write_combined(data, report, cdms, cdms_meta, inputs, options, out), report


def combine(
    cdms: str | os.PathLike,
    sets: list[str | os.PathLike | int],
    *,
    split: str = "statistical",
    numax: float | None = None,
    all_levels: bool = False,
    allow_unit_dipole: bool = False,
    cdms_quanta: tuple[str, ...] | None = None,
    output: str | os.PathLike | None = None,
    force: bool = False,
    config: Config | None = None,
) -> Path:
    """Combine a CDMS file (levels, lines) with downloaded BASECOL collision rates.

    The step is run by the user (``ald combine`` or this function); ``download`` does not
    call it. The inputs are local files:
    the ``.dat`` and ``.json`` written by ``download(..., database="cdms")`` and the
    sets written by ``download(..., database="basecol")``. The levels are matched by
    their quantum numbers and the rates of a coarse BASECOL level are split over the
    CDMS levels (statistical weights). Only the rates of the lowest collider level
    are used, one set per collision partner. See ``docs/design_basecol.md`` and
    :func:`astrolinedata.combine.combine_data`. The result is written as ``.dat``
    (LAMDA format), ``.json`` (inputs, options, warnings, references) and ``.kv``.
    The report lines are logged at info level and the warnings as warnings.

    Parameters
    ----------
    cdms : str or os.PathLike
        The CDMS ``.dat`` file (its ``.json`` must exist).
    sets : list of str, int or os.PathLike
        BASECOL sets: IDs (looked up in ``<output_dir>/basecol/<molecule>``; text with
        commas such as ``"384,526"`` is split), set directories or record ``.json`` files.
    split : str, optional
        Split method of coarse levels; only ``"statistical"``.
    numax : float or None, optional
        Drop the levels above this energy [cm-1].
    all_levels : bool, optional
        Keep all CDMS levels; default: only those with collision rates.
    allow_unit_dipole : bool, optional
        Accept a CDMS entry with an unfixed unit dipole moment (the A values are wrong).
    cdms_quanta : tuple of str or None, optional
        Names of the CDMS quantum numbers, e.g. ``("N", "J")``; replaces the names in
        the ``.json``. Needed if the CDMS format has several meanings (QNFMT 112: N, J
        or J, F). The names are stored in the ``.json`` of the result.
    output : str or os.PathLike or None, optional
        Output ``.dat`` file. Default: ``<output_dir>/combined/<molecule_dir>/
        <iso_slug>__cdms<tag>__basecol<ids>.dat`` (IDs sorted, joined by ``-``).
    force : bool, optional
        Replace existing output files. Default: stop if one exists.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    pathlib.Path
        The ``.dat`` file written.

    Raises
    ------
    astrolinedata.combine.CombineError
        If the inputs cannot be combined (a ValueError; the message names the problem).
    FileExistsError
        If an output file exists and ``force`` is false.
    ValueError
        If an output file (``.dat``, ``.json``, ``.kv``) would replace a file of the CDMS
        input, also with ``force``.
    OSError
        If a file cannot be read or written.
    """
    path, report = combine_with_report(
        cdms, sets, split=split, numax=numax, all_levels=all_levels, allow_unit_dipole=allow_unit_dipole,
        cdms_quanta=cdms_quanta, output=output, force=force, config=config)
    for line in report.lines:
        logger.info("%s", line)
    for warning in report.warnings:
        logger.warning("%s", warning)
    logger.info("combined file: %s", path)
    return path


def clear_cache(databases: str | list[str] | None = None, *, config: Config | None = None) -> None:
    """Delete the raw-data caches of databases.

    Removes ``<cache_dir>/<database>`` with all its contents. The converted files
    in the output directory are kept.

    Parameters
    ----------
    databases : str, list of str or None, optional
        Database(s) whose cache is deleted. Default: all databases.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Raises
    ------
    ValueError
        If a database name is unknown.
    """
    cfg = _config(config)
    for db in _databases(databases):
        get_backend(db, cfg).clear_cache()


def install_chianti(force: bool = False, *, config: Config | None = None) -> Path:
    """Download and install the CHIANTI database astrolinedata is tested with.

    Downloads the tarball of :data:`~astrolinedata.backends.chianti.CHIANTI_RELEASE`
    (about 600 MB, from Zenodo) and unpacks it into
    ``<cache_dir>/chianti/database/<version>`` (3.4 GB). The CHIANTI backend uses
    this database if neither ``[chianti] xuvtop`` nor ``XUVTOP`` is set. ``clear_cache("chianti")``
    deletes it.

    Parameters
    ----------
    force : bool, optional
        Install again if the database is already installed. Default: False.
    config : Config or None, optional
        Configuration. Default: from :func:`~astrolinedata.config.load_config`.

    Returns
    -------
    pathlib.Path
        The database directory.

    Raises
    ------
    ~astrolinedata.net.DownloadError
        If the download fails or the size or checksum does not match.
    RuntimeError
        If there is not enough free disk space or the tarball is not the expected
        CHIANTI database.
    """
    return get_backend("chianti", _config(config)).install(force=force)



#: Extensions of the files of one converted line list, longest first (``.red.fits``
#: before ``.fits``), as :func:`_line_files` strips them.
_LINE_FILE_SUFFIXES = (".red.fits", ".fits", ".par", ".pf", ".json", ".kv")
#: The file kinds of one converted line list (keys of :func:`_line_files`).
_LINE_FILE_KINDS = ("par", "pf", "json", "kv", "fits", "red.fits")


def _line_files(path: str | os.PathLike) -> dict[str, Path]:
    """Paths of the files of one line list, from one of them or their common name.

    Parameters
    ----------
    path : str or os.PathLike
        ``<name>.par``, ``.pf``, ``.json``, ``.kv``, ``.fits``, ``.red.fits`` or ``<name>``.

    Returns
    -------
    dict of str to pathlib.Path
        Path per kind of :data:`_LINE_FILE_KINDS`.
    """
    p = Path(path)
    name = p.name
    for suffix in _LINE_FILE_SUFFIXES:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return {ext: p.with_name(f"{name}.{ext}") for ext in _LINE_FILE_KINDS}


def _set_files(meta: dict, paths: dict[str, Path], present: set[str]) -> None:
    """Set ``output_format`` and ``files`` of the metadata to the data files ``present``."""
    from .backends.base import format_name

    meta["output_format"] = format_name(present)
    meta["files"] = {
        **{k: v for k, v in meta.get("files", {}).items() if k not in _LINE_FILE_KINDS},
        **{ext: paths[ext].name for ext in _LINE_FILE_KINDS if ext in present and ext != "json"},
        "json": paths["json"].name,
    }


def to_fits(
    path: str | os.PathLike, *, remove_par: bool = False, check: bool = False, reduced: bool = False
) -> Path:
    """Convert the ``.par``/``.pf``/``.json`` files of one line list to its FITS file.

    For line lists that were downloaded as ``.par`` (the default output format): the
    FITS file is written next to them, as ``download(..., output_format="fits")`` would
    write it, and the ``.json`` is updated (``output_format``, ``files``,
    ``fits_format_version``). Nothing is downloaded. The ``.par`` file is read in
    chunks, so the size of the line list does not matter.

    Parameters
    ----------
    path : str or os.PathLike
        One of the files (``.par``, ``.pf``, ``.json``, ``.kv``) or their common name
        without extension, e.g. ``out/hitran/OH/16O-1H__HITRAN2024.par``.
    remove_par : bool, optional
        Delete the ``.par``, ``.pf`` and ``.kv`` files after the conversion. Default:
        keep them. The FITS file is checked first (as with ``check``); nothing is
        deleted if the check fails.
    check : bool, optional
        Check that the FITS file holds exactly the data of the ``.par`` and ``.pf``
        files (:func:`check_fits`; reads the whole line list into memory).
    reduced : bool, optional
        Write the reduced layout (``<name>.red.fits``, only the line data ProDiMo needs,
        see :mod:`astrolinedata.formats.fits`) instead of the full one.

    Returns
    -------
    pathlib.Path
        Path of the FITS file.

    Raises
    ------
    FileNotFoundError
        If the ``.par``, ``.pf`` or ``.json`` file is missing.
    ValueError
        If the files are NLTE data (LAMDA ``.dat``; there is no FITS format for them),
        or the check fails (the FITS file is kept for inspection, the ``.json`` is not
        changed).
    ImportError
        If astropy is not installed (extra ``fits``).

    See Also
    --------
    from_fits : The reverse conversion (full layout only).
    check_fits : The check.
    """
    from .formats.fits import FITS_FORMAT_VERSION, write_fits
    from .formats.pf import read_pf
    from .metadata import read_metadata, write_metadata

    files = _line_files(path)
    target = "red.fits" if reduced else "fits"
    meta = read_metadata(files["json"]) if files["json"].is_file() else None
    if meta is not None and meta.get("kind") == "nlte":
        raise ValueError(f"{files['json'].name}: NLTE data (LAMDA .dat) have no FITS format")
    missing = [files[ext].name for ext in ("par", "pf", "json") if not files[ext].is_file()]
    if missing:
        raise FileNotFoundError(f"to_fits needs the .par, .pf and .json files of one line list; missing in "
                                f"{files['par'].parent}: {', '.join(missing)}")
    present = {ext for ext in ("par", "pf", "kv", "fits", "red.fits") if files[ext].is_file()} | {target}
    if remove_par:
        present -= {"par", "pf", "kv"}
    _set_files(meta, files, present)
    meta["fits_format_version"] = FITS_FORMAT_VERSION
    temperatures, q_values = read_pf(files["pf"])
    stats = write_fits(files[target], files["par"], temperatures, q_values, meta, reduced=reduced)
    if check or remove_par:
        from .formats.fits import check_fits as _check

        result = _check(files[target], files["par"], files["pf"])
        logger.info("%s: %s", files[target].name, result.summary())
        if not result.ok:
            raise ValueError(f"{files[target]}: {result.summary()}; the .par files are kept")
    if remove_par:
        for ext in ("par", "pf", "kv"):
            files[ext].unlink(missing_ok=True)
    write_metadata(files["json"], meta)
    logger.info("wrote %s (%d lines)", files[target], stats.n_lines)
    return files[target]


def from_fits(path: str | os.PathLike, *, outdir: str | os.PathLike | None = None, overwrite: bool = False) -> Path:
    """Write the ``.par``, ``.pf``, ``.kv`` and ``.json`` files of a line list from its FITS file.

    The reverse of :func:`to_fits`: the line list is written in the HITRAN layout
    (:func:`~astrolinedata.formats.fits.fits_to_par`), Q(T) with the standard ``.pf``
    format, the ``.kv`` and ``.json`` from the metadata stored in the FITS file. In the
    directory of the FITS file the ``.json`` lists the FITS files there too (output
    format e.g. ``both``); in another directory (``outdir``) the files form a line list
    of output format ``par``. Only the full layout can be converted back.

    Parameters
    ----------
    path : str or os.PathLike
        The FITS file (or the ``.json`` next to it, or the name without extension).
    outdir : str or os.PathLike or None, optional
        Directory for the files (created if missing). Default: that of the FITS file.
    overwrite : bool, optional
        Overwrite existing ``.par``, ``.pf`` and ``.kv`` files. Default: refuse.

    Returns
    -------
    pathlib.Path
        Path of the ``.par`` file.

    Raises
    ------
    FileNotFoundError
        If the FITS file does not exist.
    FileExistsError
        If a ``.par``, ``.pf`` or ``.kv`` file exists and ``overwrite`` is False.
    ValueError
        If the FITS file has the reduced layout (not all ``.par`` fields).
    ImportError
        If astropy is not installed (extra ``fits``).

    See Also
    --------
    check_fits : Compare a FITS file with the ``.par``/``.pf`` it was made from.
    """
    from .formats.fits import fits_to_par, read_fits
    from .formats.pf import write_pf
    from .metadata import write_kv, write_metadata

    src = _line_files(path)
    fits_path = Path(path) if str(path).endswith(".fits") else src["fits"]
    if not fits_path.is_file():
        raise FileNotFoundError(f"{fits_path} not found")
    data = read_fits(fits_path)
    if data.layout == "reduced":
        raise ValueError(f"{fits_path}: a reduced FITS file has not all .par fields; use the full .fits file")
    directory = Path(outdir) if outdir is not None else fits_path.parent
    out = {ext: directory / p.name for ext, p in src.items()}
    existing = [out[ext].name for ext in ("par", "pf", "kv") if out[ext].exists()]
    if existing and not overwrite:
        raise FileExistsError(f"{directory}: {', '.join(existing)} exist (use overwrite=True / --overwrite)")
    directory.mkdir(parents=True, exist_ok=True)
    meta = dict(data.metadata)
    present = {"par", "pf", "kv"} | {ext for ext in ("fits", "red.fits") if out[ext].is_file()}
    _set_files(meta, out, present)
    if not present & {"fits", "red.fits"}:
        meta.pop("fits_format_version", None)
    n = fits_to_par(fits_path, out["par"])
    write_pf(out["pf"], data.T, data.Q)
    write_kv(out["kv"], meta)
    write_metadata(out["json"], meta)
    logger.info("wrote %s (%d lines)", out["par"], n)
    return out["par"]


def check_fits(
    path: str | os.PathLike, par: str | os.PathLike | None = None, pf: str | os.PathLike | None = None
) -> FitsCheck:
    """Check that a FITS file holds exactly the data of the ``.par`` and ``.pf`` files.

    See :func:`astrolinedata.formats.fits.check_fits`: the line list of the FITS file is
    written as a ``.par`` file and compared with the original, byte for byte and value
    by value; Q(T) value by value. A reduced file (``.red.fits``) is compared column by
    column.

    Parameters
    ----------
    path : str or os.PathLike
        The FITS file (``.fits`` or ``.red.fits``; or the name of the line list without
        extension, then the ``.fits`` file).
    par, pf : str or os.PathLike or None, optional
        The ``.par`` and ``.pf`` files to compare with. Default: those next to the FITS
        file, with the same name (``.pf`` only if it exists).

    Returns
    -------
    astrolinedata.formats.fits.FitsCheck
        The result: ``ok``, ``par_identical``, ``same_values``, ``summary()``, ...

    Raises
    ------
    FileNotFoundError
        If the FITS or the ``.par`` file does not exist.
    ImportError
        If astropy is not installed (extra ``fits``).
    """
    from .formats.fits import check_fits as _check

    files = _line_files(path)
    fits_path = Path(path) if str(path).endswith(".fits") else files["fits"]
    par_path = Path(par) if par is not None else files["par"]
    pf_path = Path(pf) if pf is not None else (files["pf"] if files["pf"].is_file() else None)
    for f in (fits_path, par_path):
        if not f.is_file():
            raise FileNotFoundError(f"{f} not found")
    return _check(fits_path, par_path, pf_path)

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
    "check_fits",
    "from_fits",
    "to_fits",
    "write_fortran_module",
]
