"""Command-line interface: ``astrolinedata [options] <command> ...``.

The CLI is a thin layer over :mod:`astrolinedata.api`. Sub-commands:

``list``
    List the molecules or isotopologues of a database (:func:`~astrolinedata.api.list_species`).
``search``
    Search a molecule or iso slug in all databases (:func:`~astrolinedata.api.search`).
``download``
    Download and convert isotopologues (:func:`~astrolinedata.api.download`); with
    ``--all --db DB`` all datasets of an NLTE database (:func:`~astrolinedata.api.download_all`).
``datasets``
    List the ExoMol line-list datasets of a molecule (:func:`~astrolinedata.api.datasets`).
``local``
    List the converted data in the output directory (:func:`~astrolinedata.api.local_species`).
``updates``
    Show database updates since the local downloads (:func:`~astrolinedata.api.check_updates`).
``refs``
    Write the references of all local data, including the files made by ``combine``,
    to a BibTeX file (:func:`~astrolinedata.api.export_references`).
``compare``
    Compare two LAMDA/RADEX files (NLTE data) and print what differs
    (``pylamda.compare``).
``cache-clear``
    Delete the raw-data cache of a database (:func:`~astrolinedata.api.clear_cache`).
``chianti install``
    Download and install the CHIANTI database astrolinedata is tested with
    (:func:`~astrolinedata.api.install_chianti`).
``fortran``
    Copy the Fortran reader modules into a directory
    (:func:`~astrolinedata.fortran.write_fortran_module`).
``config``
    Show the effective configuration or write a default config file.

Global options: ``-c FILE`` reads an additional config file, ``-v`` shows debug
messages and third-party output. ``--print-completion bash|zsh|tcsh`` prints a shell
completion script (:func:`add_completion`). The exit status is 0 on success, 1 on errors,
when nothing was found or when the user aborted, 2 for invalid arguments or an
unreadable configuration, and 130 on keyboard interrupt. ``compare`` exits as
``diff(1)`` does: 0 if the data agree, 1 if they differ, 2 if a file cannot be read.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import shtab

from . import api
from ._version import __version__
from .backends import BACKENDS, BasecolBackend, NotFoundError, get_backend
from .backends.chianti import CHIANTI_RELEASE
from .config import OUTPUT_FORMATS, USER_CONFIG_PATH, Config, load_config
from .log import logger, setup_logging
from .net import DownloadError
from .species import Isotopologue


#: Header of the BASECOL set rows (:func:`_basecol_row`).
BASECOL_HEADER = "   ID partner scheme      levels      T [K] year rec  file title"


def _basecol_row(iso: Isotopologue) -> str:
    """Format a BASECOL target or collision set as a table row (columns: :data:`BASECOL_HEADER`)."""
    s = iso.extra.get("set")
    if s is None:  # a target of the catalogue
        return f"{iso.molecule:10s} {iso.iso_slug or '(no iso slug)':24s} BASECOL: {iso.formula}"
    levels = "-" if s.n_levels is None else str(s.n_levels)
    t_range = "-" if s.t_range is None else f"{s.t_range[0]:.10g}-{s.t_range[1]:.10g}"
    notes = []
    if s.partner_id is None:
        notes.append("(not LAMDA)")
    if not s.current:
        newer = iso.extra.get("newer")
        notes.append(f"(old, see {newer})" if newer else "(old)")
    return (
        f"{s.id:>5d} {s.partner:<7s} {s.scheme:<11s} {levels:>6s} {t_range:>10s} {s.year or '-':>4} "
        f"{'yes' if s.recommended else 'no':<4} {'yes' if iso.extra.get('downloaded') else 'no':<4} "
        + " ".join([*notes, s.title])
    )


def _iso_row(iso: Isotopologue) -> str:
    """Format one isotopologue as a table row for ``list`` and ``search``."""
    if iso.database == "basecol":
        return _basecol_row(iso)
    if iso.database == "hitran":
        abundance = f"{iso.abundance:.3e}" if iso.abundance is not None else "-"
        return (
            f"{iso.molecule:8s} {iso.iso_slug:22s} M={iso.mol_id:<3d} I={iso.local_iso_id:<3d}"
            f" AFGL={iso.afgl or '-':6s} abundance={abundance}"
        )
    if iso.database in ("lamda", "emaa", "chianti", "cdms"):  # NLTE data: spin isomer, variant, notes
        slug = f"{iso.spin_isomer}-{iso.iso_slug}" if iso.spin_isomer else (iso.iso_slug or "(not mapped)")
        if iso.database == "chianti":
            note = f"{iso.formula}; CHIANTI {iso.version}"
        elif iso.database == "cdms":
            note = f"CDMS: {iso.formula}"
        elif iso.database == "emaa":
            note = (f"{iso.extra['type']} ({iso.version})" if iso.extra.get("type")
                    else "") + f"; EMAA: {iso.extra.get('species')}"
        else:
            note = "; ".join(x for x in (iso.extra.get("variant"), iso.extra.get("label") and
                                         f"LAMDA: {iso.extra['label']}") if x)
        return f"{iso.molecule:10s} {slug:24s} {iso.dataset:16s} {note}"
    if iso.extra.get("recommended", True):
        note = "recommended"
        if iso.version:
            note += f", version {iso.version}"
        if iso.extra.get("other_datasets"):
            note += f"; also: {', '.join(iso.extra['other_datasets'])}"
    else:
        note = "isotopologue has no recommended dataset"
    return f"{iso.molecule:10s} {iso.iso_slug:24s} {iso.dataset:14s} {note}"


def cmd_list(args, cfg: Config) -> int:
    """Run ``astrolinedata list``: print the isotopologues or molecules of a database."""
    if args.all_versions:
        if args.database != "basecol" or not args.molecule:
            print("error: --all-versions needs --db basecol and a molecule: list basecol MOLECULE --all-versions",
                  file=sys.stderr)
            return 1
        be = get_backend(args.database, cfg)
        assert isinstance(be, BasecolBackend)
        entries = be.set_entries(args.molecule, all_versions=True, refresh=args.refresh)
    else:
        entries = api.list_species(args.database, args.molecule, refresh=args.refresh, config=cfg)
    if not entries:
        where = f"for {args.molecule!r} " if args.molecule else ""
        print(f"nothing found {where}in {args.database}")
        return 1
    if args.molecules:
        seen = dict.fromkeys(e.molecule for e in entries)
        print("\n".join(seen))
        return 0
    if any(e.database == "basecol" and "set" in e.extra for e in entries):
        print(BASECOL_HEADER)
    for e in entries:
        print(_iso_row(e))
    return 0


def cmd_search(args, cfg: Config) -> int:
    """Run ``astrolinedata search``: print the matching isotopologues per database."""
    results = api.search(args.query, args.db, config=cfg)
    found = False
    for db, hits in results.items():
        print(f"{db}: {len(hits)} isotopologue(s)")
        for e in hits:
            print("  " + _iso_row(e))
        found = found or bool(hits)
    return 0 if found else 1


def cmd_download(args, cfg: Config) -> int:
    """Run ``astrolinedata download``: download, convert and print the data files."""
    if args.all:
        return _download_all(args, cfg)
    if args.molecule is None:
        print("error: give a molecule, or --all with an NLTE database (--db lamda, emaa, chianti or cdms)", file=sys.stderr)
        return 1
    paths = api.download(
        args.molecule,
        args.isotopologue,
        args.db,
        dataset=args.dataset,
        all_isotopologues=args.all_isos,
        force=args.force,
        output_format=args.output_format,
        allow_large=args.allow_large,
        numin=args.numin,
        numax=args.numax,
        smin=args.smin,
        spin_isomer=args.isomer,
        config=cfg,
    )
    for path in paths:
        for ext in (".par", ".fits", ".red.fits", ".dat"):
            out = path.with_name(path.name.removesuffix(".json") + ext)
            if out.is_file():
                print(out)
    return 0


def _download_all(args, cfg: Config) -> int:
    """Run ``astrolinedata download --all --db DB``: all current datasets of an NLTE database."""
    if args.db is None:
        print("error: --all needs an NLTE database: --db lamda, emaa, chianti or cdms", file=sys.stderr)
        return 1
    others = {
        "a molecule": args.molecule, "an isotopologue": args.isotopologue, "--dataset": args.dataset,
        "--all-isos": args.all_isos, "--isomer": args.isomer, "--numin": args.numin, "--smin": args.smin,
        "--format": args.output_format, "--allow-large": args.allow_large,
    }
    given = [name for name, value in others.items() if value not in (None, False)]
    if given:
        print(f"error: --all downloads everything; it cannot be combined with {', '.join(given)}", file=sys.stderr)
        return 1
    paths, failed = api.download_all(args.db, force=args.force, numax=args.numax, config=cfg)
    for path in paths:
        print(path.with_suffix(".dat"))
    print(f"{len(paths)} datasets written to {cfg.output_dir / args.db}, {len(failed)} failed")
    for name, error in failed:
        print(f"  {name}: {error.splitlines()[0]}")
    return 1 if failed else 0


def cmd_datasets(args, cfg: Config) -> int:
    """Run ``astrolinedata datasets``: print the ExoMol datasets per isotopologue."""
    from .backends.exomol import format_dataset_options

    by_iso = api.datasets(args.molecule, args.isotopologue, refresh=args.refresh, config=cfg)
    if not by_iso:
        print(f"no ExoMol line lists found for {args.molecule} {args.isotopologue or ''}".rstrip())
        return 1
    for slug, options in by_iso.items():
        print(slug)
        print(format_dataset_options(options))
    return 0


def cmd_local(args, cfg: Config) -> int:
    """Run ``astrolinedata local``: print one line per converted isotopologue."""
    metas = api.local_species(args.db, config=cfg)
    if not metas:
        print(f"no converted data in {cfg.output_dir}")
        return 0
    for m in metas:
        pf = m.get("partition_function", {})
        date = (m.get("download") or {}).get("date") or ""
        if m.get("database") == "basecol":  # a downloaded set: no levels or lines of its own
            s = m.get("basecol") or {}
            t = s.get("t_range")
            t_text = f"{t[0]:.10g}-{t[1]:.10g} K" if isinstance(t, list) and len(t) == 2 else "-"
            levels = s.get("n_levels") if s.get("n_levels") is not None else "-"
            print(
                f"{m['database']:7s} {m.get('molecule', ''):8s} {m.get('isotopologue') or '-':22s}"
                f" set {s.get('id', m.get('dataset'))} partner={s.get('partner', '?')} levels={levels}"
                f" T={t_text}  downloaded {(s.get('date') or '')[:10]}"
            )
            continue
        if m.get("kind") == "nlte":
            slug = f"{m['spin_isomer']}-{m['isotopologue']}" if m.get("spin_isomer") else m["isotopologue"]
            partners = ",".join(c["name"] for c in m.get("collision_partners", []))
            print(
                f"{m['database']:7s} {m['molecule']:8s} {slug:22s} {m['dataset']:14s}"
                f" levels={m.get('n_levels')} lines={m.get('n_lines')} partners={partners}"
                f"  downloaded {date[:10]}"
            )
            continue
        print(
            f"{m['database']:7s} {m['molecule']:8s} {m['isotopologue']:22s} {m['dataset']:14s}"
            f" {m.get('output_format', 'par'):4s} lines={m.get('n_lines')}  Q: {pf.get('tmin')}-{pf.get('tmax')} K"
            f"  downloaded {date[:10]}"
        )
    return 0


def cmd_compare(args, cfg: Config) -> int:
    """Run ``astrolinedata compare``: print the differences of two LAMDA/RADEX files.

    Exit status as for ``diff(1)``: 0 if the files hold the same data (within
    ``--rtol``), 1 if they differ, 2 if a file cannot be read or compared.
    """
    import json

    from pylamda import compare as compare_lamda

    try:
        diff = compare_lamda(args.a, args.b, match=args.match, rtol=args.rtol, atol=args.atol)
    except (OSError, ValueError) as exc:
        logger.debug("details", exc_info=True)
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(diff.as_dict(), indent=1))
    else:
        print(f"a: {args.a}\nb: {args.b}")
        print("\n".join(diff.summary(max_items=args.max_items)) or "no differences")
    return 1 if diff else 0


def cmd_add_partner(args, cfg: Config) -> int:
    """Run ``astrolinedata add-partner``: add one partner's rates from another LAMDA file.

    Exit status 0 on success, 2 if a file cannot be read or the partner cannot be added.
    """
    import json

    from .api import add_partner

    try:
        out = add_partner(args.target, args.source, args.partner, args.output, match=args.match,
                          atol=args.atol, replace_existing=args.replace)
    except (OSError, ValueError) as exc:
        logger.debug("details", exc_info=True)
        print(f"error: {exc}", file=sys.stderr)
        return 2
    added = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))["added_partners"][-1]
    print(f"{added['partner']}: {added['n_transitions']} transitions added "
          f"({added['n_dropped']} with levels not in the target), levels matched by {added['level_matching']} "
          f"(max |dE| {added['max_energy_difference']:.3g} cm-1)")
    print(out)
    return 0


def cmd_combine(args, cfg: Config) -> int:
    """Run ``astrolinedata combine``: combine a CDMS file with BASECOL collision rates.

    Prints the report lines and the output path to stdout; the warnings go to the log
    (stderr, shown at the default level). Exit status 0 on success, 2 if the inputs cannot
    be combined or a file cannot be read or written (also if the output exists without
    ``--force``).
    """
    from .api import combine_with_report

    quanta = tuple(n.strip() for n in args.cdms_quanta.split(",")) if args.cdms_quanta else None
    try:
        out, report = combine_with_report(
            args.cdms, args.sets, split=args.split, numax=args.numax, all_levels=args.all_levels,
            allow_unit_dipole=args.allow_unit_dipole, cdms_quanta=quanta, output=args.output,
            force=args.force, config=cfg)
    except (OSError, ValueError) as exc:  # CombineError is a ValueError
        logger.debug("details", exc_info=True)
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print("\n".join(report.lines))
    for warning in report.warnings:
        logger.warning("%s", warning)
    print(out)
    return 0


def cmd_updates(args, cfg: Config) -> int:
    """Run ``astrolinedata updates``: print the update reports.

    A database without a report gets one line: the number of local datasets that were
    checked, or that there is no local data (then nothing was checked).
    """
    reports = api.check_updates(args.db, config=cfg)
    reported = {r.database for r in reports}
    for db in api._databases(args.db):
        if db in reported:
            continue
        n = len(api.backend(db, config=cfg).local_metadata())
        if n:
            print(f"{db}: no updates ({n} local dataset{'s' if n != 1 else ''} checked)")
        else:
            print(f"{db}: no local data, nothing to check")
    for r in reports:
        date = f"[{r.date}] " if r.date else ""
        print(f"{r.database}: {date}{r.title}")
        if r.details:
            print(f"    {r.details}")
        if r.local_version or r.remote_version:
            print(f"    local version: {r.local_version}  remote version: {r.remote_version}")
        if r.species:
            print(f"    concerns: {', '.join(r.species)}")
        elif r.database == "hitran" and r.date:
            print("    (no local species recognised in this entry; check manually)")
    return 0


def cmd_refs(args, cfg: Config) -> int:
    """Run ``astrolinedata refs``: write the BibTeX file of all local data and combined files."""
    n = api.export_references(args.output, args.db, config=cfg)
    if n == 0:
        print(f"no references found (no local data?); {args.output} not written")
        return 1
    print(f"{n} references written to {args.output}")
    return 0


def cmd_cache_clear(args, cfg: Config) -> int:
    """Run ``astrolinedata cache-clear``: delete raw-data caches after confirmation."""
    dbs = list(BACKENDS) if args.database == "all" else [args.database]
    if not args.yes:
        answer = input(f"Delete the raw-data cache of {', '.join(dbs)} in {cfg.cache_dir}? [y/N] ")
        if answer.strip().lower() not in ("y", "yes"):
            print("aborted")
            return 1
    api.clear_cache(dbs, config=cfg)
    return 0


def cmd_chianti_install(args, cfg: Config) -> int:
    """Run ``astrolinedata chianti install``: download and install the pinned CHIANTI database."""
    path = api.install_chianti(force=args.force, config=cfg)
    print(f"CHIANTI {CHIANTI_RELEASE.version} database: {path}")
    return 0


def cmd_to_fits(args, cfg: Config) -> int:
    """Run ``astrolinedata to-fits``: convert downloaded .par/.pf/.json files to FITS."""
    failed = 0
    for path in args.files:
        if args.remove_par:  # to_fits checks before it deletes anything
            print(api.to_fits(path, remove_par=True, reduced=args.reduced))
            continue
        fits_path = api.to_fits(path, reduced=args.reduced)
        if args.check:
            result = api.check_fits(fits_path)
            print(f"{fits_path}: {result.summary()}")
            failed += not result.ok
        else:
            print(fits_path)
    return 1 if failed else 0


def cmd_from_fits(args, cfg: Config) -> int:
    """Run ``astrolinedata from-fits``: write .par/.pf/.kv/.json files from FITS files."""
    for path in args.files:
        print(api.from_fits(path, outdir=args.outdir, overwrite=args.overwrite))
    return 0


def cmd_check_fits(args, cfg: Config) -> int:
    """Run ``astrolinedata check-fits``: compare FITS files with their .par/.pf files."""
    if (args.par or args.pf) and len(args.files) > 1:
        print("error: --par/--pf need exactly one FITS file", file=sys.stderr)
        return 1
    failed = 0
    for path in args.files:
        result = api.check_fits(path, par=args.par, pf=args.pf)
        print(f"{path}: {result.summary()}")
        failed += not result.ok
    return 1 if failed else 0


def cmd_fortran(args, cfg: Config) -> int:
    """Run ``astrolinedata fortran``: copy the Fortran modules and print their paths."""
    for path in api.write_fortran_module(args.directory, fits=not args.no_fits):
        print(path)
    return 0


def cmd_config(args, cfg: Config) -> int:
    """Run ``astrolinedata config``: print the configuration or write a default file."""
    if args.init:
        target = USER_CONFIG_PATH.expanduser()
        if target.exists():
            print(f"{target} already exists; not overwritten")
            return 1
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(Config().to_toml(), encoding="utf-8")
        print(f"wrote {target}")
        return 0
    print(f"# read from: {', '.join(cfg.sources) or '(defaults and environment only)'}")
    print(cfg.to_toml(), end="")
    return 0


#: Names of the command (``[project.scripts]``): the full name and the short alias.
PROG_NAMES = ("astrolinedata", "ald")


def prog_name(argv0: str | None = None) -> str:
    """Name of the command as it was called, for the usage lines of ``--help``.

    Parameters
    ----------
    argv0 : str or None, optional
        The program path (default: ``sys.argv[0]``).

    Returns
    -------
    str
        ``"ald"`` or ``"astrolinedata"`` (:data:`PROG_NAMES`); ``"astrolinedata"`` for
        any other name (e.g. ``python -c``, pytest).
    """
    if argv0 is None:
        argv0 = sys.argv[0] if sys.argv else ""
    name = Path(argv0).stem  # "ald.exe" on Windows -> "ald"
    return name if name in PROG_NAMES else PROG_NAMES[0]


#: Destinations of ``Path`` arguments that name a directory (completed as directories).
DIRECTORY_ARGS = frozenset({"directory", "outdir"})


def add_completion(parser: argparse.ArgumentParser) -> None:
    """Add shell completion to the parser (option ``--print-completion``, via shtab).

    ``ald --print-completion bash`` prints a bash completion script for the
    sub-commands, options and choices (e.g. the database names). Arguments of type
    :class:`~pathlib.Path` and ``--config`` complete file names, those in
    :data:`DIRECTORY_ARGS` directory names. The script is static: it does not run
    Python when the user presses Tab.

    Parameters
    ----------
    parser : argparse.ArgumentParser
        The complete parser of :func:`build_parser` (with all sub-commands).
    """

    def mark(p: argparse.ArgumentParser) -> None:
        for action in p._actions:
            if isinstance(action, argparse._SubParsersAction):
                for sub in dict.fromkeys(action.choices.values()):
                    mark(sub)
            elif action.type is Path or action.dest == "config":
                action.complete = shtab.DIRECTORY if action.dest in DIRECTORY_ARGS else shtab.FILE  # type: ignore[attr-defined]

    mark(parser)
    shtab.add_argument_to(parser, ["--print-completion"], help="print a shell completion script (bash, zsh, tcsh)")


def build_parser(prog: str = "astrolinedata") -> argparse.ArgumentParser:
    """Build the argument parser of the ``astrolinedata`` (or ``ald``) command.

    Each sub-command stores its handler (a ``cmd_*`` function) as ``func`` in the
    parsed arguments.

    Parameters
    ----------
    prog : str, optional
        Program name in the usage lines (``"astrolinedata"`` or ``"ald"``).

    Returns
    -------
    argparse.ArgumentParser
        The parser.
    """
    p = argparse.ArgumentParser(
        prog=prog,
        description="Fetch, convert and manage line data for astrophysics: line lists (HITRAN, ExoMol) and "
                    "NLTE data (LAMDA, EMAA, CHIANTI, CDMS) and collision sets (BASECOL). Short name of the command: ald.",
    )
    p.add_argument("--version", action="version", version=f"astrolinedata {__version__}")
    p.add_argument("-c", "--config", help="additional config file (TOML)")
    p.add_argument(
        "-v", "--verbose", action="store_true",
        help="show debug messages and third-party output (otherwise written to log files)",
    )
    sub = p.add_subparsers(dest="command", required=True)
    dbs = list(BACKENDS)

    s = sub.add_parser("list", help="list the molecules or isotopologues of a database")
    s.add_argument("database", choices=dbs, help="database to list")
    s.add_argument("molecule", nargs="?", help="only this molecule (formula, e.g. H2O)")
    s.add_argument("--molecules", action="store_true", help="print only the molecule names")
    s.add_argument("--refresh", action="store_true", help="download the database catalogue again")
    s.add_argument("--all-versions", action="store_true",
                   help="BASECOL: also old versions of the collision sets of the molecule (marked with the newer ID)")
    s.set_defaults(func=cmd_list)

    s = sub.add_parser("search", help="search a molecule or isotopologue in all databases")
    s.add_argument("query", help="formula (CO), name (water) or iso slug (12C-16O)")
    s.add_argument("--db", action="append", choices=dbs, help="restrict to this database (repeatable)")
    s.set_defaults(func=cmd_search)

    s = sub.add_parser("download", help="download and convert isotopologues")
    s.add_argument("molecule", nargs="?", help="molecule formula (H2O, CO, SiO), formula with mass numbers (13CO) or iso slug (26Al-16O); not with --all")
    s.add_argument(
        "isotopologue", nargs="?",
        help="HITRAN local id (1, 2, ...), AFGL code or iso slug (28Si-16O); default: main isotopologue",
    )
    s.add_argument(
        "--db", choices=dbs,
        help="database (default: guessed; iso slug or --dataset -> exomol, number -> hitran, "
        "molecule only -> hitran if it has the molecule, otherwise exomol)",
    )
    s.add_argument(
        "--dataset",
        help="dataset name, e.g. EBJT, oh2o@daniel (LAMDA file), hfs (EMAA type), 384,526 (BASECOL set IDs); "
             "'all' = all NLTE datasets, BASECOL: all current sets (default: recommended ExoMol dataset, "
             "HITRAN edition, or the only NLTE dataset; BASECOL: the recommended sets)",
    )
    s.add_argument("--all-isos", action="store_true",
                   help="all isotopologues of the molecule (NLTE data: also all spin isomers)")
    s.add_argument(
        "--isomer", choices=["ortho", "para", "meta", "A", "E", "o", "p", "m", "none"],
        help="spin isomer of NLTE data (lamda, emaa), none: datasets without spin isomer; also as prefix "
             "of the isotopologue: ortho-1H2-16O",
    )
    s.add_argument(
        "--all", action="store_true",
        help="all current datasets of an NLTE database (--db lamda, emaa, chianti or cdms); failures are listed at the end",
    )
    s.add_argument("--force", action="store_true", help="download again even if cached")
    s.add_argument(
        "--format", choices=OUTPUT_FORMATS, dest="output_format",
        help="output format: par (.par/.pf/.kv), fits (one .fits file), both, or fits-reduced (one .red.fits "
             "file with only the line data ProDiMo needs); default from the config. "
             "Files of the other format from an earlier download are kept (format both)",
    )
    s.add_argument("--numin", type=float, metavar="CM-1", help="lowest wavenumber to keep [cm-1]")
    s.add_argument(
        "--numax", type=float, metavar="CM-1",
        help="highest wavenumber to keep [cm-1]; CHIANTI, CDMS: highest level energy [cm-1] "
             "(CHIANTI: replaces [chianti] e_max)",
    )
    s.add_argument(
        "--smin", type=float, metavar="S",
        help="lowest line intensity to keep: S(296 K) [cm-1/(molecule cm-2)] as in the line list",
    )
    s.add_argument(
        "--allow-large", action="store_true",
        help="download ExoMol datasets above [exomol] max_transitions (default 1 million)",
    )
    s.set_defaults(func=cmd_download)

    s = sub.add_parser("datasets", help="list the ExoMol line-list datasets of a molecule")
    s.add_argument("molecule", help="molecule formula, e.g. SiO")
    s.add_argument("isotopologue", nargs="?", help="only this isotopologue (iso slug, e.g. 29Si-16O)")
    s.add_argument("--refresh", action="store_true", help="query the ExoMol API again")
    s.set_defaults(func=cmd_datasets)

    s = sub.add_parser("local", help="list the converted data in the output directory")
    s.add_argument("--db", action="append", choices=dbs, help="only this database (repeatable)")
    s.set_defaults(func=cmd_local)

    s = sub.add_parser("updates", help="show database updates since the local downloads")
    s.add_argument("--db", action="append", choices=dbs, help="only this database (repeatable)")
    s.set_defaults(func=cmd_updates)

    s = sub.add_parser(
        "refs", help="write the references of all local data (also of combined files) to a BibTeX file"
    )
    s.add_argument("output", type=Path, help="output BibTeX file (overwritten if it exists)")
    s.add_argument(
        "--db",
        action="append",
        choices=[*dbs, "combined"],
        help="only this database, or 'combined' for the files made by combine (repeatable)",
    )
    s.set_defaults(func=cmd_refs)

    s = sub.add_parser(
        "compare", help="compare two LAMDA/RADEX files (NLTE data): levels, lines, partners, rates",
        description="Compare two LAMDA/RADEX files: what differs from a to b. Levels are matched by "
                    "quantum numbers (or energy and weight), lines and collision rates through the "
                    "levels. Exit status 0 if the data agree within --rtol, 1 if they differ, 2 if a "
                    "file cannot be read.",
    )
    s.add_argument("a", type=Path, help="first file (e.g. the older version)")
    s.add_argument("b", type=Path, help="second file")
    s.add_argument("--rtol", type=float, default=1e-6,
                   help="relative difference of A, frequency or a rate that counts (default 1e-6; "
                        "e.g. 0.3 to list only differences above 30%%)")
    s.add_argument("--atol", type=float, default=1e-3, help="energy tolerance [cm-1] for matching levels by energy")
    s.add_argument("--match", choices=["auto", "quanta", "energy", "index"], default="auto",
                   help="how levels are matched (default: by quanta if unique, otherwise by energy)")
    s.add_argument("--max-items", type=int, default=5, metavar="N", help="items listed per category (default 5)")
    s.add_argument("--json", action="store_true", help="print the full comparison as JSON")
    s.set_defaults(func=cmd_compare)

    s = sub.add_parser(
        "add-partner", help="add one collision partner from another LAMDA file (e.g. e from CHIANTI)",
        description="Add the collision rates of one partner from SOURCE to a copy of TARGET (both LAMDA "
                    "files of the same species). Levels are matched by quantum numbers or energy and "
                    "weight; only transitions between levels of TARGET are added, unchanged. Writes "
                    "<target>+<partner>.dat (or --output) with .json (added_partners) and .kv. Exit "
                    "status 0 on success, 2 on an error.",
    )
    s.add_argument("target", type=Path, help="LAMDA file to extend (not changed)")
    s.add_argument("source", type=Path, help="LAMDA file with the partner, e.g. a CHIANTI conversion")
    s.add_argument("partner", help="partner: H2, p-H2, o-H2, e, H, He, H+ (other spellings: pH2, para-H2, ...)")
    s.add_argument("-o", "--output", type=Path, help="output .dat file (default: <target stem>+<partner>.dat)")
    s.add_argument("--match", choices=["auto", "quanta", "energy", "index"], default="auto",
                   help="how levels are matched (default: by quanta if unique, otherwise by energy)")
    s.add_argument("--atol", type=float, default=None,
                   help="energy tolerance [cm-1] for matching levels by energy (default 0.1)")
    s.add_argument("--replace", action="store_true", help="replace the partner if the target has it already")
    s.set_defaults(func=cmd_add_partner)

    s = sub.add_parser(
        "combine", help="combine a CDMS file with BASECOL collision rates (run by hand)",
        description="Combine the levels and lines of a CDMS file (--db cdms) with the collision rates of "
                    "downloaded BASECOL sets (--db basecol). Levels are matched by quantum numbers; rates of "
                    "coarse BASECOL levels are split with statistical weights (rates of the lowest collider "
                    "level only, one set per partner). Works offline with local files. Writes .dat (LAMDA "
                    "format), .json and .kv to <output_dir>/combined/<molecule>/ (or --output). Exit status "
                    "0 on success, 2 on an error.",
    )
    s.add_argument("cdms", type=Path, help="CDMS .dat file written by 'download --db cdms' (its .json must exist)")
    s.add_argument("sets", nargs="+", metavar="SET",
                   help="BASECOL set: ID (e.g. 384; several as 384,526 or 384 526), set directory or record .json")
    s.add_argument("--split", choices=["statistical"], default="statistical",
                   help="how rates of coarse levels are split over the CDMS levels (default: statistical)")
    s.add_argument("--numax", type=float, metavar="CM-1", help="drop levels above this energy [cm-1]")
    s.add_argument("--all-levels", action="store_true",
                   help="keep all CDMS levels (default: only the levels with collision rates)")
    s.add_argument("--allow-unit-dipole", action="store_true",
                   help="accept a CDMS entry with an unfixed unit dipole moment (A values are wrong)")
    s.add_argument("--cdms-quanta", metavar="N,J",
                   help="names of the CDMS quantum numbers, comma-separated (replaces the names in the .json; "
                        "CDMS QNFMT 112 can mean N,J or J,F)")
    s.add_argument("-o", "--output", type=Path,
                   help="output .dat file (default: <output_dir>/combined/<molecule>/"
                        "<iso_slug>__cdms<tag>__basecol<ids>.dat)")
    s.add_argument("--force", action="store_true", help="overwrite existing output files")
    s.set_defaults(func=cmd_combine)

    s = sub.add_parser("cache-clear", help="delete a raw-data cache (converted files are kept)")
    s.add_argument("database", choices=[*dbs, "all"],
                   help="database to clear, or all (chianti: also the database installed by 'chianti install')")
    s.add_argument("-y", "--yes", action="store_true", help="do not ask for confirmation")
    s.set_defaults(func=cmd_cache_clear)

    s = sub.add_parser("chianti", help="manage the local CHIANTI database")
    chianti_sub = s.add_subparsers(dest="chianti_command", required=True)
    c = chianti_sub.add_parser(
        "install",
        help=f"download CHIANTI {CHIANTI_RELEASE.version} ({CHIANTI_RELEASE.size / 1e6:.0f} MB) into the cache "
             "directory",
        description=f"Download the CHIANTI {CHIANTI_RELEASE.version} database (the version astrolinedata is "
                    f"tested with; {CHIANTI_RELEASE.size / 1e6:.0f} MB from Zenodo, doi:{CHIANTI_RELEASE.doi}) "
                    "and unpack it into <cache_dir>/chianti/database. It is used if neither [chianti] xuvtop "
                    "nor XUVTOP is set.",
    )
    c.add_argument("--force", action="store_true", help="install again if it is already installed")
    c.set_defaults(func=cmd_chianti_install)

    s = sub.add_parser("to-fits", help="convert downloaded line lists (.par/.pf/.json) to FITS files")
    s.add_argument("files", nargs="+", type=Path,
                   help=".par file (or .pf, .json, .kv, or the name without extension) of each line list")
    s.add_argument("--remove-par", action="store_true",
                   help="delete the .par, .pf and .kv files after the conversion (output format fits); "
                        "only if the check (--check) passes")
    s.add_argument("--check", action="store_true",
                   help="check that the FITS file holds exactly the data of the .par and .pf files")
    s.add_argument("--reduced", action="store_true",
                   help="write the reduced layout <name>.red.fits (only the line data ProDiMo needs)")
    s.set_defaults(func=cmd_to_fits)

    s = sub.add_parser("from-fits", help="write .par/.pf/.kv/.json files from FITS files (reverse of to-fits)")
    s.add_argument("files", nargs="+", type=Path, help="FITS file of each line list")
    s.add_argument("--outdir", type=Path, help="directory for the files (default: that of the FITS file)")
    s.add_argument("--overwrite", action="store_true", help="overwrite existing .par, .pf and .kv files")
    s.set_defaults(func=cmd_from_fits)

    s = sub.add_parser("check-fits", help="check that FITS files hold exactly the data of their .par/.pf files")
    s.add_argument("files", nargs="+", type=Path, help="FITS file (.fits or .red.fits) of each line list")
    s.add_argument("--par", type=Path, help=".par file to compare with (default: the one next to the FITS file)")
    s.add_argument("--pf", type=Path, help=".pf file to compare with (default: the one next to the FITS file)")
    s.set_defaults(func=cmd_check_fits)

    s = sub.add_parser("fortran", help="copy the Fortran reader modules into a directory")
    s.add_argument("directory", type=Path, help="target directory (created if missing)")
    s.add_argument("--no-fits", action="store_true", help="skip the FITS reader (needs CFITSIO)")
    s.set_defaults(func=cmd_fortran)

    s = sub.add_parser("config", help="show the effective configuration or create a config file")
    s.add_argument(
        "--init", action="store_true",
        help=f"write a default config file to {USER_CONFIG_PATH} (an existing file is kept)",
    )
    s.set_defaults(func=cmd_config)
    add_completion(p)
    return p


def main(argv: list[str] | None = None) -> int:
    """Run the command-line interface.

    Parses the arguments, loads the configuration, sets up logging and runs the
    sub-command. Expected errors are printed to stderr as ``error: ...`` (with the
    traceback as a debug message) instead of being raised.

    Parameters
    ----------
    argv : list of str or None, optional
        Command-line arguments without the program name. Default: ``sys.argv[1:]``.

    Returns
    -------
    int
        Exit status: 0 on success, 1 on errors, when nothing was found or when the
        user aborted, 2 if the configuration cannot be read, 130 on keyboard
        interrupt. ``compare``: 0 if the data agree, 1 if they differ, 2 if a file
        cannot be read.

    Raises
    ------
    SystemExit
        From argparse, for invalid arguments, ``--help`` and ``--version``.
    """
    args = build_parser(prog_name()).parse_args(argv)
    try:
        cfg = load_config(args.config)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.verbose:
        cfg.verbose = True
    setup_logging(cfg.verbose)
    try:
        return args.func(args, cfg)
    except (NotFoundError, DownloadError, FileNotFoundError, FileExistsError, ImportError, ValueError,
            RuntimeError) as exc:
        logger.debug("details", exc_info=True)
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("interrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
