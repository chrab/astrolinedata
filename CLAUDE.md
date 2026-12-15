# CLAUDE.md

Guidance for Claude Code when working on the `astrolinedata` package.

The design document is `docs/design.md`. Read it before
structural changes. User documentation is in `README.md`.

Formats and conventions of HITRAN, ExoMol, HAPI and PyExoCross (field layouts, units,
abundance scaling, g and Q conventions, quanta notation, file names) are summarised with
page references in `docs/sources.md`. Read it before changing parsing or conversion
code. The papers and manuals themselves are in `refs/` (not in git); full-text copies
for grep are in `refs/text/*.txt`. Search those instead of reading the PDFs (the
HITRAN2024 paper has 72 pages). Regenerate a text copy with
`osascript -l JavaScript refs/pdftext.js "$PWD/refs/<name>.pdf" > refs/text/<name>.txt`
(macOS PDFKit). On Linux use poppler: `pdftotext -layout refs/<name>.pdf refs/text/<name>.txt`
(pages are separated by form feeds instead of `===== PAGE n =====` lines). The ExoMol
quantum-case page (https://www.exomol.com/data/quantum-cases/, quantum-number labels) is
saved as `refs/exomol_quantum_cases.html` with a Markdown copy in
`refs/text/exomol_quantum_cases.txt`. The PyExoCross manual is online only:
https://pyexocross.readthedocs.io/en/latest/

## Environment and commands

Use the pixi environment (Python 3.12 only, because of PyExoCross). The configuration is
in `[tool.pixi.*]` of `pyproject.toml`, the exact versions in `pixi.lock` (committed).

```bash
pixi install                      # .pixi/envs/default: editable astrolinedata, all extras, dev extra, wget
pixi run test                     # offline tests (real HTTP requests fail)
pixi run test --network           # also hits hitran.org, exomol.com, LAMDA, EMAA, CDMS
pixi run test --network --large   # plus the CH3 HITRAN/ExoMol comparison (~350 MB, 9 GB RAM)
pixi run -e fortran test          # with gfortran and CFITSIO (environment "fortran")
pixi run lint                     # ruff check src tests (classic default rules)
pixi run docs                     # sphinx-build -W -b html docs docs/_build/html
pixi run build                    # sdist and wheel (hatchling) into dist/
pixi run astrolinedata --help
```

- pixi is in `~/.pixi/bin` (not on the PATH of the Claude Code sandbox). Inside the sandbox
  set the caches to `$TMPDIR` (`PIXI_CACHE_DIR`, `RATTLER_CACHE_DIR`, `UV_CACHE_DIR`,
  `XDG_CACHE_HOME`; `~/.cache/rattler` is read-only there) and allow the hosts
  `conda.anaconda.org`, `pypi.org`, `files.pythonhosted.org`, `conda-mapping.prefix.dev`
  for `pixi lock`/`pixi install`.
- pylamda comes from PyPI (`pylamda>=0.2.2`). To test with the local clone:
  `pixi run python -m pip install --no-deps -e ../pylamda` (undone by the next `pixi install`).
- The old conda env `LINEDATA` (with an astropy/numpy combination that breaks 12 FITS and
  PyExoCross tests) is no longer needed; the pixi environment passes all tests.
- `conda run` does not pass stdin: run Python from a script file, not a heredoc.
- `HITRAN_API_KEY` is set as a conda env variable of `LINEDATA` (not needed by the current
  code, see below).

## Layout

```plaintext
src/astrolinedata/
  api.py            high-level functions (download, resolve = database guess, datasets,
                    search, list_species, local_species, check_updates, export_references,
                    clear_cache)
  cli.py            argparse CLI, thin layer over api.py
  config.py         TOML config + env overrides (see module docstring for the order)
  species.py        Isotopologue dataclass, ExoMol-style iso slugs from HITRAN formulas
  formats/par.py    160-char .par writer/reader/checker (writer only for future sources/tests)
  formats/pf.py     .pf with line-count header
  formats/fits.py   FITS writer (streams the .par in chunks) and reader; layout in docs/design.md
  backends/nlte.py  common base of the NLTE backends (.dat/.json/.kv output, metadata)
  backends/lamda.py LAMDA: catalogue = curated table backends/lamda_species.json + molecule
                    pages; versions = HTTP Last-Modified; updates incl. database.history
  backends/emaa.py  EMAA: species names parsed (ortho-H2[18O]); datasets = transition types
                    (rot, hfs, ...; archived: rot-<date>); undocumented JSON/POST interface;
                    BibTeX via Crossref (keys get a DOI hash); updates incl. /whatsnew
  backends/chianti.py CHIANTI (local database, XUVTOP): atoms/ions -> LAMDA via ChiantiPy
                    (extra "chianti"); chianti_to_lamda() is pure (tested without ChiantiPy)
  (LAMDA/RADEX files: read, write, compare, add_partner come from pylamda, a dependency,
                    https://github.com/chrab/pylamda, local clone /home/rab/git/pylamda;
                    partners by ID, the LAMDA format strictly: backends/nlte.check_supported
                    refuses files with other partners (pylamda checks C01, C03, C11, e.g.
                    EMAA's p-H2O/o-H2O/CO); api.add_partner writes .dat/.json/.kv; design in
                    docs/design_nlte.md)
  metadata.py       .json and Fortran-friendly .kv files
  references.py     verified BibTeX entries (DOIs checked against doi.org)
  log.py            logging; captured_output() sends third-party output to log files
  backends/base.py  Backend ABC: catalogue, find, download, convert, check_updates;
                    _write_outputs() writes the configured format after convert()
  backends/hitran.py
  backends/exomol.py
  fortran/astrolinedata_reader.f90        Fortran 2008 reader (.par/.pf/.kv), tested with gfortran
  fortran/astrolinedata_reader_fits.f90   FITS reader (CFITSIO), same derived type
tests/              data/ holds real catalogue pages and sample files as fixtures
skills/astrolinedata/SKILL.md  Claude skill for *using* ald in other projects (link it into
                    ~/.claude/skills); update it when commands, options or outputs change
docs/               Sphinx documentation (Read the Docs: .readthedocs.yaml, docs/requirements.txt);
                    user guide pages in .rst, api/ = autodoc pages, design.md via MyST
```

## Rules

- ExoMol data is converted by PyExoCross and used **as is**. Wrap it, never change
  its output (only move files, add the .pf count header, write metadata). The only
  options we choose are the quantum-number labels/formats (`exomol.select_quanta`).
- HITRAN line lists are the native records from the server, copied unchanged.
- `.par` and `.pf` of one isotopologue always come from the same source (g_i convention).
- One FITS layout for all databases: every column and keyword is always written (no value
  = unknown), and the same quantity has the same keyword name for every source. Changing
  the layout means bumping `FITS_FORMAT_VERSION` and updating the Fortran FITS reader.
- The Fortran readers expose **every** line-list field (the calling code decides what it
  uses), and the text and FITS reader must give identical `ald_linelist` contents. A new
  field goes into `ald_allocate_lines`, both readers and `tests/test_fortran.py`.
- Docstrings: NumPy style (napoleon), types written in the docstring (`autodoc_typehints =
  "none"`), units in square brackets. Public names get full sections (Parameters, Returns,
  Raises, Attributes for dataclasses); private helpers a short docstring. Constants users
  may need get a `#:` comment. The docs must build with `sphinx-build -W`, as on Read the
  Docs. A new module needs an `automodule` entry in `docs/api/`; a user-visible change
  needs the matching user-guide page (`docs/*.rst`) updated, the Fortran page by hand
  (and `skills/astrolinedata/SKILL.md` if it names the changed command or output).
- Tests must not write outside `tmp_path`; `conftest.py` isolates config and directories.
- Filtering: wavenumber range and intensity cutoff at 296 K (`smin`), for ExoMol through
  PyExoCross (`conversion_min_freq/max_freq`, `conversion_threshold`), for HITRAN with
  `filter_par`. No cutoff at another temperature yet (docs/design.md "Selection and
  filtering").

## Gotchas found during development

- **Split ExoMol transition files**: big datasets come as wavenumber segments
  (`12C-1H3__AYYJ__00000-01000.trans.bz2`, ...; CH3/AYYJ: 10 files, 2.06e9 transitions,
  18 GB). The raw cache is complete only with as many current-version files as
  `number_of_transition_files` in the `.def.json` (`ExomolBackend._raw_problem`);
  `<name>_v2.trans.bz2` / `<name>__<yyyymmdd>.trans.bz2` are old versions and do not count.
  PyExoCross unpacks transition files > 1 GB into `<raw>/decompressed/` (stays in the cache).
- **HITRAN line API** (`https://hitran.org/lbl/api?iso_ids_list=<global id>&numin=0&numax=1000000`):
  needs no API key. Without gzip its `Content-Length` counts 2 bytes per line ending but
  sends 1. `urllib` silently truncated downloads, so the code uses `requests` (gzip, chunked),
  validates every line (160 chars, M/I prefix) and retries 3 times.
- Write numbers in URLs as plain integers (`1e+06` turns into `1e 06`).
- **HAPI**: `db_begin()` loads every table in the folder into memory, so it is not used
  for lines. Only `partitionSum` and `TIPS_2025_ISOT_HASH` (native T range) are used;
  TIPS does not extrapolate.
- **PyExoCross** stores `sys.stdout` at import time (`pyexocross.base.log._ORIGINAL_STDOUT`).
  Never import it while stdout is redirected, and never `importorskip` it in tests (that
  hides the bug); use `importlib.util.find_spec`.
- PyExoCross writes to `<save_path>/conversion/ExoMol2HITRAN/` and `<save_path>/partition/`
  and downloads with `wget` (must be on PATH).
- `exomol.all` lists only isotopologues that have a recommended dataset (e.g. only
  28Si-16O for SiO). For the others, and to check explicit dataset names, `find()` uses
  the ExoMol API `https://exomol.com/api/?molecule=<M>&datatype=linelist` (the API
  PyExoCross uses internally; PyExoCross has no public function to list datasets). The
  API keys isotopologues by formula ("(28Si)(16O)"); the slug comes from the file URLs.
- `ExomolBackend.list_species(molecule)` merges exomol.all with the API (all isotopologues,
  one entry per dataset); `find()` uses only exomol.all (`_master_species`) plus the API
  for the dataset choice. `Backend.search()` maps an iso slug to the molecule by element
  composition (`species.slug_composition`).
- exomol.all can list two recommended datasets for one isotopologue (CO 12C-16O: 4thplus
  and Li2015); `find()` takes the first one listed.
- No `--db`: `api.resolve()` guesses the database (iso slug -> ExoMol, number -> HITRAN,
  see its docstring). HITRAN reads numbers <= 35 as local ids, so small AFGL codes are
  ambiguous; slugs that both databases know go to ExoMol unless `--db hitran`.
- The HITRAN home page has two panels with the same `news-section` markup; only the one
  after the "Database Updates" heading is parsed.
- PyExoCross writes `0.0` into all quanta fields unless it gets QN labels. It does not
  check the 15-character width, rounds values to the declared `.def.json` format
  (MgH Omega `I5` but 0.5 in the data), and turns a combined format like `%7d/%7.1f`
  into an invalid Python format string. `select_quanta` handles all three.
- The ExoMol states-file layout is positional: ID, E, g, J, optional unc/tau/gfactor,
  quantum numbers, `Auxiliary:` fields. Do not identify fields by name: `gtot` is the
  degeneracy, `Gtot` an H2O symmetry label.
- `tests/data/exomol/SiO/29Si-16O/EBJT` is a subset of the real data (v <= 1, J <= 10:
  22 states, 40 transitions, original state IDs) for an offline PyExoCross run.
- FITS quanta columns are int32 codes into `QN_GLOBAL`/`QN_LOCAL` (numbered by first
  appearance, row by row, upper before lower, so chunking does not change the file);
  `ierr`/`iref` are `6B` vectors with 255 = blank.
- FITS conversion is lossless in the values, not in the text: PyExoCross formats some
  fields differently from HITRAN (`0.070` vs `.0700` for gamma_air), so `fits_to_par()`
  reproduces HITRAN files byte for byte but ExoMol files only value for value.
- astropy writes `None` as an undefined keyword value and reads it back as `None`; a
  failed checksum check in astropy is only a warning.
- The pixi environment `fortran` has CFITSIO (conda-forge, with the Fortran wrappers); the Fortran FITS
  test finds it via `sys.prefix/lib` or `ASTROLINEDATA_CFITSIO_LIBDIR`.
- **CHIANTI/ChiantiPy**: ChiantiPy reads `XUVTOP` once, at import (`ChiantiPy.tools.data`
  loads masterlist, ip, abundances), so the backend sets it before the first import and
  refuses a second database in the same process. `ecm = -1` = no observed energy
  (`ecmth` used); negative `.wgfa` wavelength = from theoretical energies, 0 = two-photon.
  CHIANTI numbers levels by theoretical energy, so `lvl2` can lie below `lvl1` in
  observed energy (O II, Fe II/III): such transitions are turned around, A and rates
  times g(lvl2)/g(lvl1), each listed in `chianti.swapped` (decided 2026-11-17). Negative
  fit rates: by default 0 up to the highest negative temperature (`chianti.zeroed_rates`;
  `[chianti] negative_rates = "drop-temperatures"` = old rule; decided 2026-12-14). `tests/conftest.py` removes
  `XUVTOP`; `test_real_chianti_ne3` uses the user's database if set at collection time.
  Importing ChiantiPy also imports matplotlib (MPLCONFIGDIR warnings in the sandbox).
- Inside the Claude Code sandbox, pyarrow prints harmless `sysctlbyname ... Operation not
  permitted` lines.
