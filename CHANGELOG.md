# Changelog

## Unreleased

- Bugfix: ExoMol downloads of ions (e.g. `ald download CH+ --db exomol`) failed. exomol.all
  names the molecule `CH+`, ExoMol's paths use `CH_p`: the size check, the raw cache
  directory, the PyExoCross conversion and `ald updates` used `CH+`.
- Feature: Claude skill `skills/astrolinedata/SKILL.md` for using `ald` from Claude Code in
  other projects (link the folder into `~/.claude/skills/`).
- Change: requires pylamda 0.2.2 (`pylamda info`, used by the skill).
- Change: CHIANTI collision fits with negative rates no longer remove temperatures for the
  whole partner. By default (`[chianti] negative_rates = "zero-low-branch"`) the rates of
  such a transition are 0 up to the highest temperature with a negative value, and all
  temperatures are kept (S II with `e_max = 300000`: 10–30 000 K instead of 4000–30 000 K).
  The `.json` lists the transitions (`chianti.zeroed_rates`, `chianti.dropped_transitions`).
  `"drop-temperatures"` keeps the old rule. Existing files change only when converted again
  (`--force`).
- Change: the notes that the CHIANTI conversion writes into the `.dat` file start with
  `! astrolinedata <version> chianti:`, like the notes of pylamda (`! pylamda <version> fix:`).
- Bugfix: CHIANTI conversions sort the levels by energy (pylamda's fix L01) instead of
  keeping CHIANTI's order. Where observed energies are inverted (e.g. Mg II 3d ²D, Fe II),
  turned-around transitions had up < low, which ProDiMo refuses. The `.json` gives the
  CHIANTI number of each level (`chianti.chianti_levels`) and the number of moved levels
  (`chianti.levels_moved`). Convert existing CHIANTI files again with `download --force`.

## 0.3.0 (2026-12-14)

- Docs: the user guide has "LTE data" (HITRAN, ExoMol, output files) and "NLTE data"
  (one page per database, combine); new section on the ExoMol → HITRAN conversion.
- Docs: the index page covers all databases, the two output formats (with references)
  and `combine`.
- Feature: shell completion: `ald --print-completion bash|zsh|tcsh` prints a completion
  script for the sub-commands, options, database names and files (new dependency `shtab`).
  The bash scripts are installed to `<environment>/share/bash-completion/completions/`,
  where bash-completion 2.12 or newer finds them without setup.
- Change: the default of `[chianti] e_max` is 150 000 K (about 104 000 cm⁻¹; before:
  100 000 K), so CHIANTI conversions keep more high levels. Set `e_max = 100000.0` for the
  old limit.
- Feature: `ald chianti install [--force]` (`ald.install_chianti`) downloads the CHIANTI
  database astrolinedata is tested with (11.0.2, 607 MB from Zenodo, MD5 checked) into
  `<cache_dir>/chianti/database/11.0.2`. The CHIANTI backend uses it if neither
  `[chianti] xuvtop` nor `XUVTOP` is set. `cache-clear chianti` deletes it.
- Change: without a CHIANTI database, `search --db chianti` logs an INFO message that names
  `ald chianti install`; a search of all databases no longer warns (before: a warning in
  both cases). `list` and `download` give the same hint in the error.
- Feature: `updates` reports when the CHIANTI database in use is not version 11.0.2.
- Feature: `net.download_file` downloads large files in chunks and checks size and MD5.
- Feature: BASECOL backend (`--db basecol`): `list` shows the collision sets of a molecule
  (`--all-versions` also old ones); `download` stores the original files of the
  recommended current sets (`--dataset 384,526` or `all` choose sets) and a record `.json`.
- Feature: `combine` (`ald combine CDMS_DAT SET [SET ...]`, `ald.combine`): joins a CDMS
  file with BASECOL rates into one LAMDA file, run by the user. Levels are matched by
  quantum numbers; rates of coarse levels are split statistically (Faure & Lique 2012).
  Only the lowest collider level is used. Options `--numax`, `--all-levels`,
  `--cdms-quanta`, `--allow-unit-dipole`, `--force`, `-o`.
  The rates are rounded to the significant digits of the BASECOL rate file.
  The partner line has the DOI of the BASECOL set and, for split rates, of Faure & Lique 2012. The DOIs have the prefix `doi:`.
  `ald refs` (`export_references`) includes the combined files; `--db combined` selects only them.
- Feature: CDMS conversions store the names of the quantum numbers (`cdms.quanta`) and use
  a reviewed dipole table (`cdms_dipoles.json`, empty so far) for unit-dipole entries.
- Bugfix: ExoMol conversions use the PyExoCross Parquet range cache (new option
  `[exomol] pyexocross_cache`, default `"parquet"`). In memory mode, PyExoCross 1.1.22 writes
  wrong lines when transitions with ν < 0 are dropped (e.g. 27Al-16O ATP).
- Bugfix: ExoMol conversions stop if PyExoCross writes a faulty `.par` file (lines not 160
  characters long, or `nan` in a number; PyExoCross 1.1.22, e.g. 27Al-16O ATP); before,
  only a warning. An earlier output is kept.
- Change: `check_par` also reports `nan`/`inf` in numeric fields (`ParCheck.describe()`).
- Bugfix: ExoMol downloads without an isotopologue use the main isotopologue, not the first
  one in `exomol.all` (e.g. `1H-2H-16O` for H2O, `26Al-16O` for AlO).
- Bugfix: Workaround for PyExoCross 1.1.22: conversions failed with "Table schema does not
  match" when transitions refer to states without energy (e.g. 26Al-16O ATP).
- Feature: Warning (also in the `.json`) when ExoMol states have no energy; PyExoCross leaves
  the transitions to these states out.
- Feature: Status line during ExoMol conversions (elapsed time, PyExoCross step and progress).
- Feature: An iso slug alone selects its molecule (`ald download 26Al-16O` = AlO, 26Al-16O).
- Feature: Formulas as the database writes them (`12CH213CH2`) and short forms (`13CCH4`)
  select the isotopologue with the same isotopes, if only one has them.

## 0.2.2 (2026-12-03)

- Change: The extra `exomol` limits numpy to < 2 (PyExoCross supports only numpy 1);
  without it, numpy 2 is allowed.
- Change: beautifulsoup4 moved to the extra `exomol` (only PyExoCross needs it).
- Feature: Extra `all`: all optional features (`exomol`, `fits`, `chianti`), without `dev`.
- Docs: `llms.txt` and `llms-full.txt` with the documentation (sphinx-llms-txt).

## 0.2.1 (2026-12-03)

- Feature: Short command name `ald` (alias of `astrolinedata`); `--help` shows the name
  that was called.
- Docs: Shorter README; the details are in the documentation.
- Docs: README badges (Python, documentation, coverage, license); GitHub workflow for
  tests, coverage and docs.
- Docs: Workflow that publishes tagged releases on TestPyPI and, after approval, on PyPI.

## 0.2.0 (2026-12-03)

- Feature: CDMS backend: levels and lines as LAMDA files (no collision data).
- Feature: Output format `fits-reduced` (`.red.fits`, only the line data ProDiMo needs);
  Fortran reader `ald_read_fits_red`.
- Feature: `to-fits`, `from-fits` and `check-fits` for downloaded line lists.
- Feature: Isotopologues as formulas with mass numbers (`13CO`, `H13CO+`, `HDO`).
- Feature: CHIANTI backend: atoms and ions from a local CHIANTI database as LAMDA files;
  `--numax` sets the level limit.
- Feature: LAMDA and EMAA backends for NLTE data, with spin-isomer and `--dataset all`
  selection.
- Feature: `download --all` for the NLTE databases.
- Feature: `compare` and `add-partner` for LAMDA files.
- Feature: Wavenumber range and intensity cutoff (`--numin`, `--numax`, `--smin`).
- Feature: Wavelength range of the lines in all output formats.
- Feature: Pause between downloads from the same server (`[network] delay`, 0.5 s).
- Feature: Fortran helpers for whole lines (`ald_get_line`, `ald_select_lines`,
  `ald_sort_index`).
- Change: `--format fits` keeps the `.par`/`.pf`/`.kv` files of an earlier download.
- Change: LAMDA files are read and written with pylamda.
- Change: ExoMol partition functions from the dataset's `.pf` file; downloads above
  1 million transitions need `--allow-large`.
- Change: The update check says per database what it checked.
- Change: Development with pixi and hatchling instead of Poetry.
- Bugfix: LAMDA pages linked without quotes were missing (C2H, C2S, CH2).
- Bugfix: False ExoMol recommendation report with several recommended datasets.
- Bugfix: `--all-isos` skips isotopologues that cannot be resolved, and selects datasets
  without spin isomer correctly.
- Bugfix: Update checks report unreachable HITRAN, LAMDA and EMAA pages instead of
  using cached copies.
- Bugfix: NLTE downloads no longer need astropy when FITS output is configured.
- Bugfix: `hitran_style_formula` for charges of 2 and more.
- Bugfix: Fortran reader reads a blank isotopologue code as 1.
- Bugfix: Fortran 2008 `error stop` in the reader usage examples.
- Bugfix: `beautifulsoup4` dependency of PyExoCross.
- Docs: Sphinx documentation and logo.

## 0.1.0 (2026-11-14)

- Feature: Download and conversion of HITRAN and ExoMol line lists and partition
  functions to `.par`, `.pf`, `.kv` and `.json`; FITS output; Fortran readers.
