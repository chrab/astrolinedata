<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/_static/astrolinedata-logo-dark.svg">
    <img src="docs/_static/astrolinedata-logo.svg" alt="astrolinedata" width="600">
  </picture>
</h1>

Download, cache and convert molecular line data for astrophysical codes.

`astrolinedata` fetches line lists and partition functions from **HITRAN** and
**ExoMol** and writes them in one common format:

- line lists: HITRAN 160-character `.par` files
- partition functions: `.pf` text files (first line = number of data lines, then `T [K]  Q(T)`)
- metadata: `.json` (provenance, conversion settings, references) and `.kv`
  (`key = value`, easy to read from Fortran)

or, with `--format fits`, everything of one isotopologue in **one FITS file** (see
[FITS output](#fits-output)).

The data is meant for codes that do their own (LTE) calculations from ν, A, g′, g″,
E″ and Q(T), e.g. ProDiMo. A Fortran reader module is included.

It also fetches **NLTE data** (energy levels, Einstein A, collision rates) from
**LAMDA** and **EMAA**, and converts atoms and ions from a local **CHIANTI** database,
all written in the LAMDA/RADEX format with references and metadata.

## Installation

Python 3.12 is required (PyExoCross supports only 3.12).

```bash
pip install -e ".[exomol]"      # in an existing Python 3.12 environment
```

For development use pixi: `pixi install` creates the environment (Python 3.12, all
extras, the `dev` extra with pytest, ruff and Sphinx), then `pixi run test`, `pixi run
lint`, `pixi run docs` (see `docs/development.rst`). Without pixi, install the `dev`
extra: `pip install -e ".[dev]"`.

ExoMol support needs PyExoCross (`pip install "astrolinedata[exomol]"`) and `wget`.
FITS output needs astropy (`pip install "astrolinedata[fits]"`).
CHIANTI needs ChiantiPy (`pip install "astrolinedata[chianti]"`) and a local CHIANTI
database (directory in `[chianti] xuvtop` or the environment variable `XUVTOP`).

## Command line

`ald` is a short alias of `astrolinedata` (e.g. `ald search CO`).

```bash
astrolinedata list hitran CO                  # isotopologues of CO in HITRAN
astrolinedata list exomol --molecules         # all ExoMol molecules
astrolinedata search SiO                      # search all databases
astrolinedata search 29Si-16O                 # search an isotopologue by iso slug
astrolinedata search H13CO+                   # ... or by formula with mass numbers (13CO, HDO, DCO+)
astrolinedata download CO                     # HITRAN, main isotopologue
astrolinedata download H2O 2                  # HITRAN local isotopologue id 2 (H2-18O)
astrolinedata download CO --all-isos          # all CO isotopologues
astrolinedata download SiO 28Si-16O           # ExoMol (iso slug), recommended dataset
astrolinedata download SiO 28Si-16O --dataset EBJT
astrolinedata download CO 13C-16O --db hitran # iso slug, but from HITRAN
astrolinedata download SiO 28Si-16O --format fits  # one .fits file instead of .par/.pf/.kv
astrolinedata to-fits out/hitran/OH/16O-1H__HITRAN2024.par  # .fits from a downloaded .par (--check, --remove-par)
astrolinedata check-fits out/hitran/OH/16O-1H__HITRAN2024.fits  # same data as the .par/.pf?
astrolinedata from-fits out/hitran/OH/16O-1H__HITRAN2024.fits   # .par/.pf/.kv/.json again
astrolinedata download CH3 12C-1H3 --numin 0 --numax 2000 --allow-large  # only 0-2000 cm-1
astrolinedata download CH3 12C-1H3 --numax 200 --smin 1e-28 --allow-large  # and S(296 K) >= 1e-28
astrolinedata datasets SiO                    # ExoMol datasets per isotopologue
astrolinedata local                           # converted data on disk
astrolinedata updates                         # changes since the downloads
astrolinedata refs references.bib             # BibTeX for all local data
astrolinedata fortran path/to/prodimo/src     # copy the Fortran reader modules
astrolinedata cache-clear exomol              # delete raw downloads (output kept)
astrolinedata config                          # show the effective configuration
```

**Database and dataset.** Without `--db` the database is guessed from how the
species is given:

| Given | Database |
| --- | --- |
| `--dataset NAME` | ExoMol (HITRAN for `HITRAN2024`) |
| iso slug, e.g. `28Si-16O` | ExoMol; HITRAN if ExoMol does not have it |
| number (HITRAN local id, AFGL code) or HITRAN formula | HITRAN |
| molecule only | HITRAN if it has the molecule, otherwise ExoMol |

A formula with mass numbers (`13CO`, `C18O`, `H13CO+`, `HC15N`, `N15NH+`; `D`/`T` for
hydrogen: `HDO`, `DCO+`) is read as the parent molecule plus the iso slug, if the
database knows that isotopologue: `download H13CO+ --db emaa` = `download HCO+
1H-13C-16O_p --db emaa`. Known molecule names always win, and a number below 10
between two atoms is a count (`C2H`, `HC3N`).

The chosen database is printed. For ExoMol the recommended dataset is used by
default. If an isotopologue has no recommended dataset, the only available one is
used; if there are several, the command stops and lists them so you can pick one
with `--dataset`. The dataset list comes from the ExoMol API (the same one
PyExoCross uses) and is cached for 7 days.

Add `-v` to see debug messages and the output of HAPI/PyExoCross/wget (otherwise
it goes to log files in `<cache>/<database>/logs/`).

**Large datasets and wavenumber ranges.** Some ExoMol datasets are huge (CH3/AYYJ: 2
billion transitions, 18 GB download, ~330 GB as `.par`). Above `[exomol] max_transitions`
(default 1 million) the download stops and shows the size; `--allow-large` overrides
it (the limit counts the transitions to be read, with a range those of the overlapping
files). `--numin`/`--numax` [cm-1] convert only that wavenumber range: ExoMol downloads only
the transition files (wavenumber segments) that overlap it, HITRAN selects it from the
cached full list. The files get the range in their name (`12C-1H3__AYYJ__0-2000.par`).
`--smin` [cm-1/(molecule cm-2)] keeps only lines with S(296 K) >= smin (S as in the line
list: HITRAN with, ExoMol without natural abundance; files named `...__Smin1e-28.par`).
The cutoff is at 296 K: it drops lines that are weak at room temperature but strong in
hot gas.

**NLTE data (LAMDA, EMAA, CHIANTI)** are never guessed; give `--db lamda`, `--db emaa`
or `--db chianti`:

```bash
astrolinedata download CO --db lamda                 # LAMDA co.dat
astrolinedata download H2O --db emaa --isomer ortho  # spin isomer (or ortho-1H2-16O)
astrolinedata download HCN --db emaa --dataset all   # all transition types: __rot, __hfs, __hfs-hot
astrolinedata download --all --db lamda              # every current LAMDA datafile
astrolinedata download "Ne III" --db chianti         # local CHIANTI database: e and H+ rates
astrolinedata download CO+ --db cdms                 # CDMS: levels and lines, no collision data
```

Output: `<output>/<db>/<molecule>/[<isomer>-]<iso_slug>__<dataset>.dat` (LAMDA format,
references in EMAA's `-- Ref:` style; only the standard collision partners H2, p-H2,
o-H2, e, H, He, H+), plus `.json` and `.kv`. LAMDA files are handled with
[pylamda](https://github.com/chrab/pylamda): `pylamda.read(path)` reads any LAMDA file,
`pylamda.compare(a, b)` (CLI: `astrolinedata compare a.dat b.dat --rtol 0.3`)
reports what differs, including rate ratios per temperature, and `ald.add_partner(a, b, "e")`
(CLI: `astrolinedata add-partner a.dat b.dat e`) copies one collision partner from `b`
into a new file `a+e.dat`. Details: `docs/nlte.rst`.

## Python

```python
import astrolinedata as ald

ald.search("water")
paths = ald.download("CO")                       # -> [.../hitran/CO/12C-16O__HITRAN2024.json]
ald.download("SiO", "28Si-16O")                  # ExoMol, recommended dataset
ald.download("SiO", "28Si-16O", dataset="EBJT")
ald.download("CO", "13C-16O", database="hitran")
ald.download("CO", output_format="fits")         # "par" (default), "fits", "both" or "fits-reduced"
data = ald.read_fits(".../hitran/CO/12C-16O__HITRAN2024.fits")
data.header["MASS"], data.lines["nu"], data.T, data.Q, data.metadata
ald.fits_to_par("in.fits", "out.par")            # .par from a FITS file
ald.to_fits("out/hitran/OH/16O-1H__HITRAN2024.par")  # .fits from a downloaded .par/.pf/.json
ald.check_fits("out/hitran/OH/16O-1H__HITRAN2024.fits").summary()  # compare with the .par/.pf
ald.from_fits("out/hitran/OH/16O-1H__HITRAN2024.fits")  # .par/.pf/.kv/.json from the FITS file
ald.datasets("SiO")                              # {iso slug: [DatasetInfo, ...]}
for meta in ald.local_species():
    print(meta["database"], meta["isotopologue"], meta["n_lines"])
reports = ald.check_updates()
```

## Configuration

Settings come from (later wins): defaults, `~/.config/astrolinedata/config.toml`,
`./astrolinedata.toml`, the file in `$ASTROLINEDATA_CONFIG`, `-c FILE`, and the
environment variables `ASTROLINEDATA_CACHE_DIR`, `ASTROLINEDATA_OUTPUT_DIR`,
`HITRAN_API_KEY`. `astrolinedata config --init` writes a template.

```toml
[paths]
cache_dir = "~/.cache/astrolinedata"   # raw downloads, one directory per database
output_dir = "~/astrolinedata"         # converted files

[partition_function]
tmin = 5.0
tmax = 10000.0
tstep = 5.0

[hitran]
q_source = "hapi"    # "hapi" (TIPS_2025 via HAPI) or "qfile" (hitran.org/data/Q/q<N>.txt)
api_key = ""         # not needed for the current HITRAN line API

[exomol]
max_transitions = 1000000   # larger datasets need --allow-large; 0 = no limit

[chianti]
xuvtop = ""          # CHIANTI database; "" = environment variable XUVTOP
e_max = 100000.0     # [K] highest level energy kept
temperatures = [10.0, 100.0, 1000.0, 10000.0]   # [K] rate grid (default: 23 values, 10-30000 K)

[output]
format = "par"       # "par" (.par/.pf/.kv), "fits" (one .fits file), "both" or "fits-reduced" (.red.fits)

[logging]
verbose = false
```

## Output layout and conventions

```
<output_dir>/<database>/<molecule>/<isotopologue>__<dataset>.par
                                                         .pf
                                                         .json
                                                         .kv
                                                         .fits       (--format fits/both)
                                                         .red.fits   (--format fits-reduced: only what ProDiMo needs)
                                                         .def.json   (ExoMol only, original)
```

Isotopologues are named in ExoMol style for all databases (`1H2-16O`, `12C-16O2`,
`14N-16O_p`). One isotopologue per file; `.par` and `.pf` always come from the same
source, so the statistical weights and Q(T) use the same nuclear-spin convention.

| | HITRAN | ExoMol |
| --- | --- | --- |
| line list | native HITRAN records, unchanged | converted by PyExoCross, unchanged |
| intensity S | includes the natural abundance | per molecule of the isotopologue |
| M/I ids in `.par` | HITRAN ids | dummy `99`/`1` |
| quanta fields | HITRAN layout per molecule class | states-file labels, e.g. `X2SIGMA+  8` / `20.5  0.5-f` (layout in the `.json`, `line_list.quanta`) |
| Q(T) | HAPI TIPS_2025 (or q-file), grid cut at the TIPS T_max | PyExoCross, 5–10000 K |

The metadata records which convention applies (`abundance_scaled`). Missing
broadening values are written as blank fields; the Fortran reader flags them.

The `.json` file is always written; with `--format fits` it sits next to the `.fits`
file, and `.par`/`.pf`/`.kv` are not kept.

## FITS output

One uncompressed FITS file per isotopologue, with the same layout for all databases
(full specification: [docs/design.md](docs/design.md#fits-format)):

| HDU | Content |
| --- | --- |
| `PRIMARY` | keywords: `DATABASE`, `DATASET`, `DBVERS`, `MOLECULE`, `ISOTOPOL`, `FORMULA` (HITRAN style), `MASS`, `ABUNDANC`, `G_I`, `ABUNSCAL`, `MOLEC_ID`, `ISO_ID`, `NLINES`, `TREF`, `NUMIN`/`NUMAX`, ... (no value = unknown) |
| `LINES` | one row per line: all `.par` fields except M/I, e.g. `nu`, `sw`, `a`, `elower`, `gp`, `gpp`, broadening (NaN = blank); quanta as codes into `QN_GLOBAL`/`QN_LOCAL`; `ierr`/`iref` as 6-element integer vectors |
| `QN_GLOBAL`, `QN_LOCAL` | the distinct quanta strings (code *i* = row *i*) |
| `PARTFUNC` | columns `T` [K], `Q` |
| `METADATA` | the full `.json` metadata |

The values are exactly those of the `.par` file (`read_fits` translates the codes back).
The file is about half the size of the `.par`; it is not compressed.

## Fortran reader

`astrolinedata fortran DIR` copies the Fortran 2008 modules to `DIR`:
`astrolinedata_reader.f90` (text format) and `astrolinedata_reader_fits.f90` (FITS; needs
CFITSIO, `-lcfitsio`). `--no-fits` copies only the first.

```fortran
use astrolinedata_reader
type(ald_species) :: sp
call ald_read_species("out/exomol/SiO/28Si-16O__EBJT", sp, ierr, msg)   ! .par/.pf/.kv
q = ald_pf_interp(sp%pf, 1500.0_ald_dp)

use astrolinedata_reader_fits
call ald_read_fits("out/exomol/SiO/28Si-16O__EBJT.fits", sp, ierr, msg) ! same type
```

Both readers fill every field of the line list into `sp%lines`; the calling code picks
what it needs. Besides the numbers (`nu`, `S`, `A`, `elower`, `gup`, `glow`, broadening
with `has_*` flags, `mol_id`, `iso_id`) these are the quanta strings
`global_upper_quanta`, `global_lower_quanta`, `local_upper_quanta`, `local_lower_quanta`
(raw 15-character fields), `ierr(6,n)` / `iref(6,n)` (codes for ν, S, γ_air, γ_self,
n_air, δ_air; blank = -1) and `line_mixing_flag(n)`. Both readers give identical results
for the same data. Helpers for whole lines: `ald_get_line(lines, i)` (one line as type
`ald_line`), `ald_select_lines(lines, mask_or_index)` (filter, sort or pick lines with all
fields kept in step) and `ald_sort_index(values)`.

## Documentation

The full documentation (user guide, command-line and API reference, Fortran readers,
design notes) is built with Sphinx from `docs/`:

```bash
pip install -e ".[dev]"   # or the exact versions: pip install -r docs/requirements.txt
sphinx-build -W -b html docs docs/_build/html
```

## Tests

```bash
pip install -e ".[dev]"   # pytest
pytest                    # offline tests (Fortran tests need gfortran, the FITS one also CFITSIO)
pytest --network          # also tests against hitran.org and exomol.com
```

## References

Every `.json` file lists what to cite (HITRAN2024, TIPS_2025, HAPI; ExoMol 2024,
the line-list DOI, PyExoCross). `astrolinedata refs` collects them into one BibTeX file.

## License

MIT
