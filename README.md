# astrolinedata

Download, cache and convert molecular line data for astrophysical codes.

`astrolinedata` fetches line lists and partition functions from **HITRAN** and
**ExoMol** and writes them in one common format:

- line lists: HITRAN 160-character `.par` files
- partition functions: `.pf` text files (first line = number of data lines, then `T [K]  Q(T)`)
- metadata: `.json` (provenance, conversion settings, references) and `.kv`
  (`key = value`, easy to read from Fortran)

The data is meant for codes that do their own (LTE) calculations from ν, A, g′, g″,
E″ and Q(T), e.g. ProDiMo. A Fortran reader module is included.

## Installation

Python 3.12 is required (PyExoCross supports only 3.12).

```bash
conda activate LINEDATA
poetry install --only-root      # editable install of astrolinedata itself
# or: pip install -e ".[exomol]"
```

ExoMol support needs PyExoCross (`pip install "astrolinedata[exomol]"`) and `wget`.

## Command line

```bash
astrolinedata list hitran CO                  # isotopologues of CO in HITRAN
astrolinedata list exomol --molecules         # all ExoMol molecules
astrolinedata search SiO                      # search all databases
astrolinedata search 29Si-16O                 # search an isotopologue by iso slug
astrolinedata download CO                     # HITRAN, main isotopologue
astrolinedata download H2O 2                  # HITRAN local isotopologue id 2 (H2-18O)
astrolinedata download CO --all-isos          # all CO isotopologues
astrolinedata download SiO 28Si-16O           # ExoMol (iso slug), recommended dataset
astrolinedata download SiO 28Si-16O --dataset EBJT
astrolinedata download CO 13C-16O --db hitran # iso slug, but from HITRAN
astrolinedata datasets SiO                    # ExoMol datasets per isotopologue
astrolinedata local                           # converted data on disk
astrolinedata updates                         # changes since the downloads
astrolinedata refs references.bib             # BibTeX for all local data
astrolinedata fortran path/to/prodimo/src     # copy the Fortran reader module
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

The chosen database is printed. For ExoMol the recommended dataset is used by
default. If an isotopologue has no recommended dataset, the only available one is
used; if there are several, the command stops and lists them so you can pick one
with `--dataset`. The dataset list comes from the ExoMol API (the same one
PyExoCross uses) and is cached for 7 days.

Add `-v` to see debug messages and the output of HAPI/PyExoCross/wget (otherwise
it goes to log files in `<cache>/<database>/logs/`).

## Python

```python
import astrolinedata as ald

ald.search("water")
paths = ald.download("CO")                       # -> [.../hitran/CO/12C-16O__HITRAN2024.json]
ald.download("SiO", "28Si-16O")                  # ExoMol, recommended dataset
ald.download("SiO", "28Si-16O", dataset="EBJT")
ald.download("CO", "13C-16O", database="hitran")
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

[logging]
verbose = false
```

## Output layout and conventions

```
<output_dir>/<database>/<molecule>/<isotopologue>__<dataset>.par
                                                         .pf
                                                         .json
                                                         .kv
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
| Q(T) | HAPI TIPS_2025 (or q-file), grid cut at the TIPS T_max | PyExoCross, 5–10000 K |

The metadata records which convention applies (`abundance_scaled`). Missing
broadening values are written as blank fields; the Fortran reader flags them.

## Fortran reader

`astrolinedata fortran DIR` copies `astrolinedata_reader.f90` (Fortran 2008) to `DIR`.

```fortran
use astrolinedata_reader
type(ald_species) :: sp
call ald_read_species("out/exomol/SiO/28Si-16O__EBJT", sp, ierr, msg)
q = ald_pf_interp(sp%pf, 1500.0_ald_dp)
```

## Tests

```bash
pytest                 # offline tests (Fortran tests need gfortran)
pytest --network       # also tests against hitran.org and exomol.com
```

## References

Every `.json` file lists what to cite (HITRAN2024, TIPS_2025, HAPI; ExoMol 2024,
the line-list DOI, PyExoCross). `astrolinedata refs` collects them into one BibTeX file.

## License

MIT
