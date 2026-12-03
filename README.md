<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/_static/astrolinedata-logo-dark.svg">
    <img src="docs/_static/astrolinedata-logo.svg" alt="astrolinedata" width="600">
  </picture>
</h1>

`astrolinedata` fetches spectroscopic line data from public databases, converts it to
one common format and keeps track of versions, updates and references. It is a tool for
managing the data; the data themselves come from the databases.

| Kind | Databases | Output |
| --- | --- | --- |
| Line lists and partition functions | HITRAN, ExoMol | `.par` (HITRAN 160-character), `.pf`, `.kv`, `.json`; or FITS (full or reduced) |
| NLTE data (levels, Einstein A, collision rates) | LAMDA, EMAA, CHIANTI (local), CDMS | LAMDA/RADEX `.dat`, `.json`, `.kv` |

Fortran reader modules for all formats are included, e.g. for ProDiMo.

## Installation

Python 3.12 is required (PyExoCross supports only 3.12).

```bash
pip install -e ".[exomol,fits,chianti]"    # extras: ExoMol (PyExoCross), FITS (astropy), CHIANTI (ChiantiPy)
```

For development: `pixi install`, then `pixi run test`, `pixi run lint`, `pixi run docs`.

## Quick start

`ald` is a short alias of `astrolinedata`.

```bash
ald search CO                                  # what the databases have
ald download CO                                # HITRAN, main isotopologue
ald download SiO 28Si-16O --format fits        # ExoMol, one FITS file
ald download H13CO+ --db emaa                  # NLTE data; isotopologues also as 13CO, HDO, ...
ald to-fits out/hitran/OH/16O-1H__HITRAN2024.par --reduced   # .red.fits from a downloaded .par
ald updates                                    # changes since the downloads
ald refs references.bib                        # BibTeX for all local data
```

```python
import astrolinedata as ald

paths = ald.download("CO")                     # -> [.../hitran/CO/12C-16O__HITRAN2024.json]
data = ald.read_fits(".../hitran/CO/12C-16O__HITRAN2024.fits")
data.lines["nu"], data.lines["a"], data.T, data.Q
```

## Documentation

The documentation (user guide, command line, configuration, output formats, Fortran
readers, API reference) is in [`docs/`](docs/); build it with `pixi run docs`.

## Citing

Every `.json` file lists what to cite for its data (database papers, dataset DOIs, tools).
`astrolinedata refs` collects them into one BibTeX file. Please cite the original
databases.

## License

MIT
