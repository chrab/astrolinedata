<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/chrab/astrolinedata/main/docs/_static/astrolinedata-logo-dark.svg">
    <img src="https://raw.githubusercontent.com/chrab/astrolinedata/main/docs/_static/astrolinedata-logo.svg" alt="astrolinedata" width="600">
  </picture>
</h1>

<p align="center">
  <a href="https://github.com/chrab/astrolinedata/blob/main/pyproject.toml"><img alt="Python" src="https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/chrab/astrolinedata/main/pyproject.toml"></a>
  <a href="https://astrolinedata.readthedocs.io/"><img alt="Documentation" src="https://img.shields.io/readthedocs/astrolinedata"></a>
  <a href="https://github.com/chrab/astrolinedata/tree/python-coverage-comment-action-data"><img alt="Coverage" src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/chrab/astrolinedata/python-coverage-comment-action-data/endpoint.json"></a>
  <a href="https://github.com/chrab/astrolinedata/blob/main/LICENSE"><img alt="License" src="https://img.shields.io/github/license/chrab/astrolinedata"></a>
</p>

`astrolinedata` fetches spectroscopic line data from public databases, converts it to
one or two common formats and keeps track of versions, updates and references. It is a tool for managing the data; the data themselves come from the databases.

| Kind | Databases | Output |
| --- | --- | --- |
| Line lists and partition functions | HITRAN, ExoMol | `.par` (HITRAN 160-character), `.pf`, `.kv`, `.json`; or FITS (full or reduced) |
| NLTE data (levels, Einstein A, collision rates) | LAMDA, EMAA, CHIANTI (local), CDMS | LAMDA/RADEX `.dat`, `.json`, `.kv` |
| Collision rates (original files, for `combine`) | BASECOL | original files and a `.json` record per set |

`ald combine` builds a LAMDA file from CDMS levels and lines and BASECOL collision
rates. The user runs this step and selects the sets; nothing is combined automatically.

Fortran reader modules for the line-list formats (`.par`/`.pf`/`.kv`, FITS) are included.
NLTE codes such as RADEX and ProDiMo read LAMDA files directly.

## Installation

Python 3.12 is required (PyExoCross supports only 3.12).

```bash
pip install -e ".[all]"    # all extras: exomol (PyExoCross), fits (astropy), chianti (ChiantiPy)
ald chianti install        # optional: the CHIANTI 11.0.2 database (607 MB), unless XUVTOP is set
```

For development: `pixi install`, then `pixi run test`, `pixi run lint`, `pixi run docs`.

Shell completion: works in bash after the installation (bash-completion 2.12 or newer),
when the environment is active (`ald` on the `PATH`).
zsh: add `eval "$(ald --print-completion zsh)"` to `~/.zshrc`. Older bash-completion and
tcsh: see the installation page of the documentation.

## Quick start

### Command line tools

`ald` is a short alias of `astrolinedata`.

```bash
ald search CO                                  # what the databases have
ald download CO                                # HITRAN, main isotopologue
ald download SiO 28Si-16O --format fits        # ExoMol, one FITS file
ald download H13CO+ --db emaa                  # NLTE data; isotopologues also as 13CO, HDO, ...
ald to-fits out/hitran/OH/16O-1H__HITRAN2024.par --reduced   # .red.fits from a downloaded .par
ald list basecol HCN                           # BASECOL collision sets of HCN
ald download CO+ --db basecol                  # recommended BASECOL sets (original files)
ald combine <CDMS .dat of CO+> 384             # CDMS + BASECOL set 384 -> LAMDA file
ald updates                                    # changes since the downloads
ald refs references.bib                        # BibTeX for all local data
```

### Python API

```python
import astrolinedata as ald

paths = ald.download("CO")                     # -> [.../hitran/CO/12C-16O__HITRAN2024.json]
data = ald.read_fits(".../hitran/CO/12C-16O__HITRAN2024.fits")
data.lines["nu"], data.lines["a"], data.T, data.Q
```

## Documentation

<https://astrolinedata.readthedocs.io>: user guide, command line, configuration, output
formats, Fortran readers, API reference. Build it locally with `pixi run docs`.

## Citing

Every `.json` file lists what to cite for its data (database papers, dataset DOIs, tools).
`astrolinedata refs` collects them into one BibTeX file. Please cite the original
databases.

