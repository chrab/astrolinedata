---
name: astrolinedata
description: Use when a task needs molecular or atomic line data or collision rates - HITRAN .par line lists, ExoMol line lists, partition functions, LAMDA/RADEX .dat files with collision rates (LAMDA, EMAA, CDMS, BASECOL, CHIANTI) - for example for ProDiMo, RADEX or other radiative-transfer models, or when the user mentions ald or astrolinedata.
---

# astrolinedata (`ald`)

Command-line tool and Python package that downloads line data from HITRAN, ExoMol, LAMDA,
EMAA, CDMS, BASECOL and a local CHIANTI database and writes them in two standard formats:
HITRAN `.par` (LTE line lists) and LAMDA/RADEX `.dat` (NLTE data). Use it instead of
downloading or converting such data by hand.

## Before anything else

```bash
ald --version            # 0.3.0 or newer; same as "astrolinedata"
ald config               # output_dir, cache_dir, format, [exomol] max_transitions, [chianti] xuvtop
ald local                # what is already converted (check before downloading)
pylamda info file.dat    # partners, temperatures, levels of a LAMDA file (pylamda comes with ald)
```

`search`, `list`, `datasets` and `updates` use the network; without it they fall back to
cached catalogues (with warnings). The CHIANTI database is `[chianti] xuvtop`, else the
environment variable `XUVTOP`, else one installed by `ald chianti install`.

If `ald` is not on PATH, it is often installed in a pixi environment of its checkout:
`pixi run --manifest-path <checkout>/pyproject.toml ald ...` (keeps the current
directory and puts `wget` on PATH, which ExoMol downloads need). Ask the user where it
is before installing anything.

Downloads are always written to `output_dir`, never to the current directory:
`<output_dir>/<database>/<molecule>/<iso_slug>__<dataset>.<ext>`, e.g.
`lamda/CO/12C-16O__co.dat`, `hitran/CO/12C-16O__HITRAN2024.par`,
`exomol/SiO/29Si-16O__EBJT.par`, `chianti/O/16O__o_1.dat`. Copy or link them into a
model directory only if the user wants that; ask which file name the model expects.
`add-partner` writes next to its target file, `combine` to `<output_dir>/combined/`.

## Which database

| Need | Command |
| --- | --- |
| Where is species X? | `ald search CO` (all databases), `ald search 29Si-16O` |
| LTE line list, molecule in HITRAN | `ald download CO` (main isotopologue), `ald download CO --all-isos` |
| LTE line list, not in HITRAN or wanted from ExoMol | `ald datasets SiO`, then `ald download SiO 29Si-16O` (the recommended dataset); if `search`/`datasets` show none recommended, give `--dataset EBJT` |
| NLTE: levels, lines, collision rates | `ald download CO --db lamda`; alternative `--db emaa` (often newer rates) |
| NLTE, spin isomers | `ald download H2O --db emaa --isomer ortho` |
| NLTE, several datasets fit | the download stops with a list: choose `--dataset NAME` or `--dataset all` |
| Atoms and ions (NLTE, e and H+ collisions) | `ald download "O I" --db chianti` (also `O`, `Ne++`, `Fe+`); needs a CHIANTI database: `ald chianti install` (607 MB) or `XUVTOP` |
| Molecule only in CDMS + collision sets in BASECOL | `ald download X --db cdms`, `ald download X --db basecol`, then `ald combine <cdms .dat> <set IDs>` |
| Add one collision partner (e.g. CHIANTI electrons) to a LAMDA file | `ald add-partner target.dat source.dat e` -> `target+e.dat` (+ `.json`, `.kv`); the target is not changed |

NLTE databases are never guessed: always give `--db`. Without `--db` a download goes to
HITRAN (molecule or number) or ExoMol (iso slug, `--dataset`).

Species: iso slugs in ExoMol style (`12C-16O`, `1H2-16O`, `14N-16O_p`) or formulas with
mass numbers (`13CO`, `C18O`, `H13CO+`, `HDO`).

## Other commands

| Command | Purpose |
| --- | --- |
| `ald list <db> [molecule]` | isotopologues/datasets of a database |
| `ald download ... --format fits\|both\|fits-reduced` | FITS instead of / besides `.par` (`fits-reduced`: only what ProDiMo needs) |
| `ald download ... --numin A --numax B --smin S` | wavenumber range [cm-1], intensity cutoff S(296 K); new file name with the range |
| `ald download ... --force` | download and convert again (e.g. after an astrolinedata update) |
| `ald updates` | database changes since the local downloads (network) |
| `ald refs refs.bib` | BibTeX of all local data (cite these) |
| `ald compare a.dat b.dat --rtol 0.3` | differences between two LAMDA files |
| `ald to-fits`, `from-fits`, `check-fits` | convert between `.par`/`.pf` and FITS |
| `ald fortran <dir>` | copy the Fortran reader modules (e.g. into ProDiMo) |
| `ald <command> --help` | all options |

Python: `import astrolinedata as ald; ald.download("CO", database="lamda")`,
`ald.search(...)`, `ald.local_species()`; readers `astrolinedata.formats.read_par`,
`read_pf`, `ald.read_fits`.

## Output files

- LTE: `.par` (HITRAN 160-character records), `.pf` (partition function, line-count
  header), `.json` (metadata, provenance), `.kv` (metadata for Fortran).
- NLTE: `.dat` (LAMDA/RADEX format, references inside), `.json`, `.kv`.
- The `.json` records the source, version, options and every change made in the
  conversion; read it to answer "where does this come from". `astrolinedata_version`
  in it shows which `ald` version wrote the file: files from older versions may lack
  later fixes (see the changelog); offer `--force` to convert them again.

## Rules

- **Ask before**: ExoMol downloads above the size limit (`--allow-large`; limit
  `[exomol] max_transitions` in `ald config`, default 1 million; can be GB and hours), `ald cache-clear`, `ald chianti install`, and `--force` on existing files.
- **Do not edit** converted `.par`/`.dat` files by hand. Use `add-partner`, `combine`,
  or the pylamda skill (`pylamda scale-partner`, `drop-partner`, `fix`) for changes;
  they write new files with notes and metadata.
- `ald` never changes the input of `add-partner`/`combine`; check the printed summary
  (matched levels, added transitions, max energy difference) and tell the user.
- Partners in one `.dat` file can have different temperature grids (e.g. CHIANTI
  electrons 10-30000 K, LAMDA H2 up to a few 1000 K). Mention it.
- ExoMol `.par` intensities are **not** scaled by isotopic abundance (HITRAN ones are)
  and use fixed broadening defaults; see the `.json`. Mention it when line strengths
  matter.
- CHIANTI-converted files: levels sorted by energy, some transitions turned around and
  bad low-temperature fits set to 0; the `.json` (`chianti.*`) lists all of it.
- Errors: read the message; `-v` shows debug output, third-party logs are in
  `<cache_dir>/<database>/logs/`.

For Python work on `.dat` files (read, check, compare, scale rates) see the **pylamda**
skill. Documentation: <https://astrolinedata.readthedocs.io>
