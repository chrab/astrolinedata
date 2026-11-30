# Extending NLTE files with NIST levels and lines (plan)

Status: plan, not implemented. Date: 2026-11-24.

Goal: make and update LAMDA files like ProDiMo's `*_extra_NIST.dat` in a
reproducible way: a LAMDA file (with collision rates for the lowest levels)
plus all higher levels and radiative transitions from the NIST Atomic Spectra
Database (ASD). No collision rates are computed or split.

Related plan: `design_basecol.md` (BASECOL + JPL/CDMS). Both need a common
spectroscopy layer (section 2.1).

## 1. Findings

### 1.1 How the ProDiMo files were made

Woitke et al. 2011 (A&A 534, A44, arXiv:1103.5309), Appendix A.4 and
Table A.1:

> "The new model atoms have collisional data only among the lowest states,
> but much more radiative data. The additional energy levels and transition
> probabilities are taken from the National Institute of Standards and
> Technology atomic spectroscopic database (Ralchenko, 2009). We selected all
> evaluated transitions longward of 912 Å."

| File | Base (LAMDA) | Levels | Lines | Collision rates |
|---|---|---|---|---|
| `Catom_Lambda_extra_NIST.dat` | `catom.dat` (3 levels) | 59 | 117 | levels 1–5 only |
| `Oatom_Lambda_extra_NIST.dat` | `oatom@lique.dat` (3 levels) | 91 | 647 | levels 1–5 only |
| `C+_Lambda_extra_NIST.dat` | `c+@uv.dat` (8 levels) | 10 | 27 | as the base |

Made by W.-F. Thi in 2010 (commit `69870bb4`), without a script. What the
C I file contains (checked against the current ASD):

* Levels 1–3 and lines 1–3: unchanged from LAMDA `catom.dat`.
* Levels 4–5 (1D2, 1S0): NIST, with collision rates for electrons only
  (Péquignot & Aldrovandi 1976 T-dependence, added by hand).
* Levels 6–59: odd-parity triplet levels up to 88649 cm-1; lines only to the
  levels 1–3 (UV resonance lines, 112.8–166 nm). For O I, lines between
  excited levels are also included.
* Energies rounded to 0.1 cm-1; frequencies from the energy differences.
* In ProDiMo, the upper levels get electron rates only from the g-bar
  approximation (`gbar`, van Regemorter 1962), at run time.

### 1.2 Differences to the current NIST ASD (C I)

* Lines 1–15: A agrees within 5 %. From n = 4 up, many A values differ by
  factors 0.2–3, weak lines up to a factor 11 (NIST has new C I data since
  2010).
* Energies: most within 0.1 cm-1; levels 50 and 56–59 differ by up to
  1.8 cm-1, level 57 has no clear match.
* The same rule (lines with A to the ground configuration, λ > 91.2 nm,
  below the ionisation limit) now gives 354 lines and 175 upper levels,
  instead of 117 and 54. The 5S°2 level (C I] 1993 Å, lines at 296 nm) is
  now in the ASD with A values.

### 1.3 NIST ASD access

The ASD forms give tab-separated text (`format=3`), tested from the sandbox:

* levels: `https://physics.nist.gov/cgi-bin/ASD/energy1.pl?spectrum=C+I&format=3&...`
  (configuration, term, J, g, energy, uncertainty, reference);
* lines: `https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra=C+I&format=3&...`
  (Ritz and observed wavelength, Aki, accuracy grade, Ei, Ek, configuration,
  term, J, g, type M1/E2/..., reference codes).

Wrong parameter sets give HTTP 500. Values can carry markers (`[ ]`, `?`,
`+x`, `"=..."`), J can be a fraction. The form is not a stable API: keep
the tested query strings in one place and store responses for the tests.

## 2. Design

### 2.1 Modules

```
src/astrolinedata/
  spectro/nist.py     NIST ASD client and parser → levels and lines (cached)
  spectro/model.py    common level/line tables (also for JPL/CDMS, see design_basecol.md)
  extend.py           merge a LAMDA file with extra levels and lines
```

### 2.2 Command

```
astrolinedata extend <base> --with nist [options] [-o OUT]
  <base>                LAMDA file, or a LAMDA dataset (e.g. "C --db lamda")
  --select resonance    lines to the base levels only (C I file)
  --select all          all selected lines among the levels (O I file; default)
  --min-wavelength 91.2 [nm], vacuum (912 Å as in Woitke et al. 2011)
  --emax <cm-1>         highest level energy (default: ionisation limit)
  --evaluated / --all-a only lines with an accuracy grade (default) / all lines with A
  --keep-base-lines     keep A of base-base lines from the base file (default)
  --update              base = existing extended file: remove its NIST part first
```

Python API: `astrolinedata.extend(base, source="nist", ...)` returning a
`pylamda.LamdaData`.

### 2.3 Merge steps

1. Read the base file (pylamda). Get the NIST levels and lines of the
   spectrum (`C I`, `O I`, `C II`; from the base molecule name and charge).
2. Match base levels to NIST levels: J (or g), then the closest energy
   (tolerance 1 cm-1 or 3 NIST uncertainties), then the term label if the
   base has one. Unmatched base levels: error, unless `--force`.
3. Select NIST lines (rules above). The new levels are the upper and lower
   levels of the selected lines. With `--select resonance`, repeat until no
   new level is added: only lines whose lower level is a base level.
4. Order all levels by energy and renumber. Collision rates keep their data;
   only the level indices are mapped. Base levels keep the base energies
   (option: NIST energies).
5. Lines: base lines unchanged; new lines with A from NIST, frequency from
   the level energies, E_u in K. Several NIST rows for one level pair (e.g.
   observed and Ritz) → one line, with a message.
6. Labels: `config term J` (e.g. `2s2.2p.3s 3P* 1`).
7. Collision blocks: unchanged (no new rates). A note tells the user that
   the new levels have no collision rates.
8. References and notes: NIST ASD (Kramida et al., version and access date),
   the NIST transition-probability reference codes of the new lines, the
   base file and the selection options. Written with the existing
   `_write_nlte` (`.dat`, `.json`, `.kv`, pylamda checks).

### 2.4 Update of existing files

With `--update`, the base is an existing extended file:

* base levels = the levels with collision rates (default), or `--base-levels N`;
* the old NIST levels and lines are removed, and the current ones added;
* `pylamda.compare` reports the changes (levels added/removed, A changes);
* collision blocks, including hand-made ones (C I 1D/1S electron rates,
  O I extrapolated H2 rates), stay as they are.

The `.json` metadata store the ASD version and the selection options, so
`astrolinedata updates` can report a new ASD version.

### 2.5 Later

* `--with chianti`: the same merge with CHIANTI levels and lines (the
  CHIANTI backend exists; cf. `C+_Lambda_extra_NIST_CHIANTI.dat`).
* `--with jpl|cdms`: molecules, shared with the BASECOL plan.

## 3. Implementation order

1. `spectro/nist.py`: query, parse, cache; tests with stored responses for
   C I, O I, C II.
2. `extend.py`: matching, selection, renumbering; tests with a small base
   file.
3. Reproduction check: apply `--select resonance` to LAMDA `catom.dat` and
   `--select all` to `oatom@lique.dat`, and compare with the ProDiMo files
   (expected differences: section 1.2).
4. `--update`, CLI, docs.
5. CHIANTI as second source.

## 4. Open questions

1. A separate `extend` command, or an option of `download` for the NLTE
   backends?
2. Default selection: `all` (as written in Woitke et al. 2011) or
   `resonance` (as the C I file is)?
3. Keep the LAMDA A values of the base lines, or take NIST?
4. Only evaluated lines (with accuracy grade), as in 2011?
5. Names of the new files in ProDiMo (replace `*_extra_NIST.dat` or add new
   files)?
