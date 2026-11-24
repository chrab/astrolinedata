# BASECOL + JPL/CDMS backend (plan)

Status: plan, not implemented. Date: 2026-11-24.

Goal: a new NLTE backend `basecol` that searches, downloads and combines
collision rates from BASECOL with levels and lines from the JPL or CDMS
catalogue, and writes a LAMDA file (`.dat` + `.json` + `.kv`, like the
`lamda`, `emaa` and `chianti` backends).

The CO+ file made by hand (`MODELS/TEST_PYLAMDA/coplus/make_coplus_lamda.py`)
is the first test case and the reference result.

## 1. Findings

### 1.1 BASECOL has a JSON API

The BASECOL web site (Dubernet et al. 2024, A&A 683, A40) is a JavaScript
client of `https://basecol.vamdc.eu/api/`. The old VAMDC TAP path
(`/12_07/tap/`) does not exist any more. Tested endpoints:

| Endpoint | Content |
|---|---|
| `elements` | all targets and colliders: formula, InChI, InChIKey, mass, charge, `elementID` |
| `versions/collisions/addition/<n>` | the last n collision insertions: `versionedElementID` (= collision ID), date, title. With n = 2000 this lists all 467 collision sets |
| `collision/id/<id>/information` | metadata: title, references (DOI, authors, journal), target and collider energy tables (term symbol, spin S, quantum-number case), process, `rateType`, `isRecommended`, `isLastVersion`, version |
| `collision/id/<id>/rates/basecoltext` | rates as text (the format of the file `CO+_electron_2001_ID539.txt`) |
| `collision/id/<id>/rates` | rates as JSON |
| `energytable/id/<id>/levels/basecoltext` | levels: index, energy [cm-1], quantum numbers |
| `collision/id/<id>` | everything in one JSON (can be large: 85 MB for p-H2O + e) |

Example: CO+ + e is collision 116 (Faure & Tennyson 2001,
10.1046/j.1365-8711.2001.04480.x). Its energy table 85 has the case `dcs`
(closed shell, quantum number J only), but the term symbol X2Sigma+ and
S = 0.5. From this a program can see that the rates have no fine structure.
The BASECOL energies are theoretical (3.864 cm-1 for J = 1). Collision 116 has
`isLastVersion: False`, so a newer version exists; the `ID539` in the file
name of the user is probably that version ID (to check).

The API is not documented. It can change without notice. The backend must
fail with a clear message, and the tests must use stored responses.

### 1.2 JPL and CDMS catalogues

Both use the same fixed-column catalogue format (Pickett et al. 1998):

* JPL: `https://spec.jpl.nasa.gov/ftp/pub/catalog/c<tag>.cat`, directory with
  partition functions `catdir.cat`, documentation `doc/d<tag>.pdf`.
* CDMS: `https://cdms.astro.uni-koeln.de/classic/entries/c<tag>.cat`,
  partition functions `partition_function.html`, documentation
  `e<tag>.cat` (HTML).

Both are reachable from the sandbox. The quantum-number format (QNFMT =
Q·100 + H·10 + NQN) gives the coupling case and the number of quantum
numbers, which is needed for the level matching.

Known problems:

* **Unit dipole moment.** Some entries are computed with mu = 1 D, because
  the dipole moment is not measured (JPL CO+). The A values must then be
  scaled by mu². The catalogue file does not show this; only the
  documentation does.
* **Partial hyperfine structure.** CDMS often resolves hyperfine structure
  only for low J (e.g. HCN). One level set must be made from this.
* **Nuclear-spin factors.** CDMS `GUP` can include nuclear-spin degeneracy.
  It cancels in A, but the level weights must agree with the collision data.

### 1.3 SPECTCOL

SPECTCOL (Ba et al. 2025, A&A 703, A132, Java GUI, GPL3) does the same task
interactively: the user selects the quantum numbers for the match, and only
levels in both tables are kept. Its benchmark files (Zenodo
10.5281/zenodo.15691069) only combine level schemes that are already the
same. I found no step that expands rates to fine or hyperfine levels, and no
correction of unit dipole moments. The benchmark files are useful as test
references for the 1:1 matching.

### 1.4 Expanding rates to fine/hyperfine levels

| Method | Formula | Reference |
|---|---|---|
| `copy` | k(NJ→N'J') = k(N→N') | Stäuber & Bruderer 2009 (2009A&A...505..195S); old ProDiMo. Counts the rates twice; only to reproduce old results |
| `statistical` | k(NJ→N'J') = k(N→N') (2J'+1) / ((2S+1)(2N'+1)) | Faure & Lique 2012 (2012MNRAS.425..740F): good for τ ≲ 10 |
| `ios` | k(NJ→N'J') = (2N+1)(2N'+1)(2J'+1) Σ_L (N' N L; 0 0 0)² {N N' L; J' J S}² k(0→L) (to check against the papers before implementation) | Corey & McCourt 1983 (1983JPhCh..87.2723C); Faure et al. 2007 (2007MNRAS.382..840F) for hyperfine. Gives the propensity ΔJ = ΔN; better at high τ |

The same formulas apply to hyperfine structure (J → (J, F), with I instead
of S). `ios` needs the rates out of the lowest level, k(0→L), and Wigner 3j
and 6j symbols (a small own implementation, no new dependency).

## 2. Design

### 2.1 Modules

```
src/astrolinedata/
  backends/basecol.py        BasecolBackend(NlteBackend): catalogue, find, select, download, convert
  basecol/api.py             BASECOL API client (cached JSON/text, polite_download)
  basecol/rates.py           BASECOL text/JSON → rates, levels, quantum numbers
  spectro/catalogue.py       JPL/CDMS .cat reader, partition functions, A from intensities
  spectro/sources.py         download of .cat, catdir.cat, partition_function.html
  combine/match.py           level matching (quantum-number cases)
  combine/expand.py          copy / statistical / ios
  data/basecol_species.json  reviewed table: BASECOL target → JPL/CDMS tag(s), dipole fixes
```

The combined data are a `pylamda.LamdaData`. They are written with the
existing `NlteBackend._write_nlte` (normalised `.dat`, `.json`, `.kv`,
references, pylamda checks). pylamda itself is not changed.

### 2.2 Species identity

* BASECOL targets have an InChI. The isotope layer (`/i1+1`) gives the
  isotopologue, so the iso slug (`12C-16O_p`) can be made from it.
* JPL/CDMS have a tag (mass·1000 + number) and a name (`CO+`, `C-13-O`).
* The link between the two is made automatically (formula and mass) and
  reviewed during development. The result is stored in
  `basecol_species.json`, with the tag, the database (CDMS first, JPL if CDMS
  has no entry), and a dipole fix if needed (CO+: mu = 2.5 D, Certain &
  Woods 1973; or 2.63 D, Cheng et al. 2007).
* The user can override the choice: `--spectro jpl:28009`.

### 2.3 Datasets and partners

* A dataset is one target with one spectroscopic entry. It can have several
  BASECOL collision sets, one per partner.
* Partner mapping to LAMDA IDs: H2 → 1, para-H2 → 2, ortho-H2 → 3,
  electron → 4, H → 5, He → 6, H+ → 7. Other colliders (H2O, CO, ...) are
  not LAMDA partners and are skipped (strict LAMDA standard), with a message.
* If BASECOL has several sets for one partner: the recommended set
  (`isRecommended`), then the newest. The user can choose with
  `--collision <id>` (repeatable).
* Collider states: BASECOL rates can depend on the collider level (p-H2
  j = 0, 2). Default: collider ground state only (ilc = flc = 1). Sets with
  thermalised rates are used as they are.

### 2.4 Combination steps

1. Read the catalogue lines; make the level list (N, J, F, ...) with energies
   from the catalogue (not from BASECOL).
2. Compute A from the intensities with Q(300 K) from the catalogue directory;
   apply the dipole fix from `basecol_species.json`.
3. Read the BASECOL levels and their quantum-number case; find the matching
   rule:
   * same quantum numbers → 1:1;
   * BASECOL coarser (no fine/hyperfine) → expand with `--split`
     (default `statistical`);
   * BASECOL finer than the catalogue, or no rule → stop with a clear
     message.
4. Keep only the downward rates (initial energy > final energy, with the
   catalogue energies); check detailed balance against the upward rates if
   BASECOL gives both (warning above 5 %).
5. Levels: all catalogue levels that have collision rates for at least one
   partner (default), or up to `--numax`.
6. Write the references: catalogue (Pickett et al. 1998 or Müller et al.
   2005), the BASECOL papers (DOI from the API), BASECOL itself, the
   dipole-moment paper and the expansion method, in the partner lines and
   the notes.

### 2.5 CLI and API

```
astrolinedata list basecol [CO+]          # targets, partners, collision IDs
astrolinedata download CO+ --db basecol   # recommended sets, CDMS/JPL from the table
    --spectro jpl:28009                   # other catalogue entry
    --collision 116 --collision 293       # other BASECOL sets
    --split statistical|ios|copy          # expansion method
    --numax 100                           # level limit [cm-1]
astrolinedata download --all --db basecol
astrolinedata updates --db basecol        # BASECOL versions, catalogue dates
```

### 2.6 Updates

* BASECOL: `versions/...` gives the date and `isLastVersion` of each set.
* CDMS: date column in `partition_function.html`; JPL: `catdir.cat` (version
  number). The `.json` metadata store the versions used.

## 3. Implementation order

1. Catalogue reader (`spectro/`), A from intensities, partition functions.
   Test: CO+ A values of the manual file.
2. BASECOL client and reader (`basecol/`), with stored API responses for
   the tests (CO+ + e, CO + p-H2, HCN + e).
3. Matching and expansion (`combine/`): 1:1, `copy`, `statistical`.
   Test: the manual CO+ file is reproduced.
4. Backend, CLI, docs (`nlte.rst`, `sources.md`).
5. `ios` expansion. Test against published fine/hyperfine rates (e.g. CN,
   HCN in BASECOL) and against Faure & Lique 2012.
6. Later: symmetric and asymmetric tops (NH3, H2O ortho/para), partial
   hyperfine structure in CDMS.

First version: linear molecules only (closed shell, 2Sigma, hyperfine with
one nucleus). This covers CO+, CN, C2H, HCN, HCO+, N2H+, CS, SiO, ...

## 4. Open questions

1. Backend name `basecol`?
2. CDMS first, JPL only if CDMS has no entry?
3. Default expansion `statistical`, with `ios` as an option later?
4. First version for linear molecules only?
5. Dipole fixes as a reviewed table in the package (like the reference
   catalogue in pylamda)?
6. Collider states: ground state only as default?
