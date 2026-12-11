# BASECOL collision data and the `combine` step (design)

Status: **implemented** (branch `basecol`, 2026-12-11). Date of the design: 2026-12-10
(first plan: 2026-11-24). This text is the design. The user documentation is in
`nlte.rst` (sections BASECOL and combine); where the code differs from this text, the code
and `nlte.rst` are right. Differences:

* Sets are chosen with the existing `--dataset` (`384`, `384,526`, `all`), not with a new
  `--collision`.
* The record `<id>_<partner>.json` is next to the set directory, not inside it
  (`astrolinedata.json`), so that `local_metadata` finds it.
* `api.combine` returns the output `Path`, not a `LamdaData` (the report is available from
  `api.combine_with_report`). The `.json` of the result keeps `database = "cdms"`; the
  record of the step is under `combined`.
* More options of `combine`: `--cdms-quanta N,J` (CDMS format 112 can mean (N, J) or
  (J, F)), `--force` (no overwrite without it, also with `-o`), `--allow-unit-dipole`.
  The default output keeps only the CDMS levels with collision rates.
* If the CDMS order of two levels differs from the BASECOL direction of a rate, the rate is
  converted by detailed balance, with a warning.
* The dipole table `backends/cdms_dipoles.json` is empty so far.

## 1. Intent

ProDiMo needs LAMDA files for molecules that LAMDA does not have, or has only
with old data (e.g. CO+). BASECOL (Dubernet et al. 2024, A&A 683, A40,
doi:10.1051/0004-6361/202348233, <https://basecol.vamdc.eu>) has the collision
rates; CDMS has the levels and lines. astrolinedata already writes CDMS
entries as LAMDA files without collision data (`--db cdms`).

The user builds the combined file **in separate steps**, and decides what goes
into it. astrolinedata does not build a combined file automatically: the user
is responsible for the result. astrolinedata downloads, lists, checks and
documents.

```text
ald list basecol HCN                      # short info: all collision sets of HCN
ald download HCN --db basecol             # original BASECOL files (recommended sets)
ald download HCN --db cdms                # exists: CDMS levels and lines as LAMDA
ald combine <cdms .dat> <basecol set> [<basecol set> ...] --split statistical
```

`combine` works offline, with local files only.

### 1.1 Goals

* List all BASECOL collision sets of a molecule (short info, one line per set).
* Download the original BASECOL files of the recommended sets, for all LAMDA
  partners, so that the user can read them.
* Combine one CDMS LAMDA file with BASECOL sets that the user names, into one
  LAMDA file (`.dat`, `.json`, `.kv`), with all references.
* Report every step of the combination (level matching, splitting, dropped
  data), and stop if something is not clear.

### 1.2 Non-goals (first version)

* JPL as the catalogue (CDMS only). NIST (see `design_extend.md`).
* Molecules other than linear ones (no symmetric or asymmetric tops, no
  ortho/para H2O, NH3).
* Splitting methods other than `statistical` (`ios`, `copy` later).
* Collider levels other than the ground state (documented, see 3.4).
* Partial hyperfine structure in CDMS (hyperfine only for low J).
* Partners that LAMDA does not know (H2O, CO, ...).
* Rebuild or update of combined files: the `.json` of a combined file is a
  record of its inputs, not an interface. No `ald combine --from`, no
  `ald updates` for combined files, no listing (later, if needed).

### 1.3 Anti-goals

* `download` must not choose between sets or build a LAMDA file.
* `combine` must not choose between sets of the same partner: two sets for
  one partner are an error.
* No invented data: no extrapolation of rates in T or to other levels, no
  rates for levels that BASECOL does not have.
* No change of pylamda (format only).

## 2. Findings (checked 2026-12-10)

### 2.1 BASECOL API

The web site is a JavaScript client of `https://basecol.vamdc.eu/api/`. The
API has no documentation and can change without notice: the code must fail
with a clear message, and the tests use stored responses.

| Request | Content |
|---|---|
| `GET elements` | all targets and colliders: `designation` (`CO+`), formula, InChI, mass, charge, `elementID` (128 entries) |
| `POST collisions/search` | all collision sets of a target, in one request. Body: `{"yearMin":"","yearMax":"","targets":[{"value":"CO+","operator":"OR"}],"colliders":[],"targetSymmetries":[],"colliderSymmetries":[],"processes":[],"authors":[]}`. Per set: `collisionID`, `title`, `year`, `rateType`, `processes`, `isRecommended`, `isLastVersion`, `isVisible`, `version` (date, `prevVersionObjectID`), `references`. **No partner and no level scheme.** |
| `GET collision/id/<id>/information` | metadata: references (DOI), `energyTableTarget` and `energyTableCollider` (each: `symmetricElement` = element + symmetry, e.g. para-H2; `case`, e.g. `dcs`, `ltcs`; `termSymbol`; `totalSpinMomentumS`; title; comment; energy levels), `rateType`, `isRecommended`, `isLastVersion`, version |
| `GET collision/id/<id>/rates/basecoltext` | rates as text: header, T grid, one row per transition `i f ic fc k(T)...` (target initial/final level, collider initial/final level) |
| `GET energytable/id/<id>/levels/basecoltext` | levels: index, energy [cm-1], quantum numbers |

The search also returns old versions (`isLastVersion: false`) and hidden
sets. Only `isVisible and isLastVersion` sets count.

Examples:

* CO+: set 116 (Faure & Tennyson 2001) is an old version of set 384 (same
  rates, level case changed from J to N). 384: levels N = 0–4, electrons,
  100–10000 K, excitation and de-excitation rates.
* HCN: **several recommended sets per partner** (current versions):

  | Partner | Recommended sets |
  |---|---|
  | e⁻ | 242 (rotational, 2007), 245 (hyperfine, 2007) |
  | p-H2 | 189 (13 levels, 2014), 345 (26 levels, 2017), 526 (hyperfine, 2022) |
  | o-H2 | 210 (rotational, 2017), 525 (hyperfine, 2022) |
  | He | 156 (2010) |
  | p-H2O | 329 (thermalised; not a LAMDA partner) |

  So "recommended" does not select one set per partner. Which set fits
  depends on the CDMS level scheme (rotational or hyperfine).

The web client also has a RADEX export (`radex/collision/id/<id>/...`), but
it returns nothing for CO+ and HCN sets. Not used.

### 2.2 CDMS (exists in astrolinedata)

`backends/cdms.py` and `spectro/catfile.py` write a LAMDA file with levels and
lines: A from the 300 K intensities, level labels = quantum numbers joined by
`_` (e.g. `1_1.5` = N, J), energies from the catalogue. The `.json` has the
CDMS tag, version, Q(300), dipole moment and a `unit_dipole` flag. It does
**not** store the names of the quantum numbers (N, J, F); `combine` needs
them (see 3.3).

### 2.3 Splitting rates to finer levels

| Method | Formula | Reference |
|---|---|---|
| `statistical` | k(N J → N' J') = k(N → N') · g(N' J') / Σ_J'' g(N' J'') | Faure & Lique 2012, MNRAS 425, 740 (2012MNRAS.425..740F) |
| `ios` (later) | Wigner 3j/6j sums over k(0 → L) | Corey & McCourt 1983; Faure et al. 2007 |
| `copy` (later) | k(N J → N' J') = k(N → N') | Stäuber & Bruderer 2009; old ProDiMo only |

For a 2Σ molecule, g(N' J') / Σ g = (2J'+1) / (2(2N'+1)). Each initial level
N J gets the full k(N → N'); the sum over J' gives k(N → N') again. There are
no rates between two levels of the same N. The same applies to hyperfine
levels (J → J F). The hand-made CO+ file
(`MODELS/TEST_PYLAMDA/coplus/make_coplus_lamda.py`) uses exactly this.

## 3. Design

### 3.1 Approaches considered

Download of BASECOL sets (user's choice: **1**):

1. **All recommended current sets of the LAMDA partners** (HCN: 7 sets). The
   choice between sets of one partner happens visibly in `combine`.
2. One set per partner by a fixed rule (e.g. newest rotational): simple, but
   sometimes wrong for hyperfine CDMS entries, and the choice is hidden.
3. Only the sets given with `--dataset`: full control, but the user must
   always look up the IDs first.

Flow (user's choice): separate steps, `combine` offline, started by the user;
not an automatic backend that downloads and combines in one command (the
first plan of 2026-11-24).

### 3.2 `basecol` backend: list and download

New `backends/basecol.py`, `BasecolBackend(NlteBackend)`, `name = "basecol"`,
plus a small API client `basecol/client.py`.

**Catalogue.** `elements` (cached, 7 days, `net.cached_text`) gives the
targets. Molecule name and iso slug: from the InChI (isotope layer `/i`) and
the charge (`CO+` → `12C-16O_p`), as for the other NLTE backends. Colliders
are skipped in the molecule list.

**List** (`ald list basecol CO+`): one search request, then one
`information` request per current set (cached, 7 days). One line per set:

```text
 ID  partner  scheme       levels  T [K]       year  rec  file  title
384  e-       rotational        5  100-10000   2001  yes  yes   Electron-impact rotational excitation of CO+ ...
```

* `partner`: from `energyTableCollider.symmetricElement` (H2, p-H2, o-H2, e-,
  H, He, H+ are LAMDA partners; others are shown with `(not LAMDA)`).
* `scheme`: rotational / fine / hyperfine, from the target energy-table case
  and its quantum numbers.
* `file`: downloaded already.
* Old versions are not shown; `--all-versions` shows them (with the ID of
  the newer version).

Without a molecule, `ald list basecol` lists the targets with the number of
sets.

**Download** (`ald download CO+ --db basecol`): all sets with
`isRecommended and isLastVersion and isVisible` and a LAMDA partner.
`--dataset 384,526` downloads these sets instead (any set, also
not recommended; `--dataset all`: all current sets). Per set, into the **output** directory (the files are the
product of this step, not a cache):

```text
<output_dir>/basecol/<molecule_dir>/<id>_<partner>/
    information.json     # the API response, unchanged
    rates.txt            # rates/basecoltext, unchanged
    levels_target.txt    # energytable/.../levels/basecoltext of the target
    levels_collider.txt  # same for the collider
<output_dir>/basecol/<molecule_dir>/<id>_<partner>.json
                         # record: URLs, download date, BASECOL version, set summary
```

Existing sets are not downloaded again unless `--force`. Downloads use
`polite_download` with `[network] delay`. `download --all --db basecol` is
not offered (hundreds of sets; not needed).

**Updates** (`ald updates --db basecol`): for each downloaded set, is it still
`isLastVersion`? Are there new recommended sets for the downloaded molecules?

**References**: `Dubernet2024` (BASECOL) in `references.py`; per set, the
DOIs from `information.json`.

### 3.3 `ald combine`

```text
ald combine CDMS_DAT SET [SET ...] [--split statistical] [--numax CM-1]
            [--all-levels] [-o OUT]
```

* `CDMS_DAT`: a `.dat` file written by `--db cdms` (its `.json` must exist).
* `SET`: a set directory from 3.2, or its BASECOL ID (looked up in the output
  directory of the molecule).
* Python: `astrolinedata.combine(cdms, sets, split="statistical", ...)`
  returns the `Path` of the `.dat` file and writes the files.

Steps:

1. **Read** the CDMS file (pylamda) and its `.json`; read each set
   (`information.json`, `rates.txt`, `levels_*.txt`).
2. **Check the sets**: LAMDA partner, with the LAMDA IDs (1 H2, 2 p-H2,
   3 o-H2, 4 e, 5 H, 6 He, 7 H+; ProDiMo reads these IDs and names, see
   `read_nlte_lambda.f`); one set per partner ID (else error with the two
   IDs); H2 together with p-H2 or o-H2 → error (the same collisions twice);
   CDMS `.json` with `unit_dipole: true` and no dipole fix → error, unless
   `--allow-unit-dipole` (A would be wrong by µ²); linear target (cases `dcs`, `ltcs` and the 2Σ/hyperfine
   linear cases; else error); same molecule as the CDMS file (formula and
   charge; isotopologue from the InChI, warning if it differs from the CDMS
   iso slug, because BASECOL often uses the main isotopologue's rates).
3. **Quantum numbers**: CDMS names from the QNFMT of the entry. `--db cdms`
   stores them in its `.json` (`"quanta": ["N", "J"]`; small change of the
   CDMS backend). For CDMS files without this entry, `combine` stops with a
   message to convert the CDMS entry again. BASECOL names from the level
   file header (`J`, `N`, `F`, ...).
4. **Match levels**:
   * same quantum numbers → 1:1;
   * BASECOL coarser (e.g. N only; CDMS N, J) → split with `--split`
     (only `statistical`);
   * BASECOL finer than CDMS, a BASECOL level without CDMS level, or no rule →
     stop with a clear message.

   Energies: CDMS energies are used. A difference larger than 1 % (or
   0.1 cm-1) to the BASECOL energy gives a warning per level (BASECOL energies
   are often theoretical: CO+ J=1 3.864 cm-1).
5. **Rates**: collider ground state only (`ic = fc = 1`), see 3.4. Downward
   rates (initial CDMS energy > final). If a set gives only upward rates,
   the downward rates follow from detailed balance with the CDMS energies and
   weights (note in the file). If it gives both, check detailed balance;
   warning above 5 %. Rates between two CDMS levels of the same BASECOL
   level: none.
6. **Levels**: the CDMS levels that have rates for at least one partner
   (default). `--all-levels`: all CDMS levels (the extra levels have lines
   but no rates; warning). `--numax`: levels up to this energy [cm-1].
   Rounding: `combine` rounds all rates (after split, detailed balance and
   turning) to the significant digits of the BASECOL rate file of the set
   (set 384: 5; `BasecolRates.digits`). A note in the file and
   `combined.sets[].digits` in the `.json` give the number.
7. **Write** with the existing `_write_nlte` path (`.dat`, `.json`, `.kv`,
   pylamda checks). Default output:
   `<output_dir>/combined/<molecule_dir>/<iso_slug>__cdms<tag>__basecol<id>-<id>.dat`;
   `-o` gives another path; existing files are replaced only with `--force`. Partner lines name the BASECOL set and paper.
   Notes: CDMS entry and version, BASECOL IDs and versions, split method and
   reference, collider level, level selection, the warnings of steps 2–5.
   The `.json` stores all inputs (paths, IDs, versions, options), so that the
   file can be made again.
8. **Report** on the screen: matched levels, split levels, number of rates per
   partner, T ranges, warnings.

### 3.4 Collider levels

BASECOL rates can depend on the collider level (p-H2 j = 0, 2; o-H2 j = 1,
3). `combine` uses only the lowest level of the set's collider table
(`ic = fc = 1`: j = 0 for p-H2, j = 1 for o-H2),
as RADEX and LAMDA do for most data. Sets with thermalised rates have only
one collider level and are used as they are. This is written in the notes
of the file and in `docs/nlte.rst`.

### 3.5 Dipole moments (CDMS)

A reviewed table in the package, `data/cdms_dipoles.json` (tag → µ [D],
reference), like the reference catalogue in pylamda. Used by `--db cdms` if
the CDMS documentation says that a unit dipole moment was used: A is scaled
by µ², and the note names the reference. Without a table entry: as now (warning,
note, `unit_dipole: true`), and `combine` stops (3.3 step 2). The table starts
with checked entries only. CO+ needs no entry: CDMS 28513 gives µa = 2.61 D
(only the JPL entry 28009 uses a unit dipole).

### 3.6 Docs and tests

* Docs: `nlte.rst` (BASECOL section, `combine` section, the flow of 1, the
  collider-level rule), `cli.rst`, `sources.md` (API facts of 2.1, the
  "recommended" finding), `references`.
* Tests (pytest, stored API responses in `tests/data/basecol_web/`): CO+
  search/information/rates/levels (384), HCN search and the information of
  its sets (list output, several recommended sets per partner), download
  layout, `--dataset`, updates; `combine`: 1:1 match (a hyperfine or J-only
  case), statistical split (CO+: compare with the hand-made file, rates only;
  A differ by the dipole), two sets for one partner → error, BASECOL finer →
  error, detailed balance, collider ground state, `--all-levels`, `--numax`.

## 4. Implementation order

1. BASECOL API client and `list` (stored responses).
2. `download --db basecol` (file layout, updates, references).
3. CDMS: store quantum-number names in the `.json`; dipole table.
4. `combine`: reading, checks, 1:1 match, statistical split, writing.
5. Docs.

## 5. Left to the builder

Test data: the builder fetches the BASECOL responses once from the live API
and stores them (trimmed) in `tests/data/basecol_web/`. Level files look like
this (energy table 85, CO+):

```text
   Level         Energy              J
       1       0.000000              0
       2       3.864000              1
```

`ald list basecol` without a molecule: if a search without a target is not
possible in one request, list the targets without set counts (no request per
target).

* The exact list of BASECOL `case` designations that count as linear, and
  how the scheme (rotational / fine / hyperfine) is read from a case and its
  quantum numbers.
* The CDMS QNFMT → quantum-number names table for linear molecules.
* Names of the set directories for partners with spin isomers (`p-H2`).
* Column widths of the list output.
