# NLTE data: LAMDA, EMAA and CHIANTI (design)

Status (2026-11-18): the code for LAMDA files (`formats/lamda.py`, section 2.1: reader,
writer, comparison, `add_partner`) moved to pylamda (https://github.com/chrab/pylamda);
astrolinedata uses pylamda directly. pylamda reads partners by ID only (no
`partners="auto"|"name"`). The LAMDA format is followed strictly: neither package
supports water or CO as collision partner; a file with partners outside the format
(pylamda checks C01, C03, C11) is not supported, and astrolinedata refuses it
(`backends/nlte.check_supported`) instead of dropping blocks. The EMAA download still
requests only the standard partners. The sections below describe the design as built on
2026-11-15.

Status (2026-11-15): implemented as designed here, in four steps:

1. `formats/lamda.py`: reader, writer, comparison.
2. `backends/nlte.py`, `backends/lamda.py` and the table `backends/lamda_species.json`.
3. `backends/emaa.py`.
4. `--isomer`, `--dataset all`, `--all-isos` with all spin isomers; user guide
   `docs/nlte.rst`.

The `--colliders` selection was dropped: no dataset has both H2 and p-H2/o-H2, and
readers can ignore partners they do not need.

Section 1 records what was found on the two websites and in the files, section 2 the
design, section 3 the decisions.

## 1. Findings

### 1.1 The file format

Both databases use the LAMDA/RADEX format (LAMDA: <https://home.strw.leidenuniv.nl/~moldata/molformat.html>;
EMAA: `refs/lamda_file_format.pdf` = <https://emaa.osug.fr/file_format>, the same layout).

The file contains the following blocks in order:

- name
- mass [amu]
- NLEV, then NLEV level rows: `i  E[cm⁻¹]  g  [quanta ...]`
- NLIN, then NLIN line rows: `i  up  low  A[s⁻¹]  [ν GHz  E_up K]`
- NPART, then one collision block per partner:
  - the partner line (ID and free text)
  - NCOL
  - NTEMP
  - the NTEMP temperatures
  - NCOL rate rows: `i  up  low  k(T₁) … k(T_NTEMP)` [cm³ s⁻¹], downward rates only

Each value is preceded by a `!` header line.

What all 97 LAMDA files show (parsed with a prototype):

- **The header lines vary**: `!MOLECULAR WEIGHT`, `!MASS`, `! MASS`,
  `!COLLISIONS BETWEEN`, `!COLLISIONS WITH`, `! Partner 2, collisions between:` …
  A parser must go by position and counts, not by header text. Read by position, all 97
  files parse.
- **The counts decide, as in RADEX and ProDiMo** (Fortran list-directed reads):
  - `s-h.dat` and `si-h.dat` declare NTEMP = 20 but give 25 temperatures and 25 rates
    per row.
  - `oatom@lique.dat` declares NPART = 5 but holds a sixth block (`O + e`), which every
    reader ignores.
- **Text after the data**: notes (`!NOTES …` in `oh.dat`) and old rates commented out
  (`c+.dat`).
- **Quanta**: free text after E and g (`J`, `J_F`, `1.5_-_1`, `J_K+_K-`, …).

**Collision-partner IDs** (LAMDA): 1 = H₂, 2 = p-H₂, 3 = o-H₂, 4 = e, 5 = H, 6 = He,
7 = H⁺.

- In LAMDA files the ID is the reliable field. The text is free
  (`CO-pH2 from Yang et al. (2010)`, `HDO - para-H2, Faure…`, `C + p-H2 ! …`) and mainly
  holds the reference.
- Two LAMDA files contradict their own text: `hcn@hfs.dat` says `1 H2 = HCN-pH2 …` and
  `no+.dat` says `1 NO+ with (para-)H2`.
- **EMAA** uses the standard IDs correctly for the standard partners.
- Some EMAA files also have **extra partners** outside the standard: p-H₂O, o-H₂O and CO.
  - To stay usable with RADEX, these reuse IDs (`emaa.osug.fr/H2O_projectile`): 2 = p-H₂O,
    3 = o-H₂O, 5 = CO.
  - In EMAA's CO file, ID 2 therefore appears twice, once for p-H₂O and once for p-H₂.
  - **Only for these extra partners does the ID not identify the partner; the name
    does.** astrolinedata drops them (decision 2).

**ProDiMo** (`src_develop/read_nlte_lambda.f`, `MAP_COLLIDNAME`) takes the partner name
from the partner line between `" + "` and `" ! "` (its own files:
`2 CO + p-H2 ! from Flower (2001) …`). If that fails it falls back to the ID.

- It knows only the 7 LAMDA partners (`H2 p-H2 o-H2 e H He H+`, plus aliases `oH2`, `pH2`,
  `e-`, `elec`).
- An EMAA line `2 CO + para-H2O -- Ref: …` has no `" ! "`, so the name lookup fails, the
  ID fallback gives 2, and ProDiMo uses it as **p-H₂**. EMAA files with extra partners
  are therefore misread by ProDiMo unless these blocks are dropped (as astrolinedata
  does). Since 2026-11-18, ProDiMo also ends the name at `" -- "`.

### 1.2 LAMDA website

- **No API and no machine-readable index.**
  - `index.html` links 58 molecule pages (`CO.html`, …).
  - The molecule pages link 97 files at `datafiles/<name>.dat`, 110 MB in total.
- **File names are irregular**: `co.dat`, `13co.dat`, `oh2o@daniel.dat`, `ph2o@rovib.dat`,
  `n2h+_hfs.dat`, `HC5N-warm.dat`, `ch3oh_a.dat`, `catom.dat`, ….
  - Isotopologue, spin isomer and variant cannot be derived reliably from the name.
  - The page labels help in part (`12C16O-H2`, `pH2O (rovib)`).
- **Only linked files are current.** `oh.dat` (2013) is still on the server but the OH
  page now links `oh@hfs.dat` and `oh@zeno.dat`.
- **Versions**: there are no version numbers.
  - Each file has HTTP `Last-Modified` and `ETag` headers.
  - `database.history` is a dated free-text log since 2005 (e.g. "20oct2026 FvdT Fixed
    typos in ArH+, C4H-, Si, and SO2 datafiles").
- **References**:
  - the database paper: Schöier et al. 2005, A&A 432, 369 (`refs/lamda_Schoeier_2018.pdf`,
    arXiv version); the page also links van der Tak et al. 2020, arXiv:2004.11230;
  - LAMDA asks users to give the access date;
  - per file: free text on the partner lines (sometimes with a DOI) and the molecule page
    text with ADS links.
- **HTTPS**: `requests` (certifi) works. The macOS `curl` fails the certificate check
  (chain), so the backend uses requests, not curl or wget.

### 1.3 EMAA website

<https://emaa.osug.fr>; database paper: Faure, Bacmann & Jacquot 2025, A&A 700, A266.

- **Species**: `species-list` links 141 species pages `details/<species>`.
  - Spin isomers are separate species: `ortho-`, `para-`, `meta-`, `A-`, `E-`.
  - Rare isotopes are in brackets: `[13C]O`, `ortho-H2[18O]`, `HC3[15N]`.
  - Structural prefixes are kept: `c-C3H2`, `l-C3H2`.
- **Transition types per species**, each with a date version and an 8-hex id:
  - Rotation 119, Hyperfine Structure 44, Rotation-hot 13, Fine Structure 8, Rovibration
    4, Hyperfine-hot 4.
  - Older versions are under "Archives". There is never more than one current version
    per type.
  - **25 species have several current types**; HCN has Rotation, Hyperfine Structure and
    Hyperfine-hot.
- **Collision partners** (number of entries): p-H₂ 177, o-H₂ 94, e 55, He 39, H 24,
  p-H₂O 8, o-H₂O 8, CO 6, H⁺ 2. The user picks them before the download; all are
  possible at once.
- **Machine access** (undocumented; it is what the page itself uses):
  - `GET /API/details/getColliders/<id>` returns JSON:
    - `colliders[]`, each with `code`, `temps`, `e_up`, `ref`, a `doi` link and a
      `bibtex` link;
    - `e_levels`;
    - `destructors` and `formations` (empty for all species today).
  - `POST /details/<species>` with `target-search`, `file-import=<id>`,
    `colliders=<code>` (repeated), `send-mode=all`, `action=download` returns the file
    `CO.Rotation.3d0e1a5c.radex` (text).
  - `details-bibtex/<n>` redirects to the Crossref BibTeX of the paper; `details-doi/<n>`
    redirects to doi.org.
- **References in the file** (EMAA's convention):
  - line 2: `CO -- EMAA_DATASET_DOI: 10.17178/EMAA_CO_Rotation_3d0e1a5c`
  - NLEV line: `14 - ROTATION - Ref: CDMS (Oct. 2000) Müller et al. … https://doi.org/…`
  - partner line: `2 CO + para-H2O -- Ref: Faure et al. MNRAS 493 776 (2020) https://doi.org/…`
- **Citation policy**: cite the original papers and the dataset DOIs, Faure et al. 2025,
  and the sentence with doi:10.17178/EMAA.
- For a rare isotopologue without its own rates, EMAA uses the main isotopologue's rates
  and says so in the reference ("HCO+ data"). The spectroscopy is always that of the
  isotopologue itself.

## 2. Proposed design

Guiding rule, as for HITRAN and ExoMol: the data (levels, A, rates) are taken unchanged
from the database. Unlike HITRAN/ExoMol, the output file is **rewritten in one normalised
LAMDA layout**: the original layouts differ, references follow one rule (EMAA's `-- Ref:`
style, 2.2), and only the standard collision partners of the format are kept (2.1).

### 2.1 Data object: `formats/lamda.py`

```python
@dataclass
class CollisionSet:
    partner: str              # canonical name: H2 p-H2 o-H2 e H He H+
    partner_id: int           # LAMDA ID 1-7
    temperatures: np.ndarray  # [K], shape (ntemp,)
    up: np.ndarray            # level index (1-based, as in the file), shape (ncol,)
    low: np.ndarray
    rates: np.ndarray         # downward rate coefficients [cm3 s-1], shape (ncol, ntemp)
    reference: str            # text from the partner line
    text: str                 # the original partner line

@dataclass
class LamdaData:
    molecule: str             # line 2 without decoration
    mass: float               # [amu]
    level_energy: np.ndarray  # [cm-1]       (level i = index i-1)
    level_g: np.ndarray
    level_quanta: list[str]
    line_up: np.ndarray; line_low: np.ndarray
    line_a: np.ndarray        # [s-1]
    line_freq: np.ndarray     # [GHz], NaN if not given
    line_eup: np.ndarray      # [K], NaN if not given
    collisions: list[CollisionSet]
    title: str                # rest of line 2 (description)
    dataset_doi: str | None   # EMAA: "-- EMAA_DATASET_DOI:" on line 2
    level_type: str           # EMAA: "ROTATION", ... on the NLEV line
    level_reference: str      # EMAA: "Ref:" on the NLEV line
    source: str               # written as "!SOURCE: ..." after the data
    notes: list[str]          # lines after the data

def read_lamda(path, partners="auto"|"id"|"name") -> LamdaData
def write_lamda(data, path) -> None
LamdaData.partner(name) -> CollisionSet       # any spelling: "pH2", "para-H2", ...
LamdaData.select_partners(names) -> LamdaData
LamdaData.references() -> list[dict]          # role, partner, text, dois
CollisionSet.rate(T, clamp=False)             # linear in T; outside: ValueError, or clamp (RADEX)
compare_lamda(a, b, match="auto", rtol=1e-6, atol=1e-3) -> LamdaDiff
```

Arrays as in `read_par` (one array per field). **Parser rules:**

- Read by position. Lines whose first non-blank character is `!` are comments.
  - A line that starts with a letter where a count is expected is a comment line without
    `!` (ProDiMo's `CH+_Lambda.dat`: `NUMBER OF COLL TRANS`). It is skipped with a
    warning, as RADEX and ProDiMo skip it by position.
- The partner line must start with the partner ID, also when the line names the
  partner. A line without the ID is an error (ProDiMo's `S_Lambda.dat`: `S + e- ! …`).
- The counts decide. Surplus values are ignored with a warning (`s-h.dat`), and so are
  surplus blocks (`oatom@lique.dat`).
- The text after the last block goes into `notes`.
- **Partner names**:
  - LAMDA files: name from the ID (1–7). The text is only the reference.
  - ProDiMo-style lines (`partners="auto"`/`"name"`): name between `" + "` and `" ! "`;
    a line may also end in `" !"` without a reference (`2 p-H2S + o-H2 !`).
  - EMAA files: name from the text (after `+`, before `--`), mapped with an alias table:
    `para-H2` → `p-H2`, `electron` → `e`, ….
- **Only the standard partners of the format are kept** (decision 3.2): IDs 1–7 =
  `H2 p-H2 o-H2 e H He H+` (ProDiMo's names).
  - EMAA's p-H₂O, o-H₂O and CO blocks (IDs 2/3/5 reused) are recognised by name and
    dropped, with an info message. The `.json` lists them under `dropped_partners`.
  - The IDs in the written files are therefore unambiguous again.

**Comparison** (`compare_lamda(a, b) -> LamdaDiff`). The files are small (at most a few
MB), so two datasets are compared in Python rather than by a text diff. A text diff
breaks as soon as levels are renumbered or numbers are reformatted.

- **Inputs**: two `LamdaData` objects or paths, e.g. the old and new version of a file,
  or LAMDA's and EMAA's CO.
- **Level matching** (`match="auto"`):
  - by the quanta string (whitespace normalised), if it is unique in both files;
  - otherwise by energy (within `atol`, default 1e-3 cm⁻¹) and g;
  - `"index"` forces matching by level number.
  - Lines and collisional transitions are matched through the matched levels, so
    inserted levels do not show up as changes of everything after them.
- **`LamdaDiff` reports**:
  - molecule name and mass;
  - levels: counts, added, removed, E or g changed;
  - radiative lines: counts, added, removed, A changed (relative change > `rtol`,
    default 1e-6, plus the largest change), frequency changed;
  - collision partners: added, removed;
  - per common partner:
    - temperature grid (counts, T range, added and removed temperatures);
    - transitions (counts, added, removed);
    - rate changes on the common grid: number changed beyond `rtol`, largest relative
      change, and where it is;
  - references: changed.
- **Uses**: `bool(diff)` (any change), `diff.summary()` (lines of text: "new collision
  partner H", "levels 41 → 51 (10 added above 1000 K)", "p-H2: 820 → 1275 transitions,
  T grid 2–3000 K unchanged, rates changed for 3 transitions (max 12 %)"), and
  `diff.as_dict()` for the `.json` and tests.

### 2.2 Output: normalised `.dat` + `.json` + `.kv`

`write_lamda` writes the object back in one layout:

- the header lines of LAMDA's `molformat.html`;
- the values exactly (the number formats are chosen so that every value is written
  without loss; the Einstein A values always in exponential notation, `8.542e-05`);
- **references in EMAA's `-- Ref:` style** (decision 3.1), on the line where the data
  they describe start;
- source and notes as comment lines after the data. RADEX, ProDiMo and our reader stop
  after the last block, so this is safe.

```text
!MOLECULE
CO -- EMAA_DATASET_DOI: 10.17178/EMAA_CO_Rotation_3d0e1a5c
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
14 - ROTATION - Ref: CDMS (Oct. 2000) Müller et al. J. Mol. Struct. 742 215 (2005) https://doi.org/10.1016/j.molstruc.2005.01.027
...
!COLLISIONS BETWEEN
2 CO + p-H2 -- Ref: Dagdigian MNRAS 514 2214 (2022) https://doi.org/10.1093/mnras/stac1430
...
!SOURCE: https://emaa.osug.fr/details/CO, Rotation 2023-03-25 (id 3d0e1a5c), retrieved 2026-11-15, astrolinedata 0.1.0
!NOTES
!(notes of the original file)
```

**Reference rule** (EMAA style; used for LAMDA files too):

| Line | Content |
|---|---|
| line 2 | `<molecule>`, plus `-- EMAA_DATASET_DOI: <doi>` if the database gives a dataset DOI (EMAA) |
| NLEV line | `<n>`, plus `- <TYPE> - Ref: <spectroscopy reference> [<doi url>]` if known |
| partner line | `<id> <molecule> + <partner> -- Ref: <reference> [<doi url>]` |

- **For LAMDA files**: the partner reference is the free text of the original partner
  line, with "from" and the leading `CO-pH2` stripped where this is safe. The original
  line is kept in the `.json`. No spectroscopy reference is in the file; the molecule
  page text goes to the `.json`.
- **Why it is safe**: all readers take only the first token of line 2 and of the NLEV
  line. ProDiMo reads the partner name between `" + "` and `" ! "`; with `-- Ref:` the
  name lookup fails and ProDiMo falls back to the ID. This is correct now that only the
  standard partners are kept. ProDiMo's reader will be adapted to `-- Ref:` later.

The `.json` holds the same references in structured form, as for HITRAN/ExoMol (key,
DOI, note, BibTeX; EMAA: the Crossref BibTeX of each paper, fetched at download time), so
`export_references` covers NLTE data too.

- **The `.json` also contains**:
  - `kind: "nlte"`;
  - number of levels and lines, E_max;
  - per partner: name, ID, number of transitions, T range, reference;
  - source URL, version (LAMDA: Last-Modified/ETag; EMAA: date and id), retrieval date.
- **The `.kv` file** holds the scalar part for Fortran.
- **No FITS and no Fortran reader for now**: ProDiMo reads the LAMDA format already.
  Possible later: FITS HDUs `LEVELS`, `LINES`, `COLL_<partner>`.
- **The original file is kept only in the download cache** (decision 3.5):
  `<cache>/lamda/datafiles/…`, `<cache>/emaa/<species>/<id>.radex`.

**File names**: `<output>/<database>/<molecule_dir>/<name>.dat`, with the spin isomer
as a prefix (decision 3.3):

| | example |
|---|---|
| LAMDA: `[<isomer>-]<iso_slug>__<file stem>` | `ortho-1H2-16O__oh2o@daniel.dat`, `12C-16O__co.dat`, `13C-16O__13co.dat` |
| EMAA: `[<isomer>-]<iso_slug>__<type>[-<date>]` | `1H-12C-14N__rot.dat`, `1H-12C-14N__hfs.dat`, `1H-12C-14N__hfs-hot.dat`, `12C-16O__rot-2021-12-21.dat` (archived) |

- **EMAA short type names**: Rotation → `rot`, Hyperfine Structure → `hfs`, Fine
  Structure → `fs`, Rovibration → `rovib`, Rotation-hot → `rot-hot`, Hyperfine-hot →
  `hfs-hot`. A type EMAA adds later gets a slug of its label.
- **Datasets side by side**: different types of one species never share a file name, so
  all of them can be downloaded and kept side by side.
- **Versions**: the current version has no date in its name, as for ExoMol. An update
  replaces the file, and the version (date and EMAA id) is in the `.json`. An archived
  version, which must be requested explicitly, gets its date.

### 2.3 Species identity

- **`iso_slug` as for HITRAN/ExoMol** (`12C-16O`, `1H2-16O`), so `search("CO")` finds the
  isotopologue in all four databases.
- **New `Isotopologue` field `spin_isomer`**: `"ortho"`, `"para"`, `"meta"`, `"A"`, `"E"`
  or None. It becomes a prefix of `name` (`ortho-1H2-16O__…`, see above).
- **EMAA species names → iso_slug + isomer**, deterministically: strip the isomer prefix,
  keep the structural prefixes `c-`/`l-` in the molecule, take the bracketed isotopes, and
  use the main isotope for the rest (`species.DEFAULT_MASS_NUMBER`).
- **LAMDA file names → iso_slug + isomer**: a **curated table** shipped with the package
  (`backends/lamda_species.json`, 97 entries: file → molecule, iso_slug, isomer,
  description). Files not in the table (new ones) are listed with `iso_slug = None` and
  can be downloaded by file name, with a warning to extend the table.
- **Assumptions in the LAMDA table** (agreed 2026-11-15). Each entry has a `comment`,
  which goes into the metadata of the converted file:
  - **Isotopologues are listed under their parent molecule**, as in HITRAN/ExoMol:
    | LAMDA file | parent molecule |
    |---|---|
    | HDO | H2O |
    | DCO+ | HCO+ |
    | ND | NH |
    | HD | H2 |
    | NH2D | NH3 |
    | H2D+, D2H+ | **H3+** (output directory `H3_p`) |
  - **C3H2 is the cyclic isomer** `c-C3H2` (LAMDA only says "C3H2"; its energies come from
    JPL's c-C3H2).
  - **CH3CN** keeps LAMDA's "ortho"/"para", strictly the A/E symmetry species.
  - **Methyl formate is `HCOOCH3`**, as in EMAA (LAMDA's page: CH3OCHO; both names are
    common), with slug `1H-12C-16O2-12C-1H3`. EMAA's `A-HCOOCH3` gives the same slug.
  - **O++** has slug `16O_p2` (ExoMol's `_pZ` rule for charge Z).

### 2.4 Backends

A common base **`NlteBackend(Backend)`** (`backends/nlte.py`):

- `convert` reads the raw file, normalises it and writes `.dat`, `.json` and `.kv`.
- `nu_range`/`smin` give a ValueError ("not available for NLTE data"). A level cut by
  E_max would be the NLTE counterpart; that comes later.
- The class attribute `kind = "nlte"` (HITRAN/ExoMol: `"lines"`).

**`LamdaBackend`** (`"lamda"`):

- **Catalogue**: the index page and the 58 molecule pages, cached for 7 days (like the
  ExoMol API), plus the curated table.
- **Datasets** are the files of an isotopologue and isomer. If there is one file, it is
  used; if there are several (H₂O: `daniel` and `rovib`; HCN: `hcn`, `hcn@hfs`,
  `hcn@xpol`), `DatasetChoiceError` lists them, as for ExoMol.
- **Download**: `GET datafiles/<file>` with requests. The URL, date, `Last-Modified` and
  `ETag` are recorded.
- **`check_updates`** reports:
  - files whose `Last-Modified`/`ETag` changed (HEAD request);
  - files no longer linked from their page (superseded, like `oh.dat`);
  - `database.history` entries after the download date that name the molecule or file
    (<https://home.strw.leidenuniv.nl/~moldata/database.history>; dated free-text
    lines `17feb2005  FLS  …`). Matching is by molecule name and file name.
  - New files on the page of a molecule we have.
  - **What changed**: for a changed file the new version is downloaded to a temporary
    location and compared with the local data (`compare_lamda`). The `UpdateInfo`
    details hold `diff.summary()`. These files are small, so this costs one download per
    changed file.
- **References**:
  - Schöier et al. 2005 (and van der Tak et al. 2020);
  - the partner-line texts, with any DOIs found in them;
  - the ADS links of the molecule page;
  - the access date (as LAMDA asks).

**`EmaaBackend`** (`"emaa"`):

- **Catalogue**: the `species-list` page, cached for 7 days.
- **Datasets** are the transition types of a species, each in its current version, named
  by the short type names (2.2). The default follows the ExoMol rule (decision 3.4):
  - one type: use it;
  - several: `DatasetChoiceError` with the list: type, number of levels, partners, T range,
    date.
  - `--dataset hfs` (or the EMAA label, `"Hyperfine Structure"`) picks a type.
  - `--dataset rot-2021-12-21` picks an archived version.
  - `--dataset all` (Python: `dataset="all"`) takes every current type. This is the NLTE
    counterpart of `--all-isos`, and the two can be combined.
- **Collision partners**: download all standard partners (p-H₂O, o-H₂O and CO are not
  requested). A further selection (`colliders=["p-H2", "o-H2"]`) is applied in `convert`
  and added to the file name, like the wavenumber range.
- **Download**:
  - the `getColliders` JSON;
  - the POST download into `<cache>/emaa/<species>/<id>.radex`;
  - the Crossref BibTeX of every reference.
  - Requests are sequential and cached, with a generic User-Agent.
- **`check_updates`**:
  - The details page of each local species is read again. A different current id for a
    local type means a new version; new types are reported too.
  - The **news page** <https://emaa.osug.fr/whatsnew> is read as well. Its entries are
    dated (`<div class="news"><h2>October 12th, 2026</h2><p>Added datafiles for …</p>`).
    Entries after the download date that name a local species are reported. The formula
    is HTML (`HN<SUP>13</SUP>C`); matching uses it without tags against the species name
    without brackets (`HN[13C]`).
  - **What changed**: as for LAMDA, a new version is downloaded to a temporary location
    and compared with the local data (`compare_lamda`); the summary goes into the
    `UpdateInfo` details.
- **Robustness**: the interface is undocumented and may change. The parsing is kept in one
  function, and a network test checks it. Worth asking the EMAA team whether the `/API/`
  is meant to be public, or whether a bulk download exists.

### 2.5 API, CLI, documentation

- **Unchanged and covering all four databases**: `search`, `list_species`, `datasets`,
  `local_species`, `check_updates`, `export_references`, `clear_cache`.
- **Database guess**: an NLTE database is never guessed from a molecule alone.
  `download("CO")` stays HITRAN; NLTE data needs `database="lamda"`/`"emaa"`
  (`--db lamda`).
- **New download options**:
  - `spin_isomer=` / `--isomer ortho|para|meta|A|E`
  - `colliders=` / `--colliders p-H2,o-H2` (standard partners only; both backends,
    applied in `convert`)
- **Python**: `ald.read_lamda(path)` returns a `LamdaData`; `ald.write_lamda`;
  `ald.compare_lamda(a, b)` returns a `LamdaDiff`.
- **CLI**: `astrolinedata compare A.dat B.dat` prints `diff.summary()` (`--json` for
  `as_dict()`). `astrolinedata updates` shows the summaries of changed NLTE files.
- **Docs**: an output page for `.dat`; the LAMDA and EMAA sources in `docs/sources.md`;
  CLAUDE.md.
- **Tests** (offline; data in `tests/data/`):
  - `co.dat`, `s-h.dat` (NTEMP quirk), `oatom@lique.dat` (surplus block) and EMAA's CO
    file (ID reuse; H₂O/CO blocks dropped);
  - read → write → read round trip;
  - comparison: identical files give an empty diff. Edited copies give the expected
    report: a level inserted (renumbering), a partner added, rates changed, the T grid
    extended. LAMDA vs EMAA CO is compared via energy matching;
  - the update check with saved `database.history` and `whatsnew` pages;
  - partner mapping;
  - parsing the species list and details page from saved HTML.
  - Network tests: one small file per backend.

### 2.6 Implementation order

1. `formats/lamda.py` with read/write, `compare_lamda` and tests. This is useful on its own, e.g. for
   ProDiMo's existing files.
2. `NlteBackend` + `LamdaBackend`, with the curated table.
3. `EmaaBackend`.
4. API/CLI options, docs.

## 3. Decisions

Decided on 2026-11-15:

1. **Reference rule**: EMAA's `-- Ref:` style for both backends (2.2). ProDiMo's reader
   will be adapted.
2. **Collision partners**: only the standard partners of the format (IDs 1–7). EMAA's
   p-H₂O, o-H₂O and CO are ignored.
3. **Spin isomers in file names**: as a prefix, `ortho-1H2-16O__…`.
4. **EMAA species with several transition types** (25 species, e.g. HCN: Rotation,
   Hyperfine Structure, Hyperfine-hot; CH⁺: Rotation, Rovibration; OH: Fine Structure,
   Hyperfine Structure):
   - Without `--dataset` the download stops with the list (as ExoMol without a
     recommendation).
   - Every type can be downloaded and kept side by side: short type names in the file
     names (`__rot`, `__hfs`, `__rovib`, …), and `--dataset all` for all of them.
   - The current version has no date in the name; archived versions do.
5. **Original file**: kept only in the download cache.
6. **Later**: a level cut by E_max, FITS output, a Fortran reader, and combining sources
   (e.g. EMAA rates with HITRAN lines). Not part of this step.
7. **Adding one collision partner from another file** (2026-11-18): `formats.lamda.add_partner`
   (data) and `api.add_partner` / `astrolinedata add-partner` (files). Levels matched as
   in `compare_lamda`, with looser energy tolerances (0.1 cm⁻¹ + 1e-4 E: sources differ
   by ~0.01 cm⁻¹); only transitions between target levels, values and T grid unchanged;
   errors for an existing partner (unless `replace_existing`), differing g, and a
   different level order. Provenance: a note line in the `.dat`, `added_partners` and the
   source's references in the `.json`; output `<target>+<partner>.dat`, never the
   input files. First use: electrons from CHIANTI's O I in LAMDA's `oatom@lique.dat`.

## 4. CHIANTI backend

Added 2026-11-17 (`backends/chianti.py`), from ProDiMo's `data/chianti/chianti_to_lamda.py`
(W.-F. Thi 2023, C. Rab 2026). Findings on the files and ChiantiPy: `docs/sources.md`,
CHIANTI.

- **Source**: a local CHIANTI database; `download()` only checks the ion's files.
  ChiantiPy (extra `chianti`) is needed only for the conversion; the catalogue reads
  `masterlist.ions` and `VERSION`.
- **Pinned version** (decided 2026-12-13, as fiasco does): astrolinedata is tied to one
  tested CHIANTI release, `CHIANTI_RELEASE` (11.0.2: Zenodo record 25105774,
  doi:10.5281/zenodo.25105774, 607 MB, MD5 checked). `ald chianti install [--force]`
  (`api.install_chianti`) downloads it and unpacks it into
  `<cache_dir>/chianti/database/<version>`; `cache-clear chianti` deletes it. Why not
  "the latest": a new database can break ChiantiPy before ChiantiPy catches up, the
  CHIANTI website has no machine-readable release information, and releases are rare.
  No `--dir` option: a database elsewhere is given with `[chianti] xuvtop` or `XUVTOP`.
  A new pinned version is a code change (constants, then the `--network --large` test).
- **Lookup order** of the database directory (`ChiantiBackend.xuvtop()`): `[chianti]
  xuvtop`, `XUVTOP`, the installed database. Nothing is written to a config file.
  Without a database, the backend raises `NoDatabaseError` (a `FileNotFoundError`) with a
  hint that names `ald chianti install`. `api.search` logs it at INFO only if CHIANTI was
  named (`--db chianti`), else at DEBUG, so a search of all databases stays quiet;
  `list` and `download` give it as the error.
- **Identity**: molecule as in the LAMDA table (`C+`, `O++`), from charge 3 on ExoMol's
  `Fe_p12` (a `Fe12+` would read as a cluster Fe₁₂ with charge 1); iso slug of the main
  isotope (`20Ne_p2`); dataset = CHIANTI name (`ne_3`), so the file is
  `chianti/Ne_p2/20Ne_p2__ne_3.dat`. Requests accept `Ne++`, `Ne_p2`, `Ne III`, `NeIII`,
  `ne_3`; lookup is case-sensitive for formulas (`CO` is not cobalt).
- **Mass**: IUPAC 2021 standard atomic weight (abridged), not mendeleev.
- **Conversion** (`chianti_to_lamda`, a pure function of a `ChiantiIon`, so it is tested
  without ChiantiPy):
  - levels: observed energy, else theoretical (no gaps in the numbering; the old script
    dropped unobserved levels without renumbering, which gave invalid files);
    `e_max` [K] cut; CHIANTI numbers in the `.json`; quanta = `<configuration>_<2S+1><L><J>`;
  - level order: **decided 2026-12-13**, the kept levels are sorted by energy with
    `pylamda.fix(data, sort_levels=True, missing_columns=False)` (fix L01, stable sort, only a
    renumbering) after the transitions are oriented. Before, they kept CHIANTI's order,
    which follows the theoretical energies (Mg II 3d ²D5/2 below ²D3/2 observed; Fe II: 84
    of 142 levels move). The LAMDA format lists levels by increasing energy, and ProDiMo
    refuses rows with up < low. The level numbers in `chianti_levels`, `theoretical_levels`
    and `swapped` are renumbered with the same stable sort; `levels_moved` counts the
    moved levels, and pylamda's note (`! pylamda <version> fix: L01 …`) is the last note;
  - lines between kept levels, two-photon entries (wvl 0) dropped; ν from |wvl|;
  - e and H⁺ de-excitation rates at `[chianti] temperatures`; a partner without a usable
    rate below 1e4 K is dropped (as in the script);
  - negative rates: **decided 2026-12-14**, `[chianti] negative_rates`. Before, a
    temperature with a negative rate (among the written transitions) was left out for the
    whole partner; a few bad fits then removed much of the grid (`e_max = 300000`: S II
    10–3000 K because of 9 of 2415 transitions, Fe II 300–2000 K because of 3 of 4339).
    The fits oscillate (S II 53→58: 2.7e-5 at 10 K, −2.6e-5 at 500 K, 6e-7 at 4000 K), so
    also the positive values below the negative ones are doubtful. Default
    `"zero-low-branch"`: such a transition gets rate 0 up to its highest negative
    temperature (`t_zero`), the values above are kept; negative at the highest
    temperature → transition left out. Listed in `zeroed_rates` / `dropped_transitions`
    (renumbered like `swapped`), counted in a note. `"drop-temperatures"` keeps the old
    rule;
  - inverted pairs: CHIANTI numbers levels by theoretical energy and takes `lvl2` as
    upper, so `lvl2` can lie below `lvl1` in observed energy. Copied as they are, such
    a row is an excitation rate without the Boltzmann factor, and a LAMDA reader makes
    both directions too large by exp(|ΔE|/kT) (Fe III: ΔE/k up to 6400 K). **Decided
    2026-11-17**: turn them around (upper = `lvl1`) and multiply the rate and A by
    g(lvl2)/g(lvl1); exact for the rates (Υ symmetric), for A it assumes CHIANTI's line
    strength holds for the observed direction (one O II line below 1e5 K). Every swap
    is listed in the `.json` (`chianti.swapped`: written and CHIANTI levels, factor),
    and a note in the `.dat` gives the counts. This is the one place where CHIANTI
    values are changed (by an exact factor).
- **Output**: computed values rounded (`SIGNIFICANT_DIGITS`: rates and computed A 5,
  ν 9, E_up 8 digits; the LAMDA writer itself stays lossless). No local paths in the
  files: `!SOURCE:` and `.json` name only the CHIANTI and ChiantiPy versions.
- **Updates**: `VERSION` of the database in use vs `database_version` of the local files,
  and vs the pinned version (a report if they differ). The website is not checked.
- **Not done**: H and H₂ collisions (not in CHIANTI; ProDiMo's `*_plusH.dat` files add
  them by hand), keeping only observed levels (would need renumbering of all
  transitions; the theoretical energies are what CHIANTI uses itself).
