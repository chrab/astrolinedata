# astrolinedata: design of a data management tool for spectral line data

Status: draft, all design decisions made.

## Main goals

- Python tools and scripts to manage molecular line data.
- Molecular line data means line lists and/or partition functions, plus metadata (e.g.
  mass, abundance, nuclear-spin degeneracy, references).
- The data is meant for codes that do their own calculations (e.g. ProDiMo, LTE line
  transfer): they use ν, A, g′, g″, E″ and Q(T). Precomputed quantities such as the
  intensity S are kept as the source provides them and are informational only.
- Download spectral line data from various sources. For now HITRAN and ExoMol, but other
  sources will likely be added in the future, so each database is a separate backend behind
  a common interface.
- Convert the data to a common format (see [Common format](#common-format)): the text
  format (`.par` + `.pf`) or one FITS file per isotopologue (see [FITS format](#fits-format)).
- More formats may follow (e.g. HDF5). Keep the writers separate from the backends, so a
  new output format only needs a new writer.
- Store the downloaded raw data locally in a cache. The cache should be simple: one
  directory per database, easy to clear and re-download if necessary.
- Provide a Fortran module that reads the common format (line lists and partition
  functions) into a common structure, e.g. a Fortran derived type, for use in codes such as
  ProDiMo (see [Fortran reader](#fortran-reader)).
- Check the databases for updates.
- Each tool/code for each database (e.g. HITRAN) should also run independently.
- In addition, a common interface with features like:
  - download this molecule and this isotopologue from this database
  - search for a molecule in various databases
  - convert the data to the common format, if necessary
  - list all molecules available in a database
  - show all updates in a database since the last time I downloaded data
- Usable from the command line, but also from a Python script or notebook. Every feature
  is a Python function first; the CLI is a thin layer on top.

## Guiding rule for ExoMol

**ExoMol data is converted with the ExoMol conversion tool (PyExoCross).** Whatever it does
(intensities, abundance handling, broadening defaults) is what we use for now. Our code
only wraps it: it calls PyExoCross, moves and renames the output, writes the `.pf` from the
dataset's own `.pf` file (see [Partition functions](#partition-functions)) and writes the
metadata. It does not reimplement or
correct the conversion. The only PyExoCross options we choose are which quantum numbers
go into the `.par` quanta fields, and in which format (see
[ExoMol quantum numbers](#exomol-quantum-numbers)).

## Common format

### Line lists

- HITRAN 160-character `.par` format, every line exactly 160 characters.
- Intensities S at T_ref = 296 K, in cm⁻¹/(molecule cm⁻²).
- **One isotopologue per file**, for all sources including HITRAN.
- **Intensities and abundance:** S is kept as the database provides it. Nothing is
  rescaled.
  - HITRAN: S includes the natural isotopic abundance.
  - ExoMol (PyExoCross default abundance = 1): S does not include it.
  - The metadata records which convention applies (abundance-scaling flag) and the
    natural abundance, so the files can still be compared.
  - Why this is enough: the target codes (see [Main goals](#main-goals)) do not use S
    or the abundance. They compute the line strengths themselves from A, g′, g″, E″, ν
    and Q(T), assuming LTE. What matters is
    that the g′/g″ in the `.par` and the Q(T) in the `.pf` use the same nuclear-spin
    convention (see [Partition functions](#partition-functions)).
- **Fields a source does not provide:**
  - M/I ids: HITRAN ids where they exist; otherwise whatever PyExoCross writes for the
    `species_id` passed in (currently the dummy `991`, i.e. M=99, I=1).
  - Broadening parameters (γ_air, γ_self, n_air, δ_air): use the source values. For ExoMol
    these are whatever PyExoCross writes (currently the defaults from the `.def.json`).
    If a source has none, **leave the field empty** (blanks, so the line keeps exactly
    160 characters). The Fortran reader must check whether the field is blank before
    converting it (see [Fortran reader](#fortran-reader)).
  - Quantum-number fields: HITRAN values unchanged. For ExoMol, PyExoCross writes the
    quantum numbers of the states file; we only choose which ones (see
    [ExoMol quantum numbers](#exomol-quantum-numbers)).

### ExoMol quantum numbers

The four `.par` quanta fields (V′, V″ = global, Q′, Q″ = local, 15 characters each) are
filled by PyExoCross from the states file when it is given the labels and formats
(`global_qn_label_list`, `local_qn_label_list`, `*_qn_format_list`). Without them it
writes the placeholder `0.0`. The choice is made by `select_quanta()` from the `.def.json`:

- Quantum numbers are the states-file fields after ID, E, g, J and the optional
  uncertainty/lifetime/g-factor, without `Auxiliary:` fields, named without prefix
  (`dcs:v` -> `v`), as PyExoCross names them.
- Global: electronic state, then vibrational labels (`v`, `v1`, ..., `l`..., `Gvib`).
- Local: J, then K/Ka/Kc/N/Omega/symmetry/parity labels, then the rest.
- Labels are taken in that order while they fit into 15 characters; the others are not
  written. PyExoCross concatenates the formatted values and right-justifies them in the
  field. This is not HITRAN's molecule-class layout.
- Formats come from the `.def.json` with two fixes: Omega and Sigma get one decimal when
  declared as integers (MgH/XAB declares `I5` but stores Ω = 0.5, and PyExoCross would
  round it to 0); a combined format such as `%7d/%7.1f` (J) becomes `%7.1f`, because
  PyExoCross cannot use it.
- The metadata records the layout (`line_list.quanta`: labels, formats, widths, the labels
  not written), so the fields can be split again.

Examples (leading blanks omitted): MgH/XAB global `X2SIGMA+  8` (state, v), local
`20.5  0.5-f` (J, Ω, parity, e/f; Λ and Σ do not fit); SiO/EBJT global `23` (v), local
`1.0` (J).

### Partition functions

- `.pf` text file: the first line holds the number of data lines, then two columns, `T [K]`
  and `Q(T)` (ProDiMo format).
- The `.pf` and the `.par` of one isotopologue must be consistent: Q(T) uses the same
  nuclear-spin convention (g_i) as the statistical weights g′/g″ in the `.par`. This is
  guaranteed by always taking both from the same source; never combine a `.par` from
  one database with a `.pf` from another. Both files have the same name except for the
  extension. g_i is recorded in the metadata.
- **Temperature grid:**
  - ExoMol: the `.pf` file of the dataset, as ExoMol recommends (Tennyson et al. 2024,
    §2.8), interpolated linearly onto the grid (whole kelvins: the file values
    unchanged) and cut at the file's T range (e.g. CH3/AYYJ 1–2000 K, SiO/SiOUVenIR
    1–10000 K); written with the file's F15.4. PyExoCross computes the intensities in
    the `.par` with Q(296 K) from the same file, so `.par` and `.pf` are consistent.
    Summing the states file with PyExoCross instead (until 2026-11 the code did that)
    gives the same values within 1e-5 for SiO, MgH, CS, HCN, OH, CH3 and within 1e-4
    for NH3/CoYuTe and PH3/SAlTY (checked 2026-11-15), but extrapolated beyond the
    dataset's temperature range.
  - HITRAN: the same grid, computed with HAPI. HAPI (TIPS_2025) does not extrapolate: it
    covers 1 K to an isotopologue-specific T_max (e.g. 5000 K for H2O, 9000 K for CO,
    6000 K for HF) and raises an error above. The grid therefore stops at T_max. The
    native limits (T_min, T_max) are always recorded in the metadata.
- **Source of Q for HITRAN** (option): HAPI `partitionSum()` (TIPS_2025, **default**) or
  the HITRAN `q<N>.txt` files. Both are TIPS_2025, so they are consistent with the HITRAN
  intensities. The choice is recorded in the metadata.

### Output format option

`output.format` in the config (`--format` on the command line, `output_format=` in Python):

| Value | Files per isotopologue |
| --- | --- |
| `par` (**default**) | `.par`, `.pf`, `.kv`, `.json` |
| `fits` | `.fits`, `.json` |
| `both` | all of the above |
| `fits-reduced` | `.red.fits` (reduced FITS layout, see below), `.json` |

The backends always produce the `.par` and `.pf` first (HITRAN records and PyExoCross
`.par` unchanged). The FITS writer converts them afterwards, then the files not
requested are deleted (the intermediate `.par`/`.pf` of a `fits` download). Files of the
other format that existed before the conversion are kept and written again, and the output
format becomes the combination, e.g. `both` or `par+fits-reduced` (changed 2026-12-03;
before, they were deleted). So the directory
always matches the `files` entry of the `.json`. The `.json`
is always written: the library listing and the update check read it.

### FITS format

(Reduced layout, `<isotopologue>__<dataset>.red.fits`, output format `fits-reduced`,
added 2026-12-03: the same HDUs, but `LINES` has only `nu`, `a`, `elower`, the four quanta
codes, `gp` and `gpp`, the fields that ProDiMo's `read_hitran` uses; 48 instead of 85 bytes
per line. `ALDLAYOU = 'reduced'`. Fortran: `ald_read_fits_red` into `ald_red_species`,
which keeps the quanta as codes plus the two lookup tables.)

One FITS file per isotopologue, `<isotopologue>__<dataset>.fits`, uncompressed.
**There is one layout for all databases:** every HDU, column and keyword is always
present, and the same thing has the same name whatever the source. A keyword whose value
is unknown or does not apply has no value (FITS "undefined"); the Fortran reader turns
that into -1 (numbers), `''` (strings) or `.false.`.

**HDU 0 `PRIMARY`** (no data):

| Keyword | Meaning | HITRAN example | ExoMol example |
| --- | --- | --- | --- |
| `ORIGIN` | `'astrolinedata'` | | |
| `ALDVERS` | astrolinedata version | `'0.1.0'` | |
| `ALDFORM` | FITS layout version (currently 1) | `1` | `1` |
| `ALDLAYOU` | `'full'`, or `'reduced'` for `<name>.red.fits` (missing in files before 2026-12-03: full) | `'full'` | `'full'` |
| `DATE` | creation date (UTC) | | |
| `DATABASE` | database | `'hitran'` | `'exomol'` |
| `DATASET` | dataset / line list | `'HITRAN2024'` | `'EBJT'` |
| `DBVERS` | dataset version | `'HITRAN2024'` | `'20160726'` |
| `DLDATE` | download date (UTC) | | |
| `MOLECULE` | molecule | `'CO'` | `'SiO'` |
| `ISOTOPOL` | isotopologue, ExoMol-style name (the shared identifier) | `'13C-16O'` | `'29Si-16O'` |
| `FORMULA` | formula in HITRAN style (see below) | `'13C16O'` | `'29Si16O'` |
| `MASS` | molar mass [Da] | `28.99827` | `44.97141` |
| `ABUNDANC` | natural abundance | `0.0110836` | undefined |
| `G_I` | state-independent nuclear-spin degeneracy | `2.0` | undefined |
| `ABUNSCAL` | `T` if S includes the natural abundance | `T` | `F` |
| `MOLEC_ID`, `ISO_ID` | M and I of the `.par` lines (one value per file) | `5`, `2` | `99`, `1` (dummy) |
| `GLOBALID`, `AFGL` | HITRAN global id, AFGL code | `27`, `'36'` | undefined |
| `Q296` | Q(296 K) given by the database | `224.69` | undefined |
| `RECOMMND` | recommended dataset | undefined | `F` |
| `DSTMAX` | maximum temperature of the dataset [K] | undefined | |
| `NLINES` | number of lines | | |
| `TREF` | reference temperature of S [K] | `296.0` | `296.0` |
| `NUMIN`, `NUMAX` | wavenumber range [cm⁻¹] | | |
| `WLMIN`, `WLMAX` | wavelength range [µm] (= `wl_min`, `wl_max` of the `.json`/`.kv`) | | |
| `NUSORTED` | `T` if the lines are sorted by wavenumber | | |
| `PFTMIN`, `PFTMAX` | first/last temperature of the partition function [K] | | |

`FORMULA`: hydrogen as H/D/T without mass number, all other atoms with mass number
(`H216O`, `12CH3D`, `24MgH`, `14N16O+`). For HITRAN data it is HITRAN's own string, which
sometimes repeats an atom (`16O16O18O`); for other databases it is derived from the iso
slug. The database's own formula string stays in the `.json` (`formula`); the HITRAN-style
one is `formula_hitran`.

**HDU 1 `LINES`** (binary table, rows in the order of the `.par`): all `.par` fields
except M and I (they are the header keywords `MOLEC_ID`/`ISO_ID`), with the `.par` field
names. Every column is present for every source, also where ExoMol has no values
(PyExoCross writes default broadening values; they are stored as written).

| Column | Type | Unit |
| --- | --- | --- |
| `nu` | float64 | cm⁻¹ |
| `sw` | float64 | cm⁻¹/(molecule cm⁻²) |
| `a` | float64 | s⁻¹ |
| `gamma_air`, `gamma_self` | float32 | cm⁻¹/atm |
| `elower` | float64 | cm⁻¹ |
| `n_air` | float32 | |
| `delta_air` | float32 | cm⁻¹/atm |
| `global_upper_quanta`, `global_lower_quanta` | int32: row of `QN_GLOBAL` (1-based) | |
| `local_upper_quanta`, `local_lower_quanta` | int32: row of `QN_LOCAL` (1-based) | |
| `ierr` | 6 × uint8 (`6B`): uncertainty code 0–9 of ν, S, γ_air, γ_self, n_air, δ_air | |
| `iref` | 6 × uint8 (`6B`): reference index 0–99 of the same six parameters | |
| `line_mixing_flag` | 1-character string | |
| `gp`, `gpp` | float32 | |

- float64 where float32 is not enough: ExoMol intensities go down to ~1e-167 (below the
  float32 range), `nu` (F12.6) and `elower` (F10.4) need up to 11 significant digits.
  The other numeric fields have at most 5 significant digits in the `.par`.
- A blank numeric `.par` field is NaN (FITS null for floating point). A blank `ierr` digit
  or `iref` pair is 255 (`TNULL` of these columns).
- **Quanta as codes:** a line list has few distinct quantum-number strings (SiO/EBJT:
  258 028 lines, 96 global and 411 local strings), so each quanta column holds a code into
  a lookup table. Upper and lower state share the table, so the same state has the same
  code in both columns. Codes are numbered in order of first appearance (row by row, upper
  before lower), so the file does not depend on how the writer splits the `.par` into
  chunks. int32 for every file (int16 could overflow for very large lists).
- **ierr/iref as numbers:** both are six values, one per parameter, so they are vectors:
  `ierr[1]` is the ν uncertainty code, `iref[2]` the reference of S. Written back with
  I1/I2 (blank-padded, as HITRAN does: `10 8 5 5 1 8`), so HITRAN text is reproduced.
- 85 bytes per line, against 161 for the `.par`.

**HDU 2 `QN_GLOBAL`, HDU 3 `QN_LOCAL`** (binary tables): one column `quanta` (15-character
string, the `.par` field as written); row *i* is the string of code *i*. Keyword
`QNFIELDS` names the LINES columns that use the table.

**HDU 4 `PARTFUNC`** (binary table): columns `T` [K] and `Q`, both float64. Keywords
`PFSOURCE` (how Q was obtained), `PFTOOLV` (tool version), `TSTEP`, `NATTMIN`, `NATTMAX`
(native range of the source, undefined if unknown).

**HDU 5 `METADATA`** (binary table, one row): column `JSON` holds the full metadata, the
same content as the `.json` file (ASCII-escaped).

Readers find the HDUs by name (`EXTNAME`), not by position.

Every HDU has `CHECKSUM`/`DATASUM` (FITS checksum convention).

**Conversion is lossless in the values.** Reading the FITS file gives the same numbers as
reading the `.par` (float32 columns: the `.par` value rounded to float32, which prints back
to the same text) and the same text fields (quanta codes and ierr/iref vectors are
translated back by `read_fits`). Writing a `.par` back from the FITS file
(`fits_to_par`) uses the standard HITRAN field layout: HITRAN files come back
byte-identical, PyExoCross files differ in formatting only (e.g. PyExoCross writes
`gamma_air` as `0.070` where the standard F5.4 layout gives `.0700`).

**Large line lists.** The writer reads the `.par` in chunks and streams the rows into
the file, so memory use does not depend on the number of lines; the headers are written
last. The FITS file is about half the size of the `.par` (SiO/EBJT: 41.5 MB -> 22.0 MB).
Of the 85 bytes per line, 40 are the values the target codes use (ν, S, A, E″, g′, g″);
ExoMol files also carry the constant default broadening in every row. Compression would
reduce this further (gzip of the `.par`: ~6×) if size matters (CFITSIO reads `.fits.gz` directly but decompresses it in memory; tiled table
compression with `fpack -table` avoids that but astropy cannot write it). The `.par` is
still written once as an intermediate file, so the peak disk use does not go down.

### Metadata

Each converted species gets a metadata file next to the data (`<name>.json`) with:

- database, dataset/line-list name, database version
- download date and source URLs
- species identifiers (see [Species identification](#species-identification))
- molar mass, natural abundance, g_i
- abundance-scaling flag (whether S includes the natural abundance)
- partition function: source, temperature grid, native T_min/T_max
- conversion settings: wavenumber range, intensity cutoff, Q source
- tool versions (this tool, HAPI, PyExoCross)
- for HITRAN: the edition (e.g. HITRAN2024), used by the update check together with the
  download date
- output format and the list of files written (`output_format`, `files`)
- references (BibTeX and/or DOIs) for the database and the specific line list

The update check relies on this metadata (see [Updates](#updates)).

## Fortran reader

- A standalone Fortran module (no Python needed at runtime) that reads a `.par` + `.pf`
  pair into a derived type, e.g.:
  - species info: name, mass, abundance, g_i
  - line arrays: **every field of the line list**; the user of the reader decides what
    to use (ProDiMo, for example, uses only ν, A, E″, g′, g″ and the four quanta strings)
    - numbers: molecule/isotopologue id, ν, S, A, E″, g′, g″, broadening parameters
      (with "missing" flags)
    - quanta: `global_upper_quanta`, `global_lower_quanta`, `local_upper_quanta`,
      `local_lower_quanta` as the raw 15-character `.par` fields (blanks kept)
    - `ierr(6, n)`, `iref(6, n)`: integer codes for ν, S, γ_air, γ_self, n_air, δ_air;
      a blank field gives -1
    - `line_mixing_flag(n)`: one character
  - partition function: T and Q(T) arrays, with an interpolation routine
- Layout: one array per field ("structure of arrays"), not an array of a per-line type.
  Same memory (216 bytes per line either way), but loops over all lines that use a few
  fields are 1.5–7 times faster (measured with gfortran -O3: only the used fields go
  through the cache, and the loops vectorize); CFITSIO reads a column straight into its
  array; ProDiMo also stores one array per field. For per-line work the module has
  helpers: `ald_get_line` (one line as type `ald_line`), `ald_select_lines` (filter by
  mask, reorder or pick by index, all fields kept in step) and `ald_sort_index`.
- Empty broadening fields: with a fixed-format read (e.g. `F5.4`), Fortran silently turns
  a blank field into `0.0`, which cannot be told apart from a real zero (δ_air = 0 and
  n_air = 0 are legitimate values). The reader therefore reads each line into a
  `character(len=160)` buffer, checks `len_trim(buf(a:b)) == 0` for each broadening field,
  sets the "missing" flag, and only then converts the field with an internal read.
- Parsing JSON in Fortran is awkward. As an option, the tool also writes the values
  Fortran needs (mass, abundance, g_i, abundance-scaling flag) as a key = value file.
- **FITS:** a separate module `astrolinedata_reader_fits.f90` (`ald_read_fits`) reads the
  FITS file with CFITSIO into the same derived type: header keywords into the species
  fields, LINES and PARTFUNC into the arrays, NaN in a broadening column into the
  "missing" flag, TNULL (255) in ierr/iref into -1. The quanta codes are decoded through
  QN_GLOBAL/QN_LOCAL, so the user gets the same strings as from the `.par` file (checked
  field by field on HITRAN CO and H₂O and ExoMol MgH and SiO). It is separate so codes without CFITSIO can still use the text reader.
  ProDiMo already links CFITSIO.
- Distribution: the module is part of the Python package and can be copied into the
  ProDiMo source tree (or other codes). Optionally the tool writes the module to a
  directory on request. Compiler compatibility follows ProDiMo (Fortran 2008, gfortran and
  ifort/ifx).
- Tests: read the example files written by the Python writers and compare a few values,
  so the Python writer and the Fortran reader stay in sync.
- If the common format changes (e.g. HDF5), the reader has to change with it. Keep the
  derived type independent of the file format, so only the reading routines change
  (done for FITS).

## Species identification

- HITRAN identifies isotopologues by molecule and isotopologue number (`1`/`2`) and AFGL
  code (`181`). ExoMol uses names with mass numbers (`1H2-18O`) plus a dataset name
  (`POKAZATEL`).
- The shared identifier is the ExoMol-style isotopologue name (`1H2-18O`). HITRAN formulas
  (`H218O`, `(12C)(16O)2`) are converted to it.
- Output file naming: `<database>/<molecule>/<isotopologue>__<dataset>.{par,pf,json}`, e.g.
  `exomol/SiO/28Si-16O__EBJT.par` and `hitran/H2O/1H2-16O__HITRAN2024.par`.
  Configurable naming is a possible later addition (low priority).
- **Database guess.** If no database is given, it follows from how the species is given:
  a dataset name selects ExoMol (HITRAN for `HITRAN2024`); an iso slug (`28Si-16O`)
  selects ExoMol, with HITRAN as fallback if ExoMol does not have it; a number (HITRAN
  local id or AFGL code) or a HITRAN formula selects HITRAN; a molecule alone selects
  HITRAN if it has the molecule, otherwise ExoMol. The choice is reported.
- **Dataset choice (ExoMol).** Default: the recommended dataset (exomol.all, or the ExoMol
  API `exomol.com/api/?molecule=<M>&datatype=linelist` for isotopologues not in
  exomol.all, the API PyExoCross uses). Without a recommended dataset: the only available
  one; with several, stop and list them with their descriptions so the user can choose.
  Explicit dataset names are checked against the API.

## Directories

- **Raw cache:** one directory per database, e.g. `<cache>/hitran/`, `<cache>/exomol/`.
  Disposable: clearing it never touches the converted data.
- **Output (library):** the converted common-format files and their metadata. Not deleted
  when the cache is cleared.
- Both locations are set in the config file.

## Selection and filtering

There is always one file per isotopologue and selection. Large ExoMol datasets need a
selection: CH3/AYYJ has 2.06e9 transitions in 10 files (18 GB download, ~330 GB as
`.par`), far beyond what can be converted or read on a normal machine.

- **Size limit (implemented).** Before an ExoMol download the number of transitions is
  read from the remote `.def.json`. Above `[exomol] max_transitions` (default 1e6) the
  download stops with the size; `--allow-large` downloads anyway. With a wavenumber range
  on a segmented dataset, the share of the range is estimated from the file sizes (HEAD
  requests).
- **Wavenumber range (implemented)**, `--numin/--numax` (`download(numin=, numax=)`):
  - ExoMol, through PyExoCross: only the transition files (wavenumber segments
    `<name>__<lo>-<hi>.trans.bz2`) that overlap the range are downloaded, and the
    conversion keeps `numin <= nu <= numax` (`conversion_min_freq/max_freq`).
    PyExoCross's download keeps only segments lying *fully inside* its `wn_range`, its
    conversion reads all *overlapping* ones, so the download gets the outer limits of
    the overlapping segments (from the ExoMol API file list).
  - HITRAN: the whole line list is downloaded and cached (at most some 10 MB), the
    records in the range are copied unchanged.
  - The output files get the range in their name (`12C-1H3__AYYJ__0-2000.par`,
    `__1000-inf` for an open upper limit), so a selection never overwrites the full
    list; the metadata records `nu_range`.
  - The raw cache is complete for a range if its segments cover the range (up to the
    dataset's `max_wavenumber`) without a gap; for the full dataset all
    `number_of_transition_files` must be there.
- **Intensity cutoff (implemented)**, `--smin` (`download(smin=)`): only lines with
  S(296 K) >= smin [cm⁻¹/(molecule cm⁻²)] are written, S as in the line list (HITRAN:
  with the natural abundance; ExoMol: per molecule of the isotopologue).
  - ExoMol, through PyExoCross (`conversion_threshold`): it computes S at 296 K with
    the dataset's own Q(296 K) and drops the weaker lines chunk by chunk. The output is
    small, but download, time and memory stay about the same (reading the states and
    transitions dominates: CH3/AYYJ 0-200 cm⁻¹ took 16 min and 9 GB peak with and
    without cutoff). It does not make large ranges feasible on a small machine.
  - HITRAN: the records with `sw >= smin` are copied unchanged (`filter_par`).
  - File names get `__Smin<smin>` (`12C-1H3__AYYJ__0-2000__Smin1e-29.par`); the metadata
    records `smin`.
  - Caveat: the cutoff is at 296 K. Lines from high lower-state energies are weak at
    296 K but strong in hot gas (CH3, 0-200 cm⁻¹: at 1500 K ~100 000 ExoMol lines are
    needed for 99% of the intensity, but only ~1400 have S(296 K) >= 1e-28). A cutoff
    at a chosen temperature would be our own code (not implemented).
  - With HITRAN's lowest S as cutoff the ExoMol list is close to HITRAN's. HITRAN sets
    its cutoff per molecule or band (CH3: 1e-28 before abundance scaling, see
    `docs/sources.md`); the light diatomics have none (CH3/AYYJ
    0-200 cm⁻¹ with smin = 9.884e-29: 1420 ExoMol vs 1140 HITRAN lines, total S within
    10%, see the network test).
- Not implemented yet:
  - intensity cutoff at a chosen temperature (see above).
  - temperature range/grid for partition functions beyond the config grid.

## Updates

- Every download is recorded in the metadata (database version, date, URLs).
- How each backend detects changes:
  - **ExoMol:** version in the `.def.json` files and the master list `exomol.all`.
  - **HITRAN:** there is no version number per molecule, and data is never re-downloaded
    just to check for changes. Instead:
    - compare the HITRAN edition recorded in the metadata with the current one
    - parse the "Database Updates" panel on the HITRAN home page (<https://hitran.org/>).
      Each entry is a `<div class="news-section">` with an `<h4>` heading
      "Mon YYYY | title" and a `news-content` description. Report every entry dated
      after the download date stored in the metadata.
    - Molecules are named in free text ("water vapor", "O₂", "atomic
      oxygen"), so matching entries to local species is best effort: match formulas and
      common names, but always show all new entries. This is informational, not fully
      reliable.
    - The parser depends on the page layout. If it finds no entries, warn instead of
      reporting "no updates".
- The update report lists species where the remote version is newer than the local one.

## References

- Every output must record what to cite: the database paper(s), the specific line-list
  papers, and the tools used (e.g. HAPI, TIPS, PyExoCross).
- The tool can export all references for a set of species as one BibTeX file.

## Technical things

- Name: **`astrolinedata`**, used for the PyPI package, the import name
  (`import astrolinedata`) and the CLI command (`astrolinedata download …`).
- Installable Python package (e.g. via pip).
- Development environment with pixi (`[tool.pixi.*]` in `pyproject.toml`, `pixi.lock`);
  build backend hatchling. (Until 2026-12-02: poetry in the `LINEDATA` conda env.)
- Database-specific dependencies are optional extras, e.g.
  `pip install astrolinedata[exomol]` for PyExoCross and `astrolinedata[fits]` for astropy
  (FITS output), so the core installs with few dependencies.
- Python 3.12 only for now (`>=3.12,<3.13`), because PyExoCross is restricted to 3.12.
- A config file (e.g. TOML in the user's config directory, overridable per project or via
  environment variables) for:
  - cache and output directories
  - HITRAN API key (or the `HITRAN_API_KEY` environment variable)
  - default temperature grid, Q source for HITRAN and output format (`[output] format`)
- Logging with adjustable verbosity. Third-party output (HAPI banner, PyExoCross prints)
  is suppressed by default.
- Version control: put the project under git. Raw caches and converted data stay out of
  the repository.
- License: MIT.

## Testing

- Unit tests for the format writers: every `.par` line is exactly 160 characters, and
  `.pf` files can be read back.
- Small end-to-end tests with small species (HITRAN `CO`, ExoMol `SiO`/EBJT or
  `MgH`/XAB), marked so they can be skipped when offline.
- Consistency check: the same isotopologue from HITRAN and ExoMol gives comparable Q(T)
  and line intensities within a wavenumber window. The comparison must account for the
  different g_i conventions and for the abundance scaling of HITRAN intensities (both
  recorded in the metadata).
- Fortran reader tests (see [Fortran reader](#fortran-reader)); the FITS reader test
  needs CFITSIO and is skipped without it.
- FITS: values identical to the `.par` (also for the real MgH conversion by PyExoCross),
  the same keywords and columns for HITRAN and ExoMol, checksums verified by astropy,
  chunked writing gives the same file.

## Future work

- Add more databases LEIDEN, EMAA
- Expose certain functionality in a mcp-sever. So a user can build more easily on what is available. 
