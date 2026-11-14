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
- Convert the data to a common format (see [Common format](#common-format)).
- The common format may change in the future (e.g. FITS or HDF5). Keep the writers
  separate from the backends, so a new output format only needs a new writer.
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
(intensities, abundance handling, partition functions, broadening defaults, quantum-number
fields) is what we use for now. Our code only wraps it: it calls PyExoCross, moves and
renames the output, adds the line-count header to the `.pf` and writes the metadata. It
does not reimplement or correct the conversion.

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
  - Quantum-number fields: whatever PyExoCross writes for ExoMol; HITRAN values unchanged.

### Partition functions

- `.pf` text file: the first line holds the number of data lines, then two columns, `T [K]`
  and `Q(T)` (ProDiMo format).
- The `.pf` and the `.par` of one isotopologue must be consistent: Q(T) uses the same
  nuclear-spin convention (g_i) as the statistical weights g′/g″ in the `.par`. This is
  guaranteed by always taking both from the same source; never combine a `.par` from
  one database with a `.pf` from another. Both files have the same name except for the
  extension. g_i is recorded in the metadata.
- **Temperature grid:**
  - ExoMol: 5–10000 K in 5 K steps, computed by PyExoCross.
  - HITRAN: the same grid, computed with HAPI. HAPI (TIPS_2025) does not extrapolate: it
    covers 1 K to an isotopologue-specific T_max (e.g. 5000 K for H2O, 9000 K for CO,
    6000 K for HF) and raises an error above. The grid therefore stops at T_max. The
    native limits (T_min, T_max) are always recorded in the metadata.
- **Source of Q for HITRAN** (option): HAPI `partitionSum()` (TIPS_2025, **default**) or
  the HITRAN `q<N>.txt` files. Both are TIPS_2025, so they are consistent with the HITRAN
  intensities. The choice is recorded in the metadata.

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
- references (BibTeX and/or DOIs) for the database and the specific line list

The update check relies on this metadata (see [Updates](#updates)).

## Fortran reader

- A standalone Fortran module (no Python needed at runtime) that reads a `.par` + `.pf`
  pair into a derived type, e.g.:
  - species info: name, mass, abundance, g_i
  - line arrays: ν, S, A, E″, g′, g″, broadening parameters (with "missing" flags)
  - partition function: T and Q(T) arrays, with an interpolation routine
- Empty broadening fields: with a fixed-format read (e.g. `F5.4`), Fortran silently turns
  a blank field into `0.0`, which cannot be told apart from a real zero (δ_air = 0 and
  n_air = 0 are legitimate values). The reader therefore reads each line into a
  `character(len=160)` buffer, checks `len_trim(buf(a:b)) == 0` for each broadening field,
  sets the "missing" flag, and only then converts the field with an internal read.
- Parsing JSON in Fortran is awkward. As an option, the tool also writes the values
  Fortran needs (mass, abundance, g_i, abundance-scaling flag) as a key = value file.
- Distribution: the module is part of the Python package and can be copied into the
  ProDiMo source tree (or other codes). Optionally the tool writes the module to a
  directory on request. Compiler compatibility follows ProDiMo (Fortran 2008, gfortran and
  ifort/ifx).
- Tests: read the example files written by the Python writers and compare a few values,
  so the Python writer and the Fortran reader stay in sync.
- If the common format changes (e.g. HDF5), the reader has to change with it. Keep the
  derived type independent of the file format, so only the reading routines change.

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

There is always one file per isotopologue. Not a priority now (**do not implement yet**):

- wavenumber range (ν_min, ν_max)
- intensity cutoff at a reference temperature
- temperature range/grid for partition functions

Large line lists (e.g. ExoMol H2O/POKAZATEL) will need these later.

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
- Managed with poetry. Development happens in the `LINEDATA` conda env, so poetry must use
  that env (`poetry config virtualenvs.create false`).
- Database-specific dependencies are optional extras, e.g.
  `pip install astrolinedata[exomol]` for PyExoCross, so the core installs with few
  dependencies.
- Python 3.12 only for now (`>=3.12,<3.13`), because PyExoCross is restricted to 3.12.
- A config file (e.g. TOML in the user's config directory, overridable per project or via
  environment variables) for:
  - cache and output directories
  - HITRAN API key (or the `HITRAN_API_KEY` environment variable)
  - default temperature grid, Q source for HITRAN and output format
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
- Fortran reader tests (see [Fortran reader](#fortran-reader)).

