# Sources: formats and conventions

The facts from the database papers and manuals that the code relies on, with the
place where they are stated. Local copies of the papers are in `refs/` (not in git; text
versions for searching in `refs/text/`). Page numbers are those of the local PDFs.

## HITRAN

### Rothman et al. 2005: the 160-character format

L. S. Rothman et al., "The HITRAN 2004 molecular spectroscopic database", JQSRT 96
(2005) 139–204, doi:[10.1016/j.jqsrt.2004.10.008](https://doi.org/10.1016/j.jqsrt.2004.10.008).
Local: `refs/hitran_rothman_2005.pdf` (PDF page n = journal page 138 + n).
Used for: the `.par` record (`formats/par.py` `PAR_FIELDS`, Fortran readers,
`docs/output.rst`).

Table 1 (p. 142), columns 1-based:

| field | format | columns | field | format | columns |
|---|---|---|---|---|---|
| M (molecule) | I2 | 1–2 | V′ (global upper quanta) | A15 | 68–82 |
| I (isotopologue) | I1 | 3 | V″ (global lower quanta) | A15 | 83–97 |
| ν | F12.6 | 4–15 | Q′ (local upper quanta) | A15 | 98–112 |
| S | E10.3 | 16–25 | Q″ (local lower quanta) | A15 | 113–127 |
| A | E10.3 | 26–35 | Ierr | 6I1 | 128–133 |
| γ_air | F5.4 | 36–40 | Iref | 6I2 | 134–145 |
| γ_self | F5.4 in the table, **F5.3 in practice** | 41–45 | flag | A1 | 146 |
| E″ | F10.4 | 46–55 | g′ | F7.1 | 147–153 |
| n_air | F4.2 | 56–59 | g″ | F7.1 | 154–160 |
| δ_air | F8.6 | 60–67 | | | |

- Our `PAR_FIELDS` and the Fortran readers match the table. γ_self is written as F5.3
  by HITRANonline and HAPI (`"%5.3f"`), as in our code.
- Table 2 (p. 143) gives the meaning of the fields:
  - ν: vacuum wavenumber.
  - Ierr and Iref: 6 codes each, for ν, S, γ_air, γ_self, n_air and δ_air in this order.
  - flag `*`: line-mixing data available separately.
- Table 5 (p. 147) defines the uncertainty codes.
  - ν and δ_air, absolute: code 0 means ≥ 1 cm⁻¹ or unreported, codes 1–6 cover 0.1–1
    down to < 1e-5 cm⁻¹.
  - S, γ and n, relative: code 3 is ≥ 20 %, codes 4–8 run down to < 1 %; HITRAN2024
    adds 9 (see below).
  - ExoMol `.par` files carry PyExoCross's own mapping of the state uncertainty (position
    codes up to 9, e.g. `900000`), not HITRAN codes.
- Section 3 (p. 147): the number of lines is limited by an intensity cutoff chosen for the
  sensitivity over terrestrial path lengths.
- The isotopologue digit for local ids ≥ 10 (`0`, `A`, `B`; our `iso_code`) is HITRAN
  practice, not covered by Table 1.

### HITRAN quanta notation (HITRAN2024 supplement, v.2024.1)

"Description of upper-state and lower-state quanta", supplement to Gordon et al. 2026.
Local: `refs/HITRAN_QN_formats.pdf`; online https://hitran.org/quanta/ (maintained for
future editions). It supersedes Tables 3 and 4 of Rothman et al. 2005.
Used for: interpreting the four 15-character quanta fields.

- Global fields hold vibrational/electronic quanta, local fields rotational and finer
  structure.
- Blank fields mean unassigned or unknown; −2 is a missing vibrational assignment (p. 1–3).
- J excludes nuclear spin; F includes it (A5).
- Global classes (Table S1, p. 4):
  - 1a, closed-shell diatomics (CO, HF, HCl, N₂, CS, …): `13X v(I2)`.
  - 1b, O₂, NO, OH, ClO, SO: `6X X(A2) Ω(A3) 2X v(I2)`.
  - 2a, CO₂: `6X v1 v2 l2 v3 (I2) r(I1)`.
  - 2b, N₂O, OCS, HCN: `7X v1 v2 l2 v3 (I2)`.
  - 3, non-linear triatomics (H₂O, O₃, SO₂, H₂S, …): `9X v1 v2 v3 (I2)`.
  - 4a, PH₃: `5X v1..v4 (I2) S(A2)`.
  - 4b, NH₃: special layout.
  - 7a, **SO₃ and CH₃**: `v1 v2 v3 l3 v4 l4 (I2 each) Γvib(A3)`.
  - 8, CH₄: `3X v1..v4 (I2) n(A2) C(A2)`.
  - 9, free text: CH₃Cl, HNO₃, C₂H₄, CH₃OH, ….
- Local groups (Table S2, p. 5):
  - Asymmetric rotors (group 1): `J Ka Kc (I3) F(A5) Sym(A1)`.
  - Closed-shell diatomics and linear molecules (group 2a):
    - upper field `m(A1) 9X F′(A5)`;
    - lower field `5X Br(A1) J″(I3) Sym″(A1) F″(A5)`.
    - **The upper field has no J′**: it follows from the branch Br (O/P/Q/R/S) and J″.
  - **SO₃ and CH₃ (group 5a)**: `J K (I3) 2X Γrot(A3) Γtot(A3) 1X`, in both fields.
  - ²Π diatomics (NO, ClO, OH; group 7): branch and J″ (F5.1) in the lower field only.
- ExoMol `.par` files from PyExoCross do not follow these layouts. Their quanta are the
  ones chosen by `select_quanta` and recorded in the metadata (`line_list.quanta`).

### HITRANonline: definitions and units

https://hitran.org/docs/definitions-and-units/ (read 2026-11-15).
Used for: units, the intensity definition, temperature scaling, g.

- Units are cgs; c₂ = hc/k = 1.4387769 cm K.
- The intensity at T_ref = 296 K is per molecule [cm⁻¹/(molecule cm⁻²)] and **includes the
  natural terrestrial abundance I_a**:
  S = I_a · A/(8πcν²) · g′ e^(−c₂E″/T) (1 − e^(−c₂ν/T)) / Q(T).
- The temperature conversion is
  S(T) = S(T_ref) · Q(T_ref)/Q(T) · e^(−c₂E″/T)/e^(−c₂E″/T_ref) · (1 − e^(−c₂ν/T))/(1 − e^(−c₂ν/T_ref)).
  The page warns that far above 296 K hot bands may be missing.
- E″ is measured from the lowest level of the isotopologue. HITRAN2012 and older used
  **E″ = −1 for an unknown lower-state energy** (the S at 296 K is still valid).
- g′ and g″ include electronic, vibrational, rotational and nuclear statistics (Šimečková
  et al. 2006). This is the same convention as ExoMol (full nuclear-spin degeneracy).
- Pressure broadening: γ(p,T) = (T_ref/T)^n_air [γ_air (p − p_self) + γ_self p_self], with
  γ given as HWHM in cm⁻¹/atm at 296 K. The line shift is ν* = ν + δ p.
- In the Doppler width formula the molar mass M is in g/mol. That is the unit of our
  `MASS` FITS keyword.

### Gordon et al. 2026: HITRAN2024

I. E. Gordon et al., "The HITRAN2024 molecular spectroscopic database", JQSRT 353 (2026)
109807, doi:[10.1016/j.jqsrt.2026.109807](https://doi.org/10.1016/j.jqsrt.2026.109807).
Local: `refs/hitran_Gordon_2026.pdf`.
Used for: the edition (`EDITION = "HITRAN2024"`), abundances, cutoffs, TIPS, CH₃.

- HITRAN2024 replaces HITRAN2020. New molecules: H₃⁺, CH₃ (molecule 57), S₂, COFCl,
  HONO, ClNO₂ (p. 1).
- Intensities are scaled with the isotopologue abundance (Sect. 2, p. 4; Table 1).
  - Table 1 (p. 5–8) lists abundance, range and number of lines per isotopologue.
  - CH₃: abundance 0.9884, 3–8000 cm⁻¹, 342 893 lines.
- Table 2 (p. 8) has the uncertainty codes, with new relative codes 8 (0.1–1 %) and
  9 (< 0.1 %). There are no uncertainty codes for A, E″ or the quanta (p. 4).
- **Intensity cutoffs at 296 K are set per molecule, band or source**:
  - CO₂ in the NIR: 1e-30 (p. 10)
  - O₃: 5e-29 or 1e-28 (p. 13)
  - N₂O and OCS: 1e-28 (p. 14, 25)
  - H₂CO: 1e-26 for part of the list (p. 27)
  - CS₂: 1e-28 after the abundance scaling (p. 37)
  - H₃⁺: 1e-30 (p. 38)
  - CH₃: 1e-28 (p. 39)
  - Light diatomics have no effective cutoff in the files (S down to 1e-40 … 1e-99).
- **CH₃** (Sect. 2.57, p. 38–39):
  - The list is an independent calculation, **not ExoMol AYYJ**:
    - Egorov et al. ab initio PES and a new dipole moment surface (Rey et al.);
    - an effective Hamiltonian for the strong lines up to ~6300 cm⁻¹, plus variational
      hot bands and lines up to 8000 cm⁻¹;
    - refined to measured ν₂, 2ν₂−ν₂ and 3ν₂−2ν₂ data only.
  - J ≤ 24, with J ≡ N (no spin-rotation structure).
  - The lowest S in the file is 9.884e-29, i.e. the 1e-28 cutoff times the abundance
    0.9884.
  - The paper gives **Q(296 K) = 715.96**, but TIPS (iso-meta, q file, HAPI) has 668.67.
    ExoMol AYYJ is close to the paper's value (Q(295 K) = 712). A Q difference between
    HITRAN and ExoMol is therefore a convention difference, not a sign of missing states.
- **TIPS** (Sect. 7.3, p. 50): the paper calls it "TIPS2024". HAPI and our code call the
  same dataset TIPS_2025 (Gamache et al. 2025, JQSRT 345, 109568; Zenodo 17191976).
  - Coverage: 196 isotopologues; T from 1 K in 1 K steps up to a per-isotopologue Tmax.
  - Linear interpolation is accurate to < 0.001 %.
- **HITRANonline** (Sect. 7.1–7.2, p. 47–50):
  - API requests are now limited per day. Whether `/lbl/api` counts is not stated.
  - Supplemental data needs a login. The q files (`/data/Q/q<id>.txt`) were still open
    on 2026-11-15.
  - There is a REST API v2 (`/api/v2/<api_key>/...`, JSON) and HAPI2.

### HAPI user guide

R. V. Kochanov, *HITRAN Application Programming Interface (HAPI) User Guide*, v4.3 (2019).
Citation: Kochanov et al., JQSRT 177 (2016) 15–30, doi:10.1016/j.jqsrt.2016.03.005.
Local: `refs/hapi_manual.pdf`.
Used for: `partitionSum`. The line lists come from `/lbl/api` directly, not via HAPI `fetch`.

- `fetch`/`fetch_by_ids` write `<table>.data` (160 characters) and `<table>.header`
  (Sect. 3.1, p. 5–8). `describeTable` gives the field formats; γ_self is `%5.3f` (p. 7).
- `partitionSum(M, I, T, step=None)` (Sect. 4.2, p. 19–20) does not extrapolate beyond
  the TIPS range.
  - The manual still says TIPS-2011.
  - The installed HAPI 1.3.0.0 has `version=2025` as default, with tables
    `TIPS_2017/2021/2025_ISOT_HASH`.
  - Our code relies on the default and reads `TIPS_2025_ISOT_HASH`.
- `abundance(M, I)`, `molecularMass(M, I)` and `ISO_ID` give the isotopologue data
  (Sect. 3.8, p. 16).

## ExoMol

### Tennyson et al. 2016: data structure

J. Tennyson et al., "The ExoMol database: molecular line lists for exoplanet and other
hot atmospheres", J. Mol. Spectrosc. 327 (2016) 73–94,
doi:[10.1016/j.jms.2016.05.002](https://doi.org/10.1016/j.jms.2016.05.002).
Local: `refs/exomol_Tennyson_2016.pdf` (arXiv version; preprint pages).
Used for: file names, `.states`/`.trans`/`.pf`/`.broad`, the g and Q conventions.

- Files are named `<iso_slug>__<dataset>.<ext>`.
  - Large `.trans` files are split into segments `<iso_slug>__<dataset>__<lo>-<hi>.trans`
    with 5-digit limits in cm⁻¹ (`00000-00500`) (§5.1, p. 24–25).
  - Ions get `_p`/`_m` (p. 23).
- URLs have the form `www.exomol.com/db/<molecule>/<iso_slug>/<dataset>/<file>` (§7).
- `exomol.all` (Table 5, p. 26) has one value per line with a `# comment`.
  - Our parser keys on the comments.
  - The example in Table 6 swaps the iso-slug and IsoFormula values, and the live file has
    extra header lines. Neither matters for a comment-based parser.
- `.states` (Table 10, p. 39): `i E gtot J [...] QN...`.
  - E is in cm⁻¹ from the lowest level; J is I7 or F7.1.
  - The column order is given by the `.def`.
- `.trans` (Table 12, p. 41): `i_upper i_lower A [ν]`, with A in s⁻¹; files are bz2-compressed.
- **g convention**: gtot = (2J+1)·g_ns with the full nuclear-spin degeneracy, the same as
  HITRAN (§5.4, p. 37). Q(T) uses the same convention (§5.10).
  - Other conventions (Irwin; Barklem & Collet) normalise the nuclear spin away.
  - g and Q must come from the same source.
- `.pf` (Table 23, p. 50): `T Q(T)` in 1 K steps up to the dataset's Tmax.
- Broadening (§5.6, Eq. 1): γ(T,P) = γ_ref (296/T)^n P/P_ref, with γ_ref in cm⁻¹/bar
  (the 2024 paper says atm, see below). Without a `.broad` file the `.def` defaults apply.

### Tennyson et al. 2024: the 2024 release

J. Tennyson et al., "The 2024 release of the ExoMol database: molecular line lists for
exoplanet and other hot atmospheres", JQSRT 326 (2024) 109083,
doi:[10.1016/j.jqsrt.2024.109083](https://doi.org/10.1016/j.jqsrt.2024.109083).
Local: `refs/exomol_Tennyson_2024.pdf` (arXiv version).
Used for: the current `.states` layout, the `.def.json` keys, versions, partition functions.

- The recommended line lists are in Table 1 (ExoMol's own, p. 4) and Table 2 (imported,
  p. 14).
  - CH₃/AYYJ: ab initio, Tmax 1500 K, 2 058 655 166 transitions.
  - **CO, HCl, HF and HBr come from HITRAN** (§2.6, p. 15), so comparing them with
    HITRAN compares HITRAN with itself.
- `.states` (Table 6, p. 18): `i E gtot J unc τ [g_Landé] [QN...] [Abbr] [E_calc]`.
  - The uncertainty and lifetime columns are mandatory for recommended ExoMol lists;
    older and imported lists often lack them.
  - The line uncertainty is sqrt(ΔE′² + ΔE″²) (Eq. 1).
- In `.trans` the wavenumber column is optional. It should be recomputed from the state
  energies (p. 17); PyExoCross does that.
- Versions (§3.2, p. 18):
  - The current files have no date in the name; old versions get `__YYYYMMDD` or `_v2`.
  - New energies give a new version of the dataset, a new `.trans` gives a new dataset
    name.
- `.def.json` keys (Table 10, p. 21; Listing 2, p. 54–56):
  - `isotopologue{iso_slug, iso_formula, mass_in_Da, ...}`
  - `dataset{name, version, doi, max_temperature, states{number_of_states, max_energy,
    states_file_fields[...]}, transitions{number_of_transitions,
    number_of_transition_files, max_wavenumber}}`
  - `partition_function{max_partition_function_temperature, partition_function_step_size}`
  - `broad{...}`
  - Quantum-number fields are named `case:label` (see the quantum cases below).
- **Partition functions** (§2.8, p. 16): ExoMol recommends the `.pf` file of the dataset.
  It can be more reliable than a direct sum over the states file (which may be
  truncated).
- Broadening (§4, Eq. 6, p. 23): T_ref = 296 K, P_ref = 1 atm. This contradicts the
  2016 paper (1 bar).
  - The `.broad` files of the main isotopologue are used for all isotopologues.
  - Machine-learned γ_air values with n = 0.5 exist for all molecules.
- Transition files that are neither segments nor old versions, such as
  `12C-16O__Li2015__E2.trans.bz2` (quadrupole lines), are not defined in the papers. Our
  code and PyExoCross ignore them.

### ExoMol quantum cases (web page)

"Quantum Case Documentation", https://www.exomol.com/data/quantum-cases/ (retrieved
2026-11-16).
Local: `refs/exomol_quantum_cases.html`; Markdown copy `refs/text/exomol_quantum_cases.txt`.
Used for: the meaning of the quantum-number labels in `.states` files and `.def.json`
(`states_file_fields`), e.g. when choosing quanta or defining bands.

Every dataset has a **quantum case label** (VAMDC conventions) that fixes its standard
set of quantum numbers: five geometry families × closed/open shell. The page says the
label is listed in the `.def` file; in the `.def.json` files we have (SiO/EBJT) there is
no separate key, the label is only the prefix of the field names (`dcs:v`).

| Label | Molecules | Quantum numbers |
|---|---|---|
| `dcs` | diatomic closed-shell (H₂, MgO, NaCl) | J, +/-, e/f, v |
| `dos` | diatomic open-shell (AlH, C₂, CO) | J, +/-, e/f, ElecState, v, Lambda, Sigma, Omega, N, Fi |
| `lpcs` | linear polyatomic closed-shell (CO₂, HCN, C₂H₂) | J, +/-, e/f, Gvib, v_i, l_i, L, invpar |
| `lpos` | linear polyatomic open-shell (CaOH) | J, +/-, e/f, ElecState, v_i, L, N, Lambda, Fi, invpar |
| `stcs` | symmetric top closed-shell (NH₃, CH₃Cl, CH₃) | J, +/-, e/f, Grve, Gvib, v_i, l_i, L, Grot, K, invpar |
| `asymcs` | asymmetric top closed-shell (H₂O, H₂CO, C₂H₄) | J, +/-, e/f, Grve, Gvib, v_i, Grot, Ka, Kc, invpar |
| `sphcs` | spherical top closed-shell (CH₄, SiH₄) | J, +/-, e/f, Grve, Gvib, v_i, l_i, m_i, Grot |

- `stos`, `asymos` and `sphos` are defined but not in use.
- "Closed-shell" means the list has only the singlet ground state. A closed-shell
  dataset may still carry trivial open-shell columns (Lambda = 0, Sigma = 0).
- The sets are not definitive: equivalent labels may be used instead, e.g. K and
  `rotpar` instead of Ka/Kc for asymmetric tops. Datasets can also have extra,
  molecule-specific labels; the dataset paper is the final reference.
- A column name can carry a **label type** prefix, `Type:label`: `Herzberg`, `AFGL`
  (HITRAN notation), `TROVE`, `DVR3D` (symmetries only), `Polyad`, `hunda`/`hundb`
  (Hund's case (a)/(b) for `dos`), e.g. `hunda:Omega`, `TROVE:Gvib`. The `.def.json`
  of SiO/EBJT uses the case label instead (`dcs:v`). Our code uses the part after the
  last `:` as the label.
- In hyperfine-resolved datasets (`hyperfine_resolved_dataset` in the `.def`) F is the
  rigorous quantum number and J only approximate.
- The page ends with a table that defines every label (J, +/-, e/f, Grve, v, v_i, l_i, L,
  m_i, Gvib, K, Ka, Kc, N, Fi, ElecState, Lambda, Sigma, Omega, Grot, invpar, rotpar).

### PyExoCross

J. Zhang, J. Tennyson, S. N. Yurchenko, "PyExoCross: a Python program for generating
spectra and cross-sections from molecular line lists", RAS Techniques and Instruments 3
(2024) 257–287, doi:[10.1093/rasti/rzae016](https://doi.org/10.1093/rasti/rzae016).
Manual: https://pyexocross.readthedocs.io/en/latest/ (no local copy).
Used for: the ExoMol download and the ExoMol → HITRAN conversion, and Q(T).

- **Conversion** (manual "conversion"):
  - It writes HITRAN2004 160-character records with the quanta chosen by
    `GlobalQNLabel`/`LocalQNLabel`, each field 15 characters.
  - Range and filters: `conversion_min_freq/max_freq`, `conversion_unc` (maximum
    uncertainty) and `conversion_threshold` (minimum S).
- **Intensity** (manual "stickspectra", and the code):
  S = g′ A e^(−c₂E″/T)(1 − e^(−c₂ν/T)) / (8πcν² Q(T)), evaluated at T = 296 K.
  - Q(296 K) is taken from the dataset's `.pf` file.
  - The abundance is 1 through the Python API, so the S values are not abundance-scaled.
  - ν = E′ − E″ is computed from the states; lines with ν < 0 are dropped.
  - The threshold is applied per chunk after the conversion.
- **Known errors in PyExoCross 1.1.22** (ExoMol → HITRAN):
  - Rows shift when transitions with ν < 0 are dropped: `linelist_ExoMol2HITRAN` returns
    ν as a pandas Series that keeps the row labels, the other columns as arrays, and
    `pd.concat(axis='columns')` joins them by label. After a dropped transition, `Ierr`,
    `g′` and `g″` belong to the next transition, the last line of the chunk gets `nan`,
    and `Ierr` is written as a float (`300000.0`, 162-character lines). This happens
    only when PyExoCross reads the `.trans` files directly ("memory" mode: compressed
    size × 10 ≤ `max_memory`, 512 MB); its range cache removes ν < 0 first. Example:
    27Al-16O ATP (46 Λ-doubling transitions with ν < 0, 0.0002–0.11 cm⁻¹).
    astrolinedata therefore calls PyExoCross with `cache="parquet"` (config
    `[exomol] pyexocross_cache`), and stops the conversion if a line is not
    160 characters long or has `nan`/`inf` in a numeric field.
  - `error_code` gives uncertainties ≥ 1 cm⁻¹ the code `900000` instead of `000000`.
  - The range cache fails ("Table schema does not match") if a states file has states
    without energy; astrolinedata works around it (see the warning about such states).
- **Partition functions** (manual "partitionfunc"): Q(T) = Σ gtot e^(−c₂E/T) over the
  `.states` file, from `ntemp` (the step) to Tmax.
- **Download** (manual "download"): with `wn_range`, only segment files lying
  **completely inside** the range are downloaded. Our download therefore passes the
  outer limits of the overlapping segments.
- The cache layout is `<read_path>/<molecule>/<iso_slug>/<dataset>/<files>`.

## LAMDA

### Schöier et al. 2005: the database and the file format

F. L. Schöier, F. F. S. van der Tak, E. F. van Dishoeck, J. H. Black, "An atomic and
molecular database for analysis of submillimetre line observations", A&A 432 (2005)
369–379, doi:[10.1051/0004-6361:20041729](https://doi.org/10.1051/0004-6361:20041729).
Local: `refs/lamda_Schoeier_2018.pdf` (arXiv version). Update paper: van der Tak et al.
2020, Atoms 8, 15, doi:10.3390/atoms8020015 (not local).
Used for: what LAMDA files contain (pylamda, `backends/lamda.py`).

- Levels up to E/k ≈ 1000 K, mostly the ground vibrational state. Ortho/para (and
  A/E) forms are separate species (§2.1, p. 2).
- Only downward rate coefficients are given; upward ones follow from detailed balance
  (§3, p. 4). Collisional data are partly extrapolated in temperature and energy (§6).
- For isotopologues the rates of the main isotopologue are used unless stated (§3).
- The file format is described on <https://home.strw.leidenuniv.nl/~moldata/molformat.html>:
  partner IDs 1 = H2, 2 = p-H2, 3 = o-H2, 4 = e, 5 = H, 6 = He, 7 = H+; outside the T
  grid RADEX keeps the rates at the nearest grid temperature.
- LAMDA asks to cite Schöier et al. 2005, the original papers, and the access date.
- Website facts (2026-11-15): no API; 58 molecule pages, 97 datafiles; versions only as
  HTTP Last-Modified/ETag and the text log `database.history`; pages are served as
  UTF-8 but contain Latin-1 bytes. Details in `docs/design_nlte.md` §1.

### EMAA file format

`refs/lamda_file_format.pdf` (= <https://emaa.osug.fr/file_format>): the same layout,
with partner IDs reused for RADEX: 2 = p-H2O, 3 = o-H2O, 5 = CO (besides p-H2, o-H2, H).
In EMAA files only the partner name identifies the partner. Database paper: Faure,
Bacmann & Jacquot 2025, A&A 700, A266, doi:10.1051/0004-6361/202554403 (not local).

- References in the file (EMAA's convention, adopted for all our NLTE output): dataset
  DOI on line 2 (`-- EMAA_DATASET_DOI: 10.17178/EMAA_<species>_<type>_<id>`), the
  spectroscopy reference on the NLEV line (`- ROTATION - Ref: ...`), the collision
  reference on each partner line (`-- Ref: ...`).
- Citation policy (<https://emaa.osug.fr/citation-policy>): original papers, dataset
  DOIs, Faure et al. 2025 and doi:10.17178/EMAA.
- No documented API; the pages use `/API/details/getColliders/<id>` (JSON) and a form
  POST for the download. Details in `docs/design_nlte.md` §1.3.

## CHIANTI

Local database (version 11.0.2 checked, read with ChiantiPy 0.16.1); user guide
<https://www.chiantidatabase.org/chianti_user_guide.html>. Database papers: Dere et al.
1997, A&AS 125, 149, doi:10.1051/aas:1997368; version 11: Dufresne et al. 2024, ApJ 974,
71, doi:10.3847/1538-4357/ad6765 (not local). Facts found in the files and in ChiantiPy
(2026-11-17):

- Distribution (checked 2026-12-13): the download page
  <https://www.chiantidatabase.org/chianti_download.html> links the database tarball on
  Zenodo, record 25105774 ("CHIANTI database files (11.0.2)", doi:10.5281/zenodo.25105774,
  CC BY 4.0, published 2025-05-05). File `CHIANTI_11.0.2_database.tar.gz`, 607 363 221
  bytes, MD5 `d7c16c6dc0d50f9b5c091150675ccb40`, from
  `https://zenodo.org/api/records/25105774/files/CHIANTI_11.0.2_database.tar.gz/content`.
  The Zenodo API (`https://zenodo.org/api/records/<id>`) gives size and checksum. The
  tarball has no top-level directory (`abundance/`, `masterlist/`, `VERSION`, ... at the
  root). Unpacked: 3.4 GB in 4234 files. `download.chiantidatabase.org` lists only the IDL procedure tarballs (11.0.6 on
  2026-12-08), not the database.

- Layout: `$XUVTOP/VERSION`, `masterlist/masterlist.ions` (285 entries: `ne_3` = Ne III;
  `fe_13d` = dielectronic, not an ion), `<el>/<ion>/<ion>.elvlc` (levels), `.wgfa`
  (lines), `.scups` (electron collisions, Burgess-Tully fits), `.psplups` (protons).
  Some masterlist ions have no `.elvlc` (Ar II: only ionisation/recombination data).
- `.elvlc`: `ecm` = observed energy [cm⁻¹], **-1 if not observed** (16 of 86 Ne III
  levels); `ecmth` = theoretical energy. Levels are numbered by CHIANTI, not strictly by
  energy (mixing ecm and ecmth makes the order non-monotonic).
- `.wgfa`: wavelengths in Å, **vacuum** (Ne III 3869.85 Å); positive = from observed
  energies, **negative = from theoretical energies** (both agree with the energy
  differences to 2e-6). **Wavelength 0 = two-photon continuum** (H I, He I, He II).
- Rates: ChiantiPy `ion.upsilonDescale(prot=0|1)` gives `Upsilon`/`PUpsilon` with
  `dexRate` (de-excitation lvl2 → lvl1 [cm³ s⁻¹], shape (ntrans, ntemp)). The fits can
  give **negative rates outside their range**: often at low T for protons (all
  T < 7500 K for Si II), sometimes for electrons (C I, C II, O II, S II, Fe II).
- **CHIANTI numbers the levels by their theoretical energy.** Where the observed
  energies have another order, the "upper" level `lvl2` lies below `lvl1` (O II:
  2D3/2 is level 2, 2D5/2 level 3, but observed 2D5/2 is 20 cm⁻¹ lower). ChiantiPy always
  treats `lvl2` as upper: `dexRate = 8.63e-6 Υ / (g(lvl2) √T)`, `exRate` with
  `exp(-|ΔE|/kT)`. With e_max = 1e5 K: C I 2, O II 1 line + 2, Fe II 13 (ΔE/k up to
  1700 K), Fe III 28 (up to 6400 K) electron transitions. All levels: O II 31 lines and
  613 transitions.
- **ChiantiPy reads `XUVTOP` once, at import** (`ChiantiPy.tools.data` loads masterlist,
  ionisation potentials, abundances); per-ion files are found via `os.environ["XUVTOP"]`.
  It has no atomic masses (the old script used mendeleev; we use IUPAC standard atomic
  weights, `species.STANDARD_ATOMIC_WEIGHT`).

## BASECOL (collision data)

BASECOL <https://basecol.vamdc.eu> (checked 2026-12-10). Database paper: Dubernet et al.
2024, A&A 683, A40, doi:10.1051/0004-6361/202348233. The web site is a JavaScript client of
the JSON API `https://basecol.vamdc.eu/api/`. The API has no documentation and can change
without notice; astrolinedata reports an unexpected answer (missing key, HTML instead of
JSON) as an error that names the API and the URL, and the tests use stored answers
(`tests/data/basecol_web/`).

| Request | Content |
|---|---|
| `GET elements` | all targets and colliders: `designation` (`CO+`), formula, InChI, mass, charge, `elementID` |
| `POST collisions/search` | all collision sets of a target in one request. Body: `{"yearMin":"","yearMax":"","targets":[{"value":"CO+","operator":"OR"}],"colliders":[],"targetSymmetries":[],"colliderSymmetries":[],"processes":[],"authors":[]}`. Per set: `collisionID`, `title`, `year`, `rateType`, `processes`, `isRecommended`, `isLastVersion`, `isVisible`, `version` (date, `prevVersionObjectID`), `references`. **No partner and no level scheme.** |
| `GET collision/id/<id>/information` | metadata: references (DOI), `energyTableTarget` and `energyTableCollider` (`symmetricElement` = element and symmetry, e.g. para-H2; `case`, e.g. `dcs`, `hundb`; `termSymbol`; spin; comment), `rateType`, `isRecommended`, `isLastVersion`, version |
| `GET collision/id/<id>/rates/basecoltext` | rates as text: header, T grid, one row per transition `i f ic fc k(T)...` (target initial and final level, collider initial and final level) |
| `GET energytable/id/<id>/levels/basecoltext` | levels: index, energy [cm-1], quantum numbers |

- **Current sets.** The search also returns old versions (`isLastVersion: false`) and
  hidden sets (`isVisible: false`). Only sets with `isVisible and isLastVersion` are
  current. CO+: set 116 (Faure & Tennyson 2001) is an old version of set 384 (same rates,
  level case changed from J to N).
- **"Recommended" does not select one set per partner.** HCN has several recommended
  current sets per partner: p-H2 189 (13 levels), 345 (26 levels) and 526 (hyperfine);
  o-H2 210 (rotational) and 525 (hyperfine); e- 242 (rotational) and 245 (hyperfine);
  He 156. Which set fits depends on the level scheme of the CDMS file. Set 329 (p-H2O)
  has a collider that is not a LAMDA partner.
- **Partner and scheme** are only in `information`: the collider is the
  `symmetricElement` of `energyTableCollider` (designation and symmetry: `H2` + `para` =
  p-H2, `electron` = e). The level scheme follows from the case and the quantum numbers
  of `energyTableTarget`.
- **Collider levels.** The rate rows have the collider levels `ic` and `fc`. For p-H2 the
  collider table has j = 0, 2, ...; for o-H2 j = 1, 3, ...; electrons, H and He have one
  level. astrolinedata `combine` uses `ic = fc = 1` only.
- **Energies.** BASECOL energies are often theoretical and can differ from the
  measured ones (CO+ N=4: 38.64 against 39.35 cm-1 in CDMS).
- The RADEX export of the web client (`radex/collision/id/<id>/...`) returns nothing for
  CO+ and HCN sets. Not used.

The table in a level file looks like this (energy table 294, CO+; a text header comes first):

```text
   Level         Energy              N
       1       0.000000              0
       2       3.864000              1
```

## CDMS (and the JPL catalogue format)

Classic CDMS catalogue <https://cdms.astro.uni-koeln.de/classic/entries/> (checked
2026-11-25). Database papers: Müller et al. 2005, J. Mol. Struct. 742, 215,
doi:10.1016/j.molstruc.2005.01.027; Endres et al. 2016, J. Mol. Spectrosc. 327, 95,
doi:10.1016/j.jms.2016.03.005. Format: Pickett et al. 1998, JQSRT 60, 883 (JPL
`catdoc.pdf`).

- Species list: `partition_function.html`, a `<pre>` table: tag, name, number of lines,
  lg Q at 1000, 500, 300, 225, 150, 75, 37.5, 18.75, 9.375, 5, 2.725 K (`---` = none).
  933 entries; names such as `CO, v=0`, `C-13-O`, `HC-13-N-15, v2=1`, `O-atom`,
  `c-C3H2`, `g-n-C3H7CN, v30=1`. No main H2O entry (it is in JPL).
- Entry `c<tag:06d>.cat`: one line per transition,
  `F13.4,F8.4,F8.4,I2,F10.4,I3,I7,I4,6I2,6I2` = FREQ [MHz], ERR, LGINT (log10 I(300 K)
  [nm² MHz]), DR, ELO [cm⁻¹], GUP, TAG (negative: measured frequency), QNFMT, QN', QN".
  QNFMT = Q·100 + H·10 + NQN; H marks half-integer quantum numbers (bit 0 = last),
  written rounded up (J = 1/2 as 1). The degeneracy follows from the last quantum number
  if NQN > MOD(Q,5), else from the first (`catdoc.pdf`, Sect. 5). Two-character values
  above 99 / below -9 use letters (`A0` = 100, `a0` = -10; SPCAT convention).
- Documentation `e<tag:06d>.cat`: HTML lines `key|value`: Version (`2*`), Date of Entry,
  comments (references), µa/µb/µc [D], Q(T) (also 300 K). CO+ (28513): µa = 2.61 D,
  Q(300) = 212.7784.
- Einstein A from the intensities: A = 2.7964e-16 · I · ν² · Q(300) / g_u /
  (e^(−E_l/kT) − e^(−E_u/kT)), T = 300 K, ν in MHz. Checked: CO 1–0 7.20e-8 s⁻¹ (LAMDA
  7.203e-8).
- There is no level list: levels and weights are derived from the lines. A state that is
  only a lower state gets the nuclear-spin factor of the upper state of its line
  (radiative transitions keep the spin symmetry): ortho/para H2O gives 1, 9, 3, ...
- No collision data.

## Open points found while writing these notes

- **ExoMol Q(T) source (resolved 2026-11-15).** The code now uses the dataset's own `.pf`
  file, as recommended; the earlier sum over the states file agreed within 1e-4 for
  eight datasets (see `docs/design.md`, Partition functions).
- **ExoMol broadening units.** cm⁻¹/bar (2016) vs atm (2024). PyExoCross copies the
  values unchanged into the HITRAN fields (cm⁻¹/atm), a difference of up to 1.3 %. It also
  uses fixed defaults (0.07 and 0.5) when no `.broad` file exists, not the `.def.json`
  defaults recorded in our metadata.
- **HAPI default.** `partitionSum` is called without `version=`. An explicit `version=2025`
  would protect against a change of HAPI's default.
- **E″ = −1** in old HITRAN data: not handled. It has not been checked whether HITRAN2024
  still contains such lines.
- **HITRAN API daily limit:** `download --all-isos` makes one request per isotopologue.
