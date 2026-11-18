# pylamda: a toolkit for LAMDA files (design draft)

Status (2026-11-18): draft, decisions taken (section 13). Nothing is implemented.
The draft lives in astrolinedata until the new package has its own repository.

Section 1 shows what exists, section 2 the scope, sections 3–10 the design, section 11
the relation to astrolinedata, section 13 the decisions and open questions.

**Guiding rule: pylamda follows the LAMDA standard strictly**
(<https://home.strw.leidenuniv.nl/~moldata/molformat.html>):

- the partner ID decides;
- only the seven standard partners exist.

Deviations are reported, not interpreted.

## 1. Does something like this exist?

Checked on 2026-11-18 (web search, PyPI). A GitHub search was not possible (API rate
limit).

| tool | what it does with LAMDA files | what it does not do |
|---|---|---|
| [astroquery.lamda](https://astroquery.readthedocs.io/en/latest/lamda/lamda.html) | downloads files from the LAMDA website; `parse_lamda_datafile` reads a file into astropy tables; `write_lamda_datafile` writes them back | no checks, no fixes, no comparison, no references; needs astropy |
| [pythonradex](https://pythonradex.readthedocs.io/en/latest/notebooks/reading_LAMDA_files.html) | `LAMDA_file.read` reads levels, lines and rates for its own RADEX solver; interpolates rates in T | reader only, part of a solver |
| [ndradex](https://github.com/astropenguin/ndradex), [SpectralRadex](https://libraries.io/pypi/spectralradex) | run RADEX on LAMDA files | no file handling of their own |
| RADEX, ProDiMo, LIME, … | each has its own Fortran/C reader | each reads the format a bit differently (section 3.3) |

- No package has the name `pylamda` (PyPI: 404).
- `lamda` on PyPI is an unrelated Android tool.

**Conclusion:**

- Reading LAMDA files is solved several times.
- No tool **checks**, **fixes**, **compares** or **combines** LAMDA files, and none
  **collects their references**.
- The format is a community standard: LAMDA, EMAA, ProDiMo's own files, CHIANTI
  conversions. That gap therefore matters to more people than us.

## 2. Scope

**In scope** (the list from the request):

1. A well-defined Python data structure for the content of a file.
2. Read and write (lossless round trip of the data).
3. Verify: structure, counts, IDs, level order, references, physics checks.
4. Compare two files in a meaningful way (levels, lines, rates).
5. Combine files (`add_partner` and similar).
6. A BibTeX file of all references of one or more files.
7. Fix files: partner ID/name, level order, missing columns, …

**Out of scope:**

- Downloads from LAMDA/EMAA/CHIANTI: these stay in astrolinedata.
- Radiative transfer (RADEX, pythonradex).
- ProDiMo slab runs (`TEST_LAMDA_FILES/slab.py`): these stay in a ProDiMo tool and use
  pylamda.
- Conversions from other databases (CHIANTI → LAMDA): these stay in astrolinedata.

**Dependencies:**

- Python ≥ 3.10.
- Required: numpy only.
- Optional extras: `plot` (matplotlib) and `bib` (requests, to resolve DOIs).
- No astropy, so that Fortran-centred groups can use the package without a large stack.

## 3. What we have already

### 3.1 Code

| where | content | state |
|---|---|---|
| astrolinedata `formats/lamda.py` (~1300 lines) | `LamdaData`, `CollisionSet`, `read_lamda` (by position, counts decide, notes after the data), `write_lamda` (lossless, `-- Ref:` style), `partner_name` (aliases), `find_dois`, `compare_lamda` / `LamdaDiff` / `PartnerDiff`, `add_partner` / `AddedPartner` | tested (203 tests in the package), used by 3 backends |
| astrolinedata `backends/nlte.py` | `nlte_metadata`, `data_references` (DOIs → reference dicts) | tested |
| astrolinedata `references.py` | `export_bibtex` (merges reference dicts by key) | tested |
| `TEST_LAMDA_FILES/lamda.py` | second reader that follows ProDiMo (`map_collider`: name first, then ID); `match_levels`; `compare_rates` (log-log interpolation onto the union T grid); `compare_spectroscopy`; `prodimo_corrections` | tested (pytest), standalone script |
| `TEST_LAMDA_FILES/report.py`, `slab.py` | text summary, PDF plots (ratio vs E_up), ProDiMo slab models | ProDiMo-specific |

There are two readers, two level matchers and two rate comparisons. pylamda should
merge each pair into one.

### 3.2 Findings from the file work (2026-11)

These problems were found in real files. Each one is a check or fix in pylamda.

| finding | file(s) | becomes |
|---|---|---|
| Partner name and partner ID disagree | several ProDiMo files, `hcn@hfs.dat`, `no+.dat` | check C02, fix |
| EMAA's extra partners p-H2O, o-H2O, CO (not in the standard) reuse IDs 2, 3, 5 | some EMAA files (e.g. CO) | check C11; not supported (3.3) |
| More collision blocks than NPART | `oatom@lique.dat` (6th block O+e) | check S03 |
| More temperatures/values than NTEMP | `s-h.dat`, `si-h.dat` | check S04 |
| Comment line without `!` | ProDiMo CH+ file | check S05, fix |
| Partner line ending in ` !` | ProDiMo files | reader robustness |
| Excitation rates in the rows of de-excitation rates | `Oatom_Lambda_extra_NIST*` (O+H) | check P01 (heuristic) |
| Rates "scaled from H2" but labelled He; ProDiMo scales again | O2, SO2 | check P02 (text hint) |
| CHIANTI level order differs from energy order (inverted pairs) | CHIANTI conversions | check C08, fix (explicit) |
| References missing or only as free text | many ProDiMo files | checks F01–F03, `bib` report |

### 3.3 Collision partners: the ID decides

The standard defines seven partners by ID: 1 = H2, 2 = p-H2, 3 = o-H2, 4 = e, 5 = H,
6 = He, 7 = H+. The rest of the partner line is free text.

pylamda:

- identifies each partner **by its ID only**, as RADEX does;
- reads the name in the free text (`<mol> + <name>`) **only for check C02**.

Not every reader does it this way:

- ProDiMo (`MAP_COLLIDNAME`) uses the name first and the ID only as a fallback.
- If name and ID disagree, ProDiMo and RADEX therefore use different rates.
- Check C02 reports this. It would have found most of the ProDiMo partner problems at
  once.

**EMAA**:

- For the standard partners, EMAA's IDs are correct.
- Some EMAA files also have p-H2O, o-H2O or CO as partners. These are not in the
  standard and reuse IDs 2, 3 and 5.
- pylamda does not support these partners. Check C11 reports them.
- Read by ID, such a block would be taken as p-H2, o-H2 or H. The check makes this
  visible.

astrolinedata's `read_lamda(partners="auto"|"name")` is not carried over.

## 4. Data model

Base it on astrolinedata's `LamdaData`: one numpy array per column, 1-based level
numbers as in the file. That design has worked well.

```text
LamdaData
├── molecule, mass, title, dataset_doi
├── levels:     energy [cm-1], g, quanta (str), level_type, reference
├── lines:      up, low, A [s-1], freq [GHz] (NaN if absent), eup [K] (NaN if absent)
├── collisions: list[CollisionSet]
│     partner_id, partner (standard name of the ID), partner_text (line as written),
│     temperatures [K], up, low, rates [cm3 s-1] (downward), reference
├── notes:      lines after the last declared block
└── source:     SourceMap | None (line numbers of every item, raw lines; only if read from a file)
```

Changes from `LamdaData`:

- **`SourceMap`**: the reader keeps the line number of each level, line, partner line
  and rate row, and the raw lines. Checks can then say "line 312" and not only "rate
  row 17 of p-H2". A fix can edit single lines (section 7).
- **Partner by ID only**:
  - `partner` is always the standard name of `partner_id` (3.3);
  - the raw partner text is kept, so that checks C02 and C11 can read the name in it.
- **Issues, not log messages**: the reader collects every deviation (surplus values,
  extra blocks, …) as an `Issue` (section 6). `verify` reuses the reader's issues.
  Today the reader only logs warnings.
- **Name**: the class stays `LamdaData` (decision 7), so that astrolinedata code does
  not change.

Methods stay small: `partner(name)`, `select_partners()`, `references()`, `rate(T)`,
`copy()`. All operations (`verify`, `compare`, `fix`, `add_partner`, `bibtex`) are
functions, not methods, as today.

## 5. Read and write

**Reading** follows `read_lamda` (rules in design_nlte.md 1.1):

- By position. The counts decide. Header text is not used.
- Lines whose first non-blank character is `!` are comments. Blank lines are skipped.
- Surplus values on a line are ignored and give an issue.
- Everything after the last declared block is kept as `notes`.
- `strict=True` turns every structure issue into an error, for CI.

**Writing** has two modes:

| mode | use | how |
|---|---|---|
| `write(data, path)` | new or converted files | one normalised layout, as `write_lamda` today: `-- Ref:` style, shortest lossless numbers, A always in exponential notation |
| `patch(data, path)` (via `fix`) | existing, hand-maintained files (ProDiMo `data/`) | changes only the lines that changed; comments and layout stay; small git diffs |

The second mode is new. It is what we did by hand in the ProDiMo files: fix an ID, keep
everything else.

## 6. Verify

```python
issues = pylamda.verify("co.dat")                  # list[Issue]
issues = pylamda.verify("co.dat", physics=False)   # without the P checks
```

```text
Issue(code="C02", severity="warning", line=312, message="partner line '1 CO + p-H2 ...': ID 1 is H2, the name says p-H2 (read as H2; ProDiMo would read p-H2)", fixable=True)
```

- Every check has a code, a default severity (`error`, `warning`, `info`) and a short
  description, as in ruff.
- Checks can be selected or ignored (`--select`, `--ignore`).
- Output: text, or JSON for machines.
- Exit code: 0 = no errors, 1 = errors, 2 = file not readable.

### 6.1 Checks (first set)

**S: structure** (mostly found by the reader)

| code | check | sev. |
|---|---|---|
| S01 | file shorter than its counts require | error |
| S02 | level/transition numbers not 1..N in order | error |
| S03 | data after the last declared block (more blocks than NPART) | warning |
| S04 | more values on a line than declared (NTEMP) | warning |
| S05 | text line without `!` between blocks (read as data by Fortran) | error |
| S06 | number that Fortran cannot read (e.g. `1.0D-10` is fine, `1,0e-10` is not) | error |

**L: levels**

| code | check | sev. |
|---|---|---|
| L01 | energies not in increasing order | warning |
| L02 | g ≤ 0, or g not an integer | error / info |
| L03 | two levels with the same E, g and quanta | warning |
| L04 | quanta empty or not unique | info |
| L05 | lowest level E ≠ 0 | info |

**R: radiative transitions**

| code | check | sev. |
|---|---|---|
| R01 | up or low outside 1..NLEV, or up = low | error |
| R02 | E(up) ≤ E(low) | error |
| R03 | A ≤ 0 or not finite | error |
| R04 | frequency ≠ (E_up − E_low) · c (relative tolerance, default 1e-4) | warning |
| R05 | E_up [K] column ≠ E(up) · hc/k | warning |
| R06 | the same (up, low) twice | error |

**C: collisions**

| code | check | sev. |
|---|---|---|
| C01 | partner ID not in 1..7 | error |
| C02 | the name in the partner text is a different standard partner than the ID (3.3) | warning |
| C03 | the same partner twice | error |
| C04 | H2 together with p-H2 or o-H2 (counted twice by some codes) | warning |
| C05 | temperatures not strictly increasing, or ≤ 0 | error |
| C06 | rate < 0 or not finite | error |
| C07 | a rate row that is 0 at all temperatures | info |
| C08 | E(up) < E(low) in a rate row ("inverted": wrong order or an excitation rate) | warning |
| C09 | the same (up, low) twice in one block | error |
| C10 | up or low outside 1..NLEV, or up = low | error |
| C11 | the partner text names a partner outside the standard (EMAA: p-H2O, o-H2O, CO); not supported, the block is read by its ID | warning |

**P: physics heuristics**

- On by default, as `info`.
- They can give false alarms.
- Switched off with `physics=False` / `--no-physics` (the same as `--ignore P`).

| code | check |
|---|---|
| P01 | a row that behaves like an **excitation** rate: at T ≪ ΔE/k, log k falls with slope ≈ −ΔE/k in 1/T. This would have found the O+H rows. |
| P02 | partner text says "scaled" / "scaling" / "from H2": warn that codes that scale He rates (ProDiMo `ncorr`) may scale twice (O2, SO2). |
| P03 | rates outside a plausible range (e.g. > 1e-8 cm3 s-1 for neutral partners) |
| P04 | mass differs from the formula mass of `molecule` (only if the name parses; atomic weights table from astrolinedata) |

**F: references**

| code | check | sev. |
|---|---|---|
| F01 | no reference for the levels/lines | warning |
| F02 | a partner without a reference | warning |
| F03 | a reference without a DOI, bibcode or link (free text only) | info |
| F04 | a DOI or bibcode that does not resolve (only with `--online`) | warning |

More checks can come later, without API changes.

## 7. Fix

```python
fixed, log = pylamda.fix(data, trust="id", sort_levels=True)
```

```bash
pylamda fix in.dat -o out.dat --trust id
pylamda fix in.dat --in-place --trust name   # patch mode: only changed lines
```

**Rule: fix only what is unambiguous. Every ambiguous fix needs an explicit option.**

| issue | fix | needs |
|---|---|---|
| C02 name ≠ ID | `--trust id`: correct the name; `--trust name`: correct the ID. The partner line becomes `<id> <mol> + <name> -- Ref: <ref>` | `--trust id\|name`: no default. The file is read by ID, but we found wrong IDs as well as wrong names |
| L01 levels not ordered | sort by energy, renumber all transitions (pure relabelling) | default on |
| C08 inverted rows | `swap`: exchange up/low and keep the rate (wrong order only); `chianti`: swap and multiply by g(new low)/g(new up) (Υ is symmetric, the rate was divided by the wrong g); `balance`: convert an excitation rate by detailed balance | `--inverted swap\|chianti\|balance`; no default |
| R04/R05 missing columns | compute frequency and E_up from the energies | default on for missing values; differing values need `--recompute` |
| S03 extra blocks | count them in, or turn them into comments | `--extra-blocks include\|comment` |
| S04 surplus values | drop them (what all readers do) | default on |
| S05 comment without `!` | add `!` | default on |
| partner text | normalise to the `-- Ref:` style | default on in normalised mode, off in patch mode |
| F01–F03 references | append a bibcode (as SciX link) or DOI to the reference text (10.2) | `--add-refs` (catalogue or confirmed review file) or `--ref TARGET=ID` |

- **Record**: each fix adds a note line, `! pylamda <version> fix: C02 partner 2: ID 1 -> 2 (trusted name)`,
  as `add_partner` does today. `log` holds the same as data.
- **Never overwrite** the input without `--in-place`.

## 8. Compare

Merge `compare_lamda` (astrolinedata) and `compare_rates` (TEST_LAMDA_FILES):

- **Level matching**: by quanta, by energy and g, or by index (`auto` as today). The
  match is shared by `compare`, `add_partner` and `fix`.
- **Lines and rates**: matched through the level map, so that inserted levels do not
  show up as changes of all later entries.
- **Rates on two grids**:
  - the common temperatures exactly (today's astrolinedata: detects real changes vs
    rounding);
  - the union grid in the common range with log-log interpolation (today's
    TEST_LAMDA_FILES: shows trends even when the grids differ).
- **New, physically meaningful numbers** (the request's "meaningful way"):
  - **critical densities** n_crit(T) = A_ul / Σ_l k_ul(T) per upper level and partner:
    one number per level that says whether a rate change matters for NLTE;
  - total de-excitation rate per level;
  - changes summarised per E_up range, so a change at 5000 K levels does not hide
    behind 1000 unchanged low levels.
- **Output**: `bool(diff)`, a text summary, JSON, and plots with the `plot` extra
  (ratio vs E_up per temperature, as `report.py`).

## 9. Combine

- `add_partner(target, source, partner)`: moves unchanged from astrolinedata. Done
  2026-11-18; see design_nlte.md decision 7.
- `select_partners(data, names)`, `drop_partner(data, name)`.
- `cut_levels(data, e_max | n_max)`: drop levels and all transitions to them (design_nlte.md
  decision 6, "later").
- Later, if needed: replace the rates of a partner for some transitions only, merge two
  temperature grids. Not in the first version: these need physics decisions per case.

All combine functions return the new data and a record (as `AddedPartner`), and add a
note line.

## 10. References and BibTeX

```bash
pylamda bib data/*.dat -o lamda_refs.bib            # offline: @misc entries
export SCIX_API_TOKEN=...                           # the user's own SciX token
pylamda bib data/*.dat -o lamda_refs.bib --online
```

1. **Collect** from: dataset DOI, level reference, partner references, comment lines and
   notes.
2. **Extract** identifiers:
   - DOIs (`find_dois`);
   - bibcodes from SciX and ADS links (`scixplorer.org/abs/<bibcode>`,
     `ui.adsabs.harvard.edu/abs/<bibcode>`, as now in the ProDiMo files);
   - arXiv IDs.
3. **Resolve** (`--online` only). **SciX is the source for all bibliographic records.**

   | identifier | with a SciX token | without a token |
   |---|---|---|
   | bibcode | SciX export → BibTeX | not resolved; `@misc` with the SciX link; warning that a token is needed |
   | arXiv ID | SciX search (`identifier:`) → bibcode → export | not resolved, as above |
   | DOI | SciX search (`doi:`) → bibcode → export | doi.org (`Accept: application/x-bibtex`) |
   | DOI not in SciX (datasets: EMAA, Zenodo, …) | doi.org | doi.org |

   - All SciX requests in one batch (the export takes a list of bibcodes).
   - Each entry gets an `adsurl` pointing to `https://scixplorer.org/abs/<bibcode>`.
   - Results are cached (bibcode → BibTeX, DOI → bibcode).
4. **The SciX API token**:
   - The user must provide the token (SciX account settings).
   - pylamda looks for it in this order:
     1. the `token=` argument (`--scix-token-file` on the command line);
     2. the environment variable `SCIX_API_TOKEN`;
     3. the config file `~/.config/pylamda/scix_token` (`$XDG_CONFIG_HOME` respected).
        pylamda warns if other users can read the file.
   - No token is shipped, and there is no default.
   - The token is never written to files, logs, the cache or error messages.
   - SciX uses the same API as ADS. The exact base URL and the request form are confirmed
     during implementation (SciX API documentation).
5. **Without resolution**: an `@misc` entry with `doi` (or the SciX link) and a `note`
   saying what the reference is for ("CO: collision rates with p-H2"). That is what
   `data_references` does today.
6. **Free text without an identifier** ("Flower (2001)"):
   - first looked up in the shipped reference catalogue (10.1);
   - otherwise not guessed: listed in a report (F03), with SciX candidates if
     `--search` is given (10.1);
   - identifiers can then be added to the file (10.2).
7. **Keys**: from the resolved entry (`Yang2010`), made unique (`Yang2010a`); a
   `--keys file` option keeps stable keys across runs.
8. **The main papers of the databases are always included.** This may give duplicates,
   but no database citation is missed.

   | when | papers |
   |---|---|
   | always (LAMDA format and database) | Schöier et al. 2005 (A&A 432, 369; DOI 10.1051/0004-6361:20041729); van der Tak et al. 2020 (Atoms 8, 15; DOI 10.3390/atoms8020015) |
   | any EMAA hint in a file (dataset DOI `10.17178/EMAA_…`, "EMAA" in a reference or the source) | Faure et al. 2025 (A&A 700; DOI 10.1051/0004-6361/202554403); the EMAA dataset DOI 10.17178/EMAA (EMAA's citation policy) |

   - The citation requests on the LAMDA and EMAA web pages are checked again during
     implementation. The list follows them.
   - `--no-database-refs` leaves these papers out.
   - If an entry also comes from a file (same DOI), it appears once.
9. **Where the main papers come from**: they are **shipped with the package** as a
   plain BibTeX file (`pylamda/data/database_refs.bib`), with a short README entry.
   - Offline: no SciX token or network needed for the most important citations.
   - Easy to find and read, for people and for other tools and AI assistants that use
     pylamda.
   - astrolinedata already has these four entries (`references.py`: `Schoier2005`,
     `vanderTak2020`, `Faure2025`, `EMAA`); they move to pylamda.
   - The other option, to fetch them from SciX at run time, is not needed for four
     stable entries. SciX is still used to check them in the `--online` tests.

### 10.1 Free-text references: a curated catalogue

Many existing files give a reference only as free text ("Yang et al. (2010)",
"Flower 2001"). The molecule pages of LAMDA and EMAA often have more: full citations or
ADS links. Searching for these on every run would be slow, needs a token, and gives
different results over time. The search is therefore done **once, during development**,
and the results ship with the package.

**The catalogue** (`pylamda/data/references.json` + `references.bib`):

- One entry per reference: bibcode, DOI, BibTeX key, and the reviewed status.
- One **lookup row** per place where a free-text reference occurs, keyed by:
  - database, molecule, file name and partner;
  - the normalised reference text (lower case, whitespace and punctuation collapsed).
- The context is needed because the same text ("Yang et al. 2010") means different
  papers in different files.
- A lookup by text alone is a fallback. It is used only if the text is unique in the
  catalogue.
- Offline, no token needed. It is also readable by other tools and AI assistants
  (plain JSON and BibTeX).

**Building the catalogue** (a maintainer script in `tools/`, not part of the installed
package):

1. Collect all free-text references from the corpus: all LAMDA and EMAA files, and
   ProDiMo's files.
2. For each one, collect hints:
   - the LAMDA molecule page (astrolinedata's `parse_page` already reads these pages);
   - the EMAA species page;
   - comments in the file.
3. Search SciX with author, year, journal and title words from the text and the
   hints.
4. Write candidates with a score into a review file.
5. **A person confirms each match.** Only confirmed entries go into the catalogue.
   Unclear cases stay out and remain F03 issues.
6. Rerun when LAMDA or EMAA add files (astrolinedata sees new versions in LAMDA's
   `database.history`).

**At run time**:

- `pylamda bib` and `pylamda check` use the catalogue without asking.
- A reference resolved through the catalogue is marked as such in the report.
- `--search` (needs a SciX token) searches SciX for references that are not in the
  catalogue:
  - results are only **candidates**, shown in the report and written to a review file;
  - they are never added to the BibTeX output or a file without a confirmation (10.2).
- Users can send confirmed matches back as contributions to the catalogue.

### 10.2 Adding identifiers to files (reference fix)

A file can get its identifiers written in, so that later readers need no catalogue:

```bash
pylamda fix co.dat --in-place --add-refs                 # from the catalogue
pylamda fix co.dat --in-place --add-refs review.json     # confirmed candidates
pylamda fix co.dat --in-place --ref p-H2=2010ApJ...718.1062Y --ref levels=10.1051/0004-6361:20041729
```

```python
data, log = pylamda.add_reference(data, "p-H2", bibcode="2010ApJ...718.1062Y")
```

- Targets: `levels` (level/line reference), a partner name, or `dataset`.
- The identifier is appended to the existing text, which stays unchanged:
  - bibcodes as a SciX link, `https://scixplorer.org/abs/<bibcode>`, as now in the
    ProDiMo files;
  - DOIs as `doi:10.xxxx/...`.
- Example: `2 CO + p-H2 -- Ref: Yang et al. (2010) https://scixplorer.org/abs/2010ApJ...718.1062Y`.
- Only free text changes: on the partner line after the partner name, and on the NLEV
  line after `Ref:`. All readers ignore that text, so the data are read the same.
- Patch mode changes only these lines. The fix adds a note line, as all fixes do.
- An identifier already in the text is not added again.

## 11. Relation to astrolinedata and TEST_LAMDA_FILES

- astrolinedata depends on pylamda:
  - `formats/lamda.py` becomes a thin re-export for one release, then goes;
  - backends, `.json`/`.kv` metadata and `api.add_partner` (files plus metadata) stay
    in astrolinedata.
- `TEST_LAMDA_FILES/lamda.py` is replaced by pylamda:
  - `slab.py` and `report.py` stay ProDiMo-specific;
  - later perhaps they move to prodimopy as `compare_lamda_slab`.
- ProDiMo `data/`: a CI job `pylamda check data/*.dat` catches new ID, order or reference
  problems.
- ProDiMo reads partners by name first (3.3), so the ProDiMo files must have C02 at zero.
  The CI job can enforce this with `--select C02 --error-on C02` (raise C02 to an error).
- In astrolinedata, EMAA files with extra partners (C11) keep the current handling: those
  blocks are dropped at download. That is astrolinedata's job, not pylamda's.
- Git history: the new repository starts without the history of `formats/lamda.py`
  (decision 8). Its first commit names the astrolinedata commit it comes from.

## 12. Tests

- One small synthetic file per issue code (as `make_lamda` in TEST_LAMDA_FILES): the
  check finds it; the fix removes it; the round trip stays lossless.
- Round trip: read → write → read gives equal data, for every file of the corpus.
- **Corpus** (not in the repository, opt-in with `--corpus PATH`): all LAMDA files,
  EMAA files, ProDiMo's 104 files. Snapshot of the issue counts per file, so that
  changes in checks are visible.
- `--online` tests for BibTeX resolution, off by default (as astrolinedata's
  `--network`).

## 13. Decisions and open questions

Decided on 2026-11-18:

1. **Name**: `pylamda`.
2. **Python**: ≥ 3.10.
3. **Standard**: strict LAMDA standard; partners by ID only; EMAA's extra partners
   (p-H2O, o-H2O, CO) are not supported (3.3). This replaces the "dialects" of the first
   draft.
4. **Patch mode**: part of the first version (sections 5, 7).
5. **P checks**: on by default as `info`; `physics=False` / `--no-physics` switches them
   off (6.1).
6. **BibTeX**: SciX for bibcodes (and for DOIs and arXiv IDs it knows); the user
   provides the SciX API token (10).
7. **Class name**: keep `LamdaData`.
8. **Git history**: not kept; the new repository starts fresh.
9. **SciX token**: argument, environment variable `SCIX_API_TOKEN`, and config file
   `~/.config/pylamda/scix_token`.
10. **Database papers**: the main LAMDA and EMAA papers are always in the BibTeX output,
    from a `.bib` file shipped with the package (10, items 8 and 9).
11. **License**: the most permissive one. Proposal: **MIT**:
    - the usual permissive license in astronomy software;
    - OSI-approved;
    - the same as astrolinedata, so code can move between the two.

    If even the attribution condition should go: MIT-0 or 0BSD.
12. **Free-text references**:
    - resolved once, during development, into a shipped and reviewed catalogue (10.1);
    - SciX search at run time only on request, and only as candidates;
    - `fix --add-refs` / `--ref` write identifiers into files (10.2).

Open: none at the moment.

## 14. Steps

1. Package skeleton. Move the data model, reader and writer from astrolinedata. The
   reader identifies partners by ID, collects issues and keeps the SourceMap.
2. `verify` with all check groups (S, L, R, C, F, P). CLI `pylamda check`. Run it on the
   corpus.
3. `compare`: merge the two implementations; add critical densities.
4. `bib`: offline first, then `--online` with SciX and doi.org.
5. `fix`: normalised mode and patch mode, including `--add-refs` / `--ref`.
6. Reference catalogue: maintainer script, search and review of the corpus references,
   ship `references.json`/`.bib`; `--search` for candidates.
7. astrolinedata switches to pylamda; TEST_LAMDA_FILES switches to pylamda.
8. `cut_levels`, plots.
