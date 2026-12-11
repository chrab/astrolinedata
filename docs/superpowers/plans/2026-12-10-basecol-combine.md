# BASECOL backend and `combine` Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** List and download BASECOL collision sets, and combine them with a CDMS LAMDA file in a separate, user-run `combine` step.

**Architecture:** A new NLTE backend `basecol` (one `Isotopologue` per collision set, `dataset` = BASECOL ID) uses the existing `api.download` → `select` → `fetch` path; `download` stores the original BASECOL files, `convert` writes only a record `.json`. A new module `combine.py` reads a CDMS `.dat`/`.json` and the stored sets, matches levels by quantum numbers, splits rates statistically, and writes `.dat`/`.json`/`.kv` like `api.add_partner`.

**Tech Stack:** Python 3.12, requests (via `astrolinedata.net`), numpy, pylamda (`LamdaData`, `CollisionSet`, `write`), pytest.

**Spec:** `docs/design_basecol.md` (approved 2026-12-10). Read it first.

## Global Constraints

- Ask the user before every commit (user rule); commit messages: imperative, one sentence, optional short bullets, end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Python: type annotations everywhere, numpy-style docstrings for all public functions, `ruff check src tests` clean, follow the surrounding style.
- Tests: pytest, no network (stored responses in `tests/data/basecol_web/`); run with `.pixi/envs/default/bin/python -m pytest -q`.
- Docs build: `.pixi/envs/default/bin/sphinx-build -q -W -b html docs docs/_build/html` must pass.
- BASECOL API base: `https://basecol.vamdc.eu/api/`. Only sets with `isVisible and isLastVersion` are current.
- LAMDA partners: `("H2","none")`→1 `H2`, `("H2","para")`→2 `p-H2`, `("H2","ortho")`→3 `o-H2`, `("electron","none")`→4 `e`, `("H","none")`→5 `H`, `("He","none")`→6 `He`, `("H+","none")`→7 `H+` (key: collider `designation`, `symmetryName`).
- Collider level: only rows with collider initial = final = 1 (lowest level of the set's collider table).
- Split: only `statistical`: k(u→l) = k(U→L) · g(l) / Σ_{l'∈L} g(l'); no rates inside one BASECOL level.
- Detailed-balance tolerance 5 %; energy-match warning above max(0.1 cm-1, 1 % of E).
- No change of pylamda; do not touch the user's `README.md` changes.
- Deviations from the design, agreed in the plan: sets are chosen with the existing `--dataset` (`384` or `384,526`; `all`) instead of a new `--collision`; the record `.json` lives next to the set directory (`<id>_<partner>.json`), not inside it, so that `local_metadata` (`*/*.json`) finds it.

## Review Focus

1. Hyperfine levels with equal energies (HCN: all F of one J have the same BASECOL energy) — the upper level of a rate must be decided by the CDMS energies, and by the CDMS level index if these are equal too; no rate may be dropped or reversed silently. Test in Task 6.
2. A set without rows for collider level 1 (rates only for p-H2 j=2, or `ic = 0`) — `combine` must stop with a message, not write an empty partner. Test in Task 6.
3. The BASECOL API changes (missing key, HTML error page instead of JSON) — a `DownloadError` that names the BASECOL API and the URL, not a `KeyError`. Test in Task 1.
4. A CDMS `.dat` without `.json`, or converted before Task 5 (no `quanta`) — `combine` stops and tells the user to run `ald download <mol> --db cdms --force`. Test in Task 6.
5. An interrupted download (set directory with only some files) — the next `download` completes it instead of skipping it. Test in Task 3.

---

### Task 1: BASECOL API client and set records

**Files:**
- Create: `src/astrolinedata/basecol/__init__.py`, `src/astrolinedata/basecol/client.py`, `src/astrolinedata/basecol/sets.py`
- Create: `tests/data/basecol_web/` (stored responses), `tests/test_basecol_client.py`
- Modify: `src/astrolinedata/net.py` (add `post_json`), `docs/conf.py` (`exclude_patterns` += `"superpowers"`)

**Interfaces:**
- Produces: `net.post_json(url: str, body: dict, timeout: float = TIMEOUT) -> object` (raises `DownloadError` like `get_json`).
- Produces (`basecol/client.py`): `API_URL = "https://basecol.vamdc.eu/api/"`; `elements(cache_dir: Path, refresh: bool = False) -> list[dict]` (file `elements.json`, 7 days); `search_target(designation: str, cache_dir: Path, refresh: bool = False) -> list[dict]` (file `search/<designation>.json`, 7 days); `information(collision_id: int, cache_dir: Path, refresh: bool = False) -> dict` (file `information/<id>.json`, 7 days); `rates_text(collision_id: int) -> str`; `levels_text(energy_table_id: int) -> str`. The search body is the one in design §2.1. Every failure (HTTP, invalid JSON, unexpected type) raises `DownloadError("BASECOL API <url>: <reason> (the API may have changed)")`.
- Produces (`basecol/sets.py`): `LAMDA_PARTNERS: dict[tuple[str, str], tuple[int, str]]`; `partner_of(symmetric_element: dict) -> tuple[str, int | None]` (LAMDA name and ID, or BASECOL designation and None); `scheme_of(info: dict) -> str` (`"hyperfine"` if "hyperfine" is in the target energy-table title or comment, `"fine"` for "fine structure"/"fine-structure", else `"rotational"`; case-insensitive); frozen dataclass `BasecolSet(id: int, title: str, year: int | None, recommended: bool, current: bool, partner: str, partner_id: int | None, scheme: str, case: str, n_levels: int | None, t_range: tuple[float, float] | None, target_table: int, collider_table: int, rate_type: str, version_date: str | None, previous: int | None, dois: tuple[str, ...])`; `basecol_set(entry: dict, info: dict) -> BasecolSet` (`entry` = one search result). `n_levels` and `t_range` come from the title pattern `(<n> levels, <a>K<T<<b>K)` (`K` may be `k`); `None` if absent.

- [ ] **Step 1: Store the test responses.** Fetch once from the live API (allowed host `basecol.vamdc.eu`) into `tests/data/basecol_web/`: `elements.json` (trim to CO+, HCN, H2, electron, He, HDO entries), `search_CO+.json`, `search_HCN.json`, `information_<id>.json` for 116, 384, 156, 189, 210, 242, 245, 329, 345, 525, 526 (drop the large `rates` value if present), `rates_384.txt`, `rates_526.txt` (first 30 transitions), `levels_294.txt` (CO+ 384 target), `levels_423.txt` (HCN hyperfine), `levels_67.txt` (electron), `levels_43.txt` (p-H2).

- [ ] **Step 2: Write the failing tests** in `tests/test_basecol_client.py` (serve files by monkeypatching `client.get_text`, `client.get_json`, `client.post_json`):

```python
def test_basecol_set_co_plus(): ...   # 384: partner ("e", 4), scheme "rotational", current, recommended, n_levels 5, t_range (100.0, 10000.0), previous 116
def test_partner_of():                # H2/para -> ("p-H2", 2); H2/ortho -> ("o-H2", 3); He -> ("He", 6); H2O/para -> ("H2O", None)
def test_scheme_hyperfine(): ...      # 526 -> "hyperfine"; 345 -> "rotational"
def test_hcn_recommended_per_partner(): ...  # current+recommended sets of HCN: {242, 245, 156, 189, 210, 345, 329, 525, 526} as in design §2.1
def test_search_cached(tmp_path): ... # second call within 7 days makes no request
def test_api_error_message(): ...    # post_json returns {"x": 1} (not a list) -> DownloadError matching "BASECOL API" and the URL
```

- [ ] **Step 3: Run** `pytest tests/test_basecol_client.py -q` — expected: fails (module missing).
- [ ] **Step 4: Implement** `post_json` and the two modules. Caching: write the JSON text to the cache file, reuse it if younger than 7 days (as `net.cached_text`).
- [ ] **Step 5: Run** the tests — expected: pass; `ruff check src tests` clean.
- [ ] **Step 6: Ask the user, then commit** `Add a BASECOL API client`.

### Task 2: `basecol` backend — catalogue, list, select

**Files:**
- Create: `src/astrolinedata/backends/basecol.py`, `tests/test_basecol_backend.py`
- Modify: `src/astrolinedata/backends/__init__.py` (register `"basecol"`), `src/astrolinedata/cli.py` (`_iso_row`, `list --all-versions`, help texts naming NLTE databases), `tests/test_api.py:64` (database list)

**Interfaces:**
- Consumes: Task 1 client and `BasecolSet`.
- Produces: `BasecolBackend(NlteBackend)`, `name = "basecol"`, `title = "BASECOL"`, `database_references = ("Dubernet2024",)`.
  - `catalogue(refresh=False) -> list[Isotopologue]`: one entry per `elements` item with `elementType` `molecule` or `atom`; `molecule`, `iso_slug` from `target_identity(element: dict) -> tuple[str, str]` (no `/i` in the InChI: `spectro.names.parse_species_name(designation)`, molecule = its molecule if it gives a slug, else the designation; with `/i`: `(designation, "")`); `dataset="recommended"`, `formula=designation`, `extra={"element_id", "inchi", "charge", "formula"}`.
  - `list_sets(molecule: str, all_versions: bool = False, refresh: bool = False) -> list[BasecolSet]`: search + information of the target; only current sets unless `all_versions`; sorted by partner ID, then ID.
  - `list_species(molecule=None, refresh=False) -> list[Isotopologue]`: without molecule the catalogue; with molecule one `Isotopologue` per current set, `dataset=str(id)`, `extra={"set": BasecolSet, "downloaded": bool}`.
  - `select(molecule, isotopologue=None, dataset=None, spin_isomer=None, all_isotopologues=False) -> list[Isotopologue]`: `None` → current, recommended sets with a LAMDA partner; `"all"` → all current sets with a LAMDA partner; `"384,526"` → these IDs (any version; `NotFoundError` if an ID is not a set of the target, or has no LAMDA partner).
  - `find(...)` returns the target entry of the catalogue (used by `search`/`resolve`).
- Produces (CLI): `_iso_row` for `basecol` prints `ID partner scheme levels T[K] year rec file title` (design §3.2); `ald list basecol HCN --all-versions` calls `list_sets(..., all_versions=True)` and marks old versions with `(old, see <newer id>)`.

- [ ] **Step 1: Write the failing tests** (`served` fixture as in `tests/test_cdms_backend.py:32`, serving `tests/data/basecol_web`):

```python
def test_catalogue(seeded_cache, served): ...   # CO+ -> molecule "CO+", slug "12C-16O_p"; HDO -> ("HDO", ""); electron not listed
def test_list_sets_hcn(seeded_cache, served): ... # current sets only; old version 116 absent for CO+, present with all_versions=True
def test_select_default_recommended(seeded_cache, served): ...  # HCN -> datasets {"242","245","156","189","210","345","525","526"} (329 p-H2O excluded)
def test_select_ids(seeded_cache, served): ...  # "345,526" -> two sets; "999" -> NotFoundError
def test_cli_list(seeded_cache, served, capsys): ...  # "ald list basecol CO+" shows "384", "e", "rotational", "100-10000"
```

- [ ] **Step 2: Run** — expected: fails.
- [ ] **Step 3: Implement** the backend methods and the CLI changes; register the backend; update the database list in `tests/test_api.py`.
- [ ] **Step 4: Run** the full suite — expected: pass.
- [ ] **Step 5: Ask the user, then commit** `Add the BASECOL backend: list and select collision sets`.

### Task 3: `basecol` backend — download, record, updates

**Files:**
- Modify: `src/astrolinedata/backends/basecol.py`, `src/astrolinedata/references.py` (add `Dubernet2024`, doi `10.1051/0004-6361/202348233`), `tests/test_basecol_backend.py`

**Interfaces:**
- Consumes: Task 2 `select` entries (`iso.extra["set"]`).
- Produces: `set_dir(iso) -> Path` = `<output_dir>/<molecule_dir>/<id>_<molecule_dirname(partner)>/` with `information.json`, `rates.txt`, `levels_target.txt`, `levels_collider.txt` (unchanged API texts); `download(iso, force=False, nu_range=None)` fetches missing files (all if `force`) with `polite_download(url, config.download_delay)`; `convert(iso, nu_range=None, smin=None) -> Path` writes the record `<set_dir>.json`: `base_metadata(iso)` + `database="basecol"`, `dataset=str(id)`, `database_version=version_date`, `basecol={**asdict(set), "directory": <name>, "urls": {...}, "date": now_iso()}`, `references=[reference("Dubernet2024")] + [dataset_reference(f"basecol{id}_{i}", doi, title) for doi]`, `files={"directory": <name>}`; no `.dat`/`.kv`. `check_updates() -> list[UpdateInfo]`: per downloaded set, `UpdateInfo` if the set is no longer current (remote `isLastVersion` false; `remote_version` = newer ID) or if the molecule has a current recommended LAMDA-partner set that is not downloaded. `api.download_all` (`--all`) refuses `basecol` with a `ValueError` ("download BASECOL sets per molecule").

- [ ] **Step 1: Write the failing tests:**

```python
def test_download_files(seeded_cache, served): ...       # api.download("CO+", database="basecol") -> CO_p/384_e/ with 4 files, CO_p/384_e.json; record dataset "384", partner "e"
def test_download_completes_partial(seeded_cache, served): ...  # delete rates.txt, download again -> only rates.txt requested
def test_download_cached(seeded_cache, served): ...       # second download: no request
def test_local_lists_sets(seeded_cache, served): ...      # api.local_species(...) contains the record
def test_check_updates(seeded_cache, served): ...         # served search marks 384 isLastVersion False -> one UpdateInfo
def test_references(seeded_cache, served): ...            # record references: Dubernet2024 + doi 10.1046/j.1365-8711.2001.04480.x
def test_download_all_refused(seeded_cache): ...          # api.download_all("basecol") -> ValueError
```

- [ ] **Step 2: Run** — expected: fails.
- [ ] **Step 3: Implement** `download`, `convert`, `check_updates`, the reference.
- [ ] **Step 4: Run** the full suite — expected: pass.
- [ ] **Step 5: Ask the user, then commit** `Download the original BASECOL files of the recommended sets`.

### Task 4: Readers for the BASECOL text files

**Files:**
- Create: `src/astrolinedata/basecol/files.py`, `tests/test_basecol_files.py`

**Interfaces:**
- Produces: dataclass `BasecolLevels(names: tuple[str, ...], energy: np.ndarray, quanta: list[tuple[float, ...]])` and `read_levels_text(text: str) -> BasecolLevels` (header line `Level Energy <names...>`; energies [cm-1]; level numbers must be 1..n in order; half-integers allowed). Dataclass `BasecolRates(temperatures: np.ndarray, initial: np.ndarray, final: np.ndarray, collider_initial: np.ndarray, collider_final: np.ndarray, rates: np.ndarray)` and `read_rates_text(text: str) -> BasecolRates` (temperature row after the `order :` line; rows `i f ic fc k(T)...`; counts checked against the header `number of temperatures` / `number of transitions`). Both raise `ValueError` with the line number on bad input.

- [ ] **Step 1: Write the failing tests:**

```python
def test_levels_co_plus(): ...   # levels_294.txt: names ("N",) or as in the file, energy[1] == 3.864, 5 levels
def test_levels_hcn_hf(): ...    # levels_423.txt: names ("J", "F"), quanta[2] == (1.0, 2.0)
def test_rates_co_plus(): ...    # rates_384.txt: temperatures [100, 500, 1000, 5000, 10000]; 20 rows; row 0 = (1, 2, 1, 1), rates[0, 0] == 3.8937e-06
def test_rates_bad_count(): ...  # header says 21 transitions, file has 20 -> ValueError
```

- [ ] **Step 2: Run** — expected: fails.  **Step 3: Implement.**  **Step 4: Run** — pass.
- [ ] **Step 5: Ask the user, then commit** `Read BASECOL level and rate files`.

### Task 5: CDMS — quantum-number names and dipole table

**Files:**
- Modify: `src/astrolinedata/spectro/catfile.py` (add `QNFMT_NAMES`, `quanta_names(qnfmt: int) -> tuple[str, ...] | None`), `src/astrolinedata/backends/catbackend.py:326-386` (store `quanta` in the `cdms` metadata), `src/astrolinedata/backends/cdms.py:164` (`dipole_factor` uses the table)
- Create: `src/astrolinedata/backends/cdms_dipoles.json` (`{}`; format `{"<tag>": {"mu": <D>, "reference": "<text>"}}`)
- Test: `tests/test_catfile.py`, `tests/test_cdms_backend.py`

**Interfaces:**
- Produces: `.json` of `--db cdms` has `cdms.quanta` (list of names, or `null` if the QNFMT is not in `QNFMT_NAMES`) and `cdms.qnfmt` (int). `QNFMT_NAMES` covers the linear cases (at least `101: ("J",)` CO, `112: ("N", "J")` CO+; the builder adds linear hyperfine formats from the CDMS documentation). With a table entry and `unit_dipole`, `dipole_factor` returns `(mu**2, [note naming mu and the reference])`.

- [ ] **Step 1: Write the failing tests:** `test_quanta_names` (101 → `("J",)`, 112 → `("N","J")`, 9999 → None); `test_cdms_json_quanta` (CO+ 28513 convert → `meta["cdms"]["quanta"] == ["N", "J"]`); `test_dipole_table` (monkeypatched table `{"28513": {"mu": 2.5, "reference": "test"}}` and a doc with `unit_dipole` → A scaled by 6.25, note contains "2.5").
- [ ] **Step 2: Run** — fails.  **Step 3: Implement.**  **Step 4: Run** full suite — pass.
- [ ] **Step 5: Ask the user, then commit** `Store CDMS quantum-number names; add a reviewed dipole table`.

### Task 6: `combine` — checks, matching, splitting

**Files:**
- Create: `src/astrolinedata/combine.py`, `tests/test_combine.py`

**Interfaces:**
- Consumes: `BasecolLevels`, `BasecolRates`, `read_*_text` (Task 4); the set record `.json` (Task 3); `cdms.quanta`, `cdms.unit_dipole`, `cdms.dipole_factor` (Task 5).
- Produces: `class CombineError(ValueError)`; dataclass `SetInput(record_path: Path, record: dict, levels: BasecolLevels, collider_levels: BasecolLevels, rates: BasecolRates)`; `read_set(spec: str | Path, molecule_dir: Path) -> SetInput` (`spec` = record `.json`, set directory, or BASECOL ID looked up as `<molecule_dir>/<id>_*.json`); dataclass `CombineReport(lines: list[str], warnings: list[str])`; `combine_data(cdms: LamdaData, cdms_meta: dict, sets: list[SetInput], *, split: str = "statistical", numax: float | None = None, all_levels: bool = False, allow_unit_dipole: bool = False) -> tuple[LamdaData, CombineReport]`. `LINEAR_CASES` (tuple of BASECOL case designations; at least `"dcs"`, `"ltcs"`; builder completes from the API).

Rules (in this order; each failure is a `CombineError` naming the set ID):
1. `cdms_meta` has no `cdms.quanta` → error "convert the CDMS entry again: ald download <molecule> --db cdms --force".
2. Partner: `partner_id` None → error; same ID twice → error with both IDs; ID 1 together with 2 or 3 → error.
3. `unit_dipole` true and `dipole_factor == 1` and not `allow_unit_dipole` → error.
4. `case` not in `LINEAR_CASES` → error. Element composition of the CDMS `iso_slug` (`species.slug_composition`) ≠ BASECOL target formula and charge → error; BASECOL slug known and ≠ CDMS slug → warning.
5. Match: BASECOL names must be a subset of the CDMS names (else error "BASECOL finer than CDMS"); each BASECOL level = group of CDMS levels with the same values of these names (|Δ| < 1e-6); empty group → error; equal names → 1:1. Energy warning per level if |E_BASECOL − Ē_group| > max(0.1, 0.01·Ē) with Ē the g-weighted mean of the group.
6. Rates: rows with `collider_initial == collider_final == 1`; none → error. A row is downward if Ē(initial) > Ē(final), or, if equal within 1e-9, if the initial BASECOL level number is larger. Pairs with only upward rows: downward by detailed balance, k↓ = k↑ · (G_l/G_u) · exp(1.4387769·(Ē_u − Ē_l)/T), G = Σ g of the group; note in the report. Both present: warning if max |k↓/k↓(db) − 1| > 0.05.
7. Split: for each downward pair (U, L), each u ∈ U, l ∈ L: k = k_UL · g_l / Σ_{l'∈L} g_l'; upper/lower of the written rate by CDMS energy, ties by CDMS level index (higher index = upper).
8. Levels: union of all groups (default); `all_levels` → all CDMS levels (warning: "N levels without collision rates"); `numax` → drop levels above it with their lines and rates (report the numbers). Renumber; keep lines between kept levels.
9. One `pylamda.CollisionSet` per set: `partner_id`, the BASECOL temperatures, `reference = f"BASECOL {id}: {first author} {year}, {doi}; statistical split (Faure & Lique 2012)"` (no split note for 1:1).

- [ ] **Step 1: Write the failing tests** (CDMS input: convert `tests/data/cdms_web/c028513.cat` as in `test_cdms_backend.py`; sets from `tests/data/basecol_web` written to a temp molecule dir by Task 3's download):

```python
def test_co_plus_statistical_matches_handmade(): ...  # rates equal (rtol 1e-4) to the e- block of /home/rab/MODELS/TEST_PYLAMDA/coplus/CO+_Lambda.dat
                                                      # for N<=4; skip if that file is missing (copy the needed block into tests/data first)
def test_split_sums_to_coarse_rate(): ...            # for each (u, L): sum over l of k == k_UL
def test_no_rates_inside_one_level(): ...            # no rate between (N=1,J=0.5) and (N=1,J=1.5)
def test_two_sets_same_partner(): ...                # 189 + 345 -> CombineError mentioning "189" and "345"
def test_h2_with_para(): ...                         # partner ids 1 and 2 -> CombineError
def test_basecol_finer(): ...                        # HCN hyperfine set vs CDMS with ("J",) -> CombineError "finer"
def test_equal_energies_hyperfine(): ...             # 1:1 J,F match with equal energies: every BASECOL downward row kept, upper = higher CDMS index on ties
def test_collider_level_missing(): ...               # rates with ic=fc=2 only -> CombineError
def test_upward_only_detailed_balance(): ...         # drop downward rows -> rates equal (rtol 1e-6) to the detailed-balance result
def test_detailed_balance_warning(): ...             # scale one downward row by 1.2 -> warning
def test_unit_dipole_stops(): ...                    # meta unit_dipole True, factor 1 -> CombineError; allow_unit_dipole=True -> ok
def test_old_cdms_json(): ...                        # no cdms.quanta -> CombineError containing "--db cdms --force"
def test_numax_and_all_levels(): ...                 # numax=10 drops levels/rates above; all_levels keeps all CDMS levels and warns
```

- [ ] **Step 2: Run** — fails.  **Step 3: Implement** `combine.py`.  **Step 4: Run** full suite — pass.
- [ ] **Step 5: Ask the user, then commit** `Combine CDMS levels and lines with BASECOL rates`.

### Task 7: Write the combined file; API and CLI

**Files:**
- Modify: `src/astrolinedata/combine.py` (add `write_combined`), `src/astrolinedata/api.py` (add `combine`, export it), `src/astrolinedata/cli.py` (new `combine` command), `src/astrolinedata/references.py` (add `Faure2012`, bibcode `2012MNRAS.425..740F`; take the DOI from ADS)
- Test: `tests/test_combine.py`, `tests/test_cli.py` (or the file where `add-partner` is tested)

**Interfaces:**
- Produces: `write_combined(data: LamdaData, report: CombineReport, cdms_path: Path, cdms_meta: dict, sets: list[SetInput], options: dict, output: Path) -> Path` (writes `.dat` with pylamda, `.json`, `.kv` like `api.add_partner`; `.json` = CDMS metadata + `dataset = "<cdms dataset>+basecol<id>-<id>"` + `combined = {"cdms_file", "cdms_tag", "cdms_version", "sets": [{"id", "version_date", "partner", "record"}], "split", "collider_level": "lowest", "numax", "all_levels", "warnings"}` + references: CDMS refs, `Dubernet2024`, set DOIs, `Faure2012` if split). `api.combine(cdms: str | os.PathLike, sets: list[str | os.PathLike], *, split: str = "statistical", numax: float | None = None, all_levels: bool = False, allow_unit_dipole: bool = False, output: str | os.PathLike | None = None, config: Config | None = None) -> Path`; default output `<output_dir>/combined/<molecule_dir>/<iso_slug>__cdms<tag>__basecol<ids sorted, "-">.dat`; the set molecule directory is `<output_dir>/basecol/<molecule_dir of the CDMS file>`.
- CLI: `ald combine CDMS_DAT SET [SET ...] [--split statistical] [--numax CM-1] [--all-levels] [--allow-unit-dipole] [-o OUT]`; prints the report lines, warnings (logger), and the output path; exit 2 on `CombineError`/`OSError`.

- [ ] **Step 1: Write the failing tests:** `test_write_combined` (files exist; `pylamda.read` of the `.dat` gives 1 partner `e`; `.json` `combined.sets[0].id == 384`; references contain `Dubernet2024` and `Faure2012`); `test_cli_combine` (`ald combine <cdms.dat> 384` exits 0 and prints the path; with an unknown ID exits 2 with "error:").
- [ ] **Step 2: Run** — fails.  **Step 3: Implement.**  **Step 4: Run** full suite and `ruff check src tests` — pass.
- [ ] **Step 5: Ask the user, then commit** `Add the combine command`.

### Task 8: Documentation

**Files:**
- Modify: `docs/nlte.rst` (BASECOL section; `combine` section with the flow of design §1 and the collider-level rule §3.4; the "recommended" finding), `docs/cli.rst` (if not generated), `docs/sources.md` (BASECOL API facts of design §2.1), `docs/design_basecol.md` (status: implemented; the two agreed deviations), `CHANGELOG.md` (Unreleased: Feature lines), `README.md` database list only if the user agrees (it has uncommitted user changes)

- [ ] **Step 1: Write the docs.**
- [ ] **Step 2: Run** `sphinx-build -q -W -b html docs docs/_build/html` — no warnings.
- [ ] **Step 3: Manual check** (network): `ald list basecol HCN`, `ald download CO+ --db basecol`, `ald download CO+ --db cdms --force`, `ald combine ~/astrolinedata/cdms/CO_p/<file>.dat 384`, then `pylamda check` on the result and `ald compare` with `/home/rab/MODELS/TEST_PYLAMDA/coplus/CO+_Lambda.dat`.
- [ ] **Step 4: Ask the user, then commit** `Document the BASECOL backend and combine`.
