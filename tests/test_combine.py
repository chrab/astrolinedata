"""combine: CDMS levels and lines with BASECOL rates (checks, matching, splitting).

Inputs: the CDMS CO+ entry (tests/data/cdms_web) converted by the CDMS backend, the BASECOL
sets 384 (CO+ + e) and 526 (HCN + p-H2, hyperfine) downloaded by the BASECOL backend from the
stored responses, and synthetic CDMS data for HCN (no HCN CDMS entry is stored).
"""

from __future__ import annotations

import copy
import json
from dataclasses import replace
from decimal import Decimal
from pathlib import Path

import numpy as np
import pytest
from test_basecol_client import served  # noqa: F401  (fixture: serves tests/data/basecol_web)

import astrolinedata as ald
from astrolinedata.basecol.files import read_levels_text
from astrolinedata.combine import (
    LINEAR_CASES,
    CombineError,
    CombineReport,
    SetInput,
    combine_data,
    read_set,
)
from pylamda import LamdaData
from pylamda import read as read_lamda

DATA = Path(__file__).parent / "data"
C2 = 1.4387769  # hc/k [cm K]
FAURE_DOI = "10.1111/j.1365-2966.2012.21601.x"  # Faure & Lique 2012
ROUND_RTOL = 0.5 * 10 ** (1 - 5)  # rates are rounded to the 5 digits of the BASECOL sets 384 and 526


# ------------------------------------------------------------------ fixtures
@pytest.fixture
def cdms_web(monkeypatch):
    """Serve the CDMS entry files of tests/data/cdms_web (as test_cdms_backend.served)."""
    from astrolinedata.backends import catbackend, cdms

    def text_of(url, timeout=None):
        return (DATA / "cdms_web" / url.rsplit("/", 1)[1]).read_text(encoding="utf-8")

    class Response:
        def __init__(self, text):
            self.text, self.encoding, self.status_code = text, "utf-8", 200

        def raise_for_status(self):
            pass

    monkeypatch.setattr(cdms, "get_text", text_of)
    monkeypatch.setattr(catbackend.requests, "get", lambda url, timeout=None, headers=None: Response(text_of(url)))


@pytest.fixture
def co_plus(seeded_cache, served, cdms_web):  # noqa: F811
    """CDMS CO+ (LamdaData, metadata) and the BASECOL set 384 (CO+ + e) with its molecule directory."""
    (cdms_json,) = ald.download("CO+", database="cdms", config=seeded_cache)
    (record,) = ald.download("CO+", database="basecol", config=seeded_cache)
    meta = json.loads(cdms_json.read_text(encoding="utf-8"))
    data = read_lamda(cdms_json.with_suffix(".dat"))
    return data, meta, read_set("384", record.parent), record.parent


@pytest.fixture
def hcn_set(seeded_cache, served) -> SetInput:  # noqa: F811
    """The BASECOL set 526 (HCN + p-H2, hyperfine levels J, F)."""
    (record,) = ald.download("HCN", database="basecol", dataset="526", config=seeded_cache)
    return read_set(record)


def hcn_cdms(order=None, names=("J", "F"), offsets=None) -> tuple[LamdaData, dict]:
    """Synthetic CDMS data for HCN from the BASECOL hyperfine levels of set 526 (table 423).

    Energies are the BASECOL energies (all F of one J equal), plus ``offsets`` [cm-1];
    ``order``: indices of the BASECOL levels in the CDMS order (default: BASECOL order).
    """
    levels = read_levels_text((DATA / "basecol_web" / "levels_423.txt").read_text(encoding="utf-8"))
    order = list(range(len(levels.energy))) if order is None else list(order)
    if names == ("J", "F"):
        energy = (levels.energy + (0.0 if offsets is None else np.asarray(offsets)))[order]
        labels = [f"{levels.quanta[i][0]:g}_{levels.quanta[i][1]:g}" for i in order]
        g = np.array([2 * levels.quanta[i][1] + 1 for i in order])
    else:  # ("J",): one level per J, at the energy of its F levels
        js = sorted({q[0] for q in levels.quanta})
        labels = [f"{j:g}" for j in js]
        energy = np.array([levels.energy[[q[0] for q in levels.quanta].index(j)] for j in js])
        g = np.array([2 * j + 1 for j in js])
    data = LamdaData(
        molecule="HCN", mass=27.0, level_energy=energy, level_g=g.astype(float), level_quanta=labels,
        line_up=np.zeros(0, dtype=int), line_low=np.zeros(0, dtype=int), line_a=np.zeros(0),
        line_freq=np.zeros(0), line_eup=np.zeros(0),
    )
    meta = {"database": "cdms", "molecule": "HCN", "isotopologue": "1H-12C-14N", "dataset": "c027501",
            "cdms": {"tag": 27501, "version": "1", "qnfmt": 1404 if len(names) == 2 else 101,
                     "quanta": list(names), "unit_dipole": False, "dipole_factor": 1.0}}
    return data, meta


def rate_dict(data: LamdaData, partner: int = 0) -> dict[tuple[str, str], np.ndarray]:
    """Rates by (upper label, lower label)."""
    c = data.collisions[partner]
    q = data.level_quanta
    return {(q[u - 1], q[lo - 1]): c.rates[k] for k, (u, lo) in enumerate(zip(c.up, c.low))}


def coarse_rates(s: SetInput) -> dict[tuple[int, int], np.ndarray]:
    """BASECOL rates (collider level 1) by (initial, final) level number."""
    r = s.rates
    keep = (r.collider_initial == 1) & (r.collider_final == 1)
    return {(int(i), int(f)): r.rates[k] for k, (i, f) in enumerate(zip(r.initial, r.final)) if keep[k]}


def with_rates(s: SetInput, keep: np.ndarray, scale: dict[int, float] | None = None,
               collider: int | None = None) -> SetInput:
    """A copy of a set input with only the rows ``keep`` (and scaled rows)."""
    r = s.rates
    rates = r.rates.copy()
    for row, factor in (scale or {}).items():
        rates[row] *= factor
    ci, cf = r.collider_initial.copy(), r.collider_final.copy()
    if collider is not None:
        ci[:], cf[:] = collider, collider
    new = replace(r, initial=r.initial[keep], final=r.final[keep], collider_initial=ci[keep],
                  collider_final=cf[keep], rates=rates[keep])
    return replace(s, rates=new)


def with_record(s: SetInput, **basecol) -> SetInput:
    """A copy of a set input with changed ``record["basecol"]`` entries."""
    record = copy.deepcopy(s.record)
    record["basecol"].update(basecol)
    if "id" in basecol:
        record["dataset"] = str(basecol["id"])
    return replace(s, record=record)


# ------------------------------------------------------------------ read_set
def test_read_set_specs(co_plus):
    _, _, s, mol_dir = co_plus
    assert isinstance(s, SetInput) and s.record["basecol"]["id"] == 384
    assert s.levels.names == ("N",) and len(s.levels.energy) == 5
    assert s.collider_levels.names == ("S",)
    assert s.rates.rates.shape == (20, 5)
    assert s.record_path == mol_dir / "384_e.json"
    assert read_set(mol_dir / "384_e.json").record_path == s.record_path
    assert read_set(mol_dir / "384_e").record_path == s.record_path
    assert read_set(384, mol_dir).record_path == s.record_path
    with pytest.raises(CombineError, match="999"):
        read_set("999", mol_dir)
    (mol_dir / "384_e" / "rates.txt").unlink()
    with pytest.raises(CombineError, match="rates.txt.*download"):
        read_set("384", mol_dir)


# ------------------------------------------------------------------ CO+ (N -> N, J)
def test_co_plus_statistical_matches_handmade(co_plus):
    cdms, meta, s, _ = co_plus
    data, report = combine_data(cdms, meta, [s])
    assert isinstance(report, CombineReport)
    hand = read_lamda(DATA / "coplus_handmade_e.dat")
    assert data.level_quanta == hand.level_quanta  # N <= 4: the 9 levels with rates
    assert np.allclose(data.level_g, hand.level_g)
    (c,) = data.collisions
    assert c.partner_id == 4 and np.array_equal(c.temperatures, hand.collisions[0].temperatures)
    ours, theirs = rate_dict(data), rate_dict(hand)
    assert set(ours) == set(theirs) and len(ours) == 32
    for key, k in theirs.items():
        np.testing.assert_allclose(ours[key], k, rtol=1e-4, err_msg=str(key))
    assert c.reference.startswith("BASECOL 384: Faure 2001, doi:10.1046/j.1365-8711.2001.04480.x")
    assert c.reference.endswith("statistical split (Faure & Lique 2012, doi:10.1111/j.1365-2966.2012.21601.x)")
    text = "\n".join(report.lines)
    assert "N, J" in text and "CDMS QNFMT 112" in text


def test_split_sums_to_coarse_rate(co_plus):
    cdms, meta, s, _ = co_plus
    data, _ = combine_data(cdms, meta, [s])
    c = data.collisions[0]
    n_of = [int(q.split("_")[0]) for q in data.level_quanta]  # N of each kept level
    for (i, f), k in coarse_rates(s).items():
        if i <= f:  # upward rows
            continue
        for u in [x for x in range(data.n_levels) if n_of[x] == i - 1]:
            rows = [r for r in range(c.n_transitions) if c.up[r] == u + 1 and n_of[c.low[r] - 1] == f - 1]
            assert rows, (i, f, u)
            np.testing.assert_allclose(c.rates[rows].sum(axis=0), k, rtol=ROUND_RTOL)


def sig_digits(value: float) -> int:
    """Number of significant digits of a float as ``repr`` writes it."""
    digits = "".join(str(d) for d in Decimal(repr(value)).as_tuple().digits).rstrip("0")
    return max(len(digits), 1)


def test_rates_rounded_to_basecol_digits(co_plus, tmp_path):
    from astrolinedata.combine import write_combined

    cdms, meta, s, mol_dir = co_plus
    assert s.rates.digits == 5
    data, report = combine_data(cdms, meta, [s])
    (c,) = data.collisions
    assert max(sig_digits(float(k)) for k in c.rates.ravel()) <= 5
    assert any("rates rounded to 5 significant digits (as in BASECOL 384)" in ln for ln in report.lines)
    assert any("rounded to 5 significant digits" in n for n in data.notes)
    options = {"split": "statistical", "numax": None, "all_levels": False, "cdms_quanta": None}
    out = write_combined(data, report, cdms_dat(mol_dir), meta, [s], options, tmp_path / "co.dat")
    text = out.read_text(encoding="utf-8")
    rate_lines = text.split("!TRANS + UP + LOW + COLLRATES", 1)[1].splitlines()[1:]
    tokens = [t for ln in rate_lines if ln.strip() and not ln.lstrip().startswith("!") for t in ln.split()[3:]]
    assert tokens and all(len(t.split("e")[0].replace(".", "").lstrip("0")) <= 5 for t in tokens)
    assert "000000000" not in "".join(tokens)  # no 17-digit padding
    j = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))
    assert j["combined"]["sets"][0]["digits"] == 5


def test_no_rates_inside_one_level(co_plus):
    cdms, meta, s, _ = co_plus
    data, _ = combine_data(cdms, meta, [s])
    rates = rate_dict(data)
    assert ("1_1.5", "1_0.5") not in rates and ("1_0.5", "1_1.5") not in rates
    for up, low in rates:
        assert up.split("_")[0] != low.split("_")[0]


def test_energy_warning(co_plus):
    """BASECOL CO+ energies are theoretical (N=4: 38.64 cm-1, CDMS 39.35): a warning per level."""
    cdms, meta, s, _ = co_plus
    _, report = combine_data(cdms, meta, [s])
    energy = [w for w in report.warnings if "energy" in w]
    assert any("384" in w and "N=4" in w for w in energy)
    assert not any("N=1" in w for w in energy)  # 3.864 vs 3.935: within 0.1 cm-1


def test_upward_only_detailed_balance(co_plus):
    cdms, meta, s, _ = co_plus
    up_only = with_rates(s, s.rates.initial < s.rates.final)
    data, report = combine_data(cdms, meta, [up_only])
    ref, _ = combine_data(cdms, meta, [s])
    assert any("detailed balance" in ln for ln in report.lines)
    # the expected rates: downward from upward with the CDMS energies and weights
    t = s.rates.temperatures
    e, g = cdms.level_energy, cdms.level_g
    groups = {n: [i for i, q in enumerate(cdms.level_quanta) if int(q.split("_")[0]) == n] for n in range(5)}
    big_g = {n: g[idx].sum() for n, idx in groups.items()}
    e_bar = {n: (g[idx] * e[idx]).sum() / big_g[n] for n, idx in groups.items()}
    ours = rate_dict(data)
    assert set(ours) == set(rate_dict(ref))
    for (i, f), k_up in coarse_rates(s).items():
        if i >= f:
            continue
        lo, hi = i - 1, f - 1  # N of the lower and upper BASECOL level
        k_down = k_up * big_g[lo] / big_g[hi] * np.exp(C2 * (e_bar[hi] - e_bar[lo]) / t)
        for u in groups[hi]:
            for low in groups[lo]:
                key = (cdms.level_quanta[u], cdms.level_quanta[low])
                np.testing.assert_allclose(ours[key], k_down * g[low] / big_g[lo], rtol=ROUND_RTOL)


def test_detailed_balance_warning(co_plus):
    cdms, meta, s, _ = co_plus
    _, report = combine_data(cdms, meta, [s])
    assert not any("detailed balance" in w for w in report.warnings)
    row = int(np.flatnonzero((s.rates.initial == 3) & (s.rates.final == 2))[0])
    _, report = combine_data(cdms, meta, [with_rates(s, np.ones(len(s.rates.initial), bool), {row: 1.2})])
    assert any("detailed balance" in w and "384" in w for w in report.warnings)


def _zero_upward(s: SetInput) -> SetInput:
    """Set 384 with zero upward rates: 1 -> 2 at the first temperature, 1 -> 3 at all."""
    r = s.rates
    rates = r.rates.copy()
    rates[np.flatnonzero((r.initial == 1) & (r.final == 2))[0], 0] = 0.0
    rates[np.flatnonzero((r.initial == 1) & (r.final == 3))[0], :] = 0.0
    return replace(s, rates=replace(r, rates=rates))


def test_upward_only_zero_rates_warning(co_plus):
    """Upward-only set with k(up) = 0: the downward rate is 0 there, and a warning says so."""
    cdms, meta, s, _ = co_plus
    zero = _zero_upward(s)
    data, report = combine_data(cdms, meta, [with_rates(zero, zero.rates.initial < zero.rates.final)])
    n_t = len(s.rates.temperatures)
    (warning,) = [w for w in report.warnings if "upward rate is 0" in w]
    assert "384" in warning and f"{1 + n_t} " in warning  # 1 point of 1 -> 2, all points of 1 -> 3
    assert "1 level pair" in warning and "all temperatures" in warning
    rates = rate_dict(data)
    for up in ("1_0.5", "1_1.5"):  # N = 1 -> 0: 0 at the first temperature only
        assert rates[(up, "0_0.5")][0] == 0 and np.all(rates[(up, "0_0.5")][1:] > 0)
    for up in ("2_1.5", "2_2.5"):  # N = 2 -> 0: no data at any temperature
        assert np.all(rates[(up, "0_0.5")] == 0)


def test_zero_upward_rate_not_checked(co_plus):
    """Both directions given, k(up) = 0 where k(down) > 0: no 'inf' deviation; the points
    are not checked and the report says how many."""
    cdms, meta, s, _ = co_plus
    _, report = combine_data(cdms, meta, [_zero_upward(s)])
    assert not any("inf" in w for w in report.warnings)
    assert not any("detailed balance" in w for w in report.warnings)
    n_t = len(s.rates.temperatures)
    assert any("384" in ln and f"{1 + n_t} " in ln and "not checked" in ln for ln in report.lines)


def test_numax_and_all_levels(co_plus):
    cdms, meta, s, _ = co_plus
    data, report = combine_data(cdms, meta, [s], numax=10.0)
    assert data.n_levels == 3 and data.level_quanta == ["0_0.5", "1_0.5", "1_1.5"]
    assert data.collisions[0].n_transitions == 2
    assert set(zip(data.collisions[0].up, data.collisions[0].low)) == {(2, 1), (3, 1)}
    assert np.all(data.line_up <= 3) and np.all(data.line_low <= 3) and data.n_lines >= 1
    text = "\n".join(report.lines)
    assert "numax" in text and "30" in text  # 30 rates dropped
    data, report = combine_data(cdms, meta, [s], all_levels=True)
    assert data.n_levels == cdms.n_levels and data.n_lines == cdms.n_lines
    assert any(f"{cdms.n_levels - 9} levels without collision rates" in w for w in report.warnings)
    assert data.collisions[0].n_transitions == 32
    # renumbering keeps the lines between kept levels
    data, _ = combine_data(cdms, meta, [s])
    assert data.n_levels == 9
    kept = [(u, lo) for u, lo in zip(cdms.line_up, cdms.line_low) if u <= 9 and lo <= 9]
    assert list(zip(data.line_up, data.line_low)) == kept


def test_old_cdms_json(co_plus):
    cdms, meta, s, _ = co_plus
    old = copy.deepcopy(meta)
    del old["cdms"]["quanta"]
    with pytest.raises(CombineError, match="ald download CO\\+ --db cdms --force"):
        combine_data(cdms, old, [s])
    old["cdms"]["quanta"] = None
    with pytest.raises(CombineError, match="--db cdms --force"):
        combine_data(cdms, old, [s])
    with pytest.raises(CombineError, match="--db cdms --force"):
        combine_data(cdms, {}, [s])  # a .dat without .json


def test_fine_structure_spread_passes(co_plus):
    """CO+ N -> (N, J) doublets: the energy spread of each group is far below half the gap
    to the nearest other BASECOL level, so combine accepts them."""
    cdms, meta, s, _ = co_plus
    n_of = np.array([int(q.split("_")[0]) for q in cdms.level_quanta])
    e_b = s.levels.energy
    ratios = []
    for b, (n,) in enumerate(s.levels.quanta):
        group = cdms.level_energy[n_of == n]
        half_gap = min(abs(e_b[b] - e_b[o]) for o in range(len(e_b)) if o != b) / 2
        ratios.append((group.max() - group.min()) / half_gap)
    assert max(ratios) < 0.05
    combine_data(cdms, meta, [s])  # no error


def test_extra_cdms_quantum_merges_states(co_plus):
    """CDMS (v, N) with v = 0 and v = 1, BASECOL N only: one 'N' group would hold v = 0 and
    v = 1 levels (rotational rates split into vibrationally excited levels): stop."""
    _, meta, s, _ = co_plus
    e_rot = s.levels.energy
    labels = [f"{v}_{n:g}" for v in (0, 1) for (n,) in s.levels.quanta]
    energy = np.concatenate([e_rot, 2200.0 + e_rot])
    g = np.array([2 * n + 1 for _ in (0, 1) for (n,) in s.levels.quanta], dtype=float)
    cdms = LamdaData(
        molecule="CO+", mass=28.0, level_energy=energy, level_g=g, level_quanta=labels,
        line_up=np.zeros(0, dtype=int), line_low=np.zeros(0, dtype=int), line_a=np.zeros(0),
        line_freq=np.zeros(0), line_eup=np.zeros(0))
    vmeta = copy.deepcopy(meta)
    vmeta["cdms"]["quanta"] = ["v", "N"]
    with pytest.raises(CombineError, match=r"384.*level 1 \(N=0\).*spread 2200.*--cdms-quanta"):
        combine_data(cdms, vmeta, [s])
    with pytest.raises(CombineError, match="spread"):
        combine_data(cdms, meta, [s], cdms_quanta=("v", "N"))


def test_cdms_quanta_override(co_plus):
    cdms, meta, s, _ = co_plus
    old = copy.deepcopy(meta)
    old["cdms"]["quanta"] = None
    data, report = combine_data(cdms, old, [s], cdms_quanta=("N", "J"))
    assert data.collisions[0].n_transitions == 32
    assert any("--cdms-quanta" in ln and "N, J" in ln for ln in report.lines)
    # the override replaces the stored names: J, F does not contain N
    with pytest.raises(CombineError, match="--cdms-quanta"):
        combine_data(cdms, meta, [s], cdms_quanta=("J", "F"))
    with pytest.raises(CombineError, match="--cdms-quanta"):  # wrong number of names
        combine_data(cdms, meta, [s], cdms_quanta=("N",))


def test_unit_dipole_stops(co_plus):
    cdms, meta, s, _ = co_plus
    unit = copy.deepcopy(meta)
    unit["cdms"].update(unit_dipole=True, dipole_factor=1.0)
    with pytest.raises(CombineError, match="unit dipole.*--allow-unit-dipole"):
        combine_data(cdms, unit, [s])
    data, report = combine_data(cdms, unit, [s], allow_unit_dipole=True)
    assert data.collisions and any("unit dipole" in w for w in report.warnings)
    unit["cdms"]["dipole_factor"] = 6.25  # fixed with the dipole table
    combine_data(cdms, unit, [s])


def test_target_checks(co_plus):
    cdms, meta, s, _ = co_plus
    assert "dcs" in LINEAR_CASES and "ltcs" in LINEAR_CASES and "hundb" in LINEAR_CASES
    with pytest.raises(CombineError, match="384.*asymcs"):
        combine_data(cdms, meta, [with_record(s, case="asymcs")])
    other = copy.deepcopy(meta)
    other["isotopologue"] = "1H-12C-14N"
    with pytest.raises(CombineError, match="384.*CO\\+"):
        combine_data(cdms, other, [s])
    other["isotopologue"] = "12C-16O"  # neutral CO: the charge differs
    with pytest.raises(CombineError, match="384"):
        combine_data(cdms, other, [s])
    other["isotopologue"] = "13C-16O_p"  # same molecule, other isotopologue: warning
    _, report = combine_data(cdms, other, [s])
    assert any("13C-16O_p" in w and "12C-16O_p" in w for w in report.warnings)


def test_split_option(co_plus):
    cdms, meta, s, _ = co_plus
    with pytest.raises(CombineError, match="split"):
        combine_data(cdms, meta, [s], split="copy")
    with pytest.raises(CombineError, match="set"):
        combine_data(cdms, meta, [])


# ------------------------------------------------------------------ partners
def test_two_sets_same_partner(hcn_set):
    cdms, meta = hcn_cdms()
    a, b = with_record(hcn_set, id=189), with_record(hcn_set, id=345)
    with pytest.raises(CombineError, match=r"(189.*345|345.*189)"):
        combine_data(cdms, meta, [a, b])


def test_h2_with_para(hcn_set):
    cdms, meta = hcn_cdms()
    h2 = with_record(hcn_set, id=999, partner="H2", partner_id=1)
    with pytest.raises(CombineError, match="H2"):
        combine_data(cdms, meta, [h2, hcn_set])


def test_partner_not_lamda(hcn_set):
    cdms, meta = hcn_cdms()
    with pytest.raises(CombineError, match="526.*H2O"):
        combine_data(cdms, meta, [with_record(hcn_set, partner="H2O", partner_id=None)])


@pytest.mark.parametrize("collider", [2, 0])  # p-H2 j=2 only, or no collider level 1 (ic = 0)
def test_collider_level_missing(hcn_set, collider):
    cdms, meta = hcn_cdms()
    only2 = with_rates(hcn_set, np.ones(len(hcn_set.rates.initial), bool), collider=collider)
    with pytest.raises(CombineError, match="526.*collider level 1"):
        combine_data(cdms, meta, [only2])


# ------------------------------------------------------------------ HCN (J, F)
def test_basecol_finer(hcn_set):
    cdms, meta = hcn_cdms(names=("J",))
    with pytest.raises(CombineError, match="finer.*--cdms-quanta"):
        combine_data(cdms, meta, [hcn_set])


def test_equal_energies_hyperfine(hcn_set):
    """1:1 match (J, F), all F of one J at the same energy: every downward row is kept."""
    cdms, meta = hcn_cdms()
    data, report = combine_data(cdms, meta, [hcn_set])
    (c,) = data.collisions
    assert c.partner_id == 2 and "statistical split" not in c.reference
    rows = coarse_rates(hcn_set)
    assert all(i > f for i, f in rows)  # set 526 has downward rows only
    # level k of the output = BASECOL level k (same order; the rates use levels 1-9)
    assert data.n_levels == 9
    got = {(int(u), int(lo)): c.rates[k] for k, (u, lo) in enumerate(zip(c.up, c.low))}
    assert set(got) == set(rows)  # none dropped, none reversed: upper = higher CDMS index
    for key, k in rows.items():
        np.testing.assert_array_equal(got[key], k)
    assert report.warnings == []  # no energy, detailed-balance or order warning


def test_equal_energies_cdms_order_differs(hcn_set):
    """Equal energies, CDMS order reversed within each J: the upper level is the higher CDMS
    index; the rate is converted to that direction (detailed balance, g ratio) with a warning."""
    levels = hcn_set.levels
    n = len(levels.energy)
    order = []
    for j in sorted({q[0] for q in levels.quanta}):
        order += [i for i in range(n) if levels.quanta[i][0] == j][::-1]
    cdms, meta = hcn_cdms(order=order)
    data, report = combine_data(cdms, meta, [hcn_set])
    (c,) = data.collisions
    pos = {b: k for k, b in enumerate(order)}  # BASECOL index -> CDMS index (0-based)
    # by CDMS level number (the output is renumbered: only levels with rates)
    old = [cdms.level_quanta.index(q) + 1 for q in data.level_quanta]
    got = {(old[u - 1], old[lo - 1]): c.rates[k] for k, (u, lo) in enumerate(zip(c.up, c.low))}
    rows = coarse_rates(hcn_set)
    assert len(got) == len(rows)
    n_reversed = 0
    for (i, f), k in rows.items():
        a, b = pos[i - 1] + 1, pos[f - 1] + 1
        assert a != b
        if a > b:
            np.testing.assert_array_equal(got[(a, b)], k)
        else:  # same energy, CDMS order differs: k(b -> a) = k(a -> b) * g_a / g_b
            n_reversed += 1
            np.testing.assert_allclose(got[(b, a)], k * cdms.level_g[a - 1] / cdms.level_g[b - 1], rtol=ROUND_RTOL)
    assert n_reversed > 0
    assert any("526" in w and str(n_reversed) in w and "order" in w for w in report.warnings)


def test_hyperfine_split_from_rotational(hcn_set):
    """BASECOL J only (hyperfine set collapsed to J), CDMS J, F: statistical split over F'."""
    levels = hcn_set.levels
    js = sorted({q[0] for q in levels.quanta})
    first = {j: [q[0] for q in levels.quanta].index(j) for j in js}
    coarse_levels = replace(levels, names=("J",), energy=levels.energy[[first[j] for j in js]],
                            quanta=[(j,) for j in js])
    to_j = {i + 1: js.index(levels.quanta[i][0]) + 1 for i in range(len(levels.energy))}
    r = hcn_set.rates
    # one row per (J, J') pair with J > J': the rows from the first F of J to the first F of J'
    pairs: dict[tuple[int, int], np.ndarray] = {}
    for k, (i, f) in enumerate(zip(r.initial, r.final)):
        key = (to_j[int(i)], to_j[int(f)])
        if key[0] > key[1] and key not in pairs:
            pairs[key] = r.rates[k]
    keys = sorted(pairs)
    rates = replace(r, initial=np.array([a for a, _ in keys]), final=np.array([b for _, b in keys]),
                    collider_initial=np.ones(len(keys), int), collider_final=np.ones(len(keys), int),
                    rates=np.array([pairs[key] for key in keys]))
    coarse = replace(hcn_set, levels=coarse_levels, rates=rates)
    cdms, meta = hcn_cdms(offsets=np.linspace(0, 1e-4, len(levels.energy)))
    data, report = combine_data(cdms, meta, [coarse])
    (c,) = data.collisions
    assert "statistical split (Faure & Lique 2012, doi:10.1111/j.1365-2966.2012.21601.x)" in c.reference
    j_of = [float(q.split("_")[0]) for q in data.level_quanta]
    g = data.level_g
    for (a, b), k in pairs.items():
        ja, jb = js[a - 1], js[b - 1]
        lows = [x for x in range(data.n_levels) if j_of[x] == jb]
        for u in [x for x in range(data.n_levels) if j_of[x] == ja]:
            for low in lows:
                (row,) = np.flatnonzero((c.up == u + 1) & (c.low == low + 1))
                np.testing.assert_allclose(c.rates[row], k * g[low] / g[lows].sum(), rtol=ROUND_RTOL)
    # no rates between two F of one J
    assert all(j_of[u - 1] != j_of[lo - 1] for u, lo in zip(c.up, c.low))


def test_downward_by_cdms_energy_not_basecol_number(co_plus):
    """BASECOL levels in another order (N = 2 first): same rates, downward by the CDMS energies."""
    cdms, meta, s, _ = co_plus
    perm = [2, 0, 1, 3, 4]  # new level k is old level perm[k] (0-based)
    old_to_new = {old + 1: new + 1 for new, old in enumerate(perm)}
    levels = replace(s.levels, energy=s.levels.energy[perm], quanta=[s.levels.quanta[i] for i in perm])
    rates = replace(s.rates, initial=np.array([old_to_new[int(i)] for i in s.rates.initial]),
                    final=np.array([old_to_new[int(f)] for f in s.rates.final]))
    data, _ = combine_data(cdms, meta, [replace(s, levels=levels, rates=rates)])
    ref, _ = combine_data(cdms, meta, [s])
    assert rate_dict(data).keys() == rate_dict(ref).keys()
    for key, k in rate_dict(ref).items():
        np.testing.assert_array_equal(rate_dict(data)[key], k)


def test_levels_without_rates(hcn_set):
    """Table 423 has 34 levels, the stored rates of 526 use levels 1-9 only: the default output
    keeps the 9 levels with rates; all_levels keeps all 34 and warns about the other 25."""
    used = set(hcn_set.rates.initial.tolist()) | set(hcn_set.rates.final.tolist())
    assert len(hcn_set.levels.energy) == 34 and used == set(range(1, 10))  # the premise
    cdms, meta = hcn_cdms()
    data, report = combine_data(cdms, meta, [hcn_set])
    assert data.n_levels == 9 and data.level_quanta == cdms.level_quanta[:9]
    assert not any("without collision rates" in w for w in report.warnings)
    data, report = combine_data(cdms, meta, [hcn_set], all_levels=True)
    assert data.n_levels == 34 and data.collisions[0].n_transitions == 30
    assert any("25 levels without collision rates" in w for w in report.warnings)


def test_partner_id_and_dipole_factor_types(co_plus):
    """A partner ID stored as a string counts as the same partner; dipole_factor null is 1."""
    cdms, meta, s, _ = co_plus
    with pytest.raises(CombineError, match="384.*385|same collision partner"):
        combine_data(cdms, meta, [s, with_record(s, id=385, partner_id="4")])
    unit = copy.deepcopy(meta)
    unit["cdms"].update(unit_dipole=True, dipole_factor=None)
    with pytest.raises(CombineError, match="--allow-unit-dipole"):
        combine_data(cdms, unit, [s])


# ------------------------------------------------------------------ writing, API, CLI
def cdms_dat(mol_dir: Path) -> Path:
    """The CDMS CO+ ``.dat`` written next to the downloaded sets (``<out>/cdms/CO_p``)."""
    return mol_dir.parent.parent / "cdms" / "CO_p" / "12C-16O_p__c028513.dat"


def test_write_combined(co_plus, tmp_path):
    from astrolinedata.combine import write_combined
    from astrolinedata.metadata import read_kv

    cdms, meta, s, mol_dir = co_plus
    data, report = combine_data(cdms, meta, [s])
    options = {"split": "statistical", "numax": None, "all_levels": False, "cdms_quanta": None}
    out = write_combined(data, report, cdms_dat(mol_dir), meta, [s], options, tmp_path / "sub" / "co.dat")
    assert out == tmp_path / "sub" / "co.dat"
    assert all(out.with_suffix(f".{e}").is_file() for e in ("dat", "json", "kv"))
    back = read_lamda(out)
    assert back.partners == ["e"] and back.collisions[0].n_transitions == 32
    j = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))
    assert j["dataset"] == "c028513+basecol384" and j["database"] == "cdms" and j["kind"] == "nlte"
    c = j["combined"]
    assert c["sets"] == [{"id": 384, "version_date": "2021-10-29", "partner": "e", "record": "384_e.json",
                          "collider_level": "e S=0.5", "digits": 5}]
    assert (c["cdms_file"], c["cdms_tag"], c["cdms_version"]) == ("12C-16O_p__c028513.dat", 28513, "2*")
    assert (c["split"], c["collider_level"], c["numax"], c["all_levels"]) == ("statistical", "lowest", None, False)
    assert c["cdms_quanta"] == {"names": ["N", "J"], "source": "CDMS QNFMT 112"}
    assert c["warnings"] == report.warnings
    keys = [r["key"] for r in j["references"]]
    assert keys[:2] == ["Muller2005", "Endres2016"]  # the CDMS references first
    assert {"Dubernet2024", "Faure2012"} <= set(keys) and len(keys) == len(set(keys))
    assert any(r.get("doi") == "10.1046/j.1365-8711.2001.04480.x" for r in j["references"])  # DOI of set 384
    faure = next(r for r in j["references"] if r["key"] == "Faure2012")
    assert faure["doi"] == "10.1111/j.1365-2966.2012.21601.x" and "statistical split" in faure["note"]
    assert j["files"] == {"dat": "co.dat", "json": "co.json", "kv": "co.kv"}
    # the partner line has the DOIs of set 384 and of the split reference
    partner_line = next(x for x in out.read_text(encoding="utf-8").splitlines() if "-- Ref: BASECOL 384" in x)
    assert f"doi:{FAURE_DOI}" in partner_line and "doi:10.1046/j.1365-8711.2001.04480.x" in partner_line
    assert [p["name"] for p in j["collision_partners"]] == ["e"]
    assert read_kv(out.with_suffix(".kv"))["partners"] == "e"
    assert str(tmp_path) not in out.read_text(encoding="utf-8")  # no local paths in the data file
    # the input metadata are not changed
    assert meta["dataset"] == "c028513" and "combined" not in meta


def test_write_combined_options(co_plus, tmp_path):
    """cdms_quanta (names and source), numax and all_levels are recorded; no Faure2012 without a split."""
    from astrolinedata.combine import write_combined

    cdms, meta, s, mol_dir = co_plus
    data, report = combine_data(cdms, meta, [s], numax=500.0, all_levels=True, cdms_quanta=("N", "J"))
    options = {"split": "statistical", "numax": 500.0, "all_levels": True, "cdms_quanta": ("N", "J")}
    out = write_combined(data, report, cdms_dat(mol_dir), meta, [s], options, tmp_path / "co.dat")
    c = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))["combined"]
    assert (c["numax"], c["all_levels"]) == (500.0, True)
    assert c["cdms_quanta"] == {"names": ["N", "J"], "source": "--cdms-quanta"}
    # no split: a rotational CDMS file (one level per N) with the same set
    plain = copy.deepcopy(data)
    for coll in plain.collisions:
        coll.reference = "BASECOL 384: Faure 2001"
    out2 = write_combined(plain, report, cdms_dat(mol_dir), meta, [s], options, tmp_path / "plain.dat")
    keys = [r["key"] for r in json.loads(out2.with_suffix(".json").read_text(encoding="utf-8"))["references"]]
    assert "Dubernet2024" in keys and "Faure2012" not in keys
    assert FAURE_DOI not in out2.read_text(encoding="utf-8")


def test_partner_reference_identifiers(co_plus, tmp_path):
    """pylamda finds both DOIs in the partner reference (the input of ``pylamda bib``)."""
    find_identifiers = pytest.importorskip("pylamda.references").find_identifiers
    cdms, meta, s, _ = co_plus
    data, _ = combine_data(cdms, meta, [s])
    ids = find_identifiers(data.collisions[0].reference)
    assert sorted(ids) == sorted([f"doi:{FAURE_DOI}", "doi:10.1046/j.1365-8711.2001.04480.x"])


def test_api_combine_default_output(co_plus, seeded_cache):
    _, _, _, mol_dir = co_plus
    cfg = seeded_cache
    assert callable(ald.combine) and not hasattr(ald.combine, "combine_data")  # the function, not combine.py
    out = ald.combine(cdms_dat(mol_dir), ["384"], config=cfg)
    assert out == cfg.output_dir / "combined" / "CO_p" / "12C-16O_p__cdms28513__basecol384.dat"
    assert read_lamda(out).partners == ["e"]
    j = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))
    assert j["combined"]["sets"][0]["id"] == 384
    # a second call does not overwrite the files silently
    with pytest.raises(FileExistsError, match="--force|force"):
        ald.combine(cdms_dat(mol_dir), ["384"], config=cfg)
    out.write_text("changed")
    with pytest.raises(FileExistsError):
        ald.combine(cdms_dat(mol_dir), [384], config=cfg)
    assert out.read_text() == "changed"
    assert ald.combine(cdms_dat(mol_dir), [384], config=cfg, force=True) == out
    assert read_lamda(out).partners == ["e"]
    # an explicit output is protected too
    target = cfg.output_dir / "x" / "co.dat"
    ald.combine(cdms_dat(mol_dir), ["384"], output=target, config=cfg)
    with pytest.raises(FileExistsError):
        ald.combine(cdms_dat(mol_dir), ["384"], output=target, config=cfg)
    with pytest.raises(ValueError, match="must differ"):
        ald.combine(cdms_dat(mol_dir), ["384"], output=cdms_dat(mol_dir), config=cfg, force=True)


@pytest.mark.parametrize("suffix", [".txt", ".json", ".kv", ""])
def test_api_combine_protects_cdms_files(co_plus, seeded_cache, suffix):
    """An output with the stem of the CDMS file would replace its .json and .kv: refused,
    also with force."""
    _, _, _, mol_dir = co_plus
    cdms = cdms_dat(mol_dir)
    before = {ext: cdms.with_suffix(ext).read_bytes() for ext in (".dat", ".json", ".kv")}
    with pytest.raises(ValueError, match="CDMS"):
        ald.combine(cdms, ["384"], output=cdms.with_suffix(suffix), config=seeded_cache, force=True)
    assert {ext: cdms.with_suffix(ext).read_bytes() for ext in before} == before
    assert not cdms.with_suffix(".txt").exists()


def test_cli_combine_protects_cdms_files(cli_env, capsys):
    from astrolinedata.cli import main

    cdms, _ = cli_env
    meta = cdms.with_suffix(".json").read_bytes()
    assert main(["combine", str(cdms), "384", "-o", str(cdms.with_suffix(".txt")), "--force"]) == 2
    assert "CDMS" in capsys.readouterr().err
    assert cdms.with_suffix(".json").read_bytes() == meta


def test_input_must_be_cdms(co_plus):
    """A LAMDA file or an earlier combined file is not a CDMS input (also with cdms_quanta)."""
    cdms, meta, s, _ = co_plus
    lamda = copy.deepcopy(meta)
    lamda["database"] = "lamda"
    with pytest.raises(CombineError, match="not a CDMS file.*lamda"):
        combine_data(cdms, lamda, [s], cdms_quanta=("N", "J"))
    done = copy.deepcopy(meta)
    done["combined"] = {"sets": [{"id": 384}]}
    with pytest.raises(CombineError, match="combined"):
        combine_data(cdms, done, [s], cdms_quanta=("N", "J"))


def test_collider_level_named(co_plus, hcn_set, tmp_path):
    """The collider level 1 is named (partner and quantum numbers) in the report and notes."""
    from astrolinedata.combine import write_combined

    cdms, meta, s, mol_dir = co_plus
    data, report = combine_data(cdms, meta, [s])
    assert any("collider level 1 (e S=0.5)" in ln for ln in report.lines)
    _, report = combine_data(*hcn_cdms(), [hcn_set])
    assert any("collider level 1 (p-H2 J=0)" in ln for ln in report.lines)
    out = write_combined(data, report, cdms_dat(mol_dir), meta, [s], {}, tmp_path / "co.dat")
    text = out.read_text(encoding="utf-8")
    assert "collider level 1 (e S=0.5)" in text
    assert "version 2021-10-29" in text  # BASECOL set version in the notes


def test_collider_level_1_not_lowest(co_plus):
    cdms, meta, s, _ = co_plus
    bad = replace(s.collider_levels, energy=np.array([5.0, 0.0]), quanta=[(1.5,), (0.5,)])
    with pytest.raises(CombineError, match="384.*collider level 1.*not the lowest"):
        combine_data(cdms, meta, [replace(s, collider_levels=bad)])
    empty = replace(s.collider_levels, energy=np.zeros(0), quanta=[])
    with pytest.raises(CombineError, match="384.*collider"):
        combine_data(cdms, meta, [replace(s, collider_levels=empty)])


def test_read_set_parse_error_hint(co_plus):
    _, _, _, mol_dir = co_plus
    (mol_dir / "384_e" / "rates.txt").write_text("<html><body>Error</body></html>", encoding="utf-8")
    with pytest.raises(CombineError, match="384.*--db basecol --dataset 384 --force"):
        read_set("384", mol_dir)


def test_api_combine_options_and_specs(co_plus, seeded_cache, caplog):
    import logging

    _, meta, s, mol_dir = co_plus
    cfg = seeded_cache
    cdms = cdms_dat(mol_dir)
    # a set given as record path, comma-separated text, numax / all_levels
    out = ald.combine(cdms, [s.record_path], numax=15.0, output=cfg.output_dir / "a.dat", config=cfg)
    assert read_lamda(out).n_levels == 5
    out = ald.combine(cdms, ["384,"], output=cfg.output_dir / "b.dat", config=cfg)
    assert read_lamda(out).partners == ["e"]
    with pytest.raises(CombineError, match="999"):
        ald.combine(cdms, ["999"], config=cfg, output=cfg.output_dir / "c.dat")
    assert not (cfg.output_dir / "c.dat").exists()  # nothing written on an error
    # the CDMS file without .json, and with old metadata (no names): the user decides
    bare = cfg.output_dir / "bare" / "co.dat"
    bare.parent.mkdir()
    bare.write_bytes(cdms.read_bytes())
    with pytest.raises(CombineError, match="co.json.*ald download.*--db cdms --force"):
        ald.combine(bare, ["384"], config=cfg)
    old = json.loads(cdms.with_suffix(".json").read_text(encoding="utf-8"))
    del old["cdms"]["quanta"]
    bare.with_suffix(".json").write_text(json.dumps(old), encoding="utf-8")
    with pytest.raises(CombineError, match="--db cdms --force"):
        ald.combine(bare, ["384"], config=cfg)
    out = ald.combine(bare, ["384"], cdms_quanta=("N", "J"), output=cfg.output_dir / "d.dat", config=cfg)
    c = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))["combined"]
    assert c["cdms_quanta"] == {"names": ["N", "J"], "source": "--cdms-quanta"}
    # warnings go to the logger
    unit = json.loads(cdms.with_suffix(".json").read_text(encoding="utf-8"))
    unit["cdms"].update(unit_dipole=True, dipole_factor=1.0)
    bare.with_suffix(".json").write_text(json.dumps(unit), encoding="utf-8")
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        ald.combine(bare, ["384"], allow_unit_dipole=True, output=cfg.output_dir / "e.dat", config=cfg)
    assert any("unit dipole" in r.getMessage() for r in caplog.records if r.levelno == logging.WARNING)


@pytest.fixture
def cli_env(co_plus, seeded_cache, monkeypatch):
    """Environment of the command line: the directories of the test configuration."""
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    return cdms_dat(co_plus[3]), seeded_cache


def test_cli_combine(cli_env, capsys):
    from astrolinedata.cli import main

    cdms, cfg = cli_env
    assert main(["combine", str(cdms), "384"]) == 0
    out = capsys.readouterr().out
    expected = cfg.output_dir / "combined" / "CO_p" / "12C-16O_p__cdms28513__basecol384.dat"
    assert expected.is_file() and out.strip().splitlines()[-1] == str(expected)
    assert "CDMS: CO+" in out and "BASECOL 384 (e)" in out  # the report lines
    # existing output: error, exit status 2; --force overwrites
    assert main(["combine", str(cdms), "384"]) == 2
    captured = capsys.readouterr()
    assert captured.err.startswith("error:") and "--force" in captured.err and captured.out == ""
    assert main(["combine", str(cdms), "384", "--force"]) == 0
    # unknown set
    assert main(["combine", str(cdms), "999", "-o", str(cfg.output_dir / "z.dat")]) == 2
    err = capsys.readouterr().err
    assert err.strip().splitlines()[-1].startswith("error:") and "999" in err
    assert not (cfg.output_dir / "z.dat").exists()


def test_cli_combine_options(cli_env, capsys, caplog):
    import logging

    from astrolinedata.cli import main

    cdms, cfg = cli_env
    out = cfg.output_dir / "co.dat"
    # a comma-separated argument is accepted; the same set twice is an error (one set per partner)
    assert main(["combine", str(cdms), "384,", "-o", str(out), "--numax", "500", "--cdms-quanta", "N,J"]) == 0
    c = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))["combined"]
    assert c["numax"] == 500.0 and c["cdms_quanta"] == {"names": ["N", "J"], "source": "--cdms-quanta"}
    capsys.readouterr()
    assert main(["combine", str(cdms), "384", "384", "-o", str(out), "--force"]) == 2
    assert "same collision partner" in capsys.readouterr().err
    assert main(["combine", str(cdms), "384", "--all-levels", "--cdms-quanta", "J,F", "-o", str(out),
                 "--force"]) == 2
    assert "--cdms-quanta" in capsys.readouterr().err
    # warnings are shown (logger at the default level, stderr), the report goes to stdout
    capsys.readouterr()
    meta_path = cdms.with_suffix(".json")
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    meta["isotopologue"] = "13C-16O_p"
    meta_path.write_text(json.dumps(meta), encoding="utf-8")
    with caplog.at_level(logging.INFO, logger="astrolinedata"):
        assert main(["combine", str(cdms), "384", "-o", str(out), "--force"]) == 0
    assert any(r.levelno == logging.WARNING and "13C-16O_p" in r.getMessage() for r in caplog.records)
    assert "warning" not in capsys.readouterr().out  # warnings are not mixed into the report


def test_set_specs_comma_or_space():
    """Set IDs separated by commas or by spaces give the same list of sets."""
    from astrolinedata.api import _set_specs

    assert _set_specs(["384,526"]) == ["384", "526"]
    assert _set_specs(["384", "526"]) == ["384", "526"]
    assert _set_specs(["384, 526", "", "17,"]) == ["384", "526", "17"]
    assert _set_specs([384, Path("/x/384_e.json")]) == ["384", Path("/x/384_e.json")]


# ------------------------------------------------------------------ references export
def test_export_references_includes_combined(co_plus, seeded_cache, tmp_path):
    """Without a database, the references of the combined files are exported too."""
    _, _, _, mol_dir = co_plus
    cfg = seeded_cache
    ald.combine(cdms_dat(mol_dir), ["384"], config=cfg)
    # a file that is not metadata (e.g. the review list of pylamda) is skipped
    (cfg.output_dir / "combined" / "CO_p" / "references_review.json").write_text("[]", encoding="utf-8")
    (cfg.output_dir / "combined" / "CO_p" / "broken.json").write_text("{", encoding="utf-8")

    out = tmp_path / "all.bib"
    n = ald.export_references(out, config=cfg)
    bib = out.read_text(encoding="utf-8")
    assert n >= 3 and "@article{Faure2012," in bib and "@article{Dubernet2024," in bib
    assert "Muller2005" in bib  # the CDMS references are still there once
    assert bib.count("@article{Muller2005,") == 1

    only = tmp_path / "combined.bib"
    assert ald.export_references(only, "combined", config=cfg) == n
    assert "@article{Faure2012," in only.read_text(encoding="utf-8")

    # a backend name selects only that backend: no combined files (unchanged behaviour)
    cdms_only = tmp_path / "cdms.bib"
    ald.export_references(cdms_only, "cdms", config=cfg)
    text = cdms_only.read_text(encoding="utf-8")
    assert "@article{Muller2005," in text and "Faure2012" not in text and "Dubernet2024" not in text
    both = tmp_path / "both.bib"
    assert ald.export_references(both, ["cdms", "combined"], config=cfg) == n


def test_export_references_without_combined_files(co_plus, seeded_cache, tmp_path):
    """No combined file: the default export is the export of the backends."""
    out = tmp_path / "all.bib"
    ald.export_references(out, config=seeded_cache)
    assert "Faure2012" not in out.read_text(encoding="utf-8")
    assert not ald.export_references(tmp_path / "none.bib", "combined", config=seeded_cache)
    assert not (tmp_path / "none.bib").exists()


def test_cli_refs_combined(cli_env, tmp_path, capsys):
    from astrolinedata.cli import main

    cdms, _ = cli_env
    assert main(["combine", str(cdms), "384"]) == 0
    out = tmp_path / "refs.bib"
    assert main(["refs", str(out)]) == 0
    bib = out.read_text(encoding="utf-8")
    assert "@article{Faure2012," in bib and "@article{Dubernet2024," in bib
    out_cdms = tmp_path / "cdms.bib"
    assert main(["refs", str(out_cdms), "--db", "cdms"]) == 0
    assert "Faure2012" not in out_cdms.read_text(encoding="utf-8")
    out_c = tmp_path / "c.bib"
    assert main(["refs", str(out_c), "--db", "combined"]) == 0
    assert "@article{Faure2012," in out_c.read_text(encoding="utf-8")
