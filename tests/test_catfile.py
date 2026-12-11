"""JPL/CDMS catalogue format (spectro.catfile) and species names (spectro.names)."""

from pathlib import Path

import pytest

from astrolinedata.spectro.catfile import (
    build_levels,
    cat_to_lamda,
    decode_qn,
    degeneracy_position,
    einstein_a,
    quanta_label,
    quanta_names,
    read_cat,
)
from astrolinedata.spectro.names import parse_species_name, split_state

DATA = Path(__file__).parent / "data"


def cat_line(freq, lgint, elo, gup, qnfmt, up, low, tag=99001) -> str:
    """One catalogue line in the fixed format (quantum numbers as coded integers)."""
    qn = "".join(f"{q:2d}" for q in up).ljust(12) + "".join(f"{q:2d}" for q in low).ljust(12)
    return f"{freq:13.4f}{0.01:8.4f}{lgint:8.4f}{2:2d}{elo:10.4f}{gup:3d}{tag:7d}{qnfmt:4d}" + qn


# ------------------------------------------------------------------ format
def test_decode_qn():
    assert [decode_qn(s) for s in (" 5", "12", "-3", "A0", "B5", "a0", "b5")] == [5, 12, -3, 100, 115, -10, -25]
    assert decode_qn("  ") is None
    with pytest.raises(ValueError):
        decode_qn("A ")


def test_degeneracy_position():
    # catdoc: MOD(Q,5) primary quantum numbers; more -> the last one gives the degeneracy
    assert degeneracy_position(101) == 0   # linear, J
    assert degeneracy_position(112) == 1   # linear 2Sigma, N J
    assert degeneracy_position(303) == 0   # asymmetric rotor N Ka Kc
    assert degeneracy_position(1404) == 0  # asymmetric rotor with v
    assert degeneracy_position(304) == 3   # asymmetric rotor N Ka Kc J


def test_read_cat_half_integers():
    lines = read_cat((DATA / "cdms_web" / "c028513.cat").read_text())
    assert len(lines) == 97 and {ln.qnfmt for ln in lines} == {112}
    first = lines[0]
    assert first.up == (1.0, 0.5) and first.low == (0.0, 0.5)  # J+1/2 written as 1
    assert first.freq == pytest.approx(117692.36) and first.gup == 2 and first.tag == -28513
    assert quanta_label(first.up) == "1_0.5"
    with pytest.raises(ValueError, match="catalogue line 1"):
        read_cat("not a catalogue line\n")


def test_levels_and_weights():
    lines = read_cat((DATA / "cdms_web" / "c028503.cat").read_text())  # CO, v=0
    levels = build_levels(lines)
    assert levels.quanta[0] == (0.0,) and levels.g[0] == 1  # J=0 is only a lower state
    assert list(levels.g[:4]) == [1, 3, 5, 7]
    assert levels.energy[1] == pytest.approx(3.845)


def test_lower_state_weights_follow_spin_symmetry():
    """ortho/para: a lower-only state gets the spin factor of the upper state of its line."""
    text = "\n".join([
        cat_line(1000.0, -3.0, 0.0, 3, 303, (1, 1, 1), (0, 0, 0)),     # para: g = 1 * 3
        cat_line(2000.0, -3.0, 20.0, 15, 303, (2, 1, 2), (1, 0, 1)),   # ortho: g = 3 * 5
    ])
    levels = build_levels(read_cat(text))
    g = {q: levels.g[i] for q, i in levels.index.items()}
    assert g[(0.0, 0.0, 0.0)] == 1 and g[(1.0, 0.0, 1.0)] == 9


def test_mixed_formats_not_supported():
    text = "\n".join([
        cat_line(1000.0, -3.0, 0.0, 3, 101, (1,), (0,)),
        cat_line(2000.0, -3.0, 5.0, 5, 102, (2, 2), (1, 1)),
    ])
    with pytest.raises(ValueError, match="mixes quantum number formats"):
        build_levels(read_cat(text))


def test_einstein_a():
    co = read_cat((DATA / "cdms_web" / "c028503.cat").read_text())
    assert einstein_a(co[0], 108.8651) == pytest.approx(7.203e-8, rel=2e-3)  # LAMDA co.dat: 7.203e-08
    # CO+ with the dipole moment of the hand-made file (2.5 D instead of CDMS's 2.61 D)
    cop = read_cat((DATA / "cdms_web" / "c028513.cat").read_text())
    assert einstein_a(cop[0], 212.7784, (2.5 / 2.61) ** 2) == pytest.approx(3.9534e-5, rel=2e-3)


def test_cat_to_lamda():
    lines = read_cat((DATA / "cdms_web" / "c028513.cat").read_text())
    data = cat_to_lamda(lines, "CO+", 28.0, 212.7784)
    assert (data.n_levels, data.n_lines, data.collisions) == (75, 97, [])
    assert data.level_quanta[:3] == ["0_0.5", "1_0.5", "1_1.5"]
    assert (data.line_up[0], data.line_low[0]) == (2, 1)
    assert data.line_freq[0] == pytest.approx(117.69236)
    limited = cat_to_lamda(lines, "CO+", 28.0, 212.7784, e_max=40.0)
    assert limited.n_levels == 9 and limited.level_energy.max() <= 40.0
    with pytest.raises(ValueError, match="no lines left"):
        cat_to_lamda(lines, "CO+", 28.0, 212.7784, e_max=1.0)


# ------------------------------------------------------------------ names
@pytest.mark.parametrize("name, molecule, slug, state", [
    ("CO, v=0", "CO", "12C-16O", "v=0"),
    ("C-13-O", "CO", "13C-16O", ""),
    ("CO+, v=0", "CO+", "12C-16O_p", "v=0"),
    ("HC-13-N-15, v2=1", "HCN", "1H-13C-15N", "v2=1"),
    ("HDO", "H2O", "1H-2H-16O", ""),
    ("D2CO-18", "H2CO", "2H2-12C-18O", ""),
    ("C-13-H3D", "CH4", "13C-1H3-2H", ""),
    ("CH3OH, vt=0", "CH3OH", "12C-1H3-16O-1H", "vt=0"),
    ("O-atom", "O", "16O", ""),
    ("C-13-+", "C+", "13C_p", ""),
    ("C-13-N-", "CN-", "13C-14N_m", ""),
    ("OH-", "OH-", "16O-1H_m", ""),
    ("c-C3H2", "c-C3H2", "", ""),
    ("HC(O)OH", "HC(O)OH", "", ""),
    ("AsH3, v=0", "AsH3", "", "v=0"),
    ("TiO, v=0", "TiO", "48Ti-16O", "v=0"),
])
def test_parse_species_name(name, molecule, slug, state):
    sp = parse_species_name(name)
    assert (sp.molecule, sp.iso_slug, sp.state) == (molecule, slug, state)


def test_split_state_jpl():
    assert split_state("SH v=0,1", " ") == ("SH", "v=0,1")
    assert parse_species_name("CO+", " ").iso_slug == "12C-16O_p"


def test_quanta_names():
    assert quanta_names(101) == ("J",)  # CO
    assert quanta_names(112) == ("N", "J")  # CO+
    assert quanta_names(9999) is None
