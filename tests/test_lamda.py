"""LAMDA/RADEX files: reading (real LAMDA and EMAA files), writing, comparing."""

import dataclasses
import logging
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from astrolinedata.formats.lamda import (
    CollisionSet,
    LamdaData,
    add_partner,
    compare_lamda,
    partner_name,
    read_lamda,
    write_lamda,
)

DATA = Path(__file__).parent / "data"
LAMDA = DATA / "lamda"
EMAA_CO = DATA / "emaa" / "CO.Rotation.3d0e1a5c.radex"
ALL_FILES = sorted(LAMDA.glob("*.dat")) + [EMAA_CO]


def _same(a: LamdaData, b: LamdaData) -> bool:
    """All values equal (NaN = NaN), notes excepted."""
    arrays = ("level_energy", "level_g", "line_up", "line_low", "line_a", "line_freq", "line_eup")
    if any(not np.array_equal(getattr(a, n), getattr(b, n), equal_nan=True) for n in arrays):
        return False
    scalars = ("molecule", "mass", "level_quanta", "title", "dataset_doi", "level_type", "level_reference")
    if any(getattr(a, n) != getattr(b, n) for n in scalars) or len(a.collisions) != len(b.collisions):
        return False
    for c, d in zip(a.collisions, b.collisions):
        if (c.partner, c.partner_id, c.reference) != (d.partner, d.partner_id, d.reference):
            return False
        if not all(np.array_equal(getattr(c, n), getattr(d, n)) for n in ("temperatures", "up", "low", "rates")):
            return False
    return True


# ------------------------------------------------------------------- reading
def test_read_emaa_file():
    """EMAA: references in the file, partner IDs reused, so names decide."""
    d = read_lamda(EMAA_CO)
    assert (d.molecule, d.mass, d.n_levels, d.n_lines) == ("CO", 28.0, 14, 13)
    assert d.dataset_doi == "10.17178/EMAA_CO_Rotation_3d0e1a5c" and d.title == ""
    assert d.level_type == "ROTATION" and d.level_reference.startswith("CDMS (Oct. 2000) Müller")
    assert d.level_energy[1] == 3.845033 and d.level_g[1] == 3.0 and d.level_quanta[1] == "1"
    assert d.line_freq[0] == 115.2712018 and d.line_eup[0] == 5.532
    assert d.partners == ["p-H2O", "o-H2O", "p-H2", "o-H2", "CO"]
    assert [c.partner_id for c in d.collisions] == [2, 3, 2, 3, 5]  # IDs reused by EMAA
    p = d.partner("para-H2")
    assert p.reference == "Dagdigian MNRAS 514 2214 (2022) https://doi.org/10.1093/mnras/stac1430"
    assert p.rates.shape == (p.n_transitions, len(p.temperatures))
    refs = {(r["role"], r["partner"]): r["dois"] for r in d.references()}
    assert refs[("dataset", None)] == ["10.17178/EMAA_CO_Rotation_3d0e1a5c"]
    assert refs[("levels", None)] == ["10.1016/j.molstruc.2005.01.027"]
    assert refs[("collisions", "p-H2")] == ["10.1093/mnras/stac1430"]
    # by ID only, the H2O blocks would be taken for H2: the reason for partners="auto"
    assert read_lamda(EMAA_CO, partners="id").partners == ["p-H2", "o-H2", "p-H2", "o-H2", "H"]


def test_read_lamda_partners():
    """LAMDA: partner from the ID; ProDiMo-style ' + <partner> ! <ref>' lines give clean refs."""
    d = read_lamda(LAMDA / "catom.dat")
    assert d.partners == ["H", "e", "H+", "He", "p-H2", "o-H2"]
    assert d.partner("H").reference == "Launay & Roueff 1977"
    hcn = read_lamda(LAMDA / "hcn@hfs.dat")
    assert hcn.molecule == "HCN" and hcn.title.startswith("hyperfine structure up to J=8")
    assert hcn.level_quanta[:2] == ["00_01", "01_01"]
    # "1 H2 = HCN-pH2 collision data ...": LAMDA's ID (1 = H2) is what the format says
    assert hcn.partners == ["H2"] and hcn.collisions[0].reference.startswith("H2 = HCN-pH2")
    assert partner_name("Electrons") == "e" and partner_name("ortho-H2") == "o-H2"
    assert partner_name("CO2") is None


def test_read_quirks(caplog):
    """Counts decide (as in RADEX/ProDiMo); surplus values and blocks are reported."""
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        s = read_lamda(LAMDA / "s-h.dat")  # declares 20 temperatures, gives 25
    h = s.partner("H")
    assert len(h.temperatures) == 20 and h.rates.shape == (3, 20) and h.temperatures[-1] == 3000.0
    assert "more than the 20 declared temperatures" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        o = read_lamda(LAMDA / "oatom@lique.dat")  # declares 5 partners, holds 6 blocks
    assert len(o.collisions) == 5 and "e" not in o.partners
    assert any("O + e" in line for line in o.notes)
    assert "data lines after the last of the 5 declared" in caplog.text
    c = read_lamda(LAMDA / "c+.dat")  # old rates commented out after the data
    assert c.notes and all(line.lstrip().startswith("!") for line in c.notes if line.strip())
    oh = read_lamda(LAMDA / "oh.dat")
    assert oh.notes[0] == "!NOTES:"


def test_read_errors(tmp_path):
    bad = tmp_path / "short.dat"
    bad.write_text("!MOLECULE\nCO\n!WEIGHT\n28.0\n!NLEV\n3\n1 0.0 1.0\n2 3.8 3.0\n")
    with pytest.raises(ValueError, match="file ends before level 3"):
        read_lamda(bad)
    bad.write_text("!MOLECULE\nCO\n!WEIGHT\n28.0\n!NLEV\n2\n1 0.0 1.0\n3 3.8 3.0\n")
    with pytest.raises(ValueError, match="expected level 2"):
        read_lamda(bad)
    with pytest.raises(ValueError, match="partners must be"):
        read_lamda(EMAA_CO, partners="guess")


_PRODIMO_STYLE = """!MOLECULE
X
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
2
!LEVEL + ENERGIES(cm^-1) + WEIGHT
1 0.0 1.0
2 3.8 3.0
!NUMBER OF RADIATIVE TRANSITIONS
1
!TRANS + UP + LOW + EINSTEINA(s^-1)
1 2 1 7.2e-08
!NUMBER OF COLL PARTNERS
2
!COLLISIONS BETWEEN
{partner1}
{comment}
1
!NUMBER OF COLL TEMPS
1
!COLL TEMPS
100.0
!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)
1 2 1 1.0e-11
!COLLISIONS BETWEEN
2 X + He ! a reference
!NUMBER OF COLL TRANS
1
!NUMBER OF COLL TEMPS
1
!COLL TEMPS
100.0
!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)
1 2 1 2.0e-11
"""


def _prodimo_style(tmp_path: Path, partner1: str = "1 X + e ! a reference",
                   comment: str = "!NUMBER OF COLL TRANS") -> Path:
    path = tmp_path / "x.dat"
    path.write_text(_PRODIMO_STYLE.format(partner1=partner1, comment=comment))
    return path


@pytest.mark.parametrize("line", ["1 X + o-H2 !", "1 X + o-H2 !  ", "1 X + o-H2"])
def test_partner_name_without_reference(tmp_path, line):
    """'<target> + <partner> !' with nothing after the '!' still gives the name."""
    d = read_lamda(_prodimo_style(tmp_path, partner1=line), partners="name")
    assert d.partners == ["o-H2", "He"] and d.collisions[0].reference == ""
    assert read_lamda(tmp_path / "x.dat", partners="id").partners == ["H2", "p-H2"]


def test_partner_line_needs_id(tmp_path):
    """The LAMDA format requires the partner ID; a name alone is an error."""
    path = _prodimo_style(tmp_path, partner1="X + e- ! a reference")
    for mode in ("auto", "name", "id"):
        with pytest.raises(ValueError, match=r"x.dat: line 17: the collision partner line must start with the "
                                             r"partner ID .*'X \+ e- ! a reference'"):
            read_lamda(path, partners=mode)


def test_comment_line_without_mark(tmp_path, caplog):
    """A comment line without '!' before a count is skipped, with a warning."""
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        d = read_lamda(_prodimo_style(tmp_path, comment="NUMBER OF COLL TRANS"), partners="name")
    assert d.partners == ["e", "He"] and d.collisions[0].rates[0, 0] == 1.0e-11
    assert "line 18: comment line without '!' before the number of collisional transitions" in caplog.text
    # a line that is neither a count nor a comment is still an error
    with pytest.raises(ValueError, match="line 18: cannot read the number of collisional transitions from '-'"):
        read_lamda(_prodimo_style(tmp_path, comment="-"))


def test_level_numbers_checked(tmp_path):
    """Transitions must refer to levels 1..NLEV when reading, writing and comparing."""
    co = read_lamda(LAMDA / "catom.dat")
    good = tmp_path / "good.dat"
    write_lamda(co, good)
    lines = good.read_text().splitlines()
    k = lines.index("!NUMBER OF RADIATIVE TRANSITIONS") + 3  # first line row
    bad = tmp_path / "bad.dat"
    for up_low in (f"{co.n_levels + 1} 1", "2 0"):
        rows = lines.copy()
        rows[k] = f"1 {up_low} {co.line_a[0]!r}"
        bad.write_text("\n".join(rows) + "\n")
        with pytest.raises(ValueError, match=r"bad.dat: radiative transitions: 1 transition\(s\) refer to levels "
                                             r"outside 1\.\.\d+, the first is transition 1"):
            read_lamda(bad)
    c = co.collisions[0]
    c.low[-1] = co.n_levels + 5
    with pytest.raises(ValueError, match=f"{c.partner} collisional transitions"):
        write_lamda(co, tmp_path / "out.dat")
    assert not (tmp_path / "out.dat").exists()
    with pytest.raises(ValueError, match="outside 1"):
        compare_lamda(good, co)


# ------------------------------------------------------------------- writing
@pytest.mark.parametrize("path", ALL_FILES, ids=lambda p: p.name)
def test_round_trip(path, tmp_path):
    """write -> read gives the same values; writing again gives the same text."""
    d = read_lamda(path)
    write_lamda(d, tmp_path / "a.dat")
    d2 = read_lamda(tmp_path / "a.dat")
    assert _same(d, d2)
    assert not compare_lamda(d, d2)
    write_lamda(d2, tmp_path / "b.dat")
    assert (tmp_path / "a.dat").read_text() == (tmp_path / "b.dat").read_text()


def test_written_layout(tmp_path):
    """EMAA-style references on line 2, the NLEV line and the partner lines."""
    d = read_lamda(EMAA_CO).select_partners(["p-H2", "o-H2"])
    d.source = "https://emaa.osug.fr/details/CO, Rotation 2023-03-25, retrieved 2026-11-15"
    write_lamda(d, tmp_path / "co.dat")
    lines = (tmp_path / "co.dat").read_text().splitlines()
    assert lines[1] == "CO -- EMAA_DATASET_DOI: 10.17178/EMAA_CO_Rotation_3d0e1a5c"
    assert lines[5].startswith("14 - ROTATION - Ref: CDMS (Oct. 2000)")
    partner_lines = [lines[i + 1] for i, line in enumerate(lines) if line == "!COLLISIONS BETWEEN"]
    assert partner_lines == [
        "2 CO + p-H2 -- Ref: Dagdigian MNRAS 514 2214 (2022) https://doi.org/10.1093/mnras/stac1430",
        "3 CO + o-H2 -- Ref: Dagdigian MNRAS 514 2214 (2022) https://doi.org/10.1093/mnras/stac1430",
    ]
    assert lines[-1].startswith("!SOURCE: https://emaa.osug.fr/details/CO")
    back = read_lamda(tmp_path / "co.dat")
    assert back.source == d.source and back.partners == ["p-H2", "o-H2"]
    # Einstein A always in exponential notation, and still lossless
    first = lines.index("!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)") + 1
    a_texts = [line.split()[3] for line in lines[first:first + d.n_lines]]
    assert all(re.fullmatch(r"\d\.\d+e[+-]\d\d", t) for t in a_texts), a_texts[:3]
    np.testing.assert_array_equal(back.line_a, d.line_a)
    d.line_a[:2] = [1.94, 2.0]
    write_lamda(d, tmp_path / "a.dat")
    rows = (tmp_path / "a.dat").read_text().splitlines()[first:first + 2]
    assert [r.split()[3] for r in rows] == ["1.94e+00", "2.0e+00"]
    # LAMDA file: partner identified by ID before, by name after normalising
    cat = read_lamda(LAMDA / "catom.dat")
    write_lamda(cat, tmp_path / "c.dat")
    text = (tmp_path / "c.dat").read_text()
    assert "\n5 C + H -- Ref: Launay & Roueff 1977\n" in text
    assert read_lamda(tmp_path / "c.dat", partners="name").partners == cat.partners


# ------------------------------------------------------------------- objects
def test_rate_interpolation():
    c = CollisionSet("p-H2", 2, np.array([10.0, 20.0, 40.0]), np.array([2, 3]), np.array([1, 1]),
                     np.array([[1.0, 2.0, 4.0], [10.0, 10.0, 10.0]]))
    assert np.allclose(c.rate(20.0), [2.0, 10.0])
    assert np.allclose(c.rate(30.0), [3.0, 10.0])
    with pytest.raises(ValueError, match="outside the p-H2 grid 10-40 K"):
        c.rate(5.0)
    assert np.allclose(c.rate(5.0, clamp=True), [1.0, 10.0])
    assert np.allclose(c.rate(100.0, clamp=True), [4.0, 10.0])


def test_partner_lookup():
    d = read_lamda(EMAA_CO)
    assert d.partner("oH2") is d.collisions[3]
    with pytest.raises(KeyError, match="no collision partner 'He'"):
        d.partner("He")
    assert d.select_partners(["p-H2", "o-H2", "H"]).partners == ["p-H2", "o-H2"]


# ------------------------------------------------------------------- comparing
def _insert_level(d: LamdaData, pos: int, energy: float, g: float, quanta: str) -> LamdaData:
    """Copy with a new level at 0-based position ``pos``; later levels are renumbered."""
    def shift(x):
        return np.where(x > pos, x + 1, x)

    return dataclasses.replace(
        d,
        level_energy=np.insert(d.level_energy, pos, energy),
        level_g=np.insert(d.level_g, pos, g),
        level_quanta=d.level_quanta[:pos] + [quanta] + d.level_quanta[pos:],
        line_up=shift(d.line_up),
        line_low=shift(d.line_low),
        collisions=[dataclasses.replace(c, up=shift(c.up), low=shift(c.low)) for c in d.collisions],
    )


def test_compare_identical_and_header():
    d = read_lamda(EMAA_CO)
    diff = compare_lamda(d, EMAA_CO)
    assert not diff and diff.summary() == [] and diff.level_matching == "quanta"
    other = dataclasses.replace(d, mass=29.0, dataset_doi=None)
    assert compare_lamda(d, other).header == ["mass: 28.0 -> 29.0",
                                              "dataset DOI: '10.17178/EMAA_CO_Rotation_3d0e1a5c' -> None"]


def test_compare_inserted_level():
    """An inserted level (renumbering) is one added level, not a change of everything."""
    d = read_lamda(EMAA_CO)
    e = _insert_level(d, 5, 50.0, 2.0, "X")
    diff = compare_lamda(d, e)
    assert diff.levels_added == ["X"] and not diff.levels_removed and not diff.levels_changed
    assert not diff.lines_added and not diff.lines_removed and not diff.n_a_changed
    assert not diff.partners and diff.n_levels == (14, 15)
    assert "levels: 14 -> 15 (matched by quanta)" in diff.summary()
    # by index, the renumbering looks like many changes
    assert len(compare_lamda(d, e, match="index").levels_changed) > 5


def test_compare_partners_rates_and_grid():
    d = read_lamda(EMAA_CO).select_partners(["p-H2", "o-H2"])
    p = d.partner("p-H2")
    rates = p.rates.copy()
    rates[0, 2] *= 1.1
    t_new = np.append(p.temperatures, p.temperatures[-1] + 100.0)
    rates = np.hstack([rates, rates[:, -1:]])
    new_p = dataclasses.replace(p, temperatures=t_new, rates=rates)
    h = CollisionSet("H", 5, np.array([10.0, 100.0]), np.array([2]), np.array([1]), np.array([[1e-10, 2e-10]]))
    e = dataclasses.replace(d, collisions=[new_p, h])  # o-H2 removed, H added
    diff = compare_lamda(d, e)
    assert diff.partners_added == ["H"] and diff.partners_removed == ["o-H2"]
    pd = diff.partners["p-H2"]
    assert pd.temperatures_added == [t_new[-1]] and not pd.temperatures_removed
    assert pd.n_rates_changed == 1 and pd.max_rate_change == pytest.approx(0.1)
    assert pd.max_rate_change_at == f"1 -> 0 at {p.temperatures[2]:g} K"
    text = "\n".join(diff.summary())
    assert "new collision partner H" in text and "collision partner o-H2 removed" in text
    assert "1 rate differs by more than 1e-06 (relative), up to a factor 1.1 (1 -> 0 at" in text
    assert f"in 1 transition: 1 -> 0 (b/a 1.1 at {p.temperatures[2]:g} K)" in text
    assert pd.n_rates_compared == p.n_transitions * len(p.temperatures) and pd.max_rate_factor == pytest.approx(1.1)
    assert pd.changed_transitions == [{"transition": "1 -> 0", "ratio": pytest.approx(1.1),
                                       "temperature": p.temperatures[2], "rate_a": p.rates[0, 2],
                                       "rate_b": pytest.approx(1.1 * p.rates[0, 2]), "n_changed": 1}]
    assert pd.max_rate_change == pytest.approx(0.1) and pd.n_rates_zero_changed == 0
    assert pd.ratio["median"] == 1.0 and len(pd.ratio_by_temperature) == len(p.temperatures)
    assert diff.as_dict()["partners"]["p-H2"]["n_rates_changed"] == 1


def test_compare_lines_and_energy_matching():
    d = read_lamda(EMAA_CO)
    a = d.line_a.copy()
    a[3] *= 2
    diff = compare_lamda(d, dataclasses.replace(d, line_a=a))
    assert diff.n_a_changed == 1 and diff.max_a_change == pytest.approx(1.0)
    # without quanta, levels are matched by energy and g
    plain = dataclasses.replace(d, level_quanta=[""] * d.n_levels)
    shifted = dataclasses.replace(plain, level_energy=plain.level_energy * (1 + 5e-6))
    diff = compare_lamda(plain, shifted)  # within the matching tolerance, beyond rtol
    assert diff.level_matching == "energy" and not diff.levels_added and not diff.lines_removed
    assert len(diff.levels_changed) == d.n_levels - 1  # all but E = 0
    with pytest.raises(ValueError, match="quanta are missing"):
        compare_lamda(plain, shifted, match="quanta")


# ------------------------------------------------------------------- Fortran readers
RADEX_STYLE_READER = """\
program radex_style
  ! reads a LAMDA file the way RADEX does (list-directed reads, fixed positions)
  implicit none
  character(len=200) :: dummy, name
  integer :: nlev, nlin, npart, ncol, ntemp, i, j, k, idx, iu, il, pid
  real(8) :: amass, e, g, a, f, eu, asum, rsum
  real(8), allocatable :: t(:), r(:)
  open(11, file='data.dat', status='old')
  read(11,*) dummy; read(11,*) name; read(11,*) dummy; read(11,*) amass
  read(11,*) dummy; read(11,*) nlev; read(11,*) dummy
  do i = 1, nlev
    read(11,*) idx, e, g
  end do
  read(11,*) dummy; read(11,*) nlin; read(11,*) dummy
  asum = 0
  do i = 1, nlin
    read(11,*) idx, iu, il, a, f, eu
    asum = asum + a
  end do
  read(11,*) dummy; read(11,*) npart
  rsum = 0
  do j = 1, npart
    read(11,*) dummy; read(11,*) pid; read(11,*) dummy; read(11,*) ncol
    read(11,*) dummy; read(11,*) ntemp; read(11,*) dummy
    allocate(t(ntemp), r(ntemp))
    read(11,*) t
    read(11,*) dummy
    do k = 1, ncol
      read(11,*) idx, iu, il, r
      rsum = rsum + sum(r)
    end do
    write(*,'(a,i0,1x,i0,1x,i0)') 'partner ', pid, ncol, ntemp
    deallocate(t, r)
  end do
  write(*,'(a,a)') 'name ', trim(name)
  write(*,'(a,i0,1x,i0,1x,es24.16,1x,es24.16)') 'sums ', nlev, nlin, asum, rsum
end program radex_style
"""


@pytest.mark.fortran
def test_written_file_reads_like_radex(tmp_path):
    """RADEX-style list-directed reads cope with the '-- Ref:' text and the notes."""
    d = read_lamda(EMAA_CO).select_partners(["p-H2", "o-H2"])
    d.notes = ["!NOTES", "!a note"]
    write_lamda(d, tmp_path / "data.dat")
    (tmp_path / "radex_style.f90").write_text(RADEX_STYLE_READER)
    subprocess.run(["gfortran", "-o", "radex_style", "radex_style.f90"], cwd=tmp_path, check=True,
                   capture_output=True)
    out = subprocess.run(["./radex_style"], cwd=tmp_path, check=True, capture_output=True, text=True).stdout
    lines = out.splitlines()
    assert lines[:2] == [f"partner 2 {d.collisions[0].n_transitions} {len(d.collisions[0].temperatures)}",
                         f"partner 3 {d.collisions[1].n_transitions} {len(d.collisions[1].temperatures)}"]
    assert lines[2] == "name CO"
    _, nlev, nlin, asum, rsum = lines[3].split()
    assert (int(nlev), int(nlin)) == (14, 13)
    assert float(asum) == pytest.approx(d.line_a.sum(), rel=1e-14)
    assert float(rsum) == pytest.approx(sum(c.rates.sum() for c in d.collisions), rel=1e-14)


def test_compare_statistics_and_decrease():
    """Ratio statistics per temperature; a decrease is a factor a/b; zero rates are skipped."""
    d = read_lamda(EMAA_CO).select_partners(["p-H2"])
    p = d.partner("p-H2")
    rates = p.rates.copy()
    rates[:, 0] *= 0.5          # all rates at the first temperature halved
    rates[1, 1] = 0.0           # a zero rate: counted as changed, not in the ratios
    e = dataclasses.replace(d, collisions=[dataclasses.replace(p, rates=rates)])
    pd = compare_lamda(d, e, rtol=0.1).partners["p-H2"]
    first, second = pd.ratio_by_temperature[:2]
    assert first["median"] == pytest.approx(0.5) and first["max_factor"] == pytest.approx(2.0)
    assert second["median"] == 1.0
    assert pd.n_rates_changed == p.n_transitions + 1 and pd.max_rate_factor == pytest.approx(2.0)
    assert len(pd.changed_transitions) == p.n_transitions
    assert all(c["ratio"] == pytest.approx(0.5) for c in pd.changed_transitions if c["n_changed"] == 1)


def test_compare_command(tmp_path, capsys):
    """astrolinedata compare: summary or JSON; exit status 1 if the data differ, 2 on errors."""
    from astrolinedata.cli import main

    d = read_lamda(EMAA_CO)
    write_lamda(d, tmp_path / "a.dat")
    d.partner("p-H2").rates[0, 0] *= 2
    write_lamda(d, tmp_path / "b.dat")
    assert main(["compare", str(tmp_path / "a.dat"), str(tmp_path / "a.dat")]) == 0
    assert "no differences" in capsys.readouterr().out
    assert main(["compare", str(tmp_path / "a.dat"), str(tmp_path / "b.dat"), "--rtol", "0.5"]) == 1
    out = capsys.readouterr().out
    assert "1 rate differs by more than 0.5 (relative), up to a factor 2" in out
    assert main(["compare", str(tmp_path / "a.dat"), str(tmp_path / "b.dat"), "--json"]) == 1
    import json

    data = json.loads(capsys.readouterr().out)
    assert data["partners"]["p-H2"]["n_rates_changed"] == 1 and data["rtol"] == 1e-6
    # errors: 2, not 1 (as diff)
    assert main(["compare", str(tmp_path / "a.dat"), str(tmp_path / "missing.dat")]) == 2
    (tmp_path / "bad.dat").write_text("!MOLECULE\nCO\n")
    assert main(["compare", str(tmp_path / "a.dat"), str(tmp_path / "bad.dat")]) == 2
    assert "error:" in capsys.readouterr().err


def test_compare_zero_rates_summary():
    """Old rates all 0: no ratios exist; the summary must still work (was a KeyError)."""
    d = read_lamda(EMAA_CO).select_partners(["p-H2"])
    p = d.partner("p-H2")
    zero = dataclasses.replace(d, collisions=[dataclasses.replace(p, rates=p.rates * 0.0)])
    diff = compare_lamda(zero, d)
    pd = diff.partners["p-H2"]
    assert pd.n_rates_changed == p.rates.size and pd.ratio == {} and pd.ratio_by_temperature == []
    text = "\n".join(diff.summary())
    assert f"{p.rates.size} compared on {len(p.temperatures)} common temperatures): no pair with both rates > 0" in text
    assert "all to or from a zero rate" in text and "up to a factor" not in text
    assert pd.n_rates_zero_changed == p.rates.size and pd.max_rate_factor == 1.0 and pd.max_rate_change == 0.0
    first = pd.changed_transitions[0]
    assert first["ratio"] is None and first["rate_a"] == 0.0 and first["rate_b"] == p.rates[0, 0]
    assert f"1 -> 0 (0 -> {p.rates[0, 0]:.3g} at {p.temperatures[0]:g} K)" in text
    assert "b/a 1 " not in text


def test_compare_mixed_zero_and_ratio_changes():
    """One rate appears (0 -> value), one is tripled, one halved: one consistent maximum."""
    d = read_lamda(EMAA_CO).select_partners(["p-H2"])
    p = d.partner("p-H2")
    a_rates = p.rates.copy()
    a_rates[5, 3] = 0.0                     # appears in b
    b_rates = p.rates.copy()
    b_rates[0, 0] *= 3.0                    # factor 3, relative change 2
    b_rates[2, 1] *= 0.25                   # factor 4, relative change 0.75
    a = dataclasses.replace(d, collisions=[dataclasses.replace(p, rates=a_rates)])
    b = dataclasses.replace(d, collisions=[dataclasses.replace(p, rates=b_rates)])
    pd = compare_lamda(a, b, rtol=0.1).partners["p-H2"]
    assert (pd.n_rates_changed, pd.n_rates_zero_changed) == (3, 1)
    # the largest deviation is the factor 4 decrease; all three fields refer to it
    assert pd.max_rate_factor == pytest.approx(4.0) and pd.max_rate_change == pytest.approx(0.75)
    assert pd.max_rate_change_at.endswith(f"at {p.temperatures[1]:g} K")
    assert [c["ratio"] for c in pd.changed_transitions] == [None, pytest.approx(0.25), pytest.approx(3.0)]
    text = "\n".join(compare_lamda(a, b, rtol=0.1).summary())
    assert "3 rates differ by more than 0.1 (relative), up to a factor 4" in text
    assert "; 1 to or from a zero rate" in text


def test_written_partner_ids_follow_the_names(tmp_path, caplog):
    """A partner numbered in file order (e.g. '1 CN + He', as in ProDiMo's own files) is
    written with its LAMDA ID, with a warning; the data object is not changed."""
    d = read_lamda(LAMDA / "catom.dat")
    he = d.partner("He")
    he.partner_id = 1                           # as if read from '1 C + He ! ...'
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        write_lamda(d, tmp_path / "c.dat")
    assert "collision partner He had ID 1; written with its LAMDA ID 6" in caplog.text
    assert he.partner_id == 1
    text = (tmp_path / "c.dat").read_text()
    assert "\n6 C + He -- Ref: " in text and "\n1 C + He" not in text
    back = read_lamda(tmp_path / "c.dat", partners="id")  # RADEX's view: by ID
    assert back.partners == d.partners
    # partners outside the format keep their ID (EMAA's reuse for H2O/CO)
    co = read_lamda(EMAA_CO)
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        write_lamda(co, tmp_path / "co.dat")
    assert "had ID" not in caplog.text
    assert "\n2 CO + p-H2O -- Ref:" in (tmp_path / "co.dat").read_text()


# ------------------------------------------------------------------- combining
def _o_source() -> LamdaData:
    """An O I data set like a CHIANTI conversion: 5 levels (energies slightly different
    from LAMDA's, other quanta notation) and electron rates, also to levels 4 and 5."""
    e = CollisionSet("e", 4, np.array([10.0, 100.0, 1000.0]), np.array([2, 3, 3, 4, 5, 5]),
                     np.array([1, 1, 2, 1, 1, 4]), np.arange(18, dtype=float).reshape(6, 3) * 1e-10 + 1e-10,
                     reference="CHIANTI 11.0.2: Bell et al. 1998", text="4 O + e -- Ref: CHIANTI 11.0.2: Bell")
    return LamdaData("O", 15.999, np.array([0.0, 158.265, 226.977, 15867.862, 33792.583]),
                     np.array([5.0, 3.0, 1.0, 5.0, 1.0]),
                     ["2s2.2p4_3P2", "2s2.2p4_3P1", "2s2.2p4_3P0", "2s2.2p4_1D2", "2s2.2p4_1S0"],
                     np.array([2]), np.array([1]), np.array([8.5e-5]), np.array([4744.7]), np.array([227.7]),
                     collisions=[e], source="CHIANTI 11.0.2, ion o_1")


def test_add_partner():
    target = read_lamda(LAMDA / "oatom@lique.dat")  # 3 levels, no electrons (declared)
    assert "e" not in target.partners
    data, added = add_partner(target, _o_source(), "electrons")
    assert data.partners == target.partners + ["e"] and target.partners[-1] != "e"  # target unchanged
    e = data.partner("e")
    assert (e.partner_id, e.reference) == (4, "CHIANTI 11.0.2: Bell et al. 1998")
    assert list(zip(e.up, e.low)) == [(2, 1), (3, 1), (3, 2)]  # 4 -> 1, 5 -> 1, 5 -> 4 not in the target
    np.testing.assert_array_equal(e.rates, _o_source().collisions[0].rates[:3])  # unchanged
    np.testing.assert_array_equal(e.temperatures, [10.0, 100.0, 1000.0])
    assert added.level_matching == "energy" and added.level_map == {1: 1, 2: 2, 3: 3}
    assert (added.n_transitions, added.n_dropped) == (3, 3)
    assert abs(added.max_energy_difference - 0.0082492) < 1e-6
    assert added.source == "CHIANTI 11.0.2, ion o_1" and added.as_dict()["level_map"] == {"1": 1, "2": 2, "3": 3}
    assert data.notes[-1] == ("! Collision partner e added from CHIANTI 11.0.2, ion o_1: 3 of 6 transitions, "
                              "levels matched by energy (max |dE| 0.00825 cm-1)")
    # too strict a tolerance: the levels do not match
    with pytest.raises(ValueError, match="no e transition of the source connects two levels"):
        add_partner(target, _o_source(), "e", atol=1e-3, rtol_e=0)


def test_add_partner_checks(caplog):
    target = read_lamda(LAMDA / "oatom@lique.dat")
    source = _o_source()
    with pytest.raises(ValueError, match="already has collision partner H"):
        add_partner(target, read_lamda(LAMDA / "oatom@lique.dat"), "H")
    with pytest.raises(ValueError, match="no collision partner 'H2'"):
        add_partner(target, source, "H2")
    # replacing keeps the position
    data, _ = add_partner(target, read_lamda(LAMDA / "oatom@lique.dat"), "He", replace_existing=True,
                          source_label="copy")
    assert data.partners == target.partners and data.notes[-1].startswith("! Collision partner He added from copy")
    # matched by index, but with other weights
    bad = dataclasses.replace(source, level_g=np.array([5.0, 1.0, 3.0, 5.0, 1.0]))
    with pytest.raises(ValueError, match="matched level 2 of the target"):
        add_partner(target, bad, "e", match="index")
    # the target orders two of the levels the other way round
    flipped = dataclasses.replace(target, level_energy=np.array([0.0, 158.268741, 100.0]))
    with pytest.raises(ValueError, match="order these levels differently"):
        add_partner(flipped, source, "e", match="index")
    # H2 next to p-H2/o-H2
    h2 = dataclasses.replace(source, collisions=[dataclasses.replace(source.collisions[0], partner="H2",
                                                                     partner_id=1)])
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        add_partner(target, h2, "H2")
    assert "a code may count H2 collisions twice" in caplog.text
