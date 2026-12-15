"""CHIANTI backend: ion names, conversion rules, catalogue, find, convert, updates, config."""

import importlib.util
import json
import logging
import os
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import astrolinedata as ald
from astrolinedata.backends import NotFoundError, get_backend
from astrolinedata.backends import chianti as chianti_mod
from astrolinedata.backends.chianti import (
    C2,
    C_ANGSTROM_GHZ,
    ChiantiIon,
    ChiantiRates,
    chianti_to_lamda,
    format_ref,
    format_wgfa_ref,
    ion_molecule,
    ion_slug,
    parse_ion,
    ref_entries,
    roman,
    round_significant,
)
from astrolinedata.config import Config, load_config
from pylamda import read as read_lamda
from pylamda import verify as verify_lamda
from pylamda import write as write_lamda
from astrolinedata.metadata import read_kv


# ------------------------------------------------------------------ names
@pytest.mark.parametrize("text, expected", [
    ("ne_3", ("Ne", 3)), ("NE_3", ("Ne", 3)), ("Ne III", ("Ne", 3)), ("NeIII", ("Ne", 3)),
    ("Ne++", ("Ne", 3)), ("Ne_p2", ("Ne", 3)), ("Ne+", ("Ne", 2)), ("Ne_p", ("Ne", 2)), ("Ne", ("Ne", 1)),
    ("Fe XIII", ("Fe", 13)), ("fe_13", ("Fe", 13)), ("Fe_p12", ("Fe", 13)), ("H I", ("H", 1)),
    ("CO", None), ("Xx", None), ("Ne IIX", None), ("ne_0", None), ("H2O", None),
])
def test_parse_ion(text, expected):
    assert parse_ion(text) == expected


def test_ion_notations():
    assert [roman(n) for n in (1, 3, 4, 9, 13, 14, 26, 30)] == ["I", "III", "IV", "IX", "XIII", "XIV", "XXVI", "XXX"]
    assert [ion_molecule("Ne", s) for s in (1, 2, 3, 4)] == ["Ne", "Ne+", "Ne++", "Ne_p3"]
    assert [ion_slug("Ne", s) for s in (1, 2, 3)] == ["20Ne", "20Ne_p", "20Ne_p2"]
    assert ion_slug("Fe", 13) == "56Fe_p12"
    # same notation as LAMDA's table (C+ -> 12C_p, O++ -> 16O_p2)
    assert (ion_molecule("O", 3), ion_slug("O", 3)) == ("O++", "16O_p2")


def test_round_significant():
    np.testing.assert_array_equal(round_significant([6.74447390491725e-09, 1234.56789, 0.0, -2 / 3], 5),
                                  [6.7445e-09, 1234.6, 0.0, -0.66667])
    assert round_significant(np.array([[np.nan, np.inf]]), 3).shape == (1, 2)
    assert round_significant([], 5).size == 0


def test_format_ref():
    lines = ["%filename: ne_3.elvlc", "%observed energy levels: NIST", "", "  ", "-1",
             "%File processed with wgfa_tidy by pryoung", "% A values: Smith 2000", "%observed energy levels: NIST"]
    assert format_ref(lines, "11.0.2") == "CHIANTI 11.0.2: observed energy levels: NIST; A values: Smith 2000"


# the ref lists of ne_3 (CHIANTI 11.0.2) as ChiantiPy reads them
NE3_ELVLC = [
    "%filename: ne_3.elvlc",
    '%observed energy levels: Fuhr, J.R., et al., 1999, "NIST Atomic Spectra Database" ver. 2.0',
    "March 1999. NIST Physical Reference Data",
    "%theoretical energy levels: Bhatia & Landi, 2005, ADNDT, 89, 139",
    "comment: the NIST energy of level 2s2.2p3(2D).3p 3P2 has been associated to level 2s2.2p3(2D)3p 1D2",
    "%produced as part of the Arcetri/Cambridge/NRL 'CHIANTI' atomic data base collaboration",
    "%",
    "% E. Landi - Sept 2003",
]
NE3_WGFA = [
    "%filename: ne_3.wgfa",
    '%observed energy levels: Fuhr, J.R., et al., 1999, "NIST Atomic Spectra Database" ver. 2.0',
    "March 1999. NIST Physical Reference Data",
    "%theoretical energy levels: Bhatia & Landi, 2005, ADNDT, 89, 139",
    "%A-values (transitions 2-5, 4-5): Daw A., Parkinson W.H., Smith P.L., Calamai A.G., 2000, ApJ, 533, 179",
    "%A values and oscillator strengths: Bhatia & Landi, 2005, ADNDT, 89, 139",
    "%comment: The A-values from Daw et al. are experimentally determined and have",
    "accuracies of +/- 9% (2-5) and +/- 7% (4-5)",
    "%produced as part of the Arcetri/Cambridge/NRL 'CHIANTI' atomic data base collaboration",
    "%",
    "% E. Landi - Feb 2004",
    "",
    "K. Dere  -  minimum branching ratio =   1.00e-05  :  2017 December 06",
    "%File processed with wgfa_tidy by pryoung on  6-Mar-2019",
    "%File processed with wgfa_tidy by pryoung on 31-May-2023",
]


def test_ref_entries_join_continuation_lines():
    entries = ref_entries(NE3_ELVLC)
    assert entries[1] == ('observed energy levels: Fuhr, J.R., et al., 1999, "NIST Atomic Spectra Database" '
                          "ver. 2.0 March 1999. NIST Physical Reference Data")
    assert entries[3].startswith("comment: the NIST energy")  # a statement of its own, not joined
    assert entries[-1] == "E. Landi - Sept 2003"  # "%" is no entry
    # after an empty line: a new entry
    assert ref_entries(NE3_WGFA)[-3] == "K. Dere - minimum branching ratio = 1.00e-05 : 2017 December 06"


def test_format_wgfa_ref():
    """The .wgfa references without those of .elvlc and without the wgfa_tidy notes, in one line."""
    assert format_wgfa_ref(NE3_WGFA, NE3_ELVLC, "11.0.2") == (
        "CHIANTI 11.0.2: filename: ne_3.wgfa; "
        "A-values (transitions 2-5, 4-5): Daw A., Parkinson W.H., Smith P.L., Calamai A.G., 2000, ApJ, 533, 179; "
        "A values and oscillator strengths: Bhatia & Landi, 2005, ADNDT, 89, 139; "
        "comment: The A-values from Daw et al. are experimentally determined and have accuracies of +/- 9% (2-5) "
        "and +/- 7% (4-5); "
        "produced as part of the Arcetri/Cambridge/NRL 'CHIANTI' atomic data base collaboration; "
        "E. Landi - Feb 2004; "
        "K. Dere - minimum branching ratio = 1.00e-05 : 2017 December 06"
    )
    assert format_wgfa_ref(NE3_ELVLC[1:5], NE3_ELVLC, "11.0.2") == ""  # all in .elvlc: nothing left


# ------------------------------------------------------------ conversion
def _ion(**changes) -> ChiantiIon:
    """A small synthetic ion covering the conversion rules.

    CHIANTI levels: 1, 2 observed; 3 above e_max; 4 without observed energy (theoretical
    50 cm-1, below level 2, so CHIANTI's 2 -> 4 must be turned around); 5 observed.
    Written levels, sorted by energy: CHIANTI 1, 4, 2, 5.
    """
    temps = np.array([10.0, 100.0, 1e4, 2e4])
    e = ChiantiRates("e", np.array([1, 1, 2, 1]), np.array([2, 3, 4, 5]), np.array([
        [1e-8, 2e-8, 3e-8, -1e-9],   # negative at 2e4 K: that temperature is left out
        [1e-8, 1e-8, -5e-9, 1e-8],   # to level 3 (not written): its negative rate does not count
        [2e-9, 3e-9, 4e-9, 5e-9],
        [1e-10, 1e-10, 1e-10, 1e-10],
    ]), reference="CHIANTI 11.0.2: e ref")
    p = ChiantiRates("H+", np.array([1]), np.array([2]), np.array([[-1e-9, -1e-9, 1e-9, 2e-9]]), reference="p ref")
    ion = ChiantiIon(
        name="ne_3", element="Ne", stage=3, version="11.0.2",
        ecm=np.array([0.0, 100.0, 60000.0, -1.0, 20000.0]),
        ecmth=np.array([0.0, 110.0, 61000.0, 50.0, 20500.0]),
        g=np.array([5.0, 3.0, 1.0, 1.0, 5.0]),
        labels=["2p4_3P2", "2p4_3P1", "x_1S0", "2p4_3P0", "2p4_1D2"],
        wvl=np.array([1e6, 1e8 / 60000, -2e6, 5000.0, 0.0]),
        lvl1=np.array([1, 1, 2, 1, 1]), lvl2=np.array([2, 3, 4, 5, 2]),
        avalue=np.array([1e-3, 1.0, 2e-4, 0.5, 9.0]),
        temperatures=temps, collisions=[e, p], level_reference="CHIANTI 11.0.2: levels",
        line_reference="CHIANTI 11.0.2: A values",
    )
    return replace(ion, **changes)


def test_chianti_to_lamda(tmp_path):
    data, info = chianti_to_lamda(_ion(), e_max=50000.0, negative_rates="drop-temperatures")
    assert data.molecule == "Ne++" and data.mass == 20.180
    # sorted by energy: CHIANTI's level 4 (theoretical 50 cm-1) comes before level 2 (100 cm-1)
    np.testing.assert_array_equal(data.level_energy, [0.0, 50.0, 100.0, 20000.0])
    np.testing.assert_array_equal(data.level_g, [5, 1, 3, 5])
    assert data.level_quanta == ["2p4_3P2", "2p4_3P0", "2p4_3P1", "2p4_1D2"]
    assert info["chianti_levels"] == [1, 4, 2, 5] and info["theoretical_levels"] == [2]
    assert info["n_levels_chianti"] == 5 and info["levels_moved"] == 2
    # lines: 1-3 (level 3 not written) and the two-photon entry (wvl 0) are dropped;
    # CHIANTI's 2 -> 4 has E(4) < E(2): turned around to 3 -> 2 (written numbers), A * g4/g2
    assert list(zip(data.line_up, data.line_low)) == [(3, 1), (3, 2), (4, 1)]
    assert all(data.line_up > data.line_low)
    np.testing.assert_array_equal(data.line_a, [1e-3, 6.6667e-05, 0.5])  # computed A: 5 digits
    np.testing.assert_allclose(data.line_freq, C_ANGSTROM_GHZ / np.array([1e6, 2e6, 5000.0]), rtol=1e-9)
    np.testing.assert_array_equal(data.line_eup, [143.87769, 143.87769, 28775.538])  # 8 digits
    assert all(data.level_energy[data.line_up - 1] > data.level_energy[data.line_low - 1])
    assert info["two_photon_dropped"] == 1
    swap = {"up": 3, "low": 2, "chianti_lvl1": 2, "chianti_lvl2": 4, "factor": 1 / 3}
    assert info["swapped"] == {"lines": [swap], "e": [swap]}
    # electrons: three transitions between written levels, 2e4 K left out
    (e,) = data.collisions
    assert (e.partner, e.partner_id) == ("e", 4)
    np.testing.assert_array_equal(e.temperatures, [10.0, 100.0, 1e4])
    assert list(zip(e.up, e.low)) == [(3, 1), (3, 2), (4, 1)]
    assert all(e.up > e.low)
    # C Y/(g4 sqrt T) -> C Y/(g2 sqrt T), 5 significant digits
    np.testing.assert_array_equal(e.rates[1], [6.6667e-10, 1e-9, 1.3333e-09])
    assert all(data.level_energy[e.up - 1] > data.level_energy[e.low - 1])
    assert info["dropped_temperatures"] == {"e": [2e4]}
    # protons: usable only at T >= 1e4 K -> dropped
    assert info["dropped_partners"] == [{"name": "H+", "reason": "fits usable only at T >= 10000 K"}]
    head = f"! astrolinedata {ald.__version__} chianti: "  # like pylamda's notes
    assert data.notes[0] == head + "levels with CHIANTI's theoretical energy (no observed value): 2"
    assert data.notes[1].startswith(head + "transitions turned around (lines 1, e 1): CHIANTI's upper level")
    assert data.notes[2].endswith("fix: L01 levels sorted by energy (2 moved), transitions renumbered")
    # the result is a valid LAMDA file without level-order or inverted-row issues
    write_lamda(data, tmp_path / "x.dat")
    back = read_lamda(tmp_path / "x.dat")
    assert not {"L01", "C08"} & {i.code for i in verify_lamda(back)}
    assert back.partners == ["e"] and back.n_levels == 4 and back.level_reference == "CHIANTI 11.0.2: levels"
    assert back.line_reference == "CHIANTI 11.0.2: A values"  # on the NLIN line
    np.testing.assert_array_equal(back.collisions[0].rates, e.rates)


def test_chianti_to_lamda_zero_low_branch(tmp_path):
    """Default: rates of a bad fit are 0 up to its highest negative temperature."""
    ion = _ion()
    ion.collisions[0].rates[:] = [
        [1e-8, -1e-9, 2e-8, 3e-8],     # 1 -> 2: negative at 100 K -> 0 at 10 and 100 K
        [1e-8, 1e-8, -5e-9, 1e-8],     # to level 3 (not written): does not count
        [-2e-9, 3e-9, 4e-9, 5e-9],     # 2 -> 4 (turned around): 0 at 10 K, the rest * g4/g2
        [1e-10, 1e-10, 1e-10, -1e-10],  # 1 -> 5: negative at the highest temperature -> left out
    ]
    data, info = chianti_to_lamda(ion, e_max=50000.0)
    (e,) = data.collisions
    np.testing.assert_array_equal(e.temperatures, [10.0, 100.0, 1e4, 2e4])  # all kept
    assert list(zip(e.up, e.low)) == [(3, 1), (3, 2)]
    np.testing.assert_array_equal(e.rates, [[0.0, 0.0, 2e-8, 3e-8], [0.0, 1e-9, 1.3333e-09, 1.6667e-09]])
    assert info["negative_rates"] == "zero-low-branch" and info["dropped_temperatures"] == {}
    assert info["zeroed_rates"] == {"e": [
        {"up": 3, "low": 1, "chianti_lvl1": 1, "chianti_lvl2": 2, "t_zero": 100.0},
        {"up": 3, "low": 2, "chianti_lvl1": 2, "chianti_lvl2": 4, "t_zero": 10.0},
    ]}
    assert info["dropped_transitions"] == {"e": [
        {"up": 4, "low": 1, "chianti_lvl1": 1, "chianti_lvl2": 5, "t_zero": 2e4}]}
    assert info["swapped"]["e"] == [{"up": 3, "low": 2, "chianti_lvl1": 2, "chianti_lvl2": 4, "factor": 1 / 3}]
    # protons: 0 below 1e4 K after zeroing -> still dropped by the 1e4 K rule
    assert info["dropped_partners"] == [{"name": "H+", "reason": "fits usable only at T >= 10000 K"}]
    head = f"! astrolinedata {ald.__version__} chianti: "
    assert data.notes[2] == (head + "e: rates of 2 transition(s) set to 0 up to the highest temperature with a "
                             "negative CHIANTI fit value; list in the .json (chianti.zeroed_rates)")
    assert data.notes[3].startswith(head + "e: 1 transition(s) left out (negative CHIANTI fit value at the highest")
    write_lamda(data, tmp_path / "x.dat")
    np.testing.assert_array_equal(read_lamda(tmp_path / "x.dat").collisions[0].rates, e.rates)
    with pytest.raises(ValueError, match="negative_rates must be one of"):
        chianti_to_lamda(ion, e_max=50000.0, negative_rates="clip")


def test_chianti_to_lamda_partner_rules():
    ion = _ion()
    ion.collisions[1].rates[:] = 1e-9  # protons valid everywhere -> kept, as H+ (ID 7)
    data, info = chianti_to_lamda(ion, e_max=50000.0)
    assert data.partners == ["e", "H+"] and data.collisions[1].partner_id == 7
    ion.collisions[0].rates[:] = -1.0
    _, info = chianti_to_lamda(ion, e_max=50000.0)
    assert {"name": "e", "reason": "negative rates at all temperatures"} in info["dropped_partners"]
    # a partner without transitions between the written levels is dropped (levels 1 and 4 only)
    data, info = chianti_to_lamda(_ion(), e_max=60.0 * C2)
    assert info["chianti_levels"] == [1, 4] and data.partners == []
    assert info["dropped_partners"] == [{"name": p, "reason": "no transition between the kept levels"}
                                        for p in ("e", "H+")]
    with pytest.raises(ValueError, match="fewer than two levels below e_max = 1 K"):
        chianti_to_lamda(_ion(), e_max=1.0)


# ------------------------------------------------------------ backend
@pytest.fixture
def xuvtop(tmp_path) -> Path:
    """A minimal CHIANTI directory: VERSION, masterlist and empty data files."""
    root = tmp_path / "chianti_db"
    (root / "masterlist").mkdir(parents=True)
    (root / "VERSION").write_text("11.0.2\n")
    (root / "masterlist" / "masterlist.ions").write_text(
        "h_1         ;  hydrogen  sequence\nne_3\nfe_13d\nar_2\n\nco_2\n")
    for name, exts in {"h_1": ("elvlc", "wgfa"), "ne_3": ("elvlc", "wgfa"), "co_2": ("elvlc",),
                       "ar_2": ("drparams",)}.items():
        d = root / name.split("_")[0] / name
        d.mkdir(parents=True)
        for ext in exts:
            (d / f"{name}.{ext}").write_text("")
    return root


@pytest.fixture
def backend(config, xuvtop):
    return get_backend("chianti", replace(config, chianti_xuvtop=xuvtop))


def test_catalogue(backend):
    cat = backend.catalogue()
    assert [(e.molecule, e.iso_slug, e.dataset, e.formula) for e in cat] == [
        ("H", "1H", "h_1", "H I"), ("Ne++", "20Ne_p2", "ne_3", "Ne III"), ("Co+", "59Co_p", "co_2", "Co II")]
    assert all(e.version == "11.0.2" and e.database == "chianti" for e in cat)
    assert cat[1].mass == 20.180 and cat[1].name == "20Ne_p2__ne_3"


def test_find(backend):
    for query in ("Ne++", "Ne III", "NeIII", "ne_3", "Ne_p2"):
        assert backend.find(query).dataset == "ne_3"
    assert backend.find("Ne++", "20Ne_p2", "ne_3").dataset == "ne_3"
    assert backend.find("Ne++", spin_isomer="none").dataset == "ne_3"
    with pytest.raises(NotFoundError, match=r"no ion 'Ne\+'; Ne ions: Ne\+\+ \(Ne III\)"):
        backend.find("Ne+")
    with pytest.raises(NotFoundError, match="only 20Ne_p2"):
        backend.find("Ne++", "22Ne_p2")
    with pytest.raises(NotFoundError, match="no spin isomers"):
        backend.find("Ne++", spin_isomer="ortho")
    with pytest.raises(NotFoundError, match="is 'ne_3', not 'ne_2'"):
        backend.find("Ne++", dataset="ne_2")
    assert backend.list_species("CO") == []  # case-sensitive: not cobalt
    assert [e.dataset for e in backend.search("20Ne_p2")] == ["ne_3"]


def test_no_database(config, monkeypatch, caplog):
    monkeypatch.delenv("XUVTOP", raising=False)
    be = get_backend("chianti", config)
    with pytest.raises(FileNotFoundError, match='set \\[chianti\\] xuvtop') as exc:
        be.catalogue()
    assert 'run "ald chianti install" (CHIANTI 11.0.2, 607 MB download)' in str(exc.value)
    with pytest.raises(chianti_mod.NoDatabaseError):
        be.search("Ne++")
    monkeypatch.setenv("XUVTOP", str(config.cache_dir))  # exists but is no database
    with pytest.raises(chianti_mod.NoDatabaseError, match="is not a CHIANTI database"):
        be.catalogue()


@pytest.mark.parametrize("databases, level", [("chianti", logging.INFO), (["lamda", "chianti"], logging.INFO),
                                              (None, logging.DEBUG)])
def test_search_without_database(config, monkeypatch, caplog, databases, level):
    """The hint is an INFO message only if CHIANTI was named, else a DEBUG message."""
    from astrolinedata.backends import BACKENDS

    for name, cls in BACKENDS.items():  # no network for the other databases
        if name != "chianti":
            monkeypatch.setattr(cls, "search", lambda self, query: [])
    monkeypatch.setattr("astrolinedata.api._formula_matches", lambda be, query: [])
    with caplog.at_level(logging.DEBUG, logger="astrolinedata"):
        assert ald.search("Ne++", databases, config=config)["chianti"] == []
    (record,) = [r for r in caplog.records if "no CHIANTI database" in r.getMessage()]
    assert record.levelno == level and "ald chianti install" in record.getMessage()


def test_xuvtop_from_environment(config, xuvtop, monkeypatch):
    monkeypatch.setenv("XUVTOP", str(xuvtop))
    assert config.xuvtop() == xuvtop
    assert [e.dataset for e in get_backend("chianti", config).catalogue()] == ["h_1", "ne_3", "co_2"]


# ------------------------------------------------------------ install
def _tarball(xuvtop: Path, dest: Path) -> chianti_mod.ChiantiRelease:
    """Pack a database directory as CHIANTI does (no top-level directory); its release."""
    import hashlib
    import tarfile

    with tarfile.open(dest, "w:gz") as tar:
        for item in sorted(xuvtop.iterdir()):
            tar.add(item, arcname=item.name)
    data = dest.read_bytes()
    return chianti_mod.ChiantiRelease(version="11.0.2", url=f"https://example.org/{dest.name}", size=len(data),
                                      md5=hashlib.md5(data).hexdigest(), doi="10.0/test")


@pytest.fixture
def served_tarball(monkeypatch, xuvtop, tmp_path):
    """Serve a tarball of the ``xuvtop`` fixture instead of Zenodo; records the downloads."""
    release = _tarball(xuvtop, tmp_path / "served.tar.gz")
    monkeypatch.setattr(chianti_mod, "CHIANTI_RELEASE", release)
    calls = []

    def download_file(url, dest, size=None, md5=None, timeout=None):
        calls.append(url)
        assert (url, size, md5) == (release.url, release.size, release.md5)
        dest.write_bytes((tmp_path / "served.tar.gz").read_bytes())
        return dest

    monkeypatch.setattr(chianti_mod.net, "download_file", download_file)
    return calls


def test_install(config, served_tarball, caplog):
    target = config.cache_dir / "chianti" / "database" / "11.0.2"
    assert ald.install_chianti(config=config) == target
    assert (target / "VERSION").read_text() == "11.0.2\n" and (target / "ne" / "ne_3" / "ne_3.elvlc").is_file()
    assert sorted(p.name for p in target.parent.parent.iterdir()) == ["database"]  # tarball deleted
    assert served_tarball == ["https://example.org/served.tar.gz"]
    # the installed database is used when neither [chianti] xuvtop nor XUVTOP is set
    assert [e.dataset for e in get_backend("chianti", config).catalogue()] == ["h_1", "ne_3", "co_2"]
    # a second install does nothing; --force installs again
    with caplog.at_level(logging.INFO, logger="astrolinedata"):
        assert ald.install_chianti(config=config) == target
    assert "already installed" in caplog.text and len(served_tarball) == 1
    (target / "stale").write_text("")
    ald.install_chianti(force=True, config=config)
    assert len(served_tarball) == 2 and not (target / "stale").exists()


def test_install_lookup_order(config, served_tarball, xuvtop, tmp_path, monkeypatch, caplog):
    installed = ald.install_chianti(config=config)
    other = tmp_path / "other_db"
    other.mkdir()
    for item in ("VERSION", "masterlist"):
        os.symlink(xuvtop / item, other / item)
    monkeypatch.setenv("XUVTOP", str(other))
    assert get_backend("chianti", config).xuvtop() == other  # XUVTOP before the installed database
    assert get_backend("chianti", replace(config, chianti_xuvtop=xuvtop)).xuvtop() == xuvtop  # config first
    monkeypatch.delenv("XUVTOP")
    assert get_backend("chianti", config).xuvtop() == installed
    # installing while XUVTOP is set warns that XUVTOP wins
    monkeypatch.setenv("XUVTOP", str(other))
    with caplog.at_level(logging.WARNING, logger="astrolinedata"):
        ald.install_chianti(config=config)
    assert "that database is used, not the installed one" in caplog.text


def _serve(monkeypatch, tarball: Path) -> None:
    """Let net.download_file copy ``tarball`` (no checks)."""
    monkeypatch.setattr(chianti_mod.net, "download_file",
                        lambda url, dest, **kw: dest.write_bytes(tarball.read_bytes()))


def test_install_wrong_version(config, xuvtop, monkeypatch, tmp_path):
    (xuvtop / "VERSION").write_text("10.1\n")
    release = _tarball(xuvtop, tmp_path / "served.tar.gz")  # claims 11.0.2
    _serve(monkeypatch, tmp_path / "served.tar.gz")
    cache = config.cache_dir / "chianti"
    with pytest.raises(RuntimeError, match="holds CHIANTI 10.1, not 11.0.2"):
        chianti_mod.install_database(cache, release=release)
    assert [p.name for p in cache.iterdir()] == ["database"]  # tarball deleted
    assert list((cache / "database").iterdir()) == []  # no target, no .part directory


def test_install_not_a_database(config, monkeypatch, tmp_path):
    empty = tmp_path / "empty"
    (empty / "abundance").mkdir(parents=True)
    release = _tarball(empty, tmp_path / "empty.tar.gz")
    _serve(monkeypatch, tmp_path / "empty.tar.gz")
    with pytest.raises(RuntimeError, match="is not a CHIANTI database"):
        chianti_mod.install_database(config.cache_dir / "chianti", release=release)
    assert not chianti_mod.installed_xuvtop(config.cache_dir / "chianti", release).exists()


def test_install_needs_disk_space(config, monkeypatch):
    monkeypatch.setattr(chianti_mod.shutil, "disk_usage", lambda path: type("U", (), {"free": 10**9})())
    monkeypatch.setattr(chianti_mod.net, "download_file", lambda *a, **kw: pytest.fail("no download expected"))
    with pytest.raises(RuntimeError, match="not enough free disk space .* 1.0 GB, the CHIANTI database needs 5.0 GB"):
        ald.install_chianti(config=config)



def test_download_checks_files(backend):
    backend.download(backend.find("Ne++"))  # nothing to download, files present
    with pytest.raises(FileNotFoundError, match="co_2: no wgfa file"):
        backend.download(backend.find("Co+"))
    with pytest.raises(ValueError, match="not available for NLTE data"):
        backend.download(backend.find("Ne++"), nu_range=(0, 10))


@pytest.fixture
def fake_reader(monkeypatch):
    """Replace ChiantiPy by the synthetic ion (the temperatures of the config are used)."""
    calls = []

    def read(name, temperatures, xuvtop, log_path=None):
        calls.append((name, list(temperatures), xuvtop))
        return _ion(name=name)

    monkeypatch.setattr(chianti_mod, "read_chianti_ion", read)
    return calls


def test_convert(backend, fake_reader, xuvtop):
    backend.config.chianti_e_max = 50000.0
    js = ald.download("Ne III", database="chianti", config=backend.config)[0]
    assert fake_reader == [("ne_3", backend.config.chianti_temperatures, xuvtop)]
    assert js == backend.config.output_dir / "chianti" / "Ne_p2" / "20Ne_p2__ne_3.json"
    meta = json.loads(js.read_text())
    assert (meta["database"], meta["dataset"], meta["database_version"]) == ("chianti", "ne_3", "11.0.2")
    assert (meta["molecule"], meta["isotopologue"], meta["formula_hitran"]) == ("Ne++", "20Ne_p2", "20Ne++")
    assert meta["kind"] == "nlte" and meta["n_levels"] == 4 and meta["mass"] == 20.18
    assert [r["key"] for r in meta["references"]] == ["Dere1997", "Dufresne2024"]
    c = meta["chianti"]
    assert (c["ion"], c["spectroscopic"], c["version"], c["e_max"]) == ("ne_3", "Ne III", "11.0.2", 50000.0)
    assert c["theoretical_levels"] == [2] and c["dropped_partners"][0]["name"] == "H+"
    assert c["chianti_levels"] == [1, 4, 2, 5] and c["levels_moved"] == 2
    assert c["swapped"]["e"] == [{"up": 3, "low": 2, "chianti_lvl1": 2, "chianti_lvl2": 4, "factor": 1 / 3}]
    assert [p["name"] for p in meta["collision_partners"]] == ["e"]
    kv = read_kv(js.with_suffix(".kv"))
    assert kv["database"] == "chianti" and kv["partners"] == "e"
    data = read_lamda(js.with_suffix(".dat"))
    assert data.source == "CHIANTI 11.0.2, ion ne_3, read with ChiantiPy " + str(chianti_mod._chiantipy_version()) \
        + "; levels up to E/k = 50000 K"
    # no local paths in the output files (they may be passed on)
    for ext in ("dat", "json", "kv"):
        assert str(xuvtop) not in js.with_suffix(f".{ext}").read_text()
    assert data.collisions[0].partner_text.startswith("4 Ne++ + e -- Ref: CHIANTI 11.0.2: e ref")


def test_numax_sets_level_limit(backend, fake_reader):
    """download(numax=) [cm-1] replaces [chianti] e_max [K] for that download only."""
    js = ald.download("Ne III", database="chianti", numax=10000.0, config=backend.config)[0]
    meta = json.loads(js.read_text())
    assert meta["chianti"]["e_max"] == pytest.approx(10000.0 * C2)
    assert meta["n_levels"] == 3  # level 5 (20000 cm-1) is above the limit now
    assert read_lamda(js.with_suffix(".dat")).source.endswith(f"levels up to E/k = {10000.0 * C2:g} K")
    assert js.name == "20Ne_p2__ne_3.json"  # no selection in the file name
    assert backend.config.chianti_e_max == 1.5e5  # the configuration itself is unchanged
    with pytest.raises(ValueError, match="only numax"):
        ald.download("Ne III", database="chianti", numin=100.0, config=backend.config)
    with pytest.raises(ValueError, match="intensity cutoff is not available for NLTE data"):
        ald.download("Ne III", database="chianti", smin=1e-20, config=backend.config)


def test_download_all(backend, fake_reader):
    """All ions of the local database; an ion without .wgfa file is a failure, not a stop."""
    paths, failed = ald.download_all("chianti", numax=10000.0, config=backend.config)
    assert sorted(p.name for p in paths) == ["1H__h_1.json", "20Ne_p2__ne_3.json"]
    assert [name for name, _ in failed] == ["59Co_p__co_2"] and "no wgfa file" in failed[0][1]
    assert json.loads(paths[0].read_text())["chianti"]["e_max"] == pytest.approx(10000.0 * C2)


def test_check_updates(backend, fake_reader, xuvtop):
    assert backend.check_updates() == []  # no local data
    backend.config.chianti_e_max = 50000.0
    backend.fetch(backend.find("Ne++"))
    assert backend.check_updates() == []
    (xuvtop / "VERSION").write_text("11.0.3\n")
    pinned, report = backend.check_updates()
    assert pinned.title == "astrolinedata is tested with CHIANTI 11.0.2; the database in use is CHIANTI 11.0.3"
    assert (pinned.local_version, pinned.remote_version) == ("11.0.3", "11.0.2")
    assert "ald chianti install" in pinned.details and pinned.species == []
    assert report.species == ["20Ne_p2__ne_3"] and (report.local_version, report.remote_version) == ("11.0.2", "11.0.3")
    assert "download --force" in report.details


# ------------------------------------------------------------ config
def test_config_chianti(tmp_path, monkeypatch):
    monkeypatch.delenv("XUVTOP", raising=False)
    cfg = Config()
    assert cfg.chianti_xuvtop is None and cfg.xuvtop() is None
    assert cfg.chianti_e_max == 1.5e5 and cfg.chianti_temperatures[0] == 10.0 and cfg.chianti_temperatures[-1] == 3e4
    f = tmp_path / "c.toml"
    f.write_text('[chianti]\nxuvtop = "~/chianti"\ne_max = 2e4\ntemperatures = [10, 100, 1000]\n')
    cfg = load_config(f)
    assert cfg.chianti_xuvtop == Path("~/chianti").expanduser() and cfg.xuvtop() == cfg.chianti_xuvtop
    assert cfg.chianti_e_max == 2e4 and cfg.chianti_temperatures == [10.0, 100.0, 1000.0]
    f.write_text(cfg.to_toml())
    assert load_config(f).chianti_temperatures == [10.0, 100.0, 1000.0]
    for bad in ({"chianti_e_max": 0}, {"chianti_temperatures": []}, {"chianti_temperatures": [100, 10]},
                {"chianti_temperatures": [0, 10]}):
        with pytest.raises(ValueError, match="chianti"):
            Config(**bad)


# ------------------------------------------------------------ real database
def _real_xuvtop() -> Path | None:
    """The user's CHIANTI database (read at collection time; the tests remove XUVTOP)."""
    path = os.environ.get("XUVTOP")
    if not path or importlib.util.find_spec("ChiantiPy") is None:
        return None
    path = Path(path).expanduser()
    return path if (path / "VERSION").is_file() and (path / "ne" / "ne_3" / "ne_3.elvlc").is_file() else None


REAL_XUVTOP = _real_xuvtop()


@pytest.mark.skipif(REAL_XUVTOP is None, reason="needs ChiantiPy and a CHIANTI database in XUVTOP")
def test_real_chianti_ne3(config, monkeypatch):
    xuvtop = REAL_XUVTOP
    monkeypatch.setenv("XUVTOP", str(xuvtop))  # restored after the test (ChiantiPy reads it at import)
    js = ald.download("Ne++", database="chianti", config=config)[0]
    data = read_lamda(js.with_suffix(".dat"))
    meta = json.loads(js.read_text())
    assert data.molecule == "Ne++" and data.n_levels >= 5 and data.level_energy[0] == 0.0
    assert data.level_quanta[:3] == ["2s2.2p4_3P2", "2s2.2p4_3P1", "2s2.2p4_3P0"]
    assert data.partners[0] == "e" and len(data.collisions[0].temperatures) > 0
    # the [Ne III] 15.55 micron line (3P1 -> 3P2)
    i = list(zip(data.line_up, data.line_low)).index((2, 1))
    assert abs(299792.458 / data.line_freq[i] - 15.55) < 0.01
    assert meta["database_version"] == (xuvtop / "VERSION").read_text().strip()
