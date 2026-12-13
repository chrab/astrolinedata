"""Tests against the real HITRAN and ExoMol servers (run with ``pytest --network``)."""

import importlib.util
import json

import numpy as np
import pytest

import pylamda

import astrolinedata as ald
from astrolinedata.formats import check_par, read_par, read_pf

HAVE_PYEXOCROSS = importlib.util.find_spec("pyexocross") is not None

pytestmark = pytest.mark.network


def test_hitran_catalogue_and_download(config):
    entries = ald.list_species("hitran", "CO", config=config, refresh=True)
    assert any(e.iso_slug == "13C-18O" for e in entries)

    (meta_path,) = ald.download("CO", "13C-18O", "hitran", config=config)
    meta = json.loads(meta_path.read_text())
    check = check_par(meta_path.with_suffix(".par"))
    assert check.ok and check.n_lines == meta["n_lines"] > 100
    t, q = read_pf(meta_path.with_suffix(".pf"))
    assert t[0] == 5.0 and q[0] > 0
    assert isinstance(ald.check_updates("hitran", config=config), list)


def test_exomol_catalogue_and_search(config):
    hits = ald.search("MgH", config=config)
    assert any(e.iso_slug == "24Mg-1H" for e in hits["exomol"])


@pytest.mark.skipif(not HAVE_PYEXOCROSS, reason="PyExoCross not installed")
def test_exomol_download_and_convert(config):
    (meta_path,) = ald.download("MgH", "24Mg-1H", "exomol", config=config)
    assert check_par(meta_path.with_suffix(".par")).ok
    assert isinstance(ald.check_updates("exomol", config=config), list)


@pytest.mark.large
@pytest.mark.skipif(not HAVE_PYEXOCROSS, reason="PyExoCross not installed")
def test_exomol_intensity_cutoff_close_to_hitran(config):
    """CH3 in 0-200 cm-1: ExoMol AYYJ cut at HITRAN's weakest S is close to HITRAN.

    HITRAN lists CH3 lines down to S(296 K) ~ 1e-28; ExoMol has every computed
    transition (5.4 million in 0-200 cm-1). With HITRAN's lowest S as cutoff the two
    lists should be alike (measured: 1420 vs 1140 lines, total S 1.36e-23 vs
    1.50e-23). Downloads ~350 MB (one ExoMol wavenumber segment and the states), runs
    ~15-25 minutes and needs ~9 GB of memory.
    """
    (hit_path,) = ald.download("CH3", "12C-1H3", "hitran", config=config)
    hit = read_par(hit_path.with_suffix(".par"))
    smin = float(hit["sw"].min())
    assert smin == pytest.approx(1e-28 * 0.9884, rel=1e-3)  # HITRAN's CH3 cutoff x abundance

    (exo_path,) = ald.download(
        "CH3", "12C-1H3", "exomol", numax=200, smin=smin, allow_large=True, config=config
    )  # the 0-1000 cm-1 segment has 32 million transitions
    assert exo_path.name == f"12C-1H3__AYYJ__0-200__Smin{smin:.4g}.json"
    meta = json.loads(exo_path.read_text())
    assert meta["smin"] == smin and meta["nu_range"] == [0.0, 200.0]
    exo = read_par(exo_path.with_suffix(".par"))
    assert len(exo["nu"]) == meta["n_lines"]
    assert exo["sw"].min() >= smin and exo["nu"].max() <= 200.0

    in_range = hit["nu"] <= 200.0
    h_nu, h_sw = hit["nu"][in_range], hit["sw"][in_range]
    # similar number of lines and total intensity
    assert 0.8 < len(exo["nu"]) / len(h_nu) < 1.5
    assert exo["sw"].sum() / h_sw.sum() == pytest.approx(1.0, abs=0.15)
    # the strong lines agree: about as many, and each strong HITRAN line has an ExoMol
    # line close by (computed positions differ by up to ~0.6 cm-1 in these bands)
    strong = 1e-25
    assert abs(int((exo["sw"] >= strong).sum()) - int((h_sw >= strong).sum())) <= 5
    e_nu = np.sort(exo["nu"])
    for nu in h_nu[h_sw >= strong]:
        i = np.clip(np.searchsorted(e_nu, nu), 1, len(e_nu) - 1)
        assert min(abs(e_nu[i] - nu), abs(e_nu[i - 1] - nu)) < 1.0, nu


def test_lamda_download_and_convert(config):
    """LAMDA: catalogue from the live pages, one small datafile, update check."""
    entries = ald.list_species("lamda", "CO", config=config, refresh=True)
    assert {e.dataset for e in entries} >= {"co", "13co"}
    (meta_path,) = ald.download("HCO+", database="lamda", config=config)
    meta = json.loads(meta_path.read_text())
    assert meta["kind"] == "nlte" and meta["n_levels"] > 10 and meta["database_version"]
    data = pylamda.read(meta_path.with_suffix(".dat"))
    assert data.partners and data.n_lines == meta["n_lines"]
    assert isinstance(ald.check_updates("lamda", config=config), list)


def test_emaa_download_and_convert(config):
    """EMAA: species list, details page, partner list, POST download, BibTeX, update check."""
    (meta_path,) = ald.download("CO", database="emaa", config=config)
    meta = json.loads(meta_path.read_text())
    assert meta["kind"] == "nlte" and meta["emaa"]["type"] == "Rotation" and meta["database_version"]
    assert set(p["name"] for p in meta["collision_partners"]) <= {"p-H2", "o-H2", "H", "He", "e", "H2", "H+"}
    assert any(r["key"].startswith("EMAA_CO_Rotation_") for r in meta["references"])
    assert pylamda.read(meta_path.with_suffix(".dat")).n_levels == meta["n_levels"]
    assert isinstance(ald.check_updates("emaa", config=config), list)


def test_cdms_download_and_convert(config):
    """CDMS: species list, entry and documentation, LAMDA file without partners, update check."""
    entries = ald.list_species("cdms", "CO+", config=config, refresh=True)
    assert {e.dataset for e in entries} >= {"c028513"}
    (meta_path,) = ald.download("CO+", database="cdms", config=config)
    meta = json.loads(meta_path.read_text())
    assert meta["kind"] == "nlte" and meta["collision_partners"] == [] and meta["database_version"]
    assert meta["cdms"]["q300"] > 200 and meta["cdms"]["dipole"]
    data = pylamda.read(meta_path.with_suffix(".dat"))
    assert data.collisions == [] and data.n_lines == meta["n_lines"] > 50
    assert ald.check_updates("cdms", config=config) == []


@pytest.mark.large
def test_chianti_install(config):
    """CHIANTI: download the pinned database from Zenodo (about 600 MB), then read its catalogue."""
    path = ald.install_chianti(config=config)
    assert path == config.cache_dir / "chianti" / "database" / "11.0.2"
    assert (path / "VERSION").read_text().strip() == "11.0.2"
    assert {"ne_3", "fe_13", "o_1"} <= {e.dataset for e in ald.list_species("chianti", config=config)}
