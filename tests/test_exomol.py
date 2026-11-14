import importlib.util
import json
import shutil
from pathlib import Path

import pytest

from astrolinedata.backends import DatasetChoiceError, NotFoundError, get_backend
from astrolinedata.backends import exomol as exomol_mod
from astrolinedata.backends.exomol import parse_exomol_all, parse_exomol_api
from astrolinedata.formats import check_par, read_pf
from astrolinedata.metadata import write_metadata

# Small raw ExoMol line list (MgH XAB, ~1.1 MB) shipped with the tests
LOCAL_EXOMOL_DATA = Path(__file__).resolve().parent / "data" / "exomol"


def test_parse_exomol_all(data_dir):
    version, entries = parse_exomol_all((data_dir / "exomol.all").read_text())
    assert version == "20261107"
    alcl = [e for e in entries if e.molecule == "AlCl"]
    assert [e.iso_slug for e in alcl] == ["27Al-35Cl", "27Al-37Cl"]
    assert alcl[0].dataset == "YNAT" and alcl[0].version == "20221231"
    assert "Aluminium monochloride" in alcl[0].extra["names"]
    sio = next(e for e in entries if e.iso_slug == "28Si-16O")
    assert sio.molecule == "SiO" and sio.dataset == "SiOUVenIR"


def test_parse_exomol_api(data_dir):
    by_iso = parse_exomol_api(json.loads((data_dir / "exomol_api_SiO.json").read_text()))
    assert set(by_iso) == {"28Si-16O", "28Si-17O", "28Si-18O", "29Si-16O", "30Si-16O"}
    main = {d.name: d for d in by_iso["28Si-16O"]}
    assert set(main) == {"SiOUVenIR", "Kurucz-SiO", "EBJT"}
    assert main["SiOUVenIR"].recommended and not main["EBJT"].recommended
    assert all(d.has_states for d in main.values())
    assert [d.name for d in by_iso["29Si-16O"]] == ["EBJT"]


def test_find(seeded_cache):
    be = get_backend("exomol", seeded_cache)
    sio = be.find("SiO")
    assert (sio.iso_slug, sio.dataset) == ("28Si-16O", "SiOUVenIR")
    assert sio.extra["recommended"] is True
    ebjt = be.find("SiO", "28Si-16O", dataset="EBJT")
    assert ebjt.dataset == "EBJT" and ebjt.extra["recommended"] is False and ebjt.version is None
    assert be.find("SiO", "28si-16o", dataset="ebjt").dataset == "EBJT"  # case-insensitive
    assert be.find("Silicon monoxide").molecule == "SiO"
    # not in exomol.all, no recommended dataset, only one available -> that one
    other = be.find("SiO", "29Si-16O")
    assert (other.molecule, other.iso_slug, other.name) == ("SiO", "29Si-16O", "29Si-16O__EBJT")
    assert other.extra["recommended"] is False
    assert be.find("SiO", "29Si-16O", dataset="EBJT").name == "29Si-16O__EBJT"


def test_find_errors(seeded_cache):
    be = get_backend("exomol", seeded_cache)
    with pytest.raises(NotFoundError, match="Available datasets"):
        be.find("SiO", "28Si-16O", dataset="NOPE")
    with pytest.raises(NotFoundError, match="no line list in ExoMol"):
        be.find("SiO", "99Si-16O")
    with pytest.raises(NotFoundError, match="not found in ExoMol"):
        be.find("NoSuchMolecule")


def test_find_lists_datasets_without_recommendation(seeded_cache, data_dir):
    """Several datasets and none recommended: the user must choose; the error lists them."""
    data = json.loads((data_dir / "exomol_api_SiO.json").read_text())
    linelist = data["(29Si)(16O)"]["linelist"]
    second = json.loads(json.dumps(linelist["EBJT"]).replace("EBJT", "TEST2"))
    second["description"] = "a second line list"
    linelist["TEST2"] = second
    (seeded_cache.cache_for("exomol") / "api" / "SiO.json").write_text(json.dumps(data))

    be = get_backend("exomol", seeded_cache)
    with pytest.raises(DatasetChoiceError) as err:
        be.find("SiO", "29Si-16O")
    assert [d.name for d in err.value.options] == ["EBJT", "TEST2"]
    assert "a second line list" in str(err.value) and "--dataset" in str(err.value)
    assert be.find("SiO", "29Si-16O", dataset="TEST2").dataset == "TEST2"


def test_check_updates(seeded_cache, data_dir, monkeypatch):
    be = get_backend("exomol", seeded_cache)
    out = be.output_dir / "SiO"
    out.mkdir(parents=True)
    write_metadata(
        out / "28Si-16O__EBJT.json",
        {"database": "exomol", "molecule": "SiO", "isotopologue": "28Si-16O", "dataset": "EBJT",
         "database_version": "20160101"},
    )
    remote = json.loads((data_dir / "28Si-16O__EBJT.def.json").read_text())
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: remote)
    monkeypatch.setattr(exomol_mod, "get_text", lambda url: (data_dir / "exomol.all").read_text())
    reports = be.check_updates()
    versions = [r for r in reports if r.remote_version == "20160726"]
    assert versions and versions[0].local_version == "20160101"
    assert any("recommends the dataset SiOUVenIR" in r.title for r in reports)


HAVE_PYEXOCROSS = importlib.util.find_spec("pyexocross") is not None


@pytest.mark.skipif(not HAVE_PYEXOCROSS, reason="PyExoCross not installed")
def test_convert_mgh_with_pyexocross(seeded_cache):
    """Full PyExoCross conversion of a small, already downloaded line list (no network).

    PyExoCross must not be imported by the test itself: it stores sys.stdout at
    import time, and importing it the wrong way was a real bug.
    """
    be = get_backend("exomol", seeded_cache)
    iso = be.find("MgH", "24Mg-1H")
    assert iso.dataset == "XAB"
    shutil.copytree(LOCAL_EXOMOL_DATA / "MgH" / "24Mg-1H" / "XAB", be._raw_dir(iso))
    be.download(iso)  # cached: must not download
    meta_path = be.fetch(iso)

    meta = json.loads(meta_path.read_text())
    assert meta["abundance_scaled"] is False
    assert meta["line_list"]["species_id"] == 991
    assert meta["files"]["def"] == "24Mg-1H__XAB.def.json"
    assert check_par(meta_path.with_suffix(".par")).ok
    t, q = read_pf(meta_path.with_suffix(".pf"))
    assert t[0] == 5.0 and t[-1] == 10000.0 and len(t) == 2000
    assert {r["key"] for r in meta["references"]} >= {"Tennyson2024", "Zhang2024"}
    assert not (be.cache_dir / "_work" / iso.name).exists()
