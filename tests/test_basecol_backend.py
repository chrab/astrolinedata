"""BASECOL backend: catalogue, list of sets, selection (stored API responses, no network)."""

import pytest
from test_basecol_client import served  # noqa: F401  (fixture: serves tests/data/basecol_web)

from astrolinedata.backends import NotFoundError, get_backend
from astrolinedata.basecol.sets import BasecolSet
from astrolinedata.net import DownloadError
from astrolinedata.cli import main


@pytest.fixture
def be(seeded_cache):
    return get_backend("basecol", seeded_cache)


def test_catalogue(be, served):  # noqa: F811
    by_formula = {e.formula: e for e in be.catalogue()}
    assert set(by_formula) == {"He", "H2", "HDO", "HCN", "CO+"}  # the electron is a particle, not a target
    co = by_formula["CO+"]
    assert (co.molecule, co.iso_slug, co.dataset, co.database) == ("CO+", "12C-16O_p", "recommended", "basecol")
    assert co.extra["element_id"] == 43 and co.extra["charge"] == 1
    assert co.extra["inchi"] == "InChI=1S/CO/c1-2/q+1" and co.extra["formula"] == "CO+"
    assert (by_formula["HDO"].molecule, by_formula["HDO"].iso_slug) == ("HDO", "")  # isotope layer in the InChI
    assert (by_formula["HCN"].molecule, by_formula["HCN"].iso_slug) == ("HCN", "1H-12C-14N")
    assert by_formula["He"].molecule == "He"
    assert [e.molecule for e in be.list_species()] == [e.molecule for e in be.catalogue()]


def test_list_sets_co_plus(be, served):  # noqa: F811
    sets = be.list_sets("CO+")
    assert [s.id for s in sets] == [384]
    assert isinstance(sets[0], BasecolSet) and sets[0].partner == "e"
    both = be.list_sets("CO+", all_versions=True)
    assert [s.id for s in both] == [116, 384]
    assert {s.id: s.current for s in both} == {116: False, 384: True}
    with pytest.raises(NotFoundError, match="BASECOL"):
        be.list_sets("XYZ")


def test_list_species(be, served):  # noqa: F811
    (iso,) = be.list_species("CO+")
    assert (iso.molecule, iso.iso_slug, iso.dataset, iso.database) == ("CO+", "12C-16O_p", "384", "basecol")
    assert iso.extra["set"].id == 384 and iso.extra["downloaded"] is False
    assert iso.version == "2021-10-29"
    assert be.list_species("XYZ") == []
    # downloaded: the record file of the set is in the output directory
    record = be.output_dir / iso.molecule_dir / "384_e.json"
    record.parent.mkdir(parents=True)
    record.write_text("{}")
    assert be.list_species("CO+")[0].extra["downloaded"] is True


def test_select_default_recommended(be, served):  # noqa: F811
    isos = be.select("HCN")
    assert {i.dataset for i in isos} == {"242", "245", "156", "189", "210", "345", "525", "526"}  # not 329 (p-H2O)
    keys = [(i.extra["set"].partner_id, i.extra["set"].id) for i in isos]
    assert keys == sorted(keys)
    assert all(i.molecule == "HCN" and i.iso_slug == "1H-12C-14N" for i in isos)
    assert isos[0].name == "1H-12C-14N__" + isos[0].dataset


def test_select_ids(be, served):  # noqa: F811
    assert [i.dataset for i in be.select("HCN", dataset="345,526")] == ["345", "526"]
    assert [i.dataset for i in be.select("HCN", dataset="526,345")] == ["345", "526"]  # sorted: partner, ID
    assert {i.dataset for i in be.select("HCN", dataset="345, 526")} == {"345", "526"}
    with pytest.raises(NotFoundError, match="999"):
        be.select("HCN", dataset="999")
    with pytest.raises(NotFoundError, match="329"):  # p-H2O is not a LAMDA partner
        be.select("HCN", dataset="329")
    with pytest.raises(NotFoundError, match="384"):  # a set of another target
        be.select("HCN", dataset="384")
    with pytest.raises(NotFoundError, match="abc"):
        be.select("HCN", dataset="abc")
    # any version of a set can be named
    assert [i.dataset for i in be.select("CO+", dataset="116")] == ["116"]


def test_select_all_current(be, served):  # noqa: F811
    assert [i.dataset for i in be.select("CO+", dataset="all")] == ["384"]
    assert [i.dataset for i in be.select("CO+", all_isotopologues=True)] == ["384"]


def test_select_errors(be, served):  # noqa: F811
    with pytest.raises(NotFoundError, match="BASECOL has no"):
        be.select("XYZ")
    with pytest.raises(NotFoundError, match="spin isomers"):
        be.select("CO+", spin_isomer="para")
    with pytest.raises(NotFoundError, match="13C-16O"):
        be.select("CO+", isotopologue="13C-16O")
    assert [i.dataset for i in be.select("CO+", isotopologue="12C-16O_p")] == ["384"]


def test_find_returns_the_target(be, served):  # noqa: F811
    iso = be.find("CO+")
    assert (iso.dataset, iso.iso_slug, iso.extra["element_id"]) == ("recommended", "12C-16O_p", 43)
    assert be.find("co+").formula == "CO+"
    with pytest.raises(NotFoundError, match="BASECOL"):
        be.find("XYZ")
    assert [e.formula for e in be.search("CO+")] == ["CO+"]


def test_cli_list(seeded_cache, served, capsys, monkeypatch):  # noqa: F811
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    assert main(["list", "basecol", "CO+"]) == 0
    out = capsys.readouterr().out
    for text in ("384", " e ", "rotational", "100-10000", "2001", "yes"):
        assert text in out
    assert "116" not in out


def test_cli_list_all_versions(seeded_cache, served, capsys, monkeypatch):  # noqa: F811
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    assert main(["list", "basecol", "CO+", "--all-versions"]) == 0
    lines = capsys.readouterr().out.splitlines()
    (old,) = [ln for ln in lines if ln.lstrip().startswith("116")]
    assert "(old, see 384)" in old
    (new,) = [ln for ln in lines if ln.lstrip().startswith("384")]
    assert "old" not in new
    assert main(["list", "basecol", "--all-versions"]) == 1  # needs a molecule
    assert main(["list", "lamda", "CO", "--all-versions"]) == 1  # only for BASECOL


def test_cli_list_catalogue(seeded_cache, served, capsys, monkeypatch):  # noqa: F811
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    assert main(["list", "basecol"]) == 0
    out = capsys.readouterr().out
    assert "CO+" in out and "HDO" in out and "electron" not in out
    assert not [r for r in served["requests"] if "search" in r or r.endswith("information")]  # no per-target request


# ------------------------------------------------------------------ API changes: DownloadError, not KeyError
GOOD = {"collisionID": 384, "isVisible": True, "isLastVersion": True, "isRecommended": True}


@pytest.mark.parametrize("entry", [
    {k: v for k, v in GOOD.items() if k != "collisionID"},  # key missing
    {k: v for k, v in GOOD.items() if k != "isRecommended"},
    "384",  # a string instead of a dict
    None,
    {**GOOD, "collisionID": "384"},  # wrong type of the ID
])
def test_malformed_search_entry(be, served, entry):  # noqa: F811
    served["post"] = [entry]
    for call in (lambda: be.list_sets("CO+"), lambda: be.select("CO+"), lambda: be.select("CO+", dataset="384,526"),
                 lambda: be.list_species("CO+")):
        with pytest.raises(DownloadError, match=r"BASECOL API .*collisions/search.*CO\+.*may have changed"):
            call()


def test_malformed_information(be, served, monkeypatch):  # noqa: F811
    from astrolinedata.basecol import client

    for bad in ({"energyTableTarget": "x"}, {"energyTableTarget": {"case": "dcs"}, "energyTableCollider": []}):
        monkeypatch.setattr(client, "information", lambda *a, _b=bad, **k: _b)
        with pytest.raises(DownloadError, match=r"BASECOL API .*384.*information.*may have changed"):
            be.list_sets("CO+")
        with pytest.raises(DownloadError, match=r"BASECOL API .*384"):
            be.select("CO+", dataset="384")
