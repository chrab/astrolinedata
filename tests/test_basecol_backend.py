"""BASECOL backend: catalogue, list of sets, selection (stored API responses, no network)."""

import json
from pathlib import Path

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


# ------------------------------------------------------------------ download, record, updates
SET_FILES = ("information.json", "rates.txt", "levels_target.txt", "levels_collider.txt")


def _record_of(be, name="384_e"):
    import json

    return json.loads((be.output_dir / "CO_p" / f"{name}.json").read_text(encoding="utf-8"))


def _basecol_requests(state: dict) -> list[str]:
    return [r for r in state["requests"] if "basecoltext" in r]


def test_download_files(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    (path,) = ald.download("CO+", database="basecol", config=seeded_cache)
    out = seeded_cache.output_dir / "basecol" / "CO_p"
    assert path == out / "384_e.json"
    directory = out / "384_e"
    assert sorted(p.name for p in directory.iterdir()) == sorted(SET_FILES)
    assert not list(out.glob("*.dat")) and not list(out.glob("*.kv"))
    # the original files, unchanged
    data = Path(__file__).parent / "data" / "basecol_web"
    assert (directory / "rates.txt").read_text(encoding="utf-8") == (data / "rates_384.txt").read_text(encoding="utf-8")
    assert (directory / "levels_target.txt").read_text(encoding="utf-8") == (data / "levels_294.txt").read_text(encoding="utf-8")
    assert (directory / "levels_collider.txt").read_text(encoding="utf-8") == (data / "levels_67.txt").read_text(encoding="utf-8")
    assert json.loads((directory / "information.json").read_text(encoding="utf-8"))["collisionID"] == 384
    meta = json.loads(path.read_text(encoding="utf-8"))
    assert (meta["database"], meta["dataset"], meta["database_version"]) == ("basecol", "384", "2021-10-29")
    assert (meta["molecule"], meta["isotopologue"], meta["formula"]) == ("CO+", "12C-16O_p", "CO+")
    assert meta["basecol"]["partner"] == "e" and meta["basecol"]["id"] == 384
    assert meta["basecol"]["directory"] == "384_e" and meta["files"] == {"directory": "384_e"}
    assert meta["basecol"]["urls"]["rates"].endswith("collision/id/384/rates/basecoltext")
    assert meta["basecol"]["urls"]["levels_target"].endswith("energytable/id/294/levels/basecoltext")
    assert meta["basecol"]["urls"]["levels_collider"].endswith("energytable/id/67/levels/basecoltext")
    assert meta["basecol"]["urls"]["information"].endswith("collision/id/384/information")
    assert meta["basecol"]["date"]
    assert meta["basecol"]["t_range"] == [100.0, 10000.0]


def test_download_completes_partial(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    directory = seeded_cache.output_dir / "basecol" / "CO_p" / "384_e"
    (directory / "rates.txt").unlink()
    served["requests"].clear()
    ald.download("CO+", database="basecol", config=seeded_cache)
    assert [r for r in served["requests"] if r.endswith("basecoltext")] == [
        "https://basecol.vamdc.eu/api/collision/id/384/rates/basecoltext"]
    assert (directory / "rates.txt").is_file()


def test_download_cached(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    served["requests"].clear()
    ald.download("CO+", database="basecol", config=seeded_cache)
    assert _basecol_requests(served) == []
    ald.download("CO+", database="basecol", force=True, config=seeded_cache)
    assert len(_basecol_requests(served)) == 3


def test_download_empty_file_fails(seeded_cache, served, monkeypatch):  # noqa: F811
    import astrolinedata as ald
    from astrolinedata.basecol import client

    monkeypatch.setattr(client, "rates_text", lambda collision_id: "  \n")
    with pytest.raises(DownloadError, match="BASECOL API .*rates"):
        ald.download("CO+", database="basecol", config=seeded_cache)
    assert not (seeded_cache.output_dir / "basecol" / "CO_p" / "384_e" / "rates.txt").exists()
    assert not (seeded_cache.output_dir / "basecol" / "CO_p" / "384_e.json").exists()  # no record without the data


@pytest.mark.parametrize("key", ["rates_text", "levels_text"])
def test_download_html_answer_fails(seeded_cache, served, monkeypatch, key):  # noqa: F811
    """An HTML page with status 200 is not stored as a BASECOL table (it would be skipped later)."""
    import astrolinedata as ald
    from astrolinedata.basecol import client

    monkeypatch.setattr(client, key, lambda _id: "<html><body>Service unavailable</body></html>\n")
    with pytest.raises(DownloadError, match="BASECOL API .*basecoltext.*not a BASECOL"):
        ald.download("CO+", database="basecol", config=seeded_cache)
    directory = seeded_cache.output_dir / "basecol" / "CO_p" / "384_e"
    name = "rates.txt" if key == "rates_text" else "levels_target.txt"
    assert not (directory / name).exists() and not (directory / f"{name}.part").exists()
    assert not (seeded_cache.output_dir / "basecol" / "CO_p" / "384_e.json").exists()


def test_record_date_kept_without_download(seeded_cache, served):  # noqa: F811
    """The record date is the date of the download: a call that fetches nothing keeps it."""
    import astrolinedata as ald

    (record,) = ald.download("CO+", database="basecol", config=seeded_cache)
    meta = json.loads(record.read_text(encoding="utf-8"))
    meta["basecol"]["date"] = "2000-01-01T00:00:00+00:00"
    record.write_text(json.dumps(meta), encoding="utf-8")
    ald.download("CO+", database="basecol", config=seeded_cache)  # nothing to fetch
    assert json.loads(record.read_text(encoding="utf-8"))["basecol"]["date"] == "2000-01-01T00:00:00+00:00"
    (record.parent / "384_e" / "rates.txt").unlink()  # completed: a new date
    ald.download("CO+", database="basecol", config=seeded_cache)
    assert json.loads(record.read_text(encoding="utf-8"))["basecol"]["date"] != "2000-01-01T00:00:00+00:00"


def test_record_date_without_record(seeded_cache, served):  # noqa: F811
    """Files present, record missing, nothing fetched: the date is that of the newest file."""
    import os

    import astrolinedata as ald

    (record,) = ald.download("CO+", database="basecol", config=seeded_cache)
    record.unlink()
    for path in (record.parent / "384_e").iterdir():
        os.utime(path, (946684800, 946684800))  # 2000-01-01T00:00:00Z
    ald.download("CO+", database="basecol", config=seeded_cache)
    assert json.loads(record.read_text(encoding="utf-8"))["basecol"]["date"] == "2000-01-01T00:00:00+00:00"


def test_cli_local_basecol(seeded_cache, served, capsys, monkeypatch):  # noqa: F811
    import astrolinedata as ald

    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    (record,) = ald.download("CO+", database="basecol", config=seeded_cache)
    date = json.loads(record.read_text(encoding="utf-8"))["basecol"]["date"][:10]
    assert main(["local", "--db", "basecol"]) == 0
    (line,) = capsys.readouterr().out.splitlines()
    for text in ("basecol", "CO+", "set 384", "partner=e", "levels=5", "T=100-10000 K", f"downloaded {date}"):
        assert text in line
    assert "None" not in line and "Q:" not in line


def test_convert_needs_download(be, served):  # noqa: F811
    (iso,) = be.select("CO+")
    with pytest.raises(FileNotFoundError, match="download"):
        be.convert(iso)


def test_local_lists_sets(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    (meta,) = ald.local_species("basecol", config=seeded_cache)
    assert meta["dataset"] == "384" and meta["_path"].endswith("CO_p/384_e.json")
    (iso,) = get_backend("basecol", seeded_cache).list_species("CO+")
    assert iso.extra["downloaded"] is True


def test_references(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    meta = _record_of(get_backend("basecol", seeded_cache))
    refs = meta["references"]
    assert refs[0]["key"] == "Dubernet2024" and refs[0]["doi"] == "10.1051/0004-6361/202348233"
    assert [r["doi"] for r in refs[1:]] == ["10.1046/j.1365-8711.2001.04480.x"]
    assert refs[1]["key"] == "basecol384_1"
    out = seeded_cache.output_dir / "refs.bib"
    assert ald.export_references(out, "basecol", config=seeded_cache) >= 2
    assert "Dubernet" in out.read_text(encoding="utf-8")


def test_check_updates_current(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    assert get_backend("basecol", seeded_cache).check_updates() == []


def test_check_updates_no_longer_current(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    served["post"] = [{**e, "isLastVersion": False} if e["collisionID"] == 384 else e
                      for e in json.loads((Path(__file__).parent / "data/basecol_web/search_CO+.json").read_text())]
    (info,) = get_backend("basecol", seeded_cache).check_updates()
    assert info.database == "basecol" and info.species == ["384_e"]
    assert "384" in info.title and "no longer current" in info.title
    assert info.local_version == "2021-10-29" and info.remote_version is None


def test_check_updates_newer_set(seeded_cache, served):  # noqa: F811
    """A downloaded old version (116) is replaced by the current set (384, previous = 116)."""
    be = get_backend("basecol", seeded_cache)
    (be.output_dir / "CO_p").mkdir(parents=True)
    (be.output_dir / "CO_p" / "116_e.json").write_text(json.dumps({
        "database": "basecol", "dataset": "116", "molecule": "CO+", "isotopologue": "12C-16O_p", "formula": "CO+",
        "database_version": "2001-01-01", "basecol": {"id": 116}}))
    (info,) = be.check_updates()  # only one: 384 is not reported as "new set" because it replaces 116
    assert info.species == ["116_e"] and info.remote_version == "384" and info.local_version == "2001-01-01"
    assert "384" in info.title


def test_check_updates_new_recommended_set(seeded_cache, served):  # noqa: F811
    """HCN: a downloaded set and a current recommended set (other collider) that is not downloaded."""
    be = get_backend("basecol", seeded_cache)
    be.fetch(be.select("HCN", dataset="526")[0])  # the stored responses have the files of 526 only
    infos = be.check_updates()
    reported = {i.title for i in infos}
    wanted = {i.dataset for i in be.select("HCN")} - {"526"}
    assert len(infos) == len(wanted)
    assert all(i.database == "basecol" and i.species == [] for i in infos)
    for dataset in wanted:
        assert any(dataset in t for t in reported)


def test_check_updates_without_local_data(seeded_cache, served):  # noqa: F811
    assert get_backend("basecol", seeded_cache).check_updates() == []
    assert served["requests"] == []


def test_check_updates_failure(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    ald.download("CO+", database="basecol", config=seeded_cache)
    served["post"] = {"not": "a list"}
    (info,) = get_backend("basecol", seeded_cache).check_updates()
    assert "failed" in info.title and "BASECOL API" in info.details


def test_download_all_refused(seeded_cache):  # noqa: F811
    import astrolinedata as ald

    with pytest.raises(ValueError, match="per molecule"):
        ald.download_all("basecol", config=seeded_cache)


def _information_requests(state: dict) -> set[str]:
    """IDs of the sets whose ``information`` was requested."""
    return {r.split("/")[-2] for r in state["requests"] if r.endswith("/information")}


def test_download_requests_information_of_selected_sets_only(seeded_cache, served):  # noqa: F811
    """api.download asks for the information of the selected sets, not of the other current sets (45)."""
    import astrolinedata as ald

    be = get_backend("basecol", seeded_cache)
    assert 45 in {e["collisionID"] for e in json.loads(
        (Path(__file__).parent / "data/basecol_web/search_HCN.json").read_text())
        if e["isVisible"] and e["isLastVersion"] and not e["isRecommended"]}  # the premise of the test
    served["requests"].clear()
    # only the files of 526 are stored, so the other sets fail later: look at the requests until then
    (path,) = ald.download("HCN", database="basecol", dataset="526", config=seeded_cache)
    assert path.name == "526_" + be.select("HCN", dataset="526")[0].extra["set"].partner + ".json"
    assert _information_requests(served) == {"526"}


def test_download_default_requests_information_of_recommended_sets_only(seeded_cache, served):  # noqa: F811
    import astrolinedata as ald

    entries = json.loads((Path(__file__).parent / "data/basecol_web/search_HCN.json").read_text())
    recommended = {str(e["collisionID"]) for e in entries if e["isVisible"] and e["isLastVersion"] and e["isRecommended"]}
    served["requests"].clear()
    with pytest.raises(DownloadError):  # rates of the other sets are not stored; the requests before count
        ald.download("HCN", database="basecol", config=seeded_cache)
    asked = _information_requests(served)
    assert asked and asked <= recommended and "45" not in asked  # 45: current, not recommended
