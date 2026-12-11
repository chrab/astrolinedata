"""CDMS backend: species list, find, download/convert (no collision partners), numax, updates."""

import json
from pathlib import Path

import pytest
import requests

from astrolinedata import net
from astrolinedata.backends import DatasetChoiceError, NotFoundError, get_backend
from astrolinedata.backends import catbackend as catbackend_mod
from astrolinedata.backends import cdms as cdms_mod
from astrolinedata.backends.catbackend import is_ground_state
from astrolinedata.backends.cdms import parse_entry_doc, parse_species_list
from astrolinedata.metadata import read_kv
from pylamda import read as read_lamda

DATA = Path(__file__).parent / "data" / "cdms_web"


class FakeResponse:
    def __init__(self, text: str):
        self.text = text
        self.encoding = "utf-8"
        self.status_code = 200

    def raise_for_status(self):
        pass


@pytest.fixture
def served(monkeypatch):
    """Serve CDMS entry files from tests/data/cdms_web; ``texts`` overrides URLs."""
    state = {"texts": {}, "requests": []}

    def text_of(url):
        state["requests"].append(url)
        if url in state["texts"]:
            return state["texts"][url]
        path = DATA / url.rsplit("/", 1)[1]
        if not path.is_file():
            raise net.DownloadError(f"cannot fetch {url}: 404 Not Found")
        return path.read_text(encoding="utf-8")

    def get(url, timeout=None, headers=None):
        try:
            return FakeResponse(text_of(url))
        except net.DownloadError as exc:
            raise requests.HTTPError(str(exc)) from None

    monkeypatch.setattr(catbackend_mod.requests, "get", get)
    monkeypatch.setattr(net, "get_text", lambda url, timeout=None: text_of(url))
    monkeypatch.setattr(cdms_mod, "get_text", lambda url, timeout=None: text_of(url))
    return state


# ------------------------------------------------------------------ parsing
def test_parse_species_list():
    rows = parse_species_list((DATA / "partition_function.html").read_text())
    assert [r["tag"] for r in rows] == [20502, 27501, 28503, 28513, 28519, 29501, 38508]
    co = next(r for r in rows if r["tag"] == 28503)
    assert co["name"] == "CO, v=0" and co["n_lines"] == 95
    assert co["q300"] == pytest.approx(10 ** 2.0369)
    with pytest.raises(ValueError, match="no entries"):
        parse_species_list("<pre>\n</pre>")


def test_parse_entry_doc():
    doc = parse_entry_doc((DATA / "e028513.cat").read_text())
    assert (doc.version, doc.date, doc.q300) == ("2*", "Aug. 2013", 212.7784)
    assert doc.dipole == {"a": 2.61}
    assert not doc.unit_dipole and "Spezzano" in doc.text
    doc = parse_entry_doc("Version|1\ncomments|A unit dipole moment was used.\n")
    assert doc.unit_dipole


def test_ground_state():
    assert is_ground_state("") and is_ground_state("v=0") and is_ground_state("vt=0")
    assert not is_ground_state("v=1") and not is_ground_state("v=1-3") and not is_ground_state("v2=1")


# ------------------------------------------------------------------ catalogue
def test_catalogue_and_find(seeded_cache):
    be = get_backend("cdms", seeded_cache)
    cat = be.catalogue()
    assert len(cat) == 7
    by_tag = {e.extra["tag"]: e for e in cat}
    assert (by_tag[28513].molecule, by_tag[28513].iso_slug, by_tag[28513].dataset) == ("CO+", "12C-16O_p", "c028513")
    assert by_tag[38508].iso_slug == ""  # c-C3H2: listed, not mapped
    assert be.find("CO").dataset == "c028503"
    assert be.find("CO+").dataset == "c028513"  # v=0 rather than v=1
    assert be.find("CO+", dataset="28519").dataset == "c028519"
    assert be.find("CO", "13C-16O").dataset == "c029501"
    assert be.find("C-13-O").dataset == "c029501"  # the database's name
    assert be.find("c-C3H2").dataset == "c038508"
    with pytest.raises(NotFoundError, match="main isotopologue of H2O; give one of: 2H2-16O"):
        be.find("H2O")
    with pytest.raises(NotFoundError, match="no dataset 'c999999'"):
        be.find("CO", dataset="c999999")
    with pytest.raises(NotFoundError, match="spin isomers"):
        be.find("CO", spin_isomer="ortho")
    with pytest.raises(NotFoundError, match="no species 'XyZ'"):
        be.find("XyZ")
    assert [e.dataset for e in be.select("CO+", dataset="all")] == ["c028513", "c028519"]


def test_choice_without_ground_state(seeded_cache, monkeypatch):
    be = get_backend("cdms", seeded_cache)
    cat = [e for e in be.catalogue() if e.extra["tag"] != 28513]  # only CO+, v=1 left ...
    for e in cat:
        if e.extra["tag"] == 28519:
            cat.append(type(e)(**{**e.__dict__, "dataset": "c028520", "extra": {**e.extra, "tag": 28520,
                                                                                    "state": "v=2"}}))
            break
    be._catalogue = cat
    with pytest.raises(DatasetChoiceError, match="several entries for CO\\+"):
        be.find("CO+")


# ------------------------------------------------------------------ download
def test_download_convert(seeded_cache, served):
    import astrolinedata as ald

    (path,) = ald.download("CO+", database="cdms", config=seeded_cache)
    assert path.name == "12C-16O_p__c028513.json" and path.parent.name == "CO_p"
    meta = json.loads(path.read_text())
    assert (meta["database"], meta["dataset"], meta["database_version"]) == ("cdms", "c028513", "2*")
    assert (meta["n_levels"], meta["n_lines"], meta["collision_partners"]) == (75, 97, [])
    assert [r["key"] for r in meta["references"]] == ["Muller2005", "Endres2016"]
    assert meta["cdms"]["q300"] == 212.7784 and meta["cdms"]["dipole"] == {"a": 2.61}
    assert meta["cdms"]["e_max"] is None
    kv = read_kv(path.with_suffix(".kv"))
    assert kv["n_partners"] == "0" and kv["n_levels"] == "75"
    data = read_lamda(path.with_suffix(".dat"))
    assert data.collisions == [] and data.n_levels == 75
    assert data.line_a[0] == pytest.approx(4.309e-5, rel=1e-3)
    assert data.level_reference.startswith("CDMS CO+, v=0 (tag 28513, version 2*, Aug. 2013)")
    assert any("No collision data" in n for n in data.notes)
    n = len(served["requests"])
    ald.download("CO+", database="cdms", config=seeded_cache)  # cached: no new request
    assert len(served["requests"]) == n


def test_cdms_json_quanta(seeded_cache, served):
    import astrolinedata as ald

    (path,) = ald.download("CO+", database="cdms", config=seeded_cache)
    meta = json.loads(path.read_text())
    assert meta["cdms"]["quanta"] == ["N", "J"] and meta["cdms"]["qnfmt"] == 112


def test_dipole_table(seeded_cache, monkeypatch):
    be = get_backend("cdms", seeded_cache)
    iso = be.find("CO+")
    doc = parse_entry_doc((DATA / "e028513.cat").read_text())
    doc.unit_dipole = True
    monkeypatch.setattr(cdms_mod, "dipole_table", lambda: {})
    assert be.dipole_factor(iso, doc)[0] == 1.0  # no entry: unfixed
    monkeypatch.setattr(cdms_mod, "dipole_table", lambda: {"28513": {"mu": 2.5, "reference": "test"}})
    factor, notes = be.dipole_factor(iso, doc)
    assert factor == pytest.approx(6.25)
    assert any("2.5" in n and "test" in n for n in notes)
    doc.unit_dipole = False  # the intensities use the true dipole moment: the table is not needed
    assert be.dipole_factor(iso, doc)[0] == 1.0


def test_dipole_table_file():
    """The shipped table is valid: tag -> mu [D] and a reference."""
    table = cdms_mod.dipole_table()
    for tag, entry in table.items():
        assert tag.isdigit() and entry["mu"] > 0 and entry["reference"]


def test_numax_level_limit(seeded_cache, served):
    import astrolinedata as ald

    (path,) = ald.download("CO", database="cdms", numax=100.0, config=seeded_cache)
    meta = json.loads(path.read_text())
    assert meta["n_levels"] == 7 and meta["cdms"]["e_max"] == 100.0
    with pytest.raises(ValueError, match="only numax"):
        ald.download("CO", database="cdms", numin=10.0, config=seeded_cache)
    with pytest.raises(ValueError, match="not available for NLTE data"):
        ald.download("CO", database="cdms", smin=1e-30, config=seeded_cache)


def test_download_all_numax(seeded_cache, served):
    import astrolinedata as ald

    paths, failed = ald.download_all("cdms", numax=50.0, config=seeded_cache)
    names = sorted(p.name for p in paths)
    assert "12C-16O__c028503.json" in names and "12C-16O_p__c028513.json" in names
    assert all(json.loads(p.read_text())["cdms"]["e_max"] == 50.0 for p in paths)
    assert failed  # entries without served files: 404, each skipped
    with pytest.raises(ValueError, match="not available for lamda"):
        ald.download_all("lamda", numax=50.0, config=seeded_cache)


def test_check_updates(seeded_cache, served):
    import astrolinedata as ald

    be = get_backend("cdms", seeded_cache)
    assert be.check_updates() == []  # nothing local: no request
    assert served["requests"] == []
    ald.download("CO+", database="cdms", config=seeded_cache)
    assert be.check_updates() == []  # same version
    url = cdms_mod.BASE_URL + "e028513.cat"
    served["texts"][url] = (DATA / "e028513.cat").read_text().replace("Version|2*", "Version|3")
    (item,) = be.check_updates()
    assert item.local_version == "2*" and item.remote_version == "3"
    assert item.species == ["12C-16O_p__c028513"]


def test_cli_list(seeded_cache, monkeypatch, capsys):
    from astrolinedata.cli import main

    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    assert main(["list", "cdms", "CO+"]) == 0
    out = capsys.readouterr().out
    assert "c028513" in out and "CDMS: CO+, v=0" in out and "12C-16O_p" in out
