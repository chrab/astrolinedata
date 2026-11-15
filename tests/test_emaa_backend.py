"""EMAA backend: species names, catalogue, find, download/convert, update check."""

import json
from pathlib import Path

import pytest

from astrolinedata import net
from astrolinedata.backends import DatasetChoiceError, NotFoundError, get_backend
from astrolinedata.backends import emaa as emaa_mod
from astrolinedata.backends.emaa import parse_species_name, parse_whatsnew, type_name
from astrolinedata.formats.lamda import read_lamda, write_lamda
from astrolinedata.metadata import read_kv

DATA = Path(__file__).parent / "data"
WEB = DATA / "emaa_web"
FILES = {"47887cb9": WEB / "HCN.Rotation.47887cb9.radex", "3d0e1a5c": DATA / "emaa" / "CO.Rotation.3d0e1a5c.radex"}
BIBTEX = "@article{Hernandez2017,\n  title = {HCN}, doi = {10.1093/mnras/stx422},\n}"


@pytest.fixture
def served(monkeypatch):
    """Serve EMAA downloads, BibTeX and pages from saved files instead of the network."""
    state = {"posts": [], "texts": {}, "files": dict(FILES)}

    def post(self, url, data):
        state["posts"].append((url, data))
        return Path(state["files"][data["file-import"]]).read_text()

    def get_text(url, timeout=None):
        if url in state["texts"]:
            return state["texts"][url]
        if "details-bibtex" in url:
            return BIBTEX
        raise net.DownloadError(f"not served in the test: {url}")

    monkeypatch.setattr(emaa_mod.EmaaBackend, "_post", post)
    monkeypatch.setattr(emaa_mod, "get_text", get_text)
    monkeypatch.setattr(net, "get_text", get_text)
    return state


# ------------------------------------------------------------------- names
@pytest.mark.parametrize("name, isomer, molecule_key, slug", [
    ("CO", None, "CO", "12C-16O"),
    ("ortho-H2[18O]", "ortho", "H2O", "1H2-18O"),
    ("CC[33S]", None, "C2S", "12C2-33S"),
    ("A-HCOOCH3", "A", "HCO2CH3", "1H-12C-16O2-12C-1H3"),  # same slug as LAMDA's ahcooch3.dat
    ("ortho-c-[13C]C2H2", "ortho", "c-C3H2", "13C-12C2-1H2"),
    ("D[13C]O+", None, "HCO+", "2H-13C-16O_p"),
    ("para-NHD2", "para", "NH3", "14N-1H-2H2"),
    ("ortho-D2H+", "ortho", "H3+", "2H2-1H_p"),  # as LAMDA's o-d2h+.dat
    ("C4H-", None, "C4H-", "12C4-1H_m"),
])
def test_parse_species_name(name, isomer, molecule_key, slug):
    p = parse_species_name(name)
    assert (p.spin_isomer, p.key, p.iso_slug) == (isomer, molecule_key, slug)


def test_type_names_and_news():
    assert [type_name(t) for t in ("Rotation", "Hyperfine Structure", "Rovibration", "Hyperfine-hot")] == [
        "rot", "hfs", "rovib", "hfs-hot"]
    assert type_name("Some New Type") == "some-new-type"
    news = parse_whatsnew((WEB / "whatsnew.html").read_text())
    assert news[0].date.isoformat() == "2026-10-12" and news[0].text.startswith("Added datafiles for rotational")
    assert "HN13C" in news[0].text  # <SUP>13</SUP> removed


# ------------------------------------------------------------------- catalogue / find
def test_catalogue_and_find(seeded_cache):
    be = get_backend("emaa", seeded_cache)
    assert be.kind == "nlte"
    cat = {e.extra["species"]: e for e in be.catalogue()}
    assert len(cat) == 141
    assert cat["CC[33S]"].molecule == "CCS"  # molecule of the main species
    assert cat["ortho-H2D+"].molecule == "H3+" and cat["HD"].molecule == "H2"
    assert cat["[13C]O"].molecule == "CO" and cat["[13C]O"].iso_slug == "13C-16O"
    with pytest.raises(DatasetChoiceError) as err:
        be.find("HCN")
    assert {o.name for o in err.value.options} == {"rot", "hfs", "hfs-hot"}
    rot = next(o for o in err.value.options if o.name == "rot")
    assert "22 levels" in rot.description and "partners e, He, p-H2, o-H2" in rot.description
    assert "--dataset all" in str(err.value)
    hcn = be.find("HCN", dataset="Rotation")
    assert (hcn.dataset, hcn.version, hcn.extra["type_id"]) == ("rot", "2021-09-18", "47887cb9")
    assert hcn.name == "1H-12C-14N__rot"
    co = be.find("CO")  # one current type; the archived one is not offered
    assert (co.dataset, co.version) == ("rot", "2023-03-25")
    old = be.find("CO", dataset="rot-2021-12-21")
    assert old.extra["archived"] and old.name == "12C-16O__rot-2021-12-21"
    with pytest.raises(DatasetChoiceError, match="several spin isomers"):
        be.find("H2O")
    with pytest.raises(NotFoundError, match="no dataset 'fs'"):
        be.find("CO", dataset="fs")
    with pytest.raises(NotFoundError, match="no molecule"):
        be.find("XyZ")
    # all types of a species, current first (list_species does this for every isotopologue)
    assert [e.dataset for e in be._datasets(cat["HCN"])] == ["hfs-hot", "rot", "hfs"]
    assert [e.dataset for e in be._datasets(cat["CO"])] == ["rot", "rot-2021-12-21"]


# ------------------------------------------------------------------- download / convert
def test_download_and_convert(seeded_cache, served):
    be = get_backend("emaa", seeded_cache)
    meta_path = be.fetch(be.find("HCN", dataset="rot"))
    assert meta_path == seeded_cache.output_dir / "emaa" / "HCN" / "1H-12C-14N__rot.json"
    (url, posted), = served["posts"]
    assert posted["file-import"] == "47887cb9" and posted["target-search"] == "HCN"
    assert posted["colliders"] == ["electron", "He", "para-H2", "ortho-H2"]  # no H2O partners
    be.fetch(be.find("HCN", dataset="rot"))
    assert len(served["posts"]) == 1  # cached
    meta = json.loads(meta_path.read_text())
    assert meta["kind"] == "nlte" and meta["database_version"] == "2021-09-18"
    assert [p["name"] for p in meta["collision_partners"]] == ["e", "He", "p-H2", "o-H2"]
    assert meta["emaa"]["dropped_colliders"] == ["para-H2O", "ortho-H2O"]
    keys = {r["key"] for r in meta["references"]}
    hernandez = next(r for r in meta["references"] if r["doi"] == "10.1093/mnras/stx422")
    assert hernandez["key"].startswith("Hernandez2017_") and len(hernandez["key"]) == len("Hernandez2017_") + 6
    assert hernandez["bibtex"].startswith("@article{" + hernandez["key"] + ",")
    assert {"Faure2025", "EMAA", "EMAA_HCN_Rotation_47887cb9"} <= keys
    assert meta["dataset_doi"] == "10.17178/EMAA_HCN_Rotation_47887cb9"
    text = meta_path.with_suffix(".dat").read_text()
    assert "HCN -- EMAA_DATASET_DOI: 10.17178/EMAA_HCN_Rotation_47887cb9" in text
    assert "\n2 HCN + p-H2 -- Ref: Hernandez-Vera et al. MNRAS 468 1084 (2017)" in text
    assert read_kv(meta_path.with_suffix(".kv"))["partners"] == "e,He,p-H2,o-H2"


def test_non_standard_partners_dropped(seeded_cache, served):
    """CO: EMAA's file holds p-H2O, o-H2O and CO blocks (IDs reused); they are dropped."""
    be = get_backend("emaa", seeded_cache)
    meta = json.loads(be.fetch(be.find("CO")).read_text())
    assert [p["name"] for p in meta["collision_partners"]] == ["p-H2", "o-H2"]
    assert meta["dropped_partners"] == ["p-H2O", "o-H2O", "CO"]
    data = read_lamda(seeded_cache.output_dir / "emaa" / "CO" / "12C-16O__rot.dat")
    assert data.partners == ["p-H2", "o-H2"] and [c.partner_id for c in data.collisions] == [2, 3]


# ------------------------------------------------------------------- updates
def test_check_updates(seeded_cache, served):
    be = get_backend("emaa", seeded_cache)
    assert be.check_updates() == []  # no local data
    be.fetch(be.find("HCN", dataset="rot"))
    details_url = f"{emaa_mod.BASE_URL}/details/HCN"
    page = (WEB / "details_HCN.html").read_text()
    served["texts"][details_url] = page
    served["texts"][f"{emaa_mod.BASE_URL}/whatsnew"] = (WEB / "whatsnew.html").read_text()
    reports = be.check_updates()
    assert [r.title for r in reports] == ["EMAA HCN has more transition types"]
    assert reports[0].details == "not downloaded: Hyperfine Structure, Hyperfine-hot"
    # a new Rotation version appears, with changed rates and a news entry
    served["texts"][details_url] = page.replace("47887cb9", "0badc0de").replace(
        "Rotation\n        &nbsp;(2021-09-18)", "Rotation\n        &nbsp;(2027-01-02)")
    served["texts"][f"{emaa_mod.BASE_URL}/API/details/getColliders/0badc0de"] = (
        WEB / "colliders_47887cb9.json").read_text()
    new = read_lamda(FILES["47887cb9"], partners="name")
    new.partner("He").rates[0, 0] *= 1.5
    write_lamda(new, seeded_cache.cache_dir / "new.radex")
    served["files"]["0badc0de"] = seeded_cache.cache_dir / "new.radex"
    served["texts"][f"{emaa_mod.BASE_URL}/whatsnew"] = (
        '<div class="news"><h2>January 2nd, 2099</h2>\n<p>Updated datafiles for HCN by He.</p></div>'
    )
    reports = {r.title: r for r in be.check_updates()}
    upd = reports["New EMAA version of HCN Rotation"]
    assert (upd.local_version, upd.remote_version) == ("2021-09-18", "2027-01-02")
    n_he = new.partner("He").n_transitions
    assert f"He: {n_he} -> {n_he} transitions" in upd.details and "1 rate differs by more than 1e-06 (relative), up to a factor 1.5" in upd.details
    assert reports["EMAA news: Updated datafiles for HCN by He."].species == ["1H-12C-14N__rot"]


def test_check_updates_unreachable(seeded_cache, served):
    """EMAA not reachable: 'Could not check', not a silent comparison with the cached page."""
    be = get_backend("emaa", seeded_cache)
    be.fetch(be.find("HCN", dataset="rot"))
    assert (seeded_cache.cache_for("emaa") / "details" / "HCN.html").is_file()  # nothing served
    titles = [r.title for r in be.check_updates()]
    assert titles == ["Could not check HCN", "Could not read the EMAA news"]


def test_download_dataset_all(seeded_cache, served):
    """All current transition types of HCN side by side (contents served from one file)."""
    import astrolinedata as ald

    served["files"]["e3039704"] = served["files"]["73e9d7ef"] = FILES["47887cb9"]
    paths = ald.download("HCN", database="emaa", dataset="all", config=seeded_cache)
    assert sorted(p.name for p in paths) == ["1H-12C-14N__hfs-hot.json", "1H-12C-14N__hfs.json",
                                             "1H-12C-14N__rot.json"]
    types = {json.loads(p.read_text())["emaa"]["type"] for p in paths}
    assert types == {"Rotation", "Hyperfine Structure", "Hyperfine-hot"}
