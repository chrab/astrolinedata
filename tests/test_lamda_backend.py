"""LAMDA backend: catalogue (table + saved pages), find, download/convert, update check."""

import json
from pathlib import Path

import pytest
import requests

from astrolinedata import net
from astrolinedata.backends import DatasetChoiceError, NotFoundError, get_backend
from astrolinedata.backends import lamda as lamda_mod
from astrolinedata.backends.lamda import load_lamda_table, mentions, parse_history, parse_index
from astrolinedata.backends.nlte import split_spin_isomer
from pylamda import read as read_lamda
from astrolinedata.metadata import read_kv

DATA = Path(__file__).parent / "data"


class FakeResponse:
    def __init__(self, content: bytes, last_modified="Fri, 08 Feb 2013 09:24:38 GMT", etag='"abc"'):
        self.content = content
        self.text = content.decode("utf-8", errors="replace")
        self.headers = {"Last-Modified": last_modified, "ETag": etag}
        self.encoding = "utf-8"
        self.status_code = 200

    def raise_for_status(self):
        pass


@pytest.fixture
def served(monkeypatch):
    """Serve LAMDA datafiles from tests/data/lamda instead of the network.

    ``files`` maps a served file name to the local file; ``texts`` maps URLs to text
    for net.get_text (history, pages).
    """
    state = {"files": {}, "texts": {}, "last_modified": "Fri, 08 Feb 2013 09:24:38 GMT", "requests": []}

    def get(url, timeout=None, headers=None):
        state["requests"].append(("GET", url))
        name = url.rsplit("/", 1)[1]
        if name not in state["files"]:
            raise requests.HTTPError(f"404 {url}")
        return FakeResponse(Path(state["files"][name]).read_bytes(), state["last_modified"])

    def head(url, timeout=None, headers=None, allow_redirects=True):
        state["requests"].append(("HEAD", url))
        return FakeResponse(b"", state["last_modified"])

    def get_text(url, timeout=None):
        state["requests"].append(("GET", url))
        if url in state["texts"]:
            return state["texts"][url]
        name = url.rsplit("/", 1)[1]
        if name in state["files"]:
            return Path(state["files"][name]).read_text()
        raise net.DownloadError(f"not served in the test: {url}")

    monkeypatch.setattr(lamda_mod.requests, "get", get)
    monkeypatch.setattr(lamda_mod.requests, "head", head)
    monkeypatch.setattr(net, "get_text", get_text)
    monkeypatch.setattr(lamda_mod, "get_text", get_text)
    return state


# ------------------------------------------------------------------- table
def test_table_is_consistent():
    rows = load_lamda_table()
    assert len(rows) == 102 and len({r["file"] for r in rows}) == 102
    by_file = {r["file"]: r for r in rows}
    assert (by_file["co.dat"]["molecule"], by_file["co.dat"]["iso_slug"]) == ("CO", "12C-16O")
    assert by_file["oh2o@daniel.dat"]["spin_isomer"] == "ortho"
    assert by_file["o-c3h2.dat"]["molecule"] == "c-C3H2" and "cyclic" in by_file["o-c3h2.dat"]["comment"]
    assert by_file["o-h2d+.dat"]["molecule"] == "H3+" and by_file["o-h2d+.dat"]["iso_slug"] == "1H2-2H_p"
    assert by_file["ahcooch3.dat"]["molecule"] == "HCOOCH3"
    assert all(r["spin_isomer"] in (None, "ortho", "para", "A", "E") for r in rows)
    # pages linked without quotes on the LAMDA index (CCH = C2H, C2S, CH2)
    assert (by_file["c2h_oph2.dat"]["molecule"], by_file["c2h_oph2.dat"]["page"]) == ("C2H", "CCH")
    assert by_file["ch2_h2_para.dat"]["spin_isomer"] == "para"


def test_parse_index_without_quotes():
    """LAMDA's index links some pages without quotes (<a href=CCH.html>)."""
    html = ('<a href="CO.html">CO</a> <a href=CCH.html> <b>C2H</b></a> <a href = \'C2S.html\'>x</a>'
            '<a href=CH2.html>CH2</a> <a href="molformat.html">format</a> <a href="http://x.org/a.html">y</a>')
    assert parse_index(html) == ["CO", "CCH", "C2S", "CH2"]


def test_split_spin_isomer():
    assert split_spin_isomer("ortho-1H2-16O") == ("1H2-16O", "ortho")
    assert split_spin_isomer("p-1H2-16O") == ("1H2-16O", "para")
    assert split_spin_isomer("A") == (None, "A")
    assert split_spin_isomer("12C-16O") == ("12C-16O", None)
    assert split_spin_isomer(None) == (None, None)


# ------------------------------------------------------------------- catalogue / find
def test_catalogue_and_find(seeded_cache):
    be = get_backend("lamda", seeded_cache)
    assert be.kind == "nlte"
    cat = be.catalogue()
    assert len(cat) == 102  # all table files; the seeded pages link all of theirs
    co = be.find("CO")
    assert (co.dataset, co.iso_slug, co.extra["file"]) == ("co", "12C-16O", "co.dat")
    assert be.find("CO", "13C-16O").dataset == "13co"
    assert be.find("C").dataset == "catom"
    with pytest.raises(DatasetChoiceError) as err:
        be.find("H2O")
    names = {o.name for o in err.value.options}
    assert names == {"oh2o@daniel", "ph2o@daniel", "oh2o@rovib", "ph2o@rovib"}  # main isotopologue only
    assert "--dataset all" in str(err.value)
    with pytest.raises(DatasetChoiceError) as err:
        be.find("H2O", spin_isomer="o")
    assert {o.name for o in err.value.options} == {"oh2o@daniel", "oh2o@rovib"}
    iso = be.find("H2O", "ortho-1H2-16O", dataset="oh2o@daniel.dat")
    assert iso.spin_isomer == "ortho" and iso.name == "ortho-1H2-16O__oh2o@daniel"
    assert be.find("H2O", "1H-2H-16O").dataset == "hdo"  # HDO under its parent molecule
    assert be.find("H2D+", "o-1H2-2H_p").name == "ortho-1H2-2H_p__o-h2d+"  # by LAMDA page name
    assert be.find("H3+", dataset="p-d2h+").iso_slug == "2H2-1H_p"
    with pytest.raises(NotFoundError, match="no molecule 'XyZ'"):
        be.find("XyZ")
    with pytest.raises(NotFoundError, match="no datafile 'nope'"):
        be.find("CO", dataset="nope")
    assert [e.dataset for e in be.search("12C-18O")] == ["c18o"]


def test_catalogue_follows_the_pages(seeded_cache):
    """A file no longer linked is left out (but still available by name); new files are added."""
    web = seeded_cache.cache_for("lamda") / "web"
    page = (web / "OH.html").read_text()
    page = page.replace("oh@zeno.dat", "oh@new.dat")
    (web / "OH.html").write_text(page)
    be = get_backend("lamda", seeded_cache)
    oh = {e.dataset: e for e in be.list_species("OH")}
    assert set(oh) == {"oh@hfs", "oh@new"}
    assert oh["oh@new"].extra["unmapped"] and oh["oh@new"].iso_slug == ""
    assert oh["oh@new"].name == "OH__oh@new"
    assert be.find("OH", dataset="oh@zeno").iso_slug == "16O-1H"  # still reachable by name


# ------------------------------------------------------------------- download / convert
def test_download_and_convert(seeded_cache, served):
    served["files"]["catom.dat"] = DATA / "lamda" / "catom.dat"
    be = get_backend("lamda", seeded_cache)
    iso = be.find("C")
    meta_path = be.fetch(iso)
    assert meta_path == seeded_cache.output_dir / "lamda" / "C" / "12C__catom.json"
    assert be.fetch(iso).exists() and [r for r in served["requests"] if "catom" in r[1]] == [
        ("GET", lamda_mod.DATAFILE_URL + "catom.dat")]  # second fetch: cached
    meta = json.loads(meta_path.read_text())
    assert meta["kind"] == "nlte" and meta["output_format"] == "lamda"
    assert meta["database_version"] == "2013-02-08" and meta["mass"] == 12.0
    assert meta["n_levels"] == 3 and meta["n_lines"] == 3
    assert [p["name"] for p in meta["collision_partners"]] == ["H", "e", "H+", "He", "p-H2", "o-H2"]
    assert meta["files"] == {"dat": "12C__catom.dat", "json": "12C__catom.json", "kv": "12C__catom.kv"}
    assert {r["key"] for r in meta["references"]} >= {"Schoier2005", "vanderTak2020"}
    assert meta["download"]["last_modified"] == "2013-02-08T09:24:38+00:00"
    assert meta["lamda"]["page"] == "C"
    data = read_lamda(meta_path.with_suffix(".dat"))
    assert data.partner("H").reference == "Launay & Roueff 1977"
    assert data.source.startswith("LAMDA https://home.strw.leidenuniv.nl/~moldata/datafiles/catom.dat")
    assert "5 C + H -- Ref: Launay & Roueff 1977" in meta_path.with_suffix(".dat").read_text()
    kv = read_kv(meta_path.with_suffix(".kv"))
    assert kv["n_levels"] == "3" and kv["partners"] == "H,e,H+,He,p-H2,o-H2" and kv["spin_isomer"] == "-1"
    with pytest.raises(ValueError, match="not available for NLTE data"):
        be.fetch(iso, nu_range=(0.0, 100.0))


def test_fits_format_needs_no_astropy(seeded_cache, served, monkeypatch):
    """output_format = 'fits' does not apply to NLTE data, so astropy is not required."""
    from astrolinedata.formats import fits

    def no_astropy():
        raise ImportError("astropy missing")

    monkeypatch.setattr(fits, "_require_astropy", no_astropy)
    served["files"]["catom.dat"] = DATA / "lamda" / "catom.dat"
    seeded_cache.output_format = "fits"
    be = get_backend("lamda", seeded_cache)
    assert be.fetch(be.find("C")).with_suffix(".dat").exists()
    with pytest.raises(ImportError, match="astropy missing"):  # line lists still check first
        get_backend("hitran", seeded_cache).fetch(get_backend("hitran", seeded_cache).find("CO"))


def test_spin_isomer_file_names(seeded_cache, served):
    """o-h2d+.dat: H3+ directory, ortho- prefix (content served from another file)."""
    served["files"]["o-h2d+.dat"] = DATA / "lamda" / "s-h.dat"
    be = get_backend("lamda", seeded_cache)
    meta_path = be.fetch(be.find("H2D+", dataset="o-h2d+"))
    assert meta_path == seeded_cache.output_dir / "lamda" / "H3_p" / "ortho-1H2-2H_p__o-h2d+.json"
    meta = json.loads(meta_path.read_text())
    assert meta["spin_isomer"] == "ortho" and "H3+" in meta["lamda"]["comment"]


# ------------------------------------------------------------------- updates
def test_history_parsing():
    entries = parse_history((DATA / "lamda_web" / "database.history").read_text())
    assert entries[0].date.isoformat() == "2005-02-17" and "first release" in entries[0].text
    assert len(entries) > 100 and all(e.text for e in entries)
    assert any("brought frequencies to spectroscopic accuracy" in e.text for e in entries)  # continuation
    assert mentions("Updated OH+ datafile", ["OH+"]) and not mentions("Updated OH+ datafile", ["OH"])
    assert mentions("Added datafile for H2D+", ["H3+", "H2D+"])


def test_check_updates(seeded_cache, served):
    served["files"]["catom.dat"] = DATA / "lamda" / "catom.dat"
    be = get_backend("lamda", seeded_cache)
    assert be.check_updates() == []  # no local data: nothing fetched
    be.fetch(be.find("C"))
    # LAMDA pages not reachable: reported, the cached pages are not used
    assert "Could not read the LAMDA pages" in [r.title for r in be.check_updates()]
    for page in ("index.html", "CO.html", "H2O.html", "OH.html", "HCN.html", "CCH.html", "C2S.html", "CH2.html"):
        url = lamda_mod.BASE_URL + ("" if page == "index.html" else page)
        served["texts"][url] = (DATA / "lamda_web" / page).read_text()
    history = (DATA / "lamda_web" / "database.history").read_text()
    served["texts"][lamda_mod.HISTORY_URL] = history + "\n01jan2099   FvdT    Updated C datafile with new H rates.\n"
    assert [r.title for r in be.check_updates()] == [
        "LAMDA history: FvdT    Updated C datafile with new H rates."
    ]
    # the file changes on the server: report with what changed
    changed = read_lamda(DATA / "lamda" / "catom.dat")
    changed.partner("H").rates[0, 0] *= 2
    from pylamda import write as write_lamda

    write_lamda(changed, seeded_cache.cache_dir / "catom_new.dat")
    served["files"]["catom.dat"] = seeded_cache.cache_dir / "catom_new.dat"
    served["last_modified"] = "Mon, 02 Nov 2026 10:00:00 GMT"
    reports = be.check_updates()
    (upd,) = [r for r in reports if "changed" in r.title]
    assert upd.title == "LAMDA datafile catom.dat changed" and upd.remote_version == "2026-11-02"
    assert upd.local_version == "2013-02-08" and upd.species == ["12C__catom"]
    # the report text is pylamda's (compare); check only its stable parts
    assert "H: 3 -> 3 transitions" in upd.details and "differs by more than 1e-06" in upd.details
    assert "B/A 2" in upd.details


# ------------------------------------------------------------------- download options
def test_download_dataset_all_and_isomers(seeded_cache, served):
    """dataset='all', spin_isomer and all_isotopologues for LAMDA (contents served from one file)."""
    import astrolinedata as ald

    for f in ("oh2o@daniel.dat", "ph2o@daniel.dat", "oh2o@rovib.dat", "ph2o@rovib.dat", "hdo.dat"):
        served["files"][f] = DATA / "lamda" / "s-h.dat"
    paths = ald.download("H2O", database="lamda", dataset="all", config=seeded_cache)
    assert sorted(p.name for p in paths) == [
        "ortho-1H2-16O__oh2o@daniel.json", "ortho-1H2-16O__oh2o@rovib.json",
        "para-1H2-16O__ph2o@daniel.json", "para-1H2-16O__ph2o@rovib.json"]
    ortho = ald.download("H2O", database="lamda", dataset="all", spin_isomer="o", config=seeded_cache)
    assert sorted(p.name for p in ortho) == ["ortho-1H2-16O__oh2o@daniel.json", "ortho-1H2-16O__oh2o@rovib.json"]
    (one,) = ald.download("H2O", "para-1H2-16O", database="lamda", dataset="ph2o@rovib", config=seeded_cache)
    assert one.name == "para-1H2-16O__ph2o@rovib.json"
    # all isotopologues and isomers: one dataset each where it is unambiguous (HDO), the
    # others need a dataset -> skipped with a warning; with dataset='all' everything
    (hdo,) = ald.download("H2O", database="lamda", all_isotopologues=True, config=seeded_cache)
    assert hdo.name == "1H-2H-16O__hdo.json"
    every = ald.download("H2O", database="lamda", all_isotopologues=True, dataset="all", config=seeded_cache)
    assert len(every) == 5


def test_download_unmapped_files(seeded_cache, served, caplog):
    """Files missing from the table: in --all-isos, named with --dataset all, alone if all there is."""
    import astrolinedata as ald

    web = seeded_cache.cache_for("lamda") / "web"
    (web / "OH.html").write_text((web / "OH.html").read_text().replace("oh@zeno.dat", "oh@new.dat"))
    for f in ("oh@hfs.dat", "oh@new.dat", "oh@new2.dat"):
        served["files"][f] = DATA / "lamda" / "s-h.dat"
    (hfs,) = ald.download("OH", database="lamda", dataset="all", config=seeded_cache)
    assert hfs.name == "16O-1H__oh@hfs.json"
    assert "not assigned to an isotopologue, so not included: oh@new" in caplog.text
    every = ald.download("OH", database="lamda", all_isotopologues=True, config=seeded_cache)
    assert sorted(p.name for p in every) == ["16O-1H__oh@hfs.json", "OH__oh@new.json"]
    # a molecule with unmapped files only
    (web / "OH.html").write_text((web / "OH.html").read_text().replace("oh@hfs.dat", "oh@new2.dat"))
    only = ald.download("OH", database="lamda", dataset="all", config=seeded_cache)
    assert sorted(p.name for p in only) == ["OH__oh@new.json", "OH__oh@new2.json"]


def test_all_isos_file_without_isomer(seeded_cache, served, monkeypatch):
    """--all-isos: a file without spin isomer next to ortho/para files of the same slug."""
    import astrolinedata as ald

    table = lamda_mod.load_lamda_table() + [{"file": "h2o.dat", "page": "H2O", "molecule": "H2O",
                                             "iso_slug": "1H2-16O", "spin_isomer": None}]
    monkeypatch.setattr(lamda_mod, "load_lamda_table", lambda: table)
    web = seeded_cache.cache_for("lamda") / "web"
    page = (web / "H2O.html").read_text()
    (web / "H2O.html").write_text(page.replace("</BODY>", '<A HREF="/~moldata/datafiles/h2o.dat">H2O</A></BODY>'))
    for f in ("h2o.dat", "hdo.dat"):
        served["files"][f] = DATA / "lamda" / "s-h.dat"
    paths = ald.download("H2O", database="lamda", all_isotopologues=True, config=seeded_cache)
    assert sorted(p.name for p in paths) == ["1H-2H-16O__hdo.json", "1H2-16O__h2o.json"]
    be = get_backend("lamda", seeded_cache)
    assert be.find("H2O", spin_isomer="none").dataset == "h2o"
    assert [e.dataset for e in be.select("H2O", dataset="all", spin_isomer="none")] == ["h2o"]
    with pytest.raises(NotFoundError, match="unknown spin isomer 'x'.*none"):
        be.find("H2O", spin_isomer="x")


def test_download_option_errors(seeded_cache):
    import astrolinedata as ald

    with pytest.raises(ValueError, match="spin isomer needs an NLTE database"):
        ald.download("H2O", spin_isomer="ortho", config=seeded_cache)
    with pytest.raises(ValueError, match="only available for NLTE"):
        ald.download("CO", database="hitran", dataset="all", config=seeded_cache)
    with pytest.raises(ValueError, match="not available for NLTE data"):
        ald.download("CO", database="lamda", numax=100.0, config=seeded_cache)
    with pytest.raises(ValueError, match="only available for NLTE data"):
        ald.resolve("CO", database="hitran", spin_isomer="para", config=seeded_cache)
    assert ald.resolve("H2O", "1H2-16O", "lamda", dataset="oh2o@daniel", spin_isomer="ortho",
                       config=seeded_cache).name == "ortho-1H2-16O__oh2o@daniel"


def test_download_all(seeded_cache, served, capsys, monkeypatch):
    """download_all / download --all: every dataset of every molecule; failures do not stop the rest."""
    import astrolinedata as ald
    from astrolinedata.cli import main

    for f in ("catom.dat", "oh2o@daniel.dat", "hdo.dat"):
        served["files"][f] = DATA / "lamda" / ("catom.dat" if f == "catom.dat" else "s-h.dat")
    paths, failed = ald.download_all("lamda", config=seeded_cache)
    assert sorted(p.name for p in paths) == ["12C__catom.json", "1H-2H-16O__hdo.json", "ortho-1H2-16O__oh2o@daniel.json"]
    assert len(failed) == 102 - 3  # not served: 404, each skipped
    assert all(name and "404" in error for name, error in failed)
    with pytest.raises(ValueError, match="only available for NLTE"):
        ald.download_all("hitran", config=seeded_cache)
    with pytest.raises(ValueError, match="not available for lamda"):
        ald.download_all("lamda", numax=1000.0, config=seeded_cache)

    # command line (the same files, now cached)
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    (seeded_cache.cache_dir.parent / "nodelay.toml").write_text("[network]\ndelay = 0.0\n")
    monkeypatch.setenv("ASTROLINEDATA_CONFIG", str(seeded_cache.cache_dir.parent / "nodelay.toml"))
    assert main(["download", "--all", "--db", "lamda"]) == 1  # some failed
    out = capsys.readouterr().out
    assert "3 datasets written to" in out and "99 failed" in out
    assert main(["download", "--all"]) == 1
    assert "--all needs an NLTE database" in capsys.readouterr().err
    assert main(["download", "CO", "--all", "--db", "lamda"]) == 1
    assert "cannot be combined with a molecule" in capsys.readouterr().err
    assert main(["download", "--db", "lamda"]) == 1
    assert "give a molecule" in capsys.readouterr().err
