import json
import math

import pytest

from astrolinedata.backends import NotFoundError, get_backend
from astrolinedata.backends import hitran as hitran_mod
from astrolinedata.backends.hitran import (
    _validate_lines,
    mentions_molecule,
    parse_editions,
    parse_iso_meta,
    parse_news,
)
from astrolinedata.formats import format_par_line, read_pf
from astrolinedata.metadata import read_kv
from astrolinedata.net import DownloadError
from astrolinedata.references import export_bibtex


# ------------------------------------------------------------------ parsing
def test_parse_iso_meta(data_dir):
    entries = parse_iso_meta((data_dir / "hitran_iso_meta.html").read_text())
    assert len(entries) > 150
    by_gid = {e.global_id: e for e in entries}

    h2o = by_gid[1]
    assert (h2o.molecule, h2o.iso_slug, h2o.mol_id, h2o.local_iso_id) == ("H2O", "1H2-16O", 1, 1)
    assert h2o.abundance == pytest.approx(0.997317)
    assert h2o.mass == pytest.approx(18.010565)
    assert h2o.g_i == 1
    assert h2o.extra["q296"] == pytest.approx(174.58)
    assert h2o.extra["q_url"] == "https://hitran.org/data/Q/q1.txt"

    co2_10 = by_gid[15]  # 13C18O2, written as local id "0" on the page
    assert co2_10.local_iso_id == 10 and co2_10.iso_slug == "13C-18O2"

    assert by_gid[87].molecule == "NO+" and by_gid[87].iso_slug == "14N-16O_p"
    assert by_gid[26].iso_slug == "12C-16O"


def test_parse_news_and_editions(data_dir):
    text = (data_dir / "hitran_home.html").read_text()
    news = parse_news(text)
    assert len(news) == 3
    assert (news[0]["year"], news[0]["month"]) == (2026, 9)
    assert news[0]["title"] == "Updated partition sums for atomic oxygen"
    assert "water" in news[1]["details"].lower() or "water" in news[1]["title"].lower()
    assert "2024" in parse_editions(text)
    assert parse_news(text.replace("Database Updates", "Something else")) == []


def test_mentions_molecule():
    text = "Minor updates to the line lists of molecular oxygen and water vapor. O2 A-band"
    assert mentions_molecule(text, "H2O")
    assert mentions_molecule(text, "O2")
    assert not mentions_molecule(text, "CO")
    assert not mentions_molecule(text, "O")
    assert mentions_molecule("Updated partition sums for atomic oxygen", "O")


# ------------------------------------------------------------------ validation of downloads
def _co_lines(n=3, mol=5, iso=1):
    return [
        format_par_line(
            {"molec_id": mol, "local_iso_id": iso, "nu": 2000.0 + i, "sw": 1e-20, "a": 10.0,
             "gamma_air": 0.05, "gamma_self": 0.06, "elower": 10.0 * i, "n_air": 0.7,
             "delta_air": -0.001, "gp": 3.0, "gpp": 1.0}
        )
        for i in range(n)
    ]


@pytest.fixture
def co(seeded_cache):
    return get_backend("hitran", seeded_cache).find("CO")


def test_validate_lines(tmp_path, co):
    path = tmp_path / "x.par"
    path.write_text("\n".join(_co_lines()) + "\n")
    size = path.stat().st_size
    assert _validate_lines(path, co, size, None) == 3
    assert _validate_lines(path, co, size, size + 3) == 3  # server counts CRLF
    with pytest.raises(DownloadError, match="incomplete"):
        _validate_lines(path, co, size, size + 1000)
    path.write_text("\n".join(_co_lines(mol=6)) + "\n")
    with pytest.raises(DownloadError, match="belongs to"):
        _validate_lines(path, co, size, None)


# ------------------------------------------------------------------ backend (offline)
def test_find(seeded_cache):
    be = get_backend("hitran", seeded_cache)
    assert be.find("H2O").local_iso_id == 1
    assert be.find("H2O", 2).iso_slug == "1H2-18O"
    assert be.find("H2O", "1H-2H-16O").local_iso_id == 4
    assert be.find("CO", "36").iso_slug == "13C-16O"  # AFGL code
    assert be.find("5").molecule == "CO"  # HITRAN molecule id
    assert be.find("co").molecule == "CO"
    assert be.find("CO", dataset="hitran2024").dataset == "HITRAN2024"  # any case
    with pytest.raises(NotFoundError):
        be.find("CO", dataset="HITRAN2020")
    with pytest.raises(NotFoundError):
        be.find("XyZ")
    with pytest.raises(NotFoundError):
        be.find("CO", 42)


def _seed_lines(be, iso, date="2026-05-15T10:00:00+00:00"):
    raw = be._lines_path(iso)
    raw.parent.mkdir(parents=True, exist_ok=True)
    raw.write_text("\n".join(_co_lines()) + "\n")
    info = {"url": "https://hitran.org/lbl/api?iso_ids_list=26", "date": date, "bytes": 1, "n_lines": 3}
    raw.with_suffix(".json").write_text(json.dumps(info))


def test_convert_with_hapi(seeded_cache):
    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")
    _seed_lines(be, iso)
    be.download(iso)  # cached: must not touch the network
    meta_path = be.convert(iso)

    assert meta_path == seeded_cache.output_dir / "hitran" / "CO" / "12C-16O__HITRAN2024.json"
    meta = json.loads(meta_path.read_text())
    assert meta["abundance_scaled"] is True
    assert meta["n_lines"] == 3
    assert meta["hitran_ids"]["global_id"] == 26
    pf = meta["partition_function"]
    assert pf["source"].startswith("HAPI")
    assert pf["tmin"] == 5.0
    assert pf["tmax"] == pf["native_tmax"] == 9000.0  # TIPS_2025 limit for CO
    assert {r["key"] for r in meta["references"]} == {"Gordon2026", "Gamache2025", "Kochanov2016"}

    t, q = read_pf(meta_path.with_suffix(".pf"))
    assert len(t) == pf["n"] == 1800
    q296 = q[list(t).index(295.0)]
    assert 100 < q296 < 110  # Q(296 K) of CO is about 107

    kv = read_kv(meta_path.with_suffix(".kv"))
    assert kv["abundance_scaled"] == "T"
    assert float(kv["mass"]) == pytest.approx(27.994915)
    assert (float(kv["wl_min"]), float(kv["wl_max"])) == (meta["wl_min"], meta["wl_max"])
    assert meta_path.with_suffix(".par").read_text().splitlines() == _co_lines()

    # other JSON files next to the data are not metadata (e.g. pylamda's review file, a list)
    (meta_path.parent / "references_review.json").write_text('[{"key": "x"}]')
    (meta_path.parent / "notes.json").write_text('{"database": "other"}')
    local = be.local_metadata()
    assert [m["isotopologue"] for _, m in local] == ["12C-16O"]
    bib = seeded_cache.output_dir / "refs.bib"
    assert export_bibtex([m for _, m in local], bib) == 3


def test_convert_with_qfile(seeded_cache):
    seeded_cache.hitran_q_source = "qfile"
    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")
    _seed_lines(be, iso)
    qfile = be.cache_dir / "q" / "q26.txt"
    qfile.parent.mkdir(parents=True)
    qfile.write_text("".join(f"{t:5d} {t * 0.5:12.4f}\n" for t in range(1, 101)))
    meta = json.loads(be.convert(iso).read_text())
    assert meta["partition_function"]["source"] == "HITRAN q-file"
    assert meta["partition_function"]["tmax"] == 100.0
    t, q = read_pf(seeded_cache.output_dir / "hitran" / "CO" / "12C-16O__HITRAN2024.pf")
    assert q[0] == pytest.approx(2.5) and len(t) == 20

    # an unreadable q file gives a clear error, not an IndexError
    for text in ("", "<html>not found</html>\n", "  5  1.0\n"):
        qfile.write_text(text)
        with pytest.raises(ValueError, match="HITRAN q file"):
            be.convert(iso)


def test_convert_wavenumber_range(seeded_cache):
    """HITRAN: the whole list is cached, the selected records are copied unchanged."""
    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")
    _seed_lines(be, iso)  # nu = 2000, 2001, 2002
    full = be.convert(iso)
    sel = be.convert(iso, nu_range=(2000.5, math.inf))
    assert sel.name == "12C-16O__HITRAN2024__2000.5-inf.json" and full.with_suffix(".par").is_file()
    assert sel.with_suffix(".par").read_text().splitlines() == _co_lines()[1:]
    meta = json.loads(sel.read_text())
    assert meta["nu_range"] == [2000.5, None] and meta["n_lines"] == 2
    assert (meta["wl_min"], meta["wl_max"]) == (4.995005, pytest.approx(1e4 / 2001.0))
    full_meta = json.loads(full.read_text())
    assert full_meta["nu_range"] is None  # no selection
    assert (full_meta["wl_min"], full_meta["wl_max"]) == (4.995005, 5.0)  # range of the lines [micron]
    with pytest.raises(ValueError, match="no 12C-16O lines in 0-100 cm-1"):
        be.convert(iso, nu_range=(0.0, 100.0))
    assert not (be.output_dir / "CO" / "12C-16O__HITRAN2024__0-100.par").exists()


def test_convert_intensity_cutoff(seeded_cache):
    """HITRAN: smin keeps the records with sw >= smin, unchanged, in their own files."""
    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")
    _seed_lines(be, iso)
    lines = [line[:15] + f"{sw:10.3E}" + line[25:] for line, sw in zip(_co_lines(), (1e-20, 1e-25, 1e-30))]
    be._lines_path(iso).write_text("\n".join(lines) + "\n")
    full = be.convert(iso)
    sel = be.convert(iso, smin=1e-25)
    assert sel.name == "12C-16O__HITRAN2024__Smin1e-25.json"
    assert sel.with_suffix(".par").read_text().splitlines() == lines[:2]
    assert json.loads(sel.read_text())["smin"] == 1e-25
    assert json.loads(full.read_text())["smin"] is None
    both = be.convert(iso, nu_range=(2000.5, math.inf), smin=1e-25)
    assert both.name == "12C-16O__HITRAN2024__2000.5-inf__Smin1e-25.json"
    assert both.with_suffix(".par").read_text().splitlines() == lines[1:2]
    with pytest.raises(ValueError, match="no 12C-16O lines with S\\(296 K\\) >= 1e-10"):
        be.convert(iso, smin=1e-10)
    assert not (be.output_dir / "CO" / "12C-16O__HITRAN2024__Smin1e-10.par").exists()


def test_download_failure_leaves_no_part_file(seeded_cache, monkeypatch):

    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")

    def fail(url, tmp):
        tmp.write_text("partial")
        raise DownloadError("connection lost")

    monkeypatch.setattr(hitran_mod, "_http_download", fail)
    monkeypatch.setattr(hitran_mod, "DOWNLOAD_ATTEMPTS", 2)
    with pytest.raises(DownloadError):
        be.download(iso)
    assert not list(be._lines_path(iso).parent.glob("*.part"))


def test_output_formats(seeded_cache):
    pytest.importorskip("astropy")
    from astrolinedata.formats.fits import read_fits

    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")
    _seed_lines(be, iso)
    stem = seeded_cache.output_dir / "hitran" / "CO" / "12C-16O__HITRAN2024"
    existing = lambda: sorted(p.suffix for p in stem.parent.iterdir())  # noqa: E731

    seeded_cache.output_format = "fits"
    meta = json.loads(be.convert(iso).read_text())
    assert existing() == [".fits", ".json"]
    assert meta["output_format"] == "fits"
    assert meta["files"] == {"json": stem.name + ".json", "fits": stem.name + ".fits"}
    data = read_fits(stem.with_suffix(".fits"))
    assert data.header["DATABASE"] == "hitran" and data.header["DATASET"] == "HITRAN2024"
    assert data.header["MOLEC_ID"] == 5 and data.header["ISO_ID"] == 1
    assert data.header["GLOBALID"] == 26 and data.header["FORMULA"] == "12C16O"
    assert data.header["ABUNSCAL"] is True and data.header["NLINES"] == 3
    assert data.metadata == meta
    assert len(data.T) == meta["partition_function"]["n"]

    seeded_cache.output_format = "both"
    be.convert(iso)
    assert existing() == [".fits", ".json", ".kv", ".par", ".pf"]

    seeded_cache.output_format = "par"  # the existing .fits is kept (and written again)
    meta = json.loads(be.convert(iso).read_text())
    assert existing() == [".fits", ".json", ".kv", ".par", ".pf"]
    assert meta["output_format"] == "both" and set(meta["files"]) == {"par", "pf", "json", "kv", "fits"}

    # .par download first, then --format fits: the .par files stay, the .fits is added
    for f in stem.parent.iterdir():
        f.unlink()
    seeded_cache.output_format = "par"
    meta = json.loads(be.convert(iso).read_text())
    assert existing() == [".json", ".kv", ".par", ".pf"] and meta["output_format"] == "par"
    seeded_cache.output_format = "fits"
    meta = json.loads(be.convert(iso).read_text())
    assert existing() == [".fits", ".json", ".kv", ".par", ".pf"]
    assert meta["output_format"] == "both" and read_fits(stem.with_suffix(".fits")).metadata == meta

    # fits-reduced: <name>.red.fits; the files of the earlier downloads are kept
    seeded_cache.output_format = "fits-reduced"
    meta = json.loads(be.convert(iso).read_text())
    assert existing() == [".fits", ".fits", ".json", ".kv", ".par", ".pf"]  # .fits and .red.fits
    assert meta["output_format"] == "both+fits-reduced" and meta["files"]["red.fits"] == stem.name + ".red.fits"
    red = read_fits(stem.with_name(stem.name + ".red.fits"))
    assert red.layout == "reduced" and red.header["NLINES"] == 3
    for f in stem.parent.iterdir():
        f.unlink()
    meta = json.loads(be.convert(iso).read_text())  # fresh: only the reduced file
    assert sorted(p.name for p in stem.parent.iterdir()) == [stem.name + ".json", stem.name + ".red.fits"]
    assert meta["output_format"] == "fits-reduced"


def test_check_updates_page_not_readable(seeded_cache, monkeypatch):
    """A failed fetch of hitran.org is reported as an item, as by the ExoMol backend."""

    be = get_backend("hitran", seeded_cache)
    iso = be.find("CO")
    _seed_lines(be, iso)
    be.convert(iso)

    def fail(url):
        raise DownloadError("no connection")

    monkeypatch.setattr(hitran_mod, "get_text", fail)
    (report,) = be.check_updates()
    assert report.title == "Could not read hitran.org" and "no connection" in report.details


def test_check_updates(seeded_cache, data_dir, monkeypatch):
    be = get_backend("hitran", seeded_cache)
    assert be.check_updates() == []  # nothing local yet
    for name in ("CO", "H2O"):
        iso = be.find(name)
        _seed_lines(be, iso)
        be.convert(iso)
    home = (data_dir / "hitran_home.html").read_text()
    monkeypatch.setattr(hitran_mod, "get_text", lambda url: home)
    reports = be.check_updates()
    titles = [r.title for r in reports]
    assert "Updated partition sums for atomic oxygen" in titles  # Sep 2026
    may = next(r for r in reports if r.date == "2026-05")
    assert may.species == ["1H2-16O__HITRAN2024"]  # water mentioned, CO not
    assert all(r.date != "2026-01" for r in reports)  # older than the download
