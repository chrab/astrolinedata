import dataclasses
import importlib.util
import json
import math
import shutil
from pathlib import Path

import numpy as np
import pytest

from astrolinedata.backends import DatasetChoiceError, NotFoundError, get_backend
from astrolinedata.backends import exomol as exomol_mod
from astrolinedata.backends.exomol import parse_exomol_all, parse_exomol_api, select_quanta
from astrolinedata.formats import check_par, read_par, read_pf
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


def test_find_default_is_main_isotopologue(seeded_cache, data_dir):
    """Without an isotopologue, find() takes the main one, not the first one in exomol.all."""
    _, entries = parse_exomol_all((data_dir / "exomol.all").read_text())
    first = {}
    for e in entries:
        first.setdefault(e.molecule, e.iso_slug)
    assert (first["H2O"], first["TiO"], first["AlO"]) == ("1H-2H-16O", "46Ti-16O", "26Al-16O")
    be = get_backend("exomol", seeded_cache)
    for molecule, main in [("H2O", "1H2-16O"), ("TiO", "48Ti-16O"), ("AlO", "27Al-16O"), ("SiO", "28Si-16O")]:
        assert be.find(molecule).iso_slug == main
    # no main isotopologue listed (Y and Zr are not in DEFAULT_MASS_NUMBER) -> the first one
    assert be.find("ZrO").iso_slug == first["ZrO"]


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


def test_check_updates_unknown_local_version(seeded_cache, monkeypatch):
    """No database_version in the metadata: reported as unknown, not as a new version."""
    be = get_backend("exomol", seeded_cache)
    out = be.output_dir / "SiO"
    out.mkdir(parents=True)
    write_metadata(
        out / "28Si-16O__SiOUVenIR.json",
        {"database": "exomol", "molecule": "SiO", "isotopologue": "28Si-16O", "dataset": "SiOUVenIR"},
    )
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: {"dataset": {"version": "20240101"}})
    monkeypatch.setattr(exomol_mod, "get_text", lambda url: "")  # exomol.all not readable
    reports = [r for r in be.check_updates() if r.species]
    assert len(reports) == 1
    assert reports[0].title.startswith("Unknown local version")
    assert reports[0].local_version is None and reports[0].remote_version == "20240101"


def test_check_updates_several_recommended(seeded_cache, data_dir, monkeypatch):
    """exomol.all recommends 4thplus and Li2015 for 12C-16O: either one is up to date."""
    be = get_backend("exomol", seeded_cache)
    out = be.output_dir / "CO"
    out.mkdir(parents=True)
    for dataset in ("4thplus", "Li2015", "OTHER"):
        write_metadata(
            out / f"12C-16O__{dataset}.json",
            {"database": "exomol", "molecule": "CO", "isotopologue": "12C-16O", "dataset": dataset,
             "database_version": "1"},
        )
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: {"dataset": {"version": "1"}})
    monkeypatch.setattr(exomol_mod, "get_text", lambda url: (data_dir / "exomol.all").read_text())
    reports = be.check_updates()
    assert [r.species for r in reports] == [["12C-16O__OTHER"]]
    assert reports[0].title == "ExoMol recommends the dataset 4thplus for 12C-16O"
    assert "also recommended: Li2015" in reports[0].details


def test_raw_cache_completeness(seeded_cache, monkeypatch):
    """A dataset split into several transition files is complete only with all of them."""
    be = get_backend("exomol", seeded_cache)
    iso = be.find("SiO", "29Si-16O")
    raw = be._raw_dir(iso)
    raw.mkdir(parents=True)
    definition = json.loads((LOCAL_EXOMOL_DATA / "SiO/29Si-16O/EBJT/29Si-16O__EBJT.def.json").read_text())
    definition["dataset"]["transitions"]["number_of_transition_files"] = 3
    (raw / f"{iso.name}.def.json").write_text(json.dumps(definition))
    (raw / f"{iso.name}.states.bz2").write_bytes(b"")
    assert be._raw_problem(iso) == f"{iso.name}.pf missing"  # PyExoCross needs it for S(296 K)
    (raw / f"{iso.name}.pf").write_bytes(b"")
    for name in (f"{iso.name}__00000-01000.trans.bz2", f"{iso.name}_v2.trans.bz2"):  # v2: old version
        (raw / name).write_bytes(b"")
    assert be._raw_problem(iso) == "1 of 3 transition files"
    with pytest.raises(FileNotFoundError, match="1 of 3 transition files"):
        be.convert(iso)

    # an incomplete cache is downloaded again; still incomplete afterwards -> error
    calls = []

    class FakePyExoCross:
        @staticmethod
        def download(**kwargs):
            calls.append(kwargs)
            (raw / f"{iso.name}__01000-02000.trans.bz2").write_bytes(b"")

    monkeypatch.setattr(exomol_mod, "_pyexocross", lambda: FakePyExoCross)
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: {})  # size check: no network
    with pytest.raises(exomol_mod.DownloadError, match="2 of 3 transition files"):
        be.download(iso)
    assert len(calls) == 1

    (raw / f"{iso.name}__02000-03000.trans.bz2").write_bytes(b"")
    assert be._raw_problem(iso) is None
    be.download(iso)  # complete: nothing to do
    assert len(calls) == 1


def test_size_limit_before_download(seeded_cache, monkeypatch):
    """Datasets above exomol_max_transitions are refused before PyExoCross runs."""
    import dataclasses

    from astrolinedata.backends import TooLargeError

    definition = {"dataset": {"transitions": {"number_of_transitions": 2_058_655_166}}}
    urls = []
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: urls.append(url) or definition)

    def no_pyexocross():
        raise AssertionError("PyExoCross must not run")

    monkeypatch.setattr(exomol_mod, "_pyexocross", no_pyexocross)
    be = get_backend("exomol", seeded_cache)
    iso = be.find("SiO", "29Si-16O")
    with pytest.raises(TooLargeError, match=r"2,058,655,166 transitions .*--allow-large"):
        be.download(iso)
    assert urls == [f"{exomol_mod.DB_URL}/SiO/29Si-16O/EBJT/29Si-16O__EBJT.def.json"]

    # no limit, or the remote .def.json not readable: the download goes ahead
    for cfg, get_json in [
        (dataclasses.replace(seeded_cache, exomol_max_transitions=0), lambda url: definition),
        (seeded_cache, lambda url: (_ for _ in ()).throw(exomol_mod.DownloadError("offline"))),
    ]:
        monkeypatch.setattr(exomol_mod, "get_json", get_json)
        with pytest.raises(AssertionError, match="must not run"):
            get_backend("exomol", cfg).download(iso)


def test_charged_molecule_paths(seeded_cache, monkeypatch):
    """exomol.all names the molecule CH+, ExoMol's paths (and PyExoCross's cache) use CH_p."""
    from astrolinedata.backends import TooLargeError

    assert exomol_mod.dataset_url("CH+", "12C-1H_p", "PYT") == f"{exomol_mod.DB_URL}/CH_p/12C-1H_p/PYT/"
    assert exomol_mod.dataset_url("CH_p", "12C-1H_p", "PYT") == f"{exomol_mod.DB_URL}/CH_p/12C-1H_p/PYT/"
    assert exomol_mod.dataset_url("SiO", "29Si-16O", "EBJT") == f"{exomol_mod.DB_URL}/SiO/29Si-16O/EBJT/"

    be = get_backend("exomol", seeded_cache)
    iso = dataclasses.replace(be.find("SiO", "29Si-16O"), molecule="CH+", iso_slug="12C-1H_p", dataset="PYT")
    assert be._raw_dir(iso) == seeded_cache.cache_dir / "exomol" / "CH_p" / "12C-1H_p" / "PYT"

    urls = []
    definition = {"dataset": {"transitions": {"number_of_transitions": 10**12}}}
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: urls.append(url) or definition)
    with pytest.raises(TooLargeError):
        be._check_size(iso)
    assert urls == [f"{exomol_mod.DB_URL}/CH_p/12C-1H_p/PYT/12C-1H_p__PYT.def.json"]


def test_segments_for_a_wavenumber_range(seeded_cache, monkeypatch):
    """Only the transition files of the range are downloaded; the cache check follows the range."""
    import math

    from astrolinedata.backends import TooLargeError
    from astrolinedata.backends.exomol import DatasetInfo

    be = get_backend("exomol", seeded_cache)
    iso = be.find("SiO", "29Si-16O")
    base = f"https://www.exomol.com/db/SiO/29Si-16O/EBJT/{iso.name}"
    seg_urls = [f"{base}__{lo:05d}-{lo + 1000:05d}.trans.bz2" for lo in range(0, 4000, 1000)]
    info = DatasetInfo("EBJT", files=(f"{base}.states.bz2", *seg_urls))
    assert [s[:2] for s in info.segments()] == [(0, 1000), (1000, 2000), (2000, 3000), (3000, 4000)]
    monkeypatch.setattr(be, "_dataset_info", lambda iso: info)

    raw = be._raw_dir(iso)
    definition = {"dataset": {"transitions": {"number_of_transitions": 1000,
                                              "number_of_transition_files": 4, "max_wavenumber": 4000.0}}}
    calls = []

    class FakePyExoCross:
        @staticmethod
        def download(**kwargs):
            config = kwargs["species_info"]["SiO"]["29Si-16O"]
            calls.append(config)
            lo, hi = config.get("wn_range") or (0, math.inf)
            raw.mkdir(parents=True, exist_ok=True)
            (raw / f"{iso.name}.def.json").write_text(json.dumps(definition))
            (raw / f"{iso.name}.states.bz2").write_bytes(b"")
            (raw / f"{iso.name}.pf").write_bytes(b"")
            for url in seg_urls:  # as PyExoCross: the segments fully inside wn_range
                a, b = map(int, url.split("__")[-1].split(".")[0].split("-"))
                if a >= lo and b <= hi:
                    (raw / url.split("/")[-1]).write_bytes(b"")

    monkeypatch.setattr(exomol_mod, "_pyexocross", lambda: FakePyExoCross)
    monkeypatch.setattr(exomol_mod, "get_json", lambda url: definition)

    # 500-1500 overlaps two segments: PyExoCross gets their outer limits
    be.download(iso, nu_range=(500.0, 1500.0))
    assert calls[-1]["wn_range"] == [0, 2000]
    assert be._raw_problem(iso, (500.0, 1500.0)) is None
    assert be._raw_problem(iso, (0.0, 2000.0)) is None
    assert be._raw_problem(iso, (1500.0, 2500.0)) == "no transition file for 2000-2500 cm-1"
    assert be._raw_problem(iso) == "2 of 4 transition files"  # the full dataset is not complete
    be.download(iso, nu_range=(0.0, 2000.0))  # cached: nothing to do
    assert len(calls) == 1
    be.download(iso, nu_range=(1500.0, math.inf))  # up to the end of the data
    assert calls[-1]["wn_range"] == [1000, 4000] and be._raw_problem(iso) is None
    with pytest.raises(NotFoundError, match="cover 0-4000"):
        be.download(iso, nu_range=(5000.0, 6000.0), force=True)

    # size check: the share of the range is estimated from the file sizes
    sizes = dict(zip(seg_urls, [100, 300, 600, 1000]))
    monkeypatch.setattr(exomol_mod, "content_length", lambda url: sizes[url])
    small = dataclasses.replace(seeded_cache, exomol_max_transitions=150)
    with pytest.raises(TooLargeError, match="about 200 transitions"):  # 1000 * 400/2000
        get_backend("exomol", small)._check_size(iso, info.segments(), info.segments()[:2])
    get_backend("exomol", small)._check_size(iso, info.segments(), info.segments()[:1])  # 50: fine


def test_select_quanta():
    mgh = json.loads((LOCAL_EXOMOL_DATA / "MgH/24Mg-1H/XAB/24Mg-1H__XAB.def.json").read_text())
    q = select_quanta(mgh)
    assert q.global_ == ("ElecState", "v")  # 12 + 3 = 15 characters
    assert q.local == ("J", "Omega", "+/-", "e/f")  # 7 + 5 + 1 + 1
    assert q.dropped == ("Lambda", "Sigma")
    assert q.formats["Omega"] == "%5.1f"  # declared I5, but Omega = 0.5 in the states file
    assert q.formats["Lambda"] == "%5d"
    assert q.pyexocross_options()["local_qn_format_list"] == ["%7.1f", "%5.1f", "%1s", "%1s"]

    sio = json.loads((LOCAL_EXOMOL_DATA / "SiO/29Si-16O/EBJT/29Si-16O__EBJT.def.json").read_text())
    q = select_quanta(sio)
    assert (q.global_, q.local, q.dropped) == (("v",), ("J",), ())  # "dcs:v" -> "v"
    assert q.formats["J"] == "%7.1f"  # declared %7d/%7.1f

    # an H2O-like states file (no prefix, Fortran formats only)
    fields = [("ID", "I12"), ("E", "F12.6"), ("gtot", "I6"), ("J", "I7"), ("Gtot", "A3"),
              ("v1", "I3"), ("v2", "I3"), ("v3", "I3"), ("Gvib", "A3"), ("Ka", "I3"), ("Kc", "I3"),
              ("Grot", "A3"), ("Auxiliary:x", "A2")]
    h2o = {"dataset": {"states": {"num_quanta": 8,
                                  "states_file_fields": [{"name": n, "ffmt": f} for n, f in fields]}}}
    q = select_quanta(h2o)
    assert q.global_ == ("v1", "v2", "v3", "Gvib")
    assert q.local == ("J", "Ka", "Kc")  # 7 + 3 + 3; Gtot/Grot do not fit
    assert q.dropped == ("Gtot", "Grot")
    for labels in (q.global_, q.local):
        assert sum(q.width(x) for x in labels) <= 15


@pytest.mark.parametrize(
    "missing, message",
    [
        ("pyexocross", r"ExoMol support needs PyExoCross: pip install"),
        ("bs4", r"PyExoCross is installed but cannot be imported: No module named 'bs4'"),
    ],
)
def test_pyexocross_import_error_message(monkeypatch, missing, message):
    """A missing PyExoCross gives the install hint; a broken one names the real cause."""
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "pyexocross":
            raise ModuleNotFoundError(f"No module named '{missing}'", name=missing)
        return real_import(name, *args, **kwargs)

    monkeypatch.delitem(__import__("sys").modules, "pyexocross", raising=False)
    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(ImportError, match=message):
        exomol_mod._pyexocross()


HAVE_PYEXOCROSS = importlib.util.find_spec("pyexocross") is not None
HAVE_ASTROPY = importlib.util.find_spec("astropy") is not None


@pytest.mark.skipif(not HAVE_PYEXOCROSS, reason="PyExoCross not installed")
def test_convert_mgh_with_pyexocross(seeded_cache):
    """Full PyExoCross conversion of a small, already downloaded line list (no network).

    PyExoCross must not be imported by the test itself: it stores sys.stdout at
    import time, and importing it the wrong way was a real bug.
    """
    if HAVE_ASTROPY:
        seeded_cache.output_format = "both"  # .par/.pf and the FITS file from one run
    be = get_backend("exomol", seeded_cache)
    iso = be.find("MgH", "24Mg-1H")
    assert iso.dataset == "XAB"
    shutil.copytree(LOCAL_EXOMOL_DATA / "MgH" / "24Mg-1H" / "XAB", be._raw_dir(iso))
    be.download(iso)  # cached: must not download
    meta_path = be.fetch(iso)

    meta = json.loads(meta_path.read_text())
    assert meta["abundance_scaled"] is False
    assert meta["line_list"]["species_id"] == 991
    assert "warning" not in meta["line_list"]  # all states have an energy
    assert meta["files"]["def"] == "24Mg-1H__XAB.def.json"
    assert check_par(meta_path.with_suffix(".par")).ok
    # Q(T) is the dataset's .pf file (1-5000 K) on the 5 K grid, not extrapolated
    t, q = read_pf(meta_path.with_suffix(".pf"))
    assert t[0] == 5.0 and t[-1] == 5000.0 and len(t) == 1000
    raw_t, raw_q = exomol_mod.read_exomol_pf(be._raw_dir(iso) / "24Mg-1H__XAB.pf")
    assert np.allclose(q, raw_q[4::5], rtol=1e-6)
    pf_meta = meta["partition_function"]
    assert pf_meta["source"].startswith("ExoMol .pf file") and pf_meta["file"] == "24Mg-1H__XAB.pf"
    assert (pf_meta["native_tmin"], pf_meta["native_tmax"]) == (1.0, 5000.0)
    assert {r["key"] for r in meta["references"]} >= {"Tennyson2024", "Zhang2024"}
    assert not (be.cache_dir / "_work" / iso.name).exists()
    assert meta["formula_hitran"] == "24MgH"

    # quantum numbers from the states file, in the layout recorded in the metadata
    quanta = meta["line_list"]["quanta"]
    assert [x["label"] for x in quanta["global"]] == ["ElecState", "v"]
    assert [x["label"] for x in quanta["local"]] == ["J", "Omega", "+/-", "e/f"]
    lines = read_par(meta_path.with_suffix(".par"))
    states = {s.strip()[:-3].strip() for s in lines["global_lower_quanta"]}
    assert states == {"X2SIGMA+"}  # all lines end in the ground state
    assert "A2PI" in {s.strip()[:-3].strip() for s in lines["global_upper_quanta"]}
    local = lines["local_upper_quanta"][0]  # 1 blank + J(7) Omega(5) +/-(1) e/f(1)
    assert float(local[1:8]) % 1 == 0.5
    assert {s[8:13].strip() for s in lines["local_upper_quanta"]} <= {"0.5", "-0.5", "1.5", "-1.5"}
    assert {s[13] for s in lines["local_upper_quanta"]} == {"+", "-"}
    assert {s[14] for s in lines["local_upper_quanta"]} == {"e", "f"}

    if HAVE_ASTROPY:
        from astrolinedata.formats.fits import read_fits

        data = read_fits(meta_path.with_suffix(".fits"))
        par = read_par(meta_path.with_suffix(".par"))
        for name in ("nu", "sw", "a", "elower"):  # float64 columns: identical
            assert np.array_equal(par[name], data.lines[name], equal_nan=True), name
        for name in ("gamma_air", "gamma_self", "n_air", "delta_air", "gp", "gpp"):
            assert np.array_equal(par[name].astype(np.float32), data.lines[name].astype(np.float32), equal_nan=True)
        assert list(par["local_upper_quanta"]) == list(data.lines["local_upper_quanta"])
        assert np.array_equal(t, data.T) and np.array_equal(q, data.Q)
        h = data.header
        assert (h["DATABASE"], h["DATASET"], h["ISOTOPOL"], h["FORMULA"]) == ("exomol", "XAB", "24Mg-1H", "24MgH")
        assert (h["MOLEC_ID"], h["ISO_ID"], h["NLINES"]) == (99, 1, meta["n_lines"])
        assert h["ABUNSCAL"] is False and h["GLOBALID"] is None
        assert data.pf_header["PFSOURCE"].startswith("ExoMol .pf file")


@pytest.mark.skipif(not HAVE_PYEXOCROSS, reason="PyExoCross not installed")
def test_convert_sio_quanta_with_pyexocross(seeded_cache):
    """SiO/EBJT (subset: v <= 1, J <= 10): J declared as %7d/%7.1f, v as dcs:v."""
    be = get_backend("exomol", seeded_cache)
    iso = be.find("SiO", "29Si-16O")
    assert iso.dataset == "EBJT"
    shutil.copytree(LOCAL_EXOMOL_DATA / "SiO" / "29Si-16O" / "EBJT", be._raw_dir(iso))
    meta_path = be.fetch(iso)
    assert check_par(meta_path.with_suffix(".par")).ok
    lines = read_par(meta_path.with_suffix(".par"))
    assert len(lines["nu"]) == 40
    assert {s.strip() for s in lines["global_upper_quanta"]} == {"0", "1"}  # v
    j_up = [float(s) for s in lines["local_upper_quanta"]]
    j_low = [float(s) for s in lines["local_lower_quanta"]]
    assert all(j.is_integer() and 0 <= j <= 10 for j in j_up + j_low)
    assert all(abs(u - lo) == 1 for u, lo in zip(j_up, j_low))  # dipole: Delta J = +-1

    # wavenumber selection: own file name, exactly the lines of the full file in the range
    full = meta_path.with_suffix(".par").read_text().splitlines()
    sel_path = be.fetch(iso, nu_range=(0.0, 100.0))
    assert sel_path.name == "29Si-16O__EBJT__0-100.json"
    selected = sel_path.with_suffix(".par").read_text().splitlines()
    assert selected == [line for line in full if float(line[3:15]) <= 100.0]
    assert 0 < len(selected) < len(full)
    sel_meta = json.loads(sel_path.read_text())
    assert sel_meta["nu_range"] == [0.0, 100.0]
    nus = [float(line[3:15]) for line in selected]
    assert sel_meta["wl_min"] == pytest.approx(1e4 / max(nus))
    assert sel_meta["wl_max"] == pytest.approx(1e4 / min(nus))
    full_meta = json.loads(meta_path.read_text())
    assert full_meta["nu_range"] is None
    assert full_meta["wl_min"] == pytest.approx(1e4 / max(float(line[3:15]) for line in full))
    assert meta_path.with_suffix(".par").read_text().splitlines() == full  # not overwritten
    with pytest.raises(RuntimeError, match="No transitions found"):  # reported by PyExoCross
        be.fetch(iso, nu_range=(20000.0, 30000.0))

    # intensity cutoff (PyExoCross conversion_threshold): exactly the lines of the full
    # file with S >= smin, in their own files
    # (between two printed values: PyExoCross compares the unrounded S)
    sw = sorted({float(line[15:25]) for line in selected})
    k = len(sw) // 2
    smin = float(f"{math.sqrt(sw[k - 1] * sw[k]):.6g}")
    cut_path = be.fetch(iso, nu_range=(0.0, 100.0), smin=smin)
    assert cut_path.name == f"29Si-16O__EBJT__0-100__Smin{smin:.4g}.json"
    cut = cut_path.with_suffix(".par").read_text().splitlines()
    assert cut == [line for line in selected if float(line[15:25]) >= smin]
    assert 0 < len(cut) < len(selected)
    assert json.loads(cut_path.read_text())["smin"] == smin
    with pytest.raises(RuntimeError, match="No transitions found"):  # all below the cutoff
        be.fetch(iso, smin=1.0)


def _range_cache_chunks():
    """Two chunks as PyExoCross 1.1.22 builds them for its range cache (writerangecache).

    The states are looked up with ``reindex``: a transition to a state that PyExoCross
    dropped (energy ``nan`` in the states file) makes ``g'`` float64 in that chunk only.
    """
    pd = pytest.importorskip("pandas")
    pa = pytest.importorskip("pyarrow")
    states = pd.DataFrame({"id": [1, 2, 3], "E": [0.0, 10.0, 20.0], "g": np.array([2, 4, 6], dtype="int32")})
    index = states.set_index("id")
    tables = []
    for pairs in ([(2, 1), (4, 1)], [(3, 1), (3, 2)]):  # (upper, lower); state 4 is missing
        up = index.reindex([u for u, _ in pairs])
        low = index.reindex([lo for _, lo in pairs])
        frame = pd.DataFrame({"g'": up["g"].to_numpy(), 'g"': low["g"].to_numpy(),
                              "v": up["E"].to_numpy() - low["E"].to_numpy()})
        tables.append(pa.Table.from_pandas(frame[frame["v"].notna()], preserve_index=False))
    return tables


def test_range_cache_chunks_reproduce_the_pyexocross_error(tmp_path):
    pq = pytest.importorskip("pyarrow.parquet")
    first, second = _range_cache_chunks()
    assert str(first.schema.field("g'").type) == "double" and str(second.schema.field("g'").type) == "int32"
    writer = pq.ParquetWriter(tmp_path / "cache.parquet", first.schema)
    writer.write_table(first)
    with pytest.raises(ValueError, match="schema does not match"):
        writer.write_table(second)
    writer.close()


def test_consistent_parquet_chunks(tmp_path):
    """The workaround casts later chunks to the schema of the first one and reports it."""
    pq = pytest.importorskip("pyarrow.parquet")
    original = pq.ParquetWriter
    first, second = _range_cache_chunks()
    casts: list[tuple[str, str, str]] = []
    with exomol_mod._consistent_parquet_chunks(casts):
        writer = pq.ParquetWriter(tmp_path / "cache.parquet", first.schema)
        writer.write_table(first)
        writer.write_table(second)
        writer.close()
    assert pq.ParquetWriter is original  # restored
    assert casts == [("g'", "int32", "double")]
    assert exomol_mod._missing_state_casts(casts) == ["g'"]
    table = pq.read_table(tmp_path / "cache.parquet")
    assert table.column("g'").to_pylist() == [4.0, 6.0, 6.0]
    assert table.column('g"').to_pylist() == [2, 2, 4]

    # same schema: nothing to report
    casts.clear()
    with exomol_mod._consistent_parquet_chunks(casts):
        writer = pq.ParquetWriter(tmp_path / "same.parquet", first.schema)
        writer.write_table(first)
        writer.write_table(first)
        writer.close()
    assert casts == []


def test_missing_state_casts():
    """Only casts from a real type (not from ``null``) point to missing states."""
    assert exomol_mod._missing_state_casts([("tau'", "null", "string")]) == []
    casts = [("tau'", "null", "string"), ("g'", "double", "int32"), ("g'", "int32", "double")]
    assert exomol_mod._missing_state_casts(casts) == ["g'"]


def test_consistent_parquet_chunks_null_column(tmp_path):
    """A text column without values in one chunk (type null) is cast to the file type."""
    pa = pytest.importorskip("pyarrow")
    pq = pytest.importorskip("pyarrow.parquet")
    first = pa.table({"tau'": pa.array(["1.0e-3", None]), "v": [1.0, 2.0]})
    second = pa.table({"tau'": pa.array([None, None]), "v": [3.0, 4.0]})
    assert str(second.schema.field("tau'").type) == "null"
    casts: list[tuple[str, str, str]] = []
    with exomol_mod._consistent_parquet_chunks(casts):
        with pq.ParquetWriter(tmp_path / "tau.parquet", first.schema) as writer:
            writer.write_table(first)
            writer.write_table(second)
    assert casts == [("tau'", "null", "string")] and exomol_mod._missing_state_casts(casts) == []
    assert pq.read_table(tmp_path / "tau.parquet").column("tau'").to_pylist() == ["1.0e-3", None, None, None]


def _pyexocross_states_cache(raw: Path, n_kept: int) -> None:
    """A PyExoCross states cache with n_kept states, as in .pyexocross_cache."""
    pa = pytest.importorskip("pyarrow")
    pq = pytest.importorskip("pyarrow.parquet")
    cache = raw / ".pyexocross_cache"
    cache.mkdir(parents=True)
    pq.write_table(pa.table({"id": list(range(1, n_kept + 1))}), cache / "X__D.states.parquet")
    (cache / "manifest.json").write_text(json.dumps({"ranges": [], "states": {"path": "X__D.states.parquet"}}))


def test_states_without_energy(tmp_path):
    definition = {"dataset": {"states": {"number_of_states": 10}}}
    assert exomol_mod._states_without_energy(tmp_path, definition) is None  # no cache
    _pyexocross_states_cache(tmp_path, 7)
    assert exomol_mod._states_without_energy(tmp_path, definition) == 3
    assert exomol_mod._states_without_energy(tmp_path, {"dataset": {}}) is None
    assert exomol_mod._states_without_energy(tmp_path, {"dataset": {"states": {"number_of_states": 7}}}) == 0


def test_missing_states_note(tmp_path):
    definition = {"dataset": {"states": {"number_of_states": 10}}}
    g_cast = [("g'", "int32", "double")]
    # number of states unknown: only a cast of a real type gives the general note
    assert exomol_mod._missing_states_note(tmp_path, definition, []) is None
    assert exomol_mod._missing_states_note(tmp_path, definition, [("tau'", "null", "string")]) is None
    assert exomol_mod._missing_states_note(tmp_path, definition, g_cast) == exomol_mod.MISSING_STATES_NOTE
    # known: the number of states, with or without casts (a reused cache has none)
    _pyexocross_states_cache(tmp_path, 7)
    note = exomol_mod._missing_states_note(tmp_path, definition, [])
    assert note.startswith("3 of 10 states have no energy") and "leaves the transitions" in note
    assert exomol_mod._missing_states_note(tmp_path, {"dataset": {"states": {"number_of_states": 7}}}, g_cast) is None


def test_pyexocross_status_one_file():
    """Status texts from the PyExoCross output of a conversion with one transition file."""
    status = exomol_mod.PyExoCrossStatus()
    lines = [
        "Number of selected transitions files          : 1",
        "Reading states ...",
        "Creating range Parquet cache: /c/ranges/X__00000-10000000000.trans.parquet",
        "[          ]   0%",  # files handed to the workers: no information
        "Processing X__00000-10000000000.trans.parquet [████      ]  40%",
        "Combining X__00000-10000000000.trans.parquet [██        ]  20%",
        "Running time on system    : 56.67 s",
        "Saving HITRAN format data into file ...",
    ]
    assert [status(line) for line in lines] == [
        None, "reading states", "building the transition cache", None,
        "transitions: reading 40%", "transitions: combining 20%", None, "writing the .par file",
    ]


def test_pyexocross_status_several_files():
    status = exomol_mod.PyExoCrossStatus()
    assert status("Number of selected transitions files          : 3") is None
    assert status("Processing a.trans.bz2 [█████     ]  50%") == "transitions: 0 of 3 files done"
    assert status("Combining a.trans.bz2 [██████████] 100%") == "transitions: 1 of 3 files done"
    assert status("Combining a.trans.bz2 [██████████] 100%") == "transitions: 1 of 3 files done"  # counted once
    assert status("Combining b.trans.bz2 [██████████] 100%") == "transitions: 2 of 3 files done"


def test_faulty_pyexocross_par_stops_the_conversion(tmp_path):
    """A .par file from PyExoCross with wrong lines is an error, with the problems."""
    from astrolinedata.formats.par import format_par_line

    good = format_par_line({"molec_id": 99, "local_iso_id": 1, "nu": 1.0, "sw": 1e-20, "a": 1e-3,
                            "elower": 10.0, "gp": 3.0, "gpp": 1.0})
    par = tmp_path / "X__D.par"
    par.write_text(good + "\n")
    exomol_mod._check_pyexocross_par(par, "X__D", tmp_path / "x.log")  # correct: no error
    shifted = good[:127] + "300000.0" + good[133:]  # Ierr written as float: 162 characters
    assert len(shifted) == 162
    par.write_text(good + "\n" + shifted + "\n")
    with pytest.raises(RuntimeError, match=r"PyExoCross wrote a faulty \.par file for X__D: 1 of 2 lines") as err:
        exomol_mod._check_pyexocross_par(par, "X__D", tmp_path / "x.log")
    assert str(par) in str(err.value) and "x.log" in str(err.value)


@pytest.mark.parametrize("cache", [None, "auto", "none"])
def test_pyexocross_cache_option(seeded_cache, monkeypatch, cache):
    """[exomol] pyexocross_cache is passed to PyExoCross; default "parquet"."""
    calls: list[dict] = []

    class FakePyExoCross:
        @staticmethod
        def conversion(**kwargs):
            calls.append(kwargs)
            raise ValueError("stop here")

    config = seeded_cache if cache is None else dataclasses.replace(seeded_cache, exomol_pyexocross_cache=cache)
    be = get_backend("exomol", config)
    iso = be.find("SiO", "29Si-16O")
    shutil.copytree(LOCAL_EXOMOL_DATA / "SiO" / "29Si-16O" / "EBJT", be._raw_dir(iso))
    monkeypatch.setattr(exomol_mod, "_pyexocross", lambda: FakePyExoCross)
    with pytest.raises(RuntimeError, match="PyExoCross conversion failed.*stop here"):
        be.fetch(iso)
    assert calls[0]["cache"] == (cache or "parquet")
