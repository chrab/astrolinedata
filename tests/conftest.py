from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import pytest

from astrolinedata.config import Config

DATA = Path(__file__).parent / "data"


def pytest_addoption(parser):
    parser.addoption("--network", action="store_true", help="run tests that need internet access")
    parser.addoption(
        "--large", action="store_true",
        help="also run network tests with large downloads (hundreds of MB, minutes); needs --network",
    )


def pytest_collection_modifyitems(config, items):
    skip_net = pytest.mark.skip(reason="needs --network")
    skip_large = pytest.mark.skip(reason="needs --network --large")
    skip_fc = pytest.mark.skip(reason="gfortran not found")
    have_gfortran = shutil.which("gfortran") is not None
    for item in items:
        if "network" in item.keywords and not config.getoption("--network"):
            item.add_marker(skip_net)
        elif "large" in item.keywords and not config.getoption("--large"):
            item.add_marker(skip_large)
        if "fortran" in item.keywords and not have_gfortran:
            item.add_marker(skip_fc)


class NetworkAccessError(AssertionError):
    """Raised for a real HTTP request in a test that is not marked ``network``."""


@pytest.fixture(autouse=True)
def _no_network(request, monkeypatch):
    """Fail on any real HTTP request (requests) outside ``network`` tests.

    The code catches network errors and falls back to cached data or warnings, so a
    request that leaks into an offline test would otherwise go unnoticed. Tests that
    serve pages themselves patch the functions above ``requests`` and are unaffected.
    """
    if request.node.get_closest_marker("network"):
        return
    import requests

    def refuse(self, method, url, *args, **kwargs):
        raise NetworkAccessError(f"network access in an offline test: {method} {url}")

    monkeypatch.setattr(requests.Session, "request", refuse)


@pytest.fixture(autouse=True)
def _isolated_environment(monkeypatch, tmp_path):
    """Never read the user's config or write into the user's directories."""
    for var in ("ASTROLINEDATA_CONFIG", "ASTROLINEDATA_CACHE_DIR", "ASTROLINEDATA_OUTPUT_DIR", "XUVTOP"):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setattr("astrolinedata.config.USER_CONFIG_PATH", tmp_path / "no-user-config.toml")
    monkeypatch.setattr("astrolinedata.net._LAST_DOWNLOAD", {})  # no pause carried over between tests
    monkeypatch.chdir(tmp_path)


#: set to a directory with libcfitsio.* to choose the CFITSIO used by the Fortran FITS test
ENV_CFITSIO_LIBDIR = "ASTROLINEDATA_CFITSIO_LIBDIR"


@pytest.fixture
def cfitsio_libdir() -> Path:
    """Directory with the CFITSIO library (the active env first); skips the test if none."""
    candidates = [
        os.environ.get(ENV_CFITSIO_LIBDIR),
        os.path.join(sys.prefix, "lib"),
        os.path.join(os.environ["CONDA_PREFIX"], "lib") if os.environ.get("CONDA_PREFIX") else None,
        "/opt/homebrew/lib",
        "/usr/local/lib",
        "/usr/lib",
        "/usr/lib/x86_64-linux-gnu",
    ]
    for candidate in candidates:
        if candidate and any(Path(candidate).glob("libcfitsio.*")):
            return Path(candidate)
    pytest.skip(f"CFITSIO not found (set {ENV_CFITSIO_LIBDIR})")


@pytest.fixture
def data_dir() -> Path:
    return DATA


@pytest.fixture
def config(tmp_path) -> Config:
    """Test configuration: own directories, no pause between downloads (served files)."""
    return Config(cache_dir=tmp_path / "cache", output_dir=tmp_path / "out", download_delay=0.0)


@pytest.fixture
def seeded_cache(config):
    """Cache with the HITRAN iso-meta page, the ExoMol master file, the ExoMol API
    answer for SiO, the LAMDA index (trimmed to CO, H2O, OH, HCN, CCH, C2S, CH2) with these molecule
    pages, the EMAA pages, the CDMS species list (trimmed) and the BASECOL element list (all fresh, so nothing is
    downloaded)."""
    hitran = config.cache_for("hitran")
    exomol = config.cache_for("exomol")
    hitran.mkdir(parents=True)
    exomol.mkdir(parents=True)
    lamda_web = config.cache_for("lamda") / "web"
    lamda_web.mkdir(parents=True)
    for page in (DATA / "lamda_web").glob("*.html"):
        shutil.copy(page, lamda_web / page.name)
        os.utime(lamda_web / page.name)
    emaa = config.cache_for("emaa")
    (emaa / "details").mkdir(parents=True)
    (emaa / "api").mkdir()
    shutil.copy(DATA / "emaa_web" / "species-list.html", emaa / "species-list.html")
    for species in ("CO", "HCN"):
        shutil.copy(DATA / "emaa_web" / f"details_{species}.html", emaa / "details" / f"{species}.html")
    for answer in (DATA / "emaa_web").glob("colliders_*.json"):
        shutil.copy(answer, emaa / "api" / answer.name.removeprefix("colliders_"))
    for p in emaa.rglob("*"):
        os.utime(p)
    cdms = config.cache_for("cdms")
    cdms.mkdir(parents=True)
    shutil.copy(DATA / "cdms_web" / "partition_function.html", cdms / "partition_function.html")
    os.utime(cdms / "partition_function.html")
    basecol = config.cache_for("basecol")
    basecol.mkdir(parents=True)
    shutil.copy(DATA / "basecol_web" / "elements.json", basecol / "elements.json")
    os.utime(basecol / "elements.json")
    shutil.copy(DATA / "hitran_iso_meta.html", hitran / "iso_meta.html")
    shutil.copy(DATA / "exomol.all", exomol / "exomol.all")
    (exomol / "api").mkdir()
    shutil.copy(DATA / "exomol_api_SiO.json", exomol / "api" / "SiO.json")
    for p in (hitran / "iso_meta.html", exomol / "exomol.all", exomol / "api" / "SiO.json"):
        os.utime(p)  # make the cache look fresh
    return config
