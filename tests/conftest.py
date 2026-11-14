from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from astrolinedata.config import Config

DATA = Path(__file__).parent / "data"


def pytest_addoption(parser):
    parser.addoption("--network", action="store_true", help="run tests that need internet access")


def pytest_collection_modifyitems(config, items):
    skip_net = pytest.mark.skip(reason="needs --network")
    skip_fc = pytest.mark.skip(reason="gfortran not found")
    have_gfortran = shutil.which("gfortran") is not None
    for item in items:
        if "network" in item.keywords and not config.getoption("--network"):
            item.add_marker(skip_net)
        if "fortran" in item.keywords and not have_gfortran:
            item.add_marker(skip_fc)


@pytest.fixture(autouse=True)
def _isolated_environment(monkeypatch, tmp_path):
    """Never read the user's config or write into the user's directories."""
    for var in ("ASTROLINEDATA_CONFIG", "ASTROLINEDATA_CACHE_DIR", "ASTROLINEDATA_OUTPUT_DIR"):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setattr("astrolinedata.config.USER_CONFIG_PATH", tmp_path / "no-user-config.toml")
    monkeypatch.chdir(tmp_path)


@pytest.fixture
def data_dir() -> Path:
    return DATA


@pytest.fixture
def config(tmp_path) -> Config:
    return Config(cache_dir=tmp_path / "cache", output_dir=tmp_path / "out")


@pytest.fixture
def seeded_cache(config):
    """Cache with the HITRAN iso-meta page, the ExoMol master file and the ExoMol API
    answer for SiO (all fresh, so nothing is downloaded)."""
    hitran = config.cache_for("hitran")
    exomol = config.cache_for("exomol")
    hitran.mkdir(parents=True)
    exomol.mkdir(parents=True)
    shutil.copy(DATA / "hitran_iso_meta.html", hitran / "iso_meta.html")
    shutil.copy(DATA / "exomol.all", exomol / "exomol.all")
    (exomol / "api").mkdir()
    shutil.copy(DATA / "exomol_api_SiO.json", exomol / "api" / "SiO.json")
    for p in (hitran / "iso_meta.html", exomol / "exomol.all", exomol / "api" / "SiO.json"):
        os.utime(p)  # make the cache look fresh
    return config
