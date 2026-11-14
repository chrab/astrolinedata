"""Tests against the real HITRAN and ExoMol servers (run with ``pytest --network``)."""

import importlib.util
import json

import pytest

import astrolinedata as ald
from astrolinedata.formats import check_par, read_pf

pytestmark = pytest.mark.network


def test_hitran_catalogue_and_download(config):
    entries = ald.list_species("hitran", "CO", config=config, refresh=True)
    assert any(e.iso_slug == "13C-18O" for e in entries)

    (meta_path,) = ald.download("CO", "13C-18O", "hitran", config=config)
    meta = json.loads(meta_path.read_text())
    check = check_par(meta_path.with_suffix(".par"))
    assert check.ok and check.n_lines == meta["n_lines"] > 100
    t, q = read_pf(meta_path.with_suffix(".pf"))
    assert t[0] == 5.0 and q[0] > 0
    assert isinstance(ald.check_updates("hitran", config=config), list)


def test_exomol_catalogue_and_search(config):
    hits = ald.search("MgH", config=config)
    assert any(e.iso_slug == "24Mg-1H" for e in hits["exomol"])


@pytest.mark.skipif(importlib.util.find_spec("pyexocross") is None, reason="PyExoCross not installed")
def test_exomol_download_and_convert(config):
    (meta_path,) = ald.download("MgH", "24Mg-1H", "exomol", config=config)
    assert check_par(meta_path.with_suffix(".par")).ok
    assert isinstance(ald.check_updates("exomol", config=config), list)
