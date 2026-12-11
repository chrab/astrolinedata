"""Readers of the BASECOL level and rate texts (stored samples, no network)."""

from pathlib import Path

import numpy as np
import pytest

from astrolinedata.basecol.files import read_levels_text, read_rates_text

DATA = Path(__file__).parent / "data" / "basecol_web"


def _text(name: str) -> str:
    return (DATA / name).read_text()


def test_levels_co_plus():
    lev = read_levels_text(_text("levels_294.txt"))
    assert lev.names == ("N",)
    assert len(lev.quanta) == 5
    assert lev.energy.dtype == np.float64
    assert lev.energy.shape == (5,)
    assert lev.energy[1] == 3.864
    assert lev.quanta[1] == (1.0,)


def test_levels_hcn_hf():
    lev = read_levels_text(_text("levels_423.txt"))
    assert lev.names == ("J", "F")
    assert lev.quanta[2] == (1.0, 2.0)
    assert lev.energy[1] == lev.energy[2] == 2.9564


def test_levels_electron_half_integer():
    lev = read_levels_text(_text("levels_67.txt"))
    assert lev.names == ("S",)
    assert lev.quanta == [(0.5,)]


def test_levels_p_h2():
    lev = read_levels_text(_text("levels_43.txt"))
    assert lev.names == ("J",)
    assert lev.energy.tolist() == [0.0]


def test_levels_bad_row():
    lines = _text("levels_423.txt").splitlines()
    idx = next(i for i, ln in enumerate(lines) if ln.split()[:1] == ["3"] and len(ln.split()) == 4)
    lines[idx] = "       3       2.956400              1"  # F missing
    with pytest.raises(ValueError, match=rf"line {idx + 1}"):
        read_levels_text("\n".join(lines))


def test_levels_bad_numbering():
    lines = _text("levels_294.txt").splitlines()
    idx = next(i for i, ln in enumerate(lines) if ln.split()[:1] == ["3"] and len(ln.split()) == 3)
    lines[idx] = lines[idx].replace("3", "7", 1)
    with pytest.raises(ValueError, match=rf"line {idx + 1}"):
        read_levels_text("\n".join(lines))


def test_levels_no_header():
    with pytest.raises(ValueError, match="Level"):
        read_levels_text("nothing here\n")


def test_rates_co_plus():
    r = read_rates_text(_text("rates_384.txt"))
    assert r.temperatures.tolist() == [100.0, 500.0, 1000.0, 5000.0, 10000.0]
    assert r.rates.shape == (20, 5)
    assert r.rates.dtype == np.float64
    assert r.initial.dtype == np.int64
    assert (r.initial[0], r.final[0], r.collider_initial[0], r.collider_final[0]) == (1, 2, 1, 1)
    assert r.rates[0, 0] == 3.8937e-06
    assert r.rates[-1, -1] == 4.9096e-07


def test_rates_hcn():
    r = read_rates_text(_text("rates_526.txt"))
    assert r.temperatures.shape == (12,)
    assert r.rates.shape == (30, 12)
    assert (r.initial[0], r.final[0]) == (2, 1)


def test_rates_bad_count():
    text = _text("rates_384.txt").replace("number of transitions :\n20", "number of transitions :\n21")
    with pytest.raises(ValueError, match="21"):
        read_rates_text(text)


def test_rates_bad_temperature_count():
    text = _text("rates_384.txt").replace("number of temperatures :\n5", "number of temperatures :\n6")
    with pytest.raises(ValueError, match="temperature"):
        read_rates_text(text)


def test_rates_bad_row():
    lines = _text("rates_384.txt").splitlines()
    idx = next(i for i, ln in enumerate(lines) if ln.split()[:2] == ["2", "3"])
    lines[idx] = "    2      3      1      1     2.4562e-06     abc"
    with pytest.raises(ValueError, match=rf"line {idx + 1}"):
        read_rates_text("\n".join(lines))
