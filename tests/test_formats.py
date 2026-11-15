import math

import numpy as np
import pytest

from astrolinedata.formats import (
    PAR_LINE_LENGTH,
    add_count_header,
    check_par,
    format_par_line,
    read_par,
    read_pf,
    write_par,
    write_pf,
)
from astrolinedata.formats.par import iso_code, iso_number, par_field

RECORD = {
    "molec_id": 5,
    "local_iso_id": 1,
    "nu": 2143.271,
    "sw": 4.5e-19,
    "a": 12.3,
    "gamma_air": 0.0546,
    "gamma_self": 0.061,
    "elower": 3.8450,
    "n_air": 0.75,
    "delta_air": -0.00234,
    "global_upper_quanta": "1",
    "global_lower_quanta": "0",
    "local_upper_quanta": "R  1",
    "local_lower_quanta": "",
    "ierr": "466666",
    "iref": " 1 2 3 4 5 6",
    "line_mixing_flag": " ",
    "gp": 5.0,
    "gpp": 3.0,
}


def test_iso_codes():
    assert [iso_code(i) for i in (1, 9, 10, 11, 12)] == ["1", "9", "0", "A", "B"]
    for i in range(1, 37):
        assert iso_number(iso_code(i)) == i
    assert iso_code(36) == "Z"
    assert iso_number(" ") == 1 and iso_number("a") == 11
    for bad in ("#", "AB"):
        with pytest.raises(ValueError):
            iso_number(bad)
    with pytest.raises(ValueError):
        iso_code(37)


def test_format_par_line():
    line = format_par_line(RECORD)
    assert len(line) == PAR_LINE_LENGTH
    assert line[:3] == " 51"
    assert par_field(line, "gamma_air") == ".0546"  # leading zero dropped (F5.4)
    assert par_field(line, "gamma_self") == "0.061"  # F5.3
    assert par_field(line, "delta_air") == "-.002340"
    assert par_field(line, "gp") == "    5.0"


def test_missing_broadening_is_blank(tmp_path):
    rec = dict(RECORD, gamma_air=None, n_air=math.nan, delta_air=None)
    line = format_par_line(rec)
    assert len(line) == PAR_LINE_LENGTH
    assert par_field(line, "gamma_air") == " " * 5
    assert par_field(line, "n_air") == " " * 4
    path = tmp_path / "x.par"
    write_par(path, [rec, RECORD])
    data = read_par(path)
    assert np.isnan(data["gamma_air"][0]) and np.isnan(data["delta_air"][0])
    assert data["gamma_air"][1] == pytest.approx(0.0546)
    assert data["delta_air"][1] == pytest.approx(-0.00234)


def test_value_too_wide():
    with pytest.raises(ValueError):
        format_par_line(dict(RECORD, gamma_air=12.5))


def test_par_roundtrip(tmp_path):
    path = tmp_path / "x.par"
    recs = [dict(RECORD, nu=1000.0 + i, local_iso_id=10) for i in range(3)]
    assert write_par(path, recs) == 3
    check = check_par(path)
    assert check.ok and check.n_lines == 3
    data = read_par(path)
    assert list(data["local_iso_id"]) == [10, 10, 10]
    assert data["nu"][2] == pytest.approx(1002.0)
    assert data["a"][0] == pytest.approx(12.3)


@pytest.mark.parametrize("name", ["hitran_h2o_iso2_sample.par", "exomol_sio_sample.par"])
def test_real_par_files(data_dir, name):
    path = data_dir / name
    assert check_par(path).ok
    data = read_par(path)
    assert len(data["nu"]) == 5
    assert np.all(data["a"] > 0)


def test_check_par_detects_bad_lines(tmp_path):
    path = tmp_path / "bad.par"
    path.write_text(format_par_line(RECORD) + "\n" + "too short\n")
    check = check_par(path)
    assert not check.ok and check.bad_lines == [2]


def test_pf_roundtrip(tmp_path):
    path = tmp_path / "x.pf"
    write_pf(path, [5.0, 10.0, 15.0], [1.0, 2.5, 4.0])
    assert path.read_text().splitlines()[0] == "3"
    t, q = read_pf(path)
    assert list(t) == [5.0, 10.0, 15.0]
    assert q[1] == pytest.approx(2.5)


def test_add_count_header_keeps_data_lines(data_dir, tmp_path):
    src = data_dir / "exomol_raw_sample.pf"
    dst = tmp_path / "out.pf"
    n = add_count_header(src, dst)
    lines = dst.read_text().splitlines()
    assert lines[0] == str(n)
    assert lines[1:] == [line.rstrip() for line in src.read_text().splitlines() if line.strip()]
    with pytest.raises(ValueError):
        add_count_header(dst, tmp_path / "again.pf")  # already has a header


def test_read_pf_rejects_missing_header(data_dir):
    with pytest.raises(ValueError):
        read_pf(data_dir / "exomol_raw_sample.pf")
