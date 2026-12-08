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


def test_nu_range_helpers():
    import math

    from astrolinedata.backends.base import make_nu_range, nu_range_metadata, nu_range_suffix
    from astrolinedata.formats.par import wavelength_range

    assert make_nu_range() is None
    assert make_nu_range(0, 2000) == (0.0, 2000.0)
    assert make_nu_range(numax=500) == (0.0, 500.0)
    assert make_nu_range(numin=1000.5) == (1000.5, math.inf)
    for bad in ((-1, 10), (10, 10), (20, 10)):
        with pytest.raises(ValueError, match="numin < numax"):
            make_nu_range(*bad)
    assert nu_range_suffix(None) == ""
    assert nu_range_suffix((0.0, 2000.0)) == "__0-2000"
    assert nu_range_suffix((1000.5, math.inf)) == "__1000.5-inf"
    assert nu_range_metadata((1000.5, math.inf)) == [1000.5, None]
    assert wavelength_range(2000.0, 3000.0) == (3.33333333, 5.0)
    assert wavelength_range(0.0, None) == (None, None)


def test_smin_helpers():
    from astrolinedata.backends.base import describe_selection, make_smin, selection_suffix

    assert make_smin(None) is None
    assert make_smin("1e-29") == 1e-29
    for bad in (0, -1e-30, math.inf, math.nan):
        with pytest.raises(ValueError, match="smin"):
            make_smin(bad)
    assert selection_suffix() == ""
    assert selection_suffix((0.0, 2000.0), 9.87e-29) == "__0-2000__Smin9.87e-29"
    assert selection_suffix(None, 1e-29) == "__Smin1e-29"
    assert describe_selection((0.0, 100.0), 1e-29) == "in 0-100 cm-1 with S(296 K) >= 1e-29"


def test_filter_par(tmp_path):
    from astrolinedata.formats import filter_par

    src = tmp_path / "in.par"
    lines = [format_par_line(dict(RECORD, nu=1000.0 + i, sw=10.0 ** (-20 - i))) for i in range(4)]
    src.write_text("\n".join(lines) + "\n\n")
    dst = tmp_path / "out.par"
    assert filter_par(src, dst) == 4  # no selection: all lines, blank line dropped
    assert dst.read_text().splitlines() == lines
    assert filter_par(src, dst, smin=1e-21) == 2  # 1e-20, 1e-21
    assert dst.read_text().splitlines() == lines[:2]
    assert filter_par(src, dst, 1000.5, 1003.0, smin=1e-22) == 2  # 1001, 1002
    assert dst.read_text().splitlines() == lines[1:3]
    src.write_text(lines[0][:15] + "    x     " + lines[0][25:] + "\n")
    assert filter_par(src, dst, 0, 2000) == 1  # sw not read without smin
    with pytest.raises(ValueError, match="line 1"):
        filter_par(src, dst, smin=1e-30)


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
    recs = [dict(RECORD, nu=1000.0 + i, local_iso_id=10) for i in (1, 0, 2)]
    assert write_par(path, recs) == 3
    check = check_par(path)
    assert check.ok and check.n_lines == 3
    assert (check.nu_min, check.nu_max) == (1000.0, 1002.0)
    assert (check.wl_min, check.wl_max) == (9.98003992, 10.0)
    data = read_par(path)
    assert list(data["local_iso_id"]) == [10, 10, 10]
    assert data["nu"][2] == pytest.approx(1002.0)  # order of the records kept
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
    assert check.nu_min == check.nu_max == RECORD["nu"]  # bad lines are not read


def test_check_par_detects_nan_in_numeric_fields(tmp_path):
    """nan/inf in a numeric field is an error; in a text field (quanta) it is not."""
    line = format_par_line(RECORD)
    gp_nan = line[:146] + "    nan" + line[153:]
    ierr_nan = line[:127] + "   nan" + line[133:]
    quanta_nan = line[:97] + "nan".rjust(15) + line[112:]
    assert len(gp_nan) == len(ierr_nan) == len(quanta_nan) == 160
    path = tmp_path / "nan.par"
    path.write_text("\n".join([line, gp_nan, quanta_nan, ierr_nan, "too short"]) + "\n")
    check = check_par(path)
    assert not check.ok
    assert (check.n_bad, check.bad_lines) == (1, [5])
    assert (check.n_nan, check.nan_lines) == (2, [2, 4])
    assert check.describe() == (
        "1 of 5 lines are not 160 characters long (line 5); "
        "2 lines have nan or inf in a numeric field (lines 2, 4)"
    )
    path.write_text(line + "\n" + quanta_nan + "\n")
    assert check_par(path).ok and check_par(path).describe() == "2 lines, all correct"


def test_check_par_empty_file(tmp_path):
    path = tmp_path / "empty.par"
    path.write_text("")
    check = check_par(path)
    assert not check.ok and check.nu_min is None and check.nu_max is None
    assert check.wl_min is None and check.wl_max is None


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
