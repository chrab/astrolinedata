"""The common FITS format: layout, lossless conversion from .par, checksums."""

import warnings

import numpy as np
import pytest

astropy_fits = pytest.importorskip("astropy.io.fits")

from astrolinedata.backends.hitran import parse_iso_meta  # noqa: E402
from astrolinedata.formats import check_par, format_par_line, read_par  # noqa: E402
from astrolinedata.formats.fits import (  # noqa: E402
    LINE_COLUMNS,
    PF_KEYWORDS,
    PRIMARY_KEYWORDS,
    fits_to_par,
    read_fits,
    write_fits,
)
from astrolinedata.species import hitran_style_formula  # noqa: E402

FLOAT32 = {c.name for c in LINE_COLUMNS if c.dtype == ">f4"}
SAMPLES = ["hitran_h2o_iso2_sample.par", "exomol_sio_sample.par"]


def _meta(**extra):
    meta = {
        "created": "2026-11-14T00:00:00+00:00",
        "astrolinedata_version": "0.1.0",
        "database": "exomol",
        "dataset": "TEST",
        "database_version": "20260101",
        "molecule": "SiO",
        "isotopologue": "28Si-16O",
        "formula_hitran": "28Si16O",
        "mass": 43.97,
        "abundance": None,
        "g_i": None,
        "abundance_scaled": False,
        "partition_function": {"source": "test", "tstep": 5.0, "native_tmin": None, "native_tmax": 3000.0},
        "line_list": {"intensity_reference_temperature": 296.0},
    }
    meta.update(extra)
    return meta


def assert_same_values(par_values: dict, fits_values: dict) -> None:
    """Values from read_par and read_fits agree (float32 columns at float32 precision)."""
    assert par_values.keys() == fits_values.keys()
    for name, ref in par_values.items():
        got = fits_values[name]
        if ref.dtype == object:
            assert list(ref) == list(got), name
        else:
            dtype = np.float32 if name in FLOAT32 else ref.dtype
            assert np.array_equal(ref.astype(dtype), got.astype(dtype), equal_nan=True), name


@pytest.fixture(autouse=True)
def _warnings_are_errors():
    """A failed checksum verification is only a warning in astropy."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


@pytest.mark.parametrize("sample", SAMPLES)
def test_roundtrip_values(data_dir, tmp_path, sample):
    par = data_dir / sample
    fits_path = tmp_path / "x.fits"
    stats = write_fits(fits_path, par, [5.0, 10.0, 15.0], [1.0, 2.0, 4.0], _meta())
    assert stats.n_lines == 5 and stats.nu_sorted

    data = read_fits(fits_path)
    assert_same_values(read_par(par), data.lines)
    assert list(data.T) == [5.0, 10.0, 15.0] and list(data.Q) == [1.0, 2.0, 4.0]
    assert data.metadata == _meta()

    fits_to_par(fits_path, tmp_path / "back.par")
    assert_same_values(read_par(par), read_par(tmp_path / "back.par"))


def test_hitran_text_is_reproduced(data_dir, tmp_path):
    par = data_dir / "hitran_h2o_iso2_sample.par"
    write_fits(tmp_path / "x.fits", par, [5.0], [1.0], _meta())
    fits_to_par(tmp_path / "x.fits", tmp_path / "back.par")
    assert (tmp_path / "back.par").read_bytes() == par.read_bytes()


def test_layout_is_the_same_for_all_sources(data_dir, tmp_path):
    headers, columns = [], []
    for sample in SAMPLES:
        path = tmp_path / f"{sample}.fits"
        write_fits(path, data_dir / sample, [5.0], [1.0], _meta())
        with astropy_fits.open(path, checksum=True) as hdul:
            hdul.verify("exception")
            assert [h.name for h in hdul] == ["PRIMARY", "LINES", "QN_GLOBAL", "QN_LOCAL", "PARTFUNC", "METADATA"]
            headers.append([k for k in hdul[0].header if k not in ("COMMENT", "HISTORY")])
            columns.append([(c.name, c.format, c.unit) for c in hdul["LINES"].columns])
            assert [c.name for c in hdul["PARTFUNC"].columns] == ["T", "Q"]
            for key, _ in PF_KEYWORDS:
                assert key in hdul["PARTFUNC"].header
    assert headers[0] == headers[1]
    assert columns[0] == columns[1]
    assert [name for name, _, _ in columns[0]] == [c.name for c in LINE_COLUMNS]
    for key, _ in PRIMARY_KEYWORDS:
        assert key in headers[0]


def test_primary_keywords(data_dir, tmp_path):
    path = tmp_path / "x.fits"
    write_fits(path, data_dir / "exomol_sio_sample.par", [5.0, 3000.0], [1.0, 2.0], _meta())
    h = read_fits(path).header
    assert h["MOLEC_ID"] == 99 and h["ISO_ID"] == 1  # from the .par lines
    assert h["NLINES"] == 5 and h["NUSORTED"] is True
    assert h["NUMIN"] == pytest.approx(0.145377) and h["NUMAX"] == pytest.approx(0.297874)
    # same values as the .json/.kv get from check_par
    check = check_par(data_dir / "exomol_sio_sample.par")
    assert (h["WLMIN"], h["WLMAX"]) == (check.wl_min, check.wl_max)
    assert h["WLMAX"] == pytest.approx(1e4 / 0.145377)
    assert h["PFTMIN"] == 5.0 and h["PFTMAX"] == 3000.0
    assert h["DATASET"] == "TEST" and h["FORMULA"] == "28Si16O"
    assert h["ABUNDANC"] is None and h["G_I"] is None and h["GLOBALID"] is None  # undefined
    assert h["ABUNSCAL"] is False and h["TREF"] == 296.0
    assert read_fits(path).pf_header["NATTMIN"] is None


def test_chunking_does_not_change_the_file(data_dir, tmp_path):
    par = data_dir / "hitran_h2o_iso2_sample.par"
    write_fits(tmp_path / "a.fits", par, [5.0], [1.0], _meta(), chunk_lines=2)
    write_fits(tmp_path / "b.fits", par, [5.0], [1.0], _meta())
    assert (tmp_path / "a.fits").read_bytes() == (tmp_path / "b.fits").read_bytes()


def test_blank_fields_and_line_endings(tmp_path):
    base = {"molec_id": 5, "local_iso_id": 1, "sw": 1e-20, "a": 1.0, "elower": 0.0, "gp": 3.0, "gpp": 1.0}
    lines = [
        format_par_line({**base, "nu": 1.0}),  # no broadening
        format_par_line({**base, "nu": 0.5, "gamma_air": 0.05, "n_air": 0.7, "delta_air": 0.0}),
    ]
    variants = {
        "lf.par": "\n".join(lines) + "\n",
        "crlf.par": "\r\n".join(lines) + "\r\n",
        "no_final_eol.par": "\n".join(lines),
    }
    for name, text in variants.items():
        (tmp_path / name).write_bytes(text.encode("ascii"))
        stats = write_fits(tmp_path / "x.fits", tmp_path / name, [5.0], [1.0], _meta())
        assert stats.n_lines == 2 and not stats.nu_sorted
        data = read_fits(tmp_path / "x.fits")
        assert np.isnan(data.lines["gamma_air"][0]) and np.isnan(data.lines["delta_air"][0])
        assert data.lines["delta_air"][1] == 0.0  # a real zero stays zero
        assert_same_values(read_par(tmp_path / "lf.par"), data.lines)


def test_bad_input(tmp_path):
    good = format_par_line({"molec_id": 5, "local_iso_id": 1, "nu": 1.0, "sw": 1e-20, "a": 1.0,
                            "elower": 0.0, "gp": 3.0, "gpp": 1.0})
    (tmp_path / "short.par").write_text(good + "\n" + good[:-1] + "\n")
    with pytest.raises(ValueError, match="160 characters"):
        write_fits(tmp_path / "x.fits", tmp_path / "short.par", [5.0], [1.0], _meta())
    assert not (tmp_path / "x.fits").exists() and not (tmp_path / "x.fits.part").exists()

    other = good[:2] + "2" + good[3:]
    (tmp_path / "two.par").write_text(good + "\n" + other + "\n")
    with pytest.raises(ValueError, match="one isotopologue"):
        write_fits(tmp_path / "x.fits", tmp_path / "two.par", [5.0], [1.0], _meta())


def _line(**fields):
    rec = {"molec_id": 5, "local_iso_id": 1, "nu": 1.0, "sw": 1e-20, "a": 1.0, "elower": 0.0,
           "gp": 3.0, "gpp": 1.0}
    rec.update(fields)
    return format_par_line(rec)


def test_quanta_codes(tmp_path):
    lines = [
        _line(nu=1.0, global_upper_quanta="0 1 0", global_lower_quanta="0 0 0",
              local_upper_quanta="5 1 5", local_lower_quanta="4 2 2"),
        _line(nu=2.0, global_upper_quanta="0 0 0", global_lower_quanta="0 0 0",
              local_upper_quanta="4 2 2", local_lower_quanta="5 1 5"),
        _line(nu=3.0, global_upper_quanta="0 1 0", global_lower_quanta="0 1 0",
              local_upper_quanta="", local_lower_quanta="5 1 5"),
    ]
    (tmp_path / "x.par").write_text("\n".join(lines) + "\n")
    write_fits(tmp_path / "x.fits", tmp_path / "x.par", [5.0], [1.0], _meta())
    with astropy_fits.open(tmp_path / "x.fits") as hdul:
        rows = hdul["LINES"].data
        glob = [s.strip() for s in hdul["QN_GLOBAL"].data["quanta"]]
        loc = [s.strip() for s in hdul["QN_LOCAL"].data["quanta"]]
        assert rows.columns["global_upper_quanta"].format == "J"
        # order of first appearance, upper before lower; upper and lower share the codes
        assert glob == ["0 1 0", "0 0 0"]
        assert list(rows["global_upper_quanta"]) == [1, 2, 1]
        assert list(rows["global_lower_quanta"]) == [2, 2, 1]
        assert loc == ["5 1 5", "4 2 2", ""]
        assert list(rows["local_upper_quanta"]) == [1, 2, 3]
        assert list(rows["local_lower_quanta"]) == [2, 1, 1]
    data = read_fits(tmp_path / "x.fits")
    assert list(data.quanta_tables["QN_GLOBAL"]) == ["0 1 0".rjust(15).ljust(15), "0 0 0".rjust(15)]
    assert_same_values(read_par(tmp_path / "x.par"), data.lines)


def test_ierr_iref_vectors(tmp_path):
    lines = [
        _line(nu=1.0, ierr="534253", iref="807294713152"),
        _line(nu=2.0, ierr="900000", iref="10 8 5 5 1 8"),  # HITRAN I2 with leading blanks
        _line(nu=3.0, ierr=" 9    ", iref=""),  # blanks
    ]
    (tmp_path / "x.par").write_text("\n".join(lines) + "\n")
    write_fits(tmp_path / "x.fits", tmp_path / "x.par", [5.0], [1.0], _meta())
    with astropy_fits.open(tmp_path / "x.fits") as hdul:
        rows = hdul["LINES"].data.view(np.ndarray)
        assert hdul["LINES"].columns["ierr"].format == "6B"
        assert rows["ierr"].tolist() == [[5, 3, 4, 2, 5, 3], [9, 0, 0, 0, 0, 0], [255, 9, 255, 255, 255, 255]]
        assert rows["iref"].tolist() == [[80, 72, 94, 71, 31, 52], [10, 8, 5, 5, 1, 8], [255] * 6]
    fits_to_par(tmp_path / "x.fits", tmp_path / "back.par")
    assert (tmp_path / "back.par").read_text() == (tmp_path / "x.par").read_text()


def test_bad_ierr_iref(tmp_path):
    for field, value in (("ierr", "53x253"), ("iref", "8 7294713152")):
        (tmp_path / "x.par").write_text(_line(**{field: value}) + "\n")
        with pytest.raises(ValueError, match=field):
            write_fits(tmp_path / "x.fits", tmp_path / "x.par", [5.0], [1.0], _meta())


def test_checksums(data_dir, tmp_path):
    ours = tmp_path / "ours.fits"
    write_fits(ours, data_dir / "exomol_sio_sample.par", [5.0], [1.0], _meta())
    # DATASUM as astropy computes it (astropy reformats headers, so CHECKSUM differs)
    theirs = tmp_path / "theirs.fits"
    with astropy_fits.open(ours) as hdul:
        hdul.writeto(theirs, checksum=True)
    with astropy_fits.open(ours) as a, astropy_fits.open(theirs) as b:
        assert [h.header["DATASUM"] for h in a] == [h.header["DATASUM"] for h in b]
    # CHECKSUM: astropy verifies it on open (warnings are errors here) ...
    read_fits(ours)
    # ... and notices a changed byte in the LINES data
    raw = bytearray(ours.read_bytes())
    with astropy_fits.open(ours) as hdul:
        raw[hdul["LINES"].fileinfo()["datLoc"]] ^= 0x01
    ours.write_bytes(bytes(raw))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        read_fits(ours)
    assert any("checksum" in str(w.message).lower() for w in caught)


def test_hitran_style_formula(data_dir):
    assert hitran_style_formula("1H2-16O") == "H216O"
    assert hitran_style_formula("12C-1H3-2H") == "12CH3D"
    assert hitran_style_formula("24Mg-1H") == "24MgH"
    assert hitran_style_formula("28Si-16O") == "28Si16O"
    assert hitran_style_formula("14N-16O_p") == "14N16O+"
    # every HITRAN isotopologue, except where HITRAN repeats an atom instead of a count
    isos = parse_iso_meta((data_dir / "hitran_iso_meta.html").read_text())
    differ = {i.formula: hitran_style_formula(i.iso_slug) for i in isos if hitran_style_formula(i.iso_slug) != i.formula}
    assert differ == {
        "16O16O18O": "16O218O", "16O16O17O": "16O217O", "H12C12CD": "H12C2D",
        "H12C16O16OH": "H12C16O2H", "H13C16O16OH": "H13C16O2H",
    }


def test_metadata_hdu_is_ascii(data_dir, tmp_path):
    meta = _meta(references=[{"key": "x", "bibtex": "author = {Müller}"}])
    write_fits(tmp_path / "x.fits", data_dir / "exomol_sio_sample.par", [5.0], [1.0], meta)
    assert read_fits(tmp_path / "x.fits").metadata == meta

