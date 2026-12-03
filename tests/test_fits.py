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



# ------------------------------------------------------------------- to_fits (existing .par files)
def _par_set(tmp_path, data_dir, name="28Si-16O__TEST"):
    """A downloaded line list in the default format: .par, .pf, .kv and .json."""
    import json
    import shutil

    from astrolinedata.metadata import write_kv

    directory = tmp_path / "out" / "exomol" / "SiO"
    directory.mkdir(parents=True)
    shutil.copy(data_dir / "exomol_sio_sample.par", directory / f"{name}.par")
    (directory / f"{name}.pf").write_text("3\n  10.0  10.5\n 100.0  95.25\n1000.0 951.0\n")
    meta = _meta(output_format="par", n_lines=len(read_par(data_dir / "exomol_sio_sample.par")["nu"]),
                 files={"par": f"{name}.par", "pf": f"{name}.pf", "json": f"{name}.json", "kv": f"{name}.kv",
                        "def": "28Si-16O__TEST.def.json"})
    (directory / f"{name}.json").write_text(json.dumps(meta))
    write_kv(directory / f"{name}.kv", meta)
    return directory / name


def test_to_fits_keeps_par(tmp_path, data_dir):
    import json

    import astrolinedata as ald

    stem = _par_set(tmp_path, data_dir)
    out = ald.to_fits(stem.with_suffix(".par"))
    assert out == stem.with_name(stem.name + ".fits") and out.is_file()
    data = read_fits(out)
    assert_same_values(read_par(stem.with_suffix(".par")), data.lines)
    assert list(data.T) == [10.0, 100.0, 1000.0] and list(data.Q) == [10.5, 95.25, 951.0]
    assert data.metadata["output_format"] == "both"  # the METADATA HDU has the updated .json
    meta = json.loads(stem.with_suffix(".json").read_text())
    assert meta["output_format"] == "both" and meta["fits_format_version"] == 1
    assert meta["files"] == {"def": "28Si-16O__TEST.def.json", "par": f"{stem.name}.par", "pf": f"{stem.name}.pf",
                             "kv": f"{stem.name}.kv", "fits": f"{stem.name}.fits", "json": f"{stem.name}.json"}
    assert all(stem.with_suffix(ext).is_file() for ext in (".par", ".pf", ".kv"))


def test_to_fits_remove_par_and_cli(tmp_path, data_dir, capsys):
    import json

    from astrolinedata.cli import main

    stem = _par_set(tmp_path, data_dir)
    assert main(["to-fits", str(stem), "--remove-par"]) == 0  # name without extension
    assert capsys.readouterr().out.strip() == str(stem.with_name(stem.name + ".fits"))
    assert not any(stem.with_suffix(ext).exists() for ext in (".par", ".pf", ".kv"))
    meta = json.loads(stem.with_suffix(".json").read_text())
    assert meta["output_format"] == "fits" and set(meta["files"]) == {"def", "fits", "json"}
    assert read_fits(stem.with_name(stem.name + ".fits")).header["NLINES"] == meta["n_lines"]
    # the .par is gone now: a clear error
    assert main(["to-fits", str(stem.with_suffix(".json"))]) == 1
    err = capsys.readouterr().err
    assert "missing" in err and "28Si-16O__TEST.par" in err


def test_to_fits_errors(tmp_path):
    import json

    import astrolinedata as ald

    with pytest.raises(FileNotFoundError, match="missing in"):
        ald.to_fits(tmp_path / "nothing.par")
    (tmp_path / "x.json").write_text(json.dumps({"kind": "nlte"}))
    with pytest.raises(ValueError, match="no FITS format"):
        ald.to_fits(tmp_path / "x.json")


# ------------------------------------------------------------------- check_fits / from_fits
def test_check_fits(data_dir, tmp_path):
    from astrolinedata.formats.fits import check_fits

    hitran = data_dir / "hitran_h2o_iso2_sample.par"
    write_fits(tmp_path / "h.fits", hitran, [5.0, 10.0], [1.5, 2.5], _meta())
    (tmp_path / "h.pf").write_text("2\n     5.0    1.500000e+00\n    10.0    2.500000e+00\n")
    result = check_fits(tmp_path / "h.fits", hitran, tmp_path / "h.pf")
    assert result.ok and result.par_identical and result.pf_same
    assert result.summary().startswith("identical:")
    # PyExoCross formatting is not the HITRAN layout: same values, other text
    exomol = data_dir / "exomol_sio_sample.par"
    write_fits(tmp_path / "e.fits", exomol, [5.0], [1.0], _meta())
    result = check_fits(tmp_path / "e.fits", exomol)
    assert result.ok and result.pf_same is None and not result.par_identical
    assert result.n_lines_reformatted == 5 and result.summary().startswith("same values:")
    # a changed value and a changed Q(T) are found
    lines = hitran.read_text().splitlines(keepends=True)
    changed = tmp_path / "changed.par"
    changed.write_text("".join([lines[0][:25] + "9.999E-01" + lines[0][34:]] + lines[1:]))
    (tmp_path / "other.pf").write_text("2\n     5.0    1.500000e+00\n    10.0    2.600000e+00\n")
    result = check_fits(tmp_path / "h.fits", changed, tmp_path / "other.pf")
    assert not result.ok and result.differing_columns == {"a": 1} and result.pf_same is False
    assert result.summary() == "DIFFERENT: different values: a (1 lines); Q(T) differs"


def test_from_fits_roundtrip(tmp_path, data_dir):
    import json
    import shutil

    import astrolinedata as ald

    stem = _par_set(tmp_path, data_dir)
    original = tmp_path / "original"
    original.mkdir()
    for ext in (".par", ".pf"):
        shutil.copy(stem.with_suffix(ext), original / stem.with_suffix(ext).name)
    fits_path = ald.to_fits(stem.with_suffix(".par"), remove_par=True)  # checks before deleting
    par = ald.from_fits(fits_path)
    assert par == stem.with_suffix(".par") and stem.with_suffix(".pf").is_file() and stem.with_suffix(".kv").is_file()
    meta = json.loads(stem.with_suffix(".json").read_text())
    assert meta["output_format"] == "both" and set(meta["files"]) == {"def", "par", "pf", "kv", "fits", "json"}
    result = ald.check_fits(fits_path, original / par.name, original / stem.with_suffix(".pf").name)
    assert result.ok and result.pf_same
    with pytest.raises(FileExistsError, match="exist"):
        ald.from_fits(fits_path)
    # into another directory: a line list of output format par
    back = ald.from_fits(fits_path, outdir=tmp_path / "back")
    meta = json.loads(back.with_suffix(".json").read_text())
    assert meta["output_format"] == "par" and "fits" not in meta["files"] and "fits_format_version" not in meta
    assert back.read_bytes() == par.read_bytes()


def test_to_fits_check_failure_keeps_par(tmp_path, data_dir, monkeypatch):
    import json

    import astrolinedata as ald
    from astrolinedata.formats import fits as fits_mod

    stem = _par_set(tmp_path, data_dir)
    monkeypatch.setattr(fits_mod, "check_fits", lambda *a: fits_mod.FitsCheck(1, 1, False, False, 0, {"a": 1}, True))
    with pytest.raises(ValueError, match="DIFFERENT.*the .par files are kept"):
        ald.to_fits(stem.with_suffix(".par"), remove_par=True)
    assert stem.with_suffix(".par").is_file() and stem.with_suffix(".pf").is_file()
    assert json.loads(stem.with_suffix(".json").read_text())["output_format"] == "par"  # .json unchanged


def test_cli_check_fits_and_from_fits(tmp_path, data_dir, capsys):
    from astrolinedata.cli import main

    stem = _par_set(tmp_path, data_dir)
    assert main(["to-fits", "--check", str(stem.with_suffix(".par"))]) == 0
    assert "28Si-16O__TEST.fits: " in capsys.readouterr().out
    fits_path = stem.with_name(stem.name + ".fits")
    assert main(["check-fits", str(fits_path)]) == 0
    assert capsys.readouterr().out.strip().endswith("Q(T) equal")
    stem.with_suffix(".pf").write_text("1\n    10.0    9.900000e+01\n")
    assert main(["check-fits", str(fits_path)]) == 1
    assert "Q(T) differs" in capsys.readouterr().out
    assert main(["from-fits", str(fits_path)]) == 1  # files exist
    assert "--overwrite" in capsys.readouterr().err
    assert main(["from-fits", str(fits_path), "--overwrite"]) == 0
    assert main(["check-fits", str(fits_path)]) == 0


# ------------------------------------------------------------------- reduced layout (.red.fits)
def test_reduced_layout(data_dir, tmp_path):
    from astrolinedata.formats.fits import REDUCED_COLUMN_NAMES, check_fits

    par = data_dir / "hitran_h2o_iso2_sample.par"
    write_fits(tmp_path / "x.fits", par, [5.0], [1.0], _meta())
    write_fits(tmp_path / "x.red.fits", par, [5.0], [1.0], _meta(), reduced=True)
    with astropy_fits.open(tmp_path / "x.red.fits", checksum=True) as hdul:
        hdul.verify("exception")
        assert [h.name for h in hdul] == ["PRIMARY", "LINES", "QN_GLOBAL", "QN_LOCAL", "PARTFUNC", "METADATA"]
        assert [c.name for c in hdul["LINES"].columns] == list(REDUCED_COLUMN_NAMES)
        assert hdul["LINES"].header["NAXIS1"] == 48 and hdul[0].header["ALDLAYOU"] == "reduced"
    full, red = read_fits(tmp_path / "x.fits"), read_fits(tmp_path / "x.red.fits")
    assert (full.layout, red.layout) == ("full", "reduced")
    assert list(red.lines) == ["molec_id", "local_iso_id", *REDUCED_COLUMN_NAMES]
    for name in red.lines:  # the same values as in the full file
        assert list(red.lines[name]) == list(full.lines[name]), name
    assert red.header["NLINES"] == full.header["NLINES"] and list(red.T) == list(full.T)
    assert (tmp_path / "x.red.fits").stat().st_size <= (tmp_path / "x.fits").stat().st_size
    with pytest.raises(ValueError, match="reduced FITS file"):
        fits_to_par(tmp_path / "x.red.fits", tmp_path / "back.par")
    result = check_fits(tmp_path / "x.red.fits", par)
    assert result.ok and result.reduced and result.summary().startswith("same values:")
    # a changed value is found
    lines = par.read_text().splitlines(keepends=True)
    changed = tmp_path / "changed.par"
    changed.write_text("".join([lines[0][:25] + "9.999E-01" + lines[0][34:]] + lines[1:]))
    assert check_fits(tmp_path / "x.red.fits", changed).differing_columns == {"a": 1}


def test_files_without_layout_keyword_are_full(data_dir, tmp_path):
    write_fits(tmp_path / "x.fits", data_dir / "hitran_h2o_iso2_sample.par", [5.0], [1.0], _meta())
    with astropy_fits.open(tmp_path / "x.fits", mode="update") as hdul:
        del hdul[0].header["ALDLAYOU"]
    assert read_fits(tmp_path / "x.fits", checksum=False).layout == "full"


def test_format_name():
    from astrolinedata.backends.base import format_name

    assert format_name(["par", "pf", "kv"]) == "par"
    assert format_name(["par", "pf", "kv", "fits"]) == "both"
    assert format_name(["red.fits"]) == "fits-reduced"
    assert format_name(["par", "pf", "kv", "red.fits"]) == "par+fits-reduced"
    assert format_name(["par", "pf", "kv", "fits", "red.fits"]) == "both+fits-reduced"
    assert format_name(["fits", "red.fits"]) == "fits+fits-reduced"


def test_to_fits_reduced(tmp_path, data_dir):
    import json

    import astrolinedata as ald

    stem = _par_set(tmp_path, data_dir)
    red = ald.to_fits(stem.with_suffix(".par"), reduced=True, check=True)
    assert red.name == "28Si-16O__TEST.red.fits"
    meta = json.loads(stem.with_suffix(".json").read_text())
    assert meta["output_format"] == "par+fits-reduced" and meta["files"]["red.fits"] == red.name
    assert ald.check_fits(red).ok  # the .red.fits path is used as given
    with pytest.raises(ValueError, match="reduced FITS file"):
        ald.from_fits(red)
    ald.to_fits(stem.with_suffix(".par"), reduced=True, remove_par=True)
    meta = json.loads(stem.with_suffix(".json").read_text())
    assert meta["output_format"] == "fits-reduced" and set(meta["files"]) == {"def", "red.fits", "json"}
