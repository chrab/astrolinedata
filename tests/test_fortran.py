"""Python writers and the Fortran reader must agree."""

import subprocess

import pytest

from astrolinedata.formats import format_par_line, write_pf
from astrolinedata.formats.par import wavelength_range
from astrolinedata.fortran import FITS_MODULE_FILE, MODULE_FILE, module_source, write_fortran_module
from astrolinedata.metadata import write_kv

DRIVER = """
program test_reader
  use astrolinedata_reader
  implicit none
  type(ald_species) :: sp
  integer :: ierr, i
  character(len=256) :: msg
  logical :: ok
  real(ald_dp) :: q
  call ald_read_species('species', sp, ierr, msg)
  if (ierr /= 0) then
    print '(A)', 'ERROR '//trim(msg)
    stop 1
  end if
  print '(A,I0)', 'n=', sp%lines%n
  print '(A,I0)', 'iso1=', sp%lines%iso_id(1)
  print '(A,ES17.9)', 'nu2=', sp%lines%nu(2)
  print '(A,ES17.9)', 'S1=', sp%lines%S(1)
  print '(A,4L1)', 'has1=', sp%lines%has_gamma_air(1), sp%lines%has_gamma_self(1), &
                           sp%lines%has_n_air(1), sp%lines%has_delta_air(1)
  print '(A,4L1)', 'has2=', sp%lines%has_gamma_air(2), sp%lines%has_gamma_self(2), &
                           sp%lines%has_n_air(2), sp%lines%has_delta_air(2)
  print '(A,ES17.9)', 'gair2=', sp%lines%gamma_air(2)
  print '(A,ES17.9)', 'delta2=', sp%lines%delta_air(2)
  print '(A,ES17.9)', 'gup1=', sp%lines%gup(1)
  q = ald_pf_interp(sp%pf, 7.5_ald_dp, ok)
  print '(A,ES17.9,1X,L1)', 'q=', q, ok
  q = ald_pf_interp(sp%pf, 100.0_ald_dp, ok)
  print '(A,ES17.9,1X,L1)', 'qout=', q, ok
  print '(A,ES17.9)', 'mass=', sp%mass
  print '(A,ES17.9)', 'abundance=', sp%abundance
  print '(A,L1)', 'scaled=', sp%abundance_scaled
  print '(A,ES17.9)', 'wlmin=', sp%wl_min
  print '(A,ES17.9)', 'wlmax=', sp%wl_max
  print '(A,A)', 'iso=', trim(sp%isotopologue)
  do i = 1, sp%lines%n
    print '(A,I0,3A)', 'gu', i, '=[', sp%lines%global_upper_quanta(i), ']'
    print '(A,I0,3A)', 'gl', i, '=[', sp%lines%global_lower_quanta(i), ']'
    print '(A,I0,3A)', 'lu', i, '=[', sp%lines%local_upper_quanta(i), ']'
    print '(A,I0,3A)', 'll', i, '=[', sp%lines%local_lower_quanta(i), ']'
    print '(A,I0,A,6(1X,I0))', 'ierr', i, '=', sp%lines%ierr(:, i)
    print '(A,I0,A,6(1X,I0))', 'iref', i, '=', sp%lines%iref(:, i)
    print '(A,I0,3A)', 'flag', i, '=[', sp%lines%line_mixing_flag(i), ']'
  end do
end program test_reader
"""


def test_module_is_packaged(tmp_path):
    assert "module astrolinedata_reader" in module_source()
    assert "module astrolinedata_reader_fits" in module_source(FITS_MODULE_FILE)
    assert [p.name for p in write_fortran_module(tmp_path)] == [MODULE_FILE, FITS_MODULE_FILE]
    assert [p.name for p in write_fortran_module(tmp_path / "nofits", fits=False)] == [MODULE_FILE]


META = {
    "database": "exomol", "dataset": "TEST", "molecule": "CO", "isotopologue": "12C-16O",
    "mass": 27.994915, "abundance": None, "g_i": None, "abundance_scaled": True, "n_lines": 2,
    # wavelength range of the two lines of _write_species (nu = 1000.5, 2143.271)
    "wl_min": wavelength_range(1000.5, 2143.271)[0], "wl_max": wavelength_range(1000.5, 2143.271)[1],
    "partition_function": {"tmin": 5.0, "tmax": 15.0},
}


def _write_species(directory):
    """Two .par lines (iso 11 with blank broadening; iso 1 with a real zero delta_air).

    Quanta with leading/trailing/inner blanks, a shared global upper string,
    full / partly blank / blank ierr and iref codes, blank and set line-mixing flag.
    """
    base = {"molec_id": 99, "sw": 1.234e-25, "a": 0.5, "gamma_self": 0.07, "elower": 100.0,
            "gp": 3.0, "gpp": 1.0, "global_upper_quanta": "1"}
    lines = [
        format_par_line({**base, "local_iso_id": 11, "nu": 1000.5, "global_lower_quanta": "0",
                         "local_upper_quanta": "R  3e     ", "ierr": "465555",
                         "iref": "10 8 5 5 1 8"}),
        format_par_line({**base, "local_iso_id": 1, "nu": 2143.271, "gamma_air": 0.0546,
                         "n_air": 0.75, "delta_air": 0.0, "local_lower_quanta": "P 12",
                         "ierr": "4 5   ", "line_mixing_flag": "W"}),
    ]
    (directory / "species.par").write_text("\n".join(lines) + "\n")
    write_pf(directory / "species.pf", [5.0, 10.0, 15.0], [2.0, 4.0, 8.0])
    write_kv(directory / "species.kv", META)


def _run(directory, sources, libs=()):
    subprocess.run(
        ["gfortran", "-std=f2008", "-Wall", "-Werror", "-o", "driver", *sources, *libs],
        cwd=directory, check=True, capture_output=True, text=True,
    )
    run = subprocess.run(["./driver"], cwd=directory, check=True, capture_output=True, text=True)
    out = dict(line.split("=", 1) for line in run.stdout.split("\n") if "=" in line)
    return {k.strip(): v.strip() for k, v in out.items()}


def _check_output(out):
    assert out["n"] == "2"
    assert float(out["nu2"]) == pytest.approx(2143.271)
    assert float(out["S1"]) == pytest.approx(1.234e-25)
    assert out["has1"] == "FTFF"  # only gamma_self given
    assert out["has2"] == "TTTT"
    assert float(out["gair2"]) == pytest.approx(0.0546)
    assert float(out["delta2"]) == 0.0
    assert float(out["gup1"]) == 3.0
    q, ok = out["q"].split()
    assert float(q) == pytest.approx(3.0) and ok == "T"
    q, ok = out["qout"].split()
    assert float(q) == pytest.approx(8.0) and ok == "F"
    assert float(out["mass"]) == pytest.approx(27.994915)
    assert float(out["abundance"]) == -1.0
    assert out["scaled"] == "T"
    assert float(out["wlmin"]) == pytest.approx(1e4 / 2143.271)
    assert float(out["wlmax"]) == pytest.approx(1e4 / 1000.5)
    assert out["iso"] == "12C-16O"
    # quanta: the raw 15-character .par fields, blanks included
    assert out["gu1"] == out["gu2"] == "[" + "1".rjust(15) + "]"
    assert out["gl1"] == "[" + "0".rjust(15) + "]"
    assert out["gl2"] == out["ll1"] == out["lu2"] == "[" + " " * 15 + "]"
    assert out["lu1"] == "[     R  3e     ]"
    assert out["ll2"] == "[" + "P 12".rjust(15) + "]"
    assert out["ierr1"] == "4 6 5 5 5 5"
    assert out["iref1"] == "10 8 5 5 1 8"
    assert out["ierr2"] == "4 -1 5 -1 -1 -1"
    assert out["iref2"] == " ".join(["-1"] * 6)
    assert out["flag1"] == "[ ]"
    assert out["flag2"] == "[W]"


@pytest.mark.fortran
def test_fortran_reader_matches_python(tmp_path):
    _write_species(tmp_path)
    write_fortran_module(tmp_path, fits=False)
    (tmp_path / "driver.f90").write_text(DRIVER)
    out = _run(tmp_path, [MODULE_FILE, "driver.f90"])
    _check_output(out)
    assert out["iso1"] == "11"


@pytest.mark.fortran
def test_fortran_reader_blank_iso_code(tmp_path):
    """A blank isotopologue code is read as 1, as by the Python reader."""
    from astrolinedata.formats import read_par

    _write_species(tmp_path)
    par = tmp_path / "species.par"
    par.write_text(par.read_text().replace("99A", "99 "))
    assert read_par(par)["local_iso_id"][0] == 1
    write_fortran_module(tmp_path, fits=False)
    (tmp_path / "driver.f90").write_text(DRIVER)
    assert _run(tmp_path, [MODULE_FILE, "driver.f90"])["iso1"] == "1"


@pytest.mark.fortran
def test_fortran_fits_reader_matches_python(tmp_path, cfitsio_libdir):
    pytest.importorskip("astropy")
    from astrolinedata.formats.fits import write_fits

    # the FITS file holds one isotopologue: use the same id on both lines
    _write_species(tmp_path)
    par = tmp_path / "species.par"
    par.write_text(par.read_text().replace("99A", "991"))
    write_fits(tmp_path / "species.fits", par, [5.0, 10.0, 15.0], [2.0, 4.0, 8.0], META)
    write_fortran_module(tmp_path)
    driver = DRIVER.replace("use astrolinedata_reader\n", "use astrolinedata_reader\n  use astrolinedata_reader_fits\n")
    driver = driver.replace("call ald_read_species('species', sp, ierr, msg)",
                            "call ald_read_fits('species.fits', sp, ierr, msg)")
    (tmp_path / "driver.f90").write_text(driver)
    libdir = str(cfitsio_libdir)
    out = _run(tmp_path, [MODULE_FILE, FITS_MODULE_FILE, "driver.f90"],
               [f"-L{libdir}", "-lcfitsio", f"-Wl,-rpath,{libdir}"])
    _check_output(out)
    assert out["iso1"] == "1"

    # a file of an older version without WLMIN/WLMAX: -1 (unknown), no error
    from astropy.io import fits

    with fits.open(tmp_path / "species.fits", mode="update") as hdul:
        del hdul[0].header["WLMIN"], hdul[0].header["WLMAX"]
    run = subprocess.run(["./driver"], cwd=tmp_path, check=True, capture_output=True, text=True)
    out = dict(line.split("=", 1) for line in run.stdout.split("\n") if "=" in line)
    assert float(out["wlmin"]) == float(out["wlmax"]) == -1.0
    assert out["n"].strip() == "2"


RED_DRIVER = """
program test_red
  use astrolinedata_reader
  use astrolinedata_reader_fits
  implicit none
  type(ald_red_species) :: sp
  type(ald_species) :: full
  integer :: ierr, i
  character(len=256) :: msg
  call ald_read_fits_red(FILENAME, sp, ierr, msg)
  if (ierr /= 0) then
    print '(A)', 'ERROR '//trim(msg)
    stop 1
  end if
  print '(A,I0)', 'n=', sp%lines%n
  print '(A,I0,1X,I0)', 'ids=', sp%mol_id, sp%iso_id
  print '(A,ES17.9)', 'nu2=', sp%lines%nu(2)
  print '(A,ES17.9)', 'a1=', sp%lines%A(1)
  print '(A,ES17.9)', 'elower1=', sp%lines%elower(1)
  print '(A,2ES17.9)', 'g1=', sp%lines%gup(1), sp%lines%glow(1)
  print '(A,I0,1X,I0)', 'tables=', size(sp%lines%qn_global), size(sp%lines%qn_local)
  do i = 1, sp%lines%n
    print '(A,I0,3A)', 'gu', i, '=[', ald_red_global_upper(sp%lines, i), ']'
    print '(A,I0,3A)', 'gl', i, '=[', ald_red_global_lower(sp%lines, i), ']'
    print '(A,I0,3A)', 'lu', i, '=[', ald_red_local_upper(sp%lines, i), ']'
    print '(A,I0,3A)', 'll', i, '=[', ald_red_local_lower(sp%lines, i), ']'
  end do
  print '(A,I0)', 'npf=', sp%pf%n
  print '(A,A)', 'iso=', trim(sp%isotopologue)
  call ald_read_fits(FILENAME, full, ierr, msg)
  print '(A,I0)', 'full_ierr=', ierr
end program test_red
"""


@pytest.mark.fortran
@pytest.mark.parametrize("name", ["species.red.fits", "species.fits"])
def test_fortran_reduced_fits_reader(tmp_path, cfitsio_libdir, name):
    """ald_read_fits_red reads .red.fits and the reduced columns of a full .fits file."""
    pytest.importorskip("astropy")
    from astrolinedata.formats.fits import write_fits

    _write_species(tmp_path)
    par = tmp_path / "species.par"
    par.write_text(par.read_text().replace("99A", "991"))
    write_fits(tmp_path / name, par, [5.0, 10.0, 15.0], [2.0, 4.0, 8.0], META, reduced=name.endswith(".red.fits"))
    write_fortran_module(tmp_path)
    (tmp_path / "driver.f90").write_text(RED_DRIVER.replace("FILENAME", f"'{name}'"))
    libdir = str(cfitsio_libdir)
    out = _run(tmp_path, [MODULE_FILE, FITS_MODULE_FILE, "driver.f90"],
               [f"-L{libdir}", "-lcfitsio", f"-Wl,-rpath,{libdir}"])
    assert out["n"] == "2" and out["ids"] == "99 1"
    assert float(out["nu2"]) == pytest.approx(2143.271)
    assert float(out["a1"]) == 0.5 and float(out["elower1"]) == 100.0
    assert [float(v) for v in out["g1"].split()] == [3.0, 1.0]
    assert out["tables"] == "3 3"  # global: "1", "0", blank; local: three distinct strings
    assert out["gu1"] == out["gu2"] == "[" + "1".rjust(15) + "]"
    assert out["gl1"] == "[" + "0".rjust(15) + "]" and out["gl2"] == "[" + " " * 15 + "]"
    assert out["lu1"] == "[     R  3e     ]" and out["ll2"] == "[" + "P 12".rjust(15) + "]"
    assert out["npf"] == "3" and out["iso"] == "12C-16O"
    assert out["full_ierr"] == ("4" if name.endswith(".red.fits") else "0")  # ald_read_fits refuses .red.fits


HELPER_DRIVER = """
program test_helpers
  use astrolinedata_reader
  implicit none
  type(ald_species) :: sp
  type(ald_linelist) :: sel
  type(ald_line) :: line
  type(ald_line), allocatable :: all_lines(:)
  integer :: ierr, i
  character(len=256) :: msg
  call ald_read_species('species', sp, ierr, msg)
  if (ierr /= 0) stop 1

  line = ald_get_line(sp%lines, 2)
  print '(A,ES17.9)', 'line2_nu=', line%nu
  print '(3A)', 'line2_ll=[', line%local_lower_quanta, ']'
  print '(A,4L1,1X,A)', 'line2_has=', line%has_gamma_air, line%has_gamma_self, line%has_n_air, &
                                      line%has_delta_air, line%line_mixing_flag
  line = ald_get_line(sp%lines, 1)
  print '(A,6(1X,I0))', 'line1_ierr=', line%ierr
  all_lines = ald_get_line(sp%lines, [(i, i = 1, sp%lines%n)])
  print '(A,I0,1X,L1)', 'all=', size(all_lines), all(all_lines%nu == sp%lines%nu)

  sel = ald_select_lines(sp%lines, sp%lines%nu > 2000.0_ald_dp)
  print '(A,I0,1X,ES17.9,1X,I0)', 'mask=', sel%n, sel%nu(1), sel%iso_id(1)
  print '(3A)', 'mask_ll=[', sel%local_lower_quanta(1), ']'
  sel = ald_select_lines(sp%lines, ald_sort_index(-sp%lines%nu))
  print '(A,2ES17.9,1X,A)', 'sorted=', sel%nu, sel%line_mixing_flag(1)
  print '(A,6(1X,I0))', 'sorted_ierr2=', sel%ierr(:, 2)
  sel = ald_select_lines(sp%lines, sp%lines%nu < 0.0_ald_dp)
  print '(A,I0)', 'none=', sel%n

  print '(A,6(1X,I0))', 'sort=', ald_sort_index([3.0_ald_dp, 1.0_ald_dp, 2.0_ald_dp, 1.0_ald_dp, &
                                                 5.0_ald_dp, 0.0_ald_dp])
  print '(A,I0)', 'sort_empty=', size(ald_sort_index([real(ald_dp) ::]))
end program test_helpers
"""


@pytest.mark.fortran
def test_fortran_line_helpers(tmp_path):
    """ald_get_line, ald_select_lines (mask and index) and ald_sort_index."""
    _write_species(tmp_path)
    write_fortran_module(tmp_path, fits=False)
    (tmp_path / "driver.f90").write_text(HELPER_DRIVER)
    out = _run(tmp_path, [MODULE_FILE, "driver.f90"])
    assert float(out["line2_nu"]) == pytest.approx(2143.271)
    assert out["line2_ll"] == "[" + "P 12".rjust(15) + "]"
    assert out["line2_has"] == "TTTT W"
    assert out["line1_ierr"] == "4 6 5 5 5 5"
    assert out["all"] == "2 T"
    n, nu, iso = out["mask"].split()
    assert (n, iso) == ("1", "1") and float(nu) == pytest.approx(2143.271)
    assert out["mask_ll"] == out["line2_ll"]
    nu1, nu2, flag = out["sorted"].split()
    assert float(nu1) == pytest.approx(2143.271) and float(nu2) == pytest.approx(1000.5)
    assert flag == "W"  # the flag moved with its line
    assert out["sorted_ierr2"] == "4 6 5 5 5 5"
    assert out["none"] == "0"
    assert out["sort"] == "6 2 4 3 1 5"  # stable: the two 1.0 keep their order
    assert out["sort_empty"] == "0"
