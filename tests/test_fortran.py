"""Python writers and the Fortran reader must agree."""

import subprocess

import pytest

from astrolinedata.formats import format_par_line, write_pf
from astrolinedata.fortran import module_source, write_fortran_module
from astrolinedata.metadata import write_kv

DRIVER = """
program test_reader
  use astrolinedata_reader
  implicit none
  type(ald_species) :: sp
  integer :: ierr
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
  print '(A,A)', 'iso=', trim(sp%isotopologue)
end program test_reader
"""


def test_module_is_packaged(tmp_path):
    assert "module astrolinedata_reader" in module_source()
    assert write_fortran_module(tmp_path).name == "astrolinedata_reader.f90"


@pytest.mark.fortran
def test_fortran_reader_matches_python(tmp_path):
    base = {"molec_id": 99, "sw": 1.234e-25, "a": 0.5, "gamma_self": 0.07, "elower": 100.0,
            "gp": 3.0, "gpp": 1.0}
    lines = [
        # missing broadening (blank fields)
        format_par_line({**base, "local_iso_id": 11, "nu": 1000.5}),
        # all broadening present; delta_air is a real zero
        format_par_line({**base, "local_iso_id": 1, "nu": 2143.271, "gamma_air": 0.0546,
                         "n_air": 0.75, "delta_air": 0.0}),
    ]
    (tmp_path / "species.par").write_text("\n".join(lines) + "\n")
    write_pf(tmp_path / "species.pf", [5.0, 10.0, 15.0], [2.0, 4.0, 8.0])
    write_kv(tmp_path / "species.kv", {
        "database": "exomol", "dataset": "TEST", "molecule": "CO", "isotopologue": "12C-16O",
        "mass": 27.994915, "abundance": None, "g_i": None, "abundance_scaled": True, "n_lines": 2,
        "partition_function": {"tmin": 5.0, "tmax": 15.0},
    })
    write_fortran_module(tmp_path)
    (tmp_path / "driver.f90").write_text(DRIVER)

    subprocess.run(
        ["gfortran", "-std=f2008", "-Wall", "-Werror", "-o", "driver",
         "astrolinedata_reader.f90", "driver.f90"],
        cwd=tmp_path, check=True, capture_output=True, text=True,
    )
    run = subprocess.run(["./driver"], cwd=tmp_path, check=True, capture_output=True, text=True)
    out = dict(line.split("=", 1) for line in run.stdout.split("\n") if "=" in line)
    out = {k.strip(): v.strip() for k, v in out.items()}

    assert out["n"] == "2"
    assert out["iso1"] == "11"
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
    assert out["iso"] == "12C-16O"
