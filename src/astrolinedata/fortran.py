"""Access to the bundled Fortran reader modules.

* ``astrolinedata_reader.f90``: derived types, .par/.pf/.kv reader (no dependencies)
* ``astrolinedata_reader_fits.f90``: FITS reader; needs the first module and CFITSIO
"""

from __future__ import annotations

import os
from importlib.resources import files
from pathlib import Path

MODULE_FILE = "astrolinedata_reader.f90"
FITS_MODULE_FILE = "astrolinedata_reader_fits.f90"


def module_source(name: str = MODULE_FILE) -> str:
    """Source code of one of the Fortran reader modules."""
    return files("astrolinedata").joinpath("fortran", name).read_text(encoding="utf-8")


def write_fortran_module(directory: str | os.PathLike, *, fits: bool = True) -> list[Path]:
    """Copy the Fortran reader modules into ``directory`` (e.g. a ProDiMo source tree).

    ``fits=False`` copies only the text-format reader (for codes without CFITSIO).
    Returns the written files.
    """
    names = [MODULE_FILE] + ([FITS_MODULE_FILE] if fits else [])
    out = []
    for name in names:
        target = Path(directory) / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(module_source(name), encoding="utf-8")
        out.append(target)
    return out
