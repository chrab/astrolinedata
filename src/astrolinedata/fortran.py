"""Access to the bundled Fortran reader modules.

The package ships two Fortran 2008 source files:

* ``astrolinedata_reader.f90``: derived types, ``.par``/``.pf``/``.kv`` reader
  (no dependencies)
* ``astrolinedata_reader_fits.f90``: FITS reader; needs the first module and CFITSIO

:func:`write_fortran_module` copies them into a source tree (command line:
``astrolinedata fortran DIR``).
"""

from __future__ import annotations

import os
from importlib.resources import files
from pathlib import Path

#: File name of the text-format reader module (also defines the derived types).
MODULE_FILE = "astrolinedata_reader.f90"
#: File name of the FITS reader module (needs :data:`MODULE_FILE` and CFITSIO).
FITS_MODULE_FILE = "astrolinedata_reader_fits.f90"


def module_source(name: str = MODULE_FILE) -> str:
    """Return the source code of one of the bundled Fortran reader modules.

    Parameters
    ----------
    name : str, optional
        File name of the module, :data:`MODULE_FILE` (default) or
        :data:`FITS_MODULE_FILE`.

    Returns
    -------
    str
        The Fortran source code.

    Raises
    ------
    FileNotFoundError
        If no bundled module has this name.
    """
    return files("astrolinedata").joinpath("fortran", name).read_text(encoding="utf-8")


def write_fortran_module(directory: str | os.PathLike, *, fits: bool = True) -> list[Path]:
    """Copy the Fortran reader modules into a directory, e.g. a ProDiMo source tree.

    The directory is created if necessary; existing files with the same names are
    overwritten.

    Parameters
    ----------
    directory : str or os.PathLike
        Target directory.
    fits : bool, optional
        Also copy the FITS reader (:data:`~astrolinedata.fortran.FITS_MODULE_FILE`).
        Use False for codes without CFITSIO. Default: True.

    Returns
    -------
    list of pathlib.Path
        The written files.
    """
    names = [MODULE_FILE] + ([FITS_MODULE_FILE] if fits else [])
    out = []
    for name in names:
        target = Path(directory) / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(module_source(name), encoding="utf-8")
        out.append(target)
    return out
