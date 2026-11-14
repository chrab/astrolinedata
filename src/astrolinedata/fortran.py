"""Access to the bundled Fortran reader module."""

from __future__ import annotations

import os
from importlib.resources import files
from pathlib import Path

MODULE_FILE = "astrolinedata_reader.f90"


def module_source() -> str:
    """Source code of the Fortran reader module."""
    return files("astrolinedata").joinpath("fortran", MODULE_FILE).read_text(encoding="utf-8")


def write_fortran_module(directory: str | os.PathLike) -> Path:
    """Copy the Fortran reader module into ``directory`` (e.g. a ProDiMo source tree)."""
    target = Path(directory) / MODULE_FILE
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(module_source(), encoding="utf-8")
    return target
