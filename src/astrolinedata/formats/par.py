"""HITRAN 160-character ``.par`` format (HITRAN2004 and later).

Field layout (1-based columns)::

    1-2    M      molecule id                     I2
    3      I      isotopologue id (1-9, 0=10, A=11, B=12, ...)  A1
    4-15   nu     wavenumber [cm-1]               F12.6
    16-25  S      intensity at 296 K              E10.3
    26-35  A      Einstein A [s-1]                E10.3
    36-40  gamma_air                              F5.4
    41-45  gamma_self                             F5.3
    46-55  E''    lower-state energy [cm-1]       F10.4
    56-59  n_air  temperature exponent            F4.2
    60-67  delta_air  pressure shift              F8.6
    68-127 V', V'', Q', Q''  quanta               4 x A15
    128-133 ierr  uncertainty indices             6I1
    134-145 iref  reference indices               6I2
    146    line-mixing flag                       A1
    147-153 g'                                    F7.1
    154-160 g''                                   F7.1

HITRAN and ExoMol data are copied/converted by their own tools; the writer in
this module is for sources without such a tool (and for tests). Missing
broadening parameters are written as blank fields.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np

PAR_LINE_LENGTH = 160

# name, start, end (0-based, end exclusive)
PAR_FIELDS: list[tuple[str, int, int]] = [
    ("molec_id", 0, 2),
    ("local_iso_id", 2, 3),
    ("nu", 3, 15),
    ("sw", 15, 25),
    ("a", 25, 35),
    ("gamma_air", 35, 40),
    ("gamma_self", 40, 45),
    ("elower", 45, 55),
    ("n_air", 55, 59),
    ("delta_air", 59, 67),
    ("global_upper_quanta", 67, 82),
    ("global_lower_quanta", 82, 97),
    ("local_upper_quanta", 97, 112),
    ("local_lower_quanta", 112, 127),
    ("ierr", 127, 133),
    ("iref", 133, 145),
    ("line_mixing_flag", 145, 146),
    ("gp", 146, 153),
    ("gpp", 153, 160),
]
_SLICES = {name: (a, b) for name, a, b in PAR_FIELDS}

#: fields that may be left blank (value None/NaN) when a source does not provide them
BROADENING_FIELDS = ("gamma_air", "gamma_self", "n_air", "delta_air")
NUMERIC_FIELDS = ("nu", "sw", "a", "gamma_air", "gamma_self", "elower", "n_air", "delta_air", "gp", "gpp")
_ISO_CODES = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def iso_code(iso: int) -> str:
    """HITRAN one-character isotopologue code: 1..9, 10 -> '0', 11 -> 'A', ..."""
    if not 1 <= iso <= 35:
        raise ValueError(f"isotopologue id {iso} cannot be written in the .par format")
    return "0" if iso == 10 else _ISO_CODES[iso] if iso < 10 else _ISO_CODES[iso - 1]


def iso_number(code: str) -> int:
    """Inverse of :func:`iso_code`."""
    code = code.strip().upper()
    if code == "0":
        return 10
    if code.isdigit():
        return int(code)
    return _ISO_CODES.index(code) + 1


def _missing(value) -> bool:
    return value is None or (isinstance(value, float) and math.isnan(value))


def _fixed(value: float, width: int, decimals: int, name: str) -> str:
    """Fortran-like Fw.d. Drops the leading zero (0.0920 -> .0920) like HITRAN."""
    s = f"{value:.{decimals}f}"
    if len(s) > width:
        if s.startswith("0."):
            s = s[1:]
        elif s.startswith("-0."):
            s = "-" + s[2:]
    if len(s) > width:
        raise ValueError(f"{name}={value!r} does not fit into F{width}.{decimals}")
    return s.rjust(width)


def _exp(value: float, width: int, decimals: int, name: str) -> str:
    s = f"{value:{width}.{decimals}E}"
    if len(s) > width:
        raise ValueError(f"{name}={value!r} does not fit into E{width}.{decimals}")
    return s


def _text(value, width: int, name: str, right: bool = True) -> str:
    s = "" if value is None else str(value)
    if len(s) > width:
        raise ValueError(f"{name}={s!r} is longer than {width} characters")
    return s.rjust(width) if right else s.ljust(width)


def format_par_line(rec: Mapping) -> str:
    """Format one record (mapping with the PAR_FIELDS names) as a 160-character line.

    Required: molec_id, local_iso_id, nu, sw, a, elower, gp, gpp.
    Optional (blank when missing): broadening fields, quanta, ierr, iref, flag.
    """

    def opt_fixed(name: str, width: int, decimals: int) -> str:
        value = rec.get(name)
        return " " * width if _missing(value) else _fixed(float(value), width, decimals, name)

    line = (
        _text(int(rec["molec_id"]), 2, "molec_id")
        + iso_code(int(rec["local_iso_id"]))
        + _fixed(float(rec["nu"]), 12, 6, "nu")
        + _exp(float(rec["sw"]), 10, 3, "sw")
        + _exp(float(rec["a"]), 10, 3, "a")
        + opt_fixed("gamma_air", 5, 4)
        + opt_fixed("gamma_self", 5, 3)
        + _fixed(float(rec["elower"]), 10, 4, "elower")
        + opt_fixed("n_air", 4, 2)
        + opt_fixed("delta_air", 8, 6)
        + _text(rec.get("global_upper_quanta"), 15, "global_upper_quanta")
        + _text(rec.get("global_lower_quanta"), 15, "global_lower_quanta")
        + _text(rec.get("local_upper_quanta"), 15, "local_upper_quanta")
        + _text(rec.get("local_lower_quanta"), 15, "local_lower_quanta")
        + _text(rec.get("ierr"), 6, "ierr")
        + _text(rec.get("iref"), 12, "iref")
        + _text(rec.get("line_mixing_flag"), 1, "line_mixing_flag")
        + _fixed(float(rec["gp"]), 7, 1, "gp")
        + _fixed(float(rec["gpp"]), 7, 1, "gpp")
    )
    assert len(line) == PAR_LINE_LENGTH, len(line)
    return line


def write_par(path: str | os.PathLike, records: Iterable[Mapping]) -> int:
    """Write records to a .par file. Returns the number of lines."""
    n = 0
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        for rec in records:
            fh.write(format_par_line(rec) + "\n")
            n += 1
    return n


@dataclass
class ParCheck:
    """Result of :func:`check_par`."""

    n_lines: int = 0
    bad_lines: list[int] = field(default_factory=list)  # 1-based line numbers (first 20)
    n_bad: int = 0

    @property
    def ok(self) -> bool:
        return self.n_lines > 0 and self.n_bad == 0


def check_par(path: str | os.PathLike) -> ParCheck:
    """Check that every line of a .par file has exactly 160 characters."""
    result = ParCheck()
    with open(path, encoding="ascii", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            result.n_lines += 1
            if len(line.rstrip("\r\n")) != PAR_LINE_LENGTH:
                result.n_bad += 1
                if len(result.bad_lines) < 20:
                    result.bad_lines.append(i)
    return result


def _to_float(s: str) -> float:
    s = s.strip()
    return float(s) if s else math.nan


def read_par(path: str | os.PathLike) -> dict[str, np.ndarray]:
    """Read a .par file into numpy arrays (blank numeric fields become NaN)."""
    cols: dict[str, list] = {name: [] for name, _, _ in PAR_FIELDS}
    with open(path, encoding="ascii") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if len(line) != PAR_LINE_LENGTH:
                raise ValueError(f"{path}:{lineno}: line has {len(line)} characters, expected 160")
            for name, a, b in PAR_FIELDS:
                cols[name].append(line[a:b])
    out: dict[str, np.ndarray] = {}
    for name, values in cols.items():
        if name == "molec_id":
            out[name] = np.array([int(v) for v in values], dtype=int)
        elif name == "local_iso_id":
            out[name] = np.array([iso_number(v) for v in values], dtype=int)
        elif name in NUMERIC_FIELDS:
            out[name] = np.array([_to_float(v) for v in values], dtype=float)
        else:
            out[name] = np.array(values, dtype=object)
    return out


def par_field(line: str, name: str) -> str:
    """Raw text of one field of a .par line."""
    a, b = _SLICES[name]
    return line[a:b]
