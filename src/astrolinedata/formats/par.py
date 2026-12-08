"""HITRAN 160-character ``.par`` format (HITRAN2004 and later).

Every line holds one transition and has exactly 160 characters (without the line
ending). The fields are (1-based columns, Fortran format; *Name* is the key used by
:data:`PAR_FIELDS`, :func:`read_par` and :func:`format_par_line`):

=======  =======================  ======  ================================================
Columns  Name                     Format  Content
=======  =======================  ======  ================================================
1-2      ``molec_id``             I2      HITRAN molecule id M
3        ``local_iso_id``         A1      isotopologue id I: 1-9, 0 = 10, A = 11, B = 12, ...
4-15     ``nu``                   F12.6   wavenumber [cm-1]
16-25    ``sw``                   E10.3   intensity S at 296 K [cm-1/(molecule cm-2)]
26-35    ``a``                    E10.3   Einstein A coefficient [s-1]
36-40    ``gamma_air``            F5.4    air-broadened half width [cm-1/atm]
41-45    ``gamma_self``           F5.3    self-broadened half width [cm-1/atm]
46-55    ``elower``               F10.4   lower-state energy E'' [cm-1]
56-59    ``n_air``                F4.2    temperature exponent of ``gamma_air``
60-67    ``delta_air``            F8.6    air pressure shift [cm-1/atm]
68-82    ``global_upper_quanta``  A15     upper-state global quanta V'
83-97    ``global_lower_quanta``  A15     lower-state global quanta V''
98-112   ``local_upper_quanta``   A15     upper-state local quanta Q'
113-127  ``local_lower_quanta``   A15     lower-state local quanta Q''
128-133  ``ierr``                 6I1     uncertainty codes, one digit per parameter
134-145  ``iref``                 6I2     reference codes, two digits per parameter
146      ``line_mixing_flag``     A1      line-mixing flag
147-153  ``gp``                   F7.1    upper-state statistical weight g'
154-160  ``gpp``                  F7.1    lower-state statistical weight g''
=======  =======================  ======  ================================================

The six ``ierr`` and ``iref`` codes refer to ``nu``, ``sw``, ``gamma_air``,
``gamma_self``, ``n_air`` and ``delta_air``, in this order.

HITRAN and ExoMol data are copied or converted by their own tools; the writer in
this module (:func:`format_par_line`, :func:`write_par`) is for sources without such a
tool (and for tests). Missing broadening parameters are written as blank fields.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field
from typing import Iterable, Mapping

import numpy as np

#: Number of characters of a ``.par`` line, without the line ending.
PAR_LINE_LENGTH = 160

#: The ``.par`` fields in line order, as ``(name, start, end)`` tuples. ``start`` and
#: ``end`` are 0-based character positions, ``end`` exclusive, so ``line[start:end]``
#: is the raw field text. The names are the keys of :func:`read_par` and
#: :func:`format_par_line`.
#:
#: :meta hide-value:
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

#: Fields that :func:`check_par` checks for ``nan``/``inf``: all fields with numbers.
CHECKED_FIELDS = ("molec_id", "local_iso_id", "nu", "sw", "a", "gamma_air", "gamma_self", "elower",
                  "n_air", "delta_air", "ierr", "gp", "gpp")
_NOT_FINITE = re.compile(r"nan|inf", re.IGNORECASE)

#: Broadening fields, which may be left blank (value ``None`` or NaN) when a source does
#: not provide them.
BROADENING_FIELDS = ("gamma_air", "gamma_self", "n_air", "delta_air")
#: Numeric fields that :func:`read_par` returns as float arrays (blank -> NaN).
NUMERIC_FIELDS = ("nu", "sw", "a", "gamma_air", "gamma_self", "elower", "n_air", "delta_air", "gp", "gpp")
_ISO_CODES = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def iso_code(iso: int) -> str:
    """Return the HITRAN one-character code of an isotopologue id.

    Parameters
    ----------
    iso : int
        HITRAN local isotopologue id (1-36).

    Returns
    -------
    str
        ``'1'`` to ``'9'`` for 1-9, ``'0'`` for 10, ``'A'`` for 11, ``'B'`` for 12, ...,
        ``'Z'`` for 36.

    Raises
    ------
    ValueError
        If ``iso`` is outside 1-36.

    See Also
    --------
    iso_number : The inverse conversion.
    """
    if not 1 <= iso <= 36:
        raise ValueError(f"isotopologue id {iso} cannot be written in the .par format")
    return "0" if iso == 10 else _ISO_CODES[iso] if iso < 10 else _ISO_CODES[iso - 1]


def iso_number(code: str) -> int:
    """Return the isotopologue id of a HITRAN one-character code.

    Inverse of :func:`iso_code`: ``'0'`` is 10, ``'1'`` to ``'9'`` are 1-9, ``'A'`` is
    11, ``'B'`` 12, and so on. Surrounding blanks are ignored and letters may be lower
    case. A blank code is read as 1 (the Fortran reader does the same).

    Parameters
    ----------
    code : str
        Isotopologue code, as in column 3 of a ``.par`` line.

    Returns
    -------
    int
        HITRAN local isotopologue id.

    Raises
    ------
    ValueError
        If ``code`` is not a single digit or letter.
    """
    code = code.strip().upper()
    if code == "":
        return 1
    if code == "0":
        return 10
    if code.isdigit():
        return int(code)
    if len(code) != 1 or code not in _ISO_CODES[10:]:  # 'A' (11) to 'Z' (36)
        raise ValueError(f"invalid isotopologue code {code!r}")
    return _ISO_CODES.index(code) + 1


def _missing(value) -> bool:
    """True if ``value`` is None or a float NaN (written as a blank field)."""
    return value is None or (isinstance(value, float) and math.isnan(value))


def _fixed(value: float, width: int, decimals: int, name: str) -> str:
    """Format ``value`` like Fortran ``Fw.d``, right-justified to ``width`` characters.

    The leading zero is dropped only if the number is too wide otherwise
    (``0.0920`` -> ``.0920`` in F5.4), like HITRAN; ValueError if it still does not fit.
    """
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
    """Format ``value`` like Fortran ``Ew.d`` (Python ``E`` format); ValueError if too wide."""
    s = f"{value:{width}.{decimals}E}"
    if len(s) > width:
        raise ValueError(f"{name}={value!r} does not fit into E{width}.{decimals}")
    return s


def _text(value, width: int, name: str, right: bool = True) -> str:
    """Pad ``str(value)`` (None -> blanks) to ``width``; ValueError if it is longer."""
    s = "" if value is None else str(value)
    if len(s) > width:
        raise ValueError(f"{name}={s!r} is longer than {width} characters")
    return s.rjust(width) if right else s.ljust(width)


def format_par_line(rec: Mapping) -> str:
    """Format one record as a 160-character ``.par`` line.

    Numbers are written in the Fortran formats of the module table. In the F formats
    the leading zero is dropped when the number would not fit otherwise (``0.0546`` ->
    ``.0546`` in F5.4), as HITRAN does. Text fields shorter than their field are
    right-justified.

    Parameters
    ----------
    rec : mapping
        Field values keyed by the names of :data:`PAR_FIELDS`. Required:
        ``molec_id``, ``local_iso_id`` (int), ``nu``, ``sw``, ``a``, ``elower``,
        ``gp``, ``gpp`` (float). Optional, written as blanks when missing or ``None``:
        the broadening fields ``gamma_air``, ``gamma_self``, ``n_air``, ``delta_air``
        (NaN also counts as missing) and the text fields (the four quanta, ``ierr``,
        ``iref``, ``line_mixing_flag``), which are given as strings of at most the
        field width.

    Returns
    -------
    str
        The line, exactly :data:`PAR_LINE_LENGTH` characters, without line ending.

    Raises
    ------
    KeyError
        If a required field is missing.
    ValueError
        If a value does not fit into its field, or ``local_iso_id`` is outside 1-36.

    See Also
    --------
    write_par : Write many records to a file.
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
    """Write records to a ``.par`` file.

    Each record is formatted with :func:`format_par_line`; lines end with LF. An
    existing file is overwritten.

    Parameters
    ----------
    path : str or os.PathLike
        Output file.
    records : iterable of mapping
        Records as accepted by :func:`format_par_line`.

    Returns
    -------
    int
        Number of lines written.

    Raises
    ------
    KeyError, ValueError
        If a record cannot be formatted (see :func:`format_par_line`).
    """
    n = 0
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        for rec in records:
            fh.write(format_par_line(rec) + "\n")
            n += 1
    return n


def filter_par(
    src: str | os.PathLike,
    dst: str | os.PathLike,
    numin: float = 0.0,
    numax: float = math.inf,
    smin: float | None = None,
) -> int:
    """Copy the lines of a ``.par`` file with ``numin <= nu <= numax`` and ``sw >= smin``.

    The lines are copied unchanged; blank lines are dropped.

    Parameters
    ----------
    src, dst : str or os.PathLike
        Input and output ``.par`` file (``dst`` is overwritten).
    numin, numax : float, optional
        Wavenumber limits [cm-1]; ``numax`` may be ``math.inf``. Default: all.
    smin : float or None, optional
        Lowest line intensity ``sw`` to keep [cm-1/(molecule cm-2)]. Default: no cutoff.

    Returns
    -------
    int
        Number of lines written.

    Raises
    ------
    ValueError
        If the wavenumber or intensity field of a line cannot be read.
    """
    fields = {name: (a, b) for name, a, b in PAR_FIELDS}
    (na, nb), (sa, sb) = fields["nu"], fields["sw"]
    n = 0
    with open(src, encoding="ascii", newline="") as fin, open(dst, "w", encoding="ascii", newline="") as fout:
        for lineno, line in enumerate(fin, 1):
            if not line.strip():
                continue
            try:
                nu = float(line[na:nb])
                sw = float(line[sa:sb]) if smin is not None else 0.0
            except ValueError:
                raise ValueError(
                    f"{src}: line {lineno}: cannot read the wavenumber or intensity {line[na:sb]!r}"
                ) from None
            if numin <= nu <= numax and (smin is None or sw >= smin):
                fout.write(line)
                n += 1
    return n


def wavelength_range(nu_min: float | None, nu_max: float | None) -> tuple[float | None, float | None]:
    """Wavelength range [micron] of lines with wavenumbers ``nu_min`` to ``nu_max`` [cm-1].

    Used for every output format (``.json``, ``.kv``, FITS header), so they agree.

    Returns
    -------
    tuple of float or None
        ``(wl_min, wl_max) = (1e4/nu_max, 1e4/nu_min)``, rounded to 9 significant
        digits; a value is None if the wavenumber is unknown or not positive.
    """

    def wl(nu: float | None) -> float | None:
        return float(f"{1e4 / nu:.9g}") if nu is not None and nu > 0 else None

    return wl(nu_max), wl(nu_min)


@dataclass
class ParCheck:
    """Result of :func:`check_par`.

    Attributes
    ----------
    n_lines : int
        Number of lines in the file.
    bad_lines : list of int
        1-based numbers of the first (at most 20) lines that do not have
        :data:`PAR_LINE_LENGTH` characters.
    n_bad : int
        Total number of such lines.
    nan_lines : list of int
        1-based numbers of the first (at most 20) lines with 160 characters that have
        ``nan`` or ``inf`` in a numeric field (:data:`CHECKED_FIELDS`).
    n_nan : int
        Total number of such lines.
    nu_min, nu_max : float or None
        Smallest and largest wavenumber [cm-1] of the lines with 160 characters;
        None if there is no such line.
    wl_min, wl_max : float or None
        The same range as wavelength [micron] (:func:`wavelength_range`).
    """

    n_lines: int = 0
    bad_lines: list[int] = field(default_factory=list)  # 1-based line numbers (first 20)
    n_bad: int = 0
    nan_lines: list[int] = field(default_factory=list)  # 1-based line numbers (first 20)
    n_nan: int = 0
    nu_min: float | None = None
    nu_max: float | None = None

    @property
    def ok(self) -> bool:
        """True if the file has lines, all with 160 characters and no nan/inf in a number."""
        return self.n_lines > 0 and self.n_bad == 0 and self.n_nan == 0

    def describe(self) -> str:
        """The result as one sentence, e.g. ``"1 of 5 lines are not 160 characters long (line 5)"``.

        Returns
        -------
        str
            The problems, separated by ``"; "``, or ``"<n> lines, all correct"``.
        """
        if self.n_lines == 0:
            return "no lines"
        parts = []
        if self.n_bad:
            parts.append(f"{self.n_bad} of {self.n_lines} lines are not {PAR_LINE_LENGTH} characters long "
                         f"({_line_list(self.bad_lines, self.n_bad)})")
        if self.n_nan:
            parts.append(f"{self.n_nan} lines have nan or inf in a numeric field "
                         f"({_line_list(self.nan_lines, self.n_nan)})")
        return "; ".join(parts) or f"{self.n_lines} lines, all correct"

    @property
    def wl_min(self) -> float | None:
        """Smallest wavelength [micron] (from :attr:`nu_max`)."""
        return wavelength_range(self.nu_min, self.nu_max)[0]

    @property
    def wl_max(self) -> float | None:
        """Largest wavelength [micron] (from :attr:`nu_min`)."""
        return wavelength_range(self.nu_min, self.nu_max)[1]


def _line_list(lines: list[int], total: int, show: int = 5) -> str:
    """``"line 5"``, ``"lines 2, 4"`` or ``"lines 1, 2, 3, 4, 5, ..."`` (at most ``show`` numbers)."""
    text = ", ".join(map(str, lines[:show]))
    if total > min(len(lines), show):
        text += ", ..."
    return ("line " if total == 1 else "lines ") + text


def check_par(path: str | os.PathLike) -> ParCheck:
    """Check that every line of a ``.par`` file has 160 characters and readable numbers.

    The line lengths are checked (without the LF or CRLF line ending), and the numeric
    fields (:data:`CHECKED_FIELDS`) of the lines with 160 characters must not contain
    ``nan`` or ``inf``. Text fields (quanta) are not checked. Empty lines count as bad
    lines. The wavenumber range of the good lines is recorded as well (unreadable
    wavenumbers are ignored).

    Parameters
    ----------
    path : str or os.PathLike
        The ``.par`` file.

    Returns
    -------
    ParCheck
        Line count, bad lines and wavenumber range; :attr:`ParCheck.ok` is the
        overall result.
    """
    result = ParCheck()
    na, nb = _SLICES["nu"]
    numeric = [_SLICES[name] for name in CHECKED_FIELDS]
    nu_min, nu_max = math.inf, -math.inf
    with open(path, encoding="ascii", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            result.n_lines += 1
            if len(line.rstrip("\r\n")) != PAR_LINE_LENGTH:
                result.n_bad += 1
                if len(result.bad_lines) < 20:
                    result.bad_lines.append(i)
                continue
            if any(_NOT_FINITE.search(line[a:b]) for a, b in numeric):
                result.n_nan += 1
                if len(result.nan_lines) < 20:
                    result.nan_lines.append(i)
            try:
                nu = float(line[na:nb])
            except ValueError:
                continue
            if nu < nu_min:
                nu_min = nu
            if nu > nu_max:
                nu_max = nu
    if nu_min <= nu_max:
        result.nu_min, result.nu_max = nu_min, nu_max
    return result


def _to_float(s: str) -> float:
    """Field text -> float; a blank field gives NaN."""
    s = s.strip()
    return float(s) if s else math.nan


def read_par(path: str | os.PathLike) -> dict[str, np.ndarray]:
    """Read a ``.par`` file into numpy arrays, one per field.

    The whole file is read into memory. Lines that are empty or contain only blanks
    are skipped.

    Parameters
    ----------
    path : str or os.PathLike
        The ``.par`` file (ASCII).

    Returns
    -------
    dict of str to numpy.ndarray
        One array per field, keyed by the names of :data:`PAR_FIELDS` in that order:

        - ``molec_id``, ``local_iso_id``: int arrays (the isotopologue code converted
          with :func:`iso_number`);
        - :data:`NUMERIC_FIELDS` (``nu``, ``sw``, ``a``, broadening fields, ``elower``,
          ``gp``, ``gpp``): float64 arrays, NaN where the field is blank;
        - the text fields (four quanta, ``ierr``, ``iref``, ``line_mixing_flag``):
          object arrays of ``str``, the raw field text with all blanks kept.

    Raises
    ------
    ValueError
        If a line does not have 160 characters, or a numeric field cannot be
        converted.

    See Also
    --------
    astrolinedata.formats.fits.read_fits : Returns the same dict for a FITS file.
    """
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
    """Return the raw text of one field of a ``.par`` line.

    Parameters
    ----------
    line : str
        A ``.par`` line.
    name : str
        Field name from :data:`PAR_FIELDS`.

    Returns
    -------
    str
        The field text with all blanks kept (``line[start:end]``).

    Raises
    ------
    KeyError
        If ``name`` is not a field name.
    """
    a, b = _SLICES[name]
    return line[a:b]
