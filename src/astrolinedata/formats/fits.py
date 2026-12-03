"""The common FITS format: one file per isotopologue.

There is one layout for all databases: every HDU, column and keyword is always present.
The full specification (all keywords and columns) is in ``docs/design.md``, section
"FITS format". Readers find the HDUs by ``EXTNAME``, not by position:

===  =========  ========================================================================
HDU  EXTNAME    Content
===  =========  ========================================================================
0    PRIMARY    no data; identification and species keywords (:data:`PRIMARY_KEYWORDS`)
1    LINES      binary table, one row per line in ``.par`` order: the ``.par`` fields
                except M and I (:data:`LINE_COLUMNS`)
2    QN_GLOBAL  lookup table of the global quanta strings (V', V'')
3    QN_LOCAL   lookup table of the local quanta strings (Q', Q'')
4    PARTFUNC   binary table, columns ``T`` [K] and ``Q`` (keywords :data:`PF_KEYWORDS`)
5    METADATA   binary table, one row, column ``JSON``: the full metadata as JSON text
===  =========  ========================================================================

**PRIMARY header.** Writer and layout version (``ALDVERS``, ``ALDFORM`` =
:data:`FITS_FORMAT_VERSION`), database, dataset and download date, the species
(molecule, isotopologue, formula, mass, abundance, g_i, abundance scaling), HITRAN ids
(``MOLEC_ID`` and ``ISO_ID`` are the M and I of the ``.par`` lines), the line statistics
(``NLINES``, ``NUMIN``, ``NUMAX``, ``WLMIN``, ``WLMAX``, ``NUSORTED``) and the
temperature range of Q(T).
A keyword whose value is unknown or does not apply has no value (FITS "undefined");
:func:`read_fits` returns it as ``None``.

**Quanta.** The four quanta columns of LINES are int32 codes: 1-based row numbers of
QN_GLOBAL (``global_*_quanta``) or QN_LOCAL (``local_*_quanta``). Each lookup table has
one column ``quanta`` (the 15-character ``.par`` field as written) and the keyword
``QNFIELDS`` naming the LINES columns that use it. Upper and lower state share a table.
Codes are numbered in order of first appearance (row by row, upper before lower), so
they do not depend on the chunk size of the writer.

**ierr and iref** are 6-element uint8 vectors (TFORM ``6B``), one code per parameter
(``nu``, ``sw``, ``gamma_air``, ``gamma_self``, ``n_air``, ``delta_air``).

**Blank fields.** A blank numeric ``.par`` field is NaN. A blank ``ierr`` digit or
``iref`` pair is :data:`BLANK_CODE` (255), declared as ``TNULL`` of these columns.

**Writing.** :func:`write_fits` streams the ``.par`` file in chunks
(:data:`CHUNK_LINES` lines), so memory use does not grow with the size of the line
list. The headers have a fixed size: they are written as placeholders first and
rewritten at the end, when the line statistics and checksums are known. The file is
written as ``<name>.part`` and renamed when it is complete.

**Checksums.** Every HDU has ``CHECKSUM`` and ``DATASUM`` (FITS checksum convention),
computed by this module while writing. :func:`read_fits` lets astropy verify them.

**Reduced layout** (``write_fits(..., reduced=True)``, files ``<name>.red.fits``, output
format ``fits-reduced``): the same HDUs, but LINES has only the columns that ProDiMo uses
(:data:`REDUCED_LINE_COLUMNS`: ``nu``, ``a``, ``elower``, the four quanta codes, ``gp``,
``gpp``), so a line takes 48 instead of 85 bytes. The PRIMARY keyword ``ALDLAYOU`` is
``'reduced'`` (``'full'`` otherwise; files without it are full). A reduced file cannot be
converted back to a ``.par`` file.

**Reading.** :func:`read_fits` returns a :class:`FitsData` whose ``lines`` have the
same keys and types as :func:`~astrolinedata.formats.par.read_par` gives for the
``.par`` file (float32 columns hold the ``.par`` value rounded to float32);
:func:`fits_to_par` writes a ``.par`` file from the FITS file.
"""

from __future__ import annotations

import filecmp
import json
import os
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator, Sequence

import numpy as np

from .par import PAR_FIELDS, PAR_LINE_LENGTH, format_par_line, iso_number, read_par, wavelength_range
from .pf import read_pf

try:
    from astropy.io import fits as _fits
except ImportError:  # pragma: no cover - depends on the installation
    _fits = None

#: Version of the FITS layout, written as keyword ``ALDFORM``. Bumped whenever the layout
#: changes (the Fortran FITS reader must then be updated as well).
FITS_FORMAT_VERSION = 1
#: Size of a FITS block [bytes]; every header and data unit is padded to a multiple of it.
FITS_BLOCK = 2880
#: Default number of ``.par`` lines that :func:`write_fits` reads and converts at a time.
CHUNK_LINES = 500_000


#: Value of a blank ``ierr`` digit or ``iref`` pair (``TNULL`` of these columns).
BLANK_CODE = 255
#: Lookup HDU (``EXTNAME``) of each quanta column of LINES.
QUANTA_TABLES = {
    "global_upper_quanta": "QN_GLOBAL",
    "global_lower_quanta": "QN_GLOBAL",
    "local_upper_quanta": "QN_LOCAL",
    "local_lower_quanta": "QN_LOCAL",
}
#: Width of a quanta string [characters], the width of the ``.par`` quanta fields.
QUANTA_WIDTH = 15


@dataclass(frozen=True)
class FitsColumn:
    """Description of one binary-table column of the FITS file.

    Attributes
    ----------
    name : str
        Column name (``TTYPE``), the ``.par`` field name for LINES.
    tform : str
        FITS ``TFORM`` code, e.g. ``'D'``, ``'E'``, ``'J'``, ``'6B'``, ``'15A'``.
    dtype : str
        numpy dtype of one element as stored in the file (big-endian), e.g. ``'>f8'``.
    unit : str
        Physical unit (``TUNIT``); empty for none.
    kind : str
        ``'float'`` (number), ``'text'`` (character string), ``'quanta'`` (int32 code
        into a quanta lookup table), ``'ierr'`` or ``'iref'`` (6 x uint8 vector).
    shape : tuple
        Element shape of vector columns (``(6,)`` for ``ierr``/``iref``), ``()`` for
        scalar columns.
    tnull : int or None
        ``TNULL`` value (integer null) of the column, or None.
    """

    name: str
    tform: str  # FITS TFORM code
    dtype: str  # numpy dtype of one element in the file (big-endian)
    unit: str = ""
    kind: str = "float"  # float | text | quanta (int32 code) | ierr | iref (6 x uint8)
    shape: tuple = ()
    tnull: int | None = None

    @property
    def is_text(self) -> bool:
        """True for character-string columns (``kind == 'text'``)."""
        return self.kind == "text"

    @property
    def numpy_field(self) -> tuple:
        """Field for a structured :class:`numpy.dtype`: ``(name, dtype[, shape])``."""
        return (self.name, self.dtype, self.shape) if self.shape else (self.name, self.dtype)


#: Columns of the LINES table, the ``.par`` fields in ``.par`` order without M and I
#: (these are the PRIMARY keywords ``MOLEC_ID`` and ``ISO_ID``).
#:
#: :meta hide-value:
LINE_COLUMNS: tuple[FitsColumn, ...] = (
    FitsColumn("nu", "D", ">f8", "cm-1"),
    FitsColumn("sw", "D", ">f8", "cm-1/(molecule cm-2)"),
    FitsColumn("a", "D", ">f8", "s-1"),
    FitsColumn("gamma_air", "E", ">f4", "cm-1/atm"),
    FitsColumn("gamma_self", "E", ">f4", "cm-1/atm"),
    FitsColumn("elower", "D", ">f8", "cm-1"),
    FitsColumn("n_air", "E", ">f4"),
    FitsColumn("delta_air", "E", ">f4", "cm-1/atm"),
    FitsColumn("global_upper_quanta", "J", ">i4", kind="quanta"),
    FitsColumn("global_lower_quanta", "J", ">i4", kind="quanta"),
    FitsColumn("local_upper_quanta", "J", ">i4", kind="quanta"),
    FitsColumn("local_lower_quanta", "J", ">i4", kind="quanta"),
    FitsColumn("ierr", "6B", "u1", kind="ierr", shape=(6,), tnull=BLANK_CODE),
    FitsColumn("iref", "6B", "u1", kind="iref", shape=(6,), tnull=BLANK_CODE),
    FitsColumn("line_mixing_flag", "1A", "S1", kind="text"),
    FitsColumn("gp", "E", ">f4"),
    FitsColumn("gpp", "E", ">f4"),
)
#: The LINES columns of the reduced layout: those that ProDiMo uses (wavenumber, Einstein
#: A, lower-state energy, quanta, statistical weights), in the order of :data:`LINE_COLUMNS`.
REDUCED_COLUMN_NAMES = ("nu", "a", "elower", "global_upper_quanta", "global_lower_quanta",
                        "local_upper_quanta", "local_lower_quanta", "gp", "gpp")
#: Columns of the LINES table of the reduced layout (``ALDLAYOU = 'reduced'``).
#:
#: :meta hide-value:
REDUCED_LINE_COLUMNS: tuple[FitsColumn, ...] = tuple(c for c in LINE_COLUMNS if c.name in REDUCED_COLUMN_NAMES)
#: Columns of the PARTFUNC table, temperature [K] and partition function Q(T).
#:
#: :meta hide-value:
PF_COLUMNS: tuple[FitsColumn, ...] = (
    FitsColumn("T", "D", ">f8", "K"),
    FitsColumn("Q", "D", ">f8"),
)
#: The single column ``quanta`` of the QN_GLOBAL and QN_LOCAL tables.
QUANTA_COLUMN = FitsColumn("quanta", f"{QUANTA_WIDTH}A", f"S{QUANTA_WIDTH}", kind="text")
#: numpy structured dtype of one LINES row as stored in the file.
#:
#: :meta hide-value:
LINE_DTYPE = np.dtype([c.numpy_field for c in LINE_COLUMNS])
#: numpy structured dtype of one LINES row of the reduced layout.
REDUCED_LINE_DTYPE = np.dtype([c.numpy_field for c in REDUCED_LINE_COLUMNS])
#: numpy structured dtype of one PARTFUNC row as stored in the file.
PF_DTYPE = np.dtype([c.numpy_field for c in PF_COLUMNS])
_SLICES = {name: (a, b) for name, a, b in PAR_FIELDS}

#: PRIMARY keywords as ``(keyword, comment)`` pairs, all written, always in this order.
#:
#: :meta hide-value:
PRIMARY_KEYWORDS: tuple[tuple[str, str], ...] = (
    ("ORIGIN", "written by astrolinedata"),
    ("ALDVERS", "astrolinedata version"),
    ("ALDFORM", "astrolinedata FITS layout version"),
    ("ALDLAYOU", "full or reduced (fewer LINES columns)"),
    ("DATE", "creation date (UTC)"),
    ("DATABASE", "source database"),
    ("DATASET", "dataset / line list name"),
    ("DBVERS", "dataset version"),
    ("DLDATE", "download date (UTC)"),
    ("MOLECULE", "molecule"),
    ("ISOTOPOL", "isotopologue (ExoMol-style name)"),
    ("FORMULA", "isotopologue formula (HITRAN style)"),
    ("MASS", "[Da] molar mass"),
    ("ABUNDANC", "natural (terrestrial) abundance"),
    ("G_I", "state-independent nuclear-spin degeneracy"),
    ("ABUNSCAL", "T if S includes the natural abundance"),
    ("MOLEC_ID", "HITRAN molecule id M (99 = dummy for ExoMol)"),
    ("ISO_ID", "HITRAN local isotopologue id I"),
    ("GLOBALID", "HITRAN global isotopologue id"),
    ("AFGL", "HITRAN AFGL code"),
    ("Q296", "Q(296 K) given by the database"),
    ("RECOMMND", "T if recommended dataset (ExoMol)"),
    ("DSTMAX", "[K] maximum temperature of the dataset"),
    ("NLINES", "number of lines"),
    ("TREF", "[K] reference temperature of S"),
    ("NUMIN", "[cm-1] smallest wavenumber"),
    ("NUMAX", "[cm-1] largest wavenumber"),
    ("WLMIN", "[micron] smallest wavelength (1e4/NUMAX)"),
    ("WLMAX", "[micron] largest wavelength (1e4/NUMIN)"),
    ("NUSORTED", "T if the lines are sorted by wavenumber"),
    ("PFTMIN", "[K] first temperature of the partition function"),
    ("PFTMAX", "[K] last temperature of the partition function"),
)
#: PARTFUNC keywords as ``(keyword, comment)`` pairs, all written, always in this order.
#:
#: :meta hide-value:
PF_KEYWORDS: tuple[tuple[str, str], ...] = (
    ("PFSOURCE", "how Q(T) was obtained"),
    ("PFTOOLV", "version of the tool that computed Q(T)"),
    ("TSTEP", "[K] temperature step"),
    ("NATTMIN", "[K] lowest temperature of the source"),
    ("NATTMAX", "[K] highest temperature of the source"),
)


def _require_astropy():
    """Return :mod:`astropy.io.fits`; ImportError if astropy is not installed."""
    if _fits is None:
        raise ImportError("FITS output needs astropy: pip install 'astrolinedata[fits]'")
    return _fits


# --------------------------------------------------------------------------- checksums
_MASK32 = 0xFFFFFFFF
_CHECKSUM_EXCLUDE = (0x3A, 0x3B, 0x3C, 0x3D, 0x3E, 0x3F, 0x40, 0x5B, 0x5C, 0x5D, 0x5E, 0x5F, 0x60)


def _fold(total: int) -> int:
    """Ones' complement: add the carries above 32 bits back in."""
    while total >> 32:
        total = (total & _MASK32) + (total >> 32)
    return total


class _Sum32:
    """Running 32-bit ones' complement sum of a byte stream (FITS DATASUM)."""

    def __init__(self) -> None:
        self.total = 0
        self.offset = 0  # bytes seen so far

    def update(self, data: bytes) -> None:
        """Add the next bytes of the stream (any length; alignment is tracked)."""
        arr = np.frombuffer(data, dtype=np.uint8)
        part = 0
        for k in range(4):  # byte position inside the big-endian 32-bit word
            start = (k - self.offset) % 4
            part += int(arr[start::4].sum(dtype=np.uint64)) << (8 * (3 - k))
        self.total = _fold(self.total + part)
        self.offset += len(arr)


def _char_encode(value: int) -> str:
    """FITS checksum ASCII encoding of a 32-bit value (16 characters)."""
    asc = [0] * 16
    for i in range(4):
        byte = (value >> (8 * (3 - i))) & 0xFF
        ch = [byte // 4 + 0x30] * 4
        ch[0] += byte % 4
        check = True
        while check:
            check = False
            for x in _CHECKSUM_EXCLUDE:
                for j in (0, 2):
                    if ch[j] == x or ch[j + 1] == x:
                        ch[j] += 1
                        ch[j + 1] -= 1
                        check = True
        for j in range(4):
            asc[4 * j + i] = ch[j]
    return bytes(asc[(i + 15) % 16] for i in range(16)).decode("ascii")


def _header_bytes(header, datasum: int) -> bytes:
    """Header as bytes with DATASUM and CHECKSUM filled in."""
    header["DATASUM"] = str(datasum)
    header["CHECKSUM"] = "0" * 16
    s = _Sum32()
    s.update(header.tostring().encode("ascii"))
    header["CHECKSUM"] = _char_encode(~_fold(s.total + datasum) & _MASK32)
    return header.tostring().encode("ascii")


# ------------------------------------------------------------------------- .par input
@dataclass
class _ParLayout:
    """Line count, record length and line ending of a ``.par`` file."""

    n_lines: int
    record_length: int  # 160 + length of the line ending
    eol: bytes
    missing_final_eol: bool


def _par_layout(path: Path) -> _ParLayout:
    """Find the line ending (LF or CRLF) and the number of lines from the file size."""
    size = path.stat().st_size
    with open(path, "rb") as fh:
        head = fh.read(PAR_LINE_LENGTH + 2)
    if len(head) < PAR_LINE_LENGTH:
        raise ValueError(f"{path}: empty or not a 160-character .par file")
    if head[PAR_LINE_LENGTH:] == b"\r\n":
        eol = b"\r\n"
    elif head[PAR_LINE_LENGTH:PAR_LINE_LENGTH + 1] == b"\n" or len(head) == PAR_LINE_LENGTH:
        eol = b"\n"
    else:
        raise ValueError(f"{path}: first line is not 160 characters long")
    reclen = PAR_LINE_LENGTH + len(eol)
    n, rest = divmod(size, reclen)
    if rest == PAR_LINE_LENGTH:
        return _ParLayout(n + 1, reclen, eol, True)
    if rest:
        raise ValueError(f"{path}: not every line is 160 characters long (file size {size})")
    return _ParLayout(n, reclen, eol, False)


def _par_chunks(path: Path, layout: _ParLayout, chunk_lines: int) -> Iterator[np.ndarray]:
    """The .par file as uint8 arrays of shape (lines, record_length)."""
    eol = np.frombuffer(layout.eol, dtype=np.uint8)
    first = 0
    with open(path, "rb") as fh:
        while first < layout.n_lines:
            m = min(chunk_lines, layout.n_lines - first)
            data = fh.read(m * layout.record_length)
            if len(data) == m * layout.record_length - len(layout.eol) and layout.missing_final_eol:
                data += layout.eol
            buf = np.frombuffer(data, dtype=np.uint8).reshape(m, layout.record_length)
            body = buf[:, :PAR_LINE_LENGTH]
            bad = np.flatnonzero(
                (buf[:, PAR_LINE_LENGTH:] != eol).any(axis=1) | ((body == 10) | (body == 13)).any(axis=1)
            )
            if bad.size:
                raise ValueError(f"{path}: line {first + bad[0] + 1} is not 160 characters long")
            yield buf
            first += m


def _text_field(buf: np.ndarray, name: str) -> np.ndarray:
    """One field of a chunk of lines as a bytes array (``S<width>``)."""
    a, b = _SLICES[name]
    return np.ascontiguousarray(buf[:, a:b]).view(f"S{b - a}")[:, 0]


class _Lookup:
    """Distinct quanta strings; code = 1-based position in order of first appearance."""

    def __init__(self) -> None:
        self.codes: dict[bytes, int] = {}

    def encode(self, upper: np.ndarray, lower: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Codes of the upper and lower quanta strings; new strings get the next codes."""
        # rows in file order, upper before lower: codes do not depend on the chunk size
        both = np.stack([upper, lower], axis=1).ravel()
        uniq, first, inverse = np.unique(both, return_index=True, return_inverse=True)
        mapping = np.empty(len(uniq), dtype=np.int32)
        for i in np.argsort(first, kind="stable"):
            mapping[i] = self.codes.setdefault(bytes(uniq[i]).ljust(QUANTA_WIDTH), len(self.codes) + 1)
        codes = mapping[inverse].reshape(-1, 2)
        return codes[:, 0], codes[:, 1]

    def rows(self) -> np.ndarray:
        """The strings in code order (row i is code i + 1), padded to 15 characters."""
        return np.array(list(self.codes), dtype=f"S{QUANTA_WIDTH}")


def _digits(chars: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Character codes -> (digit values, blank mask, invalid mask)."""
    blank = chars == ord(" ")
    value = chars.astype(np.int16) - ord("0")
    invalid = ~blank & ((value < 0) | (value > 9))
    return value, blank, invalid


def _codes(buf: np.ndarray, name: str, path: Path, first_line: int) -> np.ndarray:
    """ierr (6 x I1) or iref (6 x I2) -> (n, 6) uint8, blank -> BLANK_CODE."""
    a, b = _SLICES[name]
    if name == "ierr":
        value, blank, invalid = _digits(buf[:, a:b])
    else:
        pairs = buf[:, a:b].reshape(len(buf), 6, 2)
        tens, tens_blank, tens_bad = _digits(pairs[:, :, 0])
        units, units_blank, units_bad = _digits(pairs[:, :, 1])
        blank = tens_blank & units_blank
        invalid = tens_bad | units_bad | (units_blank & ~tens_blank)  # "5 " is not I2
        value = np.where(tens_blank, 0, tens) * 10 + units
    if invalid.any():
        row = int(np.flatnonzero(invalid.any(axis=1))[0])
        raise ValueError(f"{path}: line {first_line + row}: {name} is not {'6I1' if name == 'ierr' else '6I2'}")
    return np.where(blank, BLANK_CODE, value).astype(np.uint8)


def _records(
    buf: np.ndarray,
    path: Path,
    first_line: int,
    lookups: dict[str, _Lookup],
    columns: Sequence[FitsColumn] = LINE_COLUMNS,
) -> np.ndarray:
    """Convert a chunk of .par lines to LINES table rows (blank numeric -> NaN).

    ``columns`` is :data:`LINE_COLUMNS` or :data:`REDUCED_LINE_COLUMNS`; both contain the
    four quanta columns.
    """
    rec = np.empty(len(buf), dtype=np.dtype([c.numpy_field for c in columns]))
    for kind in ("global", "local"):
        upper = _text_field(buf, f"{kind}_upper_quanta")
        lower = _text_field(buf, f"{kind}_lower_quanta")
        rec[f"{kind}_upper_quanta"], rec[f"{kind}_lower_quanta"] = lookups[kind].encode(upper, lower)
    for col in columns:
        if col.kind == "quanta":
            continue
        if col.kind in ("ierr", "iref"):
            rec[col.name] = _codes(buf, col.name, path, first_line)
            continue
        raw = _text_field(buf, col.name)
        if col.is_text:
            rec[col.name] = raw
            continue
        a, b = _SLICES[col.name]
        blank = (buf[:, a:b] == ord(" ")).all(axis=1)
        values = np.full(len(buf), np.nan)
        try:
            values[~blank] = raw[~blank].astype(np.float64)
        except ValueError as exc:
            raise ValueError(
                f"{path}: cannot read field {col.name} in lines {first_line}-{first_line + len(buf) - 1}: {exc}"
            ) from None
        rec[col.name] = values
    return rec


@dataclass
class FitsStats:
    """Statistics of a line list, collected by :func:`write_fits` chunk by chunk.

    Attributes
    ----------
    n_lines : int
        Number of lines.
    nu_min, nu_max : float or None
        Smallest and largest finite wavenumber [cm-1]; None if there is none.
    nu_sorted : bool
        False if a wavenumber was found that is smaller than the one before it.
    ids : set of bytes
        The distinct raw M/I prefixes (first 3 characters) of the ``.par`` lines.
    _last_nu : float or None
        Last wavenumber of the previous chunk (internal, for the sort check across
        chunks).
    """

    n_lines: int = 0
    nu_min: float | None = None
    nu_max: float | None = None
    nu_sorted: bool = True
    ids: set = field(default_factory=set)  # raw M/I prefixes (3 characters)
    _last_nu: float | None = None

    def update(self, buf: np.ndarray, rec: np.ndarray) -> None:
        """Add the next chunk of lines.

        Parameters
        ----------
        buf : numpy.ndarray
            Raw ``.par`` lines of the chunk, uint8 array of shape (lines, record length).
        rec : numpy.ndarray
            The same lines as LINES rows (structured array of :data:`LINE_DTYPE`).
        """
        self.ids.update(np.unique(np.ascontiguousarray(buf[:, 0:3]).view("S3")[:, 0]).tolist())
        nu = rec["nu"].astype(np.float64)
        finite = nu[np.isfinite(nu)]
        if finite.size:
            lo, hi = float(finite.min()), float(finite.max())
            self.nu_min = lo if self.nu_min is None else min(self.nu_min, lo)
            self.nu_max = hi if self.nu_max is None else max(self.nu_max, hi)
        if self.nu_sorted and nu.size:
            if self._last_nu is not None and nu[0] < self._last_nu:
                self.nu_sorted = False
            elif np.any(np.diff(nu) < 0):
                self.nu_sorted = False
            self._last_nu = float(nu[-1])
        self.n_lines += len(rec)

    def molecule_ids(self, path: Path) -> tuple[int | None, int | None]:
        """Return the molecule and isotopologue id shared by all lines.

        Parameters
        ----------
        path : pathlib.Path
            The ``.par`` file, only used in the error message.

        Returns
        -------
        tuple of (int or None, int or None)
            HITRAN molecule id M and local isotopologue id I, or ``(None, None)`` if no
            line has been seen.

        Raises
        ------
        ValueError
            If the lines have more than one M/I prefix (more than one isotopologue).
        """
        if not self.ids:
            return None, None
        if len(self.ids) > 1:
            found = ", ".join(sorted(i.decode("ascii") for i in self.ids))
            raise ValueError(f"{path}: more than one molecule/isotopologue id ({found}); expected one isotopologue")
        raw = next(iter(self.ids)).decode("ascii")
        return int(raw[:2]), iso_number(raw[2])


# ----------------------------------------------------------------------------- writer
def _value(value):
    """FITS keyword value; None stays None (undefined value)."""
    if isinstance(value, (np.floating, np.integer, np.bool_)):
        return value.item()
    return value


def _set(header, key: str, value, comment: str) -> None:
    """Set a keyword; drop the comment if it would not fit next to a long string value."""
    value = _value(value)
    if isinstance(value, str) and len(value) + len(comment) > 62:
        comment = ""
    header[key] = (value, comment)


def _primary_header(
    meta: dict, stats: FitsStats | None, mol_iso: tuple, temps: Sequence[float], layout: str = "full"
):
    """PRIMARY header from the metadata dict, line statistics, (M, I), the T grid and the layout."""
    fits = _require_astropy()
    ids = meta.get("hitran_ids") or {}
    pf = meta.get("partition_function") or {}
    wl_range = wavelength_range(stats.nu_min, stats.nu_max) if stats else (None, None)
    values = {
        "ORIGIN": "astrolinedata",
        "ALDVERS": meta.get("astrolinedata_version"),
        "ALDFORM": FITS_FORMAT_VERSION,
        "ALDLAYOU": layout,
        "DATE": meta.get("created"),
        "DATABASE": meta.get("database"),
        "DATASET": meta.get("dataset"),
        "DBVERS": meta.get("database_version"),
        "DLDATE": (meta.get("download") or {}).get("date"),
        "MOLECULE": meta.get("molecule"),
        "ISOTOPOL": meta.get("isotopologue"),
        "FORMULA": meta.get("formula_hitran"),
        "MASS": meta.get("mass"),
        "ABUNDANC": meta.get("abundance"),
        "G_I": meta.get("g_i"),
        "ABUNSCAL": bool(meta.get("abundance_scaled", False)),
        "MOLEC_ID": mol_iso[0],
        "ISO_ID": mol_iso[1],
        "GLOBALID": ids.get("global_id"),
        "AFGL": ids.get("afgl"),
        "Q296": meta.get("q296"),
        "RECOMMND": meta.get("recommended_dataset"),
        "DSTMAX": pf.get("dataset_max_temperature"),
        "NLINES": stats.n_lines if stats else 0,
        "TREF": (meta.get("line_list") or {}).get("intensity_reference_temperature", 296.0),
        "NUMIN": stats.nu_min if stats else None,
        "NUMAX": stats.nu_max if stats else None,
        "WLMIN": wl_range[0],
        "WLMAX": wl_range[1],
        "NUSORTED": stats.nu_sorted if stats else False,
        "PFTMIN": float(temps[0]) if len(temps) else None,
        "PFTMAX": float(temps[-1]) if len(temps) else None,
    }
    h = fits.Header()
    h["SIMPLE"] = (True, "conforms to FITS standard")
    h["BITPIX"] = (8, "no data in the primary HDU")
    h["NAXIS"] = 0
    h["EXTEND"] = (True, "LINES, QN_GLOBAL, QN_LOCAL, PARTFUNC, METADATA")
    for key, comment in PRIMARY_KEYWORDS:
        _set(h, key, values[key], comment)
    h["CHECKSUM"] = ("0" * 16, "HDU checksum")
    h["DATASUM"] = ("0", "data unit checksum")
    return h


_COLUMN_COMMENTS = {
    "quanta": "row of QN_GLOBAL/QN_LOCAL (1-based)",
    "ierr": "uncertainty codes: nu,S,gair,gself,nair,dair",
    "iref": "reference codes: nu,S,gair,gself,nair,dair",
}


def _table_header(extname: str, columns: Sequence[FitsColumn], row_bytes: int, nrows: int, cards=()):
    """Binary-table header: column definitions, extra ``cards``, checksum placeholders."""
    fits = _require_astropy()
    h = fits.Header()
    h["XTENSION"] = ("BINTABLE", "binary table extension")
    h["BITPIX"] = 8
    h["NAXIS"] = 2
    h["NAXIS1"] = (row_bytes, "bytes per row")
    h["NAXIS2"] = (nrows, "number of rows")
    h["PCOUNT"] = 0
    h["GCOUNT"] = 1
    h["TFIELDS"] = len(columns)
    for i, col in enumerate(columns, 1):
        h[f"TTYPE{i}"] = (col.name, _COLUMN_COMMENTS.get(col.kind, ""))
        h[f"TFORM{i}"] = col.tform
        if col.unit:
            h[f"TUNIT{i}"] = col.unit
        if col.tnull is not None:
            h[f"TNULL{i}"] = (col.tnull, "blank field in the .par")
    h["EXTNAME"] = extname
    for key, value, comment in cards:
        _set(h, key, value, comment)
    h["CHECKSUM"] = ("0" * 16, "HDU checksum")
    h["DATASUM"] = ("0", "data unit checksum")
    return h


def _pad(fh, nbytes: int, fill: bytes = b"\0") -> None:
    """Pad ``nbytes`` written bytes to a multiple of :data:`FITS_BLOCK`."""
    rest = (-nbytes) % FITS_BLOCK
    if rest:
        fh.write(fill * rest)


class _HduSlot:
    """A header written with placeholders, rewritten when the data is known."""

    def __init__(self, fh, header):
        self.offset = fh.tell()
        self.header = header
        self.length = len(_header_bytes(header, 0))
        fh.write(b" " * self.length)

    def finalize(self, fh, header, datasum: int) -> None:
        """Write the final header (same size) with checksums over the placeholder."""
        raw = _header_bytes(header, datasum)
        if len(raw) != self.length:  # pragma: no cover - would be a bug
            raise RuntimeError(f"FITS header size changed ({self.length} -> {len(raw)} bytes)")
        fh.seek(self.offset)
        fh.write(raw)


def _write_small_table(fh, extname, columns, rows: np.ndarray, cards=()) -> None:
    """Write a complete binary-table HDU (header with checksums, data, padding)."""
    header = _table_header(extname, columns, rows.dtype.itemsize, len(rows), cards)
    data = rows.tobytes()
    s = _Sum32()
    s.update(data)
    fh.write(_header_bytes(header, s.total))
    fh.write(data)
    _pad(fh, len(data))


def write_fits(
    path: str | os.PathLike,
    par_path: str | os.PathLike,
    temperatures: Sequence[float],
    q_values: Sequence[float],
    meta: dict,
    *,
    chunk_lines: int = CHUNK_LINES,
    reduced: bool = False,
) -> FitsStats:
    """Write the FITS file of one isotopologue from its ``.par`` file, Q(T) and metadata.

    The ``.par`` file is read in chunks of ``chunk_lines`` lines and streamed into the
    LINES table, so memory use does not depend on the size of the line list. The file
    is first written as ``<path>.part`` in the same directory and renamed to ``path``
    when complete (an existing file is replaced); on an error the ``.part`` file is
    removed. All headers carry ``CHECKSUM`` and ``DATASUM``. See the module docstring
    for the layout.

    Parameters
    ----------
    path : str or os.PathLike
        Output FITS file.
    par_path : str or os.PathLike
        The ``.par`` file: 160-character lines, LF or CRLF line endings, all of one
        isotopologue (one M/I prefix).
    temperatures : sequence of float
        Temperatures of the partition function [K].
    q_values : sequence of float
        Partition function Q(T) at ``temperatures``.
    meta : dict
        The metadata dict that also goes into the ``.json`` file. It is stored as JSON
        text in the METADATA HDU. Most PRIMARY keywords and all PARTFUNC keywords are
        taken from it; a missing entry gives an undefined keyword (``ABUNSCAL`` is then
        false and ``TREF`` 296.0). ``MOLEC_ID``, ``ISO_ID``, ``NLINES``, ``NUMIN``,
        ``NUMAX``, ``WLMIN``, ``WLMAX`` and ``NUSORTED`` come from the lines,
        ``PFTMIN`` and ``PFTMAX`` from ``temperatures``.
    chunk_lines : int, optional
        Number of ``.par`` lines converted at a time (keyword-only). The file does not
        depend on it.
    reduced : bool, optional
        Write the reduced layout: LINES with only :data:`REDUCED_LINE_COLUMNS`
        (keyword-only; the file name, ``<name>.red.fits``, is chosen by the caller).

    Returns
    -------
    FitsStats
        Statistics of the line list (number of lines, wavenumber range, sort order,
        M/I prefixes).

    Raises
    ------
    ImportError
        If astropy is not installed.
    ValueError
        If ``temperatures`` and ``q_values`` differ in length, the ``.par`` file is
        empty or not every line has 160 characters, a numeric, ``ierr`` or ``iref``
        field cannot be read, or the lines belong to more than one isotopologue.

    See Also
    --------
    read_fits : Read the file back.
    """
    _require_astropy()
    path, par_path = Path(path), Path(par_path)
    if len(temperatures) != len(q_values):
        raise ValueError("temperatures and q_values differ in length")
    layout = _par_layout(par_path)
    tmp = path.with_name(path.name + ".part")
    stats = FitsStats()
    columns = REDUCED_LINE_COLUMNS if reduced else LINE_COLUMNS
    layout_name = "reduced" if reduced else "full"
    row_bytes = (REDUCED_LINE_DTYPE if reduced else LINE_DTYPE).itemsize
    try:
        with open(tmp, "wb") as fh:
            primary = _HduSlot(fh, _primary_header(meta, None, (None, None), temperatures, layout_name))
            lines_header = _table_header("LINES", columns, row_bytes, layout.n_lines)
            lines_slot = _HduSlot(fh, lines_header)
            datasum = _Sum32()
            lookups = {"global": _Lookup(), "local": _Lookup()}
            first = 1
            for buf in _par_chunks(par_path, layout, chunk_lines):
                rec = _records(buf, par_path, first, lookups, columns)
                stats.update(buf, rec)
                data = rec.tobytes()
                datasum.update(data)
                fh.write(data)
                first += len(buf)
            _pad(fh, datasum.offset)

            for kind in ("global", "local"):
                _write_small_table(fh, f"QN_{kind.upper()}", (QUANTA_COLUMN,), lookups[kind].rows(),
                                   [("QNFIELDS", f"{kind}_upper_quanta, {kind}_lower_quanta",
                                     "LINES columns using this table")])

            pf = meta.get("partition_function") or {}
            pf_rows = np.empty(len(temperatures), dtype=PF_DTYPE)
            pf_rows["T"] = temperatures
            pf_rows["Q"] = q_values
            pf_values = {
                "PFSOURCE": pf.get("source"),
                "PFTOOLV": pf.get("tool_version"),
                "TSTEP": pf.get("tstep"),
                "NATTMIN": pf.get("native_tmin"),
                "NATTMAX": pf.get("native_tmax"),
            }
            pf_cards = [(key, pf_values[key], comment) for key, comment in PF_KEYWORDS]
            _write_small_table(fh, "PARTFUNC", PF_COLUMNS, pf_rows, pf_cards)

            text = json.dumps(meta, indent=1, ensure_ascii=True).encode("ascii")
            meta_rows = np.array([text], dtype=f"S{len(text)}")
            _write_small_table(fh, "METADATA", (FitsColumn("JSON", f"{len(text)}A", f"S{len(text)}", kind="text"),), meta_rows)

            lines_slot.finalize(fh, lines_header, datasum.total)
            mol_iso = stats.molecule_ids(par_path)
            primary.finalize(fh, _primary_header(meta, stats, mol_iso, temperatures, layout_name), 0)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)
    return stats


# ----------------------------------------------------------------------------- reader
@dataclass
class FitsData:
    """Content of an astrolinedata FITS file, returned by :func:`read_fits`.

    Attributes
    ----------
    header : dict
        PRIMARY keywords of :data:`PRIMARY_KEYWORDS` (keyword -> value); undefined
        values are None.
    lines : dict of str to numpy.ndarray
        The line list, with the same keys (in the order of
        :data:`~astrolinedata.formats.par.PAR_FIELDS`) and types as
        :func:`~astrolinedata.formats.par.read_par` returns.
    T : numpy.ndarray
        Temperatures of the partition function [K], float64.
    Q : numpy.ndarray
        Partition function Q(T), float64.
    pf_header : dict
        PARTFUNC keywords of :data:`PF_KEYWORDS`; undefined values are None.
    metadata : dict
        The full metadata from the METADATA HDU (same content as the ``.json`` file).
    quanta_tables : dict of str to numpy.ndarray
        ``'QN_GLOBAL'`` and ``'QN_LOCAL'`` -> object array of the quanta strings,
        padded to 15 characters; code ``i`` is element ``i - 1``.
    layout : str
        ``'full'`` or ``'reduced'`` (keyword ``ALDLAYOU``; ``'full'`` if missing).
    """

    header: dict  # PRIMARY keywords (undefined values are None)
    lines: dict[str, np.ndarray]  # same keys and types as read_par()
    T: np.ndarray
    Q: np.ndarray
    pf_header: dict
    metadata: dict
    quanta_tables: dict  # "QN_GLOBAL"/"QN_LOCAL" -> strings; code i is element i-1
    layout: str = "full"


def _header_dict(header, keys) -> dict:
    """Values of the ``(keyword, comment)`` keys in ``keys``; undefined -> None."""
    out = {}
    for key, _ in keys:
        value = header.get(key)
        out[key] = None if value is None or isinstance(value, _fits.card.Undefined) else value
    return out


def _code_text(values: np.ndarray, name: str) -> np.ndarray:
    """(n, 6) uint8 ierr/iref codes -> .par text (I1 or I2 per entry, blank for 255)."""
    width = 1 if name == "ierr" else 2
    text = np.char.rjust(values.astype(np.int64).astype(str), width)
    text = np.where(values == BLANK_CODE, " " * width, text).astype(f"U{width}")
    return np.ascontiguousarray(text).view(f"U{6 * width}")[:, 0].astype(object)


def read_fits(path: str | os.PathLike, *, checksum: bool = True) -> FitsData:
    """Read an astrolinedata FITS file.

    The HDUs are found by name. The whole file is read into memory (no memory
    mapping).

    ``FitsData.lines`` has the same keys and types as
    :func:`~astrolinedata.formats.par.read_par` (for a reduced file only ``molec_id``,
    ``local_iso_id`` and the fields of :data:`REDUCED_COLUMN_NAMES`):

    - ``molec_id``, ``local_iso_id``: int arrays filled from the PRIMARY keywords
      ``MOLEC_ID`` and ``ISO_ID`` (-1 if undefined);
    - numeric columns: float64 arrays, NaN for blank ``.par`` fields (float32 columns
      hold the ``.par`` value rounded to float32);
    - quanta: the codes replaced by their strings from QN_GLOBAL/QN_LOCAL;
    - ``ierr``, ``iref``: the vectors converted back to their ``.par`` text (I1 or I2
      per entry, blanks for :data:`BLANK_CODE`);
    - text fields are object arrays of ``str`` padded to their ``.par`` width.

    Parameters
    ----------
    path : str or os.PathLike
        The FITS file.
    checksum : bool, optional
        Verify ``CHECKSUM``/``DATASUM`` of every HDU (keyword-only; passed to
        :func:`astropy.io.fits.open`). astropy reports a failed check as a warning,
        not as an exception.

    Returns
    -------
    FitsData
        Keywords, line list, partition function, metadata and quanta tables.

    Raises
    ------
    ImportError
        If astropy is not installed.

    See Also
    --------
    write_fits : Write the file.
    fits_to_par : Write the line list as a ``.par`` file.

    Examples
    --------
    >>> data = read_fits("12C-16O__HITRAN2024.fits")
    >>> nu, a, gup = data.lines["nu"], data.lines["a"], data.lines["gp"]
    >>> T, Q = data.T, data.Q
    """
    fits = _require_astropy()
    with fits.open(path, checksum=checksum, memmap=False) as hdul:
        header = _header_dict(hdul[0].header, PRIMARY_KEYWORDS)
        layout = header["ALDLAYOU"] or "full"
        columns = REDUCED_LINE_COLUMNS if layout == "reduced" else LINE_COLUMNS
        # raw rows as stored (text as padded bytes): much faster than astropy's str columns
        table = hdul["LINES"].data.view(np.ndarray)
        n = hdul["LINES"].header["NAXIS2"]
        lines: dict[str, np.ndarray] = {
            "molec_id": np.full(n, header["MOLEC_ID"] if header["MOLEC_ID"] is not None else -1, dtype=int),
            "local_iso_id": np.full(n, header["ISO_ID"] if header["ISO_ID"] is not None else -1, dtype=int),
        }
        tables = {}
        for ext in ("QN_GLOBAL", "QN_LOCAL"):
            raw_text = hdul[ext].data.view(np.ndarray)["quanta"].astype(f"U{QUANTA_WIDTH}")
            tables[ext] = np.char.ljust(raw_text, QUANTA_WIDTH).astype(object)
        for col in columns:
            if col.kind == "quanta":
                lines[col.name] = tables[QUANTA_TABLES[col.name]][table[col.name].astype(np.int64) - 1]
            elif col.kind in ("ierr", "iref"):
                lines[col.name] = _code_text(table[col.name], col.name)
            elif col.is_text:
                width = int(col.dtype[1:])
                text = np.char.ljust(table[col.name].astype(f"U{width}"), width)  # trailing blanks
                lines[col.name] = text.astype(object)
            else:
                lines[col.name] = np.asarray(table[col.name], dtype=np.float64)
        lines = {name: lines[name] for name, _, _ in PAR_FIELDS if name in lines}
        pf = hdul["PARTFUNC"]
        T = np.asarray(pf.data["T"], dtype=np.float64)
        Q = np.asarray(pf.data["Q"], dtype=np.float64)
        pf_header = _header_dict(pf.header, PF_KEYWORDS)
        raw = hdul["METADATA"].data["JSON"][0]
        metadata = json.loads(raw.decode("ascii") if isinstance(raw, bytes) else str(raw))
    return FitsData(header, lines, T, Q, pf_header, metadata, tables, layout)


def fits_to_par(fits_path: str | os.PathLike, par_path: str | os.PathLike) -> int:
    """Write the line list of a FITS file as a 160-character ``.par`` file.

    The file is read with :func:`read_fits` and each line formatted with
    :func:`~astrolinedata.formats.par.format_par_line`; NaN values become blank fields.
    The values are those of the original ``.par``; the text is written in the standard
    HITRAN layout, so HITRAN files come back byte for byte, while files written by
    PyExoCross may differ in formatting (e.g. ``.0700`` for a ``gamma_air`` that
    PyExoCross wrote as ``0.070``). ``par_path`` is written directly (no temporary file)
    and overwritten if it exists.

    Parameters
    ----------
    fits_path : str or os.PathLike
        The astrolinedata FITS file.
    par_path : str or os.PathLike
        Output ``.par`` file.

    Returns
    -------
    int
        Number of lines written.

    Raises
    ------
    ImportError
        If astropy is not installed.
    ValueError
        If a value does not fit into its ``.par`` field, or the file has the reduced
        layout (not all ``.par`` fields).
    """
    data = read_fits(fits_path)
    if data.layout == "reduced":
        raise ValueError(f"{fits_path}: a reduced FITS file has not all .par fields; it cannot be written as .par")
    names = [name for name, _, _ in PAR_FIELDS]
    columns = [data.lines[name] for name in names]
    n = 0
    with open(par_path, "w", encoding="ascii", newline="\n") as fh:
        for values in zip(*columns):
            rec = {}
            for name, value in zip(names, values):
                if isinstance(value, float) and np.isnan(value):
                    value = None
                rec[name] = value
            fh.write(format_par_line(rec) + "\n")
            n += 1
    return n


@dataclass
class FitsCheck:
    """Result of :func:`check_fits`: does a FITS file hold the data of a ``.par``/``.pf``?

    Attributes
    ----------
    n_lines_par, n_lines_fits : int
        Number of lines in the ``.par`` file and in the FITS file.
    par_identical : bool
        The ``.par`` written from the FITS file (:func:`fits_to_par`) is the original
        byte for byte.
    same_values : bool
        All fields of all lines have the same values (numbers as parsed from the text,
        text fields as written); true also if only the formatting differs.
    n_lines_reformatted : int
        Lines whose text differs although their values are the same (e.g. ``0.070``
        written by PyExoCross, ``.0700`` in the HITRAN layout).
    differing_columns : dict of str to int
        Field -> number of lines with a different value (empty if ``same_values``).
    pf_same : bool or None
        Q(T) of the FITS file equals the ``.pf`` file (temperatures and values); None
        if no ``.pf`` file was given.
    reduced : bool
        The FITS file has the reduced layout: only its columns were compared (float32
        columns at float32 precision), ``par_identical`` is always False.
    """

    n_lines_par: int
    n_lines_fits: int
    par_identical: bool
    same_values: bool
    n_lines_reformatted: int = 0
    differing_columns: dict[str, int] = field(default_factory=dict)
    pf_same: bool | None = None
    reduced: bool = False

    @property
    def ok(self) -> bool:
        """bool: Same number of lines, same values, and the same Q(T) (if checked)."""
        return self.n_lines_par == self.n_lines_fits and self.same_values and self.pf_same is not False

    def summary(self) -> str:
        """One line describing the result."""
        pf = {None: "", True: "; Q(T) equal", False: "; Q(T) differs"}[self.pf_same]
        if self.ok and self.reduced:
            return f"same values: {self.n_lines_fits} lines, the {len(REDUCED_COLUMN_NAMES)} columns of the reduced layout{pf}"
        if self.ok and self.par_identical:
            return f"identical: {self.n_lines_fits} lines, .par byte for byte{pf}"
        if self.ok:
            return (f"same values: {self.n_lines_fits} lines; the text formatting differs in "
                    f"{self.n_lines_reformatted} lines{pf}")
        parts = []
        if self.n_lines_par != self.n_lines_fits:
            parts.append(f"{self.n_lines_par} lines in the .par, {self.n_lines_fits} in the FITS file")
        if self.differing_columns:
            parts.append("different values: " + ", ".join(f"{k} ({n} lines)" for k, n in self.differing_columns.items()))
        return "DIFFERENT: " + "; ".join(parts) + pf


def check_fits(
    fits_path: str | os.PathLike, par_path: str | os.PathLike, pf_path: str | os.PathLike | None = None
) -> FitsCheck:
    """Check that a FITS file holds exactly the data of a ``.par`` (and ``.pf``) file.

    The line list of the FITS file is written as a ``.par`` file into a temporary
    directory (:func:`fits_to_par`) and compared with the original: first byte for
    byte, then, if the text differs, field by field (numbers as parsed from the text,
    so float32 storage does not count as a difference as long as the ``.par`` text comes
    back). Q(T) is compared value by value. The whole line list is read into memory.

    A reduced file (``ALDLAYOU = 'reduced'``) cannot give the ``.par`` back: its columns
    (:data:`REDUCED_COLUMN_NAMES`, and M/I) are compared with the values of the ``.par``
    file instead, float32 columns at float32 precision.

    Parameters
    ----------
    fits_path : str or os.PathLike
        The astrolinedata FITS file.
    par_path : str or os.PathLike
        The ``.par`` file it was made from.
    pf_path : str or os.PathLike or None, optional
        The ``.pf`` file it was made from; None skips the Q(T) check.

    Returns
    -------
    FitsCheck
        The result; :attr:`FitsCheck.ok` says whether the data are the same.

    Raises
    ------
    ImportError
        If astropy is not installed.
    """
    data = read_fits(fits_path)
    pf_same = None
    if pf_path is not None:
        t, q = read_pf(pf_path)
        pf_same = bool(np.array_equal(t, data.T) and np.array_equal(q, data.Q))
    if data.layout == "reduced":
        return _check_reduced(data, read_par(par_path), pf_same)
    with tempfile.TemporaryDirectory() as tmp:
        back = Path(tmp) / "from_fits.par"
        n_fits = fits_to_par(fits_path, back)
        identical = filecmp.cmp(par_path, back, shallow=False)
        orig = read_par(par_path)
        n_par = len(orig["nu"])
        reformatted, columns = 0, {}
        same = identical
        if not identical and n_par == n_fits:
            new = read_par(back)
            for name, _, _ in PAR_FIELDS:
                a, b = orig[name], new[name]
                equal = (a == b) | (np.isnan(a) & np.isnan(b)) if a.dtype.kind == "f" else a == b
                if not equal.all():
                    columns[name] = int((~equal).sum())
            same = not columns
            with open(par_path, encoding="ascii") as fa, open(back, encoding="ascii") as fb:
                reformatted = sum(1 for la, lb in zip(fa, fb) if la.rstrip("\r\n") != lb.rstrip("\r\n"))
    return FitsCheck(n_lines_par=n_par, n_lines_fits=n_fits, par_identical=identical, same_values=same,
                     n_lines_reformatted=reformatted if same else 0, differing_columns=columns, pf_same=pf_same)


def _check_reduced(data: FitsData, orig: dict[str, np.ndarray], pf_same: bool | None) -> FitsCheck:
    """Compare the columns of a reduced FITS file with the values of the ``.par`` file."""
    n_par, n_fits = len(orig["nu"]), len(data.lines["nu"])
    columns: dict[str, int] = {}
    if n_par == n_fits:
        float32 = {c.name for c in REDUCED_LINE_COLUMNS if c.dtype == ">f4"}
        for name in ("molec_id", "local_iso_id", *REDUCED_COLUMN_NAMES):
            a, b = orig[name], data.lines[name]
            if a.dtype.kind == "f":
                if name in float32:
                    a = a.astype(np.float32).astype(np.float64)
                equal = (a == b) | (np.isnan(a) & np.isnan(b))
            else:
                equal = a == b
            if not equal.all():
                columns[name] = int((~equal).sum())
    same = n_par == n_fits and not columns
    return FitsCheck(n_lines_par=n_par, n_lines_fits=n_fits, par_identical=False, same_values=same,
                     differing_columns=columns, pf_same=pf_same, reduced=True)
