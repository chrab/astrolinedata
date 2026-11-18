"""LAMDA/RADEX molecular data files: levels, Einstein A coefficients, collision rates.

The format of the Leiden Atomic and Molecular Database (LAMDA,
https://home.strw.leidenuniv.nl/~moldata/molformat.html), also used by EMAA
(https://emaa.osug.fr/file_format). One file holds, each value or block preceded by a
``!`` header line:

* the molecule name and the molecular weight [amu];
* NLEV energy levels: ``i  E [cm-1]  g  [quantum numbers ...]``, by increasing energy;
* NLIN radiative transitions: ``i  up  low  A [s-1]  [frequency GHz  E_up K]``;
* NPART blocks of collision data, each: a partner line (partner ID and text), the
  number of collisional transitions NCOL, the number of temperatures NTEMP, the NTEMP
  temperatures [K], and NCOL rows ``i  up  low  k(T_1) ... k(T_NTEMP)`` with the
  downward rate coefficients [cm3 s-1].

Partner IDs of the format (:data:`PARTNERS`): 1 = H2, 2 = p-H2, 3 = o-H2, 4 = e,
5 = H, 6 = He, 7 = H+. EMAA reuses 2, 3 and 5 for para-H2O, ortho-H2O and CO (for
RADEX), so in EMAA files only the partner name on the partner line identifies the
partner.

:func:`read_lamda` reads a file by position, like RADEX and ProDiMo (Fortran
list-directed reads): lines whose first non-blank character is ``!`` are comments, the
declared counts decide, surplus values on a line are ignored, and everything after the
last declared block is kept as notes. :func:`write_lamda` writes a :class:`LamdaData`
in one layout with the references in EMAA's ``-- Ref:`` style (see the design document,
``docs/design_nlte.md``). :func:`compare_lamda` reports what differs between two data
sets (levels, lines, collision partners, temperature grids, rates). :func:`add_partner`
adds the collision rates of one partner from another data set of the same species.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Iterable

import numpy as np

from ..log import logger

#: Collision partners of the LAMDA format: ID -> name (ProDiMo's names).
PARTNERS: dict[int, str] = {1: "H2", 2: "p-H2", 3: "o-H2", 4: "e", 5: "H", 6: "He", 7: "H+"}
#: Name -> LAMDA ID of the standard partners.
PARTNER_IDS: dict[str, int] = {name: pid for pid, name in PARTNERS.items()}
#: The standard partners, in ID order.
STANDARD_PARTNERS: tuple[str, ...] = tuple(PARTNERS.values())

# spellings found in LAMDA/EMAA/ProDiMo files -> canonical name (keys case-folded).
# p-H2O, o-H2O and CO are EMAA partners outside the format; they are recognised so
# that they can be told apart from p-H2/o-H2/H (same IDs) and dropped if wanted.
_PARTNER_ALIASES = {
    "h2": "H2",
    "p-h2": "p-H2", "ph2": "p-H2", "para-h2": "p-H2", "p_h2": "p-H2", "para h2": "p-H2",
    "o-h2": "o-H2", "oh2": "o-H2", "ortho-h2": "o-H2", "o_h2": "o-H2", "ortho h2": "o-H2",
    "e": "e", "e-": "e", "elec": "e", "electron": "e", "electrons": "e",
    "h": "H", "he": "He", "h+": "H+",
    "p-h2o": "p-H2O", "para-h2o": "p-H2O", "o-h2o": "o-H2O", "ortho-h2o": "o-H2O",
    "co": "CO",
}

# " ! " between partner and reference on a ProDiMo-style partner line; also a final " !"
_COMMENT_MARK = re.compile(r"\s!(?=\s|$)")
_DOI = re.compile(r"(?:https?://(?:dx\.)?doi\.org/|\bdoi\s*[:=]?\s*)(10\.\d{4,9}/[^\s,;]+)", re.I)
_DATASET_DOI = re.compile(r"\s*--\s*(?:\w+_)?DATASET_DOI:\s*(\S+)\s*$")
_REF = re.compile(r"\s*-*\s*Ref:\s*", re.I)


def partner_name(text: str) -> str | None:
    """Canonical partner name of a spelling (``"para-H2"`` -> ``"p-H2"``).

    Parameters
    ----------
    text : str
        A partner name as written in LAMDA or EMAA files (``"pH2"``, ``"para-H2"``,
        ``"electron"``, ``"H+"``, ...); case and surrounding blanks are ignored.

    Returns
    -------
    str or None
        The canonical name (a :data:`STANDARD_PARTNERS` name, or ``"p-H2O"``,
        ``"o-H2O"``, ``"CO"``), or None if the spelling is unknown.
    """
    return _PARTNER_ALIASES.get(text.strip().casefold())


def find_dois(text: str) -> list[str]:
    """DOIs in a reference text (``https://doi.org/10...``, ``doi:10...``, ``DOI 10...``).

    Parameters
    ----------
    text : str or None
        Reference text.

    Returns
    -------
    list of str
        The DOIs (``10.xxxx/...``) in the order found, without trailing ``.`` or ``)``;
        empty if there are none.
    """
    return [m.rstrip(".)") for m in _DOI.findall(text or "")]


@dataclass
class CollisionSet:
    """Collision rate coefficients for one collision partner.

    Attributes
    ----------
    partner : str
        Canonical partner name: one of :data:`STANDARD_PARTNERS`, or ``"p-H2O"``,
        ``"o-H2O"``, ``"CO"`` (EMAA).
    partner_id : int
        Partner ID as written in the file.
    temperatures : numpy.ndarray
        Kinetic temperatures [K], shape (ntemp,).
    up, low : numpy.ndarray
        Upper and lower level numbers (1-based, as in the file), shape (ncol,).
    rates : numpy.ndarray
        Downward rate coefficients [cm3 s-1], shape (ncol, ntemp).
    reference : str
        Reference text of the partner line (without the ID and partner name where these
        could be separated).
    text : str
        The partner line as it was read.
    """

    partner: str
    partner_id: int
    temperatures: np.ndarray
    up: np.ndarray
    low: np.ndarray
    rates: np.ndarray
    reference: str = ""
    text: str = ""

    @property
    def n_transitions(self) -> int:
        """int: Number of collisional transitions."""
        return len(self.up)

    def rate(self, temperature: float, clamp: bool = False) -> np.ndarray:
        """Downward rate coefficients at ``temperature``, linear in T between grid points.

        Parameters
        ----------
        temperature : float
            Kinetic temperature [K].
        clamp : bool, optional
            Outside the grid, use the rates at the nearest grid temperature (as RADEX
            does). Default: False, raise ValueError.

        Returns
        -------
        numpy.ndarray
            Rate coefficients [cm3 s-1], shape (ncol,), in the order of ``up``/``low``.

        Raises
        ------
        ValueError
            If ``temperature`` is outside the grid and ``clamp`` is False.
        """
        t = self.temperatures
        if not clamp and not t[0] <= temperature <= t[-1]:
            raise ValueError(
                f"T = {temperature:g} K outside the {self.partner} grid {t[0]:g}-{t[-1]:g} K "
                "(use clamp=True to take the nearest grid values)"
            )
        if len(t) == 1:
            return self.rates[:, 0].copy()
        temperature = min(max(temperature, t[0]), t[-1])
        i = int(np.clip(np.searchsorted(t, temperature), 1, len(t) - 1))
        w = (temperature - t[i - 1]) / (t[i] - t[i - 1])
        return (1 - w) * self.rates[:, i - 1] + w * self.rates[:, i]


@dataclass
class LamdaData:
    """Contents of one LAMDA/RADEX file.

    Levels and lines are stored as one array per column (level ``i`` of the file is
    index ``i - 1``). Created by :func:`read_lamda`, written by :func:`write_lamda`.

    Attributes
    ----------
    molecule : str
        Molecule name (first word of line 2), e.g. ``"CO"``, ``"o-H2O"``.
    mass : float
        Molecular weight [amu].
    level_energy : numpy.ndarray
        Level energies [cm-1].
    level_g : numpy.ndarray
        Statistical weights.
    level_quanta : list of str
        Quantum-number text after E and g (``""`` if none).
    line_up, line_low : numpy.ndarray
        Upper and lower level numbers (1-based) of the radiative transitions.
    line_a : numpy.ndarray
        Einstein A coefficients [s-1].
    line_freq : numpy.ndarray
        Frequencies [GHz]; NaN where the file gives none.
    line_eup : numpy.ndarray
        Upper-level energies [K]; NaN where the file gives none.
    collisions : list of CollisionSet
        One entry per collision partner, in file order.
    title : str
        Rest of line 2 after the molecule name (description), without a dataset DOI.
    dataset_doi : str or None
        Dataset DOI (EMAA: ``-- EMAA_DATASET_DOI: ...`` on line 2).
    level_type : str
        Type of the level set given on the NLEV line (EMAA: ``"ROTATION"``, ...).
    level_reference : str
        Reference of the levels and radiative data (EMAA: ``Ref:`` on the NLEV line).
    source : str
        Where the data come from (written as ``!SOURCE:`` comment line).
    notes : list of str
        Lines after the last declared block (comments, notes, surplus data), unchanged.
    """

    molecule: str
    mass: float
    level_energy: np.ndarray
    level_g: np.ndarray
    level_quanta: list[str]
    line_up: np.ndarray
    line_low: np.ndarray
    line_a: np.ndarray
    line_freq: np.ndarray
    line_eup: np.ndarray
    collisions: list[CollisionSet] = field(default_factory=list)
    title: str = ""
    dataset_doi: str | None = None
    level_type: str = ""
    level_reference: str = ""
    source: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def n_levels(self) -> int:
        """int: Number of energy levels."""
        return len(self.level_energy)

    @property
    def n_lines(self) -> int:
        """int: Number of radiative transitions."""
        return len(self.line_a)

    @property
    def partners(self) -> list[str]:
        """list of str: Collision partner names, in file order."""
        return [c.partner for c in self.collisions]

    def partner(self, name: str) -> CollisionSet:
        """The collision data of partner ``name`` (any known spelling, e.g. ``"pH2"``).

        Parameters
        ----------
        name : str
            Partner name (:func:`partner_name` spellings, or the name as stored).

        Returns
        -------
        CollisionSet
            The data of that partner.

        Raises
        ------
        KeyError
            If the data has no such partner.
        """
        key = partner_name(name) or name
        for c in self.collisions:
            if c.partner == key:
                return c
        raise KeyError(f"{self.molecule}: no collision partner {name!r} (have: {', '.join(self.partners)})")

    def select_partners(self, names: Iterable[str]) -> LamdaData:
        """A copy with only some collision partners.

        Parameters
        ----------
        names : iterable of str
            Partner names (any spelling of :func:`partner_name`); names the data does
            not have are ignored.

        Returns
        -------
        LamdaData
            A shallow copy with the collision sets of these partners, in file order.
        """
        keep = {partner_name(n) or n for n in names}
        return replace(self, collisions=[c for c in self.collisions if c.partner in keep])

    def references(self) -> list[dict]:
        """References in the data.

        Returns
        -------
        list of dict
            One dict per reference with ``role``: ``"dataset"`` (dataset DOI),
            ``"levels"`` (levels and radiative data) or ``"collisions"`` (one entry per
            partner with a reference text); ``partner`` (name or None); ``text`` (the
            reference text); ``dois`` (list of DOIs found in it).
        """
        refs = []
        if self.dataset_doi:
            refs.append({"role": "dataset", "partner": None, "text": "", "dois": [self.dataset_doi]})
        if self.level_reference:
            refs.append({"role": "levels", "partner": None, "text": self.level_reference,
                         "dois": find_dois(self.level_reference)})
        for c in self.collisions:
            if c.reference:
                refs.append({"role": "collisions", "partner": c.partner, "text": c.reference,
                             "dois": find_dois(c.reference)})
        return refs


# ------------------------------------------------------------------- reading
class _Tokens:
    """Non-comment lines of a file, read the way Fortran list-directed reads do."""

    def __init__(self, path: Path, lines: list[str]):
        self.path = path
        self.lines = [(i, line) for i, line in enumerate(lines, 1) if line.strip() and not line.lstrip().startswith("!")]
        self.pos = 0
        self.all = lines

    def line(self, what: str) -> tuple[int, str]:
        if self.pos >= len(self.lines):
            raise ValueError(f"{self.path}: file ends before {what}")
        self.pos += 1
        return self.lines[self.pos - 1]

    def values(self, n: int, what: str) -> tuple[list[str], bool]:
        """``n`` whitespace-separated values, continuing on the next lines if needed.

        Returns the values and whether the last line held surplus values (ignored).
        """
        out: list[str] = []
        surplus = False
        while len(out) < n:
            _, line = self.line(what)
            tokens = line.split()
            surplus = len(out) + len(tokens) > n
            out += tokens
        return out[:n], surplus

    def rest(self) -> list[str]:
        """All lines after the last one read (comments included), without line endings."""
        if self.pos == 0:
            return list(self.all)
        last = self.lines[self.pos - 1][0]
        return self.all[last:]


def _int(text: str, path, lineno: int, what: str) -> int:
    try:
        return int(text.split()[0])
    except (ValueError, IndexError):
        raise ValueError(f"{path}: line {lineno}: cannot read {what} from {text.strip()!r}") from None


def _count(tok: _Tokens, what: str) -> tuple[int, str]:
    """Read a count line: (count, the line).

    The LAMDA format puts a comment line before every count; RADEX and ProDiMo skip it
    by position, whatever it holds. This reader skips comment lines by their ``!``, so a
    comment line without ``!`` (e.g. ``NUMBER OF COLL TRANS`` in ProDiMo's
    ``CH+_Lambda.dat``) would be taken for the count. A line that starts with a letter
    where a count is expected is therefore skipped as such a comment, with a warning.
    """
    lineno, text = tok.line(what)
    if text.lstrip()[:1].isalpha():
        logger.warning("%s: line %d: comment line without '!' before %s: %r", tok.path, lineno, what, text.strip())
        lineno, text = tok.line(what)
    return _int(text, tok.path, lineno, what), text


def _float(text: str) -> float:
    try:
        return float(text.replace("D", "E").replace("d", "e"))
    except ValueError:
        return math.nan


def _partner(line: str, mode: str, path, lineno: int) -> tuple[str, int, str]:
    """(partner name, ID, reference text) of a partner line.

    The LAMDA format requires the partner ID as the first value; a line without it is an
    error, also if the line names the partner.
    """
    try:
        pid = int(line.split()[0])
    except (ValueError, IndexError):
        raise ValueError(f"{path}: line {lineno}: the collision partner line must start with the partner ID "
                         f"(LAMDA format: 1=H2 2=p-H2 3=o-H2 4=e 5=H 6=He 7=H+), got {line.strip()!r}") from None
    rest = line.strip().split(None, 1)[1] if len(line.split()) > 1 else ""
    named = None
    ref = rest
    # EMAA style: "<target> + <partner> -- Ref: <reference>"
    left, sep, right = rest.partition("--")
    if sep and _REF.match(right):
        ref = _REF.sub("", right, count=1).strip()
        if " + " in left:
            named = partner_name(left.rsplit(" + ", 1)[1])
    elif " + " in rest:  # ProDiMo style: "<target> + <partner> ! <reference>" (reference may be empty)
        cand, after = (_COMMENT_MARK.split(rest.split(" + ", 1)[1], maxsplit=1) + [""])[:2]
        named = partner_name(cand)
        if named:
            ref = after.strip()
    by_id = PARTNERS.get(pid)
    if mode == "id" or (mode == "auto" and named is None):
        if by_id is None:
            raise ValueError(f"{path}: line {lineno}: unknown collision partner ID {pid} in {line.strip()!r}")
        return by_id, pid, ref
    if named is None:
        if by_id is None:
            raise ValueError(f"{path}: line {lineno}: cannot identify the collision partner in {line.strip()!r}")
        logger.warning("%s: line %d: partner name not recognised, using ID %d = %s", path, lineno, pid, by_id)
        return by_id, pid, ref
    return named, pid, ref


def _check_level_numbers(nlev: int, up: np.ndarray, low: np.ndarray, what: str) -> None:
    """Raise ValueError if a transition refers to a level outside 1..NLEV."""
    bad = np.flatnonzero((up < 1) | (up > nlev) | (low < 1) | (low > nlev))
    if bad.size:
        k = int(bad[0])
        raise ValueError(
            f"{what}: {bad.size} transition(s) refer to levels outside 1..{nlev}, "
            f"the first is transition {k + 1} ({int(up[k])} -> {int(low[k])})"
        )


def _check_data_levels(data: "LamdaData") -> None:
    """Raise ValueError if a transition of ``data`` refers to a level outside 1..NLEV."""
    _check_level_numbers(data.n_levels, data.line_up, data.line_low, "radiative transitions")
    for c in data.collisions:
        _check_level_numbers(data.n_levels, c.up, c.low, f"{c.partner} collisional transitions")


def read_lamda(path: str | os.PathLike, partners: str = "auto") -> LamdaData:
    """Read a LAMDA/RADEX file (LAMDA, EMAA or our normalised files).

    Parameters
    ----------
    path : str or os.PathLike
        The file.
    partners : str, optional
        How collision partners are identified:

        * ``"id"``: by the ID (1-7). Right for LAMDA files, whose partner text is free.
        * ``"name"``: by the name on the partner line (``<target> + <partner> -- Ref:``
          or ``... + <partner> ! ...``), falling back to the ID with a warning. Needed
          for EMAA files, which reuse IDs.
        * ``"auto"`` (default): by name where the partner line has one of these two
          forms and the name is known, otherwise by ID.

    Returns
    -------
    LamdaData
        The data. Warnings are logged for surplus values (e.g. more temperatures than
        declared) and for data lines after the last declared block (kept in ``notes``).

    Raises
    ------
    ValueError
        If the file is shorter than its counts require, a number cannot be read, the
        levels are not numbered 1..NLEV, a transition refers to a level outside
        1..NLEV, or a collision partner cannot be identified.
    """
    if partners not in ("auto", "id", "name"):
        raise ValueError(f"partners must be 'auto', 'id' or 'name', not {partners!r}")
    path = Path(path)
    tok = _Tokens(path, path.read_text(encoding="utf-8", errors="replace").splitlines())

    _, name_line = tok.line("the molecule name")
    m = _DATASET_DOI.search(name_line)
    dataset_doi = m.group(1) if m else None
    if m:
        name_line = name_line[: m.start()]
    molecule, _, title = name_line.strip().partition(" ")
    lineno, text = tok.line("the molecular weight")
    try:
        mass = float(text.split()[0])
    except (ValueError, IndexError):
        raise ValueError(f"{path}: line {lineno}: cannot read the molecular weight from {text.strip()!r}") from None

    nlev, text = _count(tok, "the number of levels")
    level_type, level_reference = "", ""
    after = text.strip().split(None, 1)[1] if len(text.split()) > 1 else ""
    if after:  # EMAA: "14 - ROTATION - Ref: ..."
        head, _, ref = after.partition("Ref:")
        level_reference = ref.strip()
        level_type = head.strip(" -")
    energy = np.empty(nlev)
    g = np.empty(nlev)
    quanta: list[str] = []
    for i in range(nlev):
        lineno, text = tok.line(f"level {i + 1}")
        parts = text.split(None, 3)
        if len(parts) < 3 or _int(parts[0], path, lineno, "a level number") != i + 1:
            raise ValueError(f"{path}: line {lineno}: expected level {i + 1}, got {text.strip()!r}")
        energy[i], g[i] = _float(parts[1]), _float(parts[2])
        quanta.append(parts[3].strip() if len(parts) > 3 else "")
    if np.isnan(energy).any() or np.isnan(g).any():
        raise ValueError(f"{path}: unreadable level energy or weight")

    nlin, _ = _count(tok, "the number of radiative transitions")
    up = np.empty(nlin, dtype=int)
    low = np.empty(nlin, dtype=int)
    a = np.empty(nlin)
    freq = np.full(nlin, np.nan)
    eup = np.full(nlin, np.nan)
    for i in range(nlin):
        lineno, text = tok.line(f"radiative transition {i + 1}")
        parts = text.split()
        if len(parts) < 4:
            raise ValueError(f"{path}: line {lineno}: radiative transition needs i, up, low, A: {text.strip()!r}")
        up[i], low[i] = int(parts[1]), int(parts[2])
        a[i] = _float(parts[3])
        if len(parts) > 4:
            freq[i] = _float(parts[4])
        if len(parts) > 5:
            eup[i] = _float(parts[5])
    _check_level_numbers(nlev, up, low, f"{path}: radiative transitions")

    npart, _ = _count(tok, "the number of collision partners")
    collisions = []
    for _ in range(npart):
        lineno, pline = tok.line("a collision partner line")
        pname, pid, ref = _partner(pline, partners, path, lineno)
        ncol, _ = _count(tok, "the number of collisional transitions")
        ntemp, _ = _count(tok, "the number of collision temperatures")
        temps, surplus = tok.values(ntemp, f"the {pname} temperatures")
        if surplus:
            logger.warning("%s: %s: more than the %d declared temperatures; the rest is ignored", path, pname, ntemp)
        cup = np.empty(ncol, dtype=int)
        clow = np.empty(ncol, dtype=int)
        rates = np.empty((ncol, ntemp))
        n_surplus = 0
        for k in range(ncol):
            vals, surplus = tok.values(3 + ntemp, f"{pname} collisional transition {k + 1}")
            n_surplus += surplus
            cup[k], clow[k] = int(vals[1]), int(vals[2])
            rates[k] = [_float(v) for v in vals[3:]]
        _check_level_numbers(nlev, cup, clow, f"{path}: {pname} collisional transitions")
        if n_surplus:
            logger.warning("%s: %s: %d rate rows have more than %d values; the rest is ignored",
                           path, pname, n_surplus, ntemp)
        collisions.append(CollisionSet(pname, pid, np.array([_float(t) for t in temps]), cup, clow, rates,
                                       reference=ref, text=pline.rstrip()))

    notes = [line.rstrip() for line in tok.rest()]
    while notes and not notes[-1].strip():
        notes.pop()
    n_data = sum(1 for line in notes if line.strip() and not line.lstrip().startswith("!"))
    if n_data:
        logger.warning("%s: %d data lines after the last of the %d declared collision blocks are ignored "
                       "(kept as notes)", path, n_data, npart)
    source = ""
    for i, line in enumerate(notes):
        if line.startswith("!SOURCE:"):
            source = line[len("!SOURCE:"):].strip()
            del notes[i]
            break
    if notes and notes[0].strip() == "!NOTES":
        notes = notes[1:]
    return LamdaData(molecule, mass, energy, g, quanta, up, low, a, freq, eup, collisions,
                     title=title.strip(), dataset_doi=dataset_doi, level_type=level_type,
                     level_reference=level_reference, source=source, notes=notes)


# ------------------------------------------------------------------- writing
def _num(x: float) -> str:
    """Shortest text that reads back as the same float (Fortran-readable)."""
    return repr(float(x)) if math.isfinite(x) else "NaN"


def _num_exp(x: float) -> str:
    """As :func:`_num`, always in exponential notation (``1.94e+00``, ``8.542e-05``)."""
    if not math.isfinite(x):
        return "NaN"
    return np.format_float_scientific(float(x), unique=True, trim="0", exp_digits=2)


def write_lamda(data: LamdaData, path: str | os.PathLike) -> None:
    """Write ``data`` as a LAMDA/RADEX file.

    The layout is that of LAMDA's format description, with the references in EMAA's
    style: ``<molecule> -- EMAA_DATASET_DOI: <doi>`` on line 2 (if there is a dataset
    DOI), ``<NLEV> - <TYPE> - Ref: <reference>`` on the level-count line (if known) and
    ``<id> <molecule> + <partner> -- Ref: <reference>`` on each partner line. The
    source and the notes follow the data as comment lines (``!SOURCE: ...``,
    ``!NOTES``), which RADEX, ProDiMo and :func:`read_lamda` do not read as data. All
    values are written so that they read back unchanged, as the shortest such text; the
    Einstein A values always in exponential notation (``1.94e+00``, ``8.542e-05``).

    The partner ID written is the LAMDA ID of the partner's name (:data:`PARTNER_IDS`):
    RADEX identifies partners by ID, and so does ProDiMo when the name cannot be read
    (as with ``-- Ref:``). If ``partner_id`` differs (e.g. files that number their
    partners 1, 2, 3 in file order), the LAMDA ID is written and a warning is logged;
    ``data`` is not changed. Partners outside the format (EMAA's p-H2O, o-H2O, CO) keep
    their ``partner_id``.

    Parameters
    ----------
    data : LamdaData
        The data.
    path : str or os.PathLike
        Output file (overwritten).

    Raises
    ------
    ValueError
        If a transition refers to a level outside 1..NLEV (nothing is written).
    """
    _check_data_levels(data)
    out = ["!MOLECULE"]
    line2 = data.molecule + (f" {data.title}" if data.title else "")
    if data.dataset_doi:
        key = "EMAA_DATASET_DOI" if data.dataset_doi.startswith("10.17178/EMAA") else "DATASET_DOI"
        line2 += f" -- {key}: {data.dataset_doi}"
    out += [line2, "!MOLECULAR WEIGHT", _num(data.mass), "!NUMBER OF ENERGY LEVELS"]
    nlev = str(data.n_levels)
    if data.level_type:
        nlev += f" - {data.level_type}"
    if data.level_reference:
        nlev += f" - Ref: {data.level_reference}"
    out += [nlev, "!LEVEL + ENERGIES(cm^-1) + WEIGHT + QUANTUM NUMBERS"]
    for i in range(data.n_levels):
        row = f"{i + 1:5d} {_num(data.level_energy[i]):>18s} {_num(data.level_g[i]):>8s}"
        out.append(row + (f"   {data.level_quanta[i]}" if data.level_quanta[i] else ""))
    out += ["!NUMBER OF RADIATIVE TRANSITIONS", str(data.n_lines),
            "!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)"]
    for i in range(data.n_lines):
        row = f"{i + 1:5d} {data.line_up[i]:5d} {data.line_low[i]:5d} {_num_exp(data.line_a[i]):>12s}"
        if math.isfinite(data.line_freq[i]):
            row += f" {_num(data.line_freq[i]):>18s}"
            if math.isfinite(data.line_eup[i]):
                row += f" {_num(data.line_eup[i]):>12s}"
        out.append(row)
    out += ["!NUMBER OF COLL PARTNERS", str(len(data.collisions))]
    for c in data.collisions:
        pid = PARTNER_IDS.get(c.partner, c.partner_id)
        if pid != c.partner_id:
            logger.warning("%s: collision partner %s had ID %d; written with its LAMDA ID %d",
                           path, c.partner, c.partner_id, pid)
        pline = f"{pid} {data.molecule} + {c.partner}"
        if c.reference:
            pline += f" -- Ref: {c.reference}"
        out += ["!COLLISIONS BETWEEN", pline, "!NUMBER OF COLL TRANS", str(c.n_transitions),
                "!NUMBER OF COLL TEMPS", str(len(c.temperatures)), "!COLL TEMPS",
                " ".join(_num(t) for t in c.temperatures), "!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)"]
        for k in range(c.n_transitions):
            out.append(f"{k + 1:5d} {c.up[k]:5d} {c.low[k]:5d} " + " ".join(_num(v) for v in c.rates[k]))
    if data.source:
        out.append(f"!SOURCE: {data.source}")
    if data.notes:
        out.append("!NOTES")
        out += [line if line.lstrip().startswith("!") or not line.strip() else f"!{line}" for line in data.notes]
    Path(path).write_text("\n".join(out) + "\n", encoding="utf-8")


# ------------------------------------------------------------------- comparing
@dataclass
class PartnerDiff:
    """Differences of the collision data of one partner (see :class:`LamdaDiff`).

    Attributes
    ----------
    n_transitions : tuple of int
        Number of collisional transitions in ``a`` and ``b``.
    t_range : tuple of tuple of float
        (first, last) temperature in ``a`` and ``b`` [K].
    temperatures_added, temperatures_removed : list of float
        Grid temperatures only in ``b`` / only in ``a``.
    transitions_added, transitions_removed : list of str
        Transitions only in ``b`` / only in ``a`` (``"upper -> lower"`` level labels).
    n_rates_compared : int
        Number of (transition, temperature) rates compared: common transitions on the
        common temperatures.
    n_temperatures_compared : int
        Number of common temperatures.
    n_rates_changed : int
        Number of compared rates that differ: by more than ``rtol`` relative to ``a``
        where both are positive, and every difference where one of them is 0.
    n_rates_zero_changed : int
        How many of these go from 0 to a value or from a value to 0 (no ratio exists).
    max_rate_factor : float
        Largest deviation of a rate with both values positive, as a factor
        ``max(b/a, a/b)`` (1 if none).
    max_rate_change : float
        The relative change ``|b - a| / a`` of that same rate (0 if none).
    max_rate_change_at : str
        Transition and temperature of that rate ("" if none).
    ratio : dict
        Ratio ``b/a`` of all compared rates (both positive): ``median``, ``p05``,
        ``p95`` (5th and 95th percentile); empty if no compared pair has both rates
        positive (e.g. all rates of ``a`` are 0).
    ratio_by_temperature : list of dict
        The same per common temperature: ``temperature``, ``median``, ``p05``, ``p95``,
        ``max_factor``.
    changed_transitions : list of dict
        Transitions with at least one changed rate: ``transition``, ``ratio`` (b/a of its
        largest deviation; None if the change is to or from 0), ``temperature``,
        ``rate_a`` and ``rate_b`` there, ``n_changed`` (changed temperatures). Changes to
        or from 0 come first, then by deviation, largest first.
    reference_changed : bool
        Whether the reference text differs.
    """

    n_transitions: tuple[int, int]
    t_range: tuple[tuple[float, float], tuple[float, float]]
    temperatures_added: list[float] = field(default_factory=list)
    temperatures_removed: list[float] = field(default_factory=list)
    transitions_added: list[str] = field(default_factory=list)
    transitions_removed: list[str] = field(default_factory=list)
    n_rates_compared: int = 0
    n_temperatures_compared: int = 0
    n_rates_changed: int = 0
    n_rates_zero_changed: int = 0
    max_rate_change: float = 0.0
    max_rate_factor: float = 1.0
    max_rate_change_at: str = ""
    ratio: dict = field(default_factory=dict)
    ratio_by_temperature: list[dict] = field(default_factory=list)
    changed_transitions: list[dict] = field(default_factory=list)
    reference_changed: bool = False

    def __bool__(self) -> bool:
        return bool(self.n_transitions[0] != self.n_transitions[1] or self.temperatures_added
                    or self.temperatures_removed or self.transitions_added or self.transitions_removed
                    or self.n_rates_changed or self.reference_changed)


@dataclass
class LamdaDiff:
    """Result of :func:`compare_lamda`: what differs from ``a`` to ``b``.

    ``bool(diff)`` is True if anything differs; :meth:`summary` gives a readable report,
    :meth:`as_dict` a JSON-compatible one.

    Attributes
    ----------
    header : list of str
        Changes of molecule name, mass, dataset DOI, level type or level reference.
    level_matching : str
        How levels were matched: ``"quanta"``, ``"energy"`` or ``"index"``.
    n_levels, n_lines : tuple of int
        Counts in ``a`` and ``b``.
    levels_added, levels_removed : list of str
        Level labels only in ``b`` / only in ``a``.
    levels_changed : list of str
        Matched levels whose energy (beyond the tolerance) or weight differs.
    max_energy_change : float
        Largest energy change of a matched level [cm-1].
    lines_added, lines_removed : list of str
        Radiative transitions only in ``b`` / only in ``a``.
    n_a_changed : int
        Matched transitions whose A differs by more than ``rtol``.
    max_a_change : float
        Largest relative change of A.
    max_a_factor : float
        Largest deviation of A as a factor, ``max(b/a, a/b)``.
    n_freq_changed : int
        Matched transitions whose frequency differs by more than ``rtol``.
    partners_added, partners_removed : list of str
        Collision partners only in ``b`` / only in ``a``.
    partners : dict of str to PartnerDiff
        Differences per common partner (only partners with differences).
    rtol : float
        The relative tolerance used (see :func:`compare_lamda`).
    """

    header: list[str] = field(default_factory=list)
    level_matching: str = ""
    n_levels: tuple[int, int] = (0, 0)
    levels_added: list[str] = field(default_factory=list)
    levels_removed: list[str] = field(default_factory=list)
    levels_changed: list[str] = field(default_factory=list)
    max_energy_change: float = 0.0
    n_lines: tuple[int, int] = (0, 0)
    lines_added: list[str] = field(default_factory=list)
    lines_removed: list[str] = field(default_factory=list)
    n_a_changed: int = 0
    max_a_change: float = 0.0
    max_a_factor: float = 1.0
    n_freq_changed: int = 0
    partners_added: list[str] = field(default_factory=list)
    partners_removed: list[str] = field(default_factory=list)
    partners: dict[str, PartnerDiff] = field(default_factory=dict)
    rtol: float = 1e-6

    def __bool__(self) -> bool:
        return bool(self.header or self.n_levels[0] != self.n_levels[1] or self.levels_added
                    or self.levels_removed or self.levels_changed or self.n_lines[0] != self.n_lines[1]
                    or self.lines_added or self.lines_removed or self.n_a_changed or self.n_freq_changed
                    or self.partners_added or self.partners_removed or self.partners)

    def summary(self, max_items: int = 5) -> list[str]:
        """The differences as lines of text (empty if there are none).

        Parameters
        ----------
        max_items : int, optional
            How many added/removed items to name before "...". Default: 5.

        Returns
        -------
        list of str
            One line per difference (partner details indented by two blanks).
        """
        def items(xs):
            return ", ".join(xs[:max_items]) + (f", ... ({len(xs)} in all)" if len(xs) > max_items else "")

        out = list(self.header)
        if self.n_levels[0] != self.n_levels[1] or self.levels_added or self.levels_removed or self.levels_changed:
            out.append(f"levels: {self.n_levels[0]} -> {self.n_levels[1]} (matched by {self.level_matching})")
            if self.levels_added:
                out.append(f"  added: {items(self.levels_added)}")
            if self.levels_removed:
                out.append(f"  removed: {items(self.levels_removed)}")
            if self.levels_changed:
                out.append(f"  E or g changed: {items(self.levels_changed)} "
                           f"(max |dE| = {self.max_energy_change:.3g} cm-1)")
        if (self.n_lines[0] != self.n_lines[1] or self.lines_added or self.lines_removed
                or self.n_a_changed or self.n_freq_changed):
            out.append(f"radiative transitions: {self.n_lines[0]} -> {self.n_lines[1]}")
            if self.lines_added:
                out.append(f"  added: {items(self.lines_added)}")
            if self.lines_removed:
                out.append(f"  removed: {items(self.lines_removed)}")
            if self.n_a_changed:
                out.append(f"  A differs for {self.n_a_changed} by more than {self.rtol:g} (relative), "
                           f"up to a factor {self.max_a_factor:.3g}")
            if self.n_freq_changed:
                out.append(f"  frequency changed for {self.n_freq_changed}")
        for p in self.partners_added:
            out.append(f"new collision partner {p}")
        for p in self.partners_removed:
            out.append(f"collision partner {p} removed")
        for name, d in self.partners.items():
            (t0a, t1a), (t0b, t1b) = d.t_range
            out.append(f"{name}: {d.n_transitions[0]} -> {d.n_transitions[1]} transitions, "
                       f"T {t0a:g}-{t1a:g} K -> {t0b:g}-{t1b:g} K")
            if d.temperatures_added:
                out.append(f"  temperatures added: {items([f'{t:g}' for t in d.temperatures_added])}")
            if d.temperatures_removed:
                out.append(f"  temperatures removed: {items([f'{t:g}' for t in d.temperatures_removed])}")
            if d.transitions_added:
                out.append(f"  transitions added: {items(d.transitions_added)}")
            if d.transitions_removed:
                out.append(f"  transitions removed: {items(d.transitions_removed)}")
            if d.n_rates_changed:
                r = d.ratio
                where = f"{d.n_rates_compared} compared on {d.n_temperatures_compared} common temperatures"
                if r:
                    out.append(f"  rates b/a ({where}): median {r['median']:.3g}, "
                               f"90% within {r['p05']:.3g}-{r['p95']:.3g}")
                else:  # no pair with both rates > 0 (e.g. all old rates 0): no ratios
                    out.append(f"  rates b/a ({where}): no pair with both rates > 0")
                if len(d.ratio_by_temperature) > 1:
                    out.append("  by temperature (median [5%-95%]): " + "; ".join(
                        f"{x['temperature']:g} K {x['median']:.2f} [{x['p05']:.2f}-{x['p95']:.2f}]"
                        for x in d.ratio_by_temperature))
                n, z = d.n_rates_changed, d.n_rates_zero_changed
                line = f"  {n} rate{'s' if n != 1 else ''} differ{'' if n != 1 else 's'}"
                if n > z:
                    line += (f" by more than {self.rtol:g} (relative), up to a factor {d.max_rate_factor:.3g} "
                             f"({d.max_rate_change_at})")
                if z:
                    line += (f"{';' if n > z else ':'} {'all' if z == n else z} to or from a zero rate")
                out.append(line)
                out.append(f"  in {len(d.changed_transitions)} transition"
                           f"{'s' if len(d.changed_transitions) != 1 else ''}: " + items(
                               [f"{c['transition']} (b/a {c['ratio']:.3g} at {c['temperature']:g} K)"
                                if c["ratio"] is not None else
                                f"{c['transition']} ({c['rate_a']:.3g} -> {c['rate_b']:.3g} at "
                                f"{c['temperature']:g} K)" for c in d.changed_transitions]))
            if d.reference_changed:
                out.append("  reference changed")
        return out

    def as_dict(self) -> dict:
        """The differences as a JSON-compatible dict.

        Returns
        -------
        dict
            All fields of the dataclass (partners as dicts of :class:`PartnerDiff`
            fields), as written by ``astrolinedata compare --json``.
        """
        from dataclasses import asdict

        return asdict(self)


def _label(data: LamdaData, i: int) -> str:
    """Readable label of level index ``i`` (0-based): quanta, else the energy."""
    q = " ".join(data.level_quanta[i].split())
    return q if q else f"E={data.level_energy[i]:.6g}"


def _match_levels(a: LamdaData, b: LamdaData, match: str, atol: float, rtol_e: float) -> tuple[dict[int, int], str]:
    """Map level indices of ``a`` to those of ``b`` (0-based) and the method used."""
    if match in ("auto", "quanta"):
        ka = [" ".join(q.split()) for q in a.level_quanta]
        kb = [" ".join(q.split()) for q in b.level_quanta]
        unique = all(ka) and all(kb) and len(set(ka)) == len(ka) and len(set(kb)) == len(kb)
        if unique:
            ib = {k: i for i, k in enumerate(kb)}
            m = {i: ib[k] for i, k in enumerate(ka) if k in ib}
            if match == "quanta" or len(m) >= 0.5 * min(len(ka), len(kb)):
                return m, "quanta"
        elif match == "quanta":
            raise ValueError("level quanta are missing or not unique; use match='energy' or 'index'")
    if match in ("auto", "energy"):
        m: dict[int, int] = {}
        used: set[int] = set()
        order = np.argsort(b.level_energy, kind="stable")
        eb = b.level_energy[order]
        for i in range(a.n_levels):
            e = a.level_energy[i]
            tol = atol + rtol_e * abs(e)
            lo, hi = np.searchsorted(eb, e - tol), np.searchsorted(eb, e + tol, side="right")
            cands = [int(order[k]) for k in range(lo, hi)
                     if int(order[k]) not in used and b.level_g[order[k]] == a.level_g[i]]
            if cands:
                j = min(cands, key=lambda k: abs(b.level_energy[k] - e))
                m[i] = j
                used.add(j)
        return m, "energy"
    if match == "index":
        return {i: i for i in range(min(a.n_levels, b.n_levels))}, "index"
    raise ValueError(f"match must be 'auto', 'quanta', 'energy' or 'index', not {match!r}")


def _compare_rates(pd: PartnerDiff, ra: np.ndarray, rb: np.ndarray, labels: list[str],
                   temps: list[float], rtol: float) -> None:
    """Fill the rate fields of ``pd`` from matched rates ``ra``, ``rb`` (transitions x T).

    Ratios and factors are only defined where both rates are positive. A change to or
    from a zero rate is counted separately (``n_rates_zero_changed``) and listed with
    its two values; the largest deviation (``max_rate_factor``, ``max_rate_change``,
    ``max_rate_change_at``) refers to one and the same rate with both values positive.
    """
    pos = (ra > 0) & (rb > 0)
    q = np.where(pos, rb / np.where(pos, ra, 1.0), np.nan)  # b/a, NaN where undefined
    factor = np.where(pos, np.maximum(q, 1.0 / np.where(pos, q, 1.0)), 1.0)
    # a change: relative to a where both are positive; any difference where one is 0
    changed = np.where(pos, np.abs(q - 1.0) > rtol, ra != rb)
    zero_changed = changed & ~pos
    pd.n_rates_compared = int(ra.size)
    pd.n_temperatures_compared = len(temps)
    pd.n_rates_changed = int(changed.sum())
    pd.n_rates_zero_changed = int(zero_changed.sum())
    if pos.any():
        pd.ratio = {"median": float(np.median(q[pos])), "p05": float(np.percentile(q[pos], 5)),
                    "p95": float(np.percentile(q[pos], 95))}
    for j, t in enumerate(temps):
        col = pos[:, j]
        if col.any():
            pd.ratio_by_temperature.append({
                "temperature": float(t), "median": float(np.median(q[col, j])),
                "p05": float(np.percentile(q[col, j], 5)), "p95": float(np.percentile(q[col, j], 95)),
                "max_factor": float(factor[col, j].max())})
    if not pd.n_rates_changed:
        return
    pos_changed = changed & pos
    if pos_changed.any():
        k, j = np.unravel_index(int(np.argmax(np.where(pos_changed, factor, 0.0))), q.shape)
        pd.max_rate_factor = float(factor[k, j])
        pd.max_rate_change = float(abs(q[k, j] - 1.0))
        pd.max_rate_change_at = f"{labels[k]} at {temps[j]:g} K"
    rows = []
    for k in np.flatnonzero(changed.any(axis=1)):
        if zero_changed[k].any():  # appearing or vanishing rates first, with their values
            j = int(np.flatnonzero(zero_changed[k])[0])
            rows.append((np.inf, {"transition": labels[k], "ratio": None, "temperature": float(temps[j]),
                                  "rate_a": float(ra[k, j]), "rate_b": float(rb[k, j]),
                                  "n_changed": int(changed[k].sum())}))
        else:
            j = int(np.argmax(np.where(pos_changed[k], factor[k], 0.0)))
            rows.append((float(factor[k, j]), {"transition": labels[k], "ratio": float(q[k, j]),
                                               "temperature": float(temps[j]), "rate_a": float(ra[k, j]),
                                               "rate_b": float(rb[k, j]), "n_changed": int(changed[k].sum())}))
    rows.sort(key=lambda r: -r[0])
    pd.changed_transitions = [r for _, r in rows]


def compare_lamda(
    a: LamdaData | str | os.PathLike,
    b: LamdaData | str | os.PathLike,
    match: str = "auto",
    rtol: float = 1e-6,
    atol: float = 1e-3,
) -> LamdaDiff:
    """Compare two LAMDA data sets: what differs from ``a`` to ``b``.

    Levels are matched first; radiative and collisional transitions are then matched
    through their levels, so that inserted or removed levels (renumbering) do not show
    up as changes of all later entries.

    Parameters
    ----------
    a, b : LamdaData, str or os.PathLike
        The data sets or files (read with :func:`read_lamda`).
    match : str, optional
        How levels are matched:

        * ``"quanta"``: by the quantum-number text (whitespace normalised), which must
          be present and unique in both;
        * ``"energy"``: by energy (within ``atol`` + 1e-5 * E) and equal weight g;
        * ``"index"``: by level number;
        * ``"auto"`` (default): by quanta if they are unique in both and at least half
          of the levels match that way (same notation), otherwise by energy.
    rtol : float, optional
        Relative change of A, frequency or a rate coefficient that counts as a change.
        Default: 1e-6 (only real changes, not rounding).
    atol : float, optional
        Energy tolerance [cm-1] for matching by energy; energies of matched levels that
        differ by more than ``rtol`` (relative) are reported as changed. Default: 1e-3.

    Returns
    -------
    LamdaDiff
        The differences.

    Raises
    ------
    ValueError
        If a file cannot be read (:func:`read_lamda`), a transition refers to a level
        outside 1..NLEV, or ``match`` is unknown or cannot be used.
    """
    a = a if isinstance(a, LamdaData) else read_lamda(a)
    b = b if isinstance(b, LamdaData) else read_lamda(b)
    _check_data_levels(a)
    _check_data_levels(b)
    d = LamdaDiff(n_levels=(a.n_levels, b.n_levels), n_lines=(a.n_lines, b.n_lines), rtol=rtol)
    for attr, what in (("molecule", "molecule"), ("mass", "mass"), ("dataset_doi", "dataset DOI"),
                       ("level_type", "level type"), ("level_reference", "level reference")):
        va, vb = getattr(a, attr), getattr(b, attr)
        if va != vb:
            d.header.append(f"{what}: {va!r} -> {vb!r}")

    lev, d.level_matching = _match_levels(a, b, match, atol, 1e-5)
    matched_b = set(lev.values())
    d.levels_removed = [_label(a, i) for i in range(a.n_levels) if i not in lev]
    d.levels_added = [_label(b, j) for j in range(b.n_levels) if j not in matched_b]
    for i, j in lev.items():
        de = abs(b.level_energy[j] - a.level_energy[i])
        e_changed = de > rtol * max(abs(a.level_energy[i]), 1.0)
        if e_changed or b.level_g[j] != a.level_g[i]:
            d.levels_changed.append(_label(a, i))
            d.max_energy_change = max(d.max_energy_change, float(de))

    def tlabel(data, u, l):  # 1-based level numbers
        return f"{_label(data, u - 1)} -> {_label(data, l - 1)}"

    def key_map(data, ups, lows, mapping=None):
        """{(u, l, n) in b numbering (1-based): row} for the transitions of ``data``.

        ``n`` counts repeated (u, l) pairs (some files list a transition twice), so that
        the n-th occurrence in ``a`` is compared with the n-th in ``b``.
        """
        out = {}
        seen: dict[tuple[int, int], int] = {}
        for k, (u, l) in enumerate(zip(ups, lows)):
            if mapping is None:
                key = (int(u), int(l))
            elif (u - 1) in mapping and (l - 1) in mapping:
                key = (mapping[u - 1] + 1, mapping[l - 1] + 1)
            else:
                continue
            n = seen.get(key, 0)
            seen[key] = n + 1
            out[(*key, n)] = k
        return out

    la = key_map(a, a.line_up, a.line_low, lev)
    lb = key_map(b, b.line_up, b.line_low)
    kept = {v for key, v in la.items() if key in lb}
    d.lines_removed = [tlabel(a, int(a.line_up[k]), int(a.line_low[k])) for k in range(a.n_lines) if k not in kept]
    d.lines_added = [tlabel(b, *key[:2]) for key in lb if key not in la]
    for key, ka in la.items():
        kb = lb.get(key)
        if kb is None:
            continue
        ra = abs(b.line_a[kb] - a.line_a[ka]) / max(abs(a.line_a[ka]), 1e-300)
        if ra > rtol:
            d.n_a_changed += 1
            d.max_a_change = max(d.max_a_change, float(ra))
            if a.line_a[ka] > 0 and b.line_a[kb] > 0:
                q = b.line_a[kb] / a.line_a[ka]
                d.max_a_factor = max(d.max_a_factor, float(max(q, 1 / q)))
        fa, fb = a.line_freq[ka], b.line_freq[kb]
        if math.isfinite(fa) and math.isfinite(fb) and abs(fb - fa) > rtol * abs(fa):
            d.n_freq_changed += 1

    names_a, names_b = a.partners, b.partners
    d.partners_added = [p for p in names_b if p not in names_a]
    d.partners_removed = [p for p in names_a if p not in names_b]
    for p in names_a:
        if p not in names_b:
            continue
        ca, cb = a.partner(p), b.partner(p)
        pd = PartnerDiff((ca.n_transitions, cb.n_transitions),
                         ((float(ca.temperatures[0]), float(ca.temperatures[-1])),
                          (float(cb.temperatures[0]), float(cb.temperatures[-1]))),
                         reference_changed=ca.reference != cb.reference)
        ta = {round(float(t), 6): i for i, t in enumerate(ca.temperatures)}
        tb = {round(float(t), 6): i for i, t in enumerate(cb.temperatures)}
        pd.temperatures_added = [t for t in tb if t not in ta]
        pd.temperatures_removed = [t for t in ta if t not in tb]
        common_t = [t for t in ta if t in tb]
        xa = key_map(a, ca.up, ca.low, lev)
        xb = key_map(b, cb.up, cb.low)
        kept = {v for key, v in xa.items() if key in xb}
        pd.transitions_removed = [tlabel(a, int(ca.up[k]), int(ca.low[k])) for k in range(ca.n_transitions)
                                  if k not in kept]
        pd.transitions_added = [tlabel(b, *key[:2]) for key in xb if key not in xa]
        if common_t:
            ia = [ta[t] for t in common_t]
            ib = [tb[t] for t in common_t]
            pairs = [(xa[key], xb[key], key) for key in xa if key in xb]
            if pairs:
                _compare_rates(pd, ca.rates[[p_[0] for p_ in pairs]][:, ia],
                               cb.rates[[p_[1] for p_ in pairs]][:, ib],
                               [tlabel(b, *p_[2][:2]) for p_ in pairs], common_t, rtol)
        if pd:
            d.partners[p] = pd
    return d


# ------------------------------------------------------------------- combining
#: Default tolerances for matching levels in :func:`add_partner`: energy within
#: ``ADD_PARTNER_ATOL`` [cm-1] + ``ADD_PARTNER_RTOL_E`` * E. Looser than in
#: :func:`compare_lamda`, because different sources give the same level with slightly
#: different energies (O I 3P1: LAMDA 158.2687, CHIANTI 158.265 cm-1).
ADD_PARTNER_ATOL = 0.1
#: See :data:`ADD_PARTNER_ATOL`.
ADD_PARTNER_RTOL_E = 1e-4


@dataclass
class AddedPartner:
    """What :func:`add_partner` did (also written to the metadata).

    Attributes
    ----------
    partner : str
        Canonical name of the partner added.
    partner_id : int
        Its LAMDA ID.
    level_matching : str
        How the levels were matched: ``"quanta"``, ``"energy"`` or ``"index"``.
    level_map : dict of int to int
        Level number in the source -> level number in the target (1-based), for the
        levels used by the added transitions.
    n_transitions : int
        Number of collisional transitions added.
    n_dropped : int
        Transitions of the source not added, because a level is not in the target.
    max_energy_difference : float
        Largest energy difference [cm-1] between matched levels used.
    reference : str
        Reference of the partner in the source.
    source : str
        Description of the source (``source_label``, the source's ``!SOURCE:`` text, or
        its molecule name).
    """

    partner: str
    partner_id: int
    level_matching: str
    level_map: dict[int, int]
    n_transitions: int
    n_dropped: int
    max_energy_difference: float
    reference: str
    source: str

    def as_dict(self) -> dict:
        """The record as a JSON-compatible dict (``level_map`` keys as strings)."""
        d = asdict(self)
        d["level_map"] = {str(k): v for k, v in self.level_map.items()}
        return d


def add_partner(
    target: LamdaData,
    source: LamdaData,
    partner: str,
    *,
    match: str = "auto",
    atol: float = ADD_PARTNER_ATOL,
    rtol_e: float = ADD_PARTNER_RTOL_E,
    replace_existing: bool = False,
    source_label: str | None = None,
) -> tuple[LamdaData, AddedPartner]:
    """Add the collision rates of one partner from another data set of the same species.

    For example the electron rates of a CHIANTI conversion to a LAMDA file that has
    none. The levels of ``source`` are matched to those of ``target``; the collisional
    transitions between matched levels are added with the level numbers of ``target``.
    Temperatures and rate coefficients are copied unchanged. A note line records where
    the partner comes from.

    Parameters
    ----------
    target : LamdaData
        The data set to extend (not changed).
    source : LamdaData
        The data set with the partner.
    partner : str
        Partner name (any spelling of :func:`partner_name`, e.g. ``"e"``, ``"pH2"``).
    match : str, optional
        How levels are matched, as in :func:`compare_lamda`: ``"auto"`` (default: by
        quanta if they are unique in both and at least half of the levels match, else
        by energy), ``"quanta"``, ``"energy"`` (within ``atol + rtol_e * E`` and equal
        weight g) or ``"index"``.
    atol : float, optional
        Energy tolerance [cm-1] (default :data:`ADD_PARTNER_ATOL`).
    rtol_e : float, optional
        Relative energy tolerance (default :data:`ADD_PARTNER_RTOL_E`).
    replace_existing : bool, optional
        Replace the partner if ``target`` has it already (default: error).
    source_label : str or None, optional
        Description of the source for the note and :attr:`AddedPartner.source`.
        Default: the source's ``source`` text, else its molecule name.

    Returns
    -------
    data : LamdaData
        A copy of ``target`` with the partner appended (or replaced in place) and a
        note line.
    added : AddedPartner
        What was added.

    Raises
    ------
    ValueError
        If ``source`` has no such partner, ``target`` has it and ``replace_existing`` is
        False, no transition of the partner connects two matched levels, a matched level
        has another weight g, or a transition would point from the lower to the higher
        energy in ``target`` (the two data sets order these levels differently).
    """
    key = partner_name(partner) or partner
    if key in target.partners and not replace_existing:
        raise ValueError(f"{target.molecule} already has collision partner {key} (use replace_existing)")
    try:
        cs = source.partner(key)
    except KeyError as exc:
        raise ValueError(exc.args[0]) from None
    if source.molecule != target.molecule:
        logger.warning("adding %s rates of %r to %r: the molecule names differ", key, source.molecule,
                       target.molecule)
    if key in ("H2", "p-H2", "o-H2"):
        other = {"H2": ("p-H2", "o-H2")}.get(key, ("H2",))
        if any(p in target.partners for p in other):
            logger.warning("%s: adding %s next to %s; a code may count H2 collisions twice",
                           target.molecule, key, "/".join(p for p in other if p in target.partners))
    level_map, how = _match_levels(source, target, match, atol, rtol_e)
    rows, used = [], set()
    for k, (u, lo) in enumerate(zip(cs.up, cs.low)):
        iu, il = level_map.get(int(u) - 1), level_map.get(int(lo) - 1)
        if iu is None or il is None:
            continue
        for i_src, i_tgt in ((int(u) - 1, iu), (int(lo) - 1, il)):
            if source.level_g[i_src] != target.level_g[i_tgt]:
                raise ValueError(f"level {i_src + 1} of the source (g={source.level_g[i_src]:g}) matched "
                                 f"level {i_tgt + 1} of the target (g={target.level_g[i_tgt]:g})")
        if target.level_energy[iu] < target.level_energy[il]:
            raise ValueError(f"{key} transition {u}->{lo} of the source would go from target level "
                             f"{iu + 1} to the higher level {il + 1}; the data sets order these levels differently")
        rows.append((k, iu + 1, il + 1))
        used.update(((int(u) - 1, iu), (int(lo) - 1, il)))
    if not rows:
        raise ValueError(f"no {key} transition of the source connects two levels of the target "
                         f"(levels matched by {how}: {len(level_map)})")
    idx = [k for k, _, _ in rows]
    new = CollisionSet(
        partner=key,
        partner_id=PARTNER_IDS.get(key, cs.partner_id),
        temperatures=np.array(cs.temperatures, dtype=float),
        up=np.array([u for _, u, _ in rows], dtype=int),
        low=np.array([lo for _, _, lo in rows], dtype=int),
        rates=np.array(cs.rates[idx], dtype=float),
        reference=cs.reference,
        text=cs.text,
    )
    label = source_label or source.source or source.molecule
    max_de = max(abs(float(source.level_energy[i] - target.level_energy[j])) for i, j in used)
    added = AddedPartner(
        partner=key, partner_id=new.partner_id, level_matching=how,
        level_map={i + 1: j + 1 for i, j in sorted(used)}, n_transitions=len(rows),
        n_dropped=cs.n_transitions - len(rows), max_energy_difference=max_de,
        reference=cs.reference, source=label,
    )
    if key in target.partners:
        collisions = [new if c.partner == key else c for c in target.collisions]
    else:
        collisions = [*target.collisions, new]
    note = (f"! Collision partner {key} added from {label}: {added.n_transitions} of {cs.n_transitions} "
            f"transitions, levels matched by {how} (max |dE| {max_de:.3g} cm-1)")
    return replace(target, collisions=collisions, notes=[*target.notes, note]), added
