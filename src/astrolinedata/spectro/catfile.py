"""The catalogue format of JPL and CDMS (``c<tag>.cat``) -> levels, lines, LAMDA data.

One line per transition, in fixed columns (Pickett et al. 1998, JPL ``catdoc.pdf``)::

    FREQ  ERR  LGINT  DR  ELO  GUP  TAG  QNFMT  QN'  QN"
    F13.4 F8.4 F8.4   I2  F10.4 I3  I7   I4     6I2  6I2

``FREQ`` [MHz], ``LGINT`` = log10 of the intensity at 300 K [nm2 MHz], ``ELO`` = lower
state energy [cm-1], ``GUP`` = upper state degeneracy, ``QNFMT`` = Q*100 + H*10 + NQN:
NQN quantum numbers per state; the bits of H mark the half-integer quantum numbers
(bit 0: the last one, bit 1: the one before, bit 2: the one before that), which are
written as the value + 1/2. A quantum number of two characters is coded with a letter
above 99 (``A0`` = 100, ``B5`` = 115) and below -9 (``a0`` = -10, ``b5`` = -25); this
coding is the SPCAT/CDMS convention, not described in ``catdoc.pdf``.

The catalogue has no level list. The levels are taken from the lines: the energy of a
lower state is ``ELO``, of an upper state ``ELO + FREQ/c``; the weight of an upper state
is ``GUP``. The weight of a state that is only a lower state follows from a line to it:
a radiative transition does not change the nuclear-spin symmetry, so lower and upper
state have the same spin factor ``g / (2F + 1)``, where F is the quantum number that
gives the degeneracy (:func:`degeneracy_position`, the rule of ``catdoc.pdf``).

The Einstein A coefficients follow from the intensities with the partition function at
300 K of the catalogue entry (Pickett et al. 1998, Eq. 7 of the CDMS documentation)::

    A = 2.7964e-16 I(300 K) nu^2 Q(300 K) / g_u / (exp(-E_l/kT) - exp(-E_u/kT))

with nu in MHz, I in nm2 MHz. Some JPL entries are computed with a unit dipole moment;
then all A scale with ``(mu / 1 D)**2`` (``dipole_factor``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from pylamda import LamdaData

#: Second radiation constant hc/k [cm K].
C2 = 1.4387769
#: MHz per cm-1 (speed of light [cm/s] / 1e6).
MHZ_PER_CM = 29979.2458
#: Temperature of the catalogue intensities [K].
T_REF = 300.0
#: Constant of the A-from-intensity conversion (nu in MHz, I in nm2 MHz).
A_CONSTANT = 2.7964e-16


@dataclass(frozen=True)
class CatLine:
    """One line of a catalogue file.

    Attributes
    ----------
    freq : float
        Frequency [MHz].
    err : float
        Uncertainty of the frequency [MHz].
    lgint : float
        log10 intensity at 300 K [nm2 MHz].
    elo : float
        Lower state energy [cm-1].
    gup : int
        Upper state degeneracy.
    tag : int
        Species tag (negative: experimental frequency).
    qnfmt : int
        Quantum number format Q*100 + H*10 + NQN.
    up, low : tuple of float
        Quantum numbers of the upper and lower state (half-integers decoded).
    """

    freq: float
    err: float
    lgint: float
    elo: float
    gup: int
    tag: int
    qnfmt: int
    up: tuple[float, ...]
    low: tuple[float, ...]

    @property
    def eup(self) -> float:
        """float: Upper state energy [cm-1]."""
        return self.elo + self.freq / MHZ_PER_CM


def decode_qn(field: str) -> int | None:
    """Decode one two-character quantum number field.

    Parameters
    ----------
    field : str
        Two characters, e.g. ``" 5"``, ``"12"``, ``"-3"``, ``"A0"`` (100), ``"a5"`` (-15).

    Returns
    -------
    int or None
        The value; None for a blank field.

    Raises
    ------
    ValueError
        If the field cannot be decoded.
    """
    s = field.strip()
    if not s:
        return None
    if s[0].isalpha():
        if len(s) != 2 or not s[1].isdigit():
            raise ValueError(f"bad quantum number field {field!r}")
        if s[0].isupper():
            return (10 + ord(s[0]) - ord("A")) * 10 + int(s[1])
        return -((1 + ord(s[0]) - ord("a")) * 10 + int(s[1]))
    return int(s)


def _quanta(text: str, qnfmt: int) -> tuple[float, ...]:
    nqn = qnfmt % 10
    half = (qnfmt // 10) % 10
    values = []
    for i in range(nqn):
        v = decode_qn(text[2 * i: 2 * i + 2])
        if v is None:
            raise ValueError(f"missing quantum number {i + 1} of {nqn} in {text!r}")
        pos_from_end = nqn - 1 - i
        values.append(v - 0.5 if pos_from_end < 3 and half & (1 << pos_from_end) else float(v))
    return tuple(values)


def read_cat(text: str) -> list[CatLine]:
    """Read a catalogue file (``c<tag>.cat``).

    Parameters
    ----------
    text : str
        Content of the file.

    Returns
    -------
    list of CatLine
        The lines, in file order.

    Raises
    ------
    ValueError
        If a line cannot be read.
    """
    out = []
    for n, row in enumerate(text.splitlines(), 1):
        if not row.strip():
            continue
        try:
            qnfmt = int(row[51:55])
            out.append(CatLine(
                freq=float(row[0:13]), err=float(row[13:21]), lgint=float(row[21:29]),
                elo=float(row[31:41]), gup=int(row[41:44]), tag=int(row[44:51]), qnfmt=qnfmt,
                up=_quanta(row[55:67].ljust(12), qnfmt), low=_quanta(row[67:79].ljust(12), qnfmt),
            ))
        except ValueError as exc:
            raise ValueError(f"catalogue line {n}: {exc}: {row!r}") from None
    return out


@dataclass
class Levels:
    """Levels derived from catalogue lines (see :func:`build_levels`).

    Attributes
    ----------
    quanta : list of tuple
        Quantum numbers per level, ordered by energy.
    energy : numpy.ndarray
        Energies [cm-1].
    g : numpy.ndarray
        Statistical weights.
    index : dict
        Level number (0-based) per quantum number tuple.
    """

    quanta: list[tuple[float, ...]]
    energy: np.ndarray
    g: np.ndarray
    index: dict[tuple[float, ...], int]


def degeneracy_position(qnfmt: int) -> int:
    """Position (0-based) of the quantum number that gives the degeneracy.

    JPL ``catdoc.pdf``, Sect. 5: ``MOD(Q, 5)`` is the number of primary quantum numbers;
    if NQN is larger, the degeneracy is derived from the last quantum number, otherwise
    from the first.

    Parameters
    ----------
    qnfmt : int
        Quantum number format Q*100 + H*10 + NQN.

    Returns
    -------
    int
        ``NQN - 1`` or 0.
    """
    q, nqn = qnfmt // 100, qnfmt % 10
    return nqn - 1 if nqn > q % 5 else 0


#: Names of the quantum numbers (in the order of the catalogue) per QNFMT, for linear
#: molecules only. A format that is not listed has no names (:func:`quanta_names`).
#:
#: Source: Pickett et al. (1998, JQSRT 60, 883), JPL ``catdoc.pdf`` (``catintro.pdf``),
#: Sect. 5, Table 1: Q = 1 (linear, Sigma) has the order ``N, (J), (F1), (F2), (F)``;
#: NQN is the number of quantum numbers, H the half-integer flags. The CDMS description
#: (https://cdms.astro.uni-koeln.de/classic/predictions/description.html) says that
#: ``J = N`` for singlet molecules and that the order is "J (or N); ...; F1 ... F".
#:
#: - 101: one quantum number, no half-integer: ``J`` (singlet, J = N; e.g. CO, tag 28503).
#: - 112: two quantum numbers, the last (J = N +- 1/2) half-integer: ``N, J`` (e.g. CO+,
#:   tag 28513). A molecule with a singlet ground state and one nucleus of half-integer
#:   spin (``J, F``) also has 112; the name table cannot tell these apart.
#:
#: Hyperfine formats (NQN >= 3) are not listed: the last quantum number can be F1 or F
#: depending on the number of nuclear spins, and Table 1 does not say which.
QNFMT_NAMES: dict[int, tuple[str, ...]] = {
    101: ("J",),
    112: ("N", "J"),
}


def quanta_names(qnfmt: int) -> tuple[str, ...] | None:
    """Names of the quantum numbers of a catalogue format.

    Parameters
    ----------
    qnfmt : int
        Quantum number format Q*100 + H*10 + NQN.

    Returns
    -------
    tuple of str or None
        The names in the order of the catalogue (``("N", "J")``); None if the format
        is not in :data:`QNFMT_NAMES`.
    """
    return QNFMT_NAMES.get(qnfmt)


def build_levels(lines: list[CatLine], tol: float = 0.01) -> Levels:
    """Build the level list of a catalogue entry from its lines.

    Parameters
    ----------
    lines : list of CatLine
        All lines of the entry (one quantum number format).
    tol : float, optional
        Largest difference [cm-1] between the energies of one state from different
        lines.

    Returns
    -------
    Levels
        The levels, ordered by energy (then quantum numbers).

    Raises
    ------
    ValueError
        If the entry mixes quantum number formats (e.g. hyperfine structure for some
        levels only), the energies of one state disagree, or the weights cannot be
        derived.
    """
    if not lines:
        raise ValueError("no lines")
    formats = {ln.qnfmt % 10 for ln in lines}
    if len(formats) > 1:
        raise ValueError(f"the entry mixes quantum number formats (number of quantum numbers: "
                         f"{sorted(formats)}), e.g. hyperfine structure for some levels only; not supported")
    energy: dict[tuple, float] = {}
    for ln in lines:  # lower states: ELO as given
        _set_energy(energy, ln.low, ln.elo, tol)
    for ln in lines:
        if ln.up not in energy:
            energy[ln.up] = ln.eup
        elif abs(energy[ln.up] - ln.eup) > tol:
            raise ValueError(f"state {ln.up}: energy {energy[ln.up]} and {ln.eup} cm-1")
    weight: dict[tuple, float] = {}
    for ln in lines:
        if ln.up in weight and weight[ln.up] != ln.gup:
            raise ValueError(f"state {ln.up}: degeneracy {weight[ln.up]} and {ln.gup}")
        weight[ln.up] = float(ln.gup)
    for ln in lines:  # states that are only lower states: same spin factor as the upper state
        if ln.low in weight:
            continue
        k = degeneracy_position(ln.qnfmt)
        factor = ln.gup / (2 * ln.up[k] + 1)
        g = factor * (2 * ln.low[k] + 1)
        if abs(g - round(g)) > 1e-6 or round(g) < 1:
            raise ValueError(f"cannot derive the weight of state {ln.low} (GUP {ln.gup} of {ln.up})")
        weight[ln.low] = float(round(g))
    quanta = sorted(energy, key=lambda q: (energy[q], q))
    return Levels(
        quanta=quanta,
        energy=np.array([round(energy[q], 6) for q in quanta]),
        g=np.array([weight[q] for q in quanta]),
        index={q: i for i, q in enumerate(quanta)},
    )


def _set_energy(energy: dict, state: tuple, value: float, tol: float) -> None:
    if state in energy and abs(energy[state] - value) > tol:
        raise ValueError(f"state {state}: lower state energy {energy[state]} and {value} cm-1")
    energy.setdefault(state, value)


def einstein_a(line: CatLine, q300: float, dipole_factor: float = 1.0) -> float:
    """Einstein A coefficient of a catalogue line.

    Parameters
    ----------
    line : CatLine
        The line.
    q300 : float
        Partition function at 300 K of the catalogue entry (the one used for LGINT).
    dipole_factor : float, optional
        Factor for all A, ``(mu_true / mu_catalogue)**2`` (default 1).

    Returns
    -------
    float
        A [s-1].
    """
    boltz = math.exp(-C2 * line.elo / T_REF) - math.exp(-C2 * line.eup / T_REF)
    return A_CONSTANT * 10.0**line.lgint * line.freq**2 * q300 / line.gup / boltz * dipole_factor


def quanta_label(quanta: tuple[float, ...]) -> str:
    """Level label from quantum numbers: values joined by ``_`` (``(1, 1.5)`` -> ``"1_1.5"``)."""
    return "_".join(str(int(q)) if float(q).is_integer() else f"{q:g}" for q in quanta)


def cat_to_lamda(
    lines: list[CatLine],
    molecule: str,
    mass: float,
    q300: float,
    dipole_factor: float = 1.0,
    e_max: float | None = None,
) -> LamdaData:
    """Convert the lines of a catalogue entry to LAMDA data without collision partners.

    Parameters
    ----------
    lines : list of CatLine
        All lines of the entry.
    molecule : str
        Molecule name for line 2 of the LAMDA file.
    mass : float
        Molecular weight [amu].
    q300 : float
        Partition function at 300 K of the entry.
    dipole_factor : float, optional
        Factor for all A (see :func:`einstein_a`).
    e_max : float or None, optional
        Highest level energy [cm-1]; lines to higher levels are dropped.

    Returns
    -------
    pylamda.LamdaData
        Levels (energy order, labels from the quantum numbers), lines (A from the
        intensities, frequency from the catalogue) and no collision partners.

    Raises
    ------
    ValueError
        As :func:`build_levels`, or if fewer than 2 levels are left.
    """
    if e_max is not None:
        lines = [ln for ln in lines if ln.eup <= e_max]
    if not lines:
        raise ValueError("no lines left" + (f" below {e_max} cm-1" if e_max is not None else ""))
    levels = build_levels(lines)
    order = sorted(range(len(lines)), key=lambda i: (levels.index[lines[i].up], levels.index[lines[i].low]))
    sel = [lines[i] for i in order]
    return LamdaData(
        molecule=molecule,
        mass=mass,
        level_energy=levels.energy,
        level_g=levels.g,
        level_quanta=[quanta_label(q) for q in levels.quanta],
        line_up=np.array([levels.index[ln.up] + 1 for ln in sel]),
        line_low=np.array([levels.index[ln.low] + 1 for ln in sel]),
        line_a=np.array([float(f"{einstein_a(ln, q300, dipole_factor):.4e}") for ln in sel]),
        line_freq=np.array([round(ln.freq / 1000.0, 7) for ln in sel]),
        line_eup=np.array([round(C2 * levels.energy[levels.index[ln.up]], 3) for ln in sel]),
        collisions=[],
    )
