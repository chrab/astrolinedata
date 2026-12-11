"""Readers for the BASECOL text files of a collision set.

BASECOL gives each set three texts: the rate coefficients (``rates.txt``) and the level
tables of the target and of the collider (``levels_target.txt``, ``levels_collider.txt``).
The readers are pure functions of the text; they raise ``ValueError`` with the line number
for input that does not match the layout.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np


@dataclass
class BasecolLevels:
    """Level table of a BASECOL set.

    Attributes
    ----------
    names : tuple of str
        Names of the quantum numbers (columns after ``Energy``), e.g. ``("J", "F")``.
    energy : numpy.ndarray
        Level energies [cm-1], float64, one per level (BASECOL level ``i`` is index ``i - 1``).
    quanta : list of tuple of float
        Quantum numbers of each level, in the order of ``names``. Half-integers are allowed.
    """

    names: tuple[str, ...]
    energy: np.ndarray
    quanta: list[tuple[float, ...]]


@dataclass
class BasecolRates:
    """Rate coefficients of a BASECOL set.

    Attributes
    ----------
    temperatures : numpy.ndarray
        Kinetic temperatures [K], shape ``(n_temperatures,)``.
    initial, final : numpy.ndarray
        BASECOL level numbers (1-based) of the target, int64, shape ``(n_transitions,)``.
    collider_initial, collider_final : numpy.ndarray
        BASECOL level numbers (1-based) of the collider, int64, shape ``(n_transitions,)``.
    rates : numpy.ndarray
        Rate coefficients [cm3 s-1], float64, shape ``(n_transitions, n_temperatures)``.
    digits : int
        Significant digits of the rates as BASECOL writes them (the largest count of all
        rate values of the file, see :func:`significant_digits`).
    """

    temperatures: np.ndarray
    initial: np.ndarray
    final: np.ndarray
    collider_initial: np.ndarray
    collider_final: np.ndarray
    rates: np.ndarray
    digits: int


def read_levels_text(text: str) -> BasecolLevels:
    """Parse a BASECOL level table.

    The table starts at the line ``Level Energy <names...>``; each following non-empty
    line is ``<number> <energy> <quantum numbers...>``. Level numbers must be 1..n in order.

    Parameters
    ----------
    text : str
        Content of a BASECOL level file.

    Returns
    -------
    BasecolLevels
        Names of the quantum numbers, energies [cm-1] and quantum numbers.

    Raises
    ------
    ValueError
        If the header is missing, or a row is malformed, incomplete or out of order
        (the message names the line number).
    """
    lines = text.splitlines()
    head = next((i for i, ln in enumerate(lines) if ln.split()[:2] == ["Level", "Energy"]), None)
    if head is None:
        raise ValueError("BASECOL levels: header line 'Level Energy ...' not found")
    names = tuple(lines[head].split()[2:])
    energy: list[float] = []
    quanta: list[tuple[float, ...]] = []
    for i in range(head + 1, len(lines)):
        fields = lines[i].split()
        if not fields:
            continue
        lineno = i + 1
        if len(fields) != 2 + len(names):
            raise ValueError(
                f"BASECOL levels line {lineno}: expected {2 + len(names)} columns, found {len(fields)}"
            )
        try:
            number = int(fields[0])
            values = [float(f) for f in fields[1:]]
        except ValueError as exc:
            raise ValueError(f"BASECOL levels line {lineno}: bad number in {lines[i].strip()!r}") from exc
        if number != len(energy) + 1:
            raise ValueError(f"BASECOL levels line {lineno}: level {number} found, expected {len(energy) + 1}")
        energy.append(values[0])
        quanta.append(tuple(values[1:]))
    return BasecolLevels(names=names, energy=np.array(energy, dtype=np.float64), quanta=quanta)


_MANTISSA = re.compile(r"[+-]?(\d*)\.?(\d*)(?:[eEdD][+-]?\d+)?")


def significant_digits(token: str) -> int:
    """Number of significant digits of a number as written.

    Leading zeros of the mantissa do not count, trailing zeros do (``"3.8937e-06"`` -> 5,
    ``"1.50e-06"`` -> 3, ``"0.00123"`` -> 3). A zero counts all its mantissa digits
    (``"0.0000e+00"`` -> 5).

    Parameters
    ----------
    token : str
        The number as text.

    Returns
    -------
    int
        The number of digits; 0 if ``token`` is not a number.
    """
    m = _MANTISSA.fullmatch(token)
    if not m or not (m.group(1) or m.group(2)):
        return 0
    digits = (m.group(1) or "") + (m.group(2) or "")
    return len(digits.lstrip("0")) or len(digits)


def _header_int(lines: list[str], key: str) -> int:
    """Return the integer on the next non-empty line after the first header line ``key``."""
    for i, line in enumerate(lines):
        if line.strip().lower().startswith(key):
            for j in range(i + 1, len(lines)):
                if lines[j].strip():
                    try:
                        return int(lines[j].split()[0])
                    except ValueError as exc:
                        raise ValueError(f"BASECOL rates line {j + 1}: bad value after {key!r}") from exc
            break
    raise ValueError(f"BASECOL rates: header entry {key!r} not found")


def read_rates_text(text: str) -> BasecolRates:
    """Parse a BASECOL rate file.

    After the ``order :`` line come the temperature row and then one row per transition:
    ``i f ic fc k(T1) k(T2) ...``. The numbers of temperatures and transitions must match the
    header entries ``number of temperatures`` and ``number of transitions``.

    Parameters
    ----------
    text : str
        Content of a BASECOL rate file.

    Returns
    -------
    BasecolRates
        Temperatures, level numbers of target and collider, the rates, and the significant
        digits of the rates as written.

    Raises
    ------
    ValueError
        If the header is incomplete, a row is malformed, or the counts do not match
        (the message names the line number where there is one).
    """
    lines = text.splitlines()
    n_temp = _header_int(lines, "number of temperatures")
    n_trans = _header_int(lines, "number of transitions")
    order = next((i for i, ln in enumerate(lines) if ln.strip().lower().startswith("order")), None)
    if order is None:
        raise ValueError("BASECOL rates: line 'order :' not found")
    rows = [(i + 1, ln.split()) for i, ln in enumerate(lines) if i > order and ln.strip()]
    if not rows:
        raise ValueError("BASECOL rates: temperature row not found after 'order :'")
    lineno, fields = rows[0]
    try:
        temperatures = np.array([float(f) for f in fields], dtype=np.float64)
    except ValueError as exc:
        raise ValueError(f"BASECOL rates line {lineno}: bad temperature row") from exc
    if len(temperatures) != n_temp:
        raise ValueError(
            f"BASECOL rates line {lineno}: {len(temperatures)} temperatures, header says {n_temp}"
        )
    data = rows[1:]
    if len(data) != n_trans:
        raise ValueError(f"BASECOL rates: {len(data)} transitions found, header says {n_trans}")
    levels = np.zeros((n_trans, 4), dtype=np.int64)
    rates = np.zeros((n_trans, n_temp), dtype=np.float64)
    digits = 0
    for k, (lineno, fields) in enumerate(data):
        if len(fields) != 4 + n_temp:
            raise ValueError(f"BASECOL rates line {lineno}: expected {4 + n_temp} columns, found {len(fields)}")
        try:
            levels[k] = [int(f) for f in fields[:4]]
            rates[k] = [float(f) for f in fields[4:]]
            digits = max([digits, *(significant_digits(f) for f in fields[4:])])
        except ValueError as exc:
            raise ValueError(f"BASECOL rates line {lineno}: bad number in {' '.join(fields)!r}") from exc
    return BasecolRates(
        temperatures=temperatures,
        initial=levels[:, 0].copy(),
        final=levels[:, 1].copy(),
        collider_initial=levels[:, 2].copy(),
        collider_final=levels[:, 3].copy(),
        rates=rates,
        digits=digits,
    )
