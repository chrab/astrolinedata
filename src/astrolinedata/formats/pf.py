"""Partition-function files (``.pf``) in the common (ProDiMo) format.

The first line holds the number of data lines. Each data line holds two
whitespace-separated columns, the temperature T [K] and the partition function
Q(T)::

    2000
         5.0          5.1463
        10.0          9.9375
    ...

The number format of the columns is not fixed (readers split at whitespace):
:func:`write_pf` writes ``{:8.1f} {:15.6e}`` by default, while :func:`add_count_header`
keeps the data lines of a file written by another tool (e.g. PyExoCross) unchanged.

The ``.pf`` file of an isotopologue always comes from the same source as its ``.par``
file, so that Q(T) and the statistical weights g', g'' use the same nuclear-spin
convention.
"""

from __future__ import annotations

import os
from typing import Sequence

import numpy as np


def write_pf(
    path: str | os.PathLike,
    temperatures: Sequence[float],
    q_values: Sequence[float],
    fmt: str = "{:8.1f} {:15.6e}",
) -> int:
    """Write a ``.pf`` file with the line-count header.

    An existing file is overwritten.

    Parameters
    ----------
    path : str or os.PathLike
        Output file.
    temperatures : sequence of float
        Temperatures T [K].
    q_values : sequence of float
        Partition function Q(T) at these temperatures.
    fmt : str, optional
        :meth:`str.format` template of one data line, applied to ``(T, Q)``.

    Returns
    -------
    int
        Number of data lines (without the header line).

    Raises
    ------
    ValueError
        If ``temperatures`` and ``q_values`` differ in length or are empty.

    Examples
    --------
    >>> write_pf("CO.pf", [10.0, 20.0], [4.0, 7.6])
    2
    """
    if len(temperatures) != len(q_values):
        raise ValueError("temperatures and q_values differ in length")
    if len(temperatures) == 0:
        raise ValueError("no partition-function values to write")
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write(f"{len(temperatures)}\n")
        for t, q in zip(temperatures, q_values):
            fh.write(fmt.format(float(t), float(q)) + "\n")
    return len(temperatures)


def add_count_header(src: str | os.PathLike, dst: str | os.PathLike) -> int:
    """Copy a two-column ``.pf`` file and add the line-count header.

    The data lines are copied unchanged except for trailing blanks; blank lines are
    dropped. The whole file is read before ``dst`` is written, so ``src`` and ``dst``
    may be the same file.

    Parameters
    ----------
    src : str or os.PathLike
        Partition-function file without count header (two columns T, Q).
    dst : str or os.PathLike
        Output file; overwritten if it exists.

    Returns
    -------
    int
        Number of data lines.

    Raises
    ------
    ValueError
        If ``src`` has no data lines, or its first non-blank line has a single column
        (the file already has a count header).
    """
    with open(src, encoding="ascii") as fh:
        lines = [line.rstrip() for line in fh if line.strip()]
    if not lines:
        raise ValueError(f"{src}: empty partition-function file")
    if len(lines[0].split()) == 1:
        raise ValueError(f"{src}: already has a count header")
    with open(dst, "w", encoding="ascii", newline="\n") as fh:
        fh.write(f"{len(lines)}\n")
        fh.write("\n".join(lines) + "\n")
    return len(lines)


def read_pf(path: str | os.PathLike) -> tuple[np.ndarray, np.ndarray]:
    """Read a ``.pf`` file with count header.

    Blank lines are ignored. Only the first two columns of each data line are used.

    Parameters
    ----------
    path : str or os.PathLike
        The ``.pf`` file.

    Returns
    -------
    T : numpy.ndarray
        Temperatures [K], float64.
    Q : numpy.ndarray
        Partition function Q(T), float64.

    Raises
    ------
    ValueError
        If the file is empty, the first line does not hold a single number, or the
        number of data lines differs from the header.
    """
    with open(path, encoding="ascii") as fh:
        lines = [line.split() for line in fh if line.strip()]
    if not lines or len(lines[0]) != 1:
        raise ValueError(f"{path}: first line must hold the number of data lines")
    n = int(lines[0][0])
    data = lines[1:]
    if len(data) != n:
        raise ValueError(f"{path}: header says {n} lines, found {len(data)}")
    arr = np.array([[float(row[0]), float(row[1])] for row in data])
    return arr[:, 0], arr[:, 1]
