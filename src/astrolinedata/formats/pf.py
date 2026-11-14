"""Partition-function files in the common (ProDiMo) format.

The first line holds the number of data lines, followed by two columns
``T [K]`` and ``Q(T)``::

    2000
         5.0          5.1463
        10.0          9.9375
    ...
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
    """Write a .pf file with the line-count header. Returns the number of data lines."""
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
    """Copy a two-column .pf file and add the line-count header.

    The data lines are copied unchanged (only blank lines are dropped).
    ``src`` and ``dst`` may be the same file.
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
    """Read a .pf file with count header. Returns (T, Q)."""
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
