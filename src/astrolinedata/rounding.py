"""Rounding of numbers to a number of significant digits."""

from __future__ import annotations

import numpy as np


def round_significant(values, digits: int) -> np.ndarray:
    """Round to ``digits`` significant digits (0, NaN and inf stay as they are).

    Parameters
    ----------
    values : array_like
        The values.
    digits : int
        Number of significant digits (>= 1).

    Returns
    -------
    numpy.ndarray
        The rounded values (float, same shape), so that the LAMDA writer prints at most
        ``digits`` digits.
    """
    a = np.asarray(values, dtype=float)
    return np.vectorize(lambda x: float(f"{x:.{digits}g}"), otypes=[float])(a) if a.size else a
