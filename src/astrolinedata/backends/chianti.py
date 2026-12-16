"""CHIANTI backend: NLTE data of atoms and atomic ions from a local CHIANTI database.

CHIANTI (https://www.chiantidatabase.org) holds energy levels, radiative data and
electron and proton collision data of atoms and ions from H to Zn. The data are
converted into the LAMDA format, as for the LAMDA and EMAA backends
(:class:`~astrolinedata.backends.nlte.NlteBackend`). Adapted from ``chianti_to_lamda.py``
(W.-F. Thi 2023, C. Rab 2026) in ProDiMo's ``data/chianti`` directory.

The backend reads a local CHIANTI database (3.4 GB). astrolinedata is tied to one
tested CHIANTI version, :data:`CHIANTI_RELEASE`: :func:`install_database`
(``astrolinedata chianti install``) downloads it from Zenodo into
``<cache_dir>/chianti/database/<version>``. The database directory is, in this order
(:meth:`ChiantiBackend.xuvtop`): ``[chianti] xuvtop``, the environment variable
``XUVTOP`` (:meth:`~astrolinedata.config.Config.xuvtop`), the installed database.

Data flow:

* Catalogue: ``masterlist/masterlist.ions`` (ions with data), restricted to ions with an
  ``.elvlc`` file; the version from the ``VERSION`` file. No ChiantiPy needed.
* Conversion: ChiantiPy (optional extra ``chianti``) reads the ion and computes the rate
  coefficients (:func:`read_chianti_ion` -> :class:`ChiantiIon`);
  :func:`chianti_to_lamda` turns that into a ``pylamda.LamdaData``.
* Updates: the version of the installed database against the version of the local files
  (the CHIANTI website is not checked).

Conversion rules (:func:`chianti_to_lamda`; design: ``docs/design_nlte.md``):

* **Levels**: the observed energy, or CHIANTI's theoretical energy where there is no
  observed one (``ecm = -1``), as CHIANTI does for its own wavelengths. Levels above
  ``[chianti] e_max`` (E/k [K]) are left out. The others are sorted by energy and
  numbered 1..N (pylamda's fix L01, a stable sort; CHIANTI's own order can differ where
  observed energies are inverted), so every transition has up > low. The CHIANTI
  number of each written level is in the metadata (``chianti.chianti_levels``). The
  quanta column is CHIANTI's label, ``<configuration>_<2S+1><L><J>``.
* **Lines**: all ``.wgfa`` entries between kept levels, except two-photon continua
  (wavelength 0). Frequency from CHIANTI's (vacuum) wavelength, E_up from the level
  energy.
* **References**: the ``.elvlc`` references for the levels (NLEV line, ``Ref:``), the
  ``.wgfa`` references for the radiative transitions (NLIN line, ``Ref:``) without the
  ones the ``.elvlc`` file has already (:func:`format_wgfa_ref`), and the ``.scups`` and
  ``.psplups`` references for the partners.
* **Collisions**: electrons (``e``, ``.scups``) and protons (``H+``, ``.psplups``), the
  de-excitation rate coefficients of ChiantiPy at the temperatures of
  ``[chianti] temperatures``. Some fits give negative rates at low temperatures
  (``[chianti] negative_rates``, :data:`~astrolinedata.config.NEGATIVE_RATE_MODES`):
  with ``"zero-low-branch"`` (default) the rates of such a transition are set to 0 at all
  temperatures up to the highest one with a negative value, the values above are kept,
  and a transition negative at the highest temperature is left out (``chianti.zeroed_rates``,
  ``chianti.dropped_transitions``); with ``"drop-temperatures"`` a temperature at which any
  transition has a negative rate is left out for the whole partner
  (``chianti.dropped_temperatures``). A partner without a usable rate below
  :data:`MIN_RELEVANT_TEMPERATURE` (or without transitions) is dropped.
* Values are taken unchanged, with two exceptions: the zeroed rates above, and this one.
  CHIANTI numbers the levels by their theoretical energy and always treats ``lvl2`` as the upper level (so does ChiantiPy);
  where the observed energies have another order, ``lvl2`` has the lower energy. A LAMDA
  file needs the upper level to have the higher energy (readers compute the reverse
  rate by detailed balance with the energies in the file), so such transitions are
  **turned around**: upper = ``lvl1``, and the rate coefficient (``C Y / (g2 sqrt(T))``
  from ChiantiPy) and the A value are multiplied by ``g(lvl2) / g(lvl1)``. For the
  rates this is exact (the effective collision strength Y is symmetric), for A it
  assumes that CHIANTI's line strength holds for the observed direction. Each turned
  transition is listed in the metadata (``chianti.swapped``, with the written level
  numbers) and counted in a note in the file.
* **Digits**: the computed values are rounded to a sensible number of significant
  digits (:data:`SIGNIFICANT_DIGITS`): rate coefficients and A values to 5, frequencies
  to 9, E_up to 8. Energies, weights and the A values taken from CHIANTI keep CHIANTI's
  digits.
"""

from __future__ import annotations

import importlib
import os
import re
import shutil
import sys
import tarfile
import warnings
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from pylamda import PARTNER_IDS, CollisionSet, LamdaData
from pylamda import fix as pylamda_fix

from .. import net
from .._version import __version__
from ..config import NEGATIVE_RATE_MODES
from ..log import captured_output, logger
from ..rounding import round_significant
from ..species import DEFAULT_MASS_NUMBER, STANDARD_ATOMIC_WEIGHT, Isotopologue, molecule_matches
from .base import NotFoundError, NuRange, UpdateInfo
from .nlte import NlteBackend, parse_spin_isomer, split_spin_isomer

#: A collision partner whose rate fits are usable only at or above this temperature [K]
#: is dropped (not relevant for protoplanetary disks and the ISM).
MIN_RELEVANT_TEMPERATURE = 1e4
#: Second radiation constant hc/k [cm K]: E/k [K] = E [cm-1] * C2.
C2 = 1.4387769
#: Speed of light [Angstrom GHz]: nu [GHz] = C_ANGSTROM_GHZ / lambda [Angstrom].
C_ANGSTROM_GHZ = 2.99792458e9
#: Significant digits of the values computed in the conversion: rate coefficients (the
#: CHIANTI fits are accurate to some 10 %), A values (CHIANTI gives 4 digits; only the
#: turned-around ones are computed), frequencies (CHIANTI's wavelengths have 7-9
#: digits) and E_up [K].
SIGNIFICANT_DIGITS = {"rate": 5, "a": 5, "freq": 9, "eup": 8}


@dataclass(frozen=True)
class ChiantiRelease:
    """A CHIANTI database release that :func:`install_database` can download.

    Attributes
    ----------
    version : str
        CHIANTI version, as in the database's ``VERSION`` file.
    url : str
        URL of the database tarball (``.tar.gz`` without a top-level directory).
    size : int
        Size of the tarball [bytes].
    md5 : str
        MD5 checksum of the tarball (hex digest).
    doi : str
        DOI of the release.
    """

    version: str
    url: str
    size: int
    md5: str
    doi: str


#: The CHIANTI release astrolinedata is tested with (Zenodo record of the CHIANTI team,
#: CC BY 4.0, linked from https://www.chiantidatabase.org/chianti_download.html).
CHIANTI_RELEASE = ChiantiRelease(
    version="11.0.2",
    url="https://zenodo.org/api/records/25105774/files/CHIANTI_11.0.2_database.tar.gz/content",
    size=607_363_221,
    md5="d7c16c6dc0d50f9b5c091150675ccb40",
    doi="10.5281/zenodo.25105774",
)
#: Free disk space [bytes] needed by :func:`install_database`: the tarball and the
#: unpacked database (3.4 GB for 11.0.2) at the same time, with a margin.
INSTALL_SPACE = 5_000_000_000
class NoDatabaseError(FileNotFoundError):
    """No CHIANTI database is installed or configured, or the configured directory is none.

    Subclass of :class:`FileNotFoundError`. :func:`~astrolinedata.api.search` reports it
    only if CHIANTI was named explicitly.
    """


#: Hint given when no CHIANTI database is found.
INSTALL_HINT = (
    f'run "ald chianti install" (CHIANTI {CHIANTI_RELEASE.version}, '
    f"{CHIANTI_RELEASE.size / 1e6:.0f} MB download), or set [chianti] xuvtop in the config file "
    "or the environment variable XUVTOP"
)

_ROMAN =[(10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")]
_CHIANTI_NAME = re.compile(r"([a-z]{1,2})_(\d+)")
_SPECTROSCOPIC = re.compile(r"([A-Z][a-z]?)\s*([IVXL]+)")
_CHEMICAL = re.compile(r"([A-Z][a-z]?)(\+*|_p\d*)")


# --------------------------------------------------------------- ion names
def roman(n: int) -> str:
    """Roman numeral of a spectroscopic ionisation stage (1 -> ``"I"``, 13 -> ``"XIII"``)."""
    out = ""
    for value, sym in [(50, "L"), (40, "XL"), *_ROMAN]:
        while n >= value:
            out += sym
            n -= value
    return out


def _from_roman(text: str) -> int | None:
    values = {"I": 1, "V": 5, "X": 10, "L": 50}
    total = 0
    for a, b in zip(text, text[1:] + " "):
        v = values[a]
        total += -v if b != " " and values.get(b, 0) > v else v
    return total if roman(total) == text else None


def ion_molecule(element: str, stage: int) -> str:
    """Formula of an ion in the notation of astrolinedata.

    Charges 1 and 2 are written with ``+`` signs, as in LAMDA (``C+``, ``O++``); higher
    charges as ExoMol's ``_p<Z>`` (``Fe_p12``).

    Parameters
    ----------
    element : str
        Element symbol (``"Ne"``).
    stage : int
        Spectroscopic ionisation stage (1 = neutral; Ne III = 3).

    Returns
    -------
    str
        ``"Ne"``, ``"Ne+"``, ``"Ne++"``, ``"Fe_p12"``.
    """
    charge = stage - 1
    if charge <= 2:
        return element + "+" * charge
    return f"{element}_p{charge}"


def ion_slug(element: str, stage: int) -> str:
    """Iso slug of an ion: main isotope and ExoMol's charge suffix (``20Ne_p2``).

    Parameters
    ----------
    element : str
        Element symbol.
    stage : int
        Spectroscopic ionisation stage (1 = neutral).

    Returns
    -------
    str
        ``<A><element>[_p[<Z>]]``, e.g. ``"12C"``, ``"12C_p"``, ``"16O_p2"``, ``"56Fe_p12"``,
        with the mass number of :data:`~astrolinedata.species.DEFAULT_MASS_NUMBER`.
    """
    charge = stage - 1
    suffix = "" if charge == 0 else "_p" if charge == 1 else f"_p{charge}"
    return f"{DEFAULT_MASS_NUMBER[element]}{element}{suffix}"


def parse_ion(text: str) -> tuple[str, int] | None:
    """Element and ionisation stage of an ion name in any of the usual notations.

    Parameters
    ----------
    text : str
        CHIANTI name (``"ne_3"``), spectroscopic notation (``"Ne III"``, ``"NeIII"``),
        or formula with charge (``"Ne++"``, ``"Ne_p2"``, ``"Fe_p12"``, ``"Ne"``).

    Returns
    -------
    tuple of (str, int) or None
        Element symbol and spectroscopic stage (``("Ne", 3)``); None if ``text`` is
        not an ion of an element from H to Zn.
    """
    text = str(text).strip()
    element, stage = None, None
    if m := _CHIANTI_NAME.fullmatch(text.lower()):
        element, stage = m.group(1).capitalize(), int(m.group(2))
    elif (m := _SPECTROSCOPIC.fullmatch(text)) and (n := _from_roman(m.group(2))):
        element, stage = m.group(1), n
    elif m := _CHEMICAL.fullmatch(text):
        element, charge = m.group(1), m.group(2)
        if charge.startswith("_p"):
            stage = 1 + (int(charge[2:]) if charge[2:] else 1)
        else:
            stage = 1 + len(charge)
    if element not in STANDARD_ATOMIC_WEIGHT or stage is None or stage < 1:
        return None
    return element, stage


# ------------------------------------------------------------ data objects
@dataclass
class ChiantiRates:
    """Rate coefficients of one collision partner of one CHIANTI ion.

    Attributes
    ----------
    partner : str
        ``"e"`` (electrons, ``.scups``) or ``"H+"`` (protons, ``.psplups``).
    lvl1, lvl2 : numpy.ndarray
        CHIANTI level numbers (1-based) of the lower and upper level, shape (ntrans,).
    rates : numpy.ndarray
        De-excitation rate coefficients lvl2 -> lvl1 [cm3 s-1], shape (ntrans, ntemp),
        at the temperatures of :attr:`ChiantiIon.temperatures`.
    reference : str
        Reference text (:func:`format_ref`).
    """

    partner: str
    lvl1: np.ndarray
    lvl2: np.ndarray
    rates: np.ndarray
    reference: str = ""


@dataclass
class ChiantiIon:
    """The data of one CHIANTI ion needed for a LAMDA file (from :func:`read_chianti_ion`).

    Attributes
    ----------
    name : str
        CHIANTI name, e.g. ``"ne_3"``.
    element : str
        Element symbol, e.g. ``"Ne"``.
    stage : int
        Spectroscopic ionisation stage (Ne III: 3).
    version : str
        CHIANTI version, e.g. ``"11.0.2"``.
    ecm, ecmth : numpy.ndarray
        Observed and theoretical level energies [cm-1]; -1 where there is none.
    g : numpy.ndarray
        Statistical weights 2J+1.
    labels : list of str
        Level labels ``<configuration>_<2S+1><L><J>``, e.g. ``"2s2.2p4_3P2"``.
    wvl : numpy.ndarray
        Wavelengths of the ``.wgfa`` entries [Angstrom, vacuum]; negative = from the
        theoretical energies, 0 = two-photon continuum.
    lvl1, lvl2 : numpy.ndarray
        Lower and upper CHIANTI level numbers of the ``.wgfa`` entries.
    avalue : numpy.ndarray
        Einstein A coefficients [s-1].
    temperatures : numpy.ndarray
        Temperatures [K] of the rate coefficients.
    collisions : list of ChiantiRates
        Electrons and, if CHIANTI has them, protons.
    level_reference : str
        Reference of the levels (``.elvlc``, :func:`format_ref`).
    line_reference : str
        Reference of the radiative transitions (``.wgfa``, :func:`format_wgfa_ref`).
    """

    name: str
    element: str
    stage: int
    version: str
    ecm: np.ndarray
    ecmth: np.ndarray
    g: np.ndarray
    labels: list[str]
    wvl: np.ndarray
    lvl1: np.ndarray
    lvl2: np.ndarray
    avalue: np.ndarray
    temperatures: np.ndarray
    collisions: list[ChiantiRates] = field(default_factory=list)
    level_reference: str = ""
    line_reference: str = ""


# a CHIANTI reference line without "%" that starts a statement ("comment: the NIST
# energy ..."), not the continuation of the line before
_REF_LABEL = re.compile(r"^[A-Za-z][\w ().,/-]{0,40}:")
# the CHIANTI signature line, followed by the author and date ("% E. Landi - Feb 2004")
_SIGNATURE = re.compile(r"^produced (?:as part of|for)\b.*\bCHIANTI\b", re.I)


def ref_entries(ref_lines) -> list[str]:
    """The entries of a CHIANTI ``ref`` list, with continuation lines joined.

    A line that starts with ``%`` starts an entry. A line without ``%`` continues the
    entry before it (``March 1999. NIST Physical Reference Data`` after the line of
    Fuhr et al.), unless it follows an empty line or starts a statement of its own
    (``comment: ...``). ``%`` and blank lines, and the end marker ``-1``, are no entries.

    Parameters
    ----------
    ref_lines : list of str
        The ``ref`` entries of a ChiantiPy file dictionary.

    Returns
    -------
    list of str
        The entries, without ``%`` and with single spaces.
    """
    entries: list[str] = []
    joinable = False
    for raw in ref_lines:
        line = str(raw).strip()
        text = " ".join(line.lstrip("%").split())
        if not text or text == "-1":
            joinable = False
            continue
        if not line.startswith("%") and joinable and not _REF_LABEL.match(text):
            entries[-1] = f"{entries[-1]} {text}"
            continue
        entries.append(text)
        joinable = True
    return entries


def format_wgfa_ref(wgfa_lines, elvlc_lines, version: str) -> str:
    """One-line reference of the radiative transitions from the ``.wgfa`` references.

    The entries (:func:`ref_entries`) of the ``.wgfa`` file without those the ``.elvlc``
    file has already (CHIANTI repeats the energy references there, as the wavelengths
    come from the energies) and without the processing notes of ``wgfa_tidy``
    (``File processed with ...``). The CHIANTI signature (``produced as part of ...
    CHIANTI ...``) stays even if repeated, as it belongs to the author and date after
    it. ``filename:`` and the other notes stay. The rest is joined with ``"; "`` and
    prefixed with the CHIANTI version.

    Parameters
    ----------
    wgfa_lines, elvlc_lines : list of str
        The ``ref`` entries of the ``.wgfa`` and ``.elvlc`` file dictionaries.
    version : str
        CHIANTI version.

    Returns
    -------
    str
        ``"CHIANTI <version>: <references>"``, or ``""`` if nothing is left.
    """
    known = {e.lower() for e in ref_entries(elvlc_lines)}
    entries = [
        e for e in ref_entries(wgfa_lines)
        if not e.lower().startswith("file processed with") and (e.lower() not in known or _SIGNATURE.match(e))
    ]  # fmt: skip
    return f"CHIANTI {version}: " + "; ".join(dict.fromkeys(entries)) if entries else ""


def format_ref(ref_lines, version: str) -> str:
    """One-line reference from the reference lines of one or more CHIANTI files.

    The entries (:func:`ref_entries`: continuation lines joined; ``%``, blank lines and
    the end marker ``-1`` removed) without ``filename:`` lines and processing notes
    (``File processed with ...``). Repeated entries are kept once; the rest is joined
    with ``"; "`` and prefixed with the CHIANTI version.

    Parameters
    ----------
    ref_lines : list of str
        The ``ref`` entries of ChiantiPy file dictionaries, concatenated.
    version : str
        CHIANTI version.

    Returns
    -------
    str
        ``"CHIANTI <version>: <references>"``.
    """
    skip = ("filename:", "file processed with")
    lines = [x for x in ref_entries(ref_lines) if not x.lower().startswith(skip)]
    return f"CHIANTI {version}: " + "; ".join(dict.fromkeys(lines))


def _level_label(term: str, spin: int, spd: str, j: float) -> str:
    j_text = str(int(j)) if float(j).is_integer() else f"{round(2 * j)}/2"
    return f"{''.join(str(term).split())}_{spin}{str(spd).strip()}{j_text}"


# ------------------------------------------------------------- conversion
def conversion_note(text: str) -> str:
    """A note line of the CHIANTI conversion, in the form of pylamda's notes.

    Parameters
    ----------
    text : str
        What was done.

    Returns
    -------
    str
        ``! astrolinedata <version> chianti: <text>``.
    """
    return f"! astrolinedata {__version__} chianti: {text}"


def chianti_to_lamda(ion: ChiantiIon, e_max: float,
                     negative_rates: str = "zero-low-branch") -> tuple[LamdaData, dict]:
    """Convert the data of one CHIANTI ion into a LAMDA data set.

    The rules are given in the module docstring (:mod:`astrolinedata.backends.chianti`).
    Adapted from ProDiMo's ``data/chianti/chianti_to_lamda.py`` (W.-F. Thi 2023, C. Rab
    2026): same approach (ChiantiPy de-excitation rates on a temperature grid, partners
    without a usable rate below :data:`MIN_RELEVANT_TEMPERATURE` dropped). New here:
    unobserved levels kept with their theoretical energy (the script dropped them without
    renumbering), inverted transitions turned around, levels sorted by energy, negative
    fit values handled per transition, rounding, and the record of all changes in
    ``info``.

    Parameters
    ----------
    ion : ChiantiIon
        The ion.
    e_max : float
        Highest level energy E/k to keep [K].
    negative_rates : str, optional
        Treatment of negative (or non-finite) collision rates, one of
        :data:`~astrolinedata.config.NEGATIVE_RATE_MODES`: ``"zero-low-branch"`` (default)
        sets the rates of such a transition to 0 up to the highest temperature with a
        negative value; ``"drop-temperatures"`` leaves out every temperature at which any
        transition of the partner has a negative value.

    Returns
    -------
    data : LamdaData
        Levels, lines and collision partners (``e``, ``H+``), with the molecule
        (:func:`ion_molecule`), the standard atomic weight as mass and the references.
        ``source`` is left empty.
    info : dict
        What was done, for the metadata: ``n_levels_chianti``, ``chianti_levels``
        (CHIANTI number of each written level), ``theoretical_levels`` (written level
        numbers with a theoretical energy), ``levels_moved`` (levels whose position changed
        when they were sorted by energy), ``two_photon_dropped``, ``swapped``
        (per ``"lines"`` and partner: the transitions turned around, each with ``up``,
        ``low`` (written level numbers), ``chianti_lvl1``, ``chianti_lvl2`` and the
        ``factor`` g(lvl2)/g(lvl1) applied to A or the rates), ``negative_rates`` (the
        mode), ``zeroed_rates`` and ``dropped_transitions`` (per partner: ``up``, ``low``,
        ``chianti_lvl1``, ``chianti_lvl2`` and ``t_zero``, the highest temperature with a
        negative value [K]; the rates are 0 up to it, or the transition is left out),
        ``dropped_temperatures`` (per partner) and ``dropped_partners`` (``name``,
        ``reason``).

    Raises
    ------
    ValueError
        If fewer than two levels are at or below ``e_max``, or ``negative_rates`` is not
        one of :data:`~astrolinedata.config.NEGATIVE_RATE_MODES`.
    """
    if negative_rates not in NEGATIVE_RATE_MODES:
        raise ValueError(f"negative_rates must be one of {NEGATIVE_RATE_MODES}, not {negative_rates!r}")
    observed = ion.ecm >= 0
    energy = np.where(observed, ion.ecm, ion.ecmth).astype(float)
    keep = (energy >= 0) & (energy * C2 <= e_max)
    if keep.sum() < 2:
        raise ValueError(f"CHIANTI {ion.name}: fewer than two levels below e_max = {e_max:g} K")
    new = np.zeros(len(energy) + 1, dtype=int)  # CHIANTI level number -> written level number
    new[1:][keep] = np.arange(1, keep.sum() + 1)

    def kept(lvl: np.ndarray) -> np.ndarray:
        """Whether the CHIANTI levels ``lvl`` (1-based) are written."""
        return keep[np.asarray(lvl) - 1]

    lines = kept(ion.lvl1) & kept(ion.lvl2)
    two_photon = lines & (ion.wvl == 0)
    lines &= ion.wvl != 0
    l1, l2 = ion.lvl1[lines], ion.lvl2[lines]
    pairs = list(zip(l1.tolist(), l2.tolist()))
    if len(pairs) != len(set(pairs)):
        logger.warning("CHIANTI %s: %d radiative transitions appear more than once",
                       ion.name, len(pairs) - len(set(pairs)))
    g = np.asarray(ion.g, dtype=float)

    def orient(lvl1: np.ndarray, lvl2: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[dict]]:
        """Upper and lower CHIANTI level, the factor for A or the rates, and the swaps made.

        CHIANTI's upper level is ``lvl2``; where it has the lower energy, the transition is
        turned around and its A value or rates are multiplied by g(lvl2)/g(lvl1).
        """
        swap = energy[lvl2 - 1] < energy[lvl1 - 1]
        factor = np.where(swap, g[lvl2 - 1] / g[lvl1 - 1], 1.0)
        up, low = np.where(swap, lvl1, lvl2), np.where(swap, lvl2, lvl1)
        swaps = [{"up": int(new[u]), "low": int(new[lo]), "chianti_lvl1": int(a), "chianti_lvl2": int(b),
                  "factor": float(f)}
                 for u, lo, a, b, f in zip(up[swap], low[swap], lvl1[swap], lvl2[swap], factor[swap])]
        return up, low, factor, swaps

    line_up, line_low, line_factor, line_swaps = orient(l1, l2)
    info: dict = {
        "n_levels_chianti": int(len(energy)),
        "chianti_levels": [int(i) for i in np.flatnonzero(keep) + 1],
        "theoretical_levels": [int(new[i + 1]) for i in np.flatnonzero(keep & ~observed)],
        "two_photon_dropped": int(two_photon.sum()),
        "swapped": {"lines": line_swaps},
        "negative_rates": negative_rates,
        "zeroed_rates": {},
        "dropped_transitions": {},
        "dropped_temperatures": {},
        "dropped_partners": [],
    }

    def records(lvl1: np.ndarray, lvl2: np.ndarray, t_zero: np.ndarray) -> list[dict]:
        """Metadata records of collisional transitions (written level numbers, oriented)."""
        up, low, _, _ = orient(lvl1, lvl2)
        return [{"up": int(new[u]), "low": int(new[lo]), "chianti_lvl1": int(a), "chianti_lvl2": int(b),
                 "t_zero": float(t)} for u, lo, a, b, t in zip(up, low, lvl1, lvl2, t_zero)]

    collisions = []
    temps = np.asarray(ion.temperatures, dtype=float)
    low_t = temps < MIN_RELEVANT_TEMPERATURE
    for c in ion.collisions:
        m = kept(c.lvl1) & kept(c.lvl2)
        lvl1, lvl2 = np.asarray(c.lvl1)[m], np.asarray(c.lvl2)[m]
        rates = np.array(c.rates, dtype=float)[m]
        valid = np.isfinite(rates) & (rates >= 0)
        good = np.ones(len(temps), dtype=bool)  # temperatures written
        rows = np.ones(len(rates), dtype=bool)  # transitions written
        zeroed = dropped = None
        reason = None
        if not m.any():
            reason = "no transition between the kept levels"
        elif negative_rates == "drop-temperatures":
            good = valid.all(axis=0)
            if not good.any():
                reason = "negative rates at all temperatures"
            elif not np.any(good & low_t):
                reason = f"fits usable only at T >= {MIN_RELEVANT_TEMPERATURE:g} K"
        else:
            bad = ~valid.all(axis=1)
            last = len(temps) - 1 - np.argmax(~valid[:, ::-1], axis=1)  # index of the highest bad temperature
            rows = ~bad | (last < len(temps) - 1)  # usable: a valid value above the bad ones
            for i in np.flatnonzero(bad & rows):
                rates[i, : last[i] + 1] = 0.0
            zeroed, dropped = bad & rows, ~rows
            if not rows.any():
                reason = "negative rates at all temperatures"
            elif not np.any(rates[rows][:, low_t] > 0):
                reason = f"fits usable only at T >= {MIN_RELEVANT_TEMPERATURE:g} K"
        if reason:
            info["dropped_partners"].append({"name": c.partner, "reason": reason})
            logger.info("CHIANTI %s: collision partner %s dropped: %s", ion.name, c.partner, reason)
            continue
        if not good.all():
            info["dropped_temperatures"][c.partner] = [float(t) for t in temps[~good]]
            logger.info("CHIANTI %s: %s: %d temperature(s) left out (a fit gives negative rates there): %s",
                        ion.name, c.partner, int((~good).sum()), ", ".join(f"{t:g}" for t in temps[~good]))
        if zeroed is not None and zeroed.any():
            info["zeroed_rates"][c.partner] = records(lvl1[zeroed], lvl2[zeroed], temps[last[zeroed]])
            logger.info("CHIANTI %s: %s: rates of %d transition(s) set to 0 up to the highest temperature with "
                        "a negative fit value", ion.name, c.partner, int(zeroed.sum()))
        if dropped is not None and dropped.any():
            info["dropped_transitions"][c.partner] = records(lvl1[dropped], lvl2[dropped], temps[last[dropped]])
            logger.info("CHIANTI %s: %s: %d transition(s) left out (negative fit value at the highest "
                        "temperature)", ion.name, c.partner, int(dropped.sum()))
        up, low, factor, swaps = orient(lvl1[rows], lvl2[rows])
        info["swapped"][c.partner] = swaps
        collisions.append(CollisionSet(
            PARTNER_IDS[c.partner], temps[good], new[up], new[low],
            round_significant(rates[rows][:, good] * factor[:, None], SIGNIFICANT_DIGITS["rate"]),
            reference=c.reference))
    n_swapped = {k: len(v) for k, v in info["swapped"].items() if v}

    data = LamdaData(
        molecule=ion_molecule(ion.element, ion.stage),
        mass=STANDARD_ATOMIC_WEIGHT[ion.element],
        level_energy=energy[keep],
        level_g=g[keep],
        level_quanta=[lab for lab, k in zip(ion.labels, keep) if k],
        line_up=new[line_up],
        line_low=new[line_low],
        line_a=np.where(line_factor == 1.0, np.asarray(ion.avalue, dtype=float)[lines],
                        round_significant(np.asarray(ion.avalue, dtype=float)[lines] * line_factor,
                                          SIGNIFICANT_DIGITS["a"])),
        line_freq=round_significant(C_ANGSTROM_GHZ / np.abs(ion.wvl[lines]), SIGNIFICANT_DIGITS["freq"]),
        line_eup=round_significant(energy[line_up - 1] * C2, SIGNIFICANT_DIGITS["eup"]),
        collisions=collisions,
        level_reference=ion.level_reference,
        line_reference=ion.line_reference,
    )

    # Sort the levels by energy (pylamda's fix L01, a pure renumbering): a LAMDA file lists
    # the levels in increasing energy, and readers such as ProDiMo need up > low. CHIANTI's
    # order (by theoretical energy) can differ where observed energies are inverted.
    data, fixes = pylamda_fix(data, sort_levels=True, missing_columns=False)
    sorting = next((r for r in fixes if r.code == "L01"), None)
    if sorting is not None:
        # the same stable sort as pylamda, to renumber the level numbers in ``info``
        order = np.argsort(energy[keep], kind="stable")
        sorted_number = np.empty(len(order), dtype=int)
        sorted_number[order] = np.arange(1, len(order) + 1)
        info["chianti_levels"] = [info["chianti_levels"][k] for k in order]
        info["theoretical_levels"] = sorted(int(sorted_number[i - 1]) for i in info["theoretical_levels"])
        for group in ("swapped", "zeroed_rates", "dropped_transitions"):
            for entries in info[group].values():
                for s in entries:
                    s["up"], s["low"] = int(sorted_number[s["up"] - 1]), int(sorted_number[s["low"] - 1])
        logger.info("CHIANTI %s: %s", ion.name, sorting.message)
    info["levels_moved"] = int(sorting.count) if sorting is not None else 0

    notes = []
    if info["theoretical_levels"]:
        notes.append(conversion_note("levels with CHIANTI's theoretical energy (no observed value): "
                                     + " ".join(str(i) for i in info["theoretical_levels"])))
    if n_swapped:
        counts = ", ".join(f"{k} {v}" for k, v in n_swapped.items())
        logger.info("CHIANTI %s: transitions turned around (CHIANTI's upper level has the lower observed "
                    "energy), A and rates scaled by g(lvl2)/g(lvl1): %s", ion.name, counts)
        notes.append(conversion_note(
            f"transitions turned around ({counts}): CHIANTI's upper level has the lower energy; "
            "A values and rates multiplied by g(lvl2)/g(lvl1); list in the .json (chianti.swapped)"))
    for partner, entries in info["zeroed_rates"].items():
        notes.append(conversion_note(
            f"{partner}: rates of {len(entries)} transition(s) set to 0 up to the highest temperature "
            "with a negative CHIANTI fit value; list in the .json (chianti.zeroed_rates)"))
    for partner, entries in info["dropped_transitions"].items():
        notes.append(conversion_note(
            f"{partner}: {len(entries)} transition(s) left out (negative CHIANTI fit value at the "
            "highest temperature); list in the .json (chianti.dropped_transitions)"))
    data.notes = [*notes, *data.notes]  # pylamda's note on the sorting comes last
    return data, info


# ---------------------------------------------------------------- ChiantiPy
def _chiantipy(xuvtop: Path, log_path: Path | None):
    """Import ChiantiPy for the database ``xuvtop``; return ``(core, data)`` modules.

    ChiantiPy reads ``XUVTOP`` once, at import, so the variable is set before the first
    import, and a second database in the same process is refused.
    """
    if "ChiantiPy.tools.data" in sys.modules:
        chdata = sys.modules["ChiantiPy.tools.data"]
        current = getattr(chdata, "Xuvtop", None)
        if current is None or Path(current).expanduser().resolve() != xuvtop.resolve():
            raise RuntimeError(f"ChiantiPy is already loaded with the CHIANTI database {current!r}, not "
                               f"{str(xuvtop)!r}; it reads XUVTOP only once (start a new Python process)")
        return sys.modules["ChiantiPy.core"], chdata
    os.environ["XUVTOP"] = str(xuvtop)
    try:
        with captured_output(log_path), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            chdata = importlib.import_module("ChiantiPy.tools.data")
            core = importlib.import_module("ChiantiPy.core")
    except ImportError as exc:
        if isinstance(exc, ModuleNotFoundError) and exc.name == "ChiantiPy":
            msg = "CHIANTI support needs ChiantiPy: pip install 'astrolinedata[chianti]'"
        else:
            msg = f"ChiantiPy is installed but cannot be imported: {exc}"
        raise ImportError(msg) from exc
    if not hasattr(chdata, "ChiantiVersion"):
        raise RuntimeError(f"ChiantiPy cannot read the CHIANTI database in {xuvtop}"
                           + (f" (log: {log_path})" if log_path else ""))
    return core, chdata


def _chiantipy_version() -> str | None:
    try:
        from importlib.metadata import version

        return version("ChiantiPy")
    except Exception:  # noqa: BLE001 - metadata is optional
        return None


def read_chianti_ion(name: str, temperatures, xuvtop: Path, log_path: Path | None = None) -> ChiantiIon:
    """Read one ion with ChiantiPy and compute its rate coefficients.

    Parameters
    ----------
    name : str
        CHIANTI name, e.g. ``"ne_3"``.
    temperatures : sequence of float
        Temperatures of the rate coefficients [K].
    xuvtop : pathlib.Path
        CHIANTI database directory.
    log_path : pathlib.Path or None, optional
        File for ChiantiPy's terminal output (None: print it).

    Returns
    -------
    ChiantiIon
        The data.

    Raises
    ------
    ImportError
        If ChiantiPy is not installed (extra ``chianti``).
    RuntimeError
        If ChiantiPy cannot read the database, or was loaded with another database.
    ValueError
        If CHIANTI has no level data for the ion.
    """
    core, chdata = _chiantipy(xuvtop, log_path)
    version = str(chdata.ChiantiVersion).strip()
    temps = np.asarray(temperatures, dtype=float)
    with captured_output(log_path), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sp = core.ion(name, temperature=temps)
        if not hasattr(sp, "Elvlc") or not hasattr(sp, "Wgfa"):
            raise ValueError(f"CHIANTI {name}: no level or radiative data")
        el, wg = sp.Elvlc, sp.Wgfa
        collisions = []
        if hasattr(sp, "Scups"):
            sp.upsilonDescale(prot=0)
            collisions.append(ChiantiRates(
                "e", np.asarray(sp.Scups["lvl1"], dtype=int), np.asarray(sp.Scups["lvl2"], dtype=int),
                np.asarray(sp.Upsilon["dexRate"], dtype=float).reshape(len(sp.Scups["lvl1"]), len(temps)),
                format_ref(sp.Scups["ref"], version)))
        if getattr(sp, "Npsplups", 0):
            sp.upsilonDescale(prot=1)
            collisions.append(ChiantiRates(
                "H+", np.asarray(sp.PUpsilon["lvl1"], dtype=int), np.asarray(sp.PUpsilon["lvl2"], dtype=int),
                np.asarray(sp.PUpsilon["dexRate"], dtype=float).reshape(len(sp.PUpsilon["lvl1"]), len(temps)),
                format_ref(sp.Psplups["ref"], version)))
    element, stage = parse_ion(name)
    return ChiantiIon(
        name=name, element=element, stage=stage, version=version,
        ecm=np.asarray(el["ecm"], dtype=float), ecmth=np.asarray(el["ecmth"], dtype=float),
        g=np.asarray(el["mult"], dtype=float),
        labels=[_level_label(*x) for x in zip(el["term"], el["spin"], el["spd"], el["j"])],
        wvl=np.asarray(wg["wvl"], dtype=float), lvl1=np.asarray(wg["lvl1"], dtype=int),
        lvl2=np.asarray(wg["lvl2"], dtype=int), avalue=np.asarray(wg["avalue"], dtype=float),
        temperatures=temps, collisions=collisions,
        level_reference=format_ref(el["ref"], version),
        line_reference=format_wgfa_ref(wg["ref"], el["ref"], version),
    )


# ------------------------------------------------------------------ backend
def read_version(xuvtop: Path) -> str:
    """The CHIANTI version of a database directory (its ``VERSION`` file)."""
    return (xuvtop / "VERSION").read_text(encoding="utf-8").strip()


def read_masterlist(xuvtop: Path) -> list[str]:
    """CHIANTI names of the ions with level data (``masterlist.ions`` and ``.elvlc`` file).

    Dielectronic entries (``fe_13d``) are left out.
    """
    out = []
    for line in (xuvtop / "masterlist" / "masterlist.ions").read_text(encoding="utf-8").splitlines():
        name = line.split(";")[0].strip()
        parsed = parse_ion(name) if _CHIANTI_NAME.fullmatch(name) else None
        if parsed and (xuvtop / name.split("_")[0] / name / f"{name}.elvlc").is_file():
            out.append(name)
    return out


def is_database(path: Path) -> bool:
    """Whether a directory is a CHIANTI database (``VERSION`` and ``masterlist/masterlist.ions``)."""
    return (path / "VERSION").is_file() and (path / "masterlist" / "masterlist.ions").is_file()


def installed_xuvtop(cache_dir: Path, release: ChiantiRelease | None = None) -> Path:
    """Directory of a database installed by :func:`install_database` (not checked).

    Parameters
    ----------
    cache_dir : pathlib.Path
        Cache directory of the CHIANTI backend (``<cache_dir>/chianti``).
    release : ChiantiRelease or None, optional
        The release. Default: :data:`CHIANTI_RELEASE`.

    Returns
    -------
    pathlib.Path
        ``cache_dir / "database" / release.version``.
    """
    release = release or CHIANTI_RELEASE
    return Path(cache_dir) / "database" / release.version


def install_database(cache_dir: Path, force: bool = False, release: ChiantiRelease | None = None) -> Path:
    """Download a CHIANTI database release and unpack it into the cache directory.

    The tarball is downloaded into ``cache_dir`` (size and MD5 checked), unpacked into
    a temporary directory next to the target, checked (``VERSION`` file and masterlist)
    and then renamed to :func:`installed_xuvtop`. The tarball is deleted afterwards.

    Parameters
    ----------
    cache_dir : pathlib.Path
        Cache directory of the CHIANTI backend (``<cache_dir>/chianti``).
    force : bool, optional
        Install again if the database is already installed. Default: False.
    release : ChiantiRelease or None, optional
        The release. Default: :data:`CHIANTI_RELEASE`.

    Returns
    -------
    pathlib.Path
        The database directory.

    Raises
    ------
    RuntimeError
        If there is not enough free disk space (:data:`INSTALL_SPACE`), or the unpacked
        tarball is not a CHIANTI database of ``release.version``.
    ~astrolinedata.net.DownloadError
        If the download fails or the size or checksum does not match.
    """
    release = release or CHIANTI_RELEASE
    cache_dir = Path(cache_dir)
    target = installed_xuvtop(cache_dir, release)
    if is_database(target) and not force:
        logger.info("CHIANTI %s is already installed in %s", release.version, target)
        return target
    cache_dir.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(cache_dir).free
    if free < INSTALL_SPACE:
        raise RuntimeError(f"not enough free disk space in {cache_dir}: {free / 1e9:.1f} GB, "
                           f"the CHIANTI database needs {INSTALL_SPACE / 1e9:.1f} GB")
    tarball = cache_dir / f"CHIANTI_{release.version}_database.tar.gz"
    tmp = target.with_name(target.name + ".part")
    try:
        net.download_file(release.url, tarball, size=release.size, md5=release.md5)
        if tmp.exists():
            shutil.rmtree(tmp)
        logger.info("unpacking %s", tarball.name)
        with tarfile.open(tarball, "r:gz") as tar:
            tar.extractall(tmp, filter="data")
        if not is_database(tmp):
            raise RuntimeError(f"{release.url} is not a CHIANTI database (no VERSION or masterlist/masterlist.ions)")
        if (found := read_version(tmp)) != release.version:
            raise RuntimeError(f"{release.url} holds CHIANTI {found}, not {release.version}")
        if target.exists():
            shutil.rmtree(target)
        tmp.rename(target)
    finally:
        tarball.unlink(missing_ok=True)
        if tmp.exists():
            shutil.rmtree(tmp)
    logger.info("CHIANTI %s installed in %s", release.version, target)
    return target


class ChiantiBackend(NlteBackend):
    """Backend for a local CHIANTI database (atoms and atomic ions; NLTE data).

    Parameters
    ----------
    config : Config
        Configuration; this backend uses the directories and the ``[chianti]`` section
        (``xuvtop``, ``e_max``, ``temperatures``).

    Attributes
    ----------
    name : str
        ``"chianti"``.
    """

    name = "chianti"
    database_references = ("Dere1997", "Dufresne2024")

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None

    def xuvtop(self) -> Path:
        """The CHIANTI database directory.

        In this order: ``[chianti] xuvtop`` or the environment variable ``XUVTOP``
        (:meth:`~astrolinedata.config.Config.xuvtop`), else the database installed by
        :meth:`install` (:func:`installed_xuvtop`), if there is one.

        Returns
        -------
        pathlib.Path
            The database directory.

        Raises
        ------
        FileNotFoundError
            If no directory is configured and no database is installed, or the
            configured directory is not a CHIANTI database (no ``VERSION`` file or
            masterlist).
        """
        path = self.config.xuvtop()
        if path is None:
            installed = installed_xuvtop(self.cache_dir)
            if not is_database(installed):
                raise NoDatabaseError(f"no CHIANTI database: {INSTALL_HINT}")
            logger.debug("chianti: using the installed database %s", installed)
            return installed
        if not is_database(path):
            raise NoDatabaseError(f"{path} is not a CHIANTI database (no VERSION or masterlist/masterlist.ions)")
        return path

    def install(self, force: bool = False) -> Path:
        """Download and install the CHIANTI release astrolinedata is tested with.

        See :func:`install_database` (with :data:`CHIANTI_RELEASE`). A warning is logged
        if ``[chianti] xuvtop`` or ``XUVTOP`` is set, because that directory is used
        instead of the installed database.

        Parameters
        ----------
        force : bool, optional
            Install again if the database is already installed. Default: False.

        Returns
        -------
        pathlib.Path
            The database directory.
        """
        path = install_database(self.cache_dir, force=force)
        self._catalogue = None
        configured = self.config.xuvtop()
        if configured is not None and configured.resolve() != path.resolve():
            logger.warning("chianti: [chianti] xuvtop or XUVTOP is set to %s; that database is used, not "
                           "the installed one in %s", configured, path)
        return path

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """The ions of the local CHIANTI database that have level data.

        Parameters
        ----------
        refresh : bool, optional
            Read the masterlist again.

        Returns
        -------
        list of Isotopologue
            One entry per ion, in masterlist order: ``molecule`` = :func:`ion_molecule`,
            ``iso_slug`` = :func:`ion_slug`, ``dataset`` = CHIANTI name (``ne_3``),
            ``formula`` = spectroscopic notation (``Ne III``), ``version`` = CHIANTI
            version, ``mass`` = standard atomic weight.

        Raises
        ------
        FileNotFoundError
            If there is no CHIANTI database (see :meth:`xuvtop`).
        """
        if self._catalogue is not None and not refresh:
            return self._catalogue
        xuvtop = self.xuvtop()
        version = read_version(xuvtop)
        entries = []
        for name in read_masterlist(xuvtop):
            element, stage = parse_ion(name)
            entries.append(Isotopologue(
                database=self.name, molecule=ion_molecule(element, stage), iso_slug=ion_slug(element, stage),
                dataset=name, formula=f"{element} {roman(stage)}", version=version,
                mass=STANDARD_ATOMIC_WEIGHT[element], extra={"ion": name},
            ))
        self._catalogue = entries
        return entries

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Ions of the database matching a name.

        Parameters
        ----------
        molecule : str or None, optional
            Ion in any notation of :func:`parse_ion` (``"Ne++"``, ``"Ne III"``, ``"ne_3"``);
            None lists all ions.
        refresh : bool, optional
            Passed to :meth:`catalogue`.

        Returns
        -------
        list of Isotopologue
            The matching entry (at most one); empty if the ion is unknown.
        """
        entries = self.catalogue(refresh)
        if molecule is None:
            return entries
        parsed = parse_ion(molecule)
        if parsed is None:  # case-sensitive: "CO" is not cobalt
            return [e for e in entries if molecule_matches(molecule, e.molecule)]
        return [e for e in entries if e.dataset == f"{parsed[0].lower()}_{parsed[1]}"]

    def search(self, query: str) -> list[Isotopologue]:
        """Ions matching a name or an iso slug.

        Parameters
        ----------
        query : str
            Ion (any notation of :func:`parse_ion`) or iso slug (``20Ne_p2``).

        Returns
        -------
        list of Isotopologue
            Matching entries.

        Raises
        ------
        NoDatabaseError
            If there is no CHIANTI database (see :meth:`xuvtop`);
            :func:`~astrolinedata.api.search` turns it into a log message.
        """
        hits = self.list_species(query)
        if not hits:
            hits = [e for e in self.catalogue() if e.iso_slug.casefold() == query.strip().casefold()]
        return hits

    def find(self, molecule, isotopologue=None, dataset=None, spin_isomer=None) -> Isotopologue:
        """Select one ion.

        Parameters
        ----------
        molecule : str
            Ion in any notation of :func:`parse_ion`: ``"Ne++"``, ``"Ne III"``, ``"ne_3"``.
        isotopologue : str or None, optional
            Iso slug (``"20Ne_p2"``); CHIANTI has one data set per ion, so only this one.
        dataset : str or None, optional
            CHIANTI name (``"ne_3"``); default: the ion's.
        spin_isomer : str or None, optional
            Only None or ``"none"`` (atoms have no spin isomers).

        Returns
        -------
        Isotopologue
            The catalogue entry.

        Raises
        ------
        NotFoundError
            If the ion is not in the database (the message lists the ions of the
            element), or the isotopologue, dataset or spin isomer does not fit.
        FileNotFoundError
            If there is no CHIANTI database.
        """
        slug, prefix = split_spin_isomer(isotopologue)
        if prefix or parse_spin_isomer(spin_isomer):
            raise NotFoundError("CHIANTI has no spin isomers (atoms and atomic ions)")
        hits = self.list_species(molecule)
        if not hits:
            parsed = parse_ion(molecule)
            same = [e for e in self.catalogue() if parsed and e.dataset.startswith(parsed[0].lower() + "_")]
            raise NotFoundError(
                f"CHIANTI has no ion {molecule!r}"
                + (f"; {parsed[0]} ions: {', '.join(f'{e.molecule} ({e.formula})' for e in same)}" if same else
                   " (give an ion as Ne++, Ne III or ne_3)")
            )
        entry = hits[0]
        if slug is not None and slug.casefold() != entry.iso_slug.casefold():
            raise NotFoundError(f"CHIANTI has only {entry.iso_slug} for {entry.formula}, not {slug}")
        if dataset is not None and str(dataset).strip().lower() not in (entry.dataset, "all"):
            raise NotFoundError(f"CHIANTI dataset of {entry.formula} is {entry.dataset!r}, not {dataset!r}")
        return entry

    # ------------------------------------------------------------ data flow
    def _check_ion(self, iso: Isotopologue) -> Path:
        xuvtop = self.xuvtop()
        directory = xuvtop / iso.dataset.split("_")[0] / iso.dataset
        missing = [ext for ext in ("elvlc", "wgfa") if not (directory / f"{iso.dataset}.{ext}").is_file()]
        if missing:
            raise FileNotFoundError(f"CHIANTI {iso.dataset}: no {', '.join(missing)} file in {directory}")
        return xuvtop

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Check that the ion's files are in the local database (nothing is downloaded).

        Parameters
        ----------
        iso : Isotopologue
            The ion (from :meth:`find`).
        force : bool, optional
            Ignored (there is no download).
        nu_range : None
            Not available for NLTE data.

        Raises
        ------
        FileNotFoundError
            If there is no database, or the ion has no ``.elvlc`` or ``.wgfa`` file.
        ValueError
            If ``nu_range`` is given.
        """
        self._no_selection(nu_range, None)
        xuvtop = self._check_ion(iso)
        logger.info("CHIANTI %s: using the local database %s", iso.dataset, xuvtop)

    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Convert one ion into ``.dat``, ``.json`` and ``.kv`` (see the module docstring).

        Parameters
        ----------
        iso : Isotopologue
            The ion (from :meth:`find`).
        nu_range, smin : None
            Not available for NLTE data.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the ion's files are not in the database.
        ImportError
            If ChiantiPy is not installed.
        ValueError
            If a selection is given, or the ion has fewer than two levels below
            ``[chianti] e_max``.
        """
        self._no_selection(nu_range, smin)
        xuvtop = self._check_ion(iso)
        e_max, temps = self.config.chianti_e_max, self.config.chianti_temperatures
        ion = read_chianti_ion(iso.dataset, temps, xuvtop, self.log_path(f"convert_{iso.dataset}"))
        data, info = chianti_to_lamda(ion, e_max, self.config.chianti_negative_rates)
        chiantipy = _chiantipy_version()
        # no local paths in the output: the files may be passed on
        data.source = (f"CHIANTI {ion.version}, ion {ion.name}, read with ChiantiPy {chiantipy}; "
                       f"levels up to E/k = {e_max:g} K")
        iso = replace(iso, version=ion.version)
        extra = {
            "chianti": {"ion": ion.name, "spectroscopic": f"{ion.element} {roman(ion.stage)}", "version": ion.version,
                        "chiantipy_version": chiantipy, "e_max": e_max,
                        "temperatures": [float(t) for t in temps], **info},
        }
        return self._write_nlte(iso, data, extra)

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        """Compare the version of the local files with the CHIANTI database in use.

        Nothing is fetched. The database in use is also compared with the release
        astrolinedata is tested with (:data:`CHIANTI_RELEASE`). Empty if there is no local
        CHIANTI data.

        Returns
        -------
        list of UpdateInfo
            A report naming the files converted from another CHIANTI version, a report if
            the database in use is not :data:`CHIANTI_RELEASE`, or one "Could not read the
            CHIANTI database" report.
        """
        local = self.local_metadata()
        if not local:
            return []
        try:
            installed = read_version(self.xuvtop())
        except (FileNotFoundError, OSError) as exc:
            return [UpdateInfo(database=self.name, title="Could not read the CHIANTI database", details=str(exc))]
        reports = []
        if installed != CHIANTI_RELEASE.version:
            reports.append(UpdateInfo(
                database=self.name,
                title=f"astrolinedata is tested with CHIANTI {CHIANTI_RELEASE.version}; the database in use "
                      f"is CHIANTI {installed}",
                details=f'install CHIANTI {CHIANTI_RELEASE.version} with "ald chianti install" and unset '
                        "[chianti] xuvtop and XUVTOP",
                local_version=installed, remote_version=CHIANTI_RELEASE.version,
            ))
        old = {path.stem: meta.get("database_version") for path, meta in local
               if meta.get("database_version") != installed}
        if old:
            reports.append(UpdateInfo(
                database=self.name,
                title=f"CHIANTI {installed} is installed; {len(old)} file(s) were converted from another version",
                details="convert them again with download --force: "
                        + ", ".join(f"{k} ({v})" for k, v in sorted(old.items())),
                species=sorted(old), local_version=", ".join(sorted({str(v) for v in old.values()})),
                remote_version=installed,
            ))
        return reports
