"""Combine a CDMS LAMDA file (levels and lines) with BASECOL collision rates.

CDMS gives the levels and radiative transitions of a molecule, BASECOL the collision rate
coefficients, often for coarser levels (CO+: rotational levels N; CDMS: fine-structure
levels N, J). :func:`combine_data` matches the levels by their quantum numbers, splits the
rates of a coarse level over its CDMS levels and returns one :class:`pylamda.LamdaData`
with one collision partner per BASECOL set. It does not write files.

Rules (see ``docs/design_basecol.md``, sections 1.3, 2.3, 3.3, 3.4):

* one set per LAMDA partner; H2 together with p-H2 or o-H2 is an error;
* only rows of the lowest collider level (collider initial = final = 1);
* the input is a CDMS file (``database = "cdms"``), not a LAMDA or combined file;
* a BASECOL level is the group of CDMS levels with the same values of the BASECOL
  quantum numbers; BASECOL levels finer than CDMS, or without CDMS level, are errors;
  so is a group whose energy spread is more than half the gap to the nearest other
  BASECOL level (other states, e.g. v = 0 and v = 1, in one group);
* collider level 1 must be the lowest level of the collider table;
* a downward rate from an upward rate of 0 is 0, with a warning;
* rates of a coarse level are split with the statistical weights of the final levels
  (Faure & Lique 2012, 2012MNRAS.425..740F); no rates between the CDMS levels of one
  BASECOL level;
* the CDMS energies and weights are used (detailed balance, upper/lower level).

Every problem that would give wrong rates is a :class:`CombineError` that names the set.
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
from pylamda import CollisionSet, LamdaData

from .basecol.files import BasecolLevels, BasecolRates, read_levels_text, read_rates_text
from .references import doi_text, reference
from .rounding import round_significant
from .species import formula_composition, slug_composition

#: BASECOL case designations (VAMDC cases) of linear molecules: closed-shell diatomic,
#: Hund's case (a) and (b) diatomic, closed- and open-shell linear triatomic and linear
#: polyatomic molecules. Hyperfine levels of these molecules have the same cases.
LINEAR_CASES: tuple[str, ...] = ("dcs", "hunda", "hundb", "ltcs", "ltos", "lpcs", "lpos")

#: Split methods of :func:`combine_data`.
SPLIT_METHODS: tuple[str, ...] = ("statistical",)

#: Second radiation constant hc/k [cm K].
C2 = 1.4387769
#: Largest difference of two quantum numbers that count as equal.
QUANTA_TOL = 1e-6
#: Largest difference [cm-1] of two energies that count as equal.
ENERGY_TIE = 1e-9
#: Largest relative deviation of a downward rate from detailed balance without a warning.
DB_TOLERANCE = 0.05
#: Text of the partner reference for split rates.
# The DOI is in the partner line, because ``pylamda bib`` finds references by DOI only.
SPLIT_NOTE = f"statistical split (Faure & Lique 2012, {doi_text(reference('Faure2012')['doi'])})"

#: Files of a downloaded set (as written by the ``basecol`` backend).
_SET_FILES = {
    "information": "information.json",
    "rates": "rates.txt",
    "levels_target": "levels_target.txt",
    "levels_collider": "levels_collider.txt",
}


class CombineError(ValueError):
    """The CDMS file and the BASECOL sets cannot be combined (the message says why)."""


@dataclass
class SetInput:
    """One downloaded BASECOL set, read for :func:`combine_data`.

    Attributes
    ----------
    record_path : pathlib.Path
        The record ``<id>_<partner>.json`` of the set (next to its directory).
    record : dict
        Content of the record (``basecol`` = the set summary).
    levels : BasecolLevels
        Level table of the target.
    collider_levels : BasecolLevels
        Level table of the collider.
    rates : BasecolRates
        The rate coefficients.
    information : dict
        The ``information`` answer of the BASECOL API (``information.json``); empty if
        not available. Used for the target formula and the first author.
    """

    record_path: Path
    record: dict
    levels: BasecolLevels
    collider_levels: BasecolLevels
    rates: BasecolRates
    information: dict = field(default_factory=dict)

    @property
    def basecol(self) -> dict:
        """dict: The set summary of the record (``record["basecol"]``)."""
        return self.record.get("basecol") or {}

    @property
    def set_id(self) -> str:
        """str: BASECOL ID of the set."""
        return str(self.basecol.get("id", self.record.get("dataset", "?")))


@dataclass
class CombineReport:
    """What :func:`combine_data` did.

    Attributes
    ----------
    lines : list of str
        Summary for the user: inputs, matched and split levels, rates per partner,
        level selection.
    warnings : list of str
        Problems that do not stop the combination (energies, detailed balance, ...).
    """

    lines: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


# ------------------------------------------------------------------ reading
def read_set(spec: str | int | Path, molecule_dir: Path | None = None) -> SetInput:
    """Read a downloaded BASECOL set.

    Parameters
    ----------
    spec : str, int or pathlib.Path
        The record ``<id>_<partner>.json``, the set directory ``<id>_<partner>``, or the
        BASECOL ID of the set (looked up as ``<molecule_dir>/<id>_*.json``).
    molecule_dir : pathlib.Path or None, optional
        Directory of the downloaded sets of the molecule
        (``<output_dir>/basecol/<molecule_dir>``); needed for an ID.

    Returns
    -------
    SetInput
        The record, the level tables, the rates and the ``information`` of the set.

    Raises
    ------
    CombineError
        If the set is not found, a file is missing, or a file cannot be read.
    """
    record_path = _record_path(spec, molecule_dir)
    try:
        record = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise CombineError(f"BASECOL set record {record_path}: cannot read it ({exc})") from exc
    if not isinstance(record, dict) or not isinstance(record.get("basecol"), dict):
        raise CombineError(f"{record_path} is not the record of a BASECOL set (no 'basecol' entry)")
    basecol = record["basecol"]
    set_id = basecol.get("id", record.get("dataset", "?"))
    directory = record_path.parent / (basecol.get("directory") or record_path.stem)
    hint = (f"run: astrolinedata download {record.get('molecule', '<molecule>')} --db basecol "
            f"--dataset {set_id}")
    missing = [name for name in _SET_FILES.values() if not (directory / name).is_file()]
    if missing:
        raise CombineError(f"BASECOL set {set_id}: {', '.join(missing)} missing in {directory} ({hint})")
    texts = {key: (directory / name).read_text(encoding="utf-8") for key, name in _SET_FILES.items()}
    try:
        levels = read_levels_text(texts["levels_target"])
        collider = read_levels_text(texts["levels_collider"])
        rates = read_rates_text(texts["rates"])
    except ValueError as exc:
        raise CombineError(f"BASECOL set {set_id} ({directory}): {exc} ({hint} --force)") from exc
    try:
        information = json.loads(texts["information"])
    except ValueError as exc:
        raise CombineError(f"BASECOL set {set_id}: {directory / _SET_FILES['information']} is not JSON "
                           f"({exc}; {hint} --force)") from exc
    return SetInput(record_path=record_path, record=record, levels=levels, collider_levels=collider,
                    rates=rates, information=information if isinstance(information, dict) else {})


def _record_path(spec: str | int | Path, molecule_dir: Path | None) -> Path:
    """The record of a set from a record path, a set directory or an ID."""
    path = Path(str(spec)).expanduser()
    if path.is_file():
        return path
    if path.is_dir():
        record = path.with_name(path.name + ".json")
        if not record.is_file():
            raise CombineError(f"BASECOL set directory {path} has no record {record.name} "
                               "(run the BASECOL download of the set again)")
        return record
    text = str(spec).strip()
    if not text.isdigit():
        raise CombineError(f"BASECOL set {spec!r}: not a record (.json), set directory or BASECOL ID")
    if molecule_dir is None:
        raise CombineError(f"BASECOL set {text}: the directory of the downloaded sets is not known")
    found = sorted(Path(molecule_dir).glob(f"{int(text)}_*.json"))
    if not found:
        raise CombineError(f"BASECOL set {text} not found in {molecule_dir} "
                           f"(run: astrolinedata download <molecule> --db basecol --dataset {text})")
    if len(found) > 1:
        raise CombineError(f"BASECOL set {text}: several records in {molecule_dir}: "
                           + ", ".join(p.name for p in found))
    return found[0]


# ------------------------------------------------------------------ combine
def combine_data(
    cdms: LamdaData,
    cdms_meta: dict,
    sets: list[SetInput],
    *,
    split: str = "statistical",
    numax: float | None = None,
    all_levels: bool = False,
    allow_unit_dipole: bool = False,
    cdms_quanta: tuple[str, ...] | None = None,
) -> tuple[LamdaData, CombineReport]:
    """Combine CDMS levels and lines with the rates of BASECOL sets.

    Parameters
    ----------
    cdms : pylamda.LamdaData
        The CDMS file (written by the ``cdms`` backend); its level quantum numbers are
        the values joined by ``_`` (``"1_1.5"``).
    cdms_meta : dict
        Its metadata (``.json``); ``cdms.quanta`` are the names of the quantum numbers.
    sets : list of SetInput
        The BASECOL sets (:func:`read_set`), at most one per LAMDA partner.
    split : str, optional
        How rates of a coarse BASECOL level are split over its CDMS levels; only
        ``"statistical"``: k(u -> l) = k(U -> L) g_l / sum of g over L.
    numax : float or None, optional
        Drop the levels above this energy [cm-1], with their lines and rates.
    all_levels : bool, optional
        Keep all CDMS levels; default: only the CDMS levels with a collision rate of at
        least one set.
    allow_unit_dipole : bool, optional
        Accept a CDMS entry with a unit dipole moment that is not fixed (warning only).
    cdms_quanta : tuple of str or None, optional
        Names of the CDMS quantum numbers (``("N", "J")``); replaces ``cdms.quanta`` of
        the metadata (the CDMS format can have several meanings, e.g. 112: N, J or J, F).

    Returns
    -------
    data : pylamda.LamdaData
        The CDMS levels and lines (selected and renumbered) with one collision set per
        BASECOL set, in the order of the partner IDs.
    report : CombineReport
        Summary and warnings.

    Raises
    ------
    CombineError
        If the inputs cannot be combined without wrong or invented data: no quantum-number
        names, partner problems, a unit dipole moment, another molecule or a non-linear
        target, levels that do not match, no rates for collider level 1.
    """
    report = CombineReport()
    cmeta = cdms_meta.get("cdms") if isinstance(cdms_meta.get("cdms"), dict) else {}
    molecule = cdms_meta.get("molecule") or cdms.molecule
    _check_cdms_input(cdms_meta, molecule)
    # rule 1: names of the CDMS quantum numbers
    names, source = _cdms_names(cmeta, cdms_quanta, molecule)
    values = _cdms_values(cdms, names, source)
    if split not in SPLIT_METHODS:
        raise CombineError(f"split method {split!r} is not available (only: {', '.join(SPLIT_METHODS)})")
    if not sets:
        raise CombineError("no BASECOL set given")
    report.lines.append(
        f"CDMS: {molecule} {cdms_meta.get('isotopologue', '')} ({cdms_meta.get('dataset', '?')}, "
        f"version {cmeta.get('version', '?')}): {cdms.n_levels} levels, {cdms.n_lines} lines")
    report.lines.append(f"CDMS quantum numbers: {', '.join(names)} (from {source})")
    # rule 2: partners
    _check_partners(sets)
    # rule 3: unit dipole moment
    _check_dipole(cmeta, molecule, allow_unit_dipole, report)
    # rules 4-7 per set
    results: list[tuple[SetInput, list[np.ndarray], dict[tuple[int, int], np.ndarray]]] = []
    for s in sets:
        _check_target(s, cdms, cdms_meta, report)
        groups = _match_levels(s, cdms, names, values, source, cdms_meta, report)
        down = _downward_rates(s, cdms, groups, report)
        rates = _split_rates(s, cdms, groups, down, report)
        results.append((s, groups, rates))
    # rule 8: levels
    data = _select(cdms, results, numax, all_levels, report)
    return data, report


def _check_cdms_input(cdms_meta: dict, molecule: str) -> None:
    """The input must be a CDMS file written by ``--db cdms``, not a LAMDA or combined file."""
    database = cdms_meta.get("database")
    if database != "cdms":
        raise CombineError(
            f"input file of {molecule} is not a CDMS file (database {database!r} in its .json); combine "
            f"needs the levels and lines of CDMS: ald download {molecule} --db cdms --force")
    if "combined" in cdms_meta:
        raise CombineError(
            f"input file of {molecule} was made by combine already (it has a 'combined' entry); use the CDMS "
            f"file itself: ald download {molecule} --db cdms")


def _cdms_names(cmeta: dict, override: tuple[str, ...] | None, molecule: str) -> tuple[tuple[str, ...], str]:
    """Names of the CDMS quantum numbers and where they come from (rule 1)."""
    if override:
        names = tuple(str(n).strip() for n in override)
        source = "--cdms-quanta"
    else:
        stored = cmeta.get("quanta")
        if not stored:
            raise CombineError(
                f"CDMS file of {molecule}: the metadata (.json) have no names of the quantum numbers "
                f"(cdms.quanta); convert the CDMS entry again: ald download {molecule} --db cdms --force "
                "(or give the names with --cdms-quanta)")
        names = tuple(str(n) for n in stored)
        source = f"CDMS QNFMT {cmeta.get('qnfmt', '?')}"
    if not all(names) or len(set(names)) != len(names):
        raise CombineError(f"CDMS quantum-number names {', '.join(names)} ({source}): empty or repeated "
                           "names; check --cdms-quanta")
    return names, source


def _cdms_values(cdms: LamdaData, names: tuple[str, ...], source: str) -> np.ndarray:
    """Quantum numbers of the CDMS levels, shape (n_levels, len(names))."""
    out = np.zeros((cdms.n_levels, len(names)))
    for i, label in enumerate(cdms.level_quanta):
        parts = label.split("_") if label.strip() else []
        if len(parts) != len(names):
            raise CombineError(
                f"CDMS level {i + 1} has {len(parts)} quantum numbers ({label!r}), but {len(names)} names "
                f"are given ({', '.join(names)}, from {source}); check --cdms-quanta")
        try:
            out[i] = [float(p) for p in parts]
        except ValueError as exc:
            raise CombineError(f"CDMS level {i + 1}: quantum numbers {label!r} are not numbers") from exc
    return out


def _check_partners(sets: list[SetInput]) -> None:
    """One set per LAMDA partner, no H2 together with p-H2 or o-H2 (rule 2)."""
    by_partner: dict[int, SetInput] = {}
    for s in sets:
        raw = s.basecol.get("partner_id")
        if raw is None:
            raise CombineError(f"BASECOL set {s.set_id}: the collider {s.basecol.get('partner', '?')} is not "
                               "a LAMDA collision partner")
        try:
            pid = int(raw)
        except (TypeError, ValueError) as exc:
            raise CombineError(f"BASECOL set {s.set_id}: partner ID {raw!r} is not an integer") from exc
        if pid in by_partner:
            other = by_partner[pid]
            raise CombineError(
                f"BASECOL sets {other.set_id} and {s.set_id} have the same collision partner "
                f"{s.basecol.get('partner', '?')} (ID {pid}); give one set per partner")
        by_partner[pid] = s
    if 1 in by_partner and (2 in by_partner or 3 in by_partner):
        h2 = by_partner[1]
        other = by_partner.get(2) or by_partner[3]
        raise CombineError(
            f"BASECOL sets {h2.set_id} (H2) and {other.set_id} ({other.basecol.get('partner', '?')}): H2 "
            "together with p-H2 or o-H2 counts the same collisions twice; give H2 or p-H2/o-H2")


def _check_dipole(cmeta: dict, molecule: str, allow: bool, report: CombineReport) -> None:
    """Stop for a unit dipole moment that is not fixed (rule 3)."""
    if not cmeta.get("unit_dipole") or float(cmeta.get("dipole_factor") or 1.0) != 1.0:
        return
    text = (f"CDMS {molecule}: the entry uses a unit dipole moment (mu = 1 D) and it is not fixed "
            "(no entry in cdms_dipoles.json): the Einstein A values are wrong by mu^2")
    if not allow:
        raise CombineError(f"{text}; add the dipole moment and convert again, or use --allow-unit-dipole")
    report.warnings.append(text + " (--allow-unit-dipole)")


def _charge_suffix(charge: int) -> str:
    """``_p``/``_m`` notation of a charge (``_p2`` for +2)."""
    if charge == 0:
        return ""
    return ("_p" if charge > 0 else "_m") + (str(abs(charge)) if abs(charge) > 1 else "")


def _target(s: SetInput) -> tuple[str, tuple[frozenset, str] | None]:
    """Name and element composition (with charge) of the BASECOL target of a set."""
    element = ((s.information.get("energyTableTarget") or {}).get("symmetricElement") or {})
    formula = element.get("stoichiometricFormula") or s.record.get("formula") or s.record.get("molecule") or ""
    name = element.get("designation") or s.record.get("formula") or formula
    comp = formula_composition(formula) if formula else None
    if comp is not None and isinstance(element.get("charge"), int):
        comp = (comp[0], _charge_suffix(element["charge"]))
    return name, comp


def _check_target(s: SetInput, cdms: LamdaData, cdms_meta: dict, report: CombineReport) -> None:
    """Linear target and the same molecule as the CDMS file (rule 4)."""
    case = s.basecol.get("case")
    if case not in LINEAR_CASES:
        raise CombineError(f"BASECOL set {s.set_id}: the target case {case!r} is not a linear molecule "
                           f"({', '.join(LINEAR_CASES)}); combine supports linear molecules only")
    slug = cdms_meta.get("isotopologue") or cdms_meta.get("iso_slug") or ""
    cdms_name = cdms_meta.get("molecule") or cdms.molecule
    cdms_comp = slug_composition(slug) if slug else None
    if cdms_comp is None:
        cdms_comp = formula_composition(cdms_name)
    name, comp = _target(s)
    if cdms_comp is None or comp is None:
        raise CombineError(f"BASECOL set {s.set_id}: cannot compare the target {name!r} with the CDMS "
                           f"molecule {cdms_name!r} ({slug or 'no iso slug'})")
    if comp != cdms_comp:
        raise CombineError(f"BASECOL set {s.set_id} is for {name}, the CDMS file for {cdms_name} "
                           f"({slug or 'no iso slug'}): other molecule or charge")
    basecol_slug = s.record.get("isotopologue") or ""
    if basecol_slug and slug and basecol_slug != slug:
        report.warnings.append(
            f"BASECOL set {s.set_id}: rates for {basecol_slug}, CDMS levels of {slug} (BASECOL often has "
            "the rates of the main isotopologue only)")


def _label(names: tuple[str, ...], values: tuple[float, ...]) -> str:
    """``N=4`` or ``J=1, F=2``."""
    return ", ".join(f"{n}={v:g}" for n, v in zip(names, values))


def _match_levels(
    s: SetInput, cdms: LamdaData, names: tuple[str, ...], values: np.ndarray, source: str,
    cdms_meta: dict, report: CombineReport,
) -> list[np.ndarray]:
    """The group of CDMS levels (0-based indices) of each BASECOL level (rule 5)."""
    bnames = s.levels.names
    if not bnames or not set(bnames) <= set(names):
        raise CombineError(
            f"BASECOL set {s.set_id}: the quantum numbers {', '.join(bnames) or '(none)'} are not all in the "
            f"CDMS quantum numbers {', '.join(names)} (from {source}): BASECOL finer than CDMS, or other "
            "names; if the CDMS names are wrong, give them with --cdms-quanta (e.g. --cdms-quanta J,F)")
    columns = values[:, [names.index(n) for n in bnames]]
    equal = set(bnames) == set(names)
    owner = np.full(cdms.n_levels, -1)
    groups: list[np.ndarray] = []
    g, e = cdms.level_g, cdms.level_energy
    for b, q in enumerate(s.levels.quanta):
        label = _label(bnames, q)
        group = np.flatnonzero(np.all(np.abs(columns - np.asarray(q)) < QUANTA_TOL, axis=1))
        if len(group) == 0:
            e_max = (cdms_meta.get("cdms") or {}).get("e_max")
            hint = f" (the CDMS file has levels up to {e_max} cm-1 only)" if e_max else ""
            raise CombineError(f"BASECOL set {s.set_id}: level {b + 1} ({label}, {s.levels.energy[b]:g} cm-1) "
                               f"has no CDMS level{hint}")
        if equal and len(group) > 1:
            raise CombineError(f"BASECOL set {s.set_id}: level {b + 1} ({label}) matches {len(group)} CDMS "
                               "levels with the same quantum numbers")
        taken = owner[group] >= 0
        if taken.any():
            raise CombineError(f"BASECOL set {s.set_id}: levels {owner[group][taken][0] + 1} and {b + 1} have "
                               f"the same quantum numbers ({label})")
        owner[group] = b
        groups.append(group)
        _check_spread(s, b, label, group, e, names, source)
        e_bar = float((g[group] * e[group]).sum() / g[group].sum())
        diff = abs(s.levels.energy[b] - e_bar)
        if diff > max(0.1, 0.01 * e_bar):
            report.warnings.append(
                f"BASECOL set {s.set_id}: level {b + 1} ({label}) energy {s.levels.energy[b]:g} cm-1, CDMS "
                f"{e_bar:.6g} cm-1 (difference {diff:.3g} cm-1); the CDMS energies are used")
    n_split = sum(len(grp) > 1 for grp in groups)
    n_cdms = sum(len(grp) for grp in groups)
    how = "1:1" if n_split == 0 else f"{n_split} BASECOL levels split (statistical, Faure & Lique 2012)"
    report.lines.append(
        f"BASECOL {s.set_id} ({s.basecol.get('partner', '?')}, partner ID {s.basecol.get('partner_id')}, "
        f"version {s.basecol.get('version_date') or '?'}): "
        f"{len(groups)} levels ({', '.join(bnames)}) -> {n_cdms} CDMS levels, {how}")
    return groups


def _check_spread(
    s: SetInput, b: int, label: str, group: np.ndarray, energy: np.ndarray, names: tuple[str, ...], source: str,
) -> None:
    """Stop if the CDMS levels of one BASECOL level are not one physical level.

    A CDMS quantum number that BASECOL does not have (``v`` with a BASECOL set in ``J``
    only) can put physically different states (v = 0 and v = 1) into one group. Fine and
    hyperfine structure is small compared with the distance of the other BASECOL levels:
    the spread of the CDMS energies in the group must not exceed half the gap from the
    BASECOL level to the nearest BASECOL level with another energy.
    """
    if len(group) < 2:
        return
    spread = float(energy[group].max() - energy[group].min())
    e_b = s.levels.energy
    gaps = np.abs(np.delete(e_b, b) - e_b[b])
    gaps = gaps[gaps > ENERGY_TIE]
    if len(gaps) == 0:
        return
    limit = 0.5 * float(gaps.min())
    if spread > limit:
        raise CombineError(
            f"BASECOL set {s.set_id}: level {b + 1} ({label}) matches {len(group)} CDMS levels with an energy "
            f"spread {spread:.6g} cm-1, more than half the gap to the nearest other BASECOL level "
            f"({limit:.6g} cm-1): these CDMS levels are not the structure of one BASECOL level. A CDMS quantum "
            f"number that BASECOL does not have ({', '.join(n for n in names if n not in s.levels.names)}) "
            f"probably separates other states; check --cdms-quanta (CDMS names {', '.join(names)}, from {source})")


def collider_level(s: SetInput) -> str:
    """Name of the collider level that :func:`combine_data` uses: level 1 of the collider table.

    Parameters
    ----------
    s : SetInput
        A set (:func:`read_set`).

    Returns
    -------
    str
        Partner and quantum numbers of collider level 1, e.g. ``"p-H2 J=0"`` or
        ``"e S=0.5"``.

    Raises
    ------
    CombineError
        If the collider table is empty, or level 1 is not its lowest level.
    """
    table = s.collider_levels
    partner = s.basecol.get("partner", "?")
    if len(table.energy) == 0:
        raise CombineError(f"BASECOL set {s.set_id}: the collider table ({partner}) has no levels")
    label = f"{partner} {_label(table.names, table.quanta[0])}".strip()
    lowest = int(np.argmin(table.energy))
    if table.energy[0] > table.energy[lowest] + ENERGY_TIE:
        raise CombineError(
            f"BASECOL set {s.set_id}: collider level 1 ({label}, {table.energy[0]:g} cm-1) is not the lowest "
            f"level of the collider table (level {lowest + 1}: {table.energy[lowest]:g} cm-1); combine uses "
            "the rows of collider level 1 as those of the lowest collider level")
    return label


def _detailed_balance(k_up: np.ndarray, g_low: float, g_up: float, e_up: float, e_low: float,
                      t: np.ndarray) -> np.ndarray:
    """Downward rates from upward rates: k_up (g_low / g_up) exp(C2 (e_up - e_low) / T)."""
    out = np.zeros_like(k_up)
    pos = k_up > 0
    out[pos] = np.exp(np.log(k_up[pos]) + np.log(g_low / g_up) + C2 * (e_up - e_low) / t[pos])
    return out


def _downward_rates(
    s: SetInput, cdms: LamdaData, groups: list[np.ndarray], report: CombineReport,
) -> dict[tuple[int, int], np.ndarray]:
    """Downward rates between BASECOL levels (0-based upper, lower) for collider level 1 (rule 6)."""
    r = s.rates
    t = r.temperatures
    if len(t) == 0 or not np.all(np.isfinite(t)) or np.any(t <= 0):
        raise CombineError(f"BASECOL set {s.set_id}: temperatures must be positive ({t.tolist()})")
    collider = collider_level(s)
    use = (r.collider_initial == 1) & (r.collider_final == 1)
    if not use.any():
        found = sorted(set(zip(r.collider_initial.tolist(), r.collider_final.tolist())))
        raise CombineError(
            f"BASECOL set {s.set_id}: no rates for collider level 1 (rows with collider initial = final = 1; "
            f"the set has {found[:5]}); combine uses the lowest collider level only")
    n = len(groups)
    rows = np.flatnonzero(use)
    bad = (r.initial[rows] < 1) | (r.initial[rows] > n) | (r.final[rows] < 1) | (r.final[rows] > n)
    if bad.any():
        k = rows[bad][0]
        raise CombineError(f"BASECOL set {s.set_id}: rate row {k + 1} names level {r.initial[k]} -> {r.final[k]}, "
                           f"the level table has {n} levels")
    if not np.all(np.isfinite(r.rates[rows])) or np.any(r.rates[rows] < 0):
        raise CombineError(f"BASECOL set {s.set_id}: negative or invalid rate coefficients")
    g, e = cdms.level_g, cdms.level_energy
    big_g = np.array([g[grp].sum() for grp in groups])
    e_bar = np.array([(g[grp] * e[grp]).sum() / g[grp].sum() for grp in groups])
    down: dict[tuple[int, int], np.ndarray] = {}
    up: dict[tuple[int, int], np.ndarray] = {}
    elastic = 0
    for k in rows:
        i, f = int(r.initial[k]) - 1, int(r.final[k]) - 1
        if i == f:
            elastic += 1
            continue
        de = e_bar[i] - e_bar[f]
        is_down = de > ENERGY_TIE or (abs(de) <= ENERGY_TIE and i > f)
        key = (i, f) if is_down else (f, i)
        target = down if is_down else up
        if key in target:
            raise CombineError(f"BASECOL set {s.set_id}: two rate rows for level {i + 1} -> {f + 1}")
        target[key] = r.rates[k]
    from_up = 0
    off: list[tuple[float, tuple[int, int]]] = []
    zero_points, zero_some, zero_all = 0, 0, 0  # k(up) = 0 where the downward rate comes from it
    unchecked = 0  # k(up) = 0, downward rate given: not checked against detailed balance
    for (hi, lo), k_up in up.items():
        k_db = _detailed_balance(k_up, big_g[lo], big_g[hi], e_bar[hi], e_bar[lo], t)
        zero = k_up <= 0
        if (hi, lo) not in down:
            down[(hi, lo)] = k_db
            from_up += 1
            if zero.any():
                zero_points += int(zero.sum())
                zero_all += int(zero.all())
                zero_some += int(not zero.all())
            continue
        k_down = down[(hi, lo)]
        unchecked += int(zero.sum())
        if zero.all():
            continue
        dev = np.abs(k_down[~zero] / k_db[~zero] - 1)
        if dev.max() > DB_TOLERANCE:
            off.append((float(dev.max()), (hi, lo)))
    if not down:
        raise CombineError(f"BASECOL set {s.set_id}: no rates between different levels for collider level 1")
    lines = [f"BASECOL {s.set_id}: {len(down)} level pairs with rates, T = {t[0]:g}-{t[-1]:g} K "
             f"({len(t)} temperatures), collider level 1 ({collider}) only ({len(rows)} of {len(r.initial)} "
             "rows used" + (f", {elastic} elastic rows ignored" if elastic else "") + ")"]
    if from_up:
        lines.append(f"BASECOL {s.set_id}: {from_up} downward rates from the upward rates by detailed balance "
                     "(CDMS energies and weights)")
    if unchecked:
        lines.append(f"BASECOL {s.set_id}: the upward rate is 0 at {unchecked} (level pair, T) points where the "
                     "downward rate is given; these points are not checked against detailed balance")
    report.lines.extend(lines)
    if zero_points:
        report.warnings.append(
            f"BASECOL set {s.set_id}: the upward rate is 0 at {zero_points} (level pair, T) points: "
            f"{zero_some} level pair(s) at some temperatures, {zero_all} level pair(s) at all temperatures; "
            "the downward rates from detailed balance are 0 there (BASECOL gives no value above 0)")
    if off:
        worst, (hi, lo) = max(off)
        report.warnings.append(
            f"BASECOL set {s.set_id}: downward and upward rates differ from detailed balance by more than "
            f"{DB_TOLERANCE:.0%} for {len(off)} level pairs (largest {worst:.1%}: levels {hi + 1} -> {lo + 1}); "
            "the downward rates are used")
    return down


def _above(cdms: LamdaData, a: int, b: int) -> bool:
    """Whether CDMS level ``a`` is the upper level of a pair: higher energy, or higher index if equal."""
    de = cdms.level_energy[a] - cdms.level_energy[b]
    return bool(de > ENERGY_TIE or (abs(de) <= ENERGY_TIE and a > b))


def _split_rates(
    s: SetInput, cdms: LamdaData, groups: list[np.ndarray], down: dict[tuple[int, int], np.ndarray],
    report: CombineReport,
) -> dict[tuple[int, int], np.ndarray]:
    """Rates between CDMS levels (0-based upper, lower), statistical split (rule 7)."""
    g, e = cdms.level_g, cdms.level_energy
    t = s.rates.temperatures
    out: dict[tuple[int, int], np.ndarray] = {}
    turned = 0
    for (hi, lo), k in down.items():
        lows = groups[lo]
        g_sum = g[lows].sum()
        for u in groups[hi]:
            for low in lows:
                k_ul = k * (g[low] / g_sum)
                if _above(cdms, u, low):
                    key, value = (int(u), int(low)), k_ul
                else:  # CDMS order differs from the BASECOL order: the rate of the other direction
                    key = (int(low), int(u))
                    value = _detailed_balance(k_ul, g[u], g[low], e[low], e[u], t)
                    turned += 1
                if key in out:
                    raise CombineError(
                        f"BASECOL set {s.set_id}: two rates for CDMS levels {key[0] + 1} -> {key[1] + 1}")
                out[key] = value
    if turned:
        report.warnings.append(
            f"BASECOL set {s.set_id}: for {turned} rates the CDMS order of the two levels (energy, or level "
            "index for equal energies) differs from the BASECOL order; these rates are written for the other "
            "direction, converted by detailed balance")
    return out


# ------------------------------------------------------------------ levels and output
def _first_author(s: SetInput) -> str:
    """Family name of the first author of the main article of a set ("" if unknown)."""
    refs = s.information.get("references") or {}
    article = refs.get("mainArticle") or next(iter(refs.get("articles") or []), None) or {}
    authors = str(article.get("authors") or "").strip()
    return authors.split(";")[0].split(",")[0].strip() if authors else ""


def _reference(s: SetInput, split: bool) -> str:
    """Reference text of the partner line of a set."""
    refs = s.information.get("references") or {}
    doi = ((refs.get("mainArticle") or {}).get("doi") or next(iter(s.basecol.get("dois") or []), "")).strip()
    who = " ".join(str(x) for x in (_first_author(s), s.basecol.get("year") or "") if x)
    text = f"BASECOL {s.set_id}: " + ", ".join(x for x in (who, doi_text(doi)) if x)
    return text + (f"; {SPLIT_NOTE}" if split else "")


def _select(
    cdms: LamdaData,
    results: list[tuple[SetInput, list[np.ndarray], dict[tuple[int, int], np.ndarray]]],
    numax: float | None,
    all_levels: bool,
    report: CombineReport,
) -> LamdaData:
    """Select and renumber the levels, keep lines and rates between kept levels (rules 8, 9)."""
    n = cdms.n_levels
    with_rates = np.zeros(n, bool)  # CDMS levels with a rate of at least one set (design 3.3 step 6)
    for _, _, rates in results:
        for u, lo in rates:
            with_rates[[u, lo]] = True
    keep = np.ones(n, bool) if all_levels else with_rates.copy()
    selected = int(keep.sum())
    lines_selected = int((keep[cdms.line_up - 1] & keep[cdms.line_low - 1]).sum())
    if numax is not None:
        keep &= cdms.level_energy <= numax
    if not keep.any():
        raise CombineError(f"no level left (numax = {numax} cm-1)")
    new_index = np.cumsum(keep)  # 1-based new number of a kept level
    line_keep = keep[cdms.line_up - 1] & keep[cdms.line_low - 1]
    collisions: list[CollisionSet] = []
    dropped_rates: list[str] = []
    for s, groups, rates in results:
        pairs = sorted(((int(new_index[u]), int(new_index[lo]), k) for (u, lo), k in rates.items()
                        if keep[u] and keep[lo]), key=lambda p: (p[0], p[1]))
        if len(pairs) < len(rates):
            dropped_rates.append(f"{len(rates) - len(pairs)} rates of BASECOL {s.set_id}")
        if not pairs:
            raise CombineError(f"BASECOL set {s.set_id}: no rates left between the kept levels (numax = {numax} cm-1)")
        partial = [str(b + 1) for b, grp in enumerate(groups) if 0 < keep[grp].sum() < len(grp)]
        if partial and numax is not None:
            report.warnings.append(f"BASECOL set {s.set_id}: numax = {numax:g} cm-1 keeps only some of the CDMS "
                                   f"levels of BASECOL level(s) {', '.join(partial)}")
        split = any(len(grp) > 1 for grp in groups)
        digits = max(int(s.rates.digits), 1)
        collisions.append(CollisionSet(
            partner_id=int(s.basecol["partner_id"]),
            temperatures=np.asarray(s.rates.temperatures, dtype=float).copy(),
            up=np.array([p[0] for p in pairs], dtype=int),
            low=np.array([p[1] for p in pairs], dtype=int),
            rates=round_significant(np.array([p[2] for p in pairs], dtype=float), digits),
            reference=_reference(s, split),
        ))
        report.lines.append(f"BASECOL {s.set_id} ({s.basecol.get('partner', '?')}): {len(pairs)} rates written")
        report.lines.append(
            f"BASECOL {s.set_id}: rates rounded to {digits} significant digits (as in BASECOL {s.set_id})")
    collisions.sort(key=lambda c: c.partner_id)
    what = "all CDMS levels" if all_levels else "the levels with collision rates"
    report.lines.append(f"Levels: {int(keep.sum())} of {n} CDMS levels ({what}); "
                        f"{int(line_keep.sum())} of {cdms.n_lines} lines")
    if numax is not None:
        report.lines.append(
            f"numax = {numax:g} cm-1: dropped {selected - int(keep.sum())} levels, "
            f"{lines_selected - int(line_keep.sum())} lines"
            + (", " + ", ".join(dropped_rates) if dropped_rates else ", no rates"))
    no_rates = int((keep & ~with_rates).sum())
    if no_rates:
        report.warnings.append(f"{no_rates} levels without collision rates (--all-levels)")
    notes = [x for x in cdms.notes if "No collision data" not in x]
    notes += ["Collision rates: BASECOL (astrolinedata combine)."] + report.lines
    notes += [f"WARNING: {w}" for w in report.warnings]
    return replace(
        cdms,
        level_energy=cdms.level_energy[keep].copy(),
        level_g=cdms.level_g[keep].copy(),
        level_quanta=[q for q, k in zip(cdms.level_quanta, keep) if k],
        line_up=new_index[cdms.line_up[line_keep] - 1],
        line_low=new_index[cdms.line_low[line_keep] - 1],
        line_a=cdms.line_a[line_keep].copy(),
        line_freq=cdms.line_freq[line_keep].copy(),
        line_eup=cdms.line_eup[line_keep].copy(),
        collisions=collisions,
        notes=notes,
        source_map=None,
    )


# ------------------------------------------------------------------ writing
def write_combined(
    data: LamdaData,
    report: CombineReport,
    cdms_path: Path,
    cdms_meta: dict,
    sets: list[SetInput],
    options: dict,
    output: Path,
) -> Path:
    """Write the combined data as ``.dat`` (pylamda), ``.json`` and ``.kv``.

    The ``.json`` holds the metadata of the CDMS file with ``dataset`` =
    ``<cdms dataset>+basecol<id>-<id>``, the NLTE summary of ``data``, the record of the
    inputs (``combined``) and the references: those of the CDMS file, BASECOL
    (``Dubernet2024``), the DOIs of the sets and, if rates were split, ``Faure2012``.
    The record is for the user; it is not an interface to rebuild the file.

    Parameters
    ----------
    data : pylamda.LamdaData
        Result of :func:`combine_data`.
    report : CombineReport
        Its report (the warnings are stored in the ``.json``).
    cdms_path : pathlib.Path
        The CDMS ``.dat`` file that was combined (only its name is stored).
    cdms_meta : dict
        Metadata of the CDMS file (not changed).
    sets : list of SetInput
        The BASECOL sets that were combined.
    options : dict
        The options of :func:`combine_data`: ``split``, ``numax``, ``all_levels``,
        ``allow_unit_dipole`` and ``cdms_quanta`` (all optional).
    output : pathlib.Path
        The ``.dat`` file to write; the directory is created, existing files are replaced.

    Returns
    -------
    pathlib.Path
        The ``.dat`` file written.

    Raises
    ------
    OSError
        If a file cannot be written.
    """
    from pylamda import write as write_lamda

    from .backends.nlte import nlte_metadata
    from .metadata import now_iso, write_kv, write_metadata

    output = Path(output)
    cmeta = cdms_meta.get("cdms") if isinstance(cdms_meta.get("cdms"), dict) else {}
    names, source = _cdms_names(cmeta, options.get("cdms_quanta"), cdms_meta.get("molecule") or data.molecule)
    ordered = sorted(sets, key=_id_key)
    ids = set_id_text(sets)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_lamda(data, output)

    meta = copy.deepcopy(cdms_meta)
    meta["created"] = now_iso()
    if meta.get("dataset"):
        meta["dataset"] = f"{meta['dataset']}+basecol{ids}"
    meta.update(nlte_metadata(data))
    meta["combined"] = {
        "cdms_file": Path(cdms_path).name,
        "cdms_tag": cmeta.get("tag"),
        "cdms_version": cmeta.get("version"),
        "cdms_quanta": {"names": list(names), "source": source},
        "sets": [{"id": _numeric_id(s), "version_date": s.basecol.get("version_date"),
                  "partner": s.basecol.get("partner"), "record": s.record_path.name,
                  "collider_level": collider_level(s), "digits": s.rates.digits} for s in ordered],
        "split": options.get("split", "statistical"),
        "collider_level": "lowest",
        "numax": options.get("numax"),
        "all_levels": bool(options.get("all_levels", False)),
        "allow_unit_dipole": bool(options.get("allow_unit_dipole", False)),
        "warnings": list(report.warnings),
    }
    refs = list(meta.get("references", []))
    wanted = [reference("Dubernet2024")]
    for s in ordered:
        wanted += [r for r in s.record.get("references", []) if r.get("key") != "Dubernet2024"]
    if any(SPLIT_NOTE in c.reference for c in data.collisions):
        wanted.append(reference("Faure2012"))
    keys = {r.get("key") for r in refs}
    for ref in wanted:
        if ref.get("key") not in keys:
            refs.append(ref)
            keys.add(ref.get("key"))
    meta["references"] = refs
    meta["files"] = {ext: output.with_suffix(f".{ext}").name for ext in ("dat", "json", "kv")}
    write_kv(output.with_suffix(".kv"), meta)
    write_metadata(output.with_suffix(".json"), meta)
    return output


def _id_key(s: SetInput) -> tuple[bool, int, str]:
    """Sort key of a set: numeric IDs first, in numeric order."""
    return (not s.set_id.isdigit(), int(s.set_id) if s.set_id.isdigit() else 0, s.set_id)


def set_id_text(sets: list[SetInput]) -> str:
    """BASECOL IDs of the sets, sorted and joined by ``-`` (``"384-526"``)."""
    return "-".join(s.set_id for s in sorted(sets, key=_id_key))


def _numeric_id(s: SetInput) -> int | str:
    """BASECOL ID of a set as an integer (the text if it is not a number)."""
    try:
        return int(s.set_id)
    except ValueError:
        return s.set_id
