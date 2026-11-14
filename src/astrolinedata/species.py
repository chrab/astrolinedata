"""Species identification shared by all backends.

The shared identifier of an isotopologue is the ExoMol-style "iso slug": atoms
with explicit mass numbers joined by ``-``, consecutive identical atoms merged,
cations marked with ``_p``. Examples: ``1H2-16O``, ``12C-16O2``, ``1H-2H-16O``,
``12C-1H3-2H``, ``14N-16O_p``, ``1H3_p``.
"""

from __future__ import annotations

import html
import re
from dataclasses import dataclass, field

# Mass number used when a HITRAN formula gives no explicit mass (most abundant isotope)
DEFAULT_MASS_NUMBER = {
    "H": 1, "He": 4, "Li": 7, "B": 11, "C": 12, "N": 14, "O": 16, "F": 19,
    "Na": 23, "Mg": 24, "Al": 27, "Si": 28, "P": 31, "S": 32, "Cl": 35, "K": 39,
    "Ca": 40, "Ti": 48, "V": 51, "Cr": 52, "Fe": 56, "Ge": 74, "Br": 79, "I": 127,
}
# Isotope symbols written as their own element in HITRAN formulas
_ISOTOPE_SYMBOLS = {"D": ("H", 2), "T": ("H", 3)}

_ATOM = re.compile(r"(?:<sup>(\d+)</sup>)?([A-Z][a-z]?)(?:<sub>(\d+)</sub>)?")
_CHARGE = re.compile(r"<sup>\s*([+-])\s*</sup>\s*$")


@dataclass
class Isotopologue:
    """One isotopologue of one dataset in one database."""

    database: str
    molecule: str  # chemical formula as used by the database, e.g. "H2O", "NO+", "H3_p"
    iso_slug: str  # shared identifier, e.g. "1H2-16O"
    dataset: str  # e.g. "HITRAN2024", "POKAZATEL"
    formula: str = ""  # isotopologue formula as given by the database (plain text)
    version: str | None = None  # dataset version (ExoMol YYYYMMDD)
    mass: float | None = None  # molar mass in g/mol (= Da)
    abundance: float | None = None  # natural (terrestrial) abundance
    g_i: float | None = None  # state-independent nuclear-spin degeneracy (HITRAN)
    # HITRAN identifiers
    mol_id: int | None = None
    local_iso_id: int | None = None
    global_id: int | None = None
    afgl: str | None = None
    extra: dict = field(default_factory=dict)

    @property
    def name(self) -> str:
        """File stem in the output directory: ``<iso_slug>__<dataset>``."""
        return f"{self.iso_slug}__{self.dataset}"

    @property
    def molecule_dir(self) -> str:
        return molecule_dirname(self.molecule)

    def describe(self) -> str:
        parts = [f"{self.database}: {self.molecule} {self.iso_slug} ({self.dataset})"]
        if self.local_iso_id is not None:
            parts.append(f"M={self.mol_id} I={self.local_iso_id} global={self.global_id}")
        if self.abundance is not None:
            parts.append(f"abundance={self.abundance:.4g}")
        return "  ".join(parts)


def html_to_text(fragment: str) -> str:
    """Strip tags and decode entities: ``H<sub>2</sub>O`` -> ``H2O``."""
    return html.unescape(re.sub(r"<[^>]+>", "", fragment)).strip()


def hitran_formula_to_slug(fragment: str) -> str:
    """Convert a HITRAN iso-meta formula (HTML with <sup>/<sub>) to an iso slug.

    ``H<sub>2</sub><sup>16</sup>O`` -> ``1H2-16O``,
    ``<sup>12</sup>CH<sub>3</sub>D`` -> ``12C-1H3-2H``,
    ``<sup>14</sup>N<sup>16</sup>O<sup>+</sup>`` -> ``14N-16O_p``.
    """
    s = html.unescape(fragment).strip().replace(" ", "")
    suffix = ""
    m = _CHARGE.search(s)
    if m:
        suffix = "_p" if m.group(1) == "+" else "_m"
        s = s[: m.start()]

    atoms: list[list] = []
    pos = 0
    while pos < len(s):
        m = _ATOM.match(s, pos)
        if m is None or m.end() == pos:
            raise ValueError(f"cannot parse HITRAN formula {fragment!r} at {s[pos:]!r}")
        mass, element, count = m.groups()
        if element in _ISOTOPE_SYMBOLS:
            element, iso_mass = _ISOTOPE_SYMBOLS[element]
            mass = mass or iso_mass
        if mass is None:
            if element not in DEFAULT_MASS_NUMBER:
                raise ValueError(f"no default mass number for element {element!r} in {fragment!r}")
            mass = DEFAULT_MASS_NUMBER[element]
        atom = [int(mass), element, int(count or 1)]
        if atoms and atoms[-1][:2] == atom[:2]:
            atoms[-1][2] += atom[2]
        else:
            atoms.append(atom)
        pos = m.end()
    if not atoms:
        raise ValueError(f"empty HITRAN formula {fragment!r}")
    return "-".join(f"{mass}{el}{n if n > 1 else ''}" for mass, el, n in atoms) + suffix


_HYDROGEN_SYMBOLS = {1: "H", 2: "D", 3: "T"}


def hitran_style_formula(slug: str) -> str:
    """Isotopologue formula in HITRAN style (plain text of the HITRAN iso-meta page).

    Hydrogen is written as H/D/T without mass number, all other atoms with their
    mass number: ``1H2-16O`` -> ``H216O``, ``12C-1H3-2H`` -> ``12CH3D``,
    ``24Mg-1H`` -> ``24MgH``, ``14N-16O_p`` -> ``14N16O+``.

    HITRAN itself sometimes repeats an atom instead of using a count
    (``16O16O18O`` for ``16O2-18O``), so for HITRAN data the formula from HITRAN is
    used as is; this function provides the same style for other databases.
    """
    body, charge = _split_charge(slug)
    out = []
    for part in body.split("-"):
        m = _SLUG_PART.fullmatch(part)
        if m is None:
            raise ValueError(f"not an iso slug: {slug!r}")
        mass, element, count = int(m[1]), m[2], m[3]
        if element == "H" and mass in _HYDROGEN_SYMBOLS:
            out.append(f"{_HYDROGEN_SYMBOLS[mass]}{count}")
        else:
            out.append(f"{mass}{element}{count}")
    return "".join(out) + {"_p": "+", "_m": "-", "": ""}[charge]


def molecule_dirname(molecule: str) -> str:
    """Directory-safe molecule name (ExoMol convention for charges): ``NO+`` -> ``NO_p``."""
    return molecule.replace("+", "_p").replace("-", "_m")


def _canonical(name: str) -> str:
    return molecule_dirname(name.strip())


def molecule_matches(query: str, molecule: str) -> bool:
    """Exact formula match, ignoring the charge notation (``NO+`` == ``NO_p``)."""
    return _canonical(query) == _canonical(molecule)


def molecule_matches_casefold(query: str, molecule: str) -> bool:
    return _canonical(query).casefold() == _canonical(molecule).casefold()


_SLUG_PART = re.compile(r"(\d+)([A-Z][a-z]?)(\d*)")
_FORMULA_PART = re.compile(r"([A-Z][a-z]?)(\d*)")


def _split_charge(name: str) -> tuple[str, str]:
    """Strip a trailing charge (``+``/``-`` or ``_p``/``_m``); "-" inside a slug is a separator."""
    name = name.strip()
    if name.endswith(("+", "-")):
        return name[:-1], "_p" if name.endswith("+") else "_m"
    for suffix in ("_p", "_m"):
        if name.endswith(suffix):
            return name[: -len(suffix)], suffix
    return name, ""


def slug_composition(slug: str) -> tuple[frozenset, str] | None:
    """Element counts of an iso slug, ignoring mass numbers: ``1H2-16O`` -> {H: 2, O: 1}.

    Returns ``(frozenset of (element, count), charge suffix)``, or None if ``slug``
    is not an iso slug.
    """
    body, charge = _split_charge(slug)
    counts: dict[str, int] = {}
    for part in body.split("-"):
        m = _SLUG_PART.fullmatch(part)
        if m is None:
            return None
        counts[m[2]] = counts.get(m[2], 0) + int(m[3] or 1)
    return frozenset(counts.items()), charge


def formula_composition(formula: str) -> tuple[frozenset, str] | None:
    """Element counts of a molecular formula: ``CH3OH`` -> {C: 1, H: 4, O: 1}."""
    body, charge = _split_charge(formula)
    counts: dict[str, int] = {}
    pos = 0
    for m in _FORMULA_PART.finditer(body):
        if m.start() != pos:
            return None
        counts[m[1]] = counts.get(m[1], 0) + int(m[2] or 1)
        pos = m.end()
    if pos != len(body) or not counts:
        return None
    return frozenset(counts.items()), charge
