"""Species identification shared by all backends.

This module contains the :class:`Isotopologue` dataclass and helper functions to
convert between HITRAN formulas, iso slugs and directory names, and to compare
molecule formulas.

The shared identifier of an isotopologue is the ExoMol-style "iso slug": atoms
with explicit mass numbers joined by ``-``, consecutive identical atoms merged,
cations marked with ``_p`` (anions with ``_m``). Examples: ``1H2-16O``,
``12C-16O2``, ``1H-2H-16O``, ``12C-1H3-2H``, ``14N-16O_p``, ``1H3_p``.
"""

from __future__ import annotations

import html
import re
from dataclasses import dataclass, field

#: Mass number used when a HITRAN formula gives no explicit mass (most abundant isotope),
#: per element symbol.
#:
#: :meta hide-value:
DEFAULT_MASS_NUMBER = {
    "H": 1, "He": 4, "Li": 7, "Be": 9, "B": 11, "C": 12, "N": 14, "O": 16, "F": 19,
    "Ne": 20, "Na": 23, "Mg": 24, "Al": 27, "Si": 28, "P": 31, "S": 32, "Cl": 35, "Ar": 40,
    "K": 39, "Ca": 40, "Sc": 45, "Ti": 48, "V": 51, "Cr": 52, "Mn": 55, "Fe": 56, "Co": 59,
    "Ni": 58, "Cu": 63, "Zn": 64, "Ge": 74, "Br": 79, "I": 127,
}

#: Standard atomic weight [Da] of the elements H to Zn (Z = 1-30, all elements in
#: CHIANTI): the abridged values of IUPAC 2021 (Prohaska et al. 2022, Pure Appl. Chem.
#: 94, 573, Table 2; for elements with an interval, the conventional value).
#:
#: :meta hide-value:
STANDARD_ATOMIC_WEIGHT = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81, "C": 12.011,
    "N": 14.007, "O": 15.999, "F": 18.998, "Ne": 20.180, "Na": 22.990, "Mg": 24.305,
    "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06, "Cl": 35.45, "Ar": 39.95,
    "K": 39.098, "Ca": 40.078, "Sc": 44.956, "Ti": 47.867, "V": 50.942, "Cr": 51.996,
    "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693, "Cu": 63.546, "Zn": 65.38,
}
# Isotope symbols written as their own element in HITRAN formulas
_ISOTOPE_SYMBOLS = {"D": ("H", 2), "T": ("H", 3)}

_ATOM = re.compile(r"(?:<sup>(\d+)</sup>)?([A-Z][a-z]?)(?:<sub>(\d+)</sub>)?")
_CHARGE = re.compile(r"<sup>\s*([+-])\s*</sup>\s*$")


@dataclass
class Isotopologue:
    """One isotopologue of one dataset in one database.

    Instances are created by the backends from the database catalogues (see
    :func:`~astrolinedata.api.list_species` and :func:`~astrolinedata.api.resolve`).

    Attributes
    ----------
    database : str
        Database name, ``"hitran"`` or ``"exomol"``.
    molecule : str
        Chemical formula of the molecule as used by the database, e.g. ``"H2O"``,
        ``"NO+"``, ``"H3_p"``.
    iso_slug : str
        Shared identifier of the isotopologue (ExoMol-style iso slug), e.g.
        ``"1H2-16O"``.
    dataset : str
        Dataset (line list) name, e.g. ``"HITRAN2024"``, ``"POKAZATEL"``.
    formula : str
        Isotopologue formula as given by the database (plain text). Default: ``""``.
    version : str or None
        Dataset version (ExoMol: ``YYYYMMDD``; HITRAN: the edition name).
        Default: None.
    mass : float or None
        Molar mass [g/mol] (= [Da]). Default: None (unknown).
    abundance : float or None
        Natural (terrestrial) abundance. Default: None (unknown).
    g_i : float or None
        State-independent nuclear-spin degeneracy (HITRAN). Default: None.
    mol_id : int or None
        HITRAN molecule id (M). Default: None.
    local_iso_id : int or None
        HITRAN local isotopologue id (I, 1 = most abundant). Default: None.
    global_id : int or None
        HITRAN global isotopologue id. Default: None.
    afgl : str or None
        AFGL code of the isotopologue (HITRAN). Default: None.
    spin_isomer : str or None
        Nuclear-spin isomer or symmetry species of NLTE data (LAMDA, EMAA):
        ``"ortho"``, ``"para"``, ``"meta"``, ``"A"`` or ``"E"``; None if the data
        covers all levels (always for HITRAN/ExoMol). Default: None.
    extra : dict
        Further database-specific information, e.g. ``"q296"`` (HITRAN) or
        ``"names"`` and ``"recommended"`` (ExoMol). Default: empty.
    """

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
    spin_isomer: str | None = None  # NLTE data: "ortho", "para", "meta", "A", "E"
    extra: dict = field(default_factory=dict)

    @property
    def name(self) -> str:
        """str: File stem in the output directory, ``[<spin_isomer>-]<iso_slug>__<dataset>``.

        E.g. ``12C-16O__HITRAN2024``, ``ortho-1H2-16O__oh2o@daniel``. Without an iso
        slug (an NLTE file not mapped to an isotopologue) the molecule is used.
        """
        prefix = f"{self.spin_isomer}-" if self.spin_isomer else ""
        return f"{prefix}{self.iso_slug or molecule_dirname(self.molecule)}__{self.dataset}"

    @property
    def molecule_dir(self) -> str:
        """str: Directory name of the molecule (see :func:`molecule_dirname`)."""
        return molecule_dirname(self.molecule)

    def describe(self) -> str:
        """Return a one-line human-readable description.

        Returns
        -------
        str
            Database, molecule, iso slug and dataset, plus the HITRAN ids and the
            abundance when they are known.
        """
        isomer = f"{self.spin_isomer}-" if self.spin_isomer else ""
        parts = [f"{self.database}: {self.molecule} {isomer}{self.iso_slug} ({self.dataset})"]
        if self.local_iso_id is not None:
            parts.append(f"M={self.mol_id} I={self.local_iso_id} global={self.global_id}")
        if self.abundance is not None:
            parts.append(f"abundance={self.abundance:.4g}")
        return "  ".join(parts)


def html_to_text(fragment: str) -> str:
    """Strip HTML tags and decode entities.

    Parameters
    ----------
    fragment : str
        HTML fragment, e.g. ``H<sub>2</sub>O``.

    Returns
    -------
    str
        Plain text with surrounding whitespace removed, e.g. ``H2O``.
    """
    return html.unescape(re.sub(r"<[^>]+>", "", fragment)).strip()


def hitran_formula_to_slug(fragment: str) -> str:
    """Convert a HITRAN iso-meta formula to an iso slug.

    Atoms without a mass number get the one from :data:`DEFAULT_MASS_NUMBER`;
    ``D`` and ``T`` become ``2H`` and ``3H``. Consecutive identical atoms are merged.

    Parameters
    ----------
    fragment : str
        Formula as HTML with ``<sup>``/``<sub>`` tags, as on the HITRAN iso-meta page.

    Returns
    -------
    str
        The iso slug.

    Raises
    ------
    ValueError
        If the formula cannot be parsed, is empty, or contains an element without a
        default mass number.

    Examples
    --------
    ::

        H<sub>2</sub><sup>16</sup>O                 -> 1H2-16O
        <sup>12</sup>CH<sub>3</sub>D                -> 12C-1H3-2H
        <sup>14</sup>N<sup>16</sup>O<sup>+</sup>    -> 14N-16O_p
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
    """Convert an iso slug to an isotopologue formula in HITRAN style.

    The style is that of the plain text on the HITRAN iso-meta page: hydrogen is
    written as H/D/T without mass number, all other atoms with their mass number.

    Parameters
    ----------
    slug : str
        Iso slug, e.g. ``"12C-1H3-2H"``; a charge may be given as ``_p``/``_m``
        (``_p2`` for charge 2) or ``+``/``-``.

    Returns
    -------
    str
        The formula, e.g. ``"12CH3D"``. A charge Z is written as Z signs up to 2
        (``16O++``), as sign and number above (``56Fe+12``).

    Raises
    ------
    ValueError
        If ``slug`` is not an iso slug.

    Notes
    -----
    HITRAN itself sometimes repeats an atom instead of using a count
    (``16O16O18O`` for ``16O2-18O``), so for HITRAN data the formula from HITRAN is
    used as is; this function provides the same style for other databases.

    Examples
    --------
    ::

        1H2-16O      -> H216O
        12C-1H3-2H   -> 12CH3D
        24Mg-1H      -> 24MgH
        14N-16O_p    -> 14N16O+
        16O_p2       -> 16O++
        56Fe_p12     -> 56Fe+12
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
    if not charge:
        return "".join(out)
    sign, z = ("+" if charge[1] == "p" else "-"), int(charge[2:] or 1)
    return "".join(out) + (sign * z if z <= 2 else f"{sign}{z}")


def molecule_dirname(molecule: str) -> str:
    """Return a directory-safe molecule name (ExoMol convention for charges).

    A trailing charge is written as ``_p``/``_m``, with the charge number if it is
    larger than 1 (ExoMol's ``_pZ``): ``NO+`` -> ``NO_p``, ``C4H-`` -> ``C4H_m``,
    ``O++`` -> ``O_p2``. A ``-`` inside the name is kept (``c-C3H2``).

    Parameters
    ----------
    molecule : str
        Molecule formula.

    Returns
    -------
    str
        The directory name.
    """
    body, charge = _split_charge(molecule)
    return body + charge


def _canonical(name: str) -> str:
    """Formula with surrounding whitespace removed and charges in ``_p``/``_m`` notation."""
    return molecule_dirname(name.strip())


def molecule_matches(query: str, molecule: str) -> bool:
    """Check whether two molecule formulas are equal, ignoring the charge notation.

    Surrounding whitespace is ignored and ``NO+`` equals ``NO_p``; the comparison
    is case-sensitive.

    Parameters
    ----------
    query : str
        Formula given by the user.
    molecule : str
        Formula of a database entry.

    Returns
    -------
    bool
        True if the formulas match.

    See Also
    --------
    molecule_matches_casefold : The case-insensitive variant.
    """
    return _canonical(query) == _canonical(molecule)


def molecule_matches_casefold(query: str, molecule: str) -> bool:
    """Check whether two molecule formulas are equal, ignoring case and charge notation.

    Parameters
    ----------
    query : str
        Formula given by the user.
    molecule : str
        Formula of a database entry.

    Returns
    -------
    bool
        True if the formulas match.

    See Also
    --------
    molecule_matches : The case-sensitive variant.
    """
    return _canonical(query).casefold() == _canonical(molecule).casefold()


_SLUG_PART = re.compile(r"(\d+)([A-Z][a-z]?)(\d*)")
_FORMULA_PART = re.compile(r"([A-Z][a-z]?)(\d*)")


_CHARGE_SUFFIX = re.compile(r"_([pm])(\d*)$")


def _split_charge(name: str) -> tuple[str, str]:
    """Strip a trailing charge and return it as ``_p``/``_m`` (``_p2`` for charge 2).

    Accepts ``+``/``-`` signs (``O++``) and the ``_p``/``_m``/``_pZ`` suffixes; a
    ``-`` inside a slug or name is a separator, not a charge.
    """
    name = name.strip()
    signs = len(name) - len(name.rstrip("+-"))
    if signs and len(set(name[-signs:])) == 1 and signs < len(name):
        kind = "_p" if name.endswith("+") else "_m"
        return name[:-signs], kind + (str(signs) if signs > 1 else "")
    m = _CHARGE_SUFFIX.search(name)
    if m and m.group(2) != "1":
        return name[: m.start()], m.group(0)
    return name, ""


def slug_composition(slug: str) -> tuple[frozenset, str] | None:
    """Return the element counts of an iso slug, ignoring mass numbers.

    Used to compare an iso slug with a molecule formula (see
    :func:`formula_composition`).

    Parameters
    ----------
    slug : str
        Iso slug, e.g. ``"1H2-16O"``.

    Returns
    -------
    tuple of (frozenset, str) or None
        ``(frozenset of (element, count) pairs, charge suffix)``, e.g.
        ``(frozenset({("H", 2), ("O", 1)}), "")`` for ``1H2-16O``; the charge suffix
        is ``"_p"``, ``"_m"`` or ``""``. None if ``slug`` is not an iso slug.
    """
    body, charge = _split_charge(slug)
    counts: dict[str, int] = {}
    for part in body.split("-"):
        m = _SLUG_PART.fullmatch(part)
        if m is None:
            return None
        counts[m[2]] = counts.get(m[2], 0) + int(m[3] or 1)
    return frozenset(counts.items()), charge


def slug_isotopes(slug: str) -> tuple[frozenset, str] | None:
    """Return the isotopes of an iso slug and their counts, in any order of the atoms.

    Two iso slugs with the same isotopes but another order (``12C-1H2-13C-1H2`` and
    ``13C-12C-1H4``) give the same result. Position isomers (``14N-15N-16O`` and
    ``15N-14N-16O``) do too, so a match is unique only if just one candidate has it.

    Parameters
    ----------
    slug : str
        Iso slug, e.g. ``"12C-1H2-13C-1H2"``.

    Returns
    -------
    tuple of (frozenset, str) or None
        ``(frozenset of (mass number, element, count) triples, charge suffix)``,
        e.g. ``(frozenset({(12, "C", 1), (13, "C", 1), (1, "H", 4)}), "")``. None if
        ``slug`` is not an iso slug.
    """
    body, charge = _split_charge(slug)
    counts: dict[tuple[int, str], int] = {}
    for part in body.split("-"):
        m = _SLUG_PART.fullmatch(part)
        if m is None:
            return None
        key = (int(m[1]), m[2])
        counts[key] = counts.get(key, 0) + int(m[3] or 1)
    return frozenset((mass, el, n) for (mass, el), n in counts.items()), charge


def formula_composition(formula: str) -> tuple[frozenset, str] | None:
    """Return the element counts of a molecular formula.

    Repeated elements are added up, e.g. ``CH3OH`` gives C: 1, H: 4, O: 1.

    Parameters
    ----------
    formula : str
        Molecular formula without mass numbers, e.g. ``"CH3OH"`` or ``"NO+"``.

    Returns
    -------
    tuple of (frozenset, str) or None
        ``(frozenset of (element, count) pairs, charge suffix)`` in the same form as
        :func:`slug_composition`. None if ``formula`` cannot be parsed.
    """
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


@dataclass(frozen=True)
class IsotopeReading:
    """One reading of a formula with mass numbers (see :func:`isotope_formula_readings`).

    Attributes
    ----------
    molecule : str
        Parent molecule: main isotopes, ``D``/``T`` -> ``H`` (``"HCO+"``).
    iso_slug : str
        The isotopologue (``"1H-13C-16O_p"``).
    """

    molecule: str
    iso_slug: str


#: Largest difference between a mass number and the one of :data:`DEFAULT_MASS_NUMBER`
#: that is taken as an isotope (C: 8-16, O: 12-20, S: 28-36, Fe: 52-60).
_MAX_MASS_OFFSET = 4
_ISO_TOKEN = re.compile(r"\d+|[A-Z][a-z]?")


def isotope_formula_readings(text: str) -> list[IsotopeReading]:
    """Read a formula with mass numbers in front of atoms, e.g. ``H13CO+``, ``13CO``, ``C18O``.

    The common notation of isotopologues: a mass number stands directly in front of its
    atom, other atoms are the main isotope; ``D`` and ``T`` are ²H and ³H. A number
    between two atoms can be the count of the first atom, the mass number of the second,
    or both (``H213CO`` = H2 + 13C). It is taken as a mass number only if it is at least
    10 and within :data:`_MAX_MASS_OFFSET` of the main isotope of the atom; a number at
    the start is always a mass number. So ``C2H`` and ``HC3N`` have no isotope reading
    (hydrogen isotopes are written D/T), while ``C18O`` is C + 18O.

    Parameters
    ----------
    text : str
        The formula, with an optional charge (``+``, ``++``, ``-``) at the end and
        optional ``^`` before mass numbers (``H2^13CO``).

    Returns
    -------
    list of IsotopeReading
        All readings with at least one mass number or D/T, each once (usually one).
        Empty if there is none or the text is not such a formula; the readings are not
        checked against a database (see :func:`astrolinedata.api.resolve`).

    Examples
    --------
    ::

        H13CO+   -> HCO+   1H-13C-16O_p
        13C18O   -> CO     13C-18O
        N15NH+   -> N2H+   14N-15N-1H_p
        HDO      -> H2O    1H-2H-16O
        C2H      -> (none: a count, not a mass number)
    """
    s = text.strip().replace("^", "")
    signs = len(s) - len(s.rstrip("+-"))
    charge = s[len(s) - signs:] if signs else ""
    body = s[: len(s) - signs] if signs else s
    if (charge and len(set(charge)) != 1) or not body:
        return []
    tokens = _ISO_TOKEN.findall(body)
    if "".join(tokens) != body or tokens[-1].isdigit() and len(tokens) == 1:
        return []
    # atoms: element and the number that follows it (if any)
    atoms: list[str] = []
    numbers: list[str] = []  # numbers[i]: the digits between atom i-1 and atom i ("" if none)
    lead = ""
    pending = ""
    for tok in tokens:
        if tok.isdigit():
            if pending:
                return []  # two numbers in a row
            pending = tok
        else:
            if tok not in DEFAULT_MASS_NUMBER and tok not in _ISOTOPE_SYMBOLS:
                return []
            if not atoms:
                lead = pending
            else:
                numbers.append(pending)
            atoms.append(tok)
            pending = ""
    tail = pending  # count of the last atom

    def masses_ok(element: str, mass: str, leading: bool) -> bool:
        if element in _ISOTOPE_SYMBOLS or mass.startswith("0"):
            return False
        m = int(mass)
        return abs(m - DEFAULT_MASS_NUMBER[element]) <= _MAX_MASS_OFFSET and (leading or m >= 10)

    if lead and not masses_ok(atoms[0], lead, True):
        return []
    # each number between atoms: split into count (of the atom before) and mass (of the atom after)
    options: list[list[tuple[str, str]]] = []
    for i, num in enumerate(numbers):
        splits = []
        for k in range(len(num) + 1):
            count, mass = num[:k], num[k:]
            if count.startswith("0") or (mass and not masses_ok(atoms[i + 1], mass, False)):
                continue
            splits.append((count, mass))
        if not splits:
            return []
        options.append(splits)

    readings: dict[str, IsotopeReading] = {}
    for choice in _product(options):
        parts = []  # (element, mass, count)
        for i, element in enumerate(atoms):
            mass = lead if i == 0 else choice[i - 1][1]
            count = tail if i == len(atoms) - 1 else choice[i][0]
            if element in _ISOTOPE_SYMBOLS:
                element, iso_mass = _ISOTOPE_SYMBOLS[element]
                mass = str(iso_mass)
            parts.append((element, int(mass) if mass else None, int(count or 1)))
        if all(m is None for _, m, _ in parts) and not any(a in _ISOTOPE_SYMBOLS for a in atoms):
            continue  # no isotope marker: the plain formula
        slug_atoms: list[list] = []
        for element, mass, n in parts:
            mass = mass if mass is not None else DEFAULT_MASS_NUMBER[element]
            if slug_atoms and slug_atoms[-1][:2] == [mass, element]:
                slug_atoms[-1][2] += n
            else:
                slug_atoms.append([mass, element, n])
        parent: list[list] = []
        for element, _, n in parts:
            if parent and parent[-1][0] == element:
                parent[-1][1] += n
            else:
                parent.append([element, n])
        suffix = ""
        if charge:
            suffix = ("_p" if charge[0] == "+" else "_m") + (str(len(charge)) if len(charge) > 1 else "")
        slug = "-".join(f"{m}{el}{n if n > 1 else ''}" for m, el, n in slug_atoms) + suffix
        molecule = "".join(f"{el}{n if n > 1 else ''}" for el, n in parent) + charge
        readings.setdefault(slug, IsotopeReading(molecule, slug))
    return list(readings.values())


def _product(options: list[list]) -> list[tuple]:
    """Cartesian product of the options (one tuple per combination)."""
    out: list[tuple] = [()]
    for opts in options:
        out = [prev + (o,) for prev in out for o in opts]
    return out
