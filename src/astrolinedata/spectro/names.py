"""Species names of the JPL and CDMS catalogues -> molecule and iso slug.

Both catalogues name a species by a formula with isotope markers, optionally followed by
the state (CDMS: after a comma; JPL: after a space)::

    CO, v=0          C-13-O          HC-13-N-15, v2=1        CO+, v=0
    D2CO-18          C-13-H3D        O-atom                  C-13-+

A mass number follows its element after a hyphen (``C-13``); ``D`` and ``T`` are
hydrogen isotopes; a trailing ``+``/``-`` is the charge; ``X-atom`` is the atom X.
Names in other notations (isomer prefixes such as ``c-C3H2``, mass numbers in front,
``HC(O)OH``, element groups) are not parsed: they keep the name as molecule and get no
iso slug, i.e. they are listed but not assigned to an isotopologue (as the LAMDA files
outside the curated table).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from ..species import DEFAULT_MASS_NUMBER, hitran_formula_to_slug

#: Element symbol with optional mass number (``C-13``) and count (``H3``); the hyphen
#: after a mass number separates it from the next element.
_TOKEN = re.compile(r"([A-Z][a-z]?)(?:-(\d+))?(\d*)-?")


@dataclass(frozen=True)
class SpeciesName:
    """A parsed JPL/CDMS species name.

    Attributes
    ----------
    name : str
        The name as given by the database (e.g. ``"CO+, v=0"``).
    formula : str
        The formula part (``"CO+"``).
    state : str
        The state part (``"v=0"``; ``""`` if none).
    molecule : str
        Parent molecule (main isotopes, ``D`` -> ``H``), e.g. ``"CO+"`` for ``C-13-O+``,
        ``"H2O"`` for ``HDO``; the formula part if the name cannot be parsed.
    iso_slug : str
        Iso slug (``"13C-16O_p"``), ``""`` if the name cannot be parsed.
    """

    name: str
    formula: str
    state: str
    molecule: str
    iso_slug: str


def split_state(name: str, separator: str = ",") -> tuple[str, str]:
    """Split a species name into formula and state.

    Parameters
    ----------
    name : str
        Species name, e.g. ``"CO, v=0"`` (CDMS) or ``"SH v=0,1"`` (JPL).
    separator : str, optional
        ``","`` for CDMS, ``" "`` for JPL.

    Returns
    -------
    tuple of str
        ``(formula, state)``; the state is ``""`` if there is none.
    """
    name = name.strip()
    head, sep, tail = name.partition(separator)
    return head.strip(), tail.strip() if sep else ""


def parse_species_name(name: str, separator: str = ",") -> SpeciesName:
    """Parse a JPL/CDMS species name.

    Parameters
    ----------
    name : str
        Species name, e.g. ``"HC-13-N-15, v2=1"``.
    separator : str, optional
        Separator of the state: ``","`` (CDMS) or ``" "`` (JPL).

    Returns
    -------
    SpeciesName
        Formula, state, parent molecule and iso slug (``""`` if the formula is not in
        the simple notation described in the module docstring).

    Examples
    --------
    ::

        CO, v=0        -> molecule CO,   iso slug 12C-16O
        C-13-O         -> molecule CO,   iso slug 13C-16O
        CO+, v=0       -> molecule CO+,  iso slug 12C-16O_p
        HDO            -> molecule H2O,  iso slug 1H-2H-16O
        O-atom         -> molecule O,    iso slug 16O
        c-C3H2         -> molecule c-C3H2, no iso slug
    """
    formula, state = split_state(name, separator)
    parsed = _parse_formula(formula)
    if parsed is None:
        return SpeciesName(name.strip(), formula, state, formula, "")
    molecule, slug = parsed
    return SpeciesName(name.strip(), formula, state, molecule, slug)


def _parse_formula(formula: str) -> tuple[str, str] | None:
    """``(parent molecule, iso slug)`` of a formula in the simple notation, else None."""
    body = formula.strip()
    if body.endswith("-atom"):
        body = body[: -len("-atom")]
    charge = ""
    m = re.search(r"-?([+-]+)$", body)
    if m and m.start() > 0 and (m.group(0).startswith("-") or not body[: m.start()].endswith("-")):
        # trailing signs are a charge; "C-13-+" -> "C-13" and "+"
        charge = m.group(1)
        body = body[: m.start()]
        if len(set(charge)) != 1:
            return None
    atoms: list[tuple[str, int | None, int]] = []
    pos = 0
    while pos < len(body):
        t = _TOKEN.match(body, pos)
        if t is None or t.end() == pos:
            return None
        element, mass, count = t.group(1), t.group(2), t.group(3)
        if element in ("D", "T"):
            element, mass = "H", mass or ("2" if element == "D" else "3")
        if element not in DEFAULT_MASS_NUMBER:
            return None
        atoms.append((element, int(mass) if mass else None, int(count or 1)))
        pos = t.end()
    if not atoms or body.endswith("-"):
        return None
    html = "".join(f"<sup>{mass}</sup>" * (mass is not None) + el + (f"<sub>{n}</sub>" if n > 1 else "")
                   for el, mass, n in atoms)
    if charge:
        html += f"<sup>{charge[0]}</sup>"
    try:
        slug = hitran_formula_to_slug(html)
    except ValueError:
        return None
    if len(charge) > 1:  # hitran_formula_to_slug knows single charges only
        slug = slug.removesuffix("_p").removesuffix("_m") + ("_p" if charge[0] == "+" else "_m") + str(len(charge))
    merged: list[list] = []
    for element, _, n in atoms:
        if merged and merged[-1][0] == element:
            merged[-1][1] += n
        else:
            merged.append([element, n])
    molecule = "".join(f"{el}{n if n > 1 else ''}" for el, n in merged) + charge
    return molecule, slug
