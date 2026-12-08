import pytest

from astrolinedata.species import (
    DEFAULT_MASS_NUMBER,
    STANDARD_ATOMIC_WEIGHT,
    hitran_formula_to_slug,
    hitran_style_formula,
    html_to_text,
    molecule_dirname,
    molecule_matches,
    molecule_matches_casefold,
)


@pytest.mark.parametrize(
    "formula, slug",
    [
        ("H<sub>2</sub><sup>16</sup>O", "1H2-16O"),
        ("HD<sup>16</sup>O", "1H-2H-16O"),
        ("D<sub>2</sub><sup>16</sup>O", "2H2-16O"),
        ("<sup>12</sup>C<sup>16</sup>O<sub>2</sub>", "12C-16O2"),
        ("<sup>16</sup>O<sup>12</sup>C<sup>18</sup>O", "16O-12C-18O"),
        ("<sup>12</sup>CH<sub>3</sub>D", "12C-1H3-2H"),
        ("<sup>14</sup>N<sup>16</sup>O<sup>+</sup>", "14N-16O_p"),
        ("H<sub>3</sub><sup>+</sup>", "1H3_p"),
        ("HD", "1H-2H"),
        ("<sup>16</sup>O<sup>16</sup>O<sup>18</sup>O", "16O2-18O"),
        ("<sup>12</sup>CH<sub>3</sub><sup>35</sup>Cl", "12C-1H3-35Cl"),
        ("<sup>74</sup>GeH<sub>4</sub>", "74Ge-1H4"),
        ("<sup>12</sup>C<sub>2</sub>H<sub>2</sub>", "12C2-1H2"),
    ],
)
def test_hitran_formula_to_slug(formula, slug):
    assert hitran_formula_to_slug(formula) == slug


def test_unparsable_formula():
    with pytest.raises(ValueError):
        hitran_formula_to_slug("h2o")


def test_html_to_text():
    assert html_to_text("H<sub>2</sub>O") == "H2O"
    assert html_to_text("NO<sup>+</sup>") == "NO+"


def test_molecule_names():
    assert molecule_dirname("NO+") == "NO_p"
    assert molecule_matches("NO+", "NO_p")
    assert not molecule_matches("co", "CO")
    assert molecule_matches_casefold("co", "CO")


def test_compositions():
    from astrolinedata.species import formula_composition, slug_composition

    assert slug_composition("1H2-16O") == formula_composition("H2O")
    assert slug_composition("12C-1H3-16O-1H") == formula_composition("CH3OH")
    assert slug_composition("14N-16O_p") == formula_composition("NO+") == formula_composition("NO_p")
    assert slug_composition("14N-16O_p") != formula_composition("NO")
    assert slug_composition("29Si-16O") == formula_composition("SiO")
    assert slug_composition("SiO") is None and slug_composition("2") is None
    assert formula_composition("(12C)(16O)") is None


@pytest.mark.parametrize("slug, formula", [
    ("1H2-16O", "H216O"), ("14N-16O_p", "14N16O+"), ("16O_p2", "16O++"), ("56Fe_p12", "56Fe+12"),
    ("12C4-1H_m", "12C4H-"),
])
def test_hitran_style_formula(slug, formula):
    assert hitran_style_formula(slug) == formula


def test_standard_atomic_weights():
    assert len(STANDARD_ATOMIC_WEIGHT) == 30 and set(STANDARD_ATOMIC_WEIGHT) <= set(DEFAULT_MASS_NUMBER)
    assert STANDARD_ATOMIC_WEIGHT["Ne"] == 20.180 and STANDARD_ATOMIC_WEIGHT["Fe"] == 55.845
    assert (DEFAULT_MASS_NUMBER["Ne"], DEFAULT_MASS_NUMBER["Ar"], DEFAULT_MASS_NUMBER["Ni"]) == (20, 40, 58)


# ------------------------------------------------------------------- isotope formulas
@pytest.mark.parametrize("text, readings", [
    ("H13CO+", [("HCO+", "1H-13C-16O_p")]),
    ("13CO", [("CO", "13C-16O")]),
    ("C18O", [("CO", "12C-18O")]),
    ("C17O", [("CO", "12C-17O")]),
    ("HC15N", [("HCN", "1H-12C-15N")]),
    ("N15NH+", [("N2H+", "14N-15N-1H_p")]),  # the order of the atoms is kept
    ("15NNH+", [("N2H+", "15N-14N-1H_p")]),
    ("HDO", [("H2O", "1H-2H-16O")]),
    ("D2O", [("H2O", "2H2-16O")]),
    ("DCO+", [("HCO+", "2H-12C-16O_p")]),
    ("H213CO", [("H2CO", "1H2-13C-16O")]),  # count 2, mass 13
    ("H2^13CO", [("H2CO", "1H2-13C-16O")]),
    ("29SiO", [("SiO", "29Si-16O")]),
    ("13C+", [("C+", "13C_p")]),
    ("13C18O", [("CO", "13C-18O"), ("C18O", "13C18-16O")]),  # the database decides
    ("C2H", []),   # a count (H isotopes are written D/T)
    ("C3H2", []),
    ("HC3N", []),
    ("CO", []),    # no isotope: the plain formula
    ("O++", []),
    ("c-C3H2", []),
    ("1H-13C-16O_p", []),  # an iso slug, not a formula
])
def test_isotope_formula_readings(text, readings):
    from astrolinedata.species import isotope_formula_readings

    assert [(r.molecule, r.iso_slug) for r in isotope_formula_readings(text)] == readings


def test_slug_isotopes():
    """Isotopes and their counts of an iso slug; the order of the atoms does not matter."""
    from astrolinedata.species import slug_isotopes

    assert slug_isotopes("12C-1H2-13C-1H2") == slug_isotopes("13C-12C-1H4")
    assert slug_isotopes("12C-1H2-13C-1H2") == (frozenset({(12, "C", 1), (13, "C", 1), (1, "H", 4)}), "")
    assert slug_isotopes("14N-15N-16O") == slug_isotopes("15N-14N-16O")  # position isomers: same isotopes
    assert slug_isotopes("12C2-1H4") != slug_isotopes("12C-13C-1H4")
    assert slug_isotopes("1H-12C-16O_p") != slug_isotopes("1H-12C-16O")
    assert slug_isotopes("CO") is None and slug_isotopes("cis-31P2-1H2") is None
