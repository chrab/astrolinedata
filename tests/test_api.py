"""Database guessing in the high-level API (offline, seeded catalogues)."""

import pytest

import astrolinedata as ald
from astrolinedata.backends import DatasetChoiceError, NotFoundError


@pytest.mark.parametrize(
    "molecule, iso, dataset, expected",
    [
        ("CO", None, None, ("hitran", "12C-16O", "HITRAN2024")),  # molecule only -> HITRAN
        ("CO", 2, None, ("hitran", "13C-16O", "HITRAN2024")),  # local id -> HITRAN
        ("CO", "36", None, ("hitran", "13C-16O", "HITRAN2024")),  # AFGL code -> HITRAN
        ("SiO", "28Si-16O", None, ("exomol", "28Si-16O", "SiOUVenIR")),  # slug -> ExoMol
        ("SiO", "29Si-16O", None, ("exomol", "29Si-16O", "EBJT")),  # only dataset
        ("SiO", None, "EBJT", ("exomol", "28Si-16O", "EBJT")),  # dataset -> ExoMol
        ("SiO", None, None, ("exomol", "28Si-16O", "SiOUVenIR")),  # not in HITRAN -> ExoMol
        ("ClO", "35Cl-16O", None, ("hitran", "35Cl-16O", "HITRAN2024")),  # not in ExoMol -> HITRAN
        ("CO", None, "HITRAN2024", ("hitran", "12C-16O", "HITRAN2024")),
    ],
)
def test_resolve_guesses_database(seeded_cache, molecule, iso, dataset, expected):
    found = ald.resolve(molecule, iso, dataset=dataset, config=seeded_cache)
    assert (found.database, found.iso_slug, found.dataset) == expected


def test_resolve_explicit_database(seeded_cache):
    assert ald.resolve("CO", "13C-16O", "hitran", config=seeded_cache).database == "hitran"
    assert ald.resolve("CO", "13C-16O", config=seeded_cache).database == "exomol"


def test_resolve_errors(seeded_cache):
    with pytest.raises(NotFoundError):
        ald.resolve("NoSuchMolecule", config=seeded_cache)
    with pytest.raises(NotFoundError):
        ald.resolve("SiO", 2, dataset="EBJT", config=seeded_cache)  # dataset -> ExoMol only
    assert issubclass(DatasetChoiceError, NotFoundError)


def test_datasets(seeded_cache):
    by_iso = ald.datasets("SiO", config=seeded_cache)
    assert len(by_iso) == 5
    only = ald.datasets("SiO", "29si-16o", config=seeded_cache)
    assert list(only) == ["29Si-16O"]


def test_search(seeded_cache):
    # molecule: ExoMol shows all isotopologues, also those without a recommended dataset
    exo = ald.search("SiO", "exomol", config=seeded_cache)["exomol"]
    assert {e.iso_slug for e in exo} == {"28Si-16O", "28Si-17O", "28Si-18O", "29Si-16O", "30Si-16O"}
    main = next(e for e in exo if e.iso_slug == "28Si-16O")
    assert main.extra["recommended"] and main.extra["other_datasets"] == ["Kurucz-SiO", "EBJT"]
    # iso slug: the molecule is found from the composition
    (hit,) = ald.search("29Si-16O", "exomol", config=seeded_cache)["exomol"]
    assert (hit.molecule, hit.dataset, hit.extra["recommended"]) == ("SiO", "EBJT", False)
    (co,) = ald.search("13C-16O", "hitran", config=seeded_cache)["hitran"]
    assert co.local_iso_id == 2
    assert ald.search("99Si-16O", config=seeded_cache) == {"hitran": [], "exomol": []}
