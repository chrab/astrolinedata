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
    assert ald.search("99Si-16O", config=seeded_cache) == {"hitran": [], "exomol": [], "lamda": [], "emaa": [],
                                                            "chianti": []}


def _fake_fetch(monkeypatch):
    """Record the isotopologues download() would fetch, without downloading."""
    from astrolinedata.backends.exomol import ExomolBackend

    fetched = []
    monkeypatch.setattr(ExomolBackend, "fetch", lambda self, iso, force=False, nu_range=None, smin=None: fetched.append(iso.name) or iso.name)
    return fetched


def test_download_all_isotopologues_skips_unresolvable(seeded_cache, data_dir, monkeypatch):
    """One isotopologue that needs a dataset choice must not stop the others."""
    import json

    data = json.loads((data_dir / "exomol_api_SiO.json").read_text())
    linelist = data["(29Si)(16O)"]["linelist"]
    linelist["TEST2"] = json.loads(json.dumps(linelist["EBJT"]).replace("EBJT", "TEST2"))
    (seeded_cache.cache_for("exomol") / "api" / "SiO.json").write_text(json.dumps(data))
    fetched = _fake_fetch(monkeypatch)

    ald.download("SiO", database="exomol", all_isotopologues=True, config=seeded_cache)
    assert "28Si-16O__SiOUVenIR" in fetched
    assert not any(name.startswith("29Si-16O") for name in fetched)  # skipped: choice needed
    assert len(fetched) == len(set(fetched)) >= 2

    # a dataset only some isotopologues have: the others are skipped
    fetched.clear()
    ald.download("SiO", database="exomol", dataset="SiOUVenIR", all_isotopologues=True, config=seeded_cache)
    assert fetched == ["28Si-16O__SiOUVenIR"]

    # nothing left to download: the first error is raised
    with pytest.raises(NotFoundError, match="NOPE"):
        ald.download("SiO", database="exomol", dataset="NOPE", all_isotopologues=True, config=seeded_cache)


def test_export_references_without_local_data(seeded_cache, tmp_path, monkeypatch, capsys):
    """No local data: nothing to cite, so no (empty) file is written."""
    from astrolinedata.cli import main

    out = tmp_path / "refs.bib"
    assert ald.export_references(out, config=seeded_cache) == 0
    assert not out.exists()
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(seeded_cache.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(seeded_cache.output_dir))
    assert main(["refs", str(out)]) == 1
    assert "not written" in capsys.readouterr().out and not out.exists()


def test_offline_tests_cannot_reach_the_network():
    """conftest refuses real requests outside --network tests (leaks would go unnoticed)."""
    import requests

    from conftest import NetworkAccessError

    with pytest.raises(NetworkAccessError, match="network access in an offline test"):
        requests.get("https://hitran.org", timeout=1)
