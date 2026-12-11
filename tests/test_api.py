"""High-level API: database guessing (offline, seeded catalogues), add_partner."""

from pathlib import Path

import numpy as np
import pytest

import astrolinedata as ald
from astrolinedata.backends import DatasetChoiceError, NotFoundError

DATA = Path(__file__).parent / "data"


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
                                                            "chianti": [], "cdms": [], "basecol": []}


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


def test_add_partner_files(tmp_path, capsys):
    """Add the electrons of a CHIANTI-like file to a LAMDA file: .dat, .json, .kv, CLI."""
    import json

    from astrolinedata.cli import main
    from pylamda import CollisionSet, LamdaData
    from pylamda import read as read_lamda
    from pylamda import write as write_lamda
    from astrolinedata.metadata import read_kv, write_metadata

    target = tmp_path / "lamda" / "16O__oatom@lique.dat"
    target.parent.mkdir()
    write_lamda(read_lamda(DATA / "lamda" / "oatom@lique.dat"), target)
    write_metadata(target.with_suffix(".json"), {
        "database": "lamda", "dataset": "oatom@lique", "kind": "nlte", "molecule": "O",
        "references": [{"key": "Schoier2005", "doi": "10.1051/0004-6361:20041729"}]})
    src = tmp_path / "16O__o_1.dat"
    e = CollisionSet(4, np.array([10.0, 100.0]), np.array([2, 3, 3]), np.array([1, 1, 2]),
                     np.full((3, 2), 1e-9), reference="CHIANTI 11.0.2: Bell et al. 1998")
    write_lamda(LamdaData("O", 15.999, np.array([0.0, 158.265, 226.977]), np.array([5.0, 3.0, 1.0]),
                          ["", "", ""], np.array([2]), np.array([1]), np.array([8.5e-5]), np.array([4744.7]),
                          np.array([227.7]), collisions=[e]), src)
    write_metadata(src.with_suffix(".json"), {
        "database": "chianti", "dataset": "o_1", "database_version": "11.0.2",
        "references": [{"key": "Schoier2005"}, {"key": "Dere1997", "doi": "10.1051/aas:1997368"}]})

    out = ald.add_partner(target, src, "e")
    assert out == target.with_name("16O__oatom@lique+e.dat")
    assert read_lamda(out).partners[-1] == "e"
    meta = json.loads(out.with_suffix(".json").read_text())
    assert meta["dataset"] == "oatom@lique+e" and meta["database"] == "lamda"
    assert [p["name"] for p in meta["collision_partners"]][-1] == "e"
    (added,) = meta["added_partners"]
    assert (added["partner"], added["n_transitions"], added["level_matching"]) == ("e", 3, "energy")
    assert (added["source_file"], added["source_database"], added["source_dataset"],
            added["source_database_version"]) == ("16O__o_1.dat", "chianti", "o_1", "11.0.2")
    assert added["source"] == "chianti o_1 11.0.2"
    assert [r["key"] for r in meta["references"]] == ["Schoier2005", "Dere1997"]  # merged, no duplicates
    assert meta["files"] == {"dat": out.name, "json": out.with_suffix(".json").name, "kv": out.with_suffix(".kv").name}
    assert read_kv(out.with_suffix(".kv"))["partners"].endswith(",e")
    assert str(tmp_path) not in out.read_text()  # only file names, no paths
    with pytest.raises(ValueError, match="must differ from the target"):
        ald.add_partner(target, src, "e", output=target)
    # command line
    assert main(["add-partner", str(target), str(src), "e", "-o", str(tmp_path / "x.dat")]) == 0
    assert "e: 3 transitions added (0 with levels not in the target)" in capsys.readouterr().out
    assert main(["add-partner", str(target), str(src), "H"]) == 2
    assert "already has collision partner H" in capsys.readouterr().err


def test_isotope_formulas(seeded_cache, monkeypatch):
    """Formulas with mass numbers (13CO, H13CN, HDO) are found as parent molecule + iso slug."""
    from astrolinedata.backends.lamda import LamdaBackend

    hits = ald.search("13CO", ["hitran", "lamda"], config=seeded_cache)
    assert [e.iso_slug for e in hits["hitran"]] == ["13C-16O"] and [e.dataset for e in hits["lamda"]] == ["13co"]
    assert [e.dataset for e in ald.search("H13CN", "lamda", config=seeded_cache)["lamda"]] == ["h13cn@xpol"]
    iso = ald.resolve("13CO", config=seeded_cache)  # database guessed: HITRAN
    assert (iso.database, iso.molecule, iso.iso_slug) == ("hitran", "CO", "13C-16O")
    iso = ald.resolve("HDO", database="lamda", config=seeded_cache)
    assert (iso.molecule, iso.iso_slug, iso.dataset) == ("H2O", "1H-2H-16O", "hdo")
    # download: the NLTE path selects the same dataset
    fetched = []
    monkeypatch.setattr(LamdaBackend, "fetch",
                        lambda self, iso, force=False, nu_range=None, smin=None: fetched.append(iso.name) or iso.name)
    ald.download("H13CN", database="lamda", config=seeded_cache)
    assert fetched == ["1H-13C-14N__h13cn@xpol"]
    # known names are not read as isotopes; unknown isotopologues stay not found
    assert ald.resolve("CO", database="lamda", config=seeded_cache).iso_slug == "12C-16O"
    with pytest.raises(NotFoundError):
        ald.resolve("13C17O", database="lamda", config=seeded_cache)


def test_iso_slug_as_molecule(seeded_cache):
    """An iso slug alone (26Al-16O) is read as parent molecule + isotopologue."""
    iso = ald.resolve("26Al-16O", database="exomol", config=seeded_cache)  # in exomol.all
    assert (iso.molecule, iso.iso_slug, iso.dataset) == ("AlO", "26Al-16O", "ATP")
    iso = ald.resolve("29Si-16O", database="exomol", config=seeded_cache)  # not in exomol.all: from SiO
    assert (iso.molecule, iso.iso_slug, iso.name) == ("SiO", "29Si-16O", "29Si-16O__EBJT")
    iso = ald.resolve("26Al-16O", config=seeded_cache)  # database guessed: HITRAN has no AlO
    assert (iso.database, iso.molecule, iso.iso_slug) == ("exomol", "AlO", "26Al-16O")
    iso = ald.resolve("13C-16O", database="lamda", config=seeded_cache)
    assert (iso.molecule, iso.dataset) == ("CO", "13co")
    with pytest.raises(NotFoundError):
        ald.resolve("99Zz-16O", database="exomol", config=seeded_cache)


def test_slug_molecule_only_if_clear():
    """The parent molecule of an iso slug: from the catalogue, else by composition if unique."""
    from types import SimpleNamespace

    from astrolinedata.api import _slug_molecule
    from astrolinedata.species import Isotopologue

    entries = [Isotopologue(database="x", molecule=m, iso_slug=s, dataset="d")
               for m, s in [("HCN", "1H-12C-14N"), ("HNC", "1H-14N-12C"), ("CO", "12C-16O")]]
    be = SimpleNamespace(name="x", catalogue=lambda: entries)
    assert _slug_molecule(be, "1H-14N-12C") == "HNC"  # listed: no guess needed
    assert _slug_molecule(be, "13C-18O") == "CO"  # composition, one molecule
    with pytest.raises(NotFoundError, match="HCN or HNC"):
        _slug_molecule(be, "1H-13C-14N")  # composition of two molecules: no guess
    assert _slug_molecule(be, "12C-32S") is None
    assert _slug_molecule(be, "CO") is None  # not an iso slug


@pytest.mark.parametrize("text, slug", [
    ("12CH213CH2", "12C-1H2-13C-1H2"),  # HITRAN's own formula
    ("13CCH4", "12C-1H2-13C-1H2"),  # short forms: same isotopes, other order
    ("12C13CH4", "12C-1H2-13C-1H2"),
    ("CH213CH2", "12C-1H2-13C-1H2"),  # parent CH2CH2 = C2H4
    ("H2C13CH2", "12C-1H2-13C-1H2"),
    ("14N15N16O", "14N-15N-16O"),  # position isomers: the position decides
    ("N15NO", "14N-15N-16O"),
    ("15NNO", "15N-14N-16O"),
    ("16O12C18O", "16O-12C-18O"),
])
def test_formulas_as_written_or_short(seeded_cache, text, slug):
    """A formula with mass numbers selects the isotopologue with the same isotopes."""
    iso = ald.resolve(text, database="hitran", config=seeded_cache)
    assert iso.iso_slug == slug
    assert [e.iso_slug for e in ald.search(text, "hitran", config=seeded_cache)["hitran"]] == [slug]


def test_formula_matching_two_isotopologues(seeded_cache):
    """Same isotopes as two isotopologues and no position match: ask for the iso slug."""
    with pytest.raises(NotFoundError, match="14N-15N-16O or N2O 15N-14N-16O"):
        ald.resolve("NO15N", database="hitran", config=seeded_cache)
    hits = ald.search("NO15N", "hitran", config=seeded_cache)["hitran"]
    assert [e.iso_slug for e in hits] == ["14N-15N-16O", "15N-14N-16O"]


def test_updates_command_says_what_was_checked(config, tmp_path, monkeypatch, capsys):
    """Without a report: the number of local datasets checked, or that there is no local data."""
    import json

    from astrolinedata.cli import main

    species = config.output_dir / "lamda" / "CO"
    species.mkdir(parents=True)
    (species / "12C-16O__co.json").write_text(json.dumps({"database": "lamda", "dataset": "co"}))
    monkeypatch.setattr(ald.api, "check_updates", lambda databases=None, config=None: [])
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(config.cache_dir))
    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(config.output_dir))
    assert main(["updates", "--db", "lamda", "--db", "emaa"]) == 0
    out = capsys.readouterr().out
    assert "lamda: no updates (1 local dataset checked)" in out
    assert "emaa: no local data, nothing to check" in out
