"""Command line: program name (astrolinedata / ald) and the console scripts."""

import tomllib
from pathlib import Path

import pytest

from astrolinedata import __version__
from astrolinedata.cli import PROG_NAMES, build_parser, main, prog_name


@pytest.mark.parametrize("argv0, expected", [
    ("/home/x/.pixi/envs/default/bin/ald", "ald"),
    ("/usr/bin/astrolinedata", "astrolinedata"),
    ("ald.exe", "ald"),
    ("-c", "astrolinedata"),
    ("/usr/lib/python3/site-packages/pytest/__main__.py", "astrolinedata"),
    ("", "astrolinedata"),
])
def test_prog_name(argv0, expected):
    assert prog_name(argv0) == expected


def test_help_uses_the_called_name(monkeypatch, capsys):
    monkeypatch.setattr("sys.argv", ["/env/bin/ald", "--help"])
    with pytest.raises(SystemExit):
        main(["--help"])
    out = capsys.readouterr().out
    assert out.startswith("usage: ald ") and "LAMDA, EMAA, CHIANTI, CDMS" in out
    assert build_parser().prog == "astrolinedata"


def test_version_names_the_package(monkeypatch, capsys):
    monkeypatch.setattr("sys.argv", ["ald", "--version"])
    with pytest.raises(SystemExit):
        main(["--version"])
    assert capsys.readouterr().out.strip() == f"astrolinedata {__version__}"


def test_chianti_install(monkeypatch, capsys, tmp_path):
    calls = []

    def install(force=False, config=None):
        calls.append((force, config.cache_dir))
        return config.cache_dir / "chianti" / "database" / "11.0.2"

    monkeypatch.setattr("astrolinedata.api.install_chianti", install)
    monkeypatch.setenv("ASTROLINEDATA_CACHE_DIR", str(tmp_path / "cache"))
    assert main(["chianti", "install"]) == 0
    assert main(["chianti", "install", "--force"]) == 0
    assert calls == [(False, tmp_path / "cache"), (True, tmp_path / "cache")]
    assert f"CHIANTI 11.0.2 database: {tmp_path / 'cache' / 'chianti' / 'database' / '11.0.2'}" \
        in capsys.readouterr().out
    with pytest.raises(SystemExit) as exc:
        main(["chianti"])  # the subcommand is required
    assert exc.value.code == 2


def test_console_scripts():
    pyproject = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text())
    scripts = pyproject["project"]["scripts"]
    assert set(scripts) == set(PROG_NAMES)
    assert set(scripts.values()) == {"astrolinedata.cli:main"}
