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


@pytest.mark.parametrize("shell, marker", [("bash", "complete -o"), ("zsh", "#compdef")])
def test_print_completion(monkeypatch, capsys, shell, marker):
    """``--print-completion SHELL`` prints a completion script for the called name and exits 0."""
    monkeypatch.setattr("sys.argv", ["/env/bin/ald", "--print-completion", shell])
    with pytest.raises(SystemExit) as exc:
        main(["--print-completion", shell])
    assert exc.value.code == 0
    script = capsys.readouterr().out
    assert marker in script
    # the script completes the name the command was called with
    assert ("complete -o bashdefault -F _shtab_ald ald" in script) if shell == "bash" else script.startswith("#compdef ald")
    for command in ("download", "list", "combine", "refs", "compare"):
        assert command in script
    assert "basecol" in script  # the database choices of "list"


def test_completion_marks_paths():
    """Path arguments complete file names, directory arguments directory names."""
    import shtab

    def actions(parser):
        for action in parser._actions:
            yield parser, action
            for sub in getattr(action, "choices", None) or {}:
                if isinstance(action.choices, dict):
                    yield from actions(action.choices[sub])

    found = {(p.prog.split()[-1], a.dest): getattr(a, "complete", None) for p, a in actions(build_parser("ald"))}
    assert found[("combine", "cdms")] == shtab.FILE
    assert found[("compare", "a")] == shtab.FILE
    assert found[("refs", "output")] == shtab.FILE
    assert found[("fortran", "directory")] == shtab.DIRECTORY
    assert found[("ald", "config")] == shtab.FILE


@pytest.mark.parametrize("name", PROG_NAMES)
def test_stored_bash_completion_is_current(monkeypatch, capsys, name):
    """The bash scripts in ``completions/bash`` (installed with the package) match the CLI.

    If this fails, write them again: ``pixi run completions``.
    """
    stored = Path(__file__).parents[1] / "completions" / "bash" / name
    monkeypatch.setattr("sys.argv", [f"/env/bin/{name}", "--print-completion", "bash"])
    with pytest.raises(SystemExit):
        main(["--print-completion", "bash"])
    assert stored.read_text(encoding="utf-8") == capsys.readouterr().out, "run: pixi run completions"


def test_bash_completion_is_installed_with_the_package():
    """pyproject.toml installs the bash scripts to share/bash-completion/completions."""
    shared = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text())["tool"]["hatch"]["build"][
        "targets"]["wheel"]["shared-data"]
    assert shared == {f"completions/bash/{n}": f"share/bash-completion/completions/{n}" for n in PROG_NAMES}
