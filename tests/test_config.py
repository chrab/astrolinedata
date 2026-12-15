from pathlib import Path

import pytest

from astrolinedata.config import Config, load_config


def test_defaults():
    cfg = load_config()
    assert cfg.hitran_q_source == "hapi"
    assert cfg.output_format == "par"
    grid = cfg.pf_grid()
    assert grid[0] == 5.0 and grid[-1] == 10000.0 and len(grid) == 2000


def test_file_and_environment(tmp_path, monkeypatch):
    path = tmp_path / "my.toml"
    path.write_text(
        '[paths]\ncache_dir = "/tmp/c"\noutput_dir = "/tmp/o"\n'
        "[partition_function]\ntmax = 3000.0\n"
        '[hitran]\nq_source = "qfile"\n'
        '[output]\nformat = "fits"\n'
        '[exomol]\nmax_transitions = 5000\npyexocross_cache = "auto"\n'
        '[chianti]\nnegative_rates = "drop-temperatures"\n'
    )
    cfg = load_config(path)
    assert cfg.cache_dir == Path("/tmp/c")
    assert cfg.pf_tmax == 3000.0
    assert cfg.hitran_q_source == "qfile"
    assert cfg.output_format == "fits"
    assert 'format = "fits"' in cfg.to_toml()
    assert cfg.exomol_max_transitions == 5000 and "max_transitions = 5000" in cfg.to_toml()
    assert load_config().exomol_max_transitions == 1_000_000
    assert cfg.exomol_pyexocross_cache == "auto" and 'pyexocross_cache = "auto"' in cfg.to_toml()
    assert load_config().exomol_pyexocross_cache == "parquet"
    assert cfg.chianti_negative_rates == "drop-temperatures"
    assert 'negative_rates = "drop-temperatures"' in cfg.to_toml()
    assert load_config().chianti_negative_rates == "zero-low-branch"
    assert str(path) in cfg.sources

    monkeypatch.setenv("ASTROLINEDATA_OUTPUT_DIR", str(tmp_path / "env-out"))
    monkeypatch.setenv("HITRAN_API_KEY", "secret")
    cfg = load_config(path)
    assert cfg.output_dir == tmp_path / "env-out"
    assert cfg.hitran_api_key == "secret"
    assert "secret" not in cfg.to_toml()


def test_download_delay(tmp_path):
    assert Config().download_delay == 0.5
    path = tmp_path / "d.toml"
    path.write_text("[network]\ndelay = 2\n")
    cfg = load_config(path)
    assert cfg.download_delay == 2.0 and "[network]\ndelay = 2.0" in cfg.to_toml()
    path.write_text(cfg.to_toml())
    assert load_config(path).download_delay == 2.0
    for bad in (-1.0, float("inf")):
        with pytest.raises(ValueError, match="network.delay"):
            Config(download_delay=bad)


def test_project_config_in_cwd(tmp_path):
    (tmp_path / "astrolinedata.toml").write_text("[logging]\nverbose = true\n")
    assert load_config().verbose is True


def test_unknown_key(tmp_path):
    path = tmp_path / "bad.toml"
    path.write_text("[paths]\ncachedir = 'x'\n")
    with pytest.raises(ValueError, match="unknown setting"):
        load_config(path)


def test_invalid_values():
    with pytest.raises(ValueError):
        Config(hitran_q_source="tips2021")
    with pytest.raises(ValueError, match="output.format"):
        Config(output_format="hdf5")
    with pytest.raises(ValueError):
        Config(pf_tmin=100.0, pf_tmax=10.0)
    with pytest.raises(ValueError, match="max_transitions"):
        Config(exomol_max_transitions=-1)
    with pytest.raises(ValueError, match="pyexocross_cache"):
        Config(exomol_pyexocross_cache="memory")
    with pytest.raises(ValueError, match="negative_rates"):
        Config(chianti_negative_rates="clip")
