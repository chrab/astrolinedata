"""Configuration: directories, partition-function grid and database options.

Settings are read in this order, later sources overriding earlier ones:

1. built-in defaults
2. the user config file ``~/.config/astrolinedata/config.toml``
3. ``astrolinedata.toml`` in the current working directory
4. the file named by the environment variable ``ASTROLINEDATA_CONFIG``
5. a file passed explicitly to :func:`load_config`
6. the environment variables ``ASTROLINEDATA_CACHE_DIR``,
   ``ASTROLINEDATA_OUTPUT_DIR`` and ``HITRAN_API_KEY``

Example file::

    [paths]
    cache_dir = "~/.cache/astrolinedata"
    output_dir = "~/astrolinedata"

    [partition_function]
    tmin = 5.0
    tmax = 10000.0
    tstep = 5.0

    [hitran]
    q_source = "hapi"     # or "qfile"
    api_key = ""

    [output]
    format = "par"        # "par", "fits" or "both"

    [logging]
    verbose = false
"""

from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

ENV_CONFIG = "ASTROLINEDATA_CONFIG"
ENV_CACHE_DIR = "ASTROLINEDATA_CACHE_DIR"
ENV_OUTPUT_DIR = "ASTROLINEDATA_OUTPUT_DIR"
ENV_HITRAN_API_KEY = "HITRAN_API_KEY"

USER_CONFIG_PATH = Path("~/.config/astrolinedata/config.toml")
PROJECT_CONFIG_NAME = "astrolinedata.toml"

Q_SOURCES = ("hapi", "qfile")
#: "par" = .par + .pf + .kv, "fits" = one .fits file, "both" = all of them (always + .json)
OUTPUT_FORMATS = ("par", "fits", "both")

# TOML section/key -> Config attribute
_KEYS = {
    ("paths", "cache_dir"): "cache_dir",
    ("paths", "output_dir"): "output_dir",
    ("partition_function", "tmin"): "pf_tmin",
    ("partition_function", "tmax"): "pf_tmax",
    ("partition_function", "tstep"): "pf_tstep",
    ("hitran", "q_source"): "hitran_q_source",
    ("hitran", "api_key"): "hitran_api_key",
    ("output", "format"): "output_format",
    ("logging", "verbose"): "verbose",
}


@dataclass
class Config:
    """Effective configuration of astrolinedata."""

    cache_dir: Path = Path("~/.cache/astrolinedata")
    output_dir: Path = Path("~/astrolinedata")
    pf_tmin: float = 5.0
    pf_tmax: float = 10000.0
    pf_tstep: float = 5.0
    hitran_q_source: str = "hapi"
    hitran_api_key: str | None = None
    output_format: str = "par"
    verbose: bool = False
    #: config files that were read, in order
    sources: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.cache_dir = Path(self.cache_dir).expanduser()
        self.output_dir = Path(self.output_dir).expanduser()
        self.validate()

    def validate(self) -> None:
        if self.hitran_q_source not in Q_SOURCES:
            raise ValueError(
                f"hitran.q_source must be one of {Q_SOURCES}, not {self.hitran_q_source!r}"
            )
        if self.output_format not in OUTPUT_FORMATS:
            raise ValueError(
                f"output.format must be one of {OUTPUT_FORMATS}, not {self.output_format!r}"
            )
        if not (0 < self.pf_tstep and 0 < self.pf_tmin <= self.pf_tmax):
            raise ValueError(
                "partition_function needs 0 < tmin <= tmax and tstep > 0 "
                f"(got tmin={self.pf_tmin}, tmax={self.pf_tmax}, tstep={self.pf_tstep})"
            )

    def cache_for(self, database: str) -> Path:
        """Raw-data cache directory of one database."""
        return self.cache_dir / database.lower()

    def output_for(self, database: str) -> Path:
        """Directory of the converted (common-format) files of one database."""
        return self.output_dir / database.lower()

    def pf_grid(self) -> list[float]:
        """Temperature grid for partition functions: tmin, tmin+tstep, ..., <= tmax."""
        n = int((self.pf_tmax - self.pf_tmin) / self.pf_tstep + 1e-9)
        return [self.pf_tmin + i * self.pf_tstep for i in range(n + 1)]

    def to_toml(self) -> str:
        """Configuration as TOML text (API key masked)."""
        key = "***" if self.hitran_api_key else ""
        return (
            "[paths]\n"
            f'cache_dir = "{self.cache_dir}"\n'
            f'output_dir = "{self.output_dir}"\n\n'
            "[partition_function]\n"
            f"tmin = {self.pf_tmin}\n"
            f"tmax = {self.pf_tmax}\n"
            f"tstep = {self.pf_tstep}\n\n"
            "[hitran]\n"
            f'q_source = "{self.hitran_q_source}"\n'
            f'api_key = "{key}"\n\n'
            "[output]\n"
            f'format = "{self.output_format}"\n\n'
            "[logging]\n"
            f"verbose = {'true' if self.verbose else 'false'}\n"
        )


def _apply_file(values: dict, path: Path) -> None:
    with open(path, "rb") as fh:
        data = tomllib.load(fh)
    for section, entries in data.items():
        if not isinstance(entries, dict):
            raise ValueError(f"{path}: expected a [section], found top-level key {section!r}")
        for key, value in entries.items():
            attr = _KEYS.get((section, key))
            if attr is None:
                raise ValueError(f"{path}: unknown setting [{section}] {key}")
            values[attr] = value


def load_config(path: str | os.PathLike | None = None) -> Config:
    """Build the effective configuration (see module docstring for the order)."""
    values: dict = {}
    sources: list[str] = []

    candidates = [USER_CONFIG_PATH.expanduser(), Path.cwd() / PROJECT_CONFIG_NAME]
    if os.environ.get(ENV_CONFIG):
        env_path = Path(os.environ[ENV_CONFIG]).expanduser()
        if not env_path.is_file():
            raise FileNotFoundError(f"{ENV_CONFIG} points to a missing file: {env_path}")
        candidates.append(env_path)
    for candidate in candidates:
        if candidate.is_file():
            _apply_file(values, candidate)
            sources.append(str(candidate))

    if path is not None:
        explicit = Path(path).expanduser()
        if not explicit.is_file():
            raise FileNotFoundError(f"config file not found: {explicit}")
        _apply_file(values, explicit)
        sources.append(str(explicit))

    if os.environ.get(ENV_CACHE_DIR):
        values["cache_dir"] = os.environ[ENV_CACHE_DIR]
    if os.environ.get(ENV_OUTPUT_DIR):
        values["output_dir"] = os.environ[ENV_OUTPUT_DIR]
    if os.environ.get(ENV_HITRAN_API_KEY):
        values["hitran_api_key"] = os.environ[ENV_HITRAN_API_KEY]
    if not values.get("hitran_api_key"):
        values["hitran_api_key"] = None

    return Config(**values, sources=sources)
