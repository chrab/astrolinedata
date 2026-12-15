"""Configuration: directories, partition-function grid and database options.

This module contains the :class:`Config` dataclass and :func:`load_config`, which
builds the effective configuration from TOML files and environment variables.

Settings are read in this order, later sources overriding earlier ones:

1. built-in defaults
2. the user config file ``~/.config/astrolinedata/config.toml``
3. ``astrolinedata.toml`` in the current working directory
4. the file named by the environment variable ``ASTROLINEDATA_CONFIG``
5. a file passed explicitly to :func:`load_config`
6. the environment variables ``ASTROLINEDATA_CACHE_DIR``,
   ``ASTROLINEDATA_OUTPUT_DIR`` and ``HITRAN_API_KEY``

The CHIANTI database directory comes from ``[chianti] xuvtop`` or, if that is empty,
from the environment variable ``XUVTOP`` (the variable ChiantiPy uses).

Unknown sections or keys in a file are an error. Example file::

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

    [exomol]
    max_transitions = 1000000   # larger datasets need allow_large; 0 = no limit
    pyexocross_cache = "parquet"  # PyExoCross cache mode: "parquet", "auto" or "none"

    [chianti]
    xuvtop = ""           # CHIANTI database directory; "" = XUVTOP, else "chianti install"
    e_max = 150000.0      # highest level energy to keep [K]
    temperatures = [10.0, 100.0, 1000.0, 10000.0]   # rate-coefficient grid [K]
    negative_rates = "zero-low-branch"   # or "drop-temperatures"

    [network]
    delay = 0.5           # pause between two datafile downloads from a server [s]

    [output]
    format = "par"        # "par", "fits", "both" or "fits-reduced"

    [logging]
    verbose = false
"""

from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

#: Environment variable with the path of an additional config file.
ENV_CONFIG = "ASTROLINEDATA_CONFIG"
#: Environment variable that overrides ``[paths] cache_dir``.
ENV_CACHE_DIR = "ASTROLINEDATA_CACHE_DIR"
#: Environment variable that overrides ``[paths] output_dir``.
ENV_OUTPUT_DIR = "ASTROLINEDATA_OUTPUT_DIR"
#: Environment variable that overrides ``[hitran] api_key``.
ENV_HITRAN_API_KEY = "HITRAN_API_KEY"

#: User config file (``~`` is expanded when it is read).
USER_CONFIG_PATH = Path("~/.config/astrolinedata/config.toml")
#: Name of the project config file, read from the current working directory.
PROJECT_CONFIG_NAME = "astrolinedata.toml"

#: Environment variable with the CHIANTI database directory, used if ``[chianti] xuvtop``
#: is empty (the variable ChiantiPy reads).
ENV_XUVTOP = "XUVTOP"

#: Default temperature grid [K] of the CHIANTI rate coefficients (``[chianti] temperatures``).
#:
#: :meta hide-value:
DEFAULT_CHIANTI_TEMPERATURES = (
    10.0, 20.0, 30.0, 50.0, 75.0, 100.0, 200.0, 300.0, 400.0, 500.0, 750.0, 1000.0, 1500.0,
    2000.0, 3000.0, 4000.0, 5000.0, 7500.0, 10000.0, 15000.0, 20000.0, 25000.0, 30000.0,
)

#: Allowed values of ``[hitran] q_source``: ``"hapi"`` (TIPS_2025 via HAPI) or ``"qfile"``
#: (the HITRAN ``q<N>.txt`` files).
Q_SOURCES = ("hapi", "qfile")
#: Allowed values of ``[output] format``: ``"par"`` = ``.par`` + ``.pf`` + ``.kv``,
#: ``"fits"`` = one ``.fits`` file, ``"both"`` = all of them, ``"fits-reduced"`` = one
#: ``.red.fits`` file with only the line data ProDiMo needs. The ``.json`` metadata file is
#: always written.
OUTPUT_FORMATS = ("par", "fits", "both", "fits-reduced")
#: Allowed values of ``[exomol] pyexocross_cache``, the ``cache`` option of PyExoCross:
#: ``"parquet"`` = always the Parquet range cache, ``"auto"`` = in memory for small
#: line lists, else Parquet, ``"none"`` = no cache. PyExoCross 1.1.22 can write wrong
#: lines without the Parquet cache (see ``docs/sources.md``).
PYEXOCROSS_CACHE_MODES = ("parquet", "auto", "none")
#: Allowed values of ``[chianti] negative_rates``, the treatment of CHIANTI collision fits
#: that give negative rates: ``"zero-low-branch"`` = the rates of such a transition are 0
#: up to the highest temperature with a negative value (the values above are kept),
#: ``"drop-temperatures"`` = every temperature at which any transition of the partner has
#: a negative value is left out.
NEGATIVE_RATE_MODES = ("zero-low-branch", "drop-temperatures")

# TOML section/key -> Config attribute
_KEYS = {
    ("paths", "cache_dir"): "cache_dir",
    ("paths", "output_dir"): "output_dir",
    ("partition_function", "tmin"): "pf_tmin",
    ("partition_function", "tmax"): "pf_tmax",
    ("partition_function", "tstep"): "pf_tstep",
    ("hitran", "q_source"): "hitran_q_source",
    ("hitran", "api_key"): "hitran_api_key",
    ("exomol", "max_transitions"): "exomol_max_transitions",
    ("exomol", "pyexocross_cache"): "exomol_pyexocross_cache",
    ("chianti", "xuvtop"): "chianti_xuvtop",
    ("chianti", "e_max"): "chianti_e_max",
    ("chianti", "temperatures"): "chianti_temperatures",
    ("chianti", "negative_rates"): "chianti_negative_rates",
    ("network", "delay"): "download_delay",
    ("output", "format"): "output_format",
    ("logging", "verbose"): "verbose",
}


@dataclass
class Config:
    """Effective configuration of astrolinedata.

    Usually created with :func:`load_config`. The directories are expanded (``~``)
    and all values are checked with :meth:`validate` when the object is created.
    The TOML file setting of each attribute is given in brackets.

    Attributes
    ----------
    cache_dir : pathlib.Path
        Directory of the raw downloads, one subdirectory per database
        (``[paths] cache_dir``). Default: ``~/.cache/astrolinedata``.
    output_dir : pathlib.Path
        Directory of the converted files, one subdirectory per database
        (``[paths] output_dir``). Default: ``~/astrolinedata``.
    pf_tmin : float
        First temperature of the partition-function grid [K]
        (``[partition_function] tmin``). Default: 5.
    pf_tmax : float
        Upper limit of the partition-function grid [K] (``[partition_function] tmax``).
        Default: 10000.
    pf_tstep : float
        Step of the partition-function grid [K] (``[partition_function] tstep``).
        Default: 5.
    hitran_q_source : str
        Source of the HITRAN partition functions, one of :data:`Q_SOURCES`
        (``[hitran] q_source``). Default: ``"hapi"``.
    hitran_api_key : str or None
        HITRAN API key (``[hitran] api_key``); not needed by the current HITRAN line
        API. Default: None.
    exomol_max_transitions : int
        Largest number of transitions an ExoMol download may have without
        ``allow_large`` (``[exomol] max_transitions``); 0 means no limit.
        Default: 1 000 000.
    exomol_pyexocross_cache : str
        Cache mode of PyExoCross for the ExoMol conversion, one of
        :data:`PYEXOCROSS_CACHE_MODES` (``[exomol] pyexocross_cache``).
        Default: ``"parquet"``.
    chianti_xuvtop : pathlib.Path or None
        Directory of the CHIANTI database (``[chianti] xuvtop``). Default: None, the
        environment variable ``XUVTOP`` (:data:`ENV_XUVTOP`); see :meth:`xuvtop`. If
        neither is set, the CHIANTI backend uses the database installed by
        ``astrolinedata chianti install``
        (:meth:`~astrolinedata.backends.chianti.ChiantiBackend.xuvtop`).
    chianti_e_max : float
        Highest level energy E/k [K] kept when converting CHIANTI data
        (``[chianti] e_max``). Default: 1.5e5 (about 104 000 cm-1).
    chianti_temperatures : list of float
        Temperatures [K] at which the CHIANTI rate coefficients are computed, increasing
        (``[chianti] temperatures``). Default: :data:`DEFAULT_CHIANTI_TEMPERATURES`
        (10 K to 30 000 K).
    chianti_negative_rates : str
        Treatment of CHIANTI collision fits with negative rates, one of
        :data:`NEGATIVE_RATE_MODES` (``[chianti] negative_rates``). Default:
        ``"zero-low-branch"``.
    download_delay : float
        Pause between two datafile downloads from the same server [s]
        (``[network] delay``); LAMDA and EMAA datafiles, not catalogue pages. 0 = no
        pause. Default: 0.5.
    output_format : str
        Output format, one of :data:`OUTPUT_FORMATS` (``[output] format``).
        Default: ``"par"``.
    verbose : bool
        Show debug messages and third-party output instead of writing the latter
        to log files (``[logging] verbose``). Default: False.
    sources : list of str
        Config files that were read, in order.

    Raises
    ------
    ValueError
        If a value is invalid (see :meth:`validate`).
    """

    cache_dir: Path = Path("~/.cache/astrolinedata")
    output_dir: Path = Path("~/astrolinedata")
    pf_tmin: float = 5.0
    pf_tmax: float = 10000.0
    pf_tstep: float = 5.0
    hitran_q_source: str = "hapi"
    hitran_api_key: str | None = None
    exomol_max_transitions: int = 1_000_000
    exomol_pyexocross_cache: str = "parquet"
    chianti_xuvtop: Path | None = None
    chianti_e_max: float = 1.5e5
    chianti_temperatures: list[float] = field(default_factory=lambda: list(DEFAULT_CHIANTI_TEMPERATURES))
    chianti_negative_rates: str = "zero-low-branch"
    download_delay: float = 0.5
    output_format: str = "par"
    verbose: bool = False
    # config files that were read, in order (documented in the class docstring)
    sources: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        """Expand the directories and validate the values."""
        self.cache_dir = Path(self.cache_dir).expanduser()
        self.output_dir = Path(self.output_dir).expanduser()
        if self.chianti_xuvtop in ("", None):
            self.chianti_xuvtop = None
        else:
            self.chianti_xuvtop = Path(self.chianti_xuvtop).expanduser()
        self.chianti_temperatures = [float(t) for t in self.chianti_temperatures]
        self.chianti_e_max = float(self.chianti_e_max)
        self.download_delay = float(self.download_delay)
        self.validate()

    def validate(self) -> None:
        """Check the values.

        Raises
        ------
        ValueError
            If ``hitran_q_source`` is not in :data:`Q_SOURCES`, ``output_format`` is not
            in :data:`OUTPUT_FORMATS`, or the partition-function grid does not satisfy
            ``0 < pf_tmin <= pf_tmax`` and ``pf_tstep > 0``, or
            ``exomol_max_transitions`` is negative, ``exomol_pyexocross_cache`` is
            not in :data:`PYEXOCROSS_CACHE_MODES`, ``chianti_e_max`` is not positive, or
            ``chianti_temperatures`` is empty, not positive or not increasing,
            ``chianti_negative_rates`` is not in :data:`NEGATIVE_RATE_MODES`, or
            ``download_delay`` is negative or not finite.
        """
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
        if not isinstance(self.exomol_max_transitions, int) or self.exomol_max_transitions < 0:
            raise ValueError(
                f"exomol.max_transitions must be an integer >= 0, not {self.exomol_max_transitions!r}"
            )
        if self.exomol_pyexocross_cache not in PYEXOCROSS_CACHE_MODES:
            raise ValueError(
                f"exomol.pyexocross_cache must be one of {PYEXOCROSS_CACHE_MODES}, "
                f"not {self.exomol_pyexocross_cache!r}"
            )
        if not self.chianti_e_max > 0:
            raise ValueError(f"chianti.e_max must be > 0 [K], not {self.chianti_e_max!r}")
        temps = self.chianti_temperatures
        if not temps or temps[0] <= 0 or any(b <= a for a, b in zip(temps, temps[1:])):
            raise ValueError(f"chianti.temperatures must be positive and increasing [K], not {temps!r}")
        if self.chianti_negative_rates not in NEGATIVE_RATE_MODES:
            raise ValueError(
                f"chianti.negative_rates must be one of {NEGATIVE_RATE_MODES}, "
                f"not {self.chianti_negative_rates!r}"
            )
        if not 0 <= self.download_delay < float("inf"):
            raise ValueError(f"network.delay must be >= 0 [s], not {self.download_delay!r}")

    def xuvtop(self) -> Path | None:
        """Return the CHIANTI database directory.

        Returns
        -------
        pathlib.Path or None
            ``chianti_xuvtop`` if set, else the environment variable ``XUVTOP``
            (:data:`ENV_XUVTOP`, ``~`` expanded), else None. Whether the directory exists
            is not checked here.
        """
        if self.chianti_xuvtop is not None:
            return self.chianti_xuvtop
        env = os.environ.get(ENV_XUVTOP, "").strip()
        return Path(env).expanduser() if env else None

    def cache_for(self, database: str) -> Path:
        """Return the raw-data cache directory of one database.

        Parameters
        ----------
        database : str
            Database name (converted to lower case).

        Returns
        -------
        pathlib.Path
            ``cache_dir / database``. The directory is not created.
        """
        return self.cache_dir / database.lower()

    def output_for(self, database: str) -> Path:
        """Return the directory of the converted (common-format) files of one database.

        Parameters
        ----------
        database : str
            Database name (converted to lower case).

        Returns
        -------
        pathlib.Path
            ``output_dir / database``. The directory is not created.
        """
        return self.output_dir / database.lower()

    def pf_grid(self) -> list[float]:
        """Return the temperature grid for the partition functions.

        Returns
        -------
        list of float
            Temperatures [K] ``pf_tmin, pf_tmin + pf_tstep, ...`` up to and including
            ``pf_tmax`` (the last point is the largest one not above ``pf_tmax``).
        """
        n = int((self.pf_tmax - self.pf_tmin) / self.pf_tstep + 1e-9)
        return [self.pf_tmin + i * self.pf_tstep for i in range(n + 1)]

    def to_toml(self) -> str:
        """Return the configuration as TOML text.

        The HITRAN API key is written as ``"***"`` if set, otherwise as ``""``. The
        ``sources`` attribute is not included.

        Returns
        -------
        str
            TOML text in the format read by :func:`load_config`.
        """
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
            "[exomol]\n"
            f"max_transitions = {self.exomol_max_transitions}\n"
            f'pyexocross_cache = "{self.exomol_pyexocross_cache}"\n\n'
            "[chianti]\n"
            f'xuvtop = "{self.chianti_xuvtop or ""}"\n'
            f"e_max = {self.chianti_e_max}\n"
            f"temperatures = [{', '.join(str(t) for t in self.chianti_temperatures)}]\n"
            f'negative_rates = "{self.chianti_negative_rates}"\n\n'
            "[network]\n"
            f"delay = {self.download_delay}\n\n"
            "[output]\n"
            f'format = "{self.output_format}"\n\n'
            "[logging]\n"
            f"verbose = {'true' if self.verbose else 'false'}\n"
        )


def _apply_file(values: dict, path: Path) -> None:
    """Read one TOML config file into ``values`` (Config attribute -> value)."""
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
    """Build the effective configuration.

    Reads the config files and environment variables in the order given in the
    module docstring (:mod:`astrolinedata.config`); later sources override earlier
    ones. Missing default files are skipped.

    Parameters
    ----------
    path : str, os.PathLike or None, optional
        Additional config file, read after all other files (before the environment
        variables). Default: none.

    Returns
    -------
    Config
        The effective configuration; ``sources`` lists the files that were read.

    Raises
    ------
    FileNotFoundError
        If ``path`` or the file named by ``ASTROLINEDATA_CONFIG`` does not exist.
    ValueError
        If a file contains an unknown section or key, or a value is invalid.
    tomllib.TOMLDecodeError
        If a file is not valid TOML (a subclass of :class:`ValueError`).
    """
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
