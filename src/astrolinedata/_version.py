"""Package version, read from the installed package metadata."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("astrolinedata")
except PackageNotFoundError:  # running from a source tree without installation
    __version__ = "0.0.0+unknown"
