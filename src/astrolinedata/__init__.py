"""astrolinedata: download, cache and convert molecular line data for astrophysical codes.

Line lists are converted to the HITRAN 160-character ``.par`` format and
partition functions to a two-column ``.pf`` file with a line-count header, or
(``output_format="fits"``) both into one FITS file per isotopologue.
See README.md and docs/design.md for details.
"""

from ._version import __version__
from .api import (
    backend,
    check_updates,
    clear_cache,
    datasets,
    download,
    export_references,
    list_species,
    local_species,
    resolve,
    search,
    write_fortran_module,
)
from .config import Config, load_config
from .formats.fits import fits_to_par, read_fits
from .species import Isotopologue

__all__ = [
    "Config",
    "Isotopologue",
    "__version__",
    "backend",
    "check_updates",
    "clear_cache",
    "datasets",
    "download",
    "export_references",
    "fits_to_par",
    "list_species",
    "load_config",
    "local_species",
    "read_fits",
    "resolve",
    "search",
    "write_fortran_module",
]
