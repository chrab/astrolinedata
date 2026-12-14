"""Download, cache and convert molecular line data for astrophysical codes.

``astrolinedata`` downloads line lists and partition functions from HITRAN and
ExoMol and writes them in one common format: line lists as HITRAN 160-character
``.par`` files, partition functions as two-column ``.pf`` files with a line-count
header, and metadata as ``.json`` and ``.kv`` files. With ``output_format="fits"``
everything of one isotopologue goes into one FITS file instead. NLTE data from LAMDA,
EMAA, CHIANTI and CDMS is written as LAMDA/RADEX ``.dat`` files;
:func:`~astrolinedata.api.combine` adds BASECOL collision rates to a CDMS file.

The package namespace re-exports the high-level functions of
:mod:`astrolinedata.api`, the configuration (:class:`~astrolinedata.config.Config`,
:func:`~astrolinedata.config.load_config`), the :class:`~astrolinedata.species.Isotopologue`
class and the FITS functions :func:`~astrolinedata.formats.fits.read_fits` and
:func:`~astrolinedata.formats.fits.fits_to_par`. LAMDA files (NLTE data) are read,
written and compared with pylamda (``pylamda.read``, ``pylamda.write``,
``pylamda.compare``).

Examples
--------
::

    import astrolinedata as ald

    ald.search("water")
    paths = ald.download("CO")                 # HITRAN, main isotopologue
    data = ald.read_fits(ald.download("CO", output_format="fits")[0].with_suffix(".fits"))
"""

# ``astrolinedata.combine`` is the function ``api.combine`` (not the module ``combine.py``): the
# module is loaded first so that importing it later does not replace the function; its names are
# imported with ``from astrolinedata.combine import ...`` (``sys.modules``), which still works.
from . import combine as _combine_module  # noqa: F401
from ._version import __version__
from .api import (
    add_partner,
    backend,
    check_fits,
    check_updates,
    clear_cache,
    combine,
    datasets,
    download,
    download_all,
    export_references,
    from_fits,
    install_chianti,
    list_species,
    local_species,
    resolve,
    search,
    to_fits,
    write_fortran_module,
)
from .config import Config, load_config
from .formats.fits import fits_to_par, read_fits
from .species import Isotopologue

__all__ = [
    "Config",
    "Isotopologue",
    "__version__",
    "add_partner",
    "backend",
    "check_fits",
    "check_updates",
    "clear_cache",
    "combine",
    "datasets",
    "download",
    "download_all",
    "export_references",
    "fits_to_par",
    "from_fits",
    "install_chianti",
    "list_species",
    "load_config",
    "local_species",
    "read_fits",
    "resolve",
    "search",
    "to_fits",
    "write_fortran_module",
]
