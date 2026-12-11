"""Database backends.

Each supported database is one subclass of :class:`~astrolinedata.backends.base.Backend`:

* :class:`~astrolinedata.backends.hitran.HitranBackend` (``"hitran"``): HITRAN line lists
  from the hitran.org line-by-line API, partition functions from HAPI/TIPS or the HITRAN
  q files.
* :class:`~astrolinedata.backends.exomol.ExomolBackend` (``"exomol"``): ExoMol line lists
  and partition functions, downloaded and converted with PyExoCross.
* :class:`~astrolinedata.backends.lamda.LamdaBackend` (``"lamda"``): NLTE data (levels,
  Einstein A, collision rates) from the Leiden Atomic and Molecular Database, based on
  :class:`~astrolinedata.backends.nlte.NlteBackend`.
* :class:`~astrolinedata.backends.emaa.EmaaBackend` (``"emaa"``): NLTE data from EMAA
  (Excitation of Molecules and Atoms for Astrophysics), same base class.
* :class:`~astrolinedata.backends.chianti.ChiantiBackend` (``"chianti"``): NLTE data of
  atoms and atomic ions from a local CHIANTI database (converted with ChiantiPy), same
  base class.
* :class:`~astrolinedata.backends.cdms.CdmsBackend` (``"cdms"``): levels and radiative
  transitions from the CDMS catalogue as LAMDA files without collision data
  (:class:`~astrolinedata.backends.catbackend.CatalogueBackend`).
* :class:`~astrolinedata.backends.basecol.BasecolBackend` (``"basecol"``): collision sets
  of the BASECOL database (original files, to be combined with a CDMS file), same base
  class as the NLTE backends.

This package re-exports the backend classes, the exceptions and
:class:`~astrolinedata.backends.base.UpdateInfo`, and provides :data:`BACKENDS` and
:func:`get_backend` to select a backend by database name.
"""

from __future__ import annotations

from ..config import Config
from .base import Backend, DatasetChoiceError, NotFoundError, TooLargeError, UpdateInfo
from .basecol import BasecolBackend
from .cdms import CdmsBackend
from .chianti import ChiantiBackend
from .emaa import EmaaBackend
from .exomol import ExomolBackend
from .hitran import HitranBackend
from .lamda import LamdaBackend

#: Backend class per database name (lower case). A new backend must be registered here to
#: be found by :func:`get_backend`, the high-level API and the command line.
BACKENDS: dict[str, type[Backend]] = {
    "hitran": HitranBackend,
    "exomol": ExomolBackend,
    "lamda": LamdaBackend,
    "emaa": EmaaBackend,
    "chianti": ChiantiBackend,
    "cdms": CdmsBackend,
    "basecol": BasecolBackend,
}


def get_backend(database: str, config: Config) -> Backend:
    """Create the backend of a database.

    Parameters
    ----------
    database : str
        Database name, a key of :data:`BACKENDS` (``"hitran"``, ``"exomol"``,
        ``"lamda"``, ``"emaa"``, ``"chianti"``, ``"cdms"``, ``"basecol"``); case is ignored.
    config : Config
        Configuration passed to the backend (:class:`~astrolinedata.config.Config`).

    Returns
    -------
    Backend
        A new instance of the backend class.

    Raises
    ------
    ValueError
        If ``database`` is not a key of :data:`BACKENDS`.

    Examples
    --------
    >>> from astrolinedata.config import load_config
    >>> backend = get_backend("hitran", load_config())  # doctest: +SKIP
    >>> backend.find("CO")  # doctest: +SKIP
    """
    try:
        cls = BACKENDS[database.lower()]
    except KeyError:
        raise ValueError(f"unknown database {database!r}; available: {', '.join(BACKENDS)}") from None
    return cls(config)


__all__ = ["BACKENDS", "Backend", "BasecolBackend", "CdmsBackend", "ChiantiBackend", "DatasetChoiceError", "EmaaBackend", "ExomolBackend", "HitranBackend", "LamdaBackend", "NotFoundError", "TooLargeError", "UpdateInfo", "get_backend"]
