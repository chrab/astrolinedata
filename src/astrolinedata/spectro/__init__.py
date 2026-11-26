"""Readers for spectroscopic databases without collision data (CDMS, JPL, NIST).

The backends :mod:`~astrolinedata.backends.cdms`, :mod:`~astrolinedata.backends.jpl`
(and later NIST) convert levels and radiative transitions to LAMDA files without
collision partners:

* :mod:`~astrolinedata.spectro.catfile`: the catalogue format of JPL and CDMS (Pickett
  et al. 1998): lines, levels, Einstein A from the intensities.
* :mod:`~astrolinedata.spectro.names`: species names of JPL and CDMS (``"CO+, v=0"``,
  ``"C-13-O"``) -> molecule and iso slug.
"""
