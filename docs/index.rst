astrolinedata
=============

**Download, cache and convert atomic and molecular line data for astrophysical codes.**

``astrolinedata`` is one interface to several public spectroscopic databases. It
downloads the data, converts them to one of two standard formats and keeps track of
versions, updates and references. The data themselves come unchanged from the
databases.

Databases
---------

.. list-table::
   :header-rows: 1
   :widths: 22 50 28

   * - Database
     - Data
     - Output
   * - `HITRAN <https://hitran.org>`_
     - molecular line lists and partition functions
     - ``.par`` + ``.pf``
   * - `ExoMol <https://www.exomol.com>`_
     - molecular line lists and partition functions (converted with PyExoCross)
     - ``.par`` + ``.pf``
   * - `LAMDA <https://home.strw.leidenuniv.nl/~moldata/>`_
     - energy levels, Einstein A, collision rates
     - LAMDA ``.dat``
   * - `EMAA <https://emaa.osug.fr>`_
     - energy levels, Einstein A, collision rates
     - LAMDA ``.dat``
   * - `CHIANTI <https://www.chiantidatabase.org>`_ (local copy)
     - atoms and atomic ions: levels, Einstein A, electron and proton collision rates
     - LAMDA ``.dat``
   * - `CDMS <https://cdms.astro.uni-koeln.de>`_
     - energy levels and Einstein A, no collision rates
     - LAMDA ``.dat``
   * - `BASECOL <https://basecol.vamdc.eu>`_
     - collision rates (original files)
     - input for ``combine``

Line lists are in :doc:`output`, NLTE data (LAMDA, EMAA, CHIANTI, CDMS, BASECOL) in
:doc:`nlte`.

Output formats
--------------

Two standard formats cover all databases:

- **HITRAN 160-character** ``.par`` **records** for line lists: ν, S, A, broadening,
  E″, quantum numbers, g′ and g″ (`Rothman et al. 2005
  <https://doi.org/10.1016/j.jqsrt.2004.10.008>`_). Each ``.par`` file comes with a
  ``.pf`` file: the partition function Q(T) of the same source (first line = number of
  data lines, then ``T [K]  Q(T)``).
- **LAMDA/RADEX** ``.dat`` **files** for NLTE data: energy levels, radiative transitions
  and collision rates (`Schöier et al. 2005 <https://doi.org/10.1051/0004-6361:20041729>`_,
  `van der Tak et al. 2020 <https://doi.org/10.3390/atoms8020015>`_). NLTE codes such as
  RADEX and ProDiMo read them directly.

Each data file has two metadata files: ``.json`` (provenance, versions, conversion
settings, BibTeX references of the data) and ``.kv`` (``key = value``, easy to read
from Fortran).

As an alternative, a line list can be written as **one FITS file** per isotopologue,
with all columns or a reduced set (``--format fits`` or ``fits-reduced``). Fortran
reader modules for ``.par``/``.pf``/``.kv`` and FITS are included (:doc:`fortran`).

Combining data sets
-------------------

Some molecules are not in LAMDA or EMAA, or only with old data. ``combine`` builds a
LAMDA file from the levels and lines of a CDMS entry and the BASECOL collision sets that
you select. ``add-partner`` copies one collision partner from another LAMDA file, e.g.
electrons from CHIANTI. You run these steps by hand: astrolinedata does not choose
between data sets, it checks that the levels match and stops if something is not clear
(:ref:`combine`).

Examples
--------

.. code-block:: python

   import astrolinedata as ald

   ald.download("CO")                          # HITRAN, main isotopologue
   ald.download("SiO", "28Si-16O")             # ExoMol, recommended dataset
   ald.download("CO", output_format="fits")    # one FITS file per isotopologue
   ald.download("CO", database="lamda")        # LAMDA/RADEX file

.. code-block:: bash

   astrolinedata search SiO
   astrolinedata download H2O --db emaa --isomer ortho
   astrolinedata combine cdms/CO_p/12C-16O_p__c028513.dat 384

.. toctree::
   :maxdepth: 2
   :caption: User guide

   installation
   quickstart
   cli
   configuration
   output
   nlte
   fortran

.. toctree::
   :maxdepth: 2
   :caption: Reference

   api/index
   design
   design_nlte
   design_basecol
   design_extend
   sources

.. toctree::
   :maxdepth: 1
   :caption: Development

   development
