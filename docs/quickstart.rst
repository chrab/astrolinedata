Quick start
===========

Python
------

All high-level functions are available directly from the package (they are defined in
:mod:`astrolinedata.api`):

.. code-block:: python

   import astrolinedata as ald

   ald.search("water")                              # {database: [Isotopologue, ...]}
   paths = ald.download("CO")                       # -> [.../hitran/CO/12C-16O__HITRAN2024.json]
   ald.download("H2O", 2)                           # HITRAN local isotopologue id 2 (H2-18O)
   ald.download("SiO", "28Si-16O")                  # ExoMol, recommended dataset
   ald.download("SiO", "28Si-16O", dataset="EBJT")
   ald.download("CO", "13C-16O", database="hitran")
   ald.download("CO", all_isotopologues=True)
   ald.download("CO", output_format="fits")         # "par" (default), "fits" or "both"

   ald.datasets("SiO")                              # {iso slug: [DatasetInfo, ...]}
   for meta in ald.local_species():                 # converted data on disk
       print(meta["database"], meta["isotopologue"], meta["n_lines"])
   reports = ald.check_updates()                    # remote changes since the download
   ald.export_references("references.bib")          # BibTeX for all local data

Reading the converted data:

.. code-block:: python

   from astrolinedata.formats import read_par, read_pf

   lines = read_par(".../exomol/SiO/28Si-16O__EBJT.par")   # dict of numpy arrays
   T, Q = read_pf(".../exomol/SiO/28Si-16O__EBJT.pf")

   data = ald.read_fits(".../hitran/CO/12C-16O__HITRAN2024.fits")
   data.header["MASS"], data.lines["nu"], data.T, data.Q, data.metadata
   ald.fits_to_par("in.fits", "out.par")            # .par from a FITS file

Command line
------------

.. code-block:: bash

   astrolinedata list hitran CO                  # isotopologues of CO in HITRAN
   astrolinedata list exomol --molecules         # all ExoMol molecules
   astrolinedata search SiO                      # search all databases
   astrolinedata search 29Si-16O                 # search an isotopologue by iso slug
   astrolinedata download CO                     # HITRAN, main isotopologue
   astrolinedata download H2O 2                  # HITRAN local isotopologue id 2 (H2-18O)
   astrolinedata download CO --all-isos          # all CO isotopologues
   astrolinedata download SiO 28Si-16O           # ExoMol (iso slug), recommended dataset
   astrolinedata download SiO 28Si-16O --dataset EBJT
   astrolinedata download CO 13C-16O --db hitran # iso slug, but from HITRAN
   astrolinedata download SiO 28Si-16O --format fits
   astrolinedata datasets SiO                    # ExoMol datasets per isotopologue
   astrolinedata local                           # converted data on disk
   astrolinedata updates                         # changes since the downloads
   astrolinedata refs references.bib             # BibTeX for all local data
   astrolinedata fortran path/to/prodimo/src     # copy the Fortran reader modules
   astrolinedata cache-clear exomol              # delete raw downloads (output kept)
   astrolinedata config                          # show the effective configuration

All options are listed in :doc:`cli`. Add ``-v`` to see debug messages and the output
of HAPI, PyExoCross and wget (otherwise it goes to log files in
``<cache>/<database>/logs/``).

Database and dataset
--------------------

Without a database (``--db`` / ``database=``) the database is guessed from how the
species is given:

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Given
     - Database
   * - dataset name (``--dataset NAME``)
     - ExoMol (HITRAN for ``HITRAN2024``)
   * - iso slug, e.g. ``28Si-16O``
     - ExoMol; HITRAN if ExoMol does not have it
   * - number (HITRAN local id, AFGL code) or HITRAN formula
     - HITRAN
   * - molecule only
     - HITRAN if it has the molecule, otherwise ExoMol

The chosen database is printed. For ExoMol the recommended dataset is used by default.
If an isotopologue has no recommended dataset, the only available one is used; if there
are several, the command stops and lists them so you can pick one with ``--dataset``.
The dataset list comes from the ExoMol API (the same one PyExoCross uses) and is cached
for 7 days.

Isotopologues are named in ExoMol style for all databases: ``1H2-16O``, ``12C-16O2``,
``14N-16O_p`` (the "iso slug").
