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
   ald.download("CO", output_format="fits")         # "par" (default), "fits", "both" or "fits-reduced"
   ald.download("CH3", "12C-1H3", numin=0, numax=2000, allow_large=True)  # only 0-2000 cm-1
   ald.download("CH3", "12C-1H3", numax=200, smin=1e-28, allow_large=True)  # and S(296 K) >= 1e-28
   ald.download("CO", database="lamda")             # NLTE data (LAMDA, EMAA): see nlte
   ald.download("H2O", database="emaa", spin_isomer="ortho")
   ald.install_chianti()                            # once: CHIANTI 11.0.2 (607 MB), or set XUVTOP
   ald.download("Ne++", database="chianti")         # local CHIANTI database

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
   ald.to_fits("out/hitran/OH/16O-1H__HITRAN2024.par")  # .fits from a downloaded .par/.pf/.json
   ald.check_fits("out/hitran/OH/16O-1H__HITRAN2024.fits").summary()  # compare with the .par/.pf
   ald.from_fits("out/hitran/OH/16O-1H__HITRAN2024.fits")  # .par/.pf/.kv/.json from the FITS file

Command line
------------

.. code-block:: bash

   astrolinedata list hitran CO                  # isotopologues of CO in HITRAN
   astrolinedata list exomol --molecules         # all ExoMol molecules
   astrolinedata search SiO                      # search all databases
   astrolinedata search 29Si-16O                 # search an isotopologue by iso slug
   astrolinedata search H13CO+                   # ... or by formula with mass numbers
   astrolinedata download CO                     # HITRAN, main isotopologue
   astrolinedata download H2O 2                  # HITRAN local isotopologue id 2 (H2-18O)
   astrolinedata download CO --all-isos          # all CO isotopologues
   astrolinedata download SiO 28Si-16O           # ExoMol (iso slug), recommended dataset
   astrolinedata download SiO 28Si-16O --dataset EBJT
   astrolinedata download CO 13C-16O --db hitran # iso slug, but from HITRAN
   astrolinedata download SiO 28Si-16O --format fits
   astrolinedata download CH3 12C-1H3 --numin 0 --numax 2000 --allow-large  # range [cm-1]
   astrolinedata download CH3 12C-1H3 --numax 200 --smin 1e-28 --allow-large  # and cutoff
   astrolinedata datasets SiO                    # ExoMol datasets per isotopologue
   astrolinedata download CO --db lamda          # NLTE data: levels, A, collision rates
   astrolinedata download HCN --db emaa --dataset all   # all EMAA transition types
   astrolinedata compare a.dat b.dat --rtol 0.3  # what differs between two LAMDA files
   astrolinedata local                           # converted data on disk
   astrolinedata updates                         # changes since the downloads
   astrolinedata refs references.bib             # BibTeX for all local data
   astrolinedata fortran path/to/prodimo/src     # copy the Fortran reader modules
   astrolinedata cache-clear exomol              # delete raw downloads (output kept)
   astrolinedata config                          # show the effective configuration

All options are listed in :doc:`cli`. Add ``-v`` to see debug messages and the output
of HAPI, PyExoCross and wget (otherwise it goes to log files in
``<cache>/<database>/logs/``). An ExoMol conversion shows a status line
(:doc:`exomol`).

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

The chosen database is printed. For ExoMol the recommended dataset is used by default
(:doc:`exomol`).

Large datasets, wavenumber ranges and intensity cutoff
------------------------------------------------------

Large ExoMol datasets are refused before the download unless you give
``--allow-large`` (:doc:`exomol`). ``--numin``/``--numax`` select a wavenumber range and
``--smin`` an intensity cutoff at 296 K, for HITRAN and ExoMol (:doc:`lte`).

Species names
-------------

Isotopologues are named in ExoMol style for all databases: ``1H2-16O``, ``12C-16O2``,
``14N-16O_p`` (the "iso slug").

Instead of molecule and iso slug, a formula with mass numbers can be given: ``13CO``,
``C18O``, ``H13CO+``, ``HC15N``, ``N15NH+``, and ``D``/``T`` for hydrogen (``HDO``,
``DCO+``). It is read as the parent molecule plus the iso slug
(``H13CO+`` = ``HCO+`` + ``1H-13C-16O_p``) if the database has that isotopologue. A
number in front of an atom is a mass number if it is at least 10 (or at the start) and
close to the main isotope; otherwise it is a count, so ``C2H`` and ``HC3N`` keep their
meaning, and a molecule name that the database knows always wins.

The formula of the database itself also works (HITRAN: ``12CH213CH2``, ``16O12C18O``),
and so does a short form that marks only the rare isotopes (``13CCH4``, ``CH213CH2``,
``CH3D``). Without an exact match, the isotopologue with the same isotopes is used,
whatever the order of the atoms, but only if just one isotopologue has them. For
position isomers the order decides: ``15NNO`` is ``15N-14N-16O`` (N2O 546), ``N15NO``
is ``14N-15N-16O`` (456); ``NO15N`` matches both and gives an error that lists them.

The iso slug alone also works: ``astrolinedata download 26Al-16O --db exomol`` is read as
molecule ``AlO`` and isotopologue ``26Al-16O``. The molecule is the one of the database
entry with this iso slug, or else the only molecule with the same elements (``29Si-16O``
-> ``SiO``). If several molecules match (isomers such as HCN and HNC), give the molecule.
