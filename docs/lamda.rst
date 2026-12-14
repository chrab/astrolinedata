LAMDA
=====

LAMDA, the Leiden Atomic and Molecular Database (https://home.strw.leidenuniv.nl/~moldata/,
database ``lamda``), has energy levels, Einstein A coefficients and collision rate
coefficients of molecules and atoms in its own file format, the LAMDA/RADEX format.

.. code-block:: bash

   astrolinedata list lamda CO                        # datafiles of CO
   astrolinedata download CO --db lamda               # LAMDA co.dat
   astrolinedata download H2O ortho-1H2-16O --db lamda --dataset oh2o@daniel
   astrolinedata download CO --db lamda --all-isos    # all isotopologues
   astrolinedata download --all --db lamda            # all current datafiles

.. code-block:: python

   import astrolinedata as ald

   ald.download("CO", database="lamda")

**Datasets.** A dataset is a LAMDA datafile (``co``, ``oh2o@daniel``, ``hcn@hfs``, ...).
LAMDA has no API and no machine-readable index: its index page links one page per
molecule, and these pages link the datafiles. Only linked files are current; older files
can stay on the server. The catalogue pages are cached for 7 days; without network
access the table below alone is used.

**Isotopologue and spin isomer.** LAMDA's file names do not say reliably which
isotopologue, spin isomer and variant a file holds. A table in the package
(``backends/lamda_species.json``, curated by hand) gives them for each file. A new file
that is not in the table yet is listed without isotopologue (output
``<molecule>__<file>``); ``--all-isos`` includes it, with ``--dataset all`` it is only
named in a warning.

**Conversion.** The file is read with pylamda (collision partners by their LAMDA ID) and
written in the common layout of :doc:`nlte` (section Output); the values are not
changed. The original file stays in the download cache (``<cache>/lamda/datafiles/``).

**Versions and updates.** LAMDA has no version numbers. The version of a file is its
HTTP ``Last-Modified`` date (with the ``ETag``). ``astrolinedata updates`` reports files
whose server date changed (and compares the new version with yours), files no longer
linked from their page (superseded), new files on the page of a molecule you have, and
the entries of LAMDA's revision history (``database.history``) after your download that
name one of your molecules or files.

**Metadata.** The ``.json`` has a ``lamda`` record: file, page, variant and a comment on
the assumptions made in the table.

**References.** Schöier et al. 2005 and van der Tak et al. 2020 (LAMDA), and the
references of the data in the file. LAMDA asks to cite Schöier et al. 2005, the papers of
the data and the date of access.
