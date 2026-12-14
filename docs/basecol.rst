.. _basecol:

BASECOL (collision rates, original files)
=========================================

BASECOL (Dubernet et al. 2024) has collision rate coefficients, but no radiative data
that astrolinedata uses. The ``basecol`` backend therefore does **not** write LAMDA files.
It lists the collision data sets of a molecule and downloads their **original files**,
so that you can read them. The LAMDA file is made in a separate step by you
(:ref:`combine`).

.. code-block:: bash

   astrolinedata list basecol                      # all targets
   astrolinedata list basecol HCN                  # the current collision sets of HCN
   astrolinedata list basecol HCN --all-versions   # also old and hidden versions
   astrolinedata download CO+ --db basecol         # the recommended sets of CO+
   astrolinedata download HCN --db basecol --dataset 526,525   # these sets
   astrolinedata download HCN --db basecol --dataset all       # all current sets

.. code-block:: python

   ald.list_species("HCN", database="basecol")
   ald.download("CO+", database="basecol")
   ald.download("HCN", database="basecol", dataset="526,525")

``list basecol MOLECULE`` prints one line per collision set (ID, collision partner, level
scheme, number of levels, temperature range, year, "recommended", "downloaded", title):

.. code-block:: text

      ID partner scheme      levels      T [K] year rec  file title
     189 p-H2    rotational      13      5-100 2014 yes  no   Rotational excitation of HCN by para-H$_2$ ...
     345 p-H2    rotational      26      5-500 2017 yes  no   Rotational de-excitation of HCN by para-H$_2$ ...
     526 p-H2    hyperfine       34      5-500 2022 yes  no   State-to-state hyperfine resolved ...
     329 H2O     rotational       8      5-150 2019 yes  no   (not LAMDA) Thermalized rotational ...

- **Sets, not molecules.** A set has one target, one collider and one level scheme of the
  target (rotational, fine structure, hyperfine). The ``--dataset`` of a BASECOL download
  is the set ID. Without ``--dataset``, all *recommended* current sets with a LAMDA
  collision partner are downloaded; ``--dataset all`` takes all current sets with a LAMDA
  partner; ``--dataset 384,526`` takes these sets, also if they are old versions.
- **"Recommended" does not select one set.** BASECOL can mark several sets of one
  partner as recommended (HCN: p-H2 189, 345 and 526; the sets differ in levels, range and
  hyperfine structure). Which set fits depends on the levels of the CDMS file. Choose in
  :ref:`combine`, not in the download.
- **Only current sets.** BASECOL keeps old versions and hidden sets. A set is current if it
  is visible and the last version. Without ``--all-versions``, ``list`` shows only these.
- **Collision partners.** Only the partners of the LAMDA format (H2, p-H2, o-H2, e, H, He,
  H+) can be downloaded. Other colliders (e.g. H2O) are listed with ``(not LAMDA)``.
- ``list basecol`` without a molecule lists the targets (molecules and atoms).

**Files.** Per set, in ``<output_dir>/basecol/<molecule>/``:

.. code-block:: text

   384_e/information.json     the answer of the BASECOL API (same content, JSON layout of astrolinedata)
   384_e/rates.txt            the rate coefficients, as BASECOL writes them
   384_e/levels_target.txt    levels of the target
   384_e/levels_collider.txt  levels of the collider
   384_e.json                 record: set summary, URLs, date of the download, references

The directory is ``<set ID>_<partner>`` (``526_p-H2``). The record ``.json`` is next to
the directory, as for the other databases. The files are the product of this step, not a
cache. A set whose directory is incomplete (interrupted download) is completed by the
next ``download``; ``--force`` downloads all files again. astrolinedata reads each rate
and level file before it stores it: an answer that is not a BASECOL table (for example an
HTML error page) stops the download with an error that names the URL, and nothing is
stored. The date in the record is the date of the download of the files; a ``download``
that has nothing to fetch does not change it.

``astrolinedata updates`` reports downloaded sets that are no longer current (and the set
that replaces them), and new recommended sets of the downloaded molecules.

The BASECOL API (https://basecol.vamdc.eu/api/) has no documentation and can change
without notice. If an answer does not have the expected form, astrolinedata stops with
an error that names the API and the URL. Facts about the API: :doc:`sources`.

References: Dubernet et al. 2024 (BASECOL) and the DOIs of each set.
