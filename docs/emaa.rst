EMAA
====

EMAA, Excitation of Molecules and Atoms for Astrophysics (https://emaa.osug.fr, database
``emaa``), has energy levels, Einstein A coefficients and collision rate coefficients in
the LAMDA format, with a DOI for each dataset.

.. code-block:: bash

   astrolinedata list emaa CO                         # CO isotopologues and their types
   astrolinedata download H2O --db emaa --isomer ortho
   astrolinedata download HCN --db emaa --dataset hfs
   astrolinedata download HCN --db emaa --dataset all # all transition types, side by side
   astrolinedata download CO --db emaa --all-isos     # all isotopologues (and spin isomers)

.. code-block:: python

   import astrolinedata as ald

   ald.download("H2O", database="emaa", spin_isomer="ortho")
   ald.download("HCN", database="emaa", dataset="all")

**Species.** EMAA lists spin isomers as separate species (``ortho-H2O``) and writes rare
isotopes in brackets (``H2[18O]``). astrolinedata reads these names as molecule, iso slug
and spin isomer; EMAA names without isomer prefix are accepted as well.

**Datasets.** A dataset is a transition type: ``rot`` (Rotation), ``hfs`` (Hyperfine
Structure), ``fs`` (Fine Structure), ``rovib`` (Rovibration), ``rot-hot``, ``hfs-hot``.
Each type has a dated version; the current version has no date in its name, an archived
one is selected with its date, e.g. ``rot-2021-12-21``.

**Collision partners.** Only the partners of the LAMDA format are requested. EMAA's
para-H2O, ortho-H2O and CO partners (which EMAA writes with the IDs 2, 3, 5 of p-H2, o-H2
and H) are not downloaded; see :doc:`nlte` (section Output).

**Interface.** EMAA has no documented API. astrolinedata uses what the EMAA web pages use
themselves (species list, detail pages, a JSON list of the collision partners, a form for
the download). If EMAA changes these pages, the backend can fail.

**Versions and updates.** The version is the date of the transition type.
``astrolinedata updates`` reports a new version of a downloaded transition type (and
compares it with yours), transition types you have not downloaded, and the entries of
EMAA's news page (``/whatsnew``) after your download.

**Metadata.** The ``.json`` has an ``emaa`` record (species, transition type, version id,
DOI id) and the dataset DOI; the DOI is also on line 2 of the ``.dat`` file.

**References.** Faure et al. 2025 and the EMAA DOI, the dataset DOI, and the BibTeX of
every paper of the dataset (from Crossref; the keys get a DOI hash).
