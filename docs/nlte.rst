NLTE data
=========

For non-LTE line radiative transfer, ``astrolinedata`` downloads energy levels, Einstein
A coefficients and collision rate coefficients from

* **LAMDA**, the Leiden Atomic and Molecular Database
  (https://home.strw.leidenuniv.nl/~moldata/, database ``lamda``; :doc:`lamda`),
* **EMAA**, Excitation of Molecules and Atoms for Astrophysics
  (https://emaa.osug.fr, database ``emaa``; :doc:`emaa`),
* **CHIANTI**, atoms and atomic ions from a local CHIANTI database
  (https://www.chiantidatabase.org, database ``chianti``; :doc:`chianti`),
* **CDMS**, the Cologne Database for Molecular Spectroscopy
  (https://cdms.astro.uni-koeln.de, database ``cdms``): levels and radiative transitions
  only, **without collision data** (:doc:`cdms`), and
* **BASECOL**, the collision database of the VAMDC consortium
  (https://basecol.vamdc.eu, database ``basecol``): the original files of collision
  data sets, to be combined with a CDMS file by hand (:doc:`basecol`, :doc:`combine`).

**Output format.** Every dataset is written as one file in the LAMDA/RADEX format
(``.dat``; `Schöier et al. 2005 <https://doi.org/10.1051/0004-6361:20041729>`_,
`van der Tak et al. 2020 <https://doi.org/10.3390/atoms8020015>`_): energy levels,
radiative transitions and collision rate coefficients per collision partner. LAMDA and
EMAA use this format already; CHIANTI and CDMS data are converted to it. All databases
get the same layout, with the references in the file, plus the metadata files ``.json``
and ``.kv``. RADEX, ProDiMo and other NLTE codes read the ``.dat`` files directly.
Details: `Output`_ below.

NLTE databases are never guessed: give ``--db lamda``, ``--db emaa``, ``--db chianti``,
``--db cdms`` or ``--db basecol`` (Python: ``database=``).

.. toctree::
   :maxdepth: 1

   LAMDA <lamda>
   EMAA <emaa>
   CHIANTI <chianti>
   CDMS <cdms>
   BASECOL <basecol>
   Combining data sets <combine>

Downloading
-----------

.. code-block:: bash

   astrolinedata search H2O --db lamda --db emaa      # what is there
   astrolinedata list emaa CO                         # CO isotopologues and their types
   astrolinedata download CO --db lamda               # LAMDA co.dat
   astrolinedata download H2O --db emaa --isomer ortho
   astrolinedata download H2O ortho-1H2-16O --db lamda --dataset oh2o@daniel
   astrolinedata download HCN --db emaa --dataset hfs
   astrolinedata download HCN --db emaa --dataset all # all transition types, side by side
   astrolinedata download CO --db emaa --all-isos     # all isotopologues (and spin isomers)

.. code-block:: python

   import astrolinedata as ald

   ald.download("CO", database="lamda")
   ald.download("H2O", database="emaa", spin_isomer="ortho")
   ald.download("HCN", database="emaa", dataset="all")

**Datasets.**

- What a dataset is depends on the database: a LAMDA datafile (:doc:`lamda`), an EMAA
  transition type (:doc:`emaa`), a CHIANTI ion (:doc:`chianti`), a CDMS entry
  (:doc:`cdms`), a BASECOL collision set (:doc:`basecol`).
- If more than one dataset fits and none is given, the download stops with the list
  (levels, collision partners, temperature range for EMAA). ``--dataset all`` takes all
  of them; their file names differ, so they can be kept side by side.

**Spin isomers.** Ortho/para (and A/E, meta) forms are separate datasets. Choose one
with ``--isomer ortho`` (``o``, ``para``, ``p``, ``A``, ``E``, ``meta``), or as prefix
of the isotopologue: ``ortho-1H2-16O``; ``--isomer none`` selects the datasets without
spin isomer. ``--all-isos`` includes all spin isomers.

**Molecules.** Isotopologues are listed under their parent molecule, as for
HITRAN/ExoMol: HDO under H2O, DCO+ under HCO+, H2D+ and D2H+ under H3+. LAMDA page
names (``H2D+``) and EMAA names without isomer prefix are accepted as well.

**Everything.** ``--all`` downloads all current datasets of one NLTE database: for
every molecule all datasets, isotopologues and spin isomers (as ``--dataset all
--all-isos``); CHIANTI: all ions of the local database.

.. code-block:: bash

   astrolinedata download --all --db lamda
   astrolinedata download --all --db chianti --numax 50000   # with a level limit

.. code-block:: python

   paths, failed = ald.download_all("lamda")

A dataset that fails (download error, partners outside the format, ...) is skipped; the
others continue. The failures are listed at the end, and the exit status is then 1.
Cached files are not downloaded again (``--force`` does). ``--all`` cannot be combined
with a molecule or the other selection options.

Output
------

Per dataset, in ``<output_dir>/<database>/<molecule>/``:

.. code-block:: text

   [<isomer>-]<iso_slug>__<dataset>.dat    data in the LAMDA format
   [<isomer>-]<iso_slug>__<dataset>.json   metadata
   [<isomer>-]<iso_slug>__<dataset>.kv     key = value metadata for Fortran

for example ``lamda/H2O/ortho-1H2-16O__oh2o@daniel.dat``,
``emaa/HCN/1H-12C-14N__hfs.dat``, ``lamda/H3_p/ortho-1H2-2H_p__o-h2d+.dat``. The file
of the database is kept unchanged in the download cache.

**The** ``.dat`` **file** has the values of the database, written in one layout, with the
references in EMAA's ``-- Ref:`` style:

.. code-block:: text

   !MOLECULE
   CO -- EMAA_DATASET_DOI: 10.17178/EMAA_CO_Rotation_3d0e1a5c
   !MOLECULAR WEIGHT
   28.0
   !NUMBER OF ENERGY LEVELS
   14 - ROTATION - Ref: CDMS (Oct. 2000) Müller et al. J. Mol. Struct. 742 215 (2005) https://doi.org/...
   ...
   !COLLISIONS BETWEEN
   2 CO + p-H2 -- Ref: Dagdigian MNRAS 514 2214 (2022) https://doi.org/10.1093/mnras/stac1430
   ...
   !SOURCE: EMAA https://emaa.osug.fr/details/CO, Rotation 2023-03-25 (id 3d0e1a5c), retrieved 2026-11-15

- Line 2: the molecule, and the dataset DOI if the database has one (EMAA).
- The level-count line: the type of levels and the reference of levels and lines
  (EMAA; CHIANTI: the ``.elvlc`` references).
- The line-count line: the reference of the radiative transitions (CHIANTI: the
  ``.wgfa`` references, without those of the ``.elvlc`` file and without the
  ``wgfa_tidy`` notes).
- Each partner line: ``<ID> <molecule> + <partner> -- Ref: <reference>``. LAMDA's free
  text is kept as the reference.
- After the data: ``!SOURCE:`` and the notes of the original file, as comment lines.
  RADEX, ProDiMo and other readers stop before them.

**Collision partners.** Only the partners of the format are kept: 1 = H2, 2 = p-H2,
3 = o-H2, 4 = e, 5 = H, 6 = He, 7 = H+. EMAA's para-H2O, ortho-H2O and CO partners
(which EMAA writes with the IDs 2, 3, 5 of p-H2, o-H2 and H) are not downloaded. Notes:

- No dataset has both the combined H2 and p-H2/o-H2.
- Many EMAA datasets have p-H2 but no o-H2.
- In LAMDA's ``hcn@hfs.dat`` and ``no+.dat`` the ID says H2 but the text says para-H2;
  the ID is used, as the format defines it.
- Files are read with pylamda, which identifies each partner by its ID, as the format
  defines it. The format is followed strictly: a file with other partners (an ID
  outside 1-7, an ID twice, or a partner text naming e.g. p-H2O, o-H2O or CO) is not
  supported, and astrolinedata says so instead of converting it. The ID is written as
  it is; ``pylamda check`` reports a name that disagrees with the ID (C02).

**Metadata** (``.json``): besides the common fields (database, dataset, version, molecule,
isotopologue, ``spin_isomer``, mass, download date, references):

- ``kind = "nlte"``, ``n_levels``, ``n_lines``, ``e_max`` [cm\ :sup:`-1`];
- ``collision_partners``: name, ID, number of transitions, T range, reference and DOIs
  per partner;
- ``level_type``, ``level_reference``, ``line_reference`` (CHIANTI), ``dataset_doi``;
- LAMDA: ``lamda`` (file, page, variant, comment on assumptions), the version is the
  file's ``Last-Modified`` date; EMAA: ``emaa`` (species, type, id, DOI id), the version
  is the date of the transition type; CHIANTI: ``chianti`` (ion, settings, what was left
  out), the version is the CHIANTI version.

``astrolinedata refs`` collects the references: Schöier et al. 2005 and van der Tak et
al. 2020 (LAMDA), Faure et al. 2025 and the EMAA DOI (EMAA), the dataset DOIs and, for
EMAA, the BibTeX of every paper (via Crossref).

Reading and comparing in Python
-------------------------------

.. code-block:: python

   import pylamda

   data = pylamda.read(".../emaa/HCN/1H-12C-14N__rot.dat")     # any LAMDA/RADEX file
   data.n_levels, data.level_energy, data.level_g, data.level_quanta
   data.line_up, data.line_low, data.line_a, data.line_freq
   data.partners                          # ['e', 'He', 'p-H2', 'o-H2']
   ph2 = data.partner("para-H2")          # any spelling
   ph2.temperatures, ph2.up, ph2.low, ph2.rates
   ph2.rate(100.0)                        # linear in T; outside the grid: error, or clamp=True

   diff = pylamda.compare(".../lamda/CO/12C-16O__co.dat", ".../emaa/CO/12C-16O__rot.dat")
   print("\n".join(diff.summary()))

pylamda (https://github.com/chrab/pylamda) reads LAMDA, EMAA and our files (also
ProDiMo's), and checks, fixes and combines them. ``pylamda.compare`` matches levels by quantum
numbers (or energy and weight), so renumbered levels do not show as changes, and reports
levels, lines, collision partners, temperature grids and rates that differ. For the
rates of each common partner it gives the ratio b/a (median and 5–95 % range, overall
and per common temperature) and the transitions that differ by more than ``rtol``,
largest deviation first.

The same from the command line (exit status 0 if the data agree, 1 if they differ,
2 if a file cannot be read, as for ``diff``):

.. code-block:: bash

   astrolinedata compare lamda/CO/12C-16O__co.dat emaa/CO/12C-16O__rot.dat --rtol 0.3

.. code-block:: text

   levels: 41 -> 14 (matched by quanta)
     removed: 14, 15, 16, 17, 18, ... (27 in all)
   ...
   p-H2: 820 -> 91 transitions, T 2-3000 K -> 5-400 K
     rates b/a (819 compared on 9 common temperatures): median 0.995, 90% within 0.943-1.2
     by temperature (median [5%-95%]): 5 K 1.00 [0.94-2.59]; 10 K 1.00 [0.95-1.79]; ...
     33 rates differ by more than 0.3 (relative), up to a factor 3.38 (13 -> 0 at 5 K)
     in 14 transitions: 13 -> 0 (b/a 3.38 at 5 K), 13 -> 2 (b/a 3.11 at 5 K), ...

``--json`` prints the full result, ``--max-items`` sets how many items are listed.

Updates
-------

``astrolinedata updates`` checks NLTE data too:

- **LAMDA**: files whose server date changed, files no longer linked from their page
  (superseded), new files on the page of a molecule you have, and entries of LAMDA's
  revision history after your download.
- **EMAA**: a new version of a downloaded transition type, transition types you have not
  downloaded, and entries of EMAA's news page after your download.
- **CHIANTI**: files converted from another CHIANTI version than the installed one.
- **CDMS**: a new version of a downloaded entry, or an entry that is gone.
- **BASECOL**: a downloaded set that is no longer current (with the set that replaces
  it), and new recommended sets of the molecules you have.

For a changed dataset the new version is compared with yours, and the report says what
changed (e.g. "new collision partner H", "p-H2: 1 rates changed").

Not available for NLTE data: wavenumber ranges, intensity cutoffs, FITS output (the
``.dat`` is always written).
