NLTE data (LAMDA, EMAA, CHIANTI, CDMS, BASECOL)
===============================================

Besides line lists, ``astrolinedata`` downloads data for non-LTE line radiative
transfer: energy levels, Einstein A coefficients and collision rate coefficients, from

* **LAMDA**, the Leiden Atomic and Molecular Database
  (https://home.strw.leidenuniv.nl/~moldata/, database ``lamda``),
* **EMAA**, Excitation of Molecules and Atoms for Astrophysics
  (https://emaa.osug.fr, database ``emaa``), and
* **CHIANTI**, atoms and atomic ions from a local CHIANTI database
  (https://www.chiantidatabase.org, database ``chianti``; see :ref:`chianti` below),
* **CDMS**, the Cologne Database for Molecular Spectroscopy
  (https://cdms.astro.uni-koeln.de, database ``cdms``): levels and radiative transitions
  only, **without collision data** (see :ref:`cdms` below), and
* **BASECOL**, the collision database of the VAMDC consortium
  (https://basecol.vamdc.eu, database ``basecol``): the original files of collision
  data sets, to be combined with a CDMS file by hand (see :ref:`basecol` and
  :ref:`combine` below).

LAMDA and EMAA use the LAMDA/RADEX file format; the output is in that format for all.
NLTE databases are never guessed: give ``--db lamda``, ``--db emaa``, ``--db chianti``,
``--db cdms`` or ``--db basecol`` (Python: ``database=``).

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

- LAMDA: the datafiles (``co``, ``oh2o@daniel``, ``hcn@hfs``, ...). Their isotopologue,
  spin isomer and variant come from a table in the package, because LAMDA's file names
  do not say this reliably. A new file that is not in the table yet is listed without
  isotopologue (output ``<molecule>__<file>``); ``--all-isos`` includes it, with
  ``--dataset all`` it is only named in a warning.
- EMAA: the transition types: ``rot`` (Rotation), ``hfs`` (Hyperfine Structure), ``fs``
  (Fine Structure), ``rovib`` (Rovibration), ``rot-hot``, ``hfs-hot``. An archived
  version is selected with its date, e.g. ``rot-2021-12-21``.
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

.. _chianti:

CHIANTI (atoms and atomic ions)
-------------------------------

CHIANTI has energy levels, radiative data and electron and proton collision data for the
ions of H to Zn. The backend reads a local copy of the database. astrolinedata is tested
with one CHIANTI version (11.0.2); ``astrolinedata chianti install`` downloads it once
(607 MB from `Zenodo <https://doi.org/10.5281/zenodo.25105774>`_, 3.4 GB unpacked)
into ``<cache_dir>/chianti/database/11.0.2``. ``cache-clear chianti`` deletes it again.

To use a database that is already installed (for example from SolarSoft), give its
directory as ``[chianti] xuvtop`` in the configuration or in the environment variable
``XUVTOP``. The database directory is, in this order: ``[chianti] xuvtop``, ``XUVTOP``,
the database installed by ``chianti install``. Without any of them, ``search --db
chianti`` says so in an INFO message (a search of all databases stays silent), and
``list`` and ``download`` stop with that message as an error.
``updates`` reports a database version other than 11.0.2. The conversion needs ChiantiPy
(``pip install "astrolinedata[chianti]"``); listing and searching do not.

.. code-block:: bash

   astrolinedata chianti install                 # once: download CHIANTI 11.0.2
   astrolinedata list chianti                    # all ions with level data
   astrolinedata download "Ne III" --db chianti  # also Ne++, Ne_p2 or ne_3
   astrolinedata download Si+ --db chianti

An ion is named as for LAMDA (``Ne++``, ``C+``; from charge 3 on ExoMol's ``Fe_p12``),
with the iso slug of the main isotope (``20Ne_p2``) and the CHIANTI name as dataset:
``chianti/Ne_p2/20Ne_p2__ne_3.dat``. The ``[chianti]`` settings choose the content
(:doc:`configuration`):

- ``e_max`` [K]: only levels with E/k up to this value (default 1.5 × 10\ :sup:`5` K,
  about 104 000 cm\ :sup:`-1`). The
  levels are numbered 1..N in CHIANTI's order; the ``.json`` lists the CHIANTI number of
  each level (``chianti.chianti_levels``).

  For one download, ``--numax`` (Python: ``numax=``) sets the limit as a wavenumber
  [cm\ :sup:`-1`] instead: it is converted to E/k (``e_max = numax × 1.4387769`` K) and
  replaces ``e_max``. The lines then have wavenumbers up to ``numax`` too. The file name
  stays the same, so a new download with another limit overwrites the file; the limit
  used is in the ``.json`` (``chianti.e_max``). ``--numin`` is not available.

  .. code-block:: bash

     astrolinedata download "O I" --db chianti --numax 50000   # levels up to 50 000 cm-1

- ``temperatures`` [K]: the grid of the rate coefficients (default 10 K to 30 000 K).

How the data are converted (the values are taken unchanged, except for the factor
applied to transitions that are turned around, see the last item):

- **Levels**: the observed energy; where CHIANTI has none, its theoretical energy, which
  CHIANTI also uses for these wavelengths. Such levels are listed in a note in the file
  and in ``chianti.theoretical_levels``. The quanta column is CHIANTI's label
  (``2s2.2p4_3P2``).
- **Lines**: all transitions between the kept levels; frequencies from CHIANTI's vacuum
  wavelengths. Two-photon continua (H and He sequences) are left out.
- **Collision partners**: electrons (``e``) and protons (``H+``), the de-excitation rate
  coefficients computed by ChiantiPy from CHIANTI's fits. Temperatures at which a fit
  gives a negative rate are left out (``chianti.dropped_temperatures``). Proton data
  that are usable only above 10\ :sup:`4` K are dropped (``chianti.dropped_partners``).
  For neutral gas, other partners (H, H\ :sub:`2`) must come from elsewhere.
- **Transitions turned around.** CHIANTI numbers the levels by their theoretical energy
  and always takes the higher-numbered level as the upper one. Where the observed
  energies have another order (e.g. O II :sup:`2`\ D\ :sub:`3/2,5/2`, Fe II, Fe III),
  that "upper" level has the lower energy. A LAMDA reader computes the reverse rate from
  the energies in the file, so such a row would give both rates too large by
  exp(\|ΔE\|/kT) (Fe III: up to 6400 K). These transitions are therefore written from
  the level with the higher energy, and their rate coefficients and A values are
  multiplied by g(lvl2)/g(lvl1). For the rates this is exact (the effective collision
  strength is symmetric). Every such transition is listed in ``chianti.swapped`` (written
  and CHIANTI level numbers, factor), and a note in the file gives their number.

The computed values are rounded to significant digits: rate coefficients (and the A
values of turned-around transitions) to 5, frequencies to 9, E\ :sub:`up` to 8. The
``!SOURCE:`` line and the ``.json`` give the CHIANTI and ChiantiPy versions, not the
local path of the database.

``astrolinedata updates`` reports local files converted from another CHIANTI version
than the installed one (the CHIANTI website is not checked). References: Dere et al.
1997 and Dufresne et al. 2024 (version 11), plus the CHIANTI references of each ion in
the file: those of the ``.elvlc`` file on the level-count line, those of the ``.wgfa``
file on the line-count line (each in one line; continuation lines joined, the ones the
``.elvlc`` file has already and the ``wgfa_tidy`` notes left out), those of the
``.scups`` and ``.psplups`` files on the partner lines.

.. _cdms:

CDMS (levels and lines, no collision data)
------------------------------------------

CDMS has no collision data. Its catalogue entries are converted to LAMDA files with the
levels and radiative transitions only (``!NUMBER OF COLL PARTNERS`` = 0), e.g. as a
basis to which collision rates from another file are added later (BASECOL rates:
:ref:`combine`).

.. code-block:: bash

   astrolinedata list cdms CO+                     # entries (tags) of CO+
   astrolinedata download CO+ --db cdms            # CO+, v=0 (tag 28513)
   astrolinedata download CO+ --db cdms --dataset c028519   # CO+, v=1
   astrolinedata download CO --db cdms --numax 500 # levels up to 500 cm-1

- **Datasets**: one per CDMS entry (tag), named ``c<tag>`` with 6 digits (``c028513``).
  Without ``--dataset`` the entry of the vibrational ground state (``v=0``) of the main
  isotopologue is taken. The CDMS name (``CO+, v=0``, ``C-13-O``) is parsed into the
  molecule and the iso slug; entries in other notations (``c-C3H2``, ``HC(O)OH``) are
  listed by their CDMS name, without iso slug. Output e.g.
  ``cdms/CO_p/12C-16O_p__c028513.dat``.
- **Levels**: from the lines of the entry; lower state energies as given, upper ones
  from E\ :sub:`low` + ν. The weights are the upper state degeneracies of the catalogue;
  a state that is only a lower state gets the nuclear-spin factor of the upper state of
  its line. Labels: the quantum numbers joined by ``_`` (``1_1.5`` = N=1, J=1.5).
  Entries with hyperfine structure for only some levels are not supported.
- **Lines**: frequencies of the catalogue; Einstein A from the 300 K intensities with
  Q(300 K) of the entry's documentation (Pickett et al. 1998). The dipole moment of the
  documentation is noted in the file.
- ``--numax`` (Python: ``numax=``): highest level energy [cm\ :sup:`-1`] (``cdms.e_max``
  in the ``.json``); ``--numin`` is not available.
- **Quantum-number names**: the ``.json`` has the names of the quantum numbers of the
  entry (``cdms.quanta``, e.g. ``["N", "J"]``), taken from the CDMS quantum-number format.
  :ref:`combine` needs them. Files converted by an older version have no names: convert
  the entry again with ``--force``.
- **Unit dipole moment**: some entries were computed with a unit dipole moment, and their
  intensities are wrong by µ\ :sup:`2`. If a reviewed dipole moment exists
  (``backends/cdms_dipoles.json``, tag → µ and reference), A is scaled with it and the
  file says so. Otherwise a warning is given, the file has a note and the ``.json`` has
  ``unit_dipole = true`` (and ``dipole_factor`` is 1). The table has no entries yet.
- **Updates**: the version of each local entry in its documentation page.

References: Müller et al. 2005, Endres et al. 2016, and the references of the entry (in
``cdms.documentation`` of the ``.json``).

.. _basecol:

BASECOL (collision rates, original files)
-----------------------------------------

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

.. _combine:

Combining CDMS levels and lines with BASECOL rates
--------------------------------------------------

ProDiMo needs LAMDA files for molecules that LAMDA does not have, or has only with old
data. CDMS has the levels and lines, BASECOL the collision rates. ``combine`` joins them
into one LAMDA file. **You** run the step and decide what goes into the file:
astrolinedata does not choose between sets and does not download inside ``combine``. It
works offline, with local files only, reports every step, and stops if something is not
clear. You are responsible for the result.

.. code-block:: bash

   astrolinedata download CO+ --db cdms          # levels and lines (no collisions)
   astrolinedata download CO+ --db basecol       # original BASECOL files
   astrolinedata combine cdms/CO_p/12C-16O_p__c028513.dat 384
   # several partners: one set per partner, IDs with spaces or commas (HCN sets of
   # `list basecol HCN`: p-H2 189, o-H2 210, He 156)
   astrolinedata combine <hcn_cdms>.dat 189 210 156
   astrolinedata combine <hcn_cdms>.dat 189,210 --all-levels -o my_hcn.dat

.. code-block:: python

   path = ald.combine("cdms/CO_p/12C-16O_p__c028513.dat", ["384"])   # returns the .dat Path

``SET`` is the BASECOL ID (looked up in ``<output_dir>/basecol/<molecule>/``), a set
directory or its record ``.json``. IDs are separated by spaces or commas. The CDMS
``.json`` must be next to the ``.dat``. The input must be a CDMS file (``database = "cdms"``
in the ``.json``), not a LAMDA file and not a file made by ``combine``. An existing output
is not replaced without ``--force``, also with ``-o``. An output whose ``.dat``, ``.json``
or ``.kv`` would replace a file of the CDMS input is refused, also with ``--force``. In ``basecol<ids>``, the IDs are sorted and joined by
``-``:

.. code-block:: text

   <output_dir>/combined/<molecule>/<iso_slug>__cdms<tag>__basecol<ids>.dat   (.json, .kv)
   combined/CO_p/12C-16O_p__cdms28513__basecol384.dat
   combined/HCN/1H-12C-14N__cdms<tag>__basecol156-189-210.dat

========================  ==============================================================
Option                    Meaning
========================  ==============================================================
``--split statistical``   How rates of coarse levels are split (the only method).
``--numax CM-1``          Drop levels above this energy [cm\ :sup:`-1`].
``--all-levels``          Keep all CDMS levels, not only those with rates.
``--allow-unit-dipole``   Accept a CDMS entry with an unfixed unit dipole moment.
``--cdms-quanta N,J``     Names of the CDMS quantum numbers (see below).
``--force``               Overwrite an existing output.
``-o FILE``               Output ``.dat`` file.
========================  ==============================================================

**Steps.**

1. **Checks.** Each set needs a LAMDA collision partner (IDs: H2 1, p-H2 2, o-H2 3, e 4,
   H 5, He 6, H+ 7). One set per partner: two sets of
   the same partner stop ``combine`` (it names both IDs). H2 together with p-H2 or o-H2
   also stops it (the same collisions twice). The target must be a linear molecule and
   the same molecule as the CDMS file. If BASECOL gives the rates of another
   isotopologue (it often uses the main one), a warning says so.
2. **Quantum numbers.** The names of the CDMS quantum numbers are in the ``.json`` of the
   CDMS file. The CDMS format number 112 has two meanings: (N, J) of a 2Σ radical, or
   (J, F) of hyperfine levels. astrolinedata does not guess: the ``.json`` has what the
   entry says, and ``--cdms-quanta N,J`` (Python: ``cdms_quanta=("N", "J")``) replaces it.
   The BASECOL names come from the level file.
3. **Level matching.** BASECOL levels and CDMS levels are matched by the quantum numbers
   they share. Equal quantum numbers match 1:1. If BASECOL is coarser (N only; CDMS has N
   and J), the rates are split. If BASECOL is finer than CDMS, or has a level that CDMS
   does not have, ``combine`` stops with the level and the set. ``combine`` also stops if
   the CDMS levels of one BASECOL level are spread in energy by more than half the gap to
   the nearest other BASECOL level. Then a CDMS quantum number that BASECOL does not have
   separates other states (for example ``v`` in ``--cdms-quanta v,J`` with a BASECOL set in
   J only: v = 0 and v = 1 in one group). Fine and hyperfine structure is much smaller
   (CO\ :sup:`+` N = 4: 0.04 cm\ :sup:`-1`, half the gap: 7.7 cm\ :sup:`-1`).
   The energies of CDMS are used. A difference to the BASECOL energy larger than
   max(0.1 cm\ :sup:`-1`, 1 %) gives a warning per level (BASECOL energies are often
   theoretical; CO\ :sup:`+` N=4: 38.64 against 39.35 cm\ :sup:`-1`).
4. **Splitting** (``--split statistical``; Faure & Lique 2012, MNRAS 425, 740). A BASECOL
   rate k(U→L) between coarse levels gives for each level u of U and l of L

   .. math::

      k(u \to l) = k(U \to L)\,\frac{g(l)}{\sum_{l' \in L} g(l')}

   so the sum over l gives k(U→L) again. The weights g are those of CDMS. There are no
   rates between two levels of the same BASECOL level. For hyperfine levels (J → J F) the
   same formula applies.
5. **Rates and detailed balance.** The file has downward rates. A set that gives only
   upward rates gets its downward rates from detailed balance (with the CDMS energies and
   weights). If a set gives both, they are compared: a warning is given above 5 %, and
   the downward rates are used. If an upward-only set has the rate 0 at some
   temperatures (BASECOL prints ``0.0000e+00``), the downward rate is 0 there too; a
   warning gives the number of these points. Points with an upward rate of 0 are not
   checked against detailed balance (the report gives their number). The upper level of a pair is decided by the CDMS energies,
   and by the CDMS level number if these are equal (the hyperfine levels of one J of HCN
   have the same BASECOL energy). If this order disagrees with the direction in BASECOL,
   the rate is converted by detailed balance and a warning says how many rates this
   affects. No rate is dropped silently.
6. **Levels.** Default: only the CDMS levels that have collision rates for at least one
   partner are kept (and the lines between them). ``--all-levels`` keeps all CDMS levels,
   also those that BASECOL does not cover (for example levels above its energy range).
   These levels have lines but no collision rates, and a warning gives their number.
   ``--numax`` drops levels above the energy.
7. **Unit dipole moments.** If the CDMS entry was computed with a unit dipole moment, the
   A values are wrong by µ\ :sup:`2`. ``combine`` stops, unless the reviewed dipole table
   (``backends/cdms_dipoles.json``) fixed A when the CDMS file was made, or you give
   ``--allow-unit-dipole`` (a warning is stored in the file).
8. **Output.** ``combine`` rounds all rates to the significant digits that BASECOL uses in
   the rate file of the set (CO\ :sup:`+` set 384: 5). The ``.json`` stores the digits per
   set (``combined.sets[].digits``). The ``.dat`` has partner lines that name the BASECOL
   set (with its DOI) and, for split rates, the splitting method (with the DOI of Faure & Lique 2012,
   so that ``pylamda bib`` finds both references). astrolinedata writes these DOIs with the
   prefix ``doi:`` (``doi:10.1111/j.1365-2966.2012.21601.x``). The ``.dat`` also has
   notes with the inputs (CDMS entry and version, BASECOL IDs and version dates, collider
   level, level selection) and all warnings (as comment
   lines after the data). The ``.json`` keeps ``database = "cdms"`` and the CDMS data; the
   record of the step is under ``combined`` (CDMS file, tag and version, quantum-number
   names, IDs, versions, collider levels and records of the sets, options, warnings). The references are
   those of CDMS, BASECOL, each set, and Faure & Lique 2012 if rates were split.
   ``astrolinedata refs`` includes the combined files (``--db combined``: only these). The
   record documents the inputs; it is not an interface to build the file again. The
   result passes the pylamda checks (``pylamda check``).

On the screen: the matched and split levels, the rates per partner, the temperature range
and the warnings. The exit status is 2 if the inputs cannot be combined.

.. warning::

   **Collider levels: only the lowest level is used.** BASECOL rates can depend on the
   rotational level of the collider (p-H2 j = 0, 2, ...; o-H2 j = 1, 3, ...). ``combine``
   uses only the rows where the collider stays in the lowest level of the collider table
   (p-H2 j = 0, o-H2 j = 1); ``combine`` stops if level 1 of the collider table is not its
   lowest level. Rates with the collider in a higher level are **not** used.
   At temperatures where H2 is rotationally excited, the rates can be incomplete.
   The result can then be a poor approximation. Sets with thermalised rates have only
   one collider level and are used as they are. A set that has no rows for the lowest collider level
   (e.g. rates only for p-H2 j = 2) stops ``combine`` with a message. The collider level
   (for example ``p-H2 J=0``) is written in the notes and in the ``.json``
   (``combined.sets[].collider_level``).

Other limits of the first version: only linear molecules (no symmetric or asymmetric tops,
no ortho/para H2O or NH3); CDMS as the source of levels and lines (not JPL); the split
method ``statistical`` only; CDMS entries with hyperfine structure for only some levels are
not supported; no extrapolation of rates in temperature or to other levels.

A file made by ``combine`` is used like any other LAMDA file (``astrolinedata compare``,
``pylamda check``). Compare it with other data before you use it. Check for CO\ :sup:`+`
with the hand-made file of the ProDiMo tests: same transitions, rates differ by less than
3·10\ :sup:`-5` (relative); the A values differ because CDMS 28513 has µ\ :sub:`a` = 2.61 D
and the hand-made file (JPL 28009) was scaled to 2.5 D.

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

Adding a collision partner from another file
--------------------------------------------

A dataset may lack a collision partner that another source has, e.g. LAMDA's
``oatom@lique.dat`` has no electrons, the CHIANTI conversion of O I has them.
``add-partner`` copies the rates of one partner into a new file:

.. code-block:: bash

   astrolinedata add-partner lamda/O/16O__oatom@lique.dat chianti/O/16O__o_1.dat e
   # e: 3 transitions added (7 with levels not in the target), levels matched by energy
   #    (max |dE| 0.00825 cm-1)  ->  lamda/O/16O__oatom@lique+e.dat

.. code-block:: python

   ald.add_partner("lamda/O/16O__oatom@lique.dat", "chianti/O/16O__o_1.dat", "e")

- **Levels** are matched by their quantum numbers if these are unique and use the same
  notation, otherwise by energy (within 0.1 cm\ :sup:`-1` + 10\ :sup:`-4` E, option
  ``--atol``) and equal weight g; ``--match index`` uses the level numbers.
- **Only transitions between levels of the target are added** (O I: 3 of 10, the others
  go to the :sup:`1`\ D and :sup:`1`\ S levels the LAMDA file does not have), with the
  target's level numbers. Temperatures and rates are copied unchanged; each partner keeps
  its own temperature grid.
- **Stopped with an error**: the target has the partner already (``--replace`` replaces
  it), a matched level has another weight g, or the two files order two levels
  differently (the rates would go from the lower to the higher level).
- **Output**: ``<target>+<partner>.dat`` (or ``--output``) with a note line naming the
  source; the ``.json`` is the target's, with ``dataset`` = ``<dataset>+<partner>``, the
  partners updated, the source's references added and an ``added_partners`` record
  (level map, number of transitions, source file, database, dataset and version).
- Things to check yourself: that both files describe the same levels (the same
  energies and g of the target are used for the reverse rates), and the temperature
  range of the added rates (each reader extrapolates or clamps per partner).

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
- **CDMS**: a new version of a downloaded entry, or an entry that is gone.
- **BASECOL**: a downloaded set that is no longer current (with the set that replaces
  it), and new recommended sets of the molecules you have.

For a changed dataset the new version is compared with yours, and the report says what
changed (e.g. "new collision partner H", "p-H2: 1 rates changed").

Not available for NLTE data: wavenumber ranges, intensity cutoffs, FITS output (the
``.dat`` is always written).
