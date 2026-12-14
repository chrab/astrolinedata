Combining data sets
===================

Two commands make a new LAMDA file from files you have already downloaded:
``combine`` joins the levels and lines of a CDMS file with BASECOL collision rates,
``add-partner`` copies one collision partner from another LAMDA file into a dataset.
Both work offline, and you decide what goes into the file.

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
