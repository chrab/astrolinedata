.. _cdms:

CDMS (levels and lines, no collision data)
==========================================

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
