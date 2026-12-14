ExoMol
======

ExoMol (https://www.exomol.com, database ``exomol``) has computed line lists for hot
atmospheres (exoplanets, cool stars), often with billions of transitions. Its files are
not in the HITRAN format: a dataset has a ``.states`` file (energy levels), ``.trans``
files (Einstein A per pair of states), a ``.pf`` file (Q(T)) and a ``.def.json`` file
(the description). astrolinedata converts them to the HITRAN ``.par`` format with
PyExoCross, the conversion program of the ExoMol group.

.. code-block:: bash

   astrolinedata list exomol --molecules         # all ExoMol molecules
   astrolinedata datasets SiO                    # datasets per isotopologue
   astrolinedata download SiO 28Si-16O           # recommended dataset
   astrolinedata download SiO 28Si-16O --dataset EBJT
   astrolinedata download CH3 12C-1H3 --numin 0 --numax 2000 --allow-large

.. code-block:: python

   import astrolinedata as ald

   ald.datasets("SiO")                           # {iso slug: [DatasetInfo, ...]}
   ald.download("SiO", "28Si-16O")
   ald.download("SiO", "28Si-16O", dataset="EBJT")

PyExoCross needs the extra ``exomol`` (``pip install "astrolinedata[exomol]"``) and the
``wget`` program on the ``PATH``.

Datasets
--------

ExoMol can have several line lists (datasets) of one isotopologue, and recommends one of
them. The recommended datasets come from ExoMol's master file ``exomol.all``, all
datasets from the ExoMol API (the same API that PyExoCross uses); both are cached for
7 days.

- Without ``--dataset`` the recommended dataset is used. If an isotopologue has no
  recommended dataset, the only available one is used; if there are several, the
  command stops and lists them so you can pick one with ``--dataset``.
- ``exomol.all`` can recommend two datasets for one isotopologue (CO 12C-16O: 4thplus
  and Li2015); then the first one listed is used.
- ``astrolinedata datasets MOLECULE`` lists all datasets of a molecule; the ``.json``
  records whether the downloaded one is recommended (``recommended_dataset``).

Download and large datasets
---------------------------

PyExoCross downloads the ``.def.json``, ``.pf``, ``.states.bz2`` and ``.trans.bz2``
files (with ``wget``) into ``<cache>/exomol/<molecule>/<iso slug>/<dataset>/``, the same
layout as on exomol.com. The cache is complete only with all transition files that the
``.def.json`` announces; an incomplete cache is downloaded again. Older versions of a
transition file (``<name>_v2.trans.bz2``, ``<name>__<yyyymmdd>.trans.bz2``) are not
used. PyExoCross unpacks transition files larger than 1 GB into ``decompressed/`` in the
cache.

Big datasets come in wavenumber segments (``12C-1H3__AYYJ__00000-01000.trans.bz2``,
...). With ``--numin``/``--numax`` only the segments that overlap the range are
downloaded (:doc:`lte`, section "Wavenumber ranges and intensity cutoff").

Some ExoMol datasets are huge: CH\ :sub:`3` AYYJ has 2 billion transitions in 10 files
(18 GB to download, about 330 GB as ``.par``). Before downloading, the number of
transitions is checked; above ``[exomol] max_transitions`` (default 1 million) the
download stops and shows the size (``--allow-large`` overrides it). The limit counts the
transitions that have to be read: with a wavenumber range, those of the transition files
that overlap it. Converting a few million transitions already takes minutes and several
GB of memory (CH\ :sub:`3` AYYJ, 0–200 cm\ :sup:`-1` from a file with 32 million
transitions: 16 min, 9 GB).

``[exomol] pyexocross_cache`` is the ``cache`` option of PyExoCross. With ``"parquet"``
(default), PyExoCross first writes the needed transitions with their states to a Parquet
range cache in the raw-data directory (``.pyexocross_cache``) and converts from there.
This needs disk space (about 180 MB for 27Al-16O ATP), but later conversions of the same
dataset are faster. ``"auto"`` (the PyExoCross default) reads small line lists in memory
and ``"none"`` uses no cache. In memory mode, PyExoCross 1.1.22 writes wrong lines for
some datasets (e.g. 27Al-16O ATP); astrolinedata then stops the conversion (see
`Checks`_ below).

During a conversion, a status line on the terminal shows the elapsed time and the
current PyExoCross step, e.g. ``1:12  transitions: combining 40%``. The output of
PyExoCross and wget goes to log files in ``<cache>/exomol/logs/`` (on the terminal with
``-v``).

From ExoMol to the HITRAN format
--------------------------------

**PyExoCross converts, astrolinedata does not change the result.** astrolinedata calls
PyExoCross, moves its ``.par`` file to the output directory unchanged, writes the ``.pf``
file from the dataset's ``.pf`` file and writes the metadata. It does not compute or
correct any value. The only options it chooses are which quantum numbers go into the four
quanta fields, and in which format (`Quantum numbers`_ below).

Where the values in the ``.par`` file come from (field layout: :ref:`par-format`):

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Field
     - Value in ExoMol data
   * - M, I
     - ``99`` and ``1`` for every line: ExoMol has no HITRAN ids (the FITS header has
       ``MOLEC_ID = 99``, ``ISO_ID = 1``).
   * - ν
     - E′ − E″ from the states file. Transitions with E′ < E″ are left out.
   * - S
     - computed by PyExoCross at T = 296 K:
       S = g′ A exp(−c\ :sub:`2` E″/T) (1 − exp(−c\ :sub:`2` ν/T)) / (8πc ν² Q(T)),
       with Q(296 K) from the dataset's ``.pf`` file and abundance 1. S is per molecule of
       the isotopologue, **not** multiplied by the natural abundance
       (``abundance_scaled = false``).
   * - A
     - the Einstein A of the ``.trans`` file.
   * - γ\ :sub:`air`, γ\ :sub:`self`, n\ :sub:`air`
     - PyExoCross's fixed defaults: γ\ :sub:`air` = γ\ :sub:`self` = 0.07
       cm\ :sup:`-1` atm\ :sup:`-1`, n\ :sub:`air` = 0.5. PyExoCross would read
       ExoMol ``.broad`` files, but it does not download them, so the defaults are used
       for every line. The broadening defaults of the ``.def.json`` are only recorded in
       the metadata (``line_list.broadening_defaults``). These are placeholders, not
       data: codes that need pressure broadening must not use these fields.
   * - δ\ :sub:`air`
     - blank (no pressure shifts in ExoMol).
   * - E″
     - the lower-state energy from the states file.
   * - V′, V″, Q′, Q″
     - quantum numbers from the states file (`Quantum numbers`_ below). They are
       **not** in HITRAN's layout per molecule class.
   * - ``ierr``
     - only the first code (ν) is set, from the state uncertainties
       (√(unc′² + unc″²)), the others are 0. **A dataset without uncertainties gets the
       code 9** (< 10\ :sup:`-8` cm\ :sup:`-1` in HITRAN's scale), and PyExoCross 1.1.22
       also gives uncertainties ≥ 1 cm\ :sup:`-1` the code 9 instead of 0. Do not read
       the code as an accuracy without checking the dataset.
   * - ``iref``, line-mixing flag
     - blank.
   * - g′, g″
     - the total degeneracies of the states file, including the nuclear-spin factor;
       the same convention as the dataset's Q(T).

Two consequences when you compare ExoMol and HITRAN lines of one isotopologue:
S\ :sub:`HITRAN` ≈ abundance × S\ :sub:`ExoMol` (and the two Q(T) differ a little), and
the quanta fields do not match character for character. The text of the fields also
differs: PyExoCross writes ``0.070`` where HITRAN writes ``.0700``. So
``check-fits`` reports ExoMol files as "same values", not "identical".

Quantum numbers
~~~~~~~~~~~~~~~

Each ``.par`` quanta field has 15 characters: V′, V″ (global, vibronic) and Q′, Q″
(local, rotational). PyExoCross fills them from the states file if it gets the labels
and formats; otherwise it writes ``0.0``. astrolinedata chooses them from the
``.def.json`` of the dataset (:func:`~astrolinedata.backends.exomol.select_quanta`):

- The quantum numbers are the states-file fields after ID, E, g, J and the optional
  uncertainty, lifetime and g-factor, without ``Auxiliary:`` fields, named without their
  prefix (``dcs:v`` → ``v``). The labels are those of ExoMol's quantum cases
  (https://www.exomol.com/data/quantum-cases/).
- **Global**: the electronic state, then the vibrational labels (``v``, ``v1``, ...,
  ``l``, ``Gvib``).
- **Local**: J, then K, Ka, Kc, N, Omega, symmetry and parity labels (``+/-``, ``e/f``),
  then the others.
- Labels are taken in this order while they fit into 15 characters; the others are not
  written. PyExoCross joins the formatted values and right-justifies them in the field.
  Unlike HITRAN, the upper local field has J′.
- The formats are those of the ``.def.json``, with two changes: Omega and Sigma get one
  decimal when declared as integers (they are half-integers for an odd number of
  electrons), and a combined format such as ``%7d/%7.1f`` (J) becomes ``%7.1f``.

Examples (leading blanks left out):

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - Dataset
     - Global (V′, V″)
     - Local (Q′, Q″)
   * - SiO/EBJT
     - ``1`` (v)
     - ``2.0`` (J)
   * - MgH/XAB
     - ``X2SIGMA+  8`` (state, v)
     - ``20.5 -0.5-f`` (J, Omega, ``+/-``, ``e/f``); Lambda and Sigma do not fit

The ``.json`` records the layout (``line_list.quanta``: labels, formats, widths and the
labels not written), so the fields can be split again. In FITS files the quanta strings
are the same.

Partition function
~~~~~~~~~~~~~~~~~~

The ``.pf`` file is the dataset's own ``.pf`` file, as ExoMol recommends: interpolated
linearly onto the ``[partition_function]`` grid (on whole kelvins the values are those
of the file) and cut at its temperature range (e.g. 1–2000 K for CH\ :sub:`3` AYYJ).
Nothing is extrapolated. PyExoCross computes S with Q(296 K) from the same file, so the
``.par`` and ``.pf`` files are consistent.

Selections
~~~~~~~~~~

``--numin``/``--numax`` and ``--smin`` are passed to PyExoCross
(``conversion_min_freq``, ``conversion_max_freq``, ``conversion_threshold``). The
cutoff compares S as defined above, without abundance (:doc:`lte`).

Checks
~~~~~~

astrolinedata checks the ``.par`` file of PyExoCross before it uses it:

- Every line must have 160 characters and no ``nan`` or ``inf`` in a numeric field;
  otherwise the conversion stops. PyExoCross 1.1.22 shifts columns between rows when it
  drops a transition with ν < 0 in memory mode; this is why ``pyexocross_cache`` is
  ``"parquet"`` by default.
- Transitions to states without energy (``nan`` in the states file) are left out by
  PyExoCross; astrolinedata gives a warning and notes it in the ``.json``.
- ExoMol gives the broadening in cm\ :sup:`-1` bar\ :sup:`-1` (2016 paper) or
  cm\ :sup:`-1` atm\ :sup:`-1` (2024 paper); the HITRAN fields are per atm. The
  difference (1.3 %) does not matter for the fixed defaults above.

Metadata
~~~~~~~~

Besides the common fields (:doc:`lte`, section Output files), the ``.json`` of an
ExoMol line list has ``abundance_scaled = false``, ``recommended_dataset`` and in
``line_list``: the PyExoCross version (``tool_version``), ``species_id`` (991),
``intensity_reference_temperature`` (296 K), ``broadening_defaults``, ``quanta`` and the
number of transitions of the dataset (``n_transitions_exomol``). The ``.def.json`` is
copied next to the output files.

Updates and references
----------------------

``astrolinedata updates`` compares the version in the ``.def.json`` on exomol.com with
yours, and reports when ExoMol recommends another dataset for one of your isotopologues.

References (in the ``.json`` and from ``astrolinedata refs``): Tennyson et al. 2024
(ExoMol 2024 release), Zhang et al. 2024 (PyExoCross) and the DOI of the dataset.
