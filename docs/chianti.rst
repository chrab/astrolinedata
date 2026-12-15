.. _chianti:

CHIANTI (atoms and atomic ions)
===============================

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
  about 104 000 cm\ :sup:`-1`).

  For one download, ``--numax`` (Python: ``numax=``) sets the limit as a wavenumber
  [cm\ :sup:`-1`] instead: it is converted to E/k (``e_max = numax × 1.4387769`` K) and
  replaces ``e_max``. The lines then have wavenumbers up to ``numax`` too. The file name
  stays the same, so a new download with another limit overwrites the file; the limit
  used is in the ``.json`` (``chianti.e_max``). ``--numin`` is not available.

  .. code-block:: bash

     astrolinedata download "O I" --db chianti --numax 50000   # levels up to 50 000 cm-1

- ``temperatures`` [K]: the grid of the rate coefficients (default 10 K to 30 000 K).

How the data are converted (the values are taken unchanged, except for the negative
rates set to 0 and the factor applied to transitions that are turned around, see the last
two items):

- **Levels**: the observed energy; where CHIANTI has none, its theoretical energy, which
  CHIANTI also uses for these wavelengths. Such levels are listed in a note in the file
  and in ``chianti.theoretical_levels``. The quanta column is CHIANTI's label
  (``2s2.2p4_3P2``).
- **Level order**: the levels are sorted by energy and numbered 1..N, as the LAMDA
  format requires, so every transition has up > low (ProDiMo checks this). CHIANTI's own
  numbering follows the theoretical energies and can differ where observed energies are
  inverted (Mg II 3d :sup:`2`\ D: J = 5/2 lies below J = 3/2). The sort is pylamda's fix
  L01 (a stable sort, only a renumbering); a note in the file says how many levels moved
  (``chianti.levels_moved``), and ``chianti.chianti_levels`` gives the CHIANTI number of
  each written level.
- **Lines**: all transitions between the kept levels; frequencies from CHIANTI's vacuum
  wavelengths. Two-photon continua (H and He sequences) are left out.
- **Collision partners**: electrons (``e``) and protons (``H+``), the de-excitation rate
  coefficients computed by ChiantiPy from CHIANTI's fits. Proton data that are usable
  only above 10\ :sup:`4` K are dropped (``chianti.dropped_partners``). For neutral gas,
  other partners (H, H\ :sub:`2`) must come from elsewhere.
- **Negative rates.** For a few transitions, mostly between highly excited levels,
  CHIANTI's fits give negative rates at low temperatures, and the values next to them
  oscillate. ``[chianti] negative_rates`` chooses what happens:

  - ``"zero-low-branch"`` (default): the rates of such a transition are set to 0 at all
    temperatures up to the highest one with a negative value; the values above are kept.
    0 means no collisional coupling of the two levels at these temperatures. A
    transition with a negative value at the highest temperature is left out. The
    ``.json`` lists them (``chianti.zeroed_rates``, ``chianti.dropped_transitions``, with
    the highest negative temperature ``t_zero``), and a note in the file gives their
    number. All other transitions keep all temperatures.
  - ``"drop-temperatures"``: every temperature at which any transition of the partner
    has a negative rate is left out for all transitions
    (``chianti.dropped_temperatures``). One bad fit can remove a large part of the grid:
    S II with ``e_max = 300000`` loses 10–3000 K for electrons because of 9 of 2415
    transitions, Fe II loses 300–2000 K because of 3 of 4339.
- **Transitions turned around.** CHIANTI numbers the levels by their theoretical energy
  and always takes the higher-numbered level as the upper one. Where the observed
  energies have another order (e.g. O II :sup:`2`\ D\ :sub:`3/2,5/2`, Fe II, Fe III),
  that "upper" level has the lower energy. A LAMDA reader computes the reverse rate from
  the energies in the file, so such a row would give both rates too large by
  exp(\|ΔE\|/kT) (Fe III: up to 6400 K). These transitions are therefore written from
  the level with the higher energy, and their rate coefficients and A values are
  multiplied by g(lvl2)/g(lvl1). For the rates this is exact (the effective collision
  strength is symmetric). Every such transition is listed in ``chianti.swapped`` (written
  and CHIANTI level numbers, factor), and a note in the file gives their number. With the
  sorted levels, such a transition then also has the higher level number as upper.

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
