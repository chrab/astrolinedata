HITRAN
======

HITRAN (https://hitran.org, database ``hitran``) is the reference database for
molecular absorption in planetary atmospheres near room temperature. astrolinedata uses
the current edition (HITRAN2024) and copies its line lists unchanged.

.. code-block:: bash

   astrolinedata list hitran CO                  # isotopologues of CO
   astrolinedata download CO                     # main isotopologue
   astrolinedata download H2O 2                  # local isotopologue id 2 (H2-18O)
   astrolinedata download CO 13C-16O --db hitran # iso slug, but from HITRAN
   astrolinedata download CO --all-isos          # all CO isotopologues

.. code-block:: python

   import astrolinedata as ald

   ald.download("CO")
   ald.download("H2O", 2)
   ald.download("CO", "13C-16O", database="hitran")

Isotopologues and ids
---------------------

The catalogue is HITRAN's isotopologue page (https://hitran.org/docs/iso-meta/,
cached for 30 days; a stale copy is used if the page cannot be read). It gives for every
isotopologue the molecule id M, the local isotopologue id I (1 = most abundant), the
global id, the HITRAN formula, the AFGL code, the natural abundance, the molar mass,
Q(296 K) and g\ :sub:`i`.

An isotopologue can be given as local id, AFGL code, HITRAN formula (``16O12C18O``) or
iso slug (``12C-16O``). A number up to 35 is read as the local id, so AFGL codes up to 35
are ambiguous: give the iso slug for these. Without ``--db``, an iso slug goes to ExoMol
if ExoMol has it (:doc:`quickstart`, section "Database and dataset"); ``--db hitran``
takes it from HITRAN. The only dataset is the edition, ``HITRAN2024``.

Line lists
----------

The line list comes from HITRAN's line-by-line API (``https://hitran.org/lbl/api``, no
API key needed): one request per isotopologue, by its global id, for the full wavenumber
range. The response is the native HITRAN 160-character records; astrolinedata checks each
record (160 characters, M/I prefix, byte count, up to 3 attempts) and stores them
unchanged in the cache (``<cache>/hitran/lines/<global id>.par``). The output ``.par``
file is a copy.

- **Intensities include the natural abundance** of the isotopologue, as in HITRAN
  (``abundance_scaled = true`` in the metadata).
- **Quanta fields** follow HITRAN's layout per molecule class; for diatomic and linear
  molecules the upper local field has no J′ (see :ref:`par-format`).
- **Selections** (``--numin``/``--numax``, ``--smin``): the full list is downloaded once
  (at most some 10 MB) and the records in the selection are copied unchanged
  (:doc:`lte`).
- HITRAN limits the number of API requests per day; ``--all-isos`` makes one request per
  isotopologue.

Partition functions
-------------------

Q(T) is TIPS_2025, the partition sums of HITRAN2024 (Gamache et al. 2025), consistent
with the HITRAN intensities and g′/g″:

- ``[hitran] q_source = "hapi"`` (default): computed with HAPI ``partitionSum``.
- ``q_source = "qfile"``: the HITRAN file ``https://hitran.org/data/Q/q<global id>.txt``
  (cached for 30 days), interpolated linearly onto the grid. It is also used if HAPI has
  no data for an isotopologue.

The temperature grid is ``[partition_function]`` (default 5–10 000 K in steps of 5 K),
cut at the TIPS range of the isotopologue (e.g. 5000 K for H\ :sub:`2`\ O, 9000 K for
CO). TIPS does not extrapolate, so the ``.pf`` file stops there; the metadata records
the native limits.

Updates and references
----------------------

``astrolinedata updates`` reports a new HITRAN edition and the entries of the "Database
Updates" panel of the HITRAN home page after your download that name one of your
molecules.

References (in the ``.json`` and from ``astrolinedata refs``): Gordon et al. 2026
(HITRAN2024), Gamache et al. 2025 (TIPS_2025) and Kochanov et al. 2016 (HAPI).
