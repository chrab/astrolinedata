LTE data (line lists)
=====================

Line lists and partition functions are for codes that compute level populations in LTE
and their own spectra from ν, A, g′, g″, E″ and Q(T). ``astrolinedata`` downloads them
from two databases:

* **HITRAN** (https://hitran.org, database ``hitran``): the native HITRAN line lists and
  TIPS partition functions (:doc:`hitran`).
* **ExoMol** (https://www.exomol.com, database ``exomol``): line lists for hot
  atmospheres, converted to the HITRAN format with PyExoCross (:doc:`exomol`).

**Output format.** The line list of one isotopologue is written in the HITRAN
160-character ``.par`` format (`Rothman et al. 2005
<https://doi.org/10.1016/j.jqsrt.2004.10.008>`_), the partition function Q(T) as a
``.pf`` text file, both from the same source, plus the metadata files ``.json`` and
``.kv``. As an alternative, everything of one isotopologue goes into one FITS file
(full or reduced). Details: `Output files`_ below.

.. toctree::
   :maxdepth: 1

   HITRAN <hitran>
   ExoMol <exomol>

Conventions
-----------

``.par`` and ``.pf`` of one isotopologue always come from the same source, so the
statistical weights and Q(T) use the same nuclear-spin convention.

.. list-table::
   :header-rows: 1
   :widths: 18 41 41

   * -
     - HITRAN
     - ExoMol
   * - line list
     - native HITRAN records, unchanged
     - converted by PyExoCross, unchanged
   * - intensity S
     - includes the natural abundance
     - per molecule of the isotopologue
   * - M/I ids
     - HITRAN ids
     - dummy ``99`` / ``1``
   * - quanta fields
     - HITRAN layout per molecule class
     - states-file labels, e.g. ``X2SIGMA+  8`` / ``20.5  0.5-f`` (layout in the
       ``.json``, ``line_list.quanta``)
   * - Q(T)
     - HAPI TIPS_2025 (or q file), grid cut at the TIPS T\ :sub:`max`
     - PyExoCross, 5–10000 K

The metadata records which intensity convention applies (``abundance_scaled``).
Missing broadening values are blank fields in the ``.par`` file and NaN in the FITS
file and in :func:`~astrolinedata.formats.par.read_par`.

Wavenumber ranges and intensity cutoff
--------------------------------------

With ``--numin``/``--numax`` (Python: ``numin=``, ``numax=``) only the lines in that
wavenumber range [cm\ :sup:`-1`] are converted:

- ExoMol datasets split into wavenumber segments (``…__00000-01000.trans.bz2``) are
  downloaded only for the segments that overlap the range; PyExoCross cuts the lines.
- HITRAN downloads the whole (small) line list into the cache and selects the range.
- The files get the range in their name, e.g. ``12C-1H3__AYYJ__0-2000.par`` (an open
  upper limit is written ``inf``), so a selection never replaces the full line list.
  The ``.json`` records it as ``nu_range`` (null for the full line list); the actual
  wavelength range of the lines in the file is always given as ``wl_min``/``wl_max``
  [µm] (also in the ``.kv`` file and as ``WLMIN``/``WLMAX`` in the FITS header).

With ``--smin`` (``smin=``) only lines with an intensity S >= ``smin``
[cm\ :sup:`-1`/(molecule cm\ :sup:`-2`)] at 296 K are converted. S is compared as the
line list gives it: HITRAN intensities include the natural abundance, ExoMol
intensities do not.

- ExoMol: PyExoCross computes S at 296 K and drops the weaker lines while converting.
  The output is small, but the download and the reading of the states and transition
  files need about the same time and memory as without a cutoff (CH\ :sub:`3` AYYJ
  0–200 cm\ :sup:`-1`: 16 min, 9 GB peak, 1420 instead of 5.4 million lines).
- HITRAN: the lines are selected from the cached full list.
- The files get ``__Smin<smin>`` in their name, e.g.
  ``12C-1H3__AYYJ__0-200__Smin1e-28.par``; the ``.json`` records ``smin``.

A cutoff at 296 K drops lines that are weak at room temperature but strong in hot gas
(lines from highly excited states). For CH\ :sub:`3` AYYJ in 0–200 cm\ :sup:`-1`,
1420 lines have S(296 K) >= 9.9e-29 (HITRAN's CH\ :sub:`3` cutoff of 1e-28 times the
abundance; HITRAN has 1140 lines there), but at 1500 K about 100 000 lines carry 99 % of the intensity.
Choose the cutoff with the temperatures of your model in mind.

Output files
------------

Directory layout
~~~~~~~~~~~~~~~~

.. code-block:: text

   <output_dir>/<database>/<molecule>/<isotopologue>__<dataset>.par
                                                            .pf
                                                            .kv
                                                            .json
                                                            .fits       (format "fits" or "both")
                                                            .red.fits   (format "fits-reduced")
                                                            .def.json   (ExoMol only, original)

One isotopologue per file. A wavenumber selection (``--numin``/``--numax``) adds the
range to the name: ``<isotopologue>__<dataset>__<numin>-<numax>.par`` (``inf`` for an open
upper limit); an intensity cutoff (``--smin``) adds ``__Smin<smin>``, e.g.
``12C-1H3__AYYJ__0-200__Smin9.884e-29.par``. Which files are written depends on the output format
(``--format`` / ``output_format`` / ``[output] format``):

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Format
     - Files
   * - ``par`` (default)
     - ``.par``, ``.pf``, ``.kv``, ``.json``
   * - ``fits``
     - ``.fits``, ``.json``
   * - ``both``
     - ``.par``, ``.pf``, ``.kv``, ``.fits``, ``.json``
   * - ``fits-reduced``
     - ``.red.fits`` (only the line data ProDiMo needs, see below), ``.json``

Files of another format from an earlier download are not removed: they are written
again from the same data, and the output format becomes the combination (``both``, or
e.g. ``par+fits-reduced``). So ``--format fits``
after a ``.par`` download adds the ``.fits`` file and keeps the ``.par``, ``.pf`` and
``.kv`` files (and ``--format par`` after a FITS download keeps the ``.fits``). The
directory always matches the ``files`` list in the ``.json``. To keep only the FITS file,
use ``astrolinedata to-fits --remove-par``.

.. _par-format:

``.par``: line list
~~~~~~~~~~~~~~~~~~~

The HITRAN 160-character format (one line per transition, sorted as delivered by the
source):

.. list-table::
   :header-rows: 1
   :widths: 10 22 10 58

   * - Columns
     - Field
     - Format
     - Content
   * - 1–2
     - ``molec_id``
     - I2
     - HITRAN molecule id M
   * - 3
     - ``local_iso_id``
     - A1
     - isotopologue id I: 1–9, 0 = 10, A = 11, B = 12, …
   * - 4–15
     - ``nu``
     - F12.6
     - wavenumber ν [cm\ :sup:`-1`]
   * - 16–25
     - ``sw``
     - E10.3
     - intensity S at 296 K [cm\ :sup:`-1`/(molecule cm\ :sup:`-2`)]
   * - 26–35
     - ``a``
     - E10.3
     - Einstein A coefficient [s\ :sup:`-1`]
   * - 36–40
     - ``gamma_air``
     - F5.4
     - air-broadened half width [cm\ :sup:`-1` atm\ :sup:`-1`]
   * - 41–45
     - ``gamma_self``
     - F5.3
     - self-broadened half width [cm\ :sup:`-1` atm\ :sup:`-1`]
   * - 46–55
     - ``elower``
     - F10.4
     - lower-state energy E″ [cm\ :sup:`-1`]
   * - 56–59
     - ``n_air``
     - F4.2
     - temperature exponent of ``gamma_air``
   * - 60–67
     - ``delta_air``
     - F8.6
     - air pressure shift [cm\ :sup:`-1` atm\ :sup:`-1`]
   * - 68–82
     - ``global_upper_quanta``
     - A15
     - upper-state global (vibronic) quanta V′
   * - 83–97
     - ``global_lower_quanta``
     - A15
     - lower-state global quanta V″
   * - 98–112
     - ``local_upper_quanta``
     - A15
     - upper-state local (rotational) quanta Q′
   * - 113–127
     - ``local_lower_quanta``
     - A15
     - lower-state local quanta Q″
   * - 128–133
     - ``ierr``
     - 6I1
     - uncertainty codes for ν, S, γ\ :sub:`air`, γ\ :sub:`self`, n\ :sub:`air`,
       δ\ :sub:`air`
   * - 134–145
     - ``iref``
     - 6I2
     - reference codes for the same six parameters
   * - 146
     - ``line_mixing_flag``
     - A1
     - line-mixing flag
   * - 147–153
     - ``gp``
     - F7.1
     - upper-state statistical weight g′
   * - 154–160
     - ``gpp``
     - F7.1
     - lower-state statistical weight g″

Notes on the fields (details and sources in :doc:`sources`):

- The quanta fields follow HITRAN's layouts per molecule class for HITRAN data. For
  diatomic and linear molecules the upper local field holds **no J′**: it follows from
  the branch (O/P/Q/R/S) and J″ in the lower local field. ExoMol data has the quanta
  chosen by the conversion (recorded in the ``.json``, ``line_list.quanta``).
- ``ierr`` of ExoMol data is PyExoCross's mapping of the state uncertainty (position
  codes up to 9), not HITRAN's uncertainty codes.
- S is per molecule at 296 K; HITRAN includes the natural abundance, ExoMol does not
  (``abundance_scaled`` in the metadata).

``.pf``: partition function
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first line holds the number of data lines, then one ``T [K]  Q(T)`` pair per line,
with increasing T, for example:

.. code-block:: text

   1800
        5.0         10.4200
       10.0         20.1200
       15.0         29.8400
   ...
     9000.0     110450.4700

(here ²⁹Si¹⁶O from ExoMol EBJT; the number format is that of the source).

``.kv`` and ``.json``: metadata
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``.json`` file holds the full metadata: database, dataset and version, download
date and source URLs, species identifiers, mass, abundance, g\ :sub:`i`, the
intensity convention, the number of lines and their wavelength range (``n_lines``,
``wl_min``, ``wl_max`` [µm]), the requested selection (``nu_range``,
``smin``; null = none), partition-function source and grid, conversion settings, tool
versions, output format and file list, and the references to cite.

The ``.kv`` file repeats the values a Fortran code needs as ``key = value`` lines
(``-1`` = unknown): ``database``, ``dataset``, ``molecule``, ``isotopologue``,
``mass``, ``abundance``, ``g_i``, ``abundance_scaled``, ``n_lines``, ``wl_min``,
``wl_max`` [µm], ``pf_tmin``, ``pf_tmax``.

``.fits``: one file per isotopologue
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

One uncompressed FITS file with the same layout for all databases (full specification
in the section *FITS format* of :doc:`design`):

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - HDU
     - Content
   * - ``PRIMARY``
     - keywords only: ``DATABASE``, ``DATASET``, ``DBVERS``, ``MOLECULE``,
       ``ISOTOPOL``, ``FORMULA`` (HITRAN style), ``MASS``, ``ABUNDANC``, ``G_I``,
       ``ABUNSCAL``, ``MOLEC_ID``, ``ISO_ID``, ``NLINES``, ``TREF``,
       ``NUMIN``/``NUMAX``, ``WLMIN``/``WLMAX``, … (no value = unknown)
   * - ``LINES``
     - one row per line: all ``.par`` fields except M/I (constant, in the header);
       broadening NaN = blank; quanta as integer codes into ``QN_GLOBAL`` /
       ``QN_LOCAL``; ``ierr``/``iref`` as 6-element integer vectors (255 = blank)
   * - ``QN_GLOBAL``, ``QN_LOCAL``
     - the distinct quanta strings (code *i* = row *i*)
   * - ``PARTFUNC``
     - columns ``T`` [K] and ``Q``
   * - ``METADATA``
     - the full ``.json`` metadata

The values are exactly those of the ``.par`` file:
:func:`~astrolinedata.formats.fits.read_fits` translates the codes back and returns
the same arrays as :func:`~astrolinedata.formats.par.read_par`, and
:func:`~astrolinedata.formats.fits.fits_to_par` writes a ``.par`` file again. The
FITS file is about half the size of the ``.par`` file.

Reduced FITS file
~~~~~~~~~~~~~~~~~

``<name>.red.fits`` (format ``fits-reduced``, or ``astrolinedata to-fits --reduced``) has
the same HDUs as the full FITS file, but ``LINES`` has only the columns that ProDiMo uses:
``nu``, ``a``, ``elower``, the four quanta codes, ``gp`` and ``gpp``. A line takes 48
instead of 85 bytes (OH, HITRAN2024: 2.8 instead of 4.8 MB). The PRIMARY keyword
``ALDLAYOU`` is ``'reduced'`` (``'full'`` in the full file). The values are those of the
full file; a reduced file cannot be converted back to ``.par``. In Fortran it is read with
``ald_read_fits_red`` (:doc:`fortran`); in Python :func:`~astrolinedata.formats.fits.read_fits`
returns only the reduced columns.

Line lists that were downloaded as ``.par`` files are converted afterwards with
``astrolinedata to-fits <file.par>`` (Python: :func:`~astrolinedata.api.to_fits`); nothing
is downloaded. The ``.fits`` is written next to the ``.par`` and the ``.json`` is updated;
``--remove-par`` also deletes the ``.par``, ``.pf`` and ``.kv`` files, but only after a
check that the FITS file holds exactly their data.

The check is also available on its own: ``astrolinedata check-fits <file.fits>``
(:func:`~astrolinedata.api.check_fits`) writes the line list of the FITS file as a
``.par`` file and compares it with the original, byte for byte and then value by value,
and Q(T) with the ``.pf`` file. The result is "identical" (HITRAN files: byte for byte),
"same values" (only the text formatting differs, e.g. ``0.070`` written by PyExoCross
and ``.0700`` in the HITRAN layout) or "DIFFERENT" (with the fields that differ; exit
status 1). ``to-fits --check`` runs it after the conversion.

``astrolinedata from-fits <file.fits>`` (:func:`~astrolinedata.api.from_fits`) is the
reverse of ``to-fits``: it writes the ``.par``, ``.pf``, ``.kv`` and ``.json`` files
again, next to the FITS file or into ``--outdir``.

References
~~~~~~~~~~

Every ``.json`` file lists what to cite (HITRAN2024, TIPS_2025, HAPI; ExoMol 2024, the
line-list DOI, PyExoCross). ``astrolinedata refs FILE`` /
:func:`~astrolinedata.api.export_references` collects them into one BibTeX file. This
includes the files made by ``combine``; ``--db combined`` selects only these files.
