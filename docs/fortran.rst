Fortran readers
===============

Two Fortran 2008 modules read the converted data into the same derived type, so a code
can switch between the text and the FITS format by changing one call. No Python is
needed at runtime.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Module (file)
     - Reads
   * - ``astrolinedata_reader`` (``astrolinedata_reader.f90``)
     - ``.par``, ``.pf`` and ``.kv``; no dependencies
   * - ``astrolinedata_reader_fits`` (``astrolinedata_reader_fits.f90``)
     - ``.fits``; needs the first module and CFITSIO (``-lcfitsio``)

Copy them into a source tree with

.. code-block:: bash

   astrolinedata fortran path/to/src            # both modules
   astrolinedata fortran path/to/src --no-fits  # only the text-format reader

or from Python with :func:`~astrolinedata.fortran.write_fortran_module`. They are
tested with gfortran (``-std=f2008 -Wall -Werror``).

Example
-------

.. code-block:: fortran

   use astrolinedata_reader
   use astrolinedata_reader_fits          ! only for the FITS file
   type(ald_species) :: sp
   integer :: ierr
   character(len=256) :: msg
   real(ald_dp) :: q
   logical :: inrange

   call ald_read_species("out/exomol/SiO/28Si-16O__EBJT", sp, ierr, msg)    ! .par/.pf/.kv
   ! or: call ald_read_fits("out/exomol/SiO/28Si-16O__EBJT.fits", sp, ierr, msg)
   if (ierr /= 0) then
     print *, trim(msg)   ! F2008: a STOP code must be a constant
     error stop 1
   end if

   print *, sp%isotopologue, sp%mass, sp%lines%n
   q = ald_pf_interp(sp%pf, 1500.0_ald_dp, inrange)

Compile, e.g.:

.. code-block:: bash

   gfortran -c astrolinedata_reader.f90 astrolinedata_reader_fits.f90
   gfortran mycode.f90 astrolinedata_reader.o astrolinedata_reader_fits.o -lcfitsio

Derived types
-------------

``ald_species``: one isotopologue

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Component
     - Type
     - Content
   * - ``database``, ``dataset``, ``molecule``, ``isotopologue``
     - ``character(len=64)``
     - names; ``''`` = unknown
   * - ``mass``
     - ``real(ald_dp)``
     - molar mass [g/mol]; -1 = unknown
   * - ``abundance``
     - ``real(ald_dp)``
     - natural abundance; -1 = unknown
   * - ``g_i``
     - ``real(ald_dp)``
     - state-independent nuclear-spin degeneracy; -1 = unknown
   * - ``abundance_scaled``
     - ``logical``
     - ``.true.`` if S includes the natural abundance (HITRAN)
   * - ``wl_min``, ``wl_max``
     - ``real(ald_dp)``
     - wavelength range of the lines [µm] (``.kv``: ``wl_min``/``wl_max``, FITS:
       ``WLMIN``/``WLMAX``); -1 = unknown
   * - ``lines``
     - ``ald_linelist``
     - line list
   * - ``pf``
     - ``ald_partfunc``
     - partition function

``ald_linelist``: every field of the line list (the calling code decides what it
uses). All arrays have ``n`` elements, ``ierr``/``iref`` have ``(ald_ncodes, n)`` =
``(6, n)``.

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Component
     - Type
     - Content
   * - ``n``
     - ``integer``
     - number of lines
   * - ``mol_id``, ``iso_id``
     - ``integer``
     - HITRAN molecule and isotopologue id (``99``/``1`` for ExoMol; iso code ``0`` →
       10, ``A`` → 11, …, blank → 1)
   * - ``nu``
     - ``real(ald_dp)``
     - wavenumber [cm\ :sup:`-1`]
   * - ``S``
     - ``real(ald_dp)``
     - intensity at 296 K [cm\ :sup:`-1`/(molecule cm\ :sup:`-2`)]
   * - ``A``
     - ``real(ald_dp)``
     - Einstein A coefficient [s\ :sup:`-1`]
   * - ``elower``
     - ``real(ald_dp)``
     - lower-state energy E″ [cm\ :sup:`-1`]
   * - ``gup``, ``glow``
     - ``real(ald_dp)``
     - statistical weights g′, g″
   * - ``gamma_air``, ``gamma_self``, ``n_air``, ``delta_air``
     - ``real(ald_dp)``
     - broadening parameters; 0 if missing
   * - ``has_gamma_air``, ``has_gamma_self``, ``has_n_air``, ``has_delta_air``
     - ``logical``
     - ``.false.`` if the field is blank (a real 0 and a missing value are told apart)
   * - ``global_upper_quanta``, ``global_lower_quanta``, ``local_upper_quanta``,
       ``local_lower_quanta``
     - ``character(len=15)``
     - raw 15-character ``.par`` quanta fields (blanks kept)
   * - ``ierr``, ``iref``
     - ``integer``
     - uncertainty / reference codes for ν, S, γ\ :sub:`air`, γ\ :sub:`self`,
       n\ :sub:`air`, δ\ :sub:`air`; -1 = blank
   * - ``line_mixing_flag``
     - ``character(len=1)``
     - line-mixing flag

``ald_partfunc``: ``n``, ``T(n)`` [K] (increasing) and ``Q(n)``.

``ald_line``: one line, with the same component names as ``ald_linelist`` but scalars
(``ierr(6)``, ``iref(6)``), see :ref:`fortran-whole-lines`.

Routines
--------

All reading routines have the arguments ``(…, ierr, errmsg)``: ``ierr = 0`` on
success, otherwise ``errmsg`` (optional) holds the reason.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Routine
     - Purpose
   * - ``ald_read_species(basename, sp, ierr, errmsg)``
     - read ``basename.par``, ``basename.pf`` and, if present, ``basename.kv``
   * - ``ald_read_par(filename, lines, ierr, errmsg)``
     - read a ``.par`` file (``ierr``: 1 cannot open, 2 line not 160 characters,
       3 field cannot be read)
   * - ``ald_read_pf(filename, pf, ierr, errmsg)``
     - read a ``.pf`` file (1 cannot open, 2 bad count line, 3 fewer lines than
       announced)
   * - ``ald_read_kv(filename, sp, ierr, errmsg)``
     - read the ``.kv`` metadata into the ``sp`` header fields
   * - ``ald_read_fits(filename, sp, ierr, errmsg)``
     - read a ``.fits`` file: header keywords, ``LINES`` (quanta decoded through
       ``QN_GLOBAL``/``QN_LOCAL``), ``PARTFUNC`` (1 cannot open, 2 CFITSIO error,
       3 quanta code outside its table, 4 reduced file)
   * - ``ald_read_fits_red(filename, sp, ierr, errmsg)``
     - read the reduced line data of a ``.red.fits`` file (or the reduced columns of a
       full ``.fits`` file) into an ``ald_red_species`` (see :ref:`fortran-reduced`)
   * - ``ald_pf_interp(pf, T, inrange)``
     - Q(T) by linear interpolation; outside the grid the end value, and ``inrange``
       (optional) is ``.false.``; no extrapolation
   * - ``ald_allocate_lines(lines, n)``
     - allocate all arrays of a line list (for codes that fill one themselves)
   * - ``ald_get_line(lines, i)``
     - line ``i`` as one ``ald_line`` (see below)
   * - ``ald_select_lines(lines, idx)``, ``ald_select_lines(lines, mask)``
     - new ``ald_linelist`` with the selected lines (see below)
   * - ``ald_sort_index(values)``
     - permutation that sorts ``values`` in increasing order (stable)

For the same data, the text and the FITS reader give identical contents of
``ald_species``.

.. _fortran-reduced:

Reduced FITS files
------------------

``<name>.red.fits`` (output format ``fits-reduced``) has only the line data ProDiMo
uses. ``ald_read_fits_red`` reads it into ``ald_red_species``: the header fields of
``ald_species`` plus ``mol_id`` and ``iso_id``, the partition function ``pf``, and
``lines`` of type ``ald_red_linelist``:

.. code-block:: fortran

   type(ald_red_species) :: red
   call ald_read_fits_red("out/hitran/CO/12C-16O__HITRAN2024.red.fits", red, ierr, msg)
   do i = 1, red%lines%n
     ! red%lines%nu(i), %A(i), %elower(i), %gup(i), %glow(i)
     print *, ald_red_global_upper(red%lines, i), ald_red_local_upper(red%lines, i)
   end do
   q = ald_pf_interp(red%pf, 1500.0_ald_dp)

The quanta are stored as codes (``global_upper``, ``global_lower``, ``local_upper``,
``local_lower``: rows of the lookup tables ``qn_global`` and ``qn_local``), which needs
much less memory than four 15-character strings per line. ``ald_red_global_upper``,
``ald_red_global_lower``, ``ald_red_local_upper`` and ``ald_red_local_lower`` return the
strings of line ``i`` (V′, V″, Q′, Q″). ``ald_read_fits_red`` also reads a full ``.fits``
file (only these columns); ``ald_read_fits`` refuses a reduced file (``ierr = 4``).

.. _fortran-whole-lines:

Working with whole lines
------------------------

``ald_linelist`` stores one array per field. This is the fast layout for loops over
all lines: a loop that uses ν, A, E″ and g′ reads only those four arrays, and the
compiler can vectorize it. One element per line (an array of a line type, 216 bytes per
line) needs the same memory, but such loops become 1.5 to 7 times slower, because every
field of every line passes through the cache. The helpers below give the convenience of
whole lines on top of the array layout; they keep all fields of a line together, so the
arrays cannot get out of step.

.. code-block:: fortran

   type(ald_line) :: line
   type(ald_line), allocatable :: all_lines(:)
   type(ald_linelist) :: sel

   line = ald_get_line(sp%lines, i)                ! one line: line%nu, line%A, ...

   ! filter: lines in a wavenumber window, original order kept
   sel = ald_select_lines(sp%lines, sp%lines%nu > 2000.0_ald_dp .and. &
                                    sp%lines%nu < 2300.0_ald_dp)

   ! sort by wavenumber (or by any other array, e.g. a computed line strength)
   sel = ald_select_lines(sp%lines, ald_sort_index(sp%lines%nu))

   ! pick lines by index (any order, repeats allowed)
   sel = ald_select_lines(sp%lines, [5, 1, 3])

   ! everything as an array of lines, if a code really wants that layout
   all_lines = ald_get_line(sp%lines, [(i, i = 1, sp%lines%n)])

``ald_get_line`` is elemental. Indices must lie in ``1 … lines%n`` (as for any array
index; compile with bounds checking to catch mistakes). ``ald_sort_index`` is a stable
merge sort (equal values keep their order); sorting 300 000 lines and selecting from
them takes about 0.1 s.

