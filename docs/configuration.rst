Configuration
=============

Settings are read in this order, later sources overriding earlier ones:

1. built-in defaults
2. the user config file ``~/.config/astrolinedata/config.toml``
3. ``astrolinedata.toml`` in the current working directory
4. the file named by the environment variable ``ASTROLINEDATA_CONFIG``
5. a file given with ``-c FILE`` (command line) or passed to
   :func:`~astrolinedata.config.load_config`
6. the environment variables ``ASTROLINEDATA_CACHE_DIR``, ``ASTROLINEDATA_OUTPUT_DIR``
   and ``HITRAN_API_KEY``

The CHIANTI database directory is ``[chianti] xuvtop`` or, if that is empty, the
environment variable ``XUVTOP`` (the one ChiantiPy uses). If neither is set, the database
installed by ``astrolinedata chianti install`` (``<cache_dir>/chianti/database/<version>``)
is used.

``astrolinedata config`` prints the effective configuration, ``astrolinedata config
--init`` writes a template file.

Configuration file
------------------

.. code-block:: toml

   [paths]
   cache_dir = "~/.cache/astrolinedata"   # raw downloads, one directory per database
   output_dir = "~/astrolinedata"         # converted files

   [partition_function]
   tmin = 5.0         # [K]
   tmax = 10000.0     # [K]
   tstep = 5.0        # [K]

   [hitran]
   q_source = "hapi"  # "hapi" (TIPS_2025 via HAPI) or "qfile" (hitran.org/data/Q/q<N>.txt)
   api_key = ""       # not needed for the current HITRAN line API

   [exomol]
   max_transitions = 1000000   # larger datasets need --allow-large; 0 = no limit
   pyexocross_cache = "parquet"  # PyExoCross cache mode: "parquet", "auto" or "none"

   [chianti]
   xuvtop = ""        # CHIANTI database directory; "" = XUVTOP, else "chianti install"
   e_max = 150000.0   # [K] highest level energy E/k to keep
   temperatures = [10.0, 20.0, 30.0, 50.0, 75.0, 100.0, 200.0, 300.0, 400.0, 500.0, 750.0,
                   1000.0, 1500.0, 2000.0, 3000.0, 4000.0, 5000.0, 7500.0, 10000.0,
                   15000.0, 20000.0, 25000.0, 30000.0]   # [K] rate-coefficient grid

   [network]
   delay = 0.5        # [s] pause between two datafile downloads from a server

   [output]
   format = "par"     # "par" (.par/.pf/.kv), "fits" (one .fits file), "both" or "fits-reduced"

   [logging]
   verbose = false

Some ExoMol datasets are huge (CH\ :sub:`3` AYYJ: 2 billion transitions, 18 GB to
download, about 330 GB as ``.par``). Before downloading, the number of transitions is
read from the dataset's ``.def.json``; above ``max_transitions`` the download stops with
the expected size. ``--allow-large`` (Python: ``allow_large=True``) downloads it anyway.

``pyexocross_cache`` is the ``cache`` option of PyExoCross. With ``"parquet"`` (default),
PyExoCross first writes the needed transitions with their states to a Parquet range
cache in the raw-data directory (``.pyexocross_cache``) and converts from there. This
needs disk space (about 180 MB for 27Al-16O ATP), but later conversions of the same
dataset are faster. ``"auto"`` (the PyExoCross default) reads small line lists in memory
and ``"none"`` uses no cache. In memory mode, PyExoCross 1.1.22 writes wrong lines for
some datasets (e.g. 27Al-16O ATP); astrolinedata then stops the conversion. See
:doc:`sources` (PyExoCross).

The ``[chianti]`` settings apply when CHIANTI data are converted (:ref:`chianti`):
levels above ``e_max`` are left out, and the rate coefficients are computed at
``temperatures`` (increasing). Changing them changes the content of the files, not their
names; the ``.json`` records the values used.

``[network] delay`` is a pause between two datafile downloads from the same server
(LAMDA and EMAA), so that many downloads in a row (``download --all``, ``--dataset
all``) do not stress the servers. A single download and files from the cache do not
wait; the catalogue pages are not paused. ``0`` switches the pause off.

The partition-function grid is cut to the temperature range of the source: for HITRAN
the range of TIPS for that isotopologue, for ExoMol the range of the dataset's ``.pf``
file (e.g. 1–2000 K for CH\ :sub:`3` AYYJ). Nothing is extrapolated.

From Python
-----------

Every high-level function takes an optional ``config`` argument; without it the
configuration is loaded as described above.

.. code-block:: python

   import dataclasses
   import astrolinedata as ald

   cfg = ald.load_config()
   cfg = dataclasses.replace(cfg, output_dir="/data/lines", output_format="both")  # validated
   ald.download("CO", config=cfg)

See :class:`~astrolinedata.config.Config` for all fields.
