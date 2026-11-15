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

   [output]
   format = "par"     # "par" (.par/.pf/.kv), "fits" (one .fits file) or "both"

   [logging]
   verbose = false

Some ExoMol datasets are huge (CH\ :sub:`3` AYYJ: 2 billion transitions, 18 GB to
download, about 330 GB as ``.par``). Before downloading, the number of transitions is
read from the dataset's ``.def.json``; above ``max_transitions`` the download stops with
the expected size. ``--allow-large`` (Python: ``allow_large=True``) downloads it anyway.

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
