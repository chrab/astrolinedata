Development
===========

Tests
-----

.. code-block:: bash

   pip install -e ".[dev]"   # pytest
   pytest                    # offline tests
   pytest --network          # also tests against hitran.org and exomol.com

The Fortran tests need ``gfortran``; the Fortran FITS reader test also needs CFITSIO
(found via ``ASTROLINEDATA_CFITSIO_LIBDIR`` or the ``lib`` directory of the Python
environment). Tests that cannot run are skipped.

Documentation
-------------

The documentation is built with Sphinx from ``docs/``; the API reference comes from
the docstrings, which follow the `NumPy docstring style
<https://numpydoc.readthedocs.io/en/latest/format.html>`_ (types are written in the
docstring, not taken from the type hints).

.. code-block:: bash

   pip install -e ".[dev]"    # or the exact versions: pip install -r docs/requirements.txt
   sphinx-build -W -b html docs docs/_build/html    # -W: warnings are errors
   open docs/_build/html/index.html

Read the Docs builds the same way (``.readthedocs.yaml``, warnings fail the build).

Design notes
------------

The design decisions (common format, FITS layout, ExoMol quantum numbers, Fortran
readers, update checks) are collected in :doc:`design`. ``CLAUDE.md`` in the
repository root lists the development rules and the pitfalls found so far.
