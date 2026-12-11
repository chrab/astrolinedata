Development
===========

Environment
-----------

**With pixi** (recommended):

.. code-block:: bash

   pixi install        # the environment in .pixi/, from pixi.lock
   pixi task list      # the tasks: test, lint, docs, build

pixi installs Python 3.12, astrolinedata itself in editable mode, all extras (``exomol``,
``fits``, ``chianti``), the ``dev`` extra (pytest, ruff, Sphinx) and ``wget`` (for
PyExoCross; not on Windows). The configuration is in the ``[tool.pixi.*]`` tables of
``pyproject.toml``; ``pixi.lock`` holds the exact versions. Run a command in the
environment with ``pixi run`` (e.g. ``pixi run astrolinedata search CO``) or open a shell
in it with ``pixi shell``.

The environment ``fortran`` adds ``gfortran`` and CFITSIO for the Fortran reader tests
(Linux and macOS): ``pixi run -e fortran test``. In the default environment these tests
use a system ``gfortran`` if there is one, and are skipped otherwise.

To work with a local clone of pylamda instead of the released package:
``pixi run python -m pip install --no-deps -e ../pylamda`` (until the next
``pixi install``, which restores the locked version).

**With pip** (a virtual environment or an existing conda environment with Python 3.12):

.. code-block:: bash

   pip install -e ".[all,dev]"

The build backend is hatchling. The sdist holds only what pip needs to build and install
astrolinedata (``src/astrolinedata``, ``completions/bash``, ``README.md``, ``LICENSE``,
``pyproject.toml``).

Tests
-----

.. code-block:: bash

   pixi run test             # offline tests (or: pytest)
   pixi run test --network   # also tests against hitran.org, exomol.com, LAMDA, EMAA, CDMS
   pixi run lint             # ruff check src tests
   pixi run build            # sdist and wheel in dist/
   pixi run completions      # bash completion scripts in completions/bash (after CLI changes)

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

   pixi run docs              # = sphinx-build -W -b html docs docs/_build/html (-W: warnings are errors)
   # without pixi: pip install -r docs/requirements.txt, then the sphinx-build command
   open docs/_build/html/index.html

Read the Docs builds the same way (``.readthedocs.yaml``, warnings fail the build).

Releases
--------

``.github/workflows/publish.yml`` publishes a release. Set the version in
``pyproject.toml`` (``pixi workspace version minor``), move the ``Unreleased`` entries of
``CHANGELOG.md`` under the new version, commit, then push a tag with the same version:

.. code-block:: bash

   git tag -a v0.3.0 -m "astrolinedata 0.3.0"
   git push origin v0.3.0

The workflow builds the package and uploads it to TestPyPI. Check the release there, for
example in a new virtual environment (the dependencies come from PyPI):

.. code-block:: bash

   pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ astrolinedata==0.3.0

Then approve the job ``pypi`` in the workflow run ("Review deployments"). It uploads the
same files to PyPI. Both uploads use Trusted Publishing: TestPyPI and PyPI must each list
this repository, ``publish.yml`` and the environment (``testpypi`` or ``pypi``) as a
publisher, and the GitHub environment ``pypi`` needs required reviewers.

Continuous integration
----------------------

GitHub Actions (``.github/workflows/tests.yml``) runs ruff, the tests on Python 3.12 with
all extras, and the documentation build. A separate job runs
py-cov-action/python-coverage-comment-action: on ``main`` it stores the coverage badge
on the branch ``python-coverage-comment-action-data`` (used in the README); on pull
requests it posts the coverage as a comment. Read the Docs builds the documentation from
``.readthedocs.yaml`` with the versions pinned in ``docs/requirements.txt``.

Design notes
------------

The design decisions (common format, FITS layout, ExoMol quantum numbers, Fortran
readers, update checks) are collected in :doc:`design`. ``CLAUDE.md`` in the
repository root lists the development rules and the pitfalls found so far.
