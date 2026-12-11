Installation
============

Python 3.12 is required (PyExoCross, used for ExoMol, supports only 3.12).

astrolinedata is not on PyPI yet; install it from the Git repository:

.. code-block:: bash

   git clone https://github.com/chrab/astrolinedata.git
   cd astrolinedata
   pip install -e .                  # HITRAN only
   pip install -e ".[exomol]"        # + ExoMol (PyExoCross)
   pip install -e ".[fits]"          # + FITS output (astropy)
   pip install -e ".[chianti]"       # + CHIANTI conversion (ChiantiPy)
   pip install -e ".[all]"           # everything: exomol, fits and chianti
   pip install -e ".[dev]"           # + pytest and Sphinx (tests, documentation)

For development, pixi creates an environment with everything (see :doc:`development`):

.. code-block:: bash

   pixi install

Shell completion
----------------

``astrolinedata`` and ``ald`` can complete sub-commands, options, database names and
file names when you press Tab. ``--print-completion`` prints the completion script
for bash, zsh or tcsh (made with shtab). The script is for the name that you call,
so make one for each name that you use. For bash:

.. code-block:: bash

   mkdir -p ~/.local/share/bash-completion/completions
   ald --print-completion bash > ~/.local/share/bash-completion/completions/ald
   astrolinedata --print-completion bash > ~/.local/share/bash-completion/completions/astrolinedata

Open a new terminal to use it. For zsh, write the script to a directory in your
``fpath`` with the name ``_ald`` (``ald --print-completion zsh > ~/.zfunc/_ald``).
The script is static: after an update with new commands or options, write it again.

Optional requirements
---------------------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Needed for
     - Requirement
   * - ExoMol
     - ``pyexocross`` (extra ``exomol``) and the ``wget`` program on the ``PATH``
   * - FITS output, :func:`~astrolinedata.formats.fits.read_fits`
     - ``astropy`` (extra ``fits``)
   * - Fortran FITS reader
     - CFITSIO with the Fortran wrappers (link with ``-lcfitsio``), e.g. the
       conda-forge ``cfitsio`` package
   * - CHIANTI
     - ``ChiantiPy`` (extra ``chianti``) for the conversion, and a local CHIANTI database
       (directory in ``[chianti] xuvtop`` or the environment variable ``XUVTOP``)
   * - Tests
     - ``pytest`` (extra ``dev``)
   * - Building the documentation
     - Sphinx and its extensions (extra ``dev``)
   * - Fortran tests
     - ``gfortran`` on the ``PATH``

HITRAN needs no account: the line lists come from the public hitran.org line API and
the partition functions from HAPI (``hitran-api``, installed automatically).
