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

``astrolinedata`` and ``ald`` complete sub-commands, options, database names and file
names when you press Tab (scripts made with shtab).

**bash: no setup.** The installation writes the scripts to
``<environment>/share/bash-completion/completions/``. bash-completion 2.9 or newer
(current Linux distributions) finds them there for every command on the ``PATH``. Open a
new terminal or activate the environment, then press Tab after ``ald``.

**zsh, tcsh and older bash-completion: one line.** zsh finds completion scripts only in
the directories of ``$fpath``, not next to the commands, so the installation cannot add
them. Load the script in your shell start file. ``--print-completion`` prints the script
for the name that you call:

.. code-block:: bash

   # ~/.zshrc (after compinit)
   eval "$(ald --print-completion zsh)"
   eval "$(astrolinedata --print-completion zsh)"

   # ~/.bashrc, only with bash-completion older than 2.9
   eval "$(ald --print-completion bash)"

Each ``eval`` line runs the command once when the shell starts (about 0.3 s). To avoid
this, write the script to a file once, e.g. ``ald --print-completion zsh > ~/.zfunc/_ald``
with ``~/.zfunc`` in ``fpath``; write it again after an update with new commands or
options.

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
