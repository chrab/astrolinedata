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

**bash with bash-completion 2.12 or newer: no setup.** The installation writes the
scripts to ``<environment>/share/bash-completion/completions/``. bash-completion 2.12 or
newer finds them there for each command on the ``PATH``. Some distributions still have an
older version, e.g. Ubuntu 24.04 and Debian 12 (2.11). Show your version:

.. code-block:: bash

   echo ${BASH_COMPLETION_VERSINFO[@]}    # e.g. "2 16 0"; no output: bash-completion not loaded

The ``ald`` command must be on the ``PATH`` when you press Tab:

- Activate the environment first, e.g. ``pixi shell`` or ``eval "$(pixi shell-hook)"``
  (pixi), ``conda activate <name>`` or ``source .venv/bin/activate``. An IDE terminal
  (e.g. VS Code) activates it only if you select the environment's Python interpreter.
- ``pixi run ald <Tab>`` does not complete: bash completes ``pixi``, not ``ald``.
- If you pressed Tab after ``ald`` before you activated the environment, bash-completion
  found no script and does not look again in this shell. Open a new terminal, or type
  ``complete -r ald`` (or ``complete -r astrolinedata``).

**zsh, tcsh and bash-completion older than 2.12: one line.** zsh finds completion
scripts only in the directories of ``$fpath``, not next to the commands, so the
installation cannot add them. ``--print-completion`` prints the script for the name that
you call. Write the scripts to files once:

.. code-block:: bash

   # bash, bash-completion older than 2.12 (loaded on the first Tab)
   d=~/.local/share/bash-completion/completions && mkdir -p $d
   ald --print-completion bash > $d/ald
   astrolinedata --print-completion bash > $d/astrolinedata

   # zsh, with ~/.zfunc in fpath (fpath+=(~/.zfunc) in ~/.zshrc before compinit)
   mkdir -p ~/.zfunc
   ald --print-completion zsh > ~/.zfunc/_ald
   astrolinedata --print-completion zsh > ~/.zfunc/_astrolinedata

   # tcsh, then "source" each file in ~/.tcshrc
   mkdir -p ~/.local/share/tcsh_completion
   ald --print-completion tcsh > ~/.local/share/tcsh_completion/ald
   astrolinedata --print-completion tcsh > ~/.local/share/tcsh_completion/astrolinedata

Write the files again after an update with new commands or options. For zsh, an ``eval``
line in ``~/.zshrc`` (after ``compinit``) is always up to date, but runs the command at
each shell start (about 0.3 s) and needs the command on the ``PATH`` at that time:

.. code-block:: bash

   eval "$(ald --print-completion zsh)"
   eval "$(astrolinedata --print-completion zsh)"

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
