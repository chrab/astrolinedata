astrolinedata
=============

**Download, cache and convert molecular line data for astrophysical codes.**

``astrolinedata`` fetches line lists and partition functions from `HITRAN
<https://hitran.org>`_ and `ExoMol <https://www.exomol.com>`_ and writes them in one
common format:

- line lists: HITRAN 160-character ``.par`` files
- partition functions: ``.pf`` text files (first line = number of data lines, then
  ``T [K]  Q(T)``)
- metadata: ``.json`` (provenance, conversion settings, references) and ``.kv``
  (``key = value``, easy to read from Fortran)

or, as an option, everything of one isotopologue in **one FITS file**.

The data is meant for codes that do their own calculations from ν, A, g′, g″, E″ and
Q(T), e.g. `ProDiMo <https://prodimo.iwf.oeaw.ac.at>`_. Fortran reader modules for both
formats are included.

It also fetches NLTE data (energy levels, Einstein A, collision rates) from `LAMDA
<https://home.strw.leidenuniv.nl/~moldata/>`_ and `EMAA <https://emaa.osug.fr>`_, and
converts atoms and ions from a local `CHIANTI <https://www.chiantidatabase.org>`_
database and the levels and lines of `CDMS <https://cdms.astro.uni-koeln.de>`_ entries
(without collision data), all in the LAMDA/RADEX format with references and metadata
(:doc:`nlte`). The collision sets of `BASECOL <https://basecol.vamdc.eu>`_ can be
downloaded and combined with a CDMS file by hand (``combine``).

.. code-block:: python

   import astrolinedata as ald

   ald.download("CO")                          # HITRAN, main isotopologue
   ald.download("SiO", "28Si-16O")             # ExoMol, recommended dataset
   ald.download("CO", output_format="fits")    # one FITS file per isotopologue

.. code-block:: bash

   astrolinedata search SiO
   astrolinedata download SiO 28Si-16O --format fits

.. toctree::
   :maxdepth: 2
   :caption: User guide

   installation
   quickstart
   cli
   configuration
   output
   nlte
   fortran

.. toctree::
   :maxdepth: 2
   :caption: Reference

   api/index
   design
   design_nlte
   design_basecol
   design_extend
   sources

.. toctree::
   :maxdepth: 1
   :caption: Development

   development
