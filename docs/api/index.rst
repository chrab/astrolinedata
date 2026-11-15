API reference
=============

The functions most users need are importable directly from the package::

    import astrolinedata as ald
    ald.download, ald.search, ald.resolve, ald.datasets, ald.list_species,
    ald.local_species, ald.check_updates, ald.export_references, ald.clear_cache,
    ald.backend, ald.write_fortran_module, ald.read_fits, ald.fits_to_par,
    ald.read_lamda, ald.write_lamda, ald.compare_lamda,
    ald.Config, ald.load_config, ald.Isotopologue

They are documented in the modules where they are defined:

.. toctree::
   :maxdepth: 2

   api
   config
   species
   formats
   backends
   utilities
