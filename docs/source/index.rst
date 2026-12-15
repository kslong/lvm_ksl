.. lvm_ksldocumentation master file, created by
   sphinx-quickstart on Mon Dec  1 14:05:15 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

#####################
lvm_ksl documentation
#####################

Knox Long has created a series of routines for use with lvm data. The 
routines are intended both for science analysis and for use in developing
better softwared (associated largely with sky subtraction) for reducint
the data.

This documentation is primarly for his own use, but others will hopefull find 
the package and the documeantion useful as well.  Note that some of the routines
are well developed in the sense that Knox has used them multiple times and some
are experimwenatls.  Those that have detailed documantion are the most reliable.

Routines written while developing the LVM data reduction pipeline are in
``py_dev/`` and are described separately, in :doc:`dev_tools`.



.. toctree::
   :maxdepth: 2
   :caption: Contents:

   installation
   find_obs
   data_retrieval
   summarize
   data_quality
   flat_field
   sky_subtraction
   spectral_fitting
   visualization
   plotting_outputs
   rss_combining
   snapshots
   region_files
   region_spectra
   mc_snr_analysis
   dev_tools

