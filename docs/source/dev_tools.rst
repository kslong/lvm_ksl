Development Tools (py_dev)
==========================

The routines in ``py_dev/`` were written while developing the LVM data
reduction pipeline (lvmdrp): trying out and evaluating different ways of
subtracting the sky, and checking pieces of the pipeline under development
(twilight flats, the radial sky-line pattern, the speed of the master
twilight flats, flux calibration).  The measurement, model and correction
of the large-scale flat field of DRP 1.3.2 are user tools, in
:doc:`flat_field`.  They are kept, with their documentation, as
a record of that work and for further development, but they are not
maintained for general use.  Several were written for DRP 1.3.2 files and
read the SKY_EAST/SKY_WEST extensions of the lvmCFrame, which DRP 2.0 no
longer writes.  Routines that have been superseded are in
``deprecated/``.

To run them, add ``py_dev/`` to ``PATH`` and ``PYTHONPATH`` in the same
way as ``py_progs/`` (see :doc:`installation`); they need both.

Routines without a page here are described by their module docstrings:
``StageOneSpeed.py`` (timing of the master twilight flats of one
calibration epoch with two lvmdrp versions), ``SasTree.py`` (a private SAS
tree for reductions whose redux directory cannot be created),
``CompareFluxCal.py`` (the flux calibration of two reductions of the same
exposures), and ``EsoSkyFit.py`` and ``SkyObsESOCompare.py`` and their
companions (observed sky spectra compared with the ESO Sky Model and
PALACE).

.. toctree::
   :maxdepth: 1

   sky_methods
   sky_nebular_eval
   sky_models
   dev_sky_tools
   dev_data_quality
