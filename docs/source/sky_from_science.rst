Sky from the Science Field
==========================

This page is part of :doc:`sky_subtraction`.

Unlike the methods in :doc:`sky_methods` (which use the dedicated SKY_EAST/SKY_WEST
sky telescopes), the scripts in this section take the sky from the science
IFU itself.  The sky then comes from the same direction, at the same time
and through the same telescope as the source, so it avoids the sky
telescopes' different pointing (and, e.g., one placed too close to the
Moon).  The price is that whatever source emission the chosen fibers
contain is subtracted too: in an extended nebula the result is the
emission in *excess* of the faintest part of the field, not the absolute
emission.

There are two approaches:

- ``SkySubSci.py`` and ``SummarizeSciSky.py`` rank fibers by sky-line-free
  continuum flux and average the faintest ones into one sky spectrum per
  exposure.  No scale factor is applied to emission lines, so this suits
  fields where a genuinely sky-dominated tail of faint fibers exists (e.g.
  diffuse or extended sources, not compact point sources filling the IFU).
  Both write WAVE/SCI/SKY/FLUX/DRP_ALL extensions compatible with
  ``SkySub_eval.py`` (FLUX = sky-subtracted, SKY = sky model), so they can
  be evaluated alongside the methods in :doc:`sky_methods` (see
  :doc:`sky_method_eval`).
- ``SkySubPatch.py`` built the sky from a compact *patch* of fibers with
  the least nebular emission and matched it to every fiber's wavelength
  offset, line-spread function and throughput.  It has been superseded
  (it is in ``deprecated/``; see :doc:`dev_sky_tools`).
  ``lsf_kernel.py``, below, provides the line-spread-function matching it
  used.


SkySubSci.py
------------

Estimate a sky spectrum for one or more LVM CFrame exposures directly from
the science fibers, without using the dedicated sky telescopes.

**Usage**::

    SkySubSci.py [-low PCT] [-high PCT] [-navg N] [-sigma S] [-maxiters K]
                [-mask FILE] [-stat median|mean] [-out ROOT]
                filename [filename ...]

**Arguments:**

filename
    One or more lvmCFrame FITS files.  One output row is written per file,
    in the order given.

**Options:**

-low PCT
    Percentile rank (0-100) of the faint/sky-like fiber (default 10).

-high PCT
    Percentile rank (0-100) of the bright/science-like fiber (default 90).

-navg N
    Number of fibers, ranked closest to ``-low``/``-high``, combined with a
    sigma-clipped (robust) mean (default 10; use 1 to reproduce the
    original single-fiber behaviour).

-sigma S
    Sigma-clipping threshold for the robust mean (default 3.0).

-maxiters K
    Sigma-clipping iteration limit (default 5).

-mask FILE
    palace_mask FITS file from ``palace_make_mask.py`` (WAVE/MASK
    extensions, MASK=1 means clean/sky-line-free).  If omitted,
    ``sky_mask.fits`` is searched for in the current directory, then in
    the ``lvm_ksl data/`` directory.

-stat STAT
    Statistic used to rank fibers by continuum flux: ``median`` (default)
    or ``mean``.

-out ROOT
    Output filename root.  Default:
    ``SkySubSci_<first_expnum>_<last_expnum>`` (or ``SkySubSci_<expnum>``
    for a single file).

**Description:**

For each exposure, science fibers are selected from SLITMAP (``scifib``,
imported from ``SummarizeCframe.py``).  Each fiber's continuum flux is
measured as the median (or mean) FLUX over sky-line-free pixels (from the
palace mask, resampled onto the file's own wavelength grid).  Fibers are
sorted by that continuum level; around each of the ``-low``/``-high``
percentile ranks, a window of the ``-navg`` fibers whose rank is closest to
that target is combined pixel-by-pixel with a sigma-clipped mean
(``astropy.stats.sigma_clipped_stats``).  The ``-low`` window is the sky
estimate; the ``-high`` window is a bright/science-like reference; their
difference is the sky-subtracted result.  Averaging several fibers per
percentile trades spatial locality in rank-space for lower per-pixel noise
(~1/√navg for clean pixels); sigma clipping keeps a fiber with a faint
source or a defect from dominating the average.

**Output:**

A FITS file with WAVE, SCI (robust mean of the high-percentile window,
reference only), SKY (robust mean of the low-percentile window, the sky
model), FLUX (SCI − SKY, sky-subtracted), and DRP_ALL (one row per
exposure: filename, expnum, exptime, obstime, mjd, fiber counts and IDs
used, RA/Dec, spectrograph IDs, and continuum flux for both windows)
extensions.

**See Also:** :doc:`api/SkySubSci/index`


SummarizeSciSky.py
------------------

Drpall-driven, remote-friendly version of ``SkySubSci.py``: runs the same
science-fiber sky estimate over a range of exposure numbers selected from a
drpall table (as ``SummarizeCframe.py`` does) instead of an explicit file
list, so it can be run unattended over many exposures (e.g. at Utah).

**Usage**::

    SummarizeSciSky.py [-emin 900] [-ver 1.3.2] [-drp_all FILE]
                       [-low 10] [-high 90] [-navg 10] [-sigma 3.0]
                       [-maxiters 5] [-mask FILE] [-stat median|mean]
                       [-out ROOT] exp_start exp_stop [delta]

**Arguments:**

exp_start
    Starting exposure number.

exp_stop
    Stopping exposure number.

delta
    Process every delta-th exposure in range (default 1).

**Options:**

-emin N
    Minimum exposure time to include (default 900).

-ver VER
    DRP version, used to locate ``drpall-VER.fits`` (default 1.3.2).

-drp_all FILE
    Explicit drpall table to read instead of ``drpall-VER.fits`` (FITS, or
    ascii if the name contains ``txt``/``.tab``).

-low PCT, -high PCT, -navg N, -sigma S, -maxiters K, -mask FILE, -stat STAT
    Same meaning as in ``SkySubSci.py``.

-out ROOT
    Output filename root.  Default:
    ``SummarizeSciSky_<ver>_<exp_start>_<exp_stop>_<delta>``.

**Description:**

Exposure selection and file-path resolution follow the same pattern as
``SummarizeCframe.py``'s ``read_drpall``/``select_exps``/``find_top``, but
are re-implemented locally here rather than imported from ``SumCframe.py``
(deprecated -- see ``deprecated/SumCframe.py``), so this script has no
dependency on the optional ``dask`` package that ``SumCframe.py`` requires
for an unrelated function.  The per-exposure algorithm is identical to
``SkySubSci.py``; the rank-window/robust-mean helpers themselves are no
longer duplicated per script -- both ``SkySubSci.py`` and
``SummarizeSciSky.py`` import the canonical ``_rank_window``/``_robust_mean``
from ``SummarizeCframe.py``, which also uses them for its own
``-by fiber`` selection mode (see :doc:`summarize`).  Rather than building
a fresh metadata table, the
calculated values (continuum flux, fiber IDs used, positions, spectrograph
IDs) are added as new columns directly onto the selected drpall rows, which
become the DRP_ALL extension of the output.

**Output:**

Same extension structure as ``SkySubSci.py`` (WAVE, SCI, SKY, FLUX,
DRP_ALL), with DRP_ALL being the selected drpall rows plus the added
columns.

**See Also:** :doc:`api/SummarizeSciSky/index`


lsf_kernel.py
-------------

Module (no command line) that fits and applies an empirical,
wavelength-dependent *relative* line-spread-function kernel between two
LVM spectra, so that the sharper one can be broadened to match the other
before sky lines are subtracted.  Written for ``SkySubPatch.py``.

It is adapted from Ivan Katkov's ``sky_decomp.lsf_surface_iterative`` in
the lvmsky repository (reference commit e30b730) but is an independent,
simplified re-implementation that needs only numpy and scipy.  Per arm,
the kernel has 11 taps whose weights vary with wavelength as B-splines
(constant in b); it is constrained to be non-negative, to sum to one (so
it conserves flux) and, by default, to be single-peaked, and is solved
as a quadratic program with ``scipy.optimize.minimize`` (SLSQP).
Because a kernel can only broaden, ``two_sided_match()`` fits both
directions and at each wavelength broadens whichever spectrum is sharper.

Primary routines: ``fit_kernel``, ``apply_kernel``, ``kernel_moments``,
``two_sided_match``.

The sky-line list ``SkySubPatch.py`` used to find sky-line pixels,
``data/lvm_sky_lines_all.dat``, is also vendored from lvmsky (file commit
677c304); its header records the provenance.

**See Also:** :doc:`api/lsf_kernel/index`


See Also
--------

- :doc:`summarize` - ``SummarizeCframe.py``, whose drpall selection
  logic ``SummarizeSciSky.py`` mirrors
- :doc:`data_quality` - ``QualSFrame.py``, used to compare the result
  with the DRP
- :doc:`sky_method_eval` - ``SkySub_eval.py``, which reads the
  ``SkySubSci.py``/``SummarizeSciSky.py`` output
- :doc:`api/SkySubSci/index` - API documentation
- :doc:`api/SummarizeSciSky/index` - API documentation
- :doc:`api/lsf_kernel/index` - API documentation
