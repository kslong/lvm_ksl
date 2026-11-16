Data Quality
============

The lvm_ksl package includes tools for assessing the quality of reduced
LVM data.  They fall into a few distinct categories, grouped below by
what they actually check rather than listed alphabetically:

- **Wavelength calibration** — how much the wavelength solution drifts
  from fiber to fiber within an exposure (``fourier_offset.py``,
  ``fourier_offset_check.py``).
- **Calibration masters** — how two sets of long-term master
  calibrations differ, between DRP versions or between epochs, and how
  much of that the science reduction removes (``CompareCalib.py``); and
  how far the instrument drifts from the masters over the nights they
  serve, from the corrections recorded in science frame headers
  (``CalibDrift.py``); and which epochs are outliers, steps or bad in
  themselves, from a census of the masters of all epochs
  (``CalibEpochs.py``).
- **Reduction bookkeeping** — whether a batch of downloaded or locally
  reduced files is complete, current, and free of DRP errors
  (``CheckData.py``, ``CheckReduced.py``).
- **Raw header corrections** — which raw exposures have had a header
  keyword flagged or corrected after the fact (e.g. a ``QAQUAL``/
  ``QAFLAG`` bad-data flag), independent of any local reduction
  (``GetHdrfix.py``).
- **Sky subtraction** — how well the subtracted sky matches what was
  actually there, both spectroscopically and fiber-by-fiber
  (``eval_sky.py``, ``plot_sky_gaussfit.py``).
- **Instrument flatness** — how uniform the raw sky-line flux is from
  fiber to fiber and spectrograph to spectrograph before sky subtraction,
  and whether that pattern repeats between exposures (``sky_gaussfit.py``
  on CFrames, ``SkyLineFlatness.py``; see Instrument Flatness below),
  and a correction for the flat-field gradient that DRP 1.3.2 left out
  (``FixFlatGradient.py``).  The per-exposure measurement, model and
  correction of the large-scale flat field have their own page,
  :doc:`flat_field`.
- **Flux calibration** — how well calibrated standard-star spectra
  (STD/MOD methods) and Gaia-matched field stars (SCI method) agree
  with their Gaia reference spectra, and how well the three
  flux-calibration methods agree with each other (``eval_standard.py``).
- **Sky telescope pointing** — whether a sky exposure's recorded
  position actually agrees with the sky field name it was labelled with
  (``SummarizeSkyHdr.py``, ``check_sky_positions.py``).
- **Combined quality report** — a single-exposure HTML report combining
  header overview, sky subtraction, and flux calibration checks, for
  the sky-subtracted lvmSFrame (``QualSFrame.py``) or, before sky
  subtraction, the lvmCFrame (``QualCFrame.py``).


Wavelength Calibration
-----------------------

Checks whether the wavelength solution is stable across fibers within a
single exposure, using a synthetic-line injection test to validate the
measurement itself.

fourier_offset.py — Wavelength Offset Analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Measures per-fiber wavelength offsets in a CFrame or SFrame file by
cross-correlating each fiber spectrum against a median reference template
within a user-specified wavelength window.  The offsets quantify how much
the wavelength solution drifts from fiber to fiber, which is a useful
diagnostic for wavelength calibration quality.

**Command line usage**::

    fourier_offset.py [-h] [-wmin 3900] [-wmax 4000] filename [filename ...]

**Options:**

-h
    Print help and exit.

-wmin WAVE
    Short-wavelength edge of the cross-correlation window in Angstroms
    (default: 3900).

-wmax WAVE
    Long-wavelength edge of the cross-correlation window in Angstroms
    (default: 4000).

**Arguments:**

filename
    One or more lvmCFrame or lvmSFrame FITS files to analyse.

**Method:**

Each fiber spectrum is cross-correlated with the median of all 1754
science fibers in the wavelength window using FFTs.  Sub-pixel precision
is obtained by parabolic interpolation of the cross-correlation peak.
All offsets are measured relative to the global median template.  A
scale-invariant quality value in [0, 1] is also returned for each fiber;
values below ~0.5 indicate unreliable measurements (featureless window,
bad pixels, or low S/N).

**Output:**

*Diagnostic figures* — one PNG per input file, saved to ``Fig_Qual/``.
The supertitle shows the exposure number and wavelength window.
Each figure has four panels:

1. Flux percentiles (5th, 50th, 95th) vs wavelength, y-scale set from
   the region ``[wmin, wmax]`` only.
2. Histogram of per-fiber wavelength offsets (range ±0.2 Å), annotated
   with the 5th and 95th percentile values.
3. Spatial map (RA/Dec) of the per-fiber maximum flux in ``[wmin, wmax]``,
   coloured by :math:`F_{\rm max}` with vmin/vmax at the 5th/95th
   percentile of all fiber values.  RA increases to the left.
4. Spatial map (RA/Dec) of the per-fiber wavelength offset, coloured by
   :math:`\delta\lambda`.  RA increases to the left.

*Summary table* — ``Fourier_<wmin>_<wmax>.<YYMMDD>.txt``, one row per
exposure.  If the file already exists, rows for exposures already present
are replaced with the newly computed values; rows for other exposures are
preserved.  The table is sorted by exposure number before writing.

Columns:

- ``Exposure`` — exposure number from the primary FITS header
- ``mjd`` — observation time converted to MJD (float)
- ``dw_5pct``, ``dw_95pct`` — 5th and 95th percentile offsets (Å)
- ``dw_med`` — median offset across all fibers (Å)
- ``dw_med_sp1``, ``dw_med_sp2``, ``dw_med_sp3`` — median offset per
  spectrograph
- ``med_quality`` — median cross-correlation quality across all fibers
- ``dw_r01_04_sp1/2/3`` — median offset for rings 1–4 combined, per
  spectrograph (rings 1–4 are combined because they contain too few
  fibers to measure reliably on their own)
- ``dw_r05_sp1/2/3`` through ``dw_r25_sp1/2/3`` — median offset per
  ring (5–25) per spectrograph

The table has 75 columns in total: 9 summary columns plus 66
ring/spectrograph columns (22 ring groups × 3 spectrographs).

After each exposure is processed, the 95th-percentile offset and the
median quality are printed to the terminal::

    95th pct offset: 0.0312 AA   median quality: 0.847

**Example**::

    # Analyse a single SFrame file using the default Ca H&K window
    fourier_offset.py lvmSFrame-00012345.fits

    # Analyse multiple files with a custom wavelength window
    fourier_offset.py -wmin 6540 -wmax 6590 lvmSFrame-*.fits


fourier_offset_check.py — Synthetic-Line Injection Test
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Adds a synthetic Gaussian emission line to the FLUX extension of an
lvmCFrame file and writes the result to a new file.  Intended for
verifying that ``fourier_offset.py`` recovers known per-spectrograph
wavelength offsets.

**Command line usage**::

    fourier_offset_check.py [-h] [-wave 4200] [-flux 1e-11]
                            [-off1 0.0] [-off2 0.1] [-off3 -0.1] filename

**Options:**

-h
    Print help and exit.

-wave WAVE
    Central wavelength of the synthetic line in Angstroms (default: 4200).

-flux FLUX
    Integrated line flux in erg/s/cm² (default: 1e-11).

-off1 OFF, -off2 OFF, -off3 OFF
    Wavelength offset in Angstroms applied to all fibers in spectrographs
    1, 2, and 3 respectively (defaults: 0.0, +0.1, −0.1).

**Arguments:**

filename
    Path to the lvmCFrame FITS file to modify.

**Method:**

The FWHM at the requested wavelength is read from the LSF extension for
each fiber and converted to a Gaussian sigma.  The peak amplitude is
derived from the integrated flux as :math:`A = F / (\sigma \sqrt{2\pi})`.
The line centre is shifted by the per-spectrograph offset before the
Gaussian is evaluated and added to the FLUX array.  Fibers whose LSF
FWHM is zero are skipped.

**Output:**

A new FITS file named ``test_<basename>.fits`` in the current directory.
A one-line summary is printed to the terminal showing the output filename,
line wavelength, flux, and per-spectrograph offsets.

**Example**::

    # Inject a line at 4200 Å with default offsets (0, +0.1, -0.1 AA)
    fourier_offset_check.py lvmCFrame-00004171.fits

    # Custom line and offsets
    fourier_offset_check.py -wave 5007 -flux 1e-12 -off2 0.2 lvmCFrame-*.fits


Calibration Masters
-------------------

Checks on the long-term master calibrations themselves (bias, fiber
traces, wavelength and LSF solutions, twilight fiber flats): how two
sets of masters differ, and how well a set of masters describes the
instrument over the nights it is used for.

CompareCalib.py — Compare Two Sets of Master Calibrations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Compares two sets of long-term masters — two processings of the same
epoch with different DRP versions, or two calibration epochs — product
by product, and writes an HTML report (``outroot.html``) with its plots
and tables in ``outroot/``, plus a short summary on the terminal.  The
second set is the reference: ratios and differences are A/B and A-B.

- **Provenance**: DRPVER, COMMIT, NFRAMES and the input frames of both
  sets side by side.
- **Bias**: pixel differences per camera, with the noise and the number
  of pixels beyond 5 sigma per amplifier quadrant.
- **Traces**: centroid and sigma differences, outlier fibers, the ratio
  of the fiber models and the quadrant gains of both sets.
- **Wavelengths and LSF**: offsets in Angstrom and km/s, outlier fibers
  (with the set whose solution wiggles more relative to its neighbouring
  fibers named as the suspect), the LSF ratio and the fit RMS values in
  the headers.
- **Twilight fiber flats**: the per-fiber ratio split into spectrograph
  factors, a gradient across the science IFU and a fiber-to-fiber
  residual, using the DRP's own routines in ``lvmdrp.qa.fiberflats``,
  and the factors and gradient recorded in both headers.

Outliers are found relative to the local trend across neighbouring
fibers, so real shifts between epochs are not flagged while a single bad
fiber is.  For traces and wavelengths the report also shows *what the
science reduction does not remove*: the trace difference after one shift
per block of 36 fibers, and the wavelength difference after a slit-smooth
per-fiber offset measured at the reference sky lines — the two
corrections the DRP applies to every science exposure.

**Command line usage**::

    CompareCalib.py [-h] [-out outroot] [-only bias,trace,wave,flat] [-labels labA,labB] [-same] [-note text] A B

    # a rebuild of epoch 60995 against the masters in $LVM_MASTER_DIR
    CompareCalib.py ksl-wave1/60995 60995

    # two epochs
    CompareCalib.py 60995 61065

Each of A and B is a directory of masters, an MJD (a directory in
``$LVM_MASTER_DIR``), or ``version/MJD`` (the ``calib/`` directory of that
version's reductions under ``$SAS_BASE_DIR``).  ``-same`` tells the report
that A and B belong to the same epoch even when their MJD keywords differ
(a master carries the MJD of its first input frame, so masters built from
different subsets of one epoch's frames, as in a split-half noise test,
look like two epochs); ``-note`` adds a highlighted note at the top of
the report.  Requires lvmdrp.  See the script's ``-h`` for the options.

**See Also:** :doc:`api/CompareCalib/index`

CalibDrift.py — Drift From the Master Calibrations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For every science exposure the DRP shifts the master traces at
extraction and removes a sky-line offset from the master wavelength
solution, and records both in the lvmSFrame header, per camera
(``<CAM> FIBER SHIFT`` in pixels, ``<CAM> WAVE SKYOFF`` in Angstrom); the
COMMENT cards name the epoch of the masters used.  The trace shift is
across the fibers (perpendicular to the dispersion) and the sky line
offset along the dispersion.  They measure how far the instrument had
moved from the masters on each night.

``CalibDrift.py`` collects these and writes an HTML report of interactive
plotly figures, one panel per camera with shared axes: each correction
against time, one point per exposure placed at its observation time
(MJD + 0.3, whose integer part is the SDSS night), with the median of each
epoch and the calibration epochs marked; and the nightly medians against
the nights since the epoch.  Tables give statistics per camera, where the
variation comes from (within a night, between the nights of an epoch,
between epochs), the epochs in which one spectrograph departs from the
other two, and the nights with failed or large corrections.  Nights are
the SDSS MJD (``SMJD``), not the ``MJD`` keyword, which changes during the
night at LCO.

Only the primary headers are read, so the ancillary files of the
reductions are not needed, and only numpy, astropy, plotly and
``xhtml.py`` are required (``plotly.min.js`` is written into the output
directory, so the report works offline).  With ``-drpall`` the exposures come from the
``location`` column of a drpall file, and its ``calib_mjd``, exposure
time, focus and K-mirror positions and altitudes are added to the
output table; this is the way to run it on all the exposures of a DRP
version where the reductions are stored.

**Command line usage**::

    CalibDrift.py [-h] [-out outroot] [-minexp S] dir [dir ...]
    CalibDrift.py [-h] [-out outroot] [-minexp S] [-base dir] [-every N] -drpall file
    CalibDrift.py [-h] [-out outroot] [-minexp S] [-drpall file] -table calib_drift.txt

    # all the exposures of DRP 1.3.2, where the reductions are stored
    CalibDrift.py -out CalibDrift_1.3.2 -drpall drpall-1.3.2.fits

    # a quick trial on every 50th exposure
    CalibDrift.py -out CalibDrift_trial -every 50 -drpall drpall-1.3.2.fits

    # remake the report from a table written by an earlier run
    CalibDrift.py -out CalibDrift_1.3.2 -table CalibDrift_1.3.2/calib_drift.txt

**See Also:** :doc:`api/CalibDrift/index`


CalibEpochs.py — Census of All Calibration Epochs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Reduces the long-term masters of every calibration epoch to a few
numbers per camera — fiber trace position, tilt and width; wavelength at
the centre, dispersion and LSF; how much each fiber's wavelength solution
wiggles relative to its neighbours; bias level and noise; the ratio of
each twilight flat to the previous epoch's — and searches each series
over the epochs for epochs that do not fit:

- **outlier**: differs from both neighbouring epochs, in opposite
  directions, while the neighbours agree with each other;
- **step**: a lasting change from the previous epoch;
- **large change**: an unusually large change from the previous epoch in
  the parts the science reduction does not correct (the trace difference
  after one shift per fiber block, the wavelength difference after the
  sky-line offset, the fiber flat after spectrograph factors and gradient);
- **bad fiber** / **bad flat**: masters that are bad in themselves — a
  fiber whose wavelength solution wiggles by more than 0.1 Å, or fibers of
  good status whose flat is below 0.2 or above 2, named.

Positions are also taken relative to the other two spectrographs of the
same channel, so a change in one spectrograph is not hidden by the
instrument moving as a whole.  The scale for each series is the typical
change between consecutive epochs; because those changes are heavy
tailed, a flag must also exceed a minimum size for its quantity, listed
in the report.  The report ranks the epochs by number of flags, lists the
bad masters and all flags, and plots every quantity against epoch, one
panel per camera, with the flagged epochs circled.

For the DRP 1.3.0dev masters of the 43 epochs to MJD 61277 the epochs
with the most flags are exactly those the epochs file records as started
by an instrument intervention, a warm-up or the start of the survey; the
census also found a twilight flat with four unmasked sky fibers near zero
(epoch 60917, b) and wavelength solutions with single wiggling fibers,
all in spectrograph 2.  A step in a position usually means the instrument
changed; if it changed during the previous epoch, ``CalibDrift.py`` shows
large corrections there.  ``CompareCalib.py`` on a flagged epoch and its
neighbours gives the details.

**Command line usage**::

    CalibEpochs.py [-h] [-out outroot] [-calib DIR] [-epochs FILE] [-only bias,trace,wave,flat] [-thresh T]
    CalibEpochs.py [-h] [-out outroot] [-thresh T] -table calib_epochs.txt

    # all the epochs in $LVM_MASTER_DIR (about 13 minutes for 43 epochs)
    CalibEpochs.py -out CalibEpochs_calib

By default the masters are read from ``$LVM_MASTER_DIR`` and the epochs
from ``$LVMCORE_DIR/calibrations/calibration-epochs.yaml``.  Requires
lvmdrp.  See the script's ``-h`` for the options.

**See Also:** :doc:`api/CalibEpochs/index`


Reduction Bookkeeping
----------------------

Checks whether a batch of downloaded or locally reduced files is
complete, up to date with the current DRP version, and free of DRP
processing errors — not a check on the science content of the data
itself.

CheckData.py — Inspect Downloaded Files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Prints and saves a summary table of key header keywords for one or more
downloaded CFrame or SFrame files.  Useful for quickly checking whether
the files on disk are up to date with the current DRP version.

**Command line usage**::

    CheckData.py filename [filename ...]

**Arguments:**

filename
    One or more lvmCFrame or lvmSFrame FITS files to inspect.

**Output:**

Prints a table to the screen and writes it to ``DataSum.txt``.  Columns
include: ``Filename``, ``MJD``, ``DRP``, ``Commit``, ``FluxCal``,
``BUNIT``, ``RA``, ``Dec``, ``HelioV``, ``Tile_ID``, ``EXPTIME``,
``Source_name``.

**Example**::

    CheckData.py data/lvmSFrame-*.fits


CheckReduced.py — Verify Local DRP Reductions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Checks whether a set of locally reduced files all succeeded and whether
they were all produced from the same DRP git commit.  Intended to be run
after ``Reduce.py``, which stores reduced SFrame files in ``data/`` and
DRP log files in ``xlog/``.

**Command line usage**::

    CheckReduced.py [-h] [-d data_dir] [-l log_dir]

**Options:**

-h
    Print help and exit.

-d data_dir
    Directory containing the reduced SFrame files (default: ``data``).

-l log_dir
    Directory containing the DRP log files written by ``Reduce.py``
    (default: ``xlog``).

**Output:**

- Prints a per-commit count to the screen.
- Writes per-file commit information to ``commits.txt``.
- Writes any DRP ERROR lines found in the log files to ``problems.txt``.

**Example**::

    # Run with defaults after Reduce.py has finished
    CheckReduced.py

    # Specify alternative directories
    CheckReduced.py -d mydata -l mylogs


Raw Header Corrections
------------------------

Audits lvmcore's ``hdrfix`` directory, where raw-header corrections
(including manual data-quality flags) are recorded per MJD, independently
of any local reduction.

GetHdrfix.py — Summarize Raw Header Fixes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Reads every ``lvmHdrFix-<mjd>.yaml`` file in lvmcore's ``hdrfix``
directory and writes a single flat table of (mjd, exposure, keyword,
value) rows -- one row per keyword actually corrected for a given
exposure. Useful for finding which exposures have been flagged bad
(``QAQUAL = BAD``) or otherwise had a header keyword corrected after the
fact.

**Command line usage**::

    GetHdrfix.py [-h] [-hdr_dir DIR] [-exp_dir DIR] [-out ROOT]

No arguments are required: with ``$LVMCORE_DIR`` set, running with no
switches reads ``$LVMCORE_DIR/hdrfix`` and ``$LVMCORE_DIR/exposure_list``
directly.

**Options:**

-h
    Print help and exit.

-hdr_dir DIR
    Top-level hdrfix directory to read (default: ``$LVMCORE_DIR/hdrfix``).

-exp_dir DIR
    Directory holding lvmcore's per-MJD ``exposure_list_<mjd>.parquet``
    files, used to expand ``fileroot`` patterns that wildcard the
    exposure number (default: ``$LVMCORE_DIR/exposure_list``).

-out ROOT
    Output filename root; writes ``ROOT.txt`` (default ``GetHdrfix``).

**Method:**

Each yaml file's fix entries pair a ``fileroot`` fnmatch pattern (matched
against a raw frame's own ``sdR-<hemi>-<camera>-<expnum>`` string, exactly
as ``lvmdrp.utils.hdrfix.apply_hdrfix()`` matches it) with a header
keyword and value. Most fileroot patterns pin down a single exact
exposure number; a minority wildcard the exposure digits (or, rarely, the
camera) and are resolved by testing the same fnmatch pattern against
every real exposure that night (from the exposure list) and every
camera, so the expansion matches what the DRP would really apply. When
more than one fix entry in a file touches the same exposure and keyword,
only the value from whichever entry appears **last** in the file is kept
-- this reproduces ``apply_hdrfix()``'s own sequential-overwrite
behavior, rather than listing every matching entry.

**Output:**

A single ``ascii.fixed_width_two_line`` table (``ROOT.txt``), sorted by
exposure then keyword, with columns ``mjd``, ``exposure``, ``keyword``,
``value`` -- exactly one row per distinct (exposure, keyword) pair.

**Notes:**

Requires ``pandas``/``pyarrow`` to expand wildcarded ``fileroot``
patterns; exact-exposure entries (the large majority) need neither, and
a pattern that can't be checked (missing exposure list, or
pandas/pyarrow unavailable) is skipped with a printed warning rather
than raising.

**Example**::

    # Uses $LVMCORE_DIR/hdrfix and $LVMCORE_DIR/exposure_list directly
    GetHdrfix.py

    # Find every exposure flagged bad
    grep QAQUAL GetHdrfix.txt


Sky Subtraction
-----------------

Checks how well the subtracted sky spectrum matches what was actually
present, both as a per-exposure spectroscopic comparison and as
fiber-by-fiber spatial maps of individual airglow-line fit residuals.

eval_sky.py — Sky Subtraction Quality Plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Produces a four-panel plot showing median flux, sky, and total
(flux + sky) spectra for the science fibers, the east sky telescope
(SkyE), and the west sky telescope (SkyW) of a single SFrame file.
Provides a quick visual check of how well sky subtraction has worked.

**Command line usage**::

    eval_sky.py filename [filename ...]

**Arguments:**

filename
    One or more lvmSFrame FITS files to evaluate.

**Output:**

One PNG file per input file, named ``sky_<basename>.png``, written to
the current directory.

**Notes:**

This routine operates on individual SFrame files only — it does not work
on median-combined spectra.

**Example**::

    eval_sky.py data/lvmSFrame-00012345.fits


plot_sky_gaussfit.py — Sky Subtraction Residual Maps
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Visualises fiber-by-fiber sky Gaussian fit results produced by
``sky_gaussfit.py`` as spatial scatter maps (fiber RA vs Dec coloured by
the residual), one page per fitted quantity, via
:doc:`plotting_outputs`'s ``radec_plot.plot_scatter()``.  Three PNG files
are written per input file:

- ``<root>_wave.png`` — centroid wavelength residuals (Å)
- ``<root>_flux.png`` — flux residuals (fractional)
- ``<root>_fwhm.png`` — FWHM residuals (km/s)

Each page is a 6-row × 3-column grid, one panel per airglow line (18 lines
total).  Each panel subtracts the per-panel median before plotting so the
colorbar shows the residual; the suptitle records the colour range applied.
Panel titles show the line name, median value, and MAD-based standard
deviation.

**Command line usage**::

    plot_sky_gaussfit.py [-out root] [-s size] filename [filename ...]

**Options:**

-out root
    Root name for the output PNGs when a single input file is given.
    Ignored when multiple files are provided (each uses its own stem).

-s size
    Scatter marker size in points² (default: auto -- sized from the
    fiber spacing and the axes' rendered size; see
    :doc:`plotting_outputs`).

**Arguments:**

filename
    One or more ASCII fixed-width tables written by ``sky_gaussfit.py``.
    Each file is processed independently; no stacking is performed.

**Colour limits:**

The limits are controlled by ``VRANGE_FRAC`` (for wave and flux) and
``FWHM_VRANGE_KMS`` (for FWHM) near the top of the script.

.. list-table::
   :header-rows: 1
   :widths: 10 50 20

   * - Quantity
     - Scale
     - Default range
   * - wave
     - ± (median_wave × 5 km/s / c) Å
     - ±5 km/s equiv.
   * - flux
     - Fractional variation of median flux
     - ±2 %
   * - fwhm
     - Absolute, in km/s (FWHM_Ang / lambda × c)
     - ±30 km/s

FWHM is converted to velocity space using each line's central wavelength
so that all 18 panels share a common km/s scale, consistent with the
quadrature broadening formula FWHM_obs² = FWHM_inst² + σ².

**Output:**

Three PNG files saved to ``Figs_gaussfit_sky/``:

- ``Figs_gaussfit_sky/<root>_wave.png``
- ``Figs_gaussfit_sky/<root>_flux.png``
- ``Figs_gaussfit_sky/<root>_fwhm.png``

**Typical workflow**::

    # 1. Fit all science fibers in an SFrame file
    sky_gaussfit.py -lmc lvmSFrame-00012345.fits

    # 2. Plot spatial residual maps from the fit results
    plot_sky_gaussfit.py lvmSFrame-00012345.txt

    # 3. Process many files at once (one PNG set per file)
    plot_sky_gaussfit.py lvmSFrame-*.txt

Applied to ``sky_gaussfit.py`` fits of an **lvmCFrame** instead of an
SFrame, the flux maps show the raw sky-line flux in every fiber, i.e. the
instrument's fiber-to-fiber flatness rather than subtraction residuals.
The fixed ±2 % colour range suits the bright lines (about 2 % rms fiber
scatter); the faint OH lines are noise-dominated at that stretch.  To
compare many exposures quantitatively, use ``SkyLineFlatness.py`` (see
Instrument Flatness below).


Instrument Flatness
-------------------

How uniform the instrument's response is across the science IFU.  The
night sky is essentially uniform over the IFU, so in an lvmCFrame (before
any sky subtraction) every science fiber should see the same airglow-line
flux; fiber-to-fiber and spectrograph-to-spectrograph differences in that
flux measure throughput and fiber-flat errors.  A pattern that repeats in
every exposure is instrumental, not sky.

The tools here look at the fiber-to-fiber pattern of a set of exposures.
For the large-scale part (the spectrograph factors and a gradient across
the IFU) measured in every science exposure, how it depends on the
telescope focus and K-mirror angle, and a model-based correction that
follows it, see :doc:`flat_field`.

**Typical workflow** (uses only lvmCFrame files)::

    # 1. Fit the airglow lines in every science fiber of each CFrame
    #    (one table per exposure; the tables carry their own exposure
    #    and spectrograph columns)
    sky_gaussfit.py -np 8 -out skyfit_CF_14405 lvmCFrame-00014405.fits

    # 2. Optionally map each exposure's fiber-to-fiber pattern
    plot_sky_gaussfit.py skyfit_CF_14405.txt

    # 3. Compare the exposures: spectrograph offsets, and how
    #    reproducible the fiber pattern is
    SkyLineFlatness.py skyfit_CF_*.txt

``sky_gaussfit.py`` is documented in :doc:`spectral_fitting_local`, and
``plot_sky_gaussfit.py`` under Sky Subtraction above.

SkyLineFlatness.py — Sky-Line Flatness Across Exposures
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Normalizes each line's per-fiber flux by the exposure's IFU median and
reports (a) each spectrograph's median ratio per exposure, and (b) how
reproducible the fiber-by-fiber pattern is: the Spearman correlation of
each exposure's pattern with the median of all the others, and the
fraction of the fiber-to-fiber variance common to every exposure.
Writes ``<root>_spec.txt``, ``<root>_expo.txt`` and ``<root>.png``.

**Command line usage**::

    SkyLineFlatness.py [-h] [-lines L] [-clip lo hi] [-out ROOT] fitfile [fitfile ...]

The fit files must come from ``sky_gaussfit.py`` run on CFrames (260930
or later, so that they contain the ``spectrographid`` and ``exposure``
columns).  See the script's ``-h`` for the options.

.. figure:: images/SkyLineFlatness.png
   :width: 100%
   :alt: SkyLineFlatness.py output: per-spectrograph sky-line ratios and fiber-pattern correlations for 21 exposures

   Example ``SkyLineFlatness.py`` output for 21 exposures in and near Vela
   (9083-9091 on MJD 60288; 14350-16998 on MJD 60385-60426), made
   260930.  Top two panels: each spectrograph's median sky-line flux
   relative to the whole IFU, for the b/r-arm lines and the z-arm lines
   (circle = sp1, square = sp2, triangle = sp3; color = line).  Bottom:
   Spearman correlation between each exposure's per-fiber sky-line
   pattern and the median pattern of all the other exposures.

On these 21 exposures, spanning 4.5 months, the bright sky lines vary by
about 2% (rms) from fiber to fiber, most of it the same pattern in every
exposure, and the three spectrographs differ by 1-3% in a way that
depends on arm (b/r: sp1 about +1.5%, sp3 about -1.5%; z: sp2 about
-1.5%), stable to a few tenths of a percent.

**See Also:** :doc:`api/SkyLineFlatness/index`, :doc:`api/sky_gaussfit/index`

RingSkyFlux.py — Radial Sky-Line Flux (Inner, Middle and Outer Rings)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Measures the sky-line flux of the outer and middle rings of the science
IFU relative to the inner ring (rings 1-9, 10-19, 20-25 by default, as in
``SummarizeRings.py``), in four bands (b 5577, r OH 7240-7400, z
8280-8480, z 9200-9600), from lvmCFrames, for one or more DRP versions
and the exposures common to all of them.  The line flux of each science
fiber is the continuum-subtracted flux summed over the sky-line pixels.

The main result is a fit, per exposure, of the per-fiber line flux by a
plane plus a radial term (r\ :sup:`2`), with stars clipped, given as the
change from the centre to the edge of the IFU.  This measures the
**radial** part of the flat-field error, which ``FixFlatGradient.py``
and the large-scale model of :doc:`flat_field` do not touch.  The ring
medians (outer/inner, middle/inner) are also written, but they are
biased when a large plane is present (as in 1.3.2), so they should not
be used to compare versions.

**Command line usage**::

    RingSkyFlux.py [-h] [-root dir] [-out whatever] [-inner 1 9] [-middle 10 19] [-outer 20 25] ver1[,ver2,...]

    # e.g. compare released and corrected reductions in a local tree
    RingSkyFlux.py -root ~/Projects/lvm_data/sas/sdsswork/lvm/spectro/redux 1.2.1,1.3.2,1.3.2fgB

Writes a table (one row per exposure and version; ``rad_<band>``, the
radial term in %, edge minus centre; ``gx_<band>``, ``gy_<band>``, the
plane in % per 10 mm; ``out_<band>``, ``mid_<band>``, the ring medians)
and prints the median radial term per version.  About 2 s per CFrame.

On 58 local exposures (261116) the radial term is the same in 1.2.1,
1.3.2, 1.3.2dev and with the twilight-gradient flats (1.3.2fgB): about
-1.0% in b 5577, +0.3 to +0.4% in r OH, 0 to +0.2% at z 8300 and -0.8%
at z 9400 (errors of the medians below 0.1%; measured with the flux
summed over the whole band rather than the sky-line pixels only, which
gave the same ring results).  The twilight-gradient
flats differ from the 1.3.2 flats by an exact plane.

**See Also:** :doc:`api/RingSkyFlux/index`, :doc:`summarize` (``SummarizeRings.py``)

FixFlatGradient.py — Correct DRP 1.3.2 CFrames for the Dropped Flat-Field Gradient
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In DRP 1.3.2 the master fiber flats are meant to carry the whole
fiber-to-fiber correction, including the balance between the
spectrographs and a smooth gradient across the science IFU.  Both are
measured from the sky in science exposures, once per "ffactor epoch",
but a bug in ``run_twilights.do_ffactor_correction`` puts only the
per-spectrograph factors into the flats: the gradient is written to the
flat headers (``<ARM> FIBERFLAT GCOEFF1-4``) and never applied.  Every
1.3.2 exposure therefore keeps a smooth shading across the science IFU,
which shows up as spectrograph 1 too high and spectrograph 3 too low, by
up to 3-4% in 2025 (GitHub issue
`sdss/lvmdrp#268 <https://github.com/sdss/lvmdrp/issues/268>`_; the DRP
fix is `PR #269 <https://github.com/sdss/lvmdrp/pull/269>`_).

``FixFlatGradient.py`` applies the missing gradient to existing 1.3.2
lvmCFrame files, without rerunning the pipeline.  For each file it finds
the calibration epoch, reads the gradient coefficients from that epoch's
master twilight flats, and divides the science fibers' FLUX by the
gradient (and multiplies IVAR by its square), arm by arm, with a linear
blend across the arm overlaps.  Only the science fibers are changed: the
sky and standard-star fibers, the SKY_EAST/SKY_WEST extensions and the
MOD/STD flux calibration are left as they are.  Each output is the
input's name with ``.gradfix`` inserted before ``.fits``, and its header
records the epoch and coefficients used (``FGRADFIX``, ``FGRDEPOC``,
``FGRD<arm><k>``).

**Command line usage**::

    FixFlatGradient.py [-h] [-outdir DIR] [-calib DIR] [-epochs FILE] [-epoch MJD] cframe [cframe ...]

    # e.g. correct a set of CFrames into a separate directory
    FixFlatGradient.py -outdir cframes_gradfix lvmCFrame-000*.fits

By default the flats are read from ``$LVM_MASTER_DIR`` and the
calibration epochs from ``$LVMCORE_DIR/calibrations/calibration-epochs.yaml``.
See the script's ``-h`` for the options.

.. figure:: images/FixFlatGradient_periods.png
   :width: 70%
   :alt: Median smooth pattern across the science IFU per period for DRP 1.3.2, the DRP fix, FixFlatGradient.py and DRP 1.2.1

   Median smooth part of the sky-line (b arm) pattern across the science
   IFU, for 66 exposures in three periods (P1 MJD < 60430, P2 60430-60800,
   P3 > 60800).  Rows: DRP 1.3.2; 1.3.2 re-reduced with the fixed flats;
   1.3.2 corrected with ``FixFlatGradient.py``; DRP 1.2.1.  The arrow
   shows the direction of the gradient, and the title its size per 10 mm.
   The 1.3.2 gradient grows from 3.8% to 10.4% per 10 mm; after either
   correction it is 0.5-0.7% in P1 and P2.

Notes:

- The correction removes the error made in building the flats.  It does
  not follow changes of the gradient within an ffactor epoch, which the
  DRP cannot either: late in a long epoch about 1-1.5% remains between
  spectrographs 1 and 3.  The gradient changes from exposure to exposure
  with the telescope focus and the K-mirror angle; ``ApplyFlatModel.py``
  (see :doc:`flat_field`) follows that, and halves the error left.
- For files flux-calibrated with the SCI method, the sensitivity came from
  field stars in the uncorrected science IFU, so a small zero-point error
  remains; the script warns about such files.
- SFrames cannot be corrected directly: correct the CFrame and redo the
  sky subtraction.
- Within each arm the result agrees with the DRP fix to better than
  0.005%; in the arm overlaps the linear blend differs from the DRP's
  weighted combination by up to 0.5% (b/r) and 1.6% (r/z).

**See Also:** :doc:`api/FixFlatGradient/index`


Flux Calibration
-----------------

Checks how well flux-calibrated standard-star spectra agree with their
Gaia BP/RP reference spectra.

eval_standard.py — Flux Standard Calibration Plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Compares the flux-calibrated spectra of both the SCI method's
Gaia-matched field stars (``SCI#ID``/``SCI#FIB`` header keywords) and
the STD/MOD methods' dedicated standard-star fibers (``STD#ID``/
``STD#FIB``) in an lvmSFrame file against their Gaia XP reference
spectra, in two panels, providing a visual check of the flux
calibration quality. This module also hosts the STD/SCI/MOD
flux-calibration sensitivity comparison (sensitivity curves +
band-averaged summary table, used by both this section and
``QualSFrame.py``/``QualCFrame.py``'s "Flux Calibration Comparison"
sections) and the shared per-line diagnostic panels used by those two
tools' sky-quality checks below, so the report tools can't drift apart
on shared logic.

**Command line usage**::

    eval_standard.py filename [filename ...]

**Arguments:**

filename
    One or more lvmSFrame FITS files to evaluate.

**Output:**

One PNG file per input file, named ``standard_<basename>.png``, written
to the current directory, with a top panel for the SCI field stars and
a bottom panel for the STD/MOD standard stars. A star can be acquired
but still excluded by the pipeline itself (e.g. a low-signal cut) even
though it appears in the header -- those are drawn dashed and grey,
labeled "[excluded]", and left out of the panel's axis auto-scaling. If
none of the matched stars' Gaia spectra can be retrieved or plotted, no
plot is produced; the caller (and, from ``QualSFrame.py``, the HTML
report) gets a message explaining why -- e.g. no ``SCI#ID``/``SCI#FIB``
or ``STD#ID``/``STD#FIB`` keywords in the header, or no network access
to the Gaia archive with nothing cached locally either.

**Notes:**

Requires ``lvmdrp`` to be installed.  Gaia XP spectra are fetched via
``lvmdrp.core.fluxcal.GaiaXPSpectra``, which caches spectra under
``$LVM_MASTER_DIR/gaia_cache`` -- the same directory the DRP's own flux
calibration populates during reduction, so spectra it already
downloaded there are reused instead of being re-queried from the
archive.

**Example**::

    eval_standard.py data/lvmSFrame-00012345.fits


Sky Telescope Pointing
------------------------

Checks whether a sky exposure's *recorded* telescope position actually
agrees with the sky field name it was *labelled* with, at each stage of
the DRP's astrometry processing.  This grew out of a real, confirmed
data-quality bug: some SkyE/SkyW exposures carry a field name that
doesn't match where the telescope was actually pointed — most commonly a
clean east/west name swap, but also partial and unexplained variants
(see ``check_sky_positions.py``'s module docstring history for the full
diagnostic trail).

SummarizeSkyHdr.py — Per-Exposure Astrometry Keyword Extraction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Pulls a fixed, hardwired list of raw acquisition/astrometry PRIMARY
header keywords out of each exposure's CFrame file, for a range of
exposures selected from a drpall table.  These keywords carry three
independent position pairs per sky telescope — what it *reported* back,
what was *commanded*, and the final *adopted* (astrometry-refined)
position — plus the astrometry-source quality flags (SCIASRC/SKYEASRC/
SKYWASRC).  drpall itself only ever stores the adopted position, so this
is the tool that makes the earlier pipeline stages visible for
diagnosis; ``check_sky_positions.py`` is what actually checks them.

**Command line usage**::

    SummarizeSkyHdr.py [-h] [-emin 900] [-ver 1.3.2] [-drp_all FILE]
                       [-keywords FILE] [-data_dir DIR] [-out ROOT]
                       exp_start exp_stop [delta]

**Arguments:**

exp_start, exp_stop
    Exposure number range to select from the drpall table.

delta
    Process every delta-th exposure in the range (default 1).

**Options:**

-h
    Print help and exit.

-emin N
    Minimum exposure time to include (default 900).

-ver VER
    DRP version, used to locate ``drpall-VER.fits`` (default 1.3.2).

-drp_all FILE
    Explicit drpall table to read instead of ``drpall-VER.fits``.

-keywords FILE
    Optional (keyword, definition) table, overriding the hardwired
    keyword list built into the script.  Not needed for normal use — the
    script has no external file dependency by default, so it can be
    copied to and run standalone at Utah.

-data_dir DIR
    Look for CFrame files directly in this flat local cache by basename
    first, before falling back to the standard xtop/location tree.

-out ROOT
    Output filename root (default:
    ``SummarizeSkyHdr_<ver>_<exp_start>_<exp_stop>_<delta>``).

**Output:**

A FITS file with three extensions:

- ``PRIMARY`` — records the calling parameters (DRPVER, EMIN, EXPSTART,
  EXPSTOP, DELTA, DRPALL, KWFILE, N_PROC).
- ``SKY_HDR`` — one row per successfully-read exposure: EXPNUM (the join
  key back to DRP_ALL) plus one column per keyword.  Each column's FITS
  ``TTYPEn`` comment card carries that keyword's definition, so the file
  is self-documenting.
- ``DRP_ALL`` — the drpall rows for the exposures actually processed.

**Example**::

    # Summarize astrometry keywords for a range of exposures
    SummarizeSkyHdr.py 7325 48860 1


check_sky_positions.py — Sky Field Name/Position Cross-Check
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Cross-references the recorded skye/skyw positions in a drpall file (or a
``SummarizeSkyHdr.py`` output file) against the nominal catalog positions
in ``final_sky_tiles.csv``, to find exposures where a sky field's
recorded position doesn't match its own name.  Every problem exposure is
classified as ``Swapped`` (skye and skyw's names are cleanly crossed with
each other), ``HalfMatch`` (only one direction of that crossing holds —
suggestive of a shifted-by-one-slot pattern rather than a clean swap), or
``Unknown`` (no recognized pattern).

**Command line usage**::

    check_sky_positions.py [-csv FILE] [-tol DEG] [-out FILE]
                           [-postype reported|commanded|adopted] [drpall_file]

**Arguments:**

drpall_file
    A drpall FITS file (default: ``drpall-1.2.1.fits``), or a
    ``SummarizeSkyHdr.py`` output file if ``-postype`` is anything other
    than ``adopted``.

**Options:**

-h
    Print help and exit.

-csv FILE
    Sky tile position catalog (default: ``final_sky_tiles.csv``).

-tol DEG
    Agreement tolerance in degrees (default: 0.1).

-out FILE
    Override the per-exposure problem table's output filename (default:
    ``sky_problem_check_<drpall stem>[_<postype>].tab``).

-postype T
    Which of the three recorded sky-telescope positions to check against
    — ``reported``, ``commanded``, or ``adopted`` (default; the only one
    that works on a plain ``drpall-*.fits``).  ``reported``/``commanded``
    require a ``SummarizeSkyHdr.py`` output file's SKY_HDR extension.
    Comparing across postype values traces which DRP stage a mismatch
    first appears at.

**Output:**

Two ASCII fixed-width tables are always written together:

- ``sky_problem_check_<drpall stem>[_<postype>].tab`` — one row per
  problem exposure: tileid, mjd, expnum, filename, skye_name, skyw_name,
  each side's real nearest-catalog position, problem_type, and (when
  available) the SCIASRC/SKYEASRC/SKYWASRC astrometry-quality flags.
- ``sky_position_check_<drpall stem>[_<postype>].tab`` — one row per
  catalog field: how many times it was labelled, how often that label
  was correct, and a breakdown of the incorrect ones into Swapped/
  HalfMatch/Unexplained, plus how many times the field's real position
  was observed under any label (and how many of those were mislabeled).

Both are also printed to the terminal, each followed by a summary
(problem counts by type for the per-exposure table; clean/Swapped/
HalfMatch/Unexplained field counts for the per-name table).

**Example**::

    # Check the adopted (final) positions in a plain drpall file
    check_sky_positions.py drpall-1.2.1.fits

    # Trace the same check back to the commanded stage, loosening the
    # tolerance to 1 degree
    check_sky_positions.py -postype commanded -tol 1 SummarizeSkyHdr_1.2.1_7325_48860_1.fits


Combined Quality Report
-------------------------

Produces a single self-contained HTML report for one exposure, combining
a header overview with the sky-subtraction and flux-calibration checks
above, so that an exposure can be assessed at a glance without running
several scripts separately. ``QualSFrame.py`` works on the sky-subtracted
lvmSFrame; ``QualCFrame.py`` works on the lvmCFrame, before sky
subtraction, so it can additionally look directly at the two independent
SkyE/SkyW sky models and at all three flux-calibration methods' own
sensitivity curves -- none of which survive into the lvmSFrame. Both
tools share their flux-calibration and per-line diagnostic-panel logic
via ``eval_standard.py`` (see above) and write their
PNGs to the same ``figs_qual/`` directory, since every filename already
embeds the full ``lvmSFrame-``/``lvmCFrame-`` basename and so can't
collide.

QualSFrame.py — Per-Exposure HTML Quality Report (SFrame)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Reads an lvmSFrame file and builds an HTML file assessing how good the
reduction is, including the sky subtraction: header information, the
science and sky-telescope spectra (interactive and static), what line
emission the subtracted sky contains, how well the continuum and bright
sky lines were subtracted, line/continuum/[OI] images, the STD/SCI/MOD
flux-calibration sensitivity comparison, and (if possible) the
flux-calibrated standard-star vs. Gaia comparison. Renamed from
``QuickLook.py`` to match ``QualCFrame.py``, its lvmCFrame counterpart.

The sky-subtraction sections use only the file's FLUX, SKY, IVAR and
MASK, so an SFrame-layout file written by any sky-subtraction method
(e.g. ``SkySubPatch.py``, or ``SubstituteSky.py`` + ``RunSky.py``) is
judged the same way as a DRP lvmSFrame.

**Command line usage**::

    QualSFrame.py [-h] SFrame1 SFrame2 ...

**Options:**

-h
    Print help and exit.

**Arguments:**

filename
    One or more lvmSFrame FITS files to analyse. Each produces its own
    HTML report.

**Output:**

- ``<root>.html`` — the report, written to the current working directory
  (``<root>`` is the SFrame filename with its directory and ``.fits``
  extension stripped). Image links in the file are relative, so the
  report and the ``figs_qual/`` directory below must be kept together.
- ``figs_qual/`` — subdirectory (shared with ``QualCFrame.py``) holding
  all PNGs referenced by the report, and ``plotly.min.js``, the Plotly
  library for the interactive spectra, written there once from the
  installed plotly package so the reports work offline.
- ``qdata/`` — the FITS maps made by ``quick_map.py`` for the images.
  Their names depend only on the exposure number, so reports on two
  different files of the same exposure (e.g. the DRP SFrame and another
  method's) should be run in separate directories.

**Report sections:**

- *Overview* — header summary and pointing table (see below).
- *Science Spectrum* — an interactive (Plotly, zoomable) plot of the
  median sky-subtracted spectrum of the science fibers with its 10-90
  percentile range, and the median total and sky on a log scale
  (``make_plotly_spectra``); then the static figure with fixed-scale
  panels and close-ups of the diagnostic line regions
  (``eval_qual_sframe``), and the same close-ups with each fiber's
  local continuum removed, titled with the fiber-to-fiber spread of the
  continuum levels against the spread noise alone would give
  (``eval_line_regions_cont_removed``).  In all the close-ups, and in the
  sky-line residual profiles below, dashed lines show the 10-90
  percentile range that noise alone (from the IVAR) would give, so a
  grey band wider than them indicates real differences between fibers.
- *SkyE and SkyW Spectra* — the same, interactive and static, for the
  two sky telescopes, including the difference of their total spectra.
- *Line Emission in the Subtracted Sky* — [OII]3727, Hβ, [OIII]5007, Hα,
  [NII]6583, [SII]6716,6731 and [SIII]9531 fitted in the subtracted sky,
  the science fibers' total (before subtraction) and the raw SkyE/SkyW
  spectra; "sky / total" is the share of the field's line flux removed
  from every fiber (``eval_sky_emission``).  With the Moon up, the solar
  absorption spectrum in scattered moonlight makes [OII], Hβ and Hα
  unreliable, and they are flagged.
- *Continuum Subtraction Quality* — per arm, the continuum left in pixels
  free of sky and nebular lines: median, fiber-to-fiber scatter, as a
  percentage of the sky continuum and against the Milky Way 5 sigma
  level, and the change across the field of a fitted plane; the steps at
  the b/r and r/z junctions; and per-arm maps (``eval_continuum``).
- *Sky-Line Subtraction Quality* — for 8 bright, isolated sky lines, the
  residual rms, the rms expected from noise, the systematic part, the
  signed integrated residual and a red-blue asymmetry, relative to the
  subtracted sky line; residual profiles (median and 10-90 percentile),
  whose shape shows a throughput, wavelength or line-width mismatch; and
  maps of each fiber's residual (``eval_sky_lines``).  [OI]6300 is also
  nebular and is left out of the summaries.
- *Line and Continuum images* — Hα, [SII] and continuum maps of the
  file's own, sky-subtracted data (``make_images``).
- *[OI] 6300 Emission and Sky-Line Residual Control* — a map of [OI]6300,
  to look for [OI] from the source, next to the 5577 airglow line as a
  control (no nebular contribution), with their correlations with [SII]
  and with each other (``make_oi_images``).
- *Flux Calibration Comparison* and the standard-star vs. Gaia comparison
  (``eval_standard``).

**Overview section:**

The top of the report lists, from the SFrame's PRIMARY header: exposure
number, MJD, observation time, object name, DRP version (``DRPVER``) and
commit hash (``COMMIT``), and the flux-calibration method applied
(``FLUXCAL``) and sky source (``SKYSRC``). Below that, a pointing table
gives, for the science and sky telescopes plus the Moon and Sun: RA/Dec,
PA, angular distance from the science pointing, altitude, (for the Moon)
illumination fraction, astrometry source (``GDR coadd`` if the
telescope's RA/Dec/PA come from a solved guider astrometric solution,
``CMD position`` if it fell back to the commanded pointing -- SkyE/SkyW
are not actively guided, so their PA is normally just the commanded
value), and shadow height (the height of Earth's shadow, relevant to
geocoronal emission). Any of these header keywords that are missing
falls back to a placeholder (``Unknown`` for strings, ``-999.0`` for
numbers) rather than raising an error, since not every keyword is
present in every DRP version's headers.

**Notes:**

The STD/SCI/MOD sensitivity comparison and standard-star comparison
panels require ``lvmdrp`` (via ``eval_standard.py``); if a comparison
fails -- e.g. no matched standards in the header, or no Gaia spectra
could be retrieved -- the report includes the specific reason in place
of the plot and continues without it.

**Example**::

    QualSFrame.py data/lvmSFrame-00012345.fits


QualCFrame.py — Per-Exposure HTML Quality Report (CFrame)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Reads an lvmCFrame file (before sky subtraction) and builds an HTML file
summarizing how the SCI/STD/MOD flux-calibration methods compare to each
other and how consistent the SkyE and SkyW per-telescope sky models are
with each other and with the observed field -- checks that can only be
made on the CFrame, since the independent SkyE/SkyW models and the three
methods' own sensitivity curves don't survive into the sky-subtracted
lvmSFrame.

**Command line usage**::

    QualCFrame.py [-h] CFrame1 CFrame2 ...

**Options:**

-h
    Print help and exit.

**Arguments:**

filename
    One or more lvmCFrame FITS files to analyse. Each produces its own
    HTML report.

**Output:**

- ``<root>.html`` — the report, written to the current working directory
  (``<root>`` is the CFrame filename with its directory and ``.fits``
  extension stripped).
- ``figs_qual/`` — subdirectory (shared with ``QualSFrame.py``) holding
  all PNGs referenced by the report.

**Report sections:**

- *Overview* — header summary plus the STD/SCI/MOD numeric sensitivity
  table, flagging the applied method and any >20% pairwise disagreement
  (``eval_standard.sensitivity_summary_table``).
- *Flux Calibration Comparison* — STD/SCI/MOD sensitivity curves
  overlaid plus a ratio-to-MOD panel
  (``eval_standard.eval_sensitivity_comparison``).
- *Flux Calibration Input Spectra* — individual SCI#FIB/STD#FIB star
  spectra, approximately sky-subtracted and smoothed for display,
  overlaid with each star's own cached Gaia XP spectrum
  (``eval_calibration_spectra``). Pipeline-excluded stars (a
  ``FLUXCAL_*`` column all-NaN despite ``ACQ=True``) are flagged
  distinctly and left out of the axis auto-scaling.
- *SkyE / SkyW Consistency* — ``SKY_EAST``/``SKY_WEST`` model spectra
  plus raw dedicated-fiber ``FLUX``, the only way to see a per-telescope
  problem (e.g. Moon contamination) when ``SKY_EAST``/``SKY_WEST`` still
  reflect a pre-"Option A" SCIMED broadcast (``eval_sky_comparison``).
  Auto-flags a >3x SkyE/SkyW raw-flux ratio as possible Moon
  contamination.
- *Field Brightness vs Sky Estimate* — the field's 10th-90th
  percentile/median brightness across Sci-telescope fibers, for six
  diagnostic emission-line windows, compared against the ``SKY_EAST``/
  ``SKY_WEST`` spectra (``eval_field_vs_sky_lines``, via the same
  ``eval_standard.plot_diagnostic_line_panels`` ``QualSFrame.py`` uses
  for its post-subtraction residual check).

**Notes:**

Shares header-access, angular-distance, moon/sun-info, percentile
y-scaling, and fiber-selection helpers with ``QualSFrame.py``, and the
flux-calibration/per-line-diagnostic logic with ``eval_standard.py``,
rather than duplicating them.

**Example**::

    QualCFrame.py data/lvmCFrame-00012345.fits


See Also
--------

- :doc:`api/fourier_offset/index` - API documentation
- :doc:`api/fourier_offset_check/index` - API documentation
- :doc:`api/CheckData/index` - API documentation
- :doc:`api/CheckReduced/index` - API documentation
- :doc:`api/GetHdrfix/index` - API documentation
- :doc:`api/eval_sky/index` - API documentation
- :doc:`api/eval_standard/index` - API documentation
- :doc:`api/SummarizeSkyHdr/index` - API documentation
- :doc:`api/check_sky_positions/index` - API documentation
- :doc:`api/QualSFrame/index` - API documentation
- :doc:`api/QualCFrame/index` - API documentation
- :doc:`flat_field` - Per-exposure measurement, model and correction of the large-scale flat field
- :doc:`summarize` - Tools for cataloging and summarizing exposures
- :doc:`spectral_fitting_local` - ``sky_gaussfit.py`` produces the input tables for ``plot_sky_gaussfit.py``
- :doc:`plotting_outputs` - ``radec_plot.py``, which ``plot_sky_gaussfit.py`` now uses for its spatial rendering
