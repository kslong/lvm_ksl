Development Tools: Sky Spectra and Sky Models
=============================================

This page is part of :doc:`dev_tools`.  The routines on it are in
``py_dev/``, except ``SkySubPatch.py``, which has been superseded and is in
``deprecated/``.  The sky-line mask (``palace_make_mask.py``) and the
collection of sky spectra (``GetSky_from_CFrame_sum.py``) that several of
them use are described in :doc:`sky_continuum`.

XSkySepIvan.py
--------------

Decomposes LVM sky spectra into physical emission components using the
PALACE (Paranal Airglow Line And Continuum Emission, Noll et al. 2024) line
model combined with a B-spline Moon/zodiacal continuum.  This script is a
wrapper for the ``SkyDecomp`` class written by Ivan Katkov, vendored into
``py_progs/sky_decomp/fit.py`` (260709; previously an external dependency on
the ``lvmsky`` repository).  The vendored copy has no dependency on the
``lvmdrp`` package — the one function PALACE used from it (a rebin+convolve
utility, no real DRP logic) is inlined directly; ``clarabel`` (the QP solver
used for the fits themselves) remains a normal, separate dependency that
must still be installed in whichever environment runs this.

The decomposition solves a non-negative quadratic programme (Clarabel solver)
for the amplitudes of six component families:

- **OH** — 402 groups of hydroxyl vibrational-rotational lines (HITRAN data)
- **Moon** — B-spline envelope multiplied by a rebinned solar spectrum (captures Moon reflected light and zodiacal continuum)
- **Diffuse** — PALACE diffuse continuum: HO\ :sub:`2`, FeO, O\ :sub:`2`\Ac
- **Atom** — atomic airglow: NaI, KI, [NI], OI (green and red)
- **ORC** — OI recombination multiplets at 7774 and 8446 Å
- **O2** — molecular oxygen A-band (~8650 Å); rotational temperature fitted

The script supports two input modes:

*Sky-file mode* (files produced by ``GetSky_from_CFrame_sum.py``): each row
of the FLUX array is a sky-telescope spectrum of the same field from a
different exposure.  Noise is estimated from pixel-to-pixel differences since
no IVAR extension is present.

*XCframe mode*: standard LVM summary file with FLUX/SKY_EAST/SKY_WEST
extensions.  IVAR is read from the file if present, otherwise estimated.

**Usage**::

    # Process all spectra in a Sky file
    XSkySepIvan.py Sky_WHAM_south_08.fits

    # Process specific rows of a Sky file
    XSkySepIvan.py Sky_WHAM_south_08.fits 0 5 10

    # Process all rows of an XCframe extension
    XSkySepIvan.py XCframe_file.fits SKY_EAST

    # Process specific rows of an XCframe extension
    XSkySepIvan.py XCframe_file.fits SKY_EAST 0 300 600

    # Process every 1000th row of an XCframe extension
    XSkySepIvan.py XCframe_file.fits SKY_EAST -delta 1000

**Key options:**

-delta N
    Process every N-th row (0, N, 2N, ...) instead of all rows.
    Ignored if explicit row numbers are given.

-lsf FWHM
    Fixed LSF FWHM in Angstroms (default 1.3 Å).

-refits N
    Number of iterative per-channel LSF kernel refits (default 0).

-out outroot
    Set output filename root.

**Output:**

A FITS file named ``<stem>_<ext>_ivan.fits`` (XCframe mode) or
``<stem>_ivan.fits`` (Sky-file mode) with the following extensions:

*Spectral image extensions* (float32, N_obs × N_pix):

- ``WAVE`` — wavelength array (Å)
- ``FLUX`` — input sky spectra
- ``LINES`` — total emission (OH + ATOM + ORC + O2)
- ``CONT`` — total continuum (MOON + DIFFUSE)
- ``OH`` — OH band component
- ``ATOM`` — atomic airglow (NaI, KI, [NI], OI)
- ``ORC`` — OI recombination multiplets
- ``O2`` — O2 A-band component
- ``MOON`` — Moon/zodiacal continuum
- ``DIFFUSE`` — diffuse airglow continuum
- ``RESID`` — fit residuals (FLUX − LINES − CONT)

*Coefficient tables:*

- ``COEF`` — BinTable with 442 named columns (one per design-matrix
  entry), storing the physical-unit coefficient for each spectrum.
  Column names match the ``name`` column of COEF_META:
  ``OH_v{v}_N{nn}_F{f}``, ``Moon_bs{nn}``, ``HO2``, ``FeO``,
  ``O2Ac``, ``NaI``, ``KI``, ``NI_forb``, ``OI_5577``,
  ``OI_6300``, ``OI_7774``, ``OI_8446``, ``O2_Aband``.

- ``COEF_META`` — BinTable with 442 rows, one per design-matrix
  entry, carrying physical identity (``name``, ``component``,
  ``v_upper``, ``N_upper``, ``F_upper``, ``wave_peak``) and
  cross-spectrum distribution statistics (``coef_median``,
  ``coef_mean``, ``coef_nmad``, ``coef_min``, ``coef_max``,
  ``coef_skew``).

- ``DRP_ALL`` — observation metadata plus 20 compact coefficient
  summary columns (physical flux units, same names as COEF_META):
  ``OH_v3``…``OH_v10`` (total OH flux per vibrational band),
  ``NaI``, ``KI``, ``NI_forb``, ``OI_5577``, ``OI_6300``,
  ``OI_7774``, ``OI_8446``, ``O2_Aband``, ``HO2``, ``FeO``,
  ``O2Ac``, ``Moon_med``.

XSkySepIvan_eval.py
-------------------

Evaluates the quality of a PALACE sky decomposition produced by
``XSkySepIvan.py`` by creating an interactive three-panel HTML plot over a
chosen wavelength window.

Each panel shows the median spectrum (coloured line) surrounded by a shaded
10th/90th percentile band, with a random sample of individual spectra overlaid
in grey so outliers and systematic trends are immediately visible:

- **Panel 1 (Flux)** — input sky spectra
- **Panel 2 (Residual)** — fit residuals (FLUX − model)
- **Panel 3 (Lines)** — total fitted emission (OH + Atom + ORC + O2)
- **Panel 4 (Continuum)** — smooth Moon/zodiacal + diffuse continuum, log scale

Each panel carries its own legend.  The individual-spectrum alpha is set
automatically as ``min(0.7, 3/√N)`` so traces remain legible regardless of
how many spectra are in the file.

**Usage**::

    # Full wavelength range
    XSkySepIvan_eval.py Sky_WHAM_south_08_ivan.fits

    # Specific window
    XSkySepIvan_eval.py Sky_WHAM_south_08_ivan.fits 9300 9600

    # Limit random sample overlay
    XSkySepIvan_eval.py Sky_WHAM_south_08_ivan.fits 6000 7000 -num 10

**Output:**

An HTML file named ``<stem>_<wmin>_<wmax>.html`` (e.g.
``Sky_WHAM_south_08_ivan_9300_9600.html``) that can be opened in any
browser for interactive zoom, pan, and hover inspection.

GetSkyCont.py
-------------

Fits a smooth two-component B-spline continuum to LVM sky spectra, separating
the continuum into a MOON/zodiacal component (B-splines modulated by a solar
spectrum) and a DIFFUSE component (plain B-splines for airglow continuum).
The fit is performed only on pixels flagged as line-free by a
``palace_make_mask.py`` mask; the result is evaluated at all wavelengths so
the continuum interpolates smoothly across emission-line regions.

The solar spectrum is read from a high-resolution reference file
(Meftah et al., LATMOS); its Fraunhofer absorption structure is kept fixed
while the B-spline envelope adjusts the colour and amplitude of the
Moon-reflected and zodiacal-light contribution.

**Usage**::

    # Sky-file mode (output of GetSky_from_CFrame_sum.py):
    GetSkyCont.py sky_file.fits -mask mask.fits [row_no ...] [-delta N]

    # XCframe / XSFrame summary file mode:
    GetSkyCont.py xframe.fits ext -mask mask.fits [row_no ...] [-delta N]

**Arguments:**

sky_file.fits
    Sky_<name>.fits produced by ``GetSky_from_CFrame_sum.py``.

xframe.fits, ext
    XCframe or XSFrame summary FITS file and the extension to read
    (e.g. ``SKY_EAST``, ``SKY_WEST``, ``FLUX``).

row_no
    Zero or more 0-based row indices.  If omitted all rows are processed
    (subject to ``-delta``).

**Key options:**

-mask file
    (required) mask FITS file from ``palace_make_mask.py``
    (MASK extension: 1 = clean, 0 = line-affected).

-delta N
    Process every N-th row (0, N, 2N, ...) instead of all rows.

-kstep N
    B-spline knot spacing in Angstroms (default 100 Å, giving ~66 basis
    functions per component).

-out outroot
    Set output filename root.

**Output:**

A FITS file (``<stem>_cont.fits``) containing:

- ``WAVE`` — wavelength array (Å)
- ``FLUX`` — input sky spectra (N_obs × N_pix)
- ``CONT`` — total continuum = MOON + DIFFUSE
- ``MOON`` — B-spline × solar component (Moon/zodiacal light)
- ``DIFFUSE`` — plain B-spline component (diffuse airglow continuum)
- ``RESID`` — residual FLUX − CONT (line emission isolated from continuum)
- ``MASK`` — boolean clean-pixel mask from the input palace_mask file
- ``DRP_ALL`` — observation metadata table

GetSkyCont_eval.py
------------------

Evaluates the continuum fit produced by ``GetSkyCont.py`` by writing a single
HTML file containing three interactive Plotly figures.  Also updates the
DRP_ALL table in the input FITS file with per-spectrum fit-quality statistics.

**Figure 1 — four-panel spectral overview:**

- **Panel 1 (Flux + Continuum, log)** — observed sky spectra with the fitted
  total continuum median overlaid in red.  A green line near the bottom of
  the panel marks the wavelengths included in the fit (gaps where sky lines
  were masked); grey vertical bands shade the excluded regions.
- **Panel 2 (Total Continuum, log)** — the CONT band (10th–90th percentile
  and median) showing the overall level and smoothness of the B-spline model.
- **Panel 3 (Components, log)** — MOON (red) and DIFFUSE (orange) components
  on the same y-axis as Panel 2, with the total CONT median in purple.  The
  relative amplitude of the components shows how much of the continuum is
  Moon/zodiacal versus diffuse airglow.
- **Panel 4 (Residual, linear)** — FLUX − CONT; should be near zero in clean
  regions and show sky-line emission in the masked regions.

**Figure 2 — per-arm residual histograms:**

Three panels (Blue 3600–5900 Å, Red 5900–7600 Å, NIR 7600–9800 Å) each show
the distribution of all residual flux values — across every spectrum and every
clean (unmasked) pixel in that arm.  The x-axis is residual flux; the y-axis
is count N.  A Gaussian with center = median and σ = NMAD is overlaid in
black.  An annotation box reports N, the median, NMAD, skewness, and the
10th/90th percentiles.  The histogram range is clipped to median ± 5·NMAD to
suppress extreme outliers.

**Figure 3 — per-spectrum fit quality:**

- **Row 1** — three scatter plots (Blue, Red, NIR) of per-spectrum median
  residual (x-axis) vs NMAD (y-axis).  Each point is one spectrum; hovering
  shows the spectrum row index and its median and NMAD values.  Axis limits
  are clipped to the 2nd–98th percentile range so extreme outliers do not
  compress the scale for the bulk of the spectra; any off-scale spectra are
  noted in an annotation box.  A dashed vertical line marks x = 0 (ideal
  median); a dotted horizontal line marks the ensemble NMAD for reference.
- **Row 2** — NMAD vs original spectrum number (log y-scale) for all three
  arms on one panel, so that clusters of temporally adjacent poor fits are
  immediately visible.  Dotted horizontal lines mark the ensemble NMAD per arm.

**Per-spectrum statistics written to DRP_ALL:**

For each arm (``blue``, ``red``, ``nir``) and for all arms combined
(``all``), four float32 columns are added or updated in the DRP_ALL table:

+---------------------+---------------------------------------------+
| Column              | Description                                 |
+=====================+=============================================+
| ``resid_med_<arm>`` | median residual in clean pixels             |
+---------------------+---------------------------------------------+
| ``resid_nmad_<arm>``| NMAD of residuals in clean pixels           |
+---------------------+---------------------------------------------+
| ``resid_rms_<arm>`` | RMS of residuals in clean pixels            |
+---------------------+---------------------------------------------+
| ``resid_skew_<arm>``| skewness of residuals in clean pixels       |
+---------------------+---------------------------------------------+

**Usage**::

    # Full wavelength range
    GetSkyCont_eval.py Sky_WHAM_south_08_cont.fits

    # Specific window
    GetSkyCont_eval.py Sky_WHAM_south_08_cont.fits 6000 7000

    # Limit the random sample overlay
    GetSkyCont_eval.py Sky_WHAM_south_08_cont.fits 6000 7000 -num 10

**Output:**

An HTML file named ``<stem>_<wmin>_<wmax>.html`` containing all three
figures, viewable in any browser with interactive zoom, pan, and hover
inspection.  The input FITS file is updated in place with the DRP_ALL
statistics columns.

PalaceObs.py
------------

Generates a predicted airglow spectrum for a given RA, Dec, and time using
the PALACE model (Noll et al. 2025, "PALACE v1.0: Paranal Airglow Line And
Continuum Emission model"), in the same physical-unit, homogenized output
convention as EsoSkyObs.py, for direct comparison.  PALACE is an external
dependency, not vendored in this repository -- see Readme.md for
installation.

**Usage**::

    PalaceObs.py [-h] [-srf VALUE] [-species S1,S2,...] [-out ROOT] ra dec obstime

**Arguments:**

ra, dec
    Sky position in degrees.

obstime
    UTC observation time, e.g. ``2023-08-29T03:20:43.668``.

**Options:**

-h
    Print help and exit.

-srf VALUE
    Solar radio flux in sfu; default is looked up from ``data/solar.txt``
    via ``GetSolar.get_flux``.

-species S1,S2
    Comma-separated species to predict individually; default is all nine
    (OH, O2, HO2, FeO, Na, K, O, N, H).

-out ROOT
    Output FITS filename root; default is ``SkyP_<mjd>_<ra>_<dec>``,
    matching EsoSkyObs.py's ``SkyE_`` naming convention.

**Output FITS structure:**

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Column
     - Description
   * - ``WAVE``
     - wavelength [Angstrom], PALACE's own native grid truncated to the
       LVM range (0.36-0.98 micron) and generated at fine native
       resolution (R~20000)
   * - ``FLUX``, ``FLUX_LCO``
     - total airglow flux, above the atmosphere / as observed on the
       ground at LCO
   * - ``LINES``, ``LINES_LCO``
     - PALACE's own total line emission, above the atmosphere / at LCO --
       matches ESO's flux_ael
   * - ``DIFFUSE``, ``DIFFUSE_LCO``
     - PALACE's own total continuum emission (3 components: HO2, FeO,
       and O2's own separate continuum), above the atmosphere / at LCO --
       matches ESO's flux_arc
   * - ``OH``, ``O2``, ``HO2``, ``FeO``, ``NA``, ``K``, ``O``, ``N``, ``H``
     - per-species contribution to FLUX (above the atmosphere only)

All flux columns are in erg/s/cm^2/Angstrom for one LVM fiber.  The
primary header records ``RA``, ``DEC``, ``OBSTIME``, ``MSOLFLUX``, and
``ENGINE='palace'``.

**Requirements:**

The PALACE Python package (external dependency; see Readme.md).

**Notes:**

Both the local ESO Sky Model and PALACE compute the sky as it would
actually be observed on the ground; FLUX/LINES/DIFFUSE here are the
above-the-atmosphere value (PALACE's own ``isatm=False``), with the
as-observed value in the ``_LCO`` columns (``isatm=True``).  Since ESO's
own LINES column is not currently divided by the transmission (see
EsoSkyObs.py Notes), today PALACE's ``LINES_LCO`` (not ``LINES``) matches
ESO's LINES like-for-like, while PALACE's ``DIFFUSE`` (not
``DIFFUSE_LCO``) matches ESO's DIFFUSE (which *is* divided by the
transmission) -- an inconsistency inherited from ESO's side, not PALACE's.

LINES/DIFFUSE are built from PALACE's own internal line-table/continuum-
table split (calling ``readdata``/``calcscalfac``/``scalelines``/
``scalecont``/``corratmlines``/``corratmcont``/``calclinspec``/
``calccontspec``/``convolvelsf`` directly, stopping short of the final
line+continuum sum), not by summing whole species: PALACE's public
``species=`` selector operates on whole species, and O2 has its own
separate continuum component (``palace_cont.fits``' own header:
``NCONT=3``, ``CHEM3='O2'``, ``VARID3='O2Ac'``) in addition to its line
emission, so a per-species line/continuum classification would silently
fold that continuum into LINES.

``FLUX_LCO`` can come out very slightly *brighter* than ``FLUX`` in
places -- not a bug: PALACE's own ``isatm=True`` scattering correction
includes a van-Rhijn/in-scattering term for the extended airglow layer
that can slightly exceed unit transmission at some zenith angles/
wavelengths (light scattered into the line of sight from the rest of the
sky outweighing light scattered out of it).

If your local ``$ESO_SKY_MODEL`` install's airglow continuum data file
has been patched to use PALACE's own continuum shape (check
``sm_filenames.dat``'s ``acontname`` entry), verify its absolute scaling
carefully before comparing ESO's local-engine DIFFUSE against PALACE's --
a stale legacy scale factor left over from the original (much cruder)
ESO continuum template can inflate the local engine's DIFFUSE relative to
PALACE's by a large factor while leaving the wavelength *shape* similar
(scale and shape errors look very different, which is how this was first
noticed). Diagnosed and fixed in this way on 2026-07-10 for this
project's own ``$ESO_SKY_MODEL`` install: the patched ``palace_cont.dat``
carried its predecessor ``airglow_cont.dat``'s ``scale`` header value
unchanged even though the tabulated continuum was no longer normalized to
1.0 at the model's 0.543 micron reference wavelength, and the corrected
absolute level (informed by comparison with real LVM data, not the
ESO/PALACE ratio alone) needed a further empirical adjustment beyond that
units fix -- see the ``scale`` header value and the backup copies kept
alongside ``palace_cont.dat`` in that installation's ``data/`` directory
for the full history.

**See Also:** the module docstring of ``PalaceObs.py``


.. note::
   SkyCalcObs.py and SkyModelObs.py (the two previously separate
   approaches EsoSkyObs.py unified above) were retired and removed on
   2026-07-11: everything that used them (EsoSkyObs.py itself,
   PalaceObs.py, SkySepESO.py, MakeMoonBase.py) has been migrated to
   EsoSkyObs.py/its ``get_info_las_campanas``.  Use EsoSkyObs.py's
   ``-engine local``/``-engine remote`` in their place.

SkySubPatch.py
--------------

Sky-subtract an lvmCFrame using a sky taken from a patch of the science
field itself, with the sky adjusted separately for every fiber, and write
an lvmSFrame-layout file with each fiber's own sky in its SKY extension.
Still under development.

**Usage**::

    SkySubPatch.py [-h] [-mode groups|center|slit] [-lsf broaden|none]
                   [-nbkg N] [-bkg FILE] [-ngroup N] [-mask FILE]
                   [-np N] [-out ROOT] cframe [cframe ...]

**Arguments:**

cframe
    One or more lvmCFrame FITS files, each processed independently.

**Options:**

-mode M
    Calibration unit (default ``groups``): ``groups`` = non-overlapping
    groups of about ``-ngroup`` neighbouring fibers on the sky, each fiber
    getting an inverse-distance average of its 3 nearest groups'
    calibrations; ``center`` = every fiber calibrated on itself plus its
    ``ngroup``-1 nearest neighbours (slowest); ``slit`` = blocks of
    ``ngroup`` consecutive fiberids within a spectrograph.

-lsf L
    ``broaden`` (default): at each wavelength broaden whichever of the fiber
    and the sky is sharper (the fiber's FLUX, IVAR and LSF are updated
    where the fiber is broadened); ``none``: no LSF matching.

-nbkg N
    Fibers in the background patch (default 20).

-bkg FILE
    Use these fiberids (one per line, or a table with a ``fiberid``
    column) as the background instead of the automatic choice.

-ngroup N
    Fibers per calibration group (default 7: a fiber and its surrounding
    hexagon).

-mask FILE
    Sky-line mask (``palace_make_mask.py`` output; default
    ``data/sky_mask.fits``).

-np N
    Parallel worker processes (default 8).

-out ROOT
    Output root (default ``lvmSFrame-<exposure>.patch`` in the current
    directory; with several inputs ``ROOT_<exp>``).

**Description:**

1. *Background patch.*  Every science fiber's nebular lines (Hα,
   [N II] 6583, [S II] 6716/6731, [O III] 5007, plus Hβ when the Moon is
   below the horizon; never [O II]) and bright sky lines are fitted with
   Gaussians (``lvm_gaussfit.py``'s fitter).  After screening out fibers
   with masked pixels, bright continuum (stars) or anomalous sky-line
   throughput, the patch is the compact group of ``-nbkg`` fibers in one
   spectrograph with the lowest emission that is faint in every scored
   line.  The background is the mean of the patch spectra.

2. *Calibration.*  For each calibration unit (``-mode``), the unit's
   combined spectrum is compared with the background on sky-line pixels
   only -- nebular lines (including [O I] 6300/6364, which can come from
   the source as well as the sky) and the b/r (5750-5810 Å) and r/z
   (7450-7650 Å) arm boundaries, where the flux calibration is
   problematic, are excluded.  Three things are fitted:

   - a wavelength shift (constant in b, quadratic in wavelength in r and z);
   - the relative line-spread function, by two-sided kernel matching with
     ``lsf_kernel.py``;
   - a throughput factor for each arm, after the LSF matching.

3. *Per-fiber sky.*  Each science fiber's sky is throughput × (background
   continuum + background sky lines shifted and, where the background is
   the sharper, broadened).  Where the *fiber* is the sharper, the fiber
   is broadened instead.  Fibers that are not good science fibers (SkyE,
   SkyW, standards, ``fibstatus`` ≠ 0) get the uncorrected background.

The throughput factors are fitted on the sky lines only, but applied to
the whole sky, continuum included -- i.e. the difference is assumed to be
a flat-field-like effect that dims lines and continuum alike.

**Output:**

An lvmSFrame-layout file: FLUX (= the possibly broadened CFrame FLUX
minus SKY), IVAR (including the sky variance), MASK, WAVE, LSF (updated
where a fiber was broadened), SKY, SKY_IVAR, FLUXCAL_*, SLITMAP, plus

- BACKGROUND -- the one-dimensional background spectrum (WAVE, BKG,
  BKG_ERR, BKG_LSF);
- BKGFIBERS -- the patch fibers;
- CALIB -- per fiber: calibration unit, wavelength shift, throughput
  (``thr_b``/``thr_r``/``thr_z``) and the fraction of pixels in which the
  fiber was broadened in each arm.

The PRIMARY header gains ``SSP*`` keywords recording the mode, the
patch's spectrograph, and how the patch was chosen.

**Results so far:** on three Vela exposures (9087, 14964, 16998) the
sky-line residual (rms over the line / line peak) is about 0.010, compared
with about 0.019 for the same patch sky subtracted without per-fiber
adjustments; the photon-noise floor is 0.006-0.008.  An exposure takes
about 2 minutes with 8 processes.  The default ``groups``/``broaden``
setting is the one that has been tested; ``center`` and ``slit`` are
less exercised.

**Caveats:**

- FLUX is emission in *excess* of the patch.  In Vela the patch still
  contains roughly 70-80% of the field-median Hα and 30-60% of the
  field-median [O III] 5007.
- Kernels only broaden, so wherever the patch is broader than a fiber,
  that fiber's spectrum is degraded to the patch's resolution.
- Run ``QualSFrame.py`` on the output and on the DRP SFrame in separate
  directories: its map files are named by exposure number only.

**See Also:** the module docstring of ``SkySubPatch.py``

SkySubPatch.py: Typical Workflow
--------------------------------

1. Sky-subtract one or more CFrames with the default settings::

       SkySubPatch.py lvmCFrame-00016998.fits

   The printed summary gives the patch's spectrograph and, for each
   scored line, the patch's flux as a fraction of the field median -- how
   much source emission is being subtracted from every fiber.

2. Inspect the result: which fibers formed the patch (BKGFIBERS), the
   background spectrum (BACKGROUND), and each fiber's shift, throughput
   and broadening (CALIB).  Throughput maps from CALIB show the smooth,
   flat-field-like pattern the method corrects for.

3. Compare with the DRP's SFrame for the same exposure by running
   ``QualSFrame.py`` on each, in separate directories.  Its sections on
   the line emission in the subtracted sky, the continuum and the
   sky-line residuals use only FLUX, SKY and IVAR, so the two reports
   are directly comparable (see :doc:`data_quality`).
