Sky-Line Masks and Sky Spectra
==============================

This page is part of :doc:`sky_subtraction`.

These tools support the development of improved sky subtraction by identifying
sky-line-free wavelength windows for continuum fitting and by assembling
stacked sky spectra from the LVM sky telescopes.  Together they are intended
to characterise the sky background well enough to constrain physical models
of the airglow emission.  What the PALACE-based decomposition used here
fits, and how its versions differ, is described in :doc:`sky_models`.
Fitting the sky continuum (``GetSkyCont.py``) and decomposing sky spectra
(``XSkySepIvan.py``) are development tools, described in
:doc:`dev_sky_tools`.


palace_make_mask.py
-------------------

Builds a sky-line contamination mask across the full LVM wavelength range
(3600-9800 Å) using the PALACE (Paranal Airglow Line And Continuum Emission,
Noll et al. 2024) sky emission model.  Four components are rendered onto the
LVM wavelength grid: OH vibrational-rotational bands, OI recombination lines,
atomic forbidden/permitted lines (NaI, KI, [NI], OI), and the O2 A-band.
Each component is normalised to its own peak before summing so that no single
family dominates the mask.  The combined model is scaled to the observed sky
spectrum via a least-squares fit to bright OH pixels in the Z arm, and pixels
where the predicted contamination exceeds a user-specified threshold are
flagged as unusable for continuum fitting.

**Usage**::

    palace_make_mask.py fits_file [palace_dir] [--threshold T] [--plot] ...

**Arguments:**

fits_file
    LVM XCframe FITS file (provides WAVE, sky spectrum, and LSF).

palace_dir
    Path to the ``palace/PMD`` directory containing the PALACE data files.
    Optional; defaults to the vendored copy at
    ``data/palace_ref/palace/PMD`` (computed relative to
    ``palace_make_mask.py``'s own location), so it only needs to be given
    to point at a different PMD installation.

**Key options:**

--threshold T
    Contamination threshold in FACTOR-scaled flux units.  Lower values give a
    stricter mask.  Default is 0.01 (= 1×10⁻¹⁶ erg s⁻¹ cm⁻² Å⁻¹ with the
    default FACTOR of 10¹⁴).  The tradeoff between mask strictness and the
    number of clean pixels available for continuum fitting is the primary
    tuning parameter.  This threshold constrains only the modelled PALACE
    sky *line* flux (OH + OI + atomic + O2, summed and scaled to the
    observed sky) — it says nothing about the real observed continuum
    level, S/N, or local brightness, and applies as one fixed absolute
    flux value across the whole 3600–9800 Å range regardless of arm.

--plot
    Display the diagnostic plot interactively (it is always saved as a PNG).

--line-output PATH
    Output path for the strong-sky-line list (default ``<stem>_lines.txt``).
    See Output below.

**Console report:**

For each of the B, R, and Z arms (and an ``ALL`` row for the full range),
prints total pixel count, clean pixel count and percentage, number of
distinct clean windows, and the threshold expressed as a physical flux
value (``threshold / factor``, erg s⁻¹ cm⁻² Å⁻¹) — the same value in every
row since one global threshold applies everywhere, shown per arm so it's
visible alongside each arm's clean fraction. As a reference point, the Z
(NIR) arm is dominated by the OH airglow forest densely enough that even a
threshold 20× looser than the 0.01 default (0.2, i.e. 2×10⁻¹⁵ erg s⁻¹
cm⁻² Å⁻¹) still leaves under half the Z arm flagged clean.

**Output:**

A FITS file (``<stem>_mask.fits``) containing:

- ``WAVE`` — wavelength array (Å)
- ``SKY`` — median observed sky spectrum (FACTOR-scaled)
- ``CONTINUUM`` — sky spectrum with contaminated pixels set to NaN
- ``MASK`` — boolean mask (1 = clean, 0 = contaminated)

A PNG diagnostic plot (``<stem>_mask.png``) showing all three
spectrograph arms on a log flux scale with the PALACE model, threshold line,
the full sky spectrum, and the clean continuum pixels highlighted.

An ascii table (``<stem>_lines.txt``, ``--line-output`` to change the path)
listing strong sky lines as *named positions* rather than a pixel mask.  For
each PALACE line group already used to build the mask (OH grouped by
(v_upper, N_upper, F_upper), OI recombination grouped by reffeat, atomic
lines grouped by feat -- e.g. NaI0589, OI0558, KI0770 -- and the O2 A-band
as one group), the group's single brightest transition is kept if the
combined, scaled contamination model exceeds the same ``--threshold`` used
for the mask.  Columns: ``Wave_air``, ``LineID``, ``Component``, ``Ampl``,
written as ``ascii.fixed_width_two_line``.  Because it uses the same
threshold as the mask, in the Z arm this list can run to several hundred
entries (mostly OH); it is intended as a per-line reference for judging
whether a spectral feature might be a sky-subtraction residual, not as a
short curated list. See :doc:`spectrum_plots` (PlotSpecI.py's
``-sky_lines``/``-sky_lines_file``) for how this file is meant to be used
-- it overlays these positions as unlabeled tick marks, distinct from the
labeled scientific line list.

GetSky_from_CFrame_sum.py
-------------------------

Inventories which sky fields have been observed in an XCframe summary file
and, optionally, extracts all sky spectra for a chosen field into a single
FITS file for stacking or modelling.

LVM records both an east (SKY_EAST) and west (SKY_WEST) sky telescope
pointing for each science exposure.  The DRP_ALL table inside an XCframe
summary file lists the field names in the ``skye_name`` and ``skyw_name``
columns.  This program has two operating modes:

*Summary mode* (no source name given): counts how many times each sky field
appears across both sky telescopes, prints the top N entries sorted by
observation count, and writes the full count table to
``sky_summary_<stem>.fits``.

*Extraction mode* (source name given): selects all rows where the field name
matches, extracts the corresponding spectra from SKY_EAST and SKY_WEST,
merges paired metadata columns (``skye_ra``/``skyw_ra`` → ``ra``, etc.) into
single columns for the relevant telescope, removes science-pointing columns,
and writes the result to ``Sky_<source_name>.fits``.

**Usage**::

    # Inventory sky fields
    GetSky_from_CFrame_sum.py fits_file

    # Extract spectra for one field
    GetSky_from_CFrame_sum.py fits_file source_name [--output PATH]

**Output (extraction mode):**

A FITS file containing:

- ``WAVE`` — wavelength array (Å)
- ``FLUX`` — sky spectra, shape (N_obs, N_pix), one row per observation
- ``DRP_ALL`` — metadata table with merged sky columns and a ``tel`` column
  indicating which sky telescope (SKY_EAST or SKY_WEST) each row came from

Typical Workflow
----------------

1. Build a palace line mask for the field::

       palace_make_mask.py XCframe_file.fits

2. Collect sky spectra from repeated observations of the field::

       GetSky_from_CFrame_sum.py XCframe_file.fits Sky_WHAM_south_08

The continuum of the collected sky spectra can then be fitted with the
development tool ``GetSkyCont.py`` (see :doc:`dev_sky_tools`).


See Also
--------

- :doc:`sky_models` - the PALACE-based decomposition used by
  ``XSkySepIvan.py``
- :doc:`dev_sky_tools` - continuum fits and sky decomposition
  (development tools)
- :doc:`sky_methods` - sky-subtraction methods that use the mask from
  this page
- :doc:`api/palace_make_mask/index` - API documentation
- :doc:`api/GetSky_from_CFrame_sum/index` - API documentation
