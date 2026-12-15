ESO and PALACE Sky Model Tools
==============================

This page is part of :doc:`sky_subtraction`.

These tools generate theoretical sky spectra using the ESO Sky Model and
the PALACE airglow model, which can be compared to observed sky spectra
for validation.  See :doc:`sky_models` for an overview of these models
and of the semi-empirical machine-learning approach built on PALACE.
``PalaceObs.py``, the PALACE counterpart of ``EsoSkyObs.py``, is a
development tool (see :doc:`dev_sky_tools`).


EsoSkyObs.py
------------

Generates a predicted sky spectrum for a given RA, Dec, and time using the
real ESO Sky Model.  Unifies two previously separate approaches
(SkyCalcObs.py, SkyModelObs.py) into one script and one output convention;
both of those scripts have since been retired and removed (see note below).

**Usage**::

    EsoSkyObs.py [-h] [-engine local|remote|auto] [-msol flux] [-out root] [-site lco|paranal] [-pres hPa] [-keep_workdir] ra dec time

**Arguments:**

ra, dec
    Sky position in degrees.

time
    Observation time as a date string, MJD, or JD.

**Options:**

-h
    Print help and exit.

-engine local\|remote\|auto
    ``local`` uses the local ``calcskymodel`` binary only, erroring if it
    isn't available; ``remote`` always uses the ESO SkyCalc web service;
    ``auto`` (default) tries local first, falling back to remote only if
    the local model isn't set up.

-msol flux
    Force a specific 10.7 cm solar radio flux instead of looking one up
    from the historical flux table (``GetSolar.py``).

-out root
    Output filename root; default is ``SkyE_<mjd>_<ra>_<dec>``, the same
    naming convention adopted by PalaceObs.py's ``SkyP_`` (see below).

-site lco\|paranal
    Observatory height/pressure physics used by the model (default
    ``lco``).  See Notes below — this is an approximation for comparing
    against PALACE, not a full site swap.

-pres hPa
    Override the site's default pressure (``lco``: 765, ``paranal``: 744
    — see ``SITE_PRESSURE_HPA``).  Local engine only; ignored by
    ``-engine remote`` (``skycalc_cli`` exposes no separate pressure
    parameter).

-keep_workdir
    Debugging switch.  By default, ``calcskymodel``'s/``skycalc_cli``'s
    inputs and outputs live in a fresh, automatically-deleted temporary
    directory per call — concurrency-safe, but nothing survives a run to
    inspect.  ``-keep_workdir`` instead writes them directly into
    ``./config``, ``./data`` (a symlink), and ``./output`` in the current
    directory and leaves them there — exactly where ``calcskymodel``
    itself looks if you ``cd`` there and run it by hand (confirmed from
    the binary itself, which hardcodes those three names and cannot be
    told to use anything else).  **Not concurrency-safe** — only use it
    for one call at a time.

**Output FITS structure:**

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Column
     - Description
   * - ``WAVE``
     - wavelength [Angstrom]
   * - ``FLUX``
     - total sky flux, corrected for atmospheric extinction
   * - ``FLUX_LCO``
     - total sky flux, as actually observed on the ground
   * - ``MOON``
     - scattered moonlight component (extinction-corrected)
   * - ``ZODI``
     - zodiacal light component (extinction-corrected)
   * - ``LINES``
     - airglow emission line component (as modeled, **not**
       extinction-corrected -- see Notes)
   * - ``DIFFUSE``
     - diffuse/residual airglow continuum (extinction-corrected)
   * - ``CONT``
     - MOON + ZODI + DIFFUSE
   * - ``trans``
     - atmospheric transmission

The primary header records ``RA``, ``DEC``, ``OBSTIME``, ``MSOLFLUX``,
``ENGINE`` (``local`` or ``remote`` -- which engine actually produced the
file), and ``SITE`` (``lco`` or ``paranal``).

**Requirements:**

The local engine requires the environment variable ``ESO_SKY_MODEL`` to
point to a working installation of the real ESO Sky Model.  The remote
engine requires ``skycalc_cli`` to be pip-installed, a working
setuptools/pkg_resources in the environment (recent ``setuptools``
releases, roughly >=81, dropped ``pkg_resources`` entirely -- pin
``setuptools<81`` if ``skycalc_cli`` fails with
``ModuleNotFoundError: No module named 'pkg_resources'``), and network
access to eso.org.

**Notes:**

Both engines compute the sky as it would actually be observed on the
ground (after atmospheric extinction).  LVM spectra are normally compared
against the above-the-atmosphere equivalent, so FLUX and the
MOON/ZODI/DIFFUSE/CONT components here are corrected for extinction by
dividing by the transmission; the as-observed value is kept separately in
FLUX_LCO.  LINES is **not** currently divided by the transmission --
inherited unchanged from the original SkyModelObs.py/SkyCalcObs.py code
and never re-examined against the same reasoning FLUX got (airglow
originates at ~90 km and should see the same extinction as everything
else on the way down).  This is a real inconsistency between LINES and
the other components worth revisiting.

``-site paranal`` exists for comparing against PALACE, whose own
atmospheric-physics constants are hardcoded to Cerro Paranal
(``h=2.64 km``, ``p=744 hPa``, not overridable via any public PALACE
parameter -- see PalaceObs.py below).  The two engines handle this
differently: the local engine only changes the observatory height/
pressure physics (``SITE_HEIGHT_KM``/``SITE_PRESSURE_HPA``), keeping the
real LCO observing geometry (alt/az, moon phase/separation) -- the same
mixed real-geometry/Paranal-physics approach PALACE itself uses, so this
is the more directly comparable of the two.  ``-site lco``'s local-engine
default pressure is 765 hPa (nominal LCO barometric pressure, not 744) --
``-pres`` overrides either site's default directly.  The remote engine's
``observatory`` parameter drives both the atmosphere physics *and*
skycalc_cli's own internal moon/sun almanac geometry
(``REMOTE_SITE_NAME``), so ``-site paranal`` there also shifts the
modeled sky to Paranal's real geographic location, not just its altitude
-- a real, different kind of approximation than the local engine's.

**See Also:** :doc:`api/EsoSkyObs/index`


Typical Workflow
----------------

1. Generate a theoretical sky for the observation::

       EsoSkyObs.py 81.5 -66.0 60000.5

2. Compare with observed sky from SKY_EAST or SKY_WEST telescopes
3. Identify discrepancies that may indicate calibration issues


See Also
--------

- :doc:`sky_models` - how the ESO Sky Model, PALACE and the
  semi-empirical machine-learning approach relate to each other
- :doc:`sky_methods` - ``SkySepESO.py`` and ``SkySepPalace.py``, which use
  these models for sky subtraction
- :doc:`api/EsoSkyObs/index` - API documentation
