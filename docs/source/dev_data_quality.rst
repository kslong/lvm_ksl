Development Tools: Data Quality
===============================

This page is part of :doc:`dev_tools`.  The routines on it are in
``py_dev/`` (``RingSkyFlux.py``, ``GetTwilights.py``, ``TwilightFlats.py``,
``check_sky_positions.py``).

Instrument Flatness
-------------------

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

**See Also:** the module docstring of ``RingSkyFlux.py``, :doc:`summarize` (``SummarizeRings.py``)

Twilight Flats: GetTwilights.py and TwilightFlats.py
----------------------------------------------------

Tools for remaking and measuring the twilight flats themselves, e.g. to
see whether the instrument gradient is in the twilights, and at K-mirror
angles other than the usual -135 deg.

``GetTwilights.py`` finds twilight sequences in ``All_Data.txt`` (at
least a few flats on one night at one K-mirror angle, with short and
long exposures, which leaves out the dome-flat pairs) and downloads from
Utah their raw frames, or the master calibrations that stage 1 needs for
selected calibration epochs.

**Command line usage**::

    GetTwilights.py [-alldata All_Data.txt] [-after MJD] [-all] -list
    GetTwilights.py [-alldata All_Data.txt] [-after MJD] -kmirror
    GetTwilights.py [-alldata All_Data.txt] -range MJD EXPLO EXPHI [-range ...]
    GetTwilights.py -masters EPOCH [EPOCH ...]

``TwilightFlats.py`` makes twilight fiber flats with the current lvmdrp
in a separate version tree (``LVMDRP_VERSION``), so the released
calibrations are not touched: the per-exposure flats of whole nights
(for measuring the twilight gradients), or stage 1 (the master twilight
flats) of calibration epochs.  It calls ``create_twilight_fiberflats``
directly, because ``drp calibrations fiberflats`` does not pass the
calibration epochs.

**Command line usage**::

    TwilightFlats.py -link EPOCH [EPOCH ...]          # set up the tree first
    TwilightFlats.py [-dry] -night MJD EPOCH
    TwilightFlats.py [-np 4] -nights nights.txt
    TwilightFlats.py [-dry] -epoch EPOCH [EPOCH ...]

The per-exposure flats are then measured with ``drp calibrations
qa-twilights --trends``.

**See Also:** the module docstrings of ``GetTwilights.py`` and ``TwilightFlats.py``

Sky Telescope Pointing
----------------------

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
