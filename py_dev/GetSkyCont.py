#!/usr/bin/env python
# coding: utf-8
'''
                    Space Telescope Science Institute

Synopsis:

    Fit a smooth continuum to LVM sky spectra using a two-component B-spline
    design matrix, restricting the fit to wavelength regions unaffected by sky
    emission lines.  Operates independently of the lvmsky and lvmdrp packages.

Command line usage (if any):

    # Sky-file mode (auto-detected from file content):
    usage: GetSkyCont.py sky_file.fits -mask mask.fits [row_no ...] [-delta N]

    # XCframe / XSFrame summary file mode:
    usage: GetSkyCont.py xframe.fits ext -mask mask.fits [row_no ...] [-delta N]

    Arguments:

    sky_file.fits  Sky_<name>.fits from GetSky_from_CFrame_sum.py; all spectra processed if no row numbers are given.
    xframe.fits    an XCframe or XSFrame summary FITS file.
    ext            FITS extension for the spectrum (FLUX, SKY_EAST, SKY_WEST, ...).
    row_no         zero or more 0-based row indices; if omitted all rows are processed (subject to -delta).

    Options::

    -h             print this help and exit
    -mask file     (required) palace_mask FITS file from palace_make_mask.py (MASK extension: 1=clean 0=line-affected).
    -delta N       process every N-th row (0, N, 2N, ...) instead of all; ignored when explicit row numbers are given.
    -kstep N       B-spline knot spacing in Angstroms (default 100).
    -out outroot   set the output filename root.

Description:

    Builds a two-component cubic B-spline design matrix spanning the full LVM
    wavelength range with knots every kstep Angstroms (default 100 A, giving
    ~66 basis functions per component):

    DIFFUSE component: plain B-spline basis functions.  These absorb smooth
    diffuse airglow emission (HO2, FeO, scattered light) whose spectral shape
    is not described by the solar spectrum.

    MOON component: the same B-spline basis functions each multiplied
    pointwise by a rebinned solar spectrum.  The Fraunhofer absorption
    structure is fixed; the B-spline envelope adjusts the colour and
    amplitude to fit the Moon-reflected and zodiacal-light continuum.

    The design matrix is evaluated only at pixels flagged as clean by the
    palace_make_mask.py mask (MASK=1).  Non-negative least squares (scipy
    nnls) enforces positive component amplitudes.  The fitted components are
    then evaluated at all wavelengths so both interpolate smoothly across
    masked line regions.

    The residual FLUX - CONT = FLUX - MOON - DIFFUSE isolates line emission
    free of continuum bias and is saved for subsequent line fitting.

Primary routines:

    build_design_matrix  construct the two-component B-spline design matrix.
    fit_continuum        fit and decompose continuum for one spectrum.
    process_skyfile      batch process a Sky_<name>.fits file.
    process_many         batch process an XCframe/XSFrame file.

Notes:

    The solar spectrum is read from
    /Users/long/Projects/lvm_sky2606/skysub_ivan/Spectre_HR_LATMOS_Meftah_V1_350_1000nm.txt
    (wavelengths in nm, converted to Angstroms internally).  If the file is
    absent the MOON component is omitted and CONT = DIFFUSE only; a warning
    is printed.

    Output FITS extensions: PRIMARY, WAVE, FLUX, CONT, MOON, DIFFUSE, RESID, MASK, DRP_ALL.
    Default output name: <stem>_cont.fits or <stem>_<ext>_cont.fits.

History::

    260628  ksl  Written; solar component optional.
    260628  ksl  Solar made default; MOON and DIFFUSE always written as separate extensions.
    260706  ksl  Added ARM_EVAL_RANGES and arm_continuum_stats(): a shared,
                 per-spectrum per-arm continuum-fit-residual evaluator, so
                 SkySubOrig.py/SkySubDev1.py/SkySepESO.py can each record
                 continuum-fit quality (against the raw, pre-subtraction
                 science and sky spectra) in their own DRP_ALL, without
                 duplicating the arm-band definitions or the stats math.
    260913  ksl  Replaced the hand-maintained _USAGE string (missing -h)
                 with _usage_from_doc(__doc__).
'''

import sys
import re
import numpy as np
from pathlib import Path
from astropy.io import fits
from astropy.table import Table
from scipy.interpolate import BSpline, interp1d
from scipy.optimize import nnls


from skycont_lib import (DEFAULT_SOLAR_FILE, _sky_fits_cache, _is_sky_file, load_mask, _interp_mask_to_wave, ARM_EVAL_RANGES, arm_continuum_stats, flatten_arm_stats, load_solar, build_design_matrix, fit_continuum)


def _usage_from_doc(doc):
    '''
    __doc__ truncated just before a line consisting of "History:" (or
    "History::"/"Version History" -- whitespace/colon-insensitive), so
    -h stays short even as that section grows -- without hand-
    duplicating the Synopsis/Options text in a second string.  Anchored
    to a whole line (not a bare substring search) so it can't misfire on
    "History:" appearing mid-sentence, and returns doc unchanged if no
    such line is present.
    '''
    m = re.search(r'^\s*(?:Version\s+)?History:{0,2}\s*$', doc, re.MULTILINE)
    return doc[:m.start()].rstrip() + '\n' if m else doc


_USAGE = _usage_from_doc(__doc__)

_xcframe_fits   = None


# ──────────────────────────────────────────────────────────────
# File-type detection
# ──────────────────────────────────────────────────────────────



# ──────────────────────────────────────────────────────────────
# Mask and solar loading
# ──────────────────────────────────────────────────────────────













# ──────────────────────────────────────────────────────────────
# Design matrix and fitting
# ──────────────────────────────────────────────────────────────





# ──────────────────────────────────────────────────────────────
# Spectrum I/O
# ──────────────────────────────────────────────────────────────

def _read_sky_row(filename, row):
    fn = str(filename)
    if fn not in _sky_fits_cache:
        _sky_fits_cache[fn] = fits.open(filename)
    hdul = _sky_fits_cache[fn]
    return (hdul['WAVE'].data.astype(float),
            hdul['FLUX'].data[row].astype(float))


def _read_xcframe_row(filename, row, ext):
    global _xcframe_fits
    if _xcframe_fits is None:
        _xcframe_fits = fits.open(filename)
    return (_xcframe_fits['WAVE'].data.astype(float),
            _xcframe_fits[ext].data[row].astype(float))


# ──────────────────────────────────────────────────────────────
# Batch processing
# ──────────────────────────────────────────────────────────────

def _rows_to_process(n_total, rows, delta):
    if rows is not None:
        return list(rows)
    if delta is not None:
        return list(range(0, n_total, int(delta)))
    return list(range(n_total))


def _write_output(outfile, wave, flux_arr, cont_arr, moon_arr, diffuse_arr,
                  resid_arr, clean_pixels, qtab, hdr):
    hdu_list = [
        fits.PrimaryHDU(header=hdr),
        fits.ImageHDU(data=wave.astype(np.float32),          name='WAVE'),
        fits.ImageHDU(data=flux_arr.astype(np.float32),      name='FLUX'),
        fits.ImageHDU(data=cont_arr.astype(np.float32),      name='CONT'),
        fits.ImageHDU(data=moon_arr.astype(np.float32),      name='MOON'),
        fits.ImageHDU(data=diffuse_arr.astype(np.float32),   name='DIFFUSE'),
        fits.ImageHDU(data=resid_arr.astype(np.float32),     name='RESID'),
        fits.ImageHDU(data=clean_pixels.astype(np.uint8),    name='MASK'),
        fits.BinTableHDU(qtab,                                name='DRP_ALL'),
    ]
    fits.HDUList(hdu_list).writeto(outfile, overwrite=True)
    print(f'Wrote {outfile}')


def _get_wave(filename, ext=None):
    '''Return the wavelength array from an open file cache.'''
    if ext is not None:
        global _xcframe_fits
        if _xcframe_fits is None:
            _xcframe_fits = fits.open(filename)
        return _xcframe_fits['WAVE'].data.astype(float)
    fn = str(filename)
    if fn not in _sky_fits_cache:
        _sky_fits_cache[fn] = fits.open(filename)
    return _sky_fits_cache[fn]['WAVE'].data.astype(float)


def process_skyfile(filename, rows=None, delta=None, mask_wave=None, mask_arr=None,
                    knot_step=100.0, outroot=''):
    '''Fit continuum to spectra in a Sky_<name>.fits file.

    Parameters
    ----------
    filename : str or Path
        Sky file from GetSky_from_CFrame_sum.py.
    rows : list of int or None
        Explicit row indices; None means all (or every delta-th).
    delta : int or None
        Row stride; ignored if rows is not None.
    mask_wave : ndarray or None
    mask_arr : ndarray of bool or None
        Boolean mask (True=clean); None means all pixels.
    knot_step : float
    outroot : str
    '''
    fn = str(filename)
    if fn not in _sky_fits_cache:
        _sky_fits_cache[fn] = fits.open(filename)
    hdul    = _sky_fits_cache[fn]
    wave    = hdul['WAVE'].data.astype(float)
    n_total = hdul['FLUX'].data.shape[0]
    xtab    = Table(hdul['DRP_ALL'].data)

    rlist = _rows_to_process(n_total, rows, delta)

    clean = (_interp_mask_to_wave(mask_wave, mask_arr, wave)
             if mask_wave is not None else np.ones(len(wave), dtype=bool))
    print(f'Clean pixels: {clean.sum()} / {len(wave)}')

    solar   = load_solar(wave)
    A, n_b  = build_design_matrix(wave, knot_step=knot_step, solar=solar)
    print(f'Design matrix: {A.shape[1]} columns ({n_b} diffuse + {A.shape[1]-n_b} moon)')

    flux_list, cont_list, moon_list, diff_list, resid_list, n_clean_list = \
        [], [], [], [], [], []

    for i, row in enumerate(rlist):
        _, flux = _read_sky_row(filename, row)
        cont, diffuse, moon, _, n_cl = fit_continuum(flux, clean, A, n_b)
        flux_list.append(flux)
        cont_list.append(cont)
        moon_list.append(moon)
        diff_list.append(diffuse)
        resid_list.append(flux - cont)
        n_clean_list.append(n_cl)
        if (i + 1) % 10 == 0 or (i + 1) == len(rlist):
            print(f'Processed {i + 1}/{len(rlist)} (row {row})')

    qtab            = xtab[rlist].copy()
    qtab['row']     = rlist
    qtab['n_clean'] = n_clean_list

    if outroot == '':
        outroot = f'{Path(filename).stem}_cont'

    hdr = fits.Header()
    hdr['INPUT']  = str(filename)
    hdr['N_PROC'] = len(rlist)
    hdr['KSTEP']  = knot_step
    hdr['SOLAR']  = solar is not None
    if delta is not None:
        hdr['DELTA'] = delta

    _write_output(f'{outroot}.fits', wave,
                  np.array(flux_list), np.array(cont_list),
                  np.array(moon_list), np.array(diff_list),
                  np.array(resid_list), clean, qtab, hdr)


def process_many(filename, ext, rows=None, delta=None, mask_wave=None, mask_arr=None,
                 knot_step=100.0, outroot=''):
    '''Fit continuum to rows of an XCframe/XSFrame file.

    Parameters
    ----------
    filename : str or Path
    ext : str
        FITS extension name (e.g. SKY_EAST).
    rows : list of int or None
    delta : int or None
    mask_wave : ndarray or None
    mask_arr : ndarray of bool or None
    knot_step : float
    outroot : str
    '''
    global _xcframe_fits
    if _xcframe_fits is None:
        _xcframe_fits = fits.open(filename)
    wave    = _xcframe_fits['WAVE'].data.astype(float)
    n_total = _xcframe_fits[ext].data.shape[0]
    xtab    = Table(_xcframe_fits['DRP_ALL'].data)

    rlist = _rows_to_process(n_total, rows, delta)

    clean = (_interp_mask_to_wave(mask_wave, mask_arr, wave)
             if mask_wave is not None else np.ones(len(wave), dtype=bool))
    print(f'Clean pixels: {clean.sum()} / {len(wave)}')

    solar   = load_solar(wave)
    A, n_b  = build_design_matrix(wave, knot_step=knot_step, solar=solar)
    print(f'Design matrix: {A.shape[1]} columns ({n_b} diffuse + {A.shape[1]-n_b} moon)')

    flux_list, cont_list, moon_list, diff_list, resid_list, n_clean_list = \
        [], [], [], [], [], []

    for i, row in enumerate(rlist):
        _, flux = _read_xcframe_row(filename, row, ext)
        cont, diffuse, moon, _, n_cl = fit_continuum(flux, clean, A, n_b)
        flux_list.append(flux)
        cont_list.append(cont)
        moon_list.append(moon)
        diff_list.append(diffuse)
        resid_list.append(flux - cont)
        n_clean_list.append(n_cl)
        if (i + 1) % 10 == 0 or (i + 1) == len(rlist):
            print(f'Processed {i + 1}/{len(rlist)} (row {row})')

    qtab            = xtab[rlist].copy()
    qtab['row']     = rlist
    qtab['n_clean'] = n_clean_list

    if outroot == '':
        outroot = f'{Path(filename).stem}_{ext}_cont'

    hdr = fits.Header()
    hdr['INPUT']  = str(filename)
    hdr['EXT']    = ext
    hdr['N_PROC'] = len(rlist)
    hdr['KSTEP']  = knot_step
    hdr['SOLAR']  = solar is not None
    if delta is not None:
        hdr['DELTA'] = delta

    _write_output(f'{outroot}.fits', wave,
                  np.array(flux_list), np.array(cont_list),
                  np.array(moon_list), np.array(diff_list),
                  np.array(resid_list), clean, qtab, hdr)


# ──────────────────────────────────────────────────────────────
# Command-line interface
# ──────────────────────────────────────────────────────────────

def steer(argv):
    filename        = ''
    ext             = ''
    mask_file       = ''
    outroot         = ''
    delta           = None
    knot_step       = 100.0
    positional_ints = []

    i = 1
    while i < len(argv):
        if argv[i][:2] == '-h':
            print(_USAGE)
            return
        elif argv[i] == '-mask':
            i += 1
            mask_file = argv[i]
        elif argv[i] == '-out':
            i += 1
            outroot = argv[i]
        elif argv[i] == '-delta':
            i += 1
            delta = int(argv[i])
        elif argv[i] == '-kstep':
            i += 1
            knot_step = float(argv[i])
        elif argv[i][0] == '-':
            print('Error: cannot parse command line:', argv)
            return
        elif filename == '':
            filename = argv[i]
        elif ext == '' and not argv[i].lstrip('-').isdigit():
            ext = argv[i]
        elif argv[i].lstrip('-').isdigit():
            positional_ints.append(int(argv[i]))
        else:
            print('Error: cannot parse command line:', argv)
            return
        i += 1

    if not filename:
        print(_USAGE)
        return

    if not mask_file:
        print('Error: -mask mask.fits is required.')
        print(_USAGE)
        return

    mask_wave, mask_arr = load_mask(mask_file)
    print(f'Loaded mask: {mask_arr.sum()} / {len(mask_arr)} clean pixels')

    rows = positional_ints if positional_ints else None

    sky_mode    = (ext == '') and _is_sky_file(filename)
    xcframe_mode = (ext != '')

    if not sky_mode and not xcframe_mode:
        print('Error: specify a FITS extension name (e.g. SKY_EAST) for XCframe files.')
        print(_USAGE)
        return

    if sky_mode:
        process_skyfile(filename, rows=rows, delta=delta,
                        mask_wave=mask_wave, mask_arr=mask_arr,
                        knot_step=knot_step, outroot=outroot)
    else:
        process_many(filename, ext, rows=rows, delta=delta,
                     mask_wave=mask_wave, mask_arr=mask_arr,
                     knot_step=knot_step, outroot=outroot)


if __name__ == '__main__':
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(_USAGE)
