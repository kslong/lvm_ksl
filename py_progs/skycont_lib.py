#!/usr/bin/env python
# coding: utf-8
'''
                    Space Telescope Science Institute

Synopsis:

    Sky-continuum helpers shared by several routines.

Command line usage (if any):

    None; a module imported by other routines.

Description:

    Loads a sky-line mask and puts it on another wavelength grid,
    builds the B-spline (and solar) design matrix of a continuum fit,
    fits a continuum, and gives per-arm statistics of a residual.

Primary routines:

    load_mask, _interp_mask_to_wave, arm_continuum_stats,
    flatten_arm_stats, load_solar, build_design_matrix, fit_continuum

Notes:

    The functions were moved here unchanged from GetSkyCont.py, which now
    imports them from this module, so that routines in py_progs do not
    depend on a development routine.

History::

    261215 ksl Split out of GetSkyCont.py
'''

import numpy as np
from pathlib import Path
from astropy.io import fits
from scipy.interpolate import BSpline, interp1d
from scipy.optimize import nnls


## Vendored 260709; was an external path under /Users/long/Projects/lvm_sky2606/
DEFAULT_SOLAR_FILE = (Path(__file__).resolve().parent.parent / 'data' / 'palace_ref' /
                      'Spectre_HR_LATMOS_Meftah_V1_350_1000nm.txt')


_sky_fits_cache = {}


def _is_sky_file(filename):
    fn = str(filename)
    if fn not in _sky_fits_cache:
        _sky_fits_cache[fn] = fits.open(filename)
    try:
        cols = [c.name.lower() for c in _sky_fits_cache[fn]['DRP_ALL'].columns]
        return 'tel' in cols
    except Exception:
        return False


def load_mask(mask_file):
    '''Load a palace_make_mask.py output and return (wave, mask).

    Parameters
    ----------
    mask_file : str or Path
        FITS file with WAVE and MASK extensions.

    Returns
    -------
    wave : ndarray
        Wavelength array (Angstroms).
    mask : ndarray of bool
        True where the pixel is clean (unaffected by sky lines).
    '''
    hdul = fits.open(mask_file)
    wave = hdul['WAVE'].data.astype(float)
    mask = hdul['MASK'].data.astype(bool)
    hdul.close()
    return wave, mask


def _interp_mask_to_wave(mask_wave, mask_bool, spec_wave):
    '''Resample a boolean mask onto a different wavelength grid (nearest-neighbour).'''
    f = interp1d(mask_wave, mask_bool.astype(float), kind='nearest',
                 bounds_error=False, fill_value=0.0)
    return f(spec_wave) > 0.5


# Spectrograph arm ranges for continuum-quality evaluation (arm_continuum_stats
# below), trimmed to exclude the B/R and R/Z overlap zones (5775-5800 and
# 7520-7570) and the outer edges below 3650 / above 9600.  This is the single
# canonical definition used by SkySub_eval.py and by the individual SkySub*.py
# routines; it is distinct from palace_make_mask.py's ARM_RANGES, which is a
# full-coverage (no-gap) split for a different purpose (PALACE line-model mask
# construction).
ARM_EVAL_RANGES = [
    ('B', 3650.0, 5775.0),
    ('R', 5800.0, 7520.0),
    ('Z', 7570.0, 9600.0),
]


def arm_continuum_stats(wave, resid, clean=None, arm_ranges=ARM_EVAL_RANGES):
    '''
    Per-arm statistics of a continuum-fit residual for a SINGLE spectrum.

    Intended to be called at the point a continuum fit is computed (e.g.
    inside a SkySub*.py one_drp()-style routine) to evaluate, per
    spectrograph arm, how well the fit tracks the true continuum in the
    RAW spectrum -- before any sky-line scaling or subtraction is
    applied.  Restricting to clean (sky-line-free) pixels isolates
    continuum-level residual from sky-line-level residual.

    Parameters
    ----------
    wave : 1-D array (n_wave,)
        Wavelength grid.
    resid : 1-D array (n_wave,)
        Residual, typically flux - continuum, for one spectrum.
    clean : 1-D bool array (n_wave,) or None
        True = sky-line-free pixel.  If None, all pixels in range are used.
    arm_ranges : list of (label, lo, hi), optional
        Evaluation bands; defaults to ARM_EVAL_RANGES (B/R/Z, overlaps
        and outer edges already excluded).

    Returns
    -------
    dict keyed by arm label, each value a dict with keys n, med, nmad,
    rms, skew (n=0 and the rest nan if no clean pixels fall in that
    arm's range) -- always all requested arm labels are present, so
    downstream code can index by a fixed set of keys regardless of
    per-row data availability.
    '''
    wave = np.asarray(wave, dtype=float)
    resid = np.asarray(resid, dtype=float)
    out = {}
    for label, lo, hi in arm_ranges:
        sel = (wave >= lo) & (wave <= hi)
        if clean is not None:
            sel = sel & clean
        vals = resid[sel]
        vals = vals[np.isfinite(vals)]
        if len(vals) < 3:
            out[label] = dict(n=0, med=np.nan, nmad=np.nan, rms=np.nan, skew=np.nan)
            continue
        med  = float(np.median(vals))
        nmad = float(1.4826 * np.median(np.abs(vals - med)))
        rms  = float(np.sqrt(np.mean(vals ** 2)))
        mn, sd = float(np.mean(vals)), float(np.std(vals))
        skew = float(np.mean(((vals - mn) / sd) ** 3)) if sd > 0 else 0.0
        out[label] = dict(n=len(vals), med=med, nmad=nmad, rms=rms, skew=skew)
    return out


def flatten_arm_stats(prefix, stats_by_arm):
    '''
    Flatten an arm_continuum_stats() result into a flat dict of scalar
    columns, named ``<prefix>_<stat>_<arm>`` in lowercase (e.g.
    'sci_med_b', 'sky_rms_z'), ready to accumulate per row and write as
    DRP_ALL columns.

    Parameters
    ----------
    prefix : str
        e.g. 'sci' or 'sky'.
    stats_by_arm : dict
        Output of arm_continuum_stats().

    Returns
    -------
    dict of float, keys '<prefix>_<stat>_<arm_lower>'.
    '''
    out = {}
    for arm_label, st in stats_by_arm.items():
        suffix = arm_label.lower()
        for stat_name in ('med', 'nmad', 'rms', 'skew'):
            out[f'{prefix}_{stat_name}_{suffix}'] = st[stat_name]
    return out


def load_solar(wave_out):
    '''Load and resample the solar spectrum onto wave_out (Angstroms).

    Parameters
    ----------
    wave_out : ndarray
        Target wavelength grid in Angstroms.

    Returns
    -------
    solar : ndarray or None
        Solar flux resampled to wave_out, normalised to unit median.
        Returns None if the solar file is not found.
    '''
    if not DEFAULT_SOLAR_FILE.exists():
        print(f'Warning: solar file not found at {DEFAULT_SOLAR_FILE}; MOON component omitted.')
        return None
    data     = np.loadtxt(DEFAULT_SOLAR_FILE, comments=';')
    wave_sol = data[:, 0] * 10.0   # nm → Angstroms
    flux_sol = data[:, 1]
    f        = interp1d(wave_sol, flux_sol, kind='linear',
                        bounds_error=False, fill_value=0.0)
    solar    = f(wave_out)
    med      = np.nanmedian(solar[solar > 0]) if np.any(solar > 0) else 1.0
    return solar / med


def build_design_matrix(wave, knot_step=100.0, solar=None):
    '''Build a two-component cubic B-spline design matrix.

    Parameters
    ----------
    wave : ndarray
        Wavelength array at which to evaluate the basis functions.
    knot_step : float
        Knot spacing in Angstroms.
    solar : ndarray or None
        Solar spectrum (same length as wave).  If given, a second block of
        columns equal to solar * B-spline_basis is appended for the MOON
        component.  If None only the DIFFUSE block is built.

    Returns
    -------
    A : ndarray, shape (len(wave), n_cols)
        Full design matrix.  n_cols = n_basis (DIFFUSE only) or 2*n_basis (with MOON).
    n_basis : int
        Number of columns in each component block.
    '''
    wmin, wmax = wave[0], wave[-1]
    k     = 3
    t_int = np.arange(wmin + knot_step, wmax, knot_step)
    t     = np.r_[[wmin] * (k + 1), t_int, [wmax] * (k + 1)]
    n_b   = len(t) - k - 1

    A_plain = np.zeros((len(wave), n_b), dtype=float)
    for i in range(n_b):
        c = np.zeros(n_b)
        c[i] = 1.0
        A_plain[:, i] = np.nan_to_num(BSpline(t, c, k, extrapolate=False)(wave))

    if solar is not None:
        A_moon = A_plain * solar[:, np.newaxis]
        return np.hstack([A_plain, A_moon]), n_b
    return A_plain, n_b


def fit_continuum(flux, clean, A, n_b):
    '''Fit and decompose continuum for a single sky spectrum.

    Parameters
    ----------
    flux : ndarray
        Observed sky spectrum (N_pix,).
    clean : ndarray of bool
        True at pixels included in the fit.
    A : ndarray, shape (N_pix, n_cols)
        Pre-built design matrix from build_design_matrix.
    n_b : int
        Number of plain B-spline columns (first block = DIFFUSE).

    Returns
    -------
    cont : ndarray
        Total fitted continuum (DIFFUSE + MOON) at all wavelengths.
    diffuse : ndarray
        Smooth diffuse component (plain B-splines).
    moon : ndarray
        Moon/zodi component (solar x B-splines).  Zero array when A has only one block.
    coef : ndarray
        Non-negative NNLS coefficients.
    n_clean : int
        Number of clean pixels used in the fit.
    '''
    coef, _  = nnls(A[clean, :], flux[clean])
    diffuse  = A[:, :n_b] @ coef[:n_b]
    moon     = (A[:, n_b:] @ coef[n_b:]) if A.shape[1] > n_b else np.zeros_like(diffuse)
    cont     = diffuse + moon
    return cont, diffuse, moon, coef, int(clean.sum())
