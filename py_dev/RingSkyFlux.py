#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Measure the sky-line flux in the outer and middle rings of the IFU relative
to the inner ring, from lvmCFrames, for one or more DRP versions.  Used to
look for radial (edge-of-field) flux variations, which a flat-field plane
cannot produce or remove.

Command line usage (if any):

    usage: RingSkyFlux.py [-h] [-root dir] [-out whatever]
                          [-inner 1 9] [-middle 10 19] [-outer 20 25]
                          [-mjd mjd1 mjd2] [-every N] [-np N]
                          ver1[,ver2,...]

Description:

    For each lvmCFrame found under root/ver/tilegrp/tileid/mjd for every version
    given, and for the exposures common to all the versions, the script
    measures the sky-line flux of each good science fiber (fibstatus 0)
    in four bands (b 5577, r OH 7240-7400, z 8280-8480, z 9200-9600).
    The line flux is the sum, over the sky-line pixels, of the flux minus
    a running-median (41 pixel) continuum.  The sky-line pixels are those
    above the 75th percentile of the exposure's median science spectrum
    in the band.  The value for a ring set is the median over its fibers.

    The main result is rad_<band>: a fit of the per-fiber line flux of
    each exposure by a plane plus a radial term (c3 * r^2), with stars
    clipped at 4 sigma, given as the % change from the centre to the edge
    of the IFU (97th percentile of r); gx_<band>, gy_<band> are the fitted
    plane in % per 10 mm.  The table (one row per exposure and version)
    also has the ring medians, out_<band> = outer/inner - 1 and
    mid_<band> = middle/inner - 1 in percent.  The printed summary is the
    median of rad_<band> per version.

    Options: -h prints this documentation; -root dir sets the redux
    directory (default $SAS_BASE_DIR/sdsswork/lvm/spectro/redux);
    -out whatever sets the output table name (default
    RingSkyFlux_<versions>.txt); -inner, -middle, -outer min max set the
    ring ranges (defaults 1 9, 10 19, 20 25, as in SummarizeRings.py);
    -mjd mjd1 mjd2 keeps only the nights mjd1 <= mjd <= mjd2; -every N
    keeps every Nth of the common exposures (in exposure order); -np N
    measures the exposures with N processes (default 1).

    The table also has, per exposure, the night (mjd), the exposure time,
    the telescope focus (TESCIFO), the lab temperature (LABTEMP)
    (NaN where absent), and R_<band>: the radial term of a second fit,
    in log and with one factor per spectrograph,
        ln L = a_s + (gx x + gy y)/1000 + (R/100) r^2/7.4^2,
    i.e. the % change from the centre to r = 7.4 mm, as used for the
    radial (B5) analysis of the flats.

    Positional argument: a comma-separated list of DRP versions,
    e.g. 1.2.1,1.3.2,1.3.2fgB.

Primary routines:

    doit

Notes:

    Use rad_<band>, not the ring medians, to compare versions.  The ring
    medians are biased when a large plane is present (as in 1.3.2, about
    5 % per 10 mm), and the bias changes with the plane, which made the
    twilight-gradient flats look as if they added a radial term in z
    when they do not.

    First results (58 local exposures, 261116) are in the Obsidian note
    DRP-Data-Quality-1.3.2, section 261116.

History::

    261116 ksl Coding begun (with Claude), from a scratch check of
        whether the inner/outer ring sky-line differences seen in 1.2.1
        persist in 1.3.2 and in the new twilight-gradient flats.
    261116 ksl Added the plane + radial fit (radial_fit, rad_/gx_/gy_
        columns) and made it the printed summary; the ring medians are
        biased by a large plane.

'''

import os
import sys
import glob
import numpy as np
from multiprocessing import Pool
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import median_filter


BANDS = {'b5577': (5570, 5585), 'rOH': (7240, 7400), 'z8300': (8280, 8480),
         'z9400': (9200, 9600)}
RE = 7.4    # mm, the radius at which R_<band> is given
HDR = {'exptime': 'EXPTIME', 'focus': 'TESCIFO', 'labtemp': 'LABTEMP'}


def _usage_from_doc(doc):
    '''Return the usage section of the module docstring.'''
    lines = doc.split('\n')
    out = []
    keep = False
    for line in lines:
        if line.strip().startswith('Command line usage'):
            keep = True
            continue
        if keep and line.strip().startswith('Description'):
            break
        if keep:
            out.append(line)
    return '\n'.join(out)


def find_cframes(root, ver, mjd_range=None):
    '''Return a dictionary expnum -> CFrame path for one version,
    for the nights in mjd_range (mjd1, mjd2) if given.'''
    if mjd_range is None:
        files = glob.glob(f'{root}/{ver}/*/*/*/lvmCFrame-*.fits')
    else:
        files = []
        for d in glob.glob(f'{root}/{ver}/*/*/*'):
            night = os.path.basename(d)
            if night.isdigit() and mjd_range[0] <= int(night) <= mjd_range[1]:
                files += glob.glob(f'{d}/lvmCFrame-*.fits')
    return {int(os.path.basename(f)[10:18]): f for f in files}


def _header_value(hdr, key):
    try:
        return float(hdr[key])
    except (KeyError, TypeError, ValueError):
        return np.nan


def measure(fname, rings):
    '''
    Measure outer/inner - 1 and middle/inner - 1 (percent) of the sky-line
    flux in each band of one CFrame.  Returns a dictionary.
    '''
    res = {}
    with fits.open(fname, memmap=True) as h:
        for k, key in HDR.items():
            res[k] = _header_value(h[0].header, key)
        flux = h['FLUX'].data
        wave = h['WAVE'].data
        sm = h['SLITMAP'].data
        sci = (sm['targettype'] == 'science') & (sm['fibstatus'] == 0)
        ring = np.array(sm['ringnum'])
        x = np.array(sm['xpmm'], dtype=float)
        y = np.array(sm['ypmm'], dtype=float)
        spec = np.array(sm['spectrographid'])
        for name, (lo, hi) in BANDS.items():
            s = slice(np.searchsorted(wave, lo - 30), np.searchsorted(wave, hi + 30))
            w = wave[s]
            f = np.array(flux[:, s], dtype=float)
            f = f - median_filter(np.nan_to_num(f), size=(1, 41))
            inb = (w >= lo) & (w <= hi)
            med = np.nanmedian(f[sci], axis=0)
            line = inb & (med > np.nanpercentile(med[inb], 75))
            lf = np.nansum(np.where(line, f, 0.0), axis=1)
            lf[~sci] = np.nan
            vals = {}
            for key, (rmin, rmax) in rings.items():
                vals[key] = np.nanmedian(lf[(ring >= rmin) & (ring <= rmax)])
            res[f'out_{name}'] = 100 * (vals['outer'] / vals['inner'] - 1)
            res[f'mid_{name}'] = 100 * (vals['middle'] / vals['inner'] - 1)
            res[f'rad_{name}'], res[f'gx_{name}'], res[f'gy_{name}'] = radial_fit(lf, x, y, sci)
            res[f'R_{name}'] = radial_fit_log(lf, x, y, spec, sci)
    return res


def radial_fit_log(lf, x, y, spec, sci, nsig=4.0, niter=4):
    '''
    Fit ln lf = a_s + (gx x + gy y)/1000 + (R/100) r^2/RE^2, with one
    constant a_s per spectrograph, to the good science fibers, clipping
    outliers (stars) at nsig robust sigma.  Returns R, the % change from
    the centre to r = RE.
    '''
    g = sci & np.isfinite(lf) & (lf > 0)
    if g.sum() < 50:
        return np.nan
    lv = np.log(np.where(g, lf, 1.0))
    r2 = (x ** 2 + y ** 2) / RE ** 2
    A = np.column_stack([(spec == k).astype(float) for k in (1, 2, 3)]
                        + [x / 1000, y / 1000, r2 / 100])
    keep = np.array([A[g, k].sum() > 0 for k in range(3)] + [True] * 3)
    A = A[:, keep]
    for _ in range(niter):
        c, *_ = np.linalg.lstsq(A[g], lv[g], rcond=None)
        resid = lv - A @ c
        sig = 1.4826 * np.median(np.abs(resid[g]))
        g = g & (np.abs(resid) < nsig * sig)
    return c[-1]


def _measure_one(args):
    '''Measure one (expnum, version, file, rings); for the process pool.'''
    expnum, v, fname, rings = args
    try:
        r = measure(fname, rings)
    except Exception as e:
        print(f'Failed on {fname}: {e}', flush=True)
        return None
    r['expnum'] = expnum
    r['drpver'] = v
    r['mjd'] = int(os.path.basename(os.path.dirname(fname)))
    return r


def radial_fit(lf, x, y, sci, nsig=4.0, niter=3):
    '''
    Fit lf = c0 + c1*x + c2*y + c3*(r^2 - <r^2>) to the good science fibers,
    clipping outliers (stars) at nsig robust sigma.  Returns the radial term
    as the % change from the centre to the IFU edge (97th percentile of r),
    and the plane gx, gy in % per 10 mm.
    '''
    r2 = x ** 2 + y ** 2
    r2m = np.nanmean(r2[sci])
    g = sci & np.isfinite(lf) & (lf > 0)
    if g.sum() < 50:
        return np.nan, np.nan, np.nan
    for _ in range(niter):
        A = np.vstack([np.ones(g.sum()), x[g], y[g], r2[g] - r2m]).T
        c, *_ = np.linalg.lstsq(A, lf[g], rcond=None)
        resid = lf - (c[0] + c[1] * x + c[2] * y + c[3] * (r2 - r2m))
        sig = 1.4826 * np.nanmedian(np.abs(resid[g]))
        g = g & (np.abs(resid) < nsig * sig)
    rmax2 = np.percentile(r2[sci], 97)
    return 100 * c[3] * rmax2 / c[0], 1000 * c[1] / c[0], 1000 * c[2] / c[0]


def doit(versions, root='', out_name='', inner=(1, 9), middle=(10, 19), outer=(20, 25),
         mjd_range=None, every=1, nproc=1):
    '''
    Description:

        Measure the ring sky-line flux ratios for the exposures common to
        all the versions, write a table and print a summary.

    Notes:

    History:

        261116 ksl Coding begun
        261201 ksl Added mjd_range, every, nproc and the extra columns

    '''
    if root == '':
        root = os.path.join(os.environ['SAS_BASE_DIR'], 'sdsswork/lvm/spectro/redux')
    rings = {'inner': inner, 'middle': middle, 'outer': outer}

    files = {v: find_cframes(root, v, mjd_range) for v in versions}
    common = sorted(set.intersection(*[set(d) for d in files.values()]))
    print(f'{len(common)} exposures common to {versions}')
    common = common[::every]
    if every > 1:
        print(f'keeping every {every}th: {len(common)} exposures')
    if len(common) == 0:
        return

    tasks = [(expnum, v, files[v][expnum], rings) for expnum in common for v in versions]
    if nproc > 1:
        with Pool(nproc) as pool:
            rows = pool.map(_measure_one, tasks, chunksize=4)
    else:
        rows = [_measure_one(t) for t in tasks]
    rows = [r for r in rows if r is not None]
    if len(rows) == 0:
        print('No exposures measured')
        return

    cols = ['expnum', 'drpver', 'mjd'] + list(HDR) + [f'{k}_{b}' for b in BANDS
                                                     for k in ('rad', 'R', 'gx', 'gy', 'out', 'mid')]
    xtab = Table(rows=[[r[c] for c in cols] for r in rows], names=cols)
    for c in cols[3:]:
        xtab[c].format = '.3f'

    if out_name == '':
        out_name = 'RingSkyFlux_' + '_'.join(versions) + '.txt'
    xtab.write(out_name, format='ascii.fixed_width_two_line', overwrite=True)
    print(f'Wrote {out_name}')

    print('\nradial term (plane + r^2 fit), edge minus centre [%]: '
          'median (error of the median)')
    print('version     ' + ''.join(f'{b:>18s}' for b in BANDS))
    for v in versions:
        t = xtab[xtab['drpver'] == v]
        out = []
        for b in BANDS:
            q = np.array(t[f'rad_{b}'])
            q = q[np.isfinite(q)]
            err = 1.2533 * 1.4826 * np.median(np.abs(q - np.median(q))) / np.sqrt(len(q))
            out.append(f'{np.median(q):+6.2f} ({err:.2f})')
        print(f'{v:11s} ' + ''.join(f'{x:>18s}' for x in out))
    return xtab


def steer(argv):
    '''
    RingSkyFlux.py ver1[,ver2,...]
    '''
    root = ''
    out_name = ''
    versions = []
    inner = (1, 9)
    middle = (10, 19)
    outer = (20, 25)
    mjd_range = None
    every = 1
    nproc = 1

    i = 1
    while i < len(argv):
        if argv[i][:2] == '-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i] == '-root':
            i += 1
            root = argv[i]
        elif argv[i] == '-out':
            i += 1
            out_name = argv[i]
        elif argv[i] == '-mjd':
            mjd_range = (int(argv[i + 1]), int(argv[i + 2]))
            i += 2
        elif argv[i] == '-every':
            i += 1
            every = int(argv[i])
        elif argv[i] == '-np':
            i += 1
            nproc = int(argv[i])
        elif argv[i] in ('-inner', '-middle', '-outer'):
            key = argv[i]
            rr = (int(argv[i + 1]), int(argv[i + 2]))
            i += 2
            if key == '-inner':
                inner = rr
            elif key == '-middle':
                middle = rr
            else:
                outer = rr
        elif argv[i][0] == '-':
            print('Unknown option : ', argv[i])
            return
        else:
            versions = argv[i].split(',')
        i += 1

    if len(versions) == 0:
        print(_usage_from_doc(__doc__))
        return

    doit(versions, root=root, out_name=out_name, inner=inner, middle=middle, outer=outer,
         mjd_range=mjd_range, every=every, nproc=nproc)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
