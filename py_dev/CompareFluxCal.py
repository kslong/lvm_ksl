#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Compare the flux calibration of two reductions of the same exposures: the
sensitivities in their drpall files, the agreement of the SCI and STD methods,
the calibrated fluxes of exposures whose CFrames exist in both, and (when the
drpall has them) the spectrograph factors the sky fibers see.

Command line usage (if any)::

    usage: CompareFluxCal.py [-h] [-ref_redux DIR] [-new_redux DIR] [-out ROOT] NEW_DRPALL REF_DRPALL

    NEW_DRPALL   drpall (.h5 or .fits) of the reduction to test, e.g. a pass-2 drpall
    REF_DRPALL   drpall of the reference reduction, e.g. drpall-1.3.2.fits
    -new_redux   redux/<version> directory of the new reduction, to compare CFrame fluxes
    -ref_redux   redux/<version> directory of the reference reduction
    -out         root name of the output files (default: CompareFluxCal)

Description:

    The exposures in both drpall files are matched by expnum. Then:

    1.  For each method (STD, MOD, SCI) and band (b, r, z), the ratio new/ref of the
        mean sensitivity of each exposure: median, 16 and 84 percentiles, and the
        median per night. A ratio away from 1 is not by itself a flux error: the
        sensitivity is in electrons per unit flux, so anything that changes the
        counts (gains, the normalisation of the flats) changes it by the same
        factor and cancels in the calibrated flux.
    2.  The SCI/STD sensitivity ratio of each exposure in each reduction: median and
        robust sigma (0.741 x IQR). The scatter measures how well the field stars
        in the science IFU and the standard stars agree, which depends on the flat
        field of the science fibers relative to the standard fibers.
    3.  With -new_redux and -ref_redux: for the exposures whose lvmCFrame exists in
        both, the ratio new/ref of the calibrated flux, median over the good fibers
        of each telescope (Sci, SkyE, SkyW, Spec) of the median flux in a wide window
        of each band (b 4200-5400, r 6000-7400, z 7700-9000 A). This is the direct
        check that the flux scale agrees.
    4.  If the new drpall has the skyplane_* columns (lvmdrp branch
        bug268_twilight_only, sdss/lvmdrp#281): per calibration epoch, the median
        spectrograph factors f1-f3 of the science IFU and of the SkyE and SkyW IFUs,
        with their robust sigma. After a correction that applies the science factors
        to every fiber, what the sky fibers still show is the error of that
        correction for them.

    Outputs: ROOT_sens.txt (one row per matched exposure), ROOT_cframe.txt (item 3),
    ROOT_summary.txt (everything printed).

Primary routines:

    doit

Notes:

    Calibration epochs for item 4 come from $LVMCORE_DIR/calibrations/
    calibration-epochs.yaml; without it each night is its own group.

    Exposures with a non-positive or missing sensitivity are left out of the
    statistics for that method and band.

History:

261128 ksl Coding begun, for decision A5 (twilight-only flats, sdss/lvmdrp#281):
           the flux calibration and sky-fiber checks of the two-epoch test against 1.3.2

'''

import glob
import os
import sys

import numpy as np
import pandas as pd
import yaml
from astropy.io import fits
from astropy.table import Table

METHODS = ['std', 'mod', 'sci']
BANDS = 'brz'
WINDOWS = {'b': (4200, 5400), 'r': (6000, 7400), 'z': (7700, 9000)}
TELESCOPES = ['Sci', 'SkyE', 'SkyW', 'Spec']


def read_drpall(filename):
    '''
    Description:
        Reads a drpall file (.h5 or .fits) into a pandas DataFrame, with byte
        strings decoded
    '''
    if filename.endswith('.h5'):
        d = pd.read_hdf(filename)
    else:
        d = Table.read(filename).to_pandas()
    for col in d.columns:
        if d[col].dtype == object and len(d) and isinstance(d[col].iloc[0], bytes):
            d[col] = d[col].str.decode('utf-8')
    return d.drop_duplicates(subset='expnum', keep='last')


def get_epochs():
    '''
    Description:
        Returns the sorted start MJDs of the calibration epochs in lvmcore,
        or None if the file can't be read
    '''
    try:
        fname = os.path.join(os.environ['LVMCORE_DIR'], 'calibrations', 'calibration-epochs.yaml')
        with open(fname) as f:
            content = yaml.safe_load(f)
    except (KeyError, OSError):
        return None
    if isinstance(content, dict) and 'epochs' in content:
        content = content['epochs']
    return sorted(int(k) for k in content)


def robust(x):
    '''
    Description:
        Median and robust sigma (0.741 x IQR) of the finite values of x
    '''
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan, np.nan, 0
    q25, q50, q75 = np.percentile(x, [25, 50, 75])
    return q50, 0.741 * (q75 - q25), len(x)


def compare_sens(m, out):
    '''
    Description:
        Items 1 and 2: sensitivity ratios new/ref, and SCI/STD in each reduction
    '''
    out.append('1. Sensitivity ratio new/ref, per exposure')
    out.append('%-4s %-2s %5s %8s %8s %8s' % ('meth', 'bd', 'n', 'median', 'p16', 'p84'))
    for meth in METHODS:
        for b in BANDS:
            c = '%s_mean_sen%s' % (meth, b)
            new, ref = m[c + '_new'], m[c + '_ref']
            r = (new / ref)[(new > 0) & (ref > 0)]
            m['ratio_' + c] = new / ref
            if len(r):
                p50, p16, p84 = np.nanpercentile(r, [50, 16, 84])
                out.append('%-4s %-2s %5d %8.4f %8.4f %8.4f' % (meth, b, len(r), p50, p16, p84))
    out.append('')
    out.append('   STD ratio new/ref, median per night')
    out.append('   %6s %4s %8s %8s %8s' % ('mjd', 'n', 'b', 'r', 'z'))
    for mjd, g in m.groupby('mjd_new'):
        vals = [np.nanmedian(g['ratio_std_mean_sen%s' % b]) for b in BANDS]
        out.append('   %6d %4d %8.4f %8.4f %8.4f' % (mjd, len(g), *vals))
    out.append('')
    out.append('2. SCI/STD sensitivity per exposure: median, robust sigma')
    out.append('%-2s %-4s %5s %8s %8s' % ('bd', 'red', 'n', 'median', 'rsigma'))
    for b in BANDS:
        for lab in ['ref', 'new']:
            sci, std = m['sci_mean_sen%s_%s' % (b, lab)], m['std_mean_sen%s_%s' % (b, lab)]
            x = (sci / std)[(sci > 0) & (std > 0)]
            med, sig, n = robust(x)
            out.append('%-2s %-4s %5d %8.4f %8.4f' % (b, lab, n, med, sig))
    out.append('')


def find_cframe(redux, expnum):
    '''
    Description:
        Returns the path of the lvmCFrame of an exposure in a redux directory, or None
    '''
    found = glob.glob(os.path.join(redux, '*', '*', '*', 'lvmCFrame-%08d.fits' % expnum))
    return found[0] if found else None


def band_flux(fname):
    '''
    Description:
        Median over the good fibers of each telescope of the median flux in each
        band window, as {(telescope, band): value}, plus the slitmap status
    '''
    with fits.open(fname) as h:
        wave = h['WAVE'].data
        flux = h['FLUX'].data
        slitmap = h['SLITMAP'].data
    per_fiber = {}
    for b, (w0, w1) in WINDOWS.items():
        k = (wave > w0) & (wave < w1)
        per_fiber[b] = np.nanmedian(flux[:, k], axis=1)
    return per_fiber, slitmap


def compare_cframes(m, new_redux, ref_redux, root, out):
    '''
    Description:
        Item 3: calibrated flux new/ref for exposures whose CFrames exist in both
    '''
    rows = []
    for expnum in m['expnum']:
        f_new, f_ref = find_cframe(new_redux, expnum), find_cframe(ref_redux, expnum)
        if f_new is None or f_ref is None:
            continue
        pf_new, sm_new = band_flux(f_new)
        pf_ref, sm_ref = band_flux(f_ref)
        for tel in TELESCOPES:
            sel = (sm_new['telescope'] == tel) & (sm_new['fibstatus'] == 0) & (sm_ref['fibstatus'] == 0)
            row = {'expnum': expnum, 'telescope': tel, 'nfib': int(sel.sum())}
            for b in BANDS:
                a, r = pf_new[b][sel], pf_ref[b][sel]
                ok = np.isfinite(a) & np.isfinite(r) & (r > 0)
                row['flux_ratio_' + b] = np.median(a[ok] / r[ok]) if ok.sum() else np.nan
            rows.append(row)
    out.append('3. Calibrated flux new/ref, median over good fibers (CFrames in both)')
    if not rows:
        out.append('   no exposure has a CFrame in both redux directories')
        out.append('')
        return
    xtab = Table(rows=rows)
    for b in BANDS:
        xtab['flux_ratio_' + b].format = '.4f'
    xtab.write(root + '_cframe.txt', format='ascii.fixed_width_two_line', overwrite=True)
    out.append('   %d exposures' % len(set(xtab['expnum'])))
    out.append('   %-5s %8s %8s %8s %8s' % ('tel', 'b', 'r', 'z', 'worst'))
    for tel in TELESCOPES:
        t = xtab[xtab['telescope'] == tel]
        meds = [np.nanmedian(t['flux_ratio_' + b]) for b in BANDS]
        worst = np.nanmax(np.abs(np.array([list(t['flux_ratio_' + b]) for b in BANDS]) - 1))
        out.append('   %-5s %8.4f %8.4f %8.4f %8.4f' % (tel, *meds, worst))
    out.append('')


def compare_sky_factors(d, out):
    '''
    Description:
        Item 4: spectrograph factors of the science and sky IFUs per calibration epoch
    '''
    if 'skyplane_skye_b_f1' not in d:
        return
    epochs = get_epochs()
    if epochs is None:
        group = d['mjd']
    else:
        starts = np.array(epochs)
        group = d['mjd'].map(lambda x: starts[starts <= x].max() if (starts <= x).any() else x)
    out.append('4. Spectrograph factors f1/f2/f3 (new reduction), median and robust sigma per epoch')
    for ep, g in d.groupby(group):
        for b in BANDS:
            parts = []
            for src in ['', 'skye_', 'skyw_']:
                cols = ['skyplane_%s%s_f%d' % (src, b, i) for i in (1, 2, 3)]
                v = g[cols].to_numpy(float)
                v = v[np.isfinite(v).all(axis=1)]
                if len(v) == 0:
                    parts.append('%-4s n=0' % (src[:-1] or 'sci'))
                    continue
                med = np.median(v, axis=0)
                sig = 0.741 * (np.percentile(v, 75, axis=0) - np.percentile(v, 25, axis=0))
                parts.append('%-4s %.4f %.4f %.4f (%.4f %.4f %.4f)' % ((src[:-1] or 'sci'), *med, *sig))
            out.append('   %d %s n=%-4d %s' % (ep, b, len(g), ' | '.join(parts)))
    out.append('')


def doit(new_drpall, ref_drpall, new_redux=None, ref_redux=None, root='CompareFluxCal'):
    '''
    Description:
        Compares the flux calibration of two reductions and writes the tables

    Notes:
        See the module docstring for what is compared

    History:
        261128 ksl Coding begun
    '''
    new = read_drpall(new_drpall)
    ref = read_drpall(ref_drpall)
    m = new.add_suffix('_new').merge(ref.add_suffix('_ref'), left_on='expnum_new', right_on='expnum_ref')
    m['expnum'] = m['expnum_new']
    out = ['CompareFluxCal: new %s (%d rows), ref %s (%d rows), %d matched' %
           (new_drpall, len(new), ref_drpall, len(ref), len(m)), '']
    if len(m) == 0:
        print('\n'.join(out))
        return
    compare_sens(m, out)
    if new_redux and ref_redux:
        compare_cframes(m, new_redux, ref_redux, root, out)
    compare_sky_factors(new[new['expnum'].isin(m['expnum'])], out)

    cols = ['expnum', 'mjd_new'] + ['ratio_%s_mean_sen%s' % (meth, b) for meth in METHODS for b in BANDS]
    xtab = Table.from_pandas(m[cols].rename(columns={'mjd_new': 'mjd'}))
    for c in xtab.colnames[2:]:
        xtab[c].format = '.4f'
    xtab.write(root + '_sens.txt', format='ascii.fixed_width_two_line', overwrite=True)
    with open(root + '_summary.txt', 'w') as f:
        f.write('\n'.join(out) + '\n')
    print('\n'.join(out))


def steer(argv):
    '''
    Description:
        Parses the command line and calls doit
    '''
    new_redux = None
    ref_redux = None
    root = 'CompareFluxCal'
    words = []
    i = 1
    while i < len(argv):
        if argv[i][0:2] == '-h':
            print(__doc__)
            return
        elif argv[i] == '-new_redux':
            i += 1
            new_redux = argv[i]
        elif argv[i] == '-ref_redux':
            i += 1
            ref_redux = argv[i]
        elif argv[i] == '-out':
            i += 1
            root = argv[i]
        elif argv[i][0] == '-':
            print('Error: unknown switch %s' % argv[i])
            return
        else:
            words.append(argv[i])
        i += 1
    if len(words) != 2:
        print(__doc__)
        return
    doit(words[0], words[1], new_redux=new_redux, ref_redux=ref_redux, root=root)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
