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

    The output is a table with one row per exposure and version, with
    out_<band> = outer/inner - 1 and mid_<band> = middle/inner - 1 in
    percent, and a printed summary (median and robust sigma per version).

    Options: -h prints this documentation; -root dir sets the redux
    directory (default $SAS_BASE_DIR/sdsswork/lvm/spectro/redux);
    -out whatever sets the output table name (default
    RingSkyFlux_<versions>.txt); -inner, -middle, -outer min max set the
    ring ranges (defaults 1 9, 10 19, 20 25, as in SummarizeRings.py).

    Positional argument: a comma-separated list of DRP versions,
    e.g. 1.2.1,1.3.2,1.3.2fgB.

Primary routines:

    doit

Notes:

    A plane across the IFU is antisymmetric, so it cancels in the ring
    medians; only radial terms are measured.  Stars are not removed, but
    the ring medians are insensitive to them and the continuum is
    subtracted.

    First results (58 local exposures, 261116) are in the Obsidian note
    DRP-Data-Quality-1.3.2, section 261116.

History::

    261116 ksl Coding begun (with Claude), from a scratch check of
        whether the inner/outer ring sky-line differences seen in 1.2.1
        persist in 1.3.2 and in the new twilight-gradient flats.

'''

import os
import sys
import glob
import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import median_filter


BANDS = {'b5577': (5570, 5585), 'rOH': (7240, 7400), 'z8300': (8280, 8480),
         'z9400': (9200, 9600)}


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


def find_cframes(root, ver):
    '''Return a dictionary expnum -> CFrame path for one version.'''
    files = glob.glob(f'{root}/{ver}/*/*/*/lvmCFrame-*.fits')
    return {int(os.path.basename(f)[10:18]): f for f in files}


def measure(fname, rings):
    '''
    Measure outer/inner - 1 and middle/inner - 1 (percent) of the sky-line
    flux in each band of one CFrame.  Returns a dictionary.
    '''
    res = {}
    with fits.open(fname, memmap=True) as h:
        flux = h['FLUX'].data
        wave = h['WAVE'].data
        sm = h['SLITMAP'].data
        sci = (sm['targettype'] == 'science') & (sm['fibstatus'] == 0)
        ring = np.array(sm['ringnum'])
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
    return res


def doit(versions, root='', out_name='', inner=(1, 9), middle=(10, 19), outer=(20, 25)):
    '''
    Description:

        Measure the ring sky-line flux ratios for the exposures common to
        all the versions, write a table and print a summary.

    Notes:

    History:

        261116 ksl Coding begun

    '''
    if root == '':
        root = os.path.join(os.environ['SAS_BASE_DIR'], 'sdsswork/lvm/spectro/redux')
    rings = {'inner': inner, 'middle': middle, 'outer': outer}

    files = {v: find_cframes(root, v) for v in versions}
    common = sorted(set.intersection(*[set(d) for d in files.values()]))
    print(f'{len(common)} exposures common to {versions}')
    if len(common) == 0:
        return

    rows = []
    for expnum in common:
        for v in versions:
            try:
                r = measure(files[v][expnum], rings)
            except Exception as e:
                print(f'Failed on {files[v][expnum]}: {e}')
                continue
            r['expnum'] = expnum
            r['drpver'] = v
            rows.append(r)

    cols = ['expnum', 'drpver'] + [f'{k}_{b}' for b in BANDS for k in ('out', 'mid')]
    xtab = Table(rows=[[r[c] for c in cols] for r in rows], names=cols)
    for c in cols[2:]:
        xtab[c].format = '.3f'

    if out_name == '':
        out_name = 'RingSkyFlux_' + '_'.join(versions) + '.txt'
    xtab.write(out_name, format='ascii.fixed_width_two_line', overwrite=True)
    print(f'Wrote {out_name}')

    print('\nmedian (robust sigma) of outer/inner - 1 [%]; middle/inner - 1 in []')
    print('version     ' + ''.join(f'{b:>24s}' for b in BANDS))
    for v in versions:
        t = xtab[xtab['drpver'] == v]
        out = []
        for b in BANDS:
            o = np.array(t[f'out_{b}'])
            m = np.array(t[f'mid_{b}'])
            rs = 1.4826 * np.nanmedian(np.abs(o - np.nanmedian(o)))
            out.append(f'{np.nanmedian(o):+6.2f} ({rs:4.2f}) [{np.nanmedian(m):+5.2f}]')
        print(f'{v:11s} ' + ''.join(f'{x:>24s}' for x in out))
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

    doit(versions, root=root, out_name=out_name, inner=inner, middle=middle, outer=outer)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
