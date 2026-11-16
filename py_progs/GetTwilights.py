#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Find twilight flat sequences in All_Data.txt, in particular those at K-mirror
angles other than the usual -135 deg, and download their raw frames, or the
master calibrations of selected calibration epochs, from Utah.

Command line usage (if any)::

    usage: GetTwilights.py [-h] [-alldata All_Data.txt] [-after MJD] [-all] -list
           GetTwilights.py [-h] [-alldata All_Data.txt] [-after MJD] -kmirror
           GetTwilights.py [-h] [-alldata All_Data.txt] -range MJD EXPLO EXPHI [-range ...]
           GetTwilights.py [-h] -masters EPOCH [EPOCH ...]

    -list       list the twilight sequences (default: only those not at -135 deg; with
                -all every sequence), one line per sequence, and write them to
                twilight_sequences.txt
    -kmirror    download the raw frames of every twilight sequence not at -135 deg
    -range      download the raw frames of the flats on MJD with EXPLO <= expnum <= EXPHI
                (MJD is the mjd column of All_Data.txt)
    -masters    download the master calibrations stage 1 needs (bias, centroids, lsf,
                model, sigmas, wave, and the twilight flats) of the given calibration epochs
    -after MJD  only sequences on or after MJD
    -alldata    the All_Data.txt file (default ~/Projects/lvm_dq_cal/All_Data.txt)

Description:

    A twilight sequence is a group of at least MIN_SEQ flats on the same night and at
    the same K-mirror angle (consecutive exposures within KM_STEP deg: the K-mirror
    tracks in the morning, and no gap over MAX_GAP minutes) with exposure times from MAX_SHORT s or less up to at least
    MIN_LONG s; this leaves out the 20 s / 150 s dome-flat pairs.

    Raw frames go to the sdss_access tree (LVM_DATA_S, SAS_BASE_DIR) in the raw
    directory named by the SJD (the smjd column), which for evening twilights is mjd+1.
    Files that are already there are skipped.

    -masters fetches only that epoch's directory (sandbox/calib/<epoch>/); unlike
    drp get-calibs it does not refresh the pixel masks or the other shared directories.

Primary routines:

    doit
    find_sequences
    get_raw
    get_masters

Notes:

    Run in the conda environment lvmdrp26 (needs sdss_access).

History:

261115 ksl Coding begun, from get_twilights.py and get_epoch_masters.py of the
           flat-gradient study (K-mirror twilights, issue #268)

'''

import os
import re
import sys

import numpy as np
from astropy.table import Table
from astropy.time import Time

ALLDATA = os.path.expanduser('~/Projects/lvm_dq_cal/All_Data.txt')
CAMS = [f'{c}{s}' for c in 'brz' for s in (1, 2, 3)]
MIN_SEQ = 10
KM_STEP = 1.0
MAX_GAP = 30.0
MAX_SHORT = 5.0
MIN_LONG = 100.0
KINDS_CAM = ['bias', 'centroids', 'lsf', 'model', 'sigmas', 'wave']
KINDS_ARM = ['fiberflat_twilight']


def _usage_from_doc(doc):
    '''__doc__ cut just before the History: line, so that -h stays short'''
    m = re.search(r'^\s*(?:Version\s+)?History:{0,2}\s*$', doc, re.MULTILINE)
    return doc[:m.start()].rstrip() + '\n' if m else doc


def _check_sas_base_dir():
    '''SAS_BASE_DIR must be set and reachable before sdss_access is imported'''
    sas_base_dir = os.environ.get('SAS_BASE_DIR')
    if not sas_base_dir:
        print('Error: SAS_BASE_DIR is not set')
        return False
    if not os.path.isdir(sas_base_dir):
        print('Error: SAS_BASE_DIR=%s is not a directory (drive not mounted?)' % sas_base_dir)
        return False
    return True


def _nanmedian(x):
    '''median of the finite values, NaN (without a warning) if there are none'''
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    return float(np.median(x)) if x.size else np.nan


def read_flats(alldata=ALLDATA):
    '''
    Description:
        The flats of All_Data.txt, with numeric KMirror, exptime and SciTemp
    '''
    xtab = Table.read(alldata, format='ascii.fixed_width_two_line')
    xtab = xtab[xtab['Type'] == 'flat']
    for col in ('KMirror', 'exptime', 'SciTemp', 'Focus'):
        xtab[col] = np.array([float(x) if str(x) not in ('', '--', 'nan') else np.nan
                              for x in xtab[col]], dtype=float)
        xtab[col][xtab[col] == -999] = np.nan     # placeholder for a missing value
    return xtab


def find_sequences(flats, after=0, all_angles=False):
    '''
    Description:
        Splits the flats of each night (mjd), in exposure order, into runs of
        consecutive exposures whose K-mirror angle changes by less than KM_STEP deg
        from one to the next (in the morning the K-mirror tracks, so the angle drifts
        by ~2 deg over a sequence) and with no gap longer than MAX_GAP minutes, and
        keeps the runs that look like twilight
        sequences (see the module docstring).  Returns a table with one row per
        sequence: mjd, smjd, kmirror (median), km_range (max - min), nexp, expnum_lo,
        expnum_hi, exptime_min, exptime_max, scitemp, focus, time_start.
    '''
    rows = []
    sel = flats[(flats['mjd'] >= after) & np.isfinite(flats['KMirror'])]
    for mjd in sorted(set(sel['mjd'])):
        night = sel[sel['mjd'] == mjd]
        night = night[np.argsort(night['expnum'])]
        t = Time([str(x) for x in night['Time']], format='isot').mjd * 24 * 60
        breaks = np.where((np.abs(np.diff(night['KMirror'])) >= KM_STEP) | (np.diff(t) > MAX_GAP))[0] + 1
        for one in np.split(np.arange(len(night)), breaks):
            one = night[one]
            if len(one) < MIN_SEQ or np.min(one['exptime']) > MAX_SHORT or np.max(one['exptime']) < MIN_LONG:
                continue
            km = float(np.median(one['KMirror']))
            if not all_angles and abs(km + 135.0) < 0.5:
                continue
            rows.append([int(mjd), int(np.median(one['smjd'])), km,
                         float(np.max(one['KMirror']) - np.min(one['KMirror'])), len(one),
                         int(np.min(one['expnum'])), int(np.max(one['expnum'])), np.min(one['exptime']),
                         np.max(one['exptime']), _nanmedian(one['SciTemp']), _nanmedian(one['Focus']),
                         min(str(x) for x in one['Time'])])
    names = ['mjd', 'smjd', 'kmirror', 'km_range', 'nexp', 'expnum_lo', 'expnum_hi', 'exptime_min',
             'exptime_max', 'scitemp', 'focus', 'time_start']
    if not rows:
        return Table(names=names)
    return Table(rows=rows, names=names)


def get_raw(flats, ranges):
    '''
    Description:
        Downloads the raw frames (all 9 cameras) of the flats on each (mjd, expnum_lo,
        expnum_hi) in ranges, from the raw directory of their SJD.
    '''
    from sdss_access import Access
    a = Access(release='sdsswork')
    a.remote()
    n = 0
    for mjd, lo, hi in ranges:
        sel = flats[(flats['mjd'] == mjd) & (flats['expnum'] >= lo) & (flats['expnum'] <= hi)]
        for ex, sjd in zip(sel['expnum'], sel['smjd']):
            for cam in CAMS:
                if not os.path.isfile(a.full('lvm_raw', mjd=int(sjd), hemi='s', camspec=cam, expnum=int(ex))):
                    a.add('lvm_raw', mjd=int(sjd), hemi='s', camspec=cam, expnum=int(ex))
                    n += 1
        print('MJD %d: expnum %d-%d, %d flats' % (mjd, lo, hi, len(sel)), flush=True)
    print('%d files to download' % n, flush=True)
    if n:
        a.set_stream()
        a.commit()
    print('done', flush=True)


def get_masters(epochs):
    '''
    Description:
        Downloads the masters stage 1 needs for each calibration epoch
    '''
    from sdss_access import Access
    a = Access(release='sdsswork')
    a.remote()
    for m in epochs:
        for k in KINDS_CAM:
            for cam in CAMS:
                a.add('lvm_calib', kind=k, mjd=str(m), camera=cam)
        for k in KINDS_ARM:
            for arm in 'brz':
                a.add('lvm_calib', kind=k, mjd=str(m), camera=arm)
    a.set_stream()
    a.commit()
    print('done', flush=True)


def doit(mode, alldata=ALLDATA, after=0, all_angles=False, ranges=None, epochs=None):
    '''
    Description:
        Carries out one of the modes list, kmirror, range or masters
    '''
    if mode == 'masters':
        if _check_sas_base_dir():
            get_masters(epochs)
        return
    flats = read_flats(alldata)
    if mode == 'range':
        if _check_sas_base_dir():
            get_raw(flats, ranges)
        return
    seq = find_sequences(flats, after=after, all_angles=all_angles)
    seq['kmirror'].format = '.2f'
    seq['km_range'].format = '.2f'
    seq['scitemp'].format = '.2f'
    seq['focus'].format = '.2f'
    if mode == 'list':
        seq.write('twilight_sequences.txt', format='ascii.fixed_width_two_line', overwrite=True)
        seq.pprint(max_lines=-1, max_width=-1)
        print('%d sequences; written to twilight_sequences.txt' % len(seq))
        return
    if mode == 'kmirror':
        if _check_sas_base_dir():
            get_raw(flats, [(int(r['mjd']), int(r['expnum_lo']), int(r['expnum_hi'])) for r in seq])


def steer(argv):
    '''
    Description:
        Parses the command line and calls doit
    '''
    mode = ''
    alldata = ALLDATA
    after = 0
    all_angles = False
    ranges = []
    epochs = []
    i = 1
    while i < len(argv):
        if argv[i][0:2] == '-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i] == '-list':
            mode = 'list'
        elif argv[i] == '-kmirror':
            mode = 'kmirror'
        elif argv[i] == '-all':
            all_angles = True
        elif argv[i] == '-after':
            i += 1
            after = int(argv[i])
        elif argv[i] == '-alldata':
            i += 1
            alldata = argv[i]
        elif argv[i] == '-range':
            mode = 'range'
            if i + 3 >= len(argv):
                print('GetTwilights: -range needs MJD EXPLO EXPHI')
                return
            ranges.append(tuple(int(x) for x in argv[i + 1:i + 4]))
            i += 3
        elif argv[i] == '-masters':
            mode = 'masters'
            epochs = [int(x) for x in argv[i + 1:]]
            break
        else:
            print('Unknown option :', argv[i])
            return
        i += 1
    if mode == '' or (mode == 'masters' and not epochs):
        print(_usage_from_doc(__doc__))
        return
    doit(mode, alldata=alldata, after=after, all_angles=all_angles, ranges=ranges, epochs=epochs)


# Next lines permit one to run the routine from the command line
if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
