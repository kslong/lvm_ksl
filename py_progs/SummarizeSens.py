#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Create a summary of the flux-calibration sensitivity curves of many
exposures: one row per exposure, for each method (MOD, STD, SCI) the mean
sensitivity curve and its rms, as stored in the FLUXCAL_MOD, FLUXCAL_STD
and FLUXCAL_SCI tables of the CFrames, plus a table with the drpall row
and the flux-calibration header values of the exposure.

Command line usage (if any):

    usage: SummarizeSens [-h] [-out file_out] [-ver drp_ver] [-drp_all FILE]
                         [-emin 0] [-bin 5] [-np 1] [exp_start exp_stop delta]

Description:

    The sensitivity tables are on the joined b/r/z wavelength grid of the
    CFrame (0.5 A). Only those tables, WAVE and the primary header are read,
    not the spectra, so a CFrame costs little to read.

    Images (exposures x wavelength, float32): MOD_MEAN, MOD_RMS, STD_MEAN,
    STD_RMS, SCI_MEAN, SCI_RMS, in erg / (ct cm2), averaged in wavelength
    bins of -bin A (default 5; 0 keeps the 0.5 A grid). The MOD curve is the
    one stored, without telluric absorption: apply_fluxcal divides it by the
    telluric transmission of each exposure (PWV_MED, SCIAM) before applying
    it, and that version is not saved.

    Table 'drp_all': the drpall row of each exposure (as SummarizeCframe
    reads it) and, added here:
      nstar_mod, nstar_std, nstar_sci: stars with a sensitivity curve
      fluxcal_cf: FLUXCAL of the CFrame (it is the z channel's)
      fluxcal_b, fluxcal_r, fluxcal_z: FLUXCAL of each FFrame (MISSING
          if the FFrame is not there)
      fallback_b, fallback_r, fallback_z: the fallbacks apply_fluxcal
          recorded in that FFrame's COMMENT cards ('+'-joined; see REASONS)
      sciam, pwv_med, and {mod,std,sci}_sen{m,r}_{b,r,z} from the header

    Options: -h prints this help and quits; -out file_out changes the output
    file name; -ver drp_ver the DRP version whose CFrames are read (default
    1.3.2); -drp_all FILE reads this drpall table instead of the one of
    -ver; its locations are moved to -ver's redux directory, so that the
    drpall of one version can list the exposures of another; -emin the
    minimum exposure time (default 0, all); -bin the bin width in A;
    -np the number of processes reading CFrames (default 1).

    Positional arguments (optional): exp_start, exp_stop and delta select
    every delta-th exposure between two exposure numbers; without them
    every exposure of the drpall is read.

Primary routines:

    doit

Notes:

    Exposures without a CFrame are left out (their number is printed).

History::

    261220 ksl Coding begun
'''

import os
import re
import sys
import warnings
from multiprocessing import Pool

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from SummarizeCframe import _usage_from_doc, find_top, read_drpall, select

METHODS = ('MOD', 'STD', 'SCI')
CHANNELS = 'brz'

# what apply_fluxcal writes as COMMENT cards when a channel falls back (1.3.2 on); searched in all the
# COMMENT text joined, because fits splits a long comment over several cards. nan_std and few_std are
# written by the STD and the MOD blocks alike.
REASONS = {
    'nan_std': 'all standard star sensitivities are <=0 or NaN, falling back to SCI',
    'few_std': 'less than 8 good standard fibers, falling back',
    'nan_sci': "all field star sensitivities are zero or NaN, can't calibrate",
    'late_std_to_sci': 'standard calibration has average sensitivity > 1e-12, falling back',
    'late_sci_to_std': 'science field calibration has average sensitivity > 1e-12, falling back',
    'none': 'yield unreliable average sensitivity, skipping flux calibration',
}


def cframe_path(topdir, location, drp_ver):
    '''
    The CFrame of a drpall location, in the redux directory of drp_ver
    '''
    loc = re.sub(r'spectro/redux/[^/]+/', 'spectro/redux/%s/' % drp_ver, location)
    return os.path.join(topdir, loc.replace('lvmSFrame', 'lvmCFrame'))


def bin_curve(curve, nbin):
    '''
    Average a curve in groups of nbin points (the incomplete last group is dropped)
    '''
    if nbin <= 1:
        return curve
    n = len(curve) // nbin
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)   # bins that are all NaN give NaN
        return np.nanmean(curve[:n * nbin].reshape(n, nbin), axis=1)


def fframe_info(cframe):
    '''
    FLUXCAL and the recorded fallbacks of the three FFrames next to a CFrame
    '''
    out = {}
    for ch in CHANNELS:
        p = cframe.replace('lvmCFrame-', 'lvmFFrame-%s-' % ch)
        if not os.path.isfile(p):
            out['fluxcal_%s' % ch], out['fallback_%s' % ch] = 'MISSING', ''
            continue
        h = fits.getheader(p, 0)
        text = ''.join(str(c) for c in h.get('COMMENT', [])).replace(' ', '')
        out['fluxcal_%s' % ch] = str(h.get('FLUXCAL', 'NOKEY'))
        out['fallback_%s' % ch] = '+'.join(k for k, s in REASONS.items() if s.replace(' ', '') in text)
    return out


def read_one(args):
    '''
    The binned mean and rms curves of each method, and the header values, of one CFrame
    '''
    cframe, nbin = args
    try:
        with fits.open(cframe, memmap=True) as hdul:
            hdr = hdul[0].header
            wave = np.array(hdul['WAVE'].data, dtype=np.float64)
            curves, info = {}, {}
            for m in METHODS:
                t = hdul['FLUXCAL_%s' % m].data
                stars = [n for n in t.columns.names if n not in ('mean', 'rms')]
                info['nstar_%s' % m.lower()] = int(sum(bool(np.isfinite(t[n]).any() and (t[n] != 0).any())
                                                       for n in stars))
                curves['%s_MEAN' % m] = bin_curve(np.array(t['mean'], dtype=np.float64), nbin)
                curves['%s_RMS' % m] = bin_curve(np.array(t['rms'], dtype=np.float64), nbin)
    except Exception as err:  # noqa: BLE001 -- one bad file must not stop the summary
        print('Error: could not read %s: %s' % (cframe, err))
        return None
    info['fluxcal_cf'] = str(hdr.get('FLUXCAL', 'NOKEY'))
    info['sciam'] = float(hdr.get('SCIAM', np.nan))
    info['pwv_med'] = float(hdr.get('PWV_MED', np.nan))
    for m in METHODS:
        for k in 'MR':
            for ch in CHANNELS:
                v = hdr.get('%sSEN%s%s' % (m, k, ch.upper()))
                info['%s_sen%s_%s' % (m.lower(), k.lower(), ch)] = float(v) if v is not None else np.nan
    info.update(fframe_info(cframe))
    return bin_curve(wave, nbin), curves, info


def make_summary(xtab, topdir, drp_ver, outfile, bin_width=5., nproc=1, header_info=None):
    files = [cframe_path(topdir, str(loc).strip(), drp_ver) for loc in xtab['location']]
    have = [i for i, f in enumerate(files) if os.path.isfile(f)]
    print('There are %d CFrames to read; %d exposures of the drpall have none' %
          (len(have), len(files) - len(have)))
    if not have:
        print('Warning: no CFrames found')
        return
    nbin = max(1, int(round(bin_width / 0.5))) if bin_width > 0 else 1
    jobs = [(files[i], nbin) for i in have]
    if nproc > 1:
        with Pool(nproc) as pool:
            results = pool.map(read_one, jobs, chunksize=20)
    else:
        results = []
        for j, job in enumerate(jobs):
            results.append(read_one(job))
            if j % 100 == 0:
                print('Finished %d of %d' % (j, len(jobs)))

    good = [k for k, r in enumerate(results) if r is not None]
    print('Read %d CFrames; %d could not be read' % (len(good), len(results) - len(good)))
    if not good:
        return
    wave = np.array(results[good[0]][0], dtype=np.float32)
    xtab = xtab[[have[k] for k in good]]
    for col in results[good[0]][2]:
        xtab[col] = [results[k][2][col] for k in good]

    hdu0 = fits.PrimaryHDU(data=None)
    hdu0.header['Title'] = 'Sensitivity_Summary'
    hdu0.header['ROUTINE'] = ('SummarizeSens', 'Script that produced this file')
    hdu0.header['DRPVER'] = (drp_ver, 'DRP version of the CFrames read')
    hdu0.header['BINWIDTH'] = (nbin * 0.5, 'Wavelength bin width (A)')
    hdu0.header['NEXP'] = (len(good), 'Exposures summarized')
    hdu0.header['UNIT'] = ('erg / (ct cm2)', 'Unit of the sensitivity curves')
    for k, v in (header_info or {}).items():
        hdu0.header[k] = v
    hdus = [hdu0, fits.ImageHDU(data=wave, name='WAVE')]

    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [1, 1]
    wcs.wcs.crval = [float(wave[0]), 0]
    wcs.wcs.cdelt = [nbin * 0.5, 1]
    wcs.wcs.ctype = ['WAVE', 'LINE']
    for name in ('MOD_MEAN', 'MOD_RMS', 'STD_MEAN', 'STD_RMS', 'SCI_MEAN', 'SCI_RMS'):
        img = np.array([results[k][1][name] for k in good], dtype=np.float32)
        hdu = fits.ImageHDU(data=img, name=name)
        hdu.header.update(wcs.to_header())
        hdus.append(hdu)
    hdus.append(fits.BinTableHDU(Table(xtab), name='drp_all'))

    if outfile.count('.fits') == 0:
        outfile = outfile + '.fits'
    fits.HDUList(hdus).writeto(outfile, overwrite=True)
    print('Wrote results to %s (%d exposures x %d wavelengths)' % (outfile, len(good), len(wave)))


def doit(exp_start=-1, exp_stop=-1, delta=1, exp_min=0., out_name='', drp_ver='1.3.2', drp_all='',
         bin_width=5., nproc=1):
    xtop = find_top()
    xtab = read_drpall(drp_all, drp_ver)
    if len(xtab) == 0:
        return
    if exp_start >= 0 and exp_stop >= 0:
        xtab = select(xtab, exp_start, exp_stop, delta, exp_min)
    elif exp_min > 0:
        xtab = xtab[xtab['exptime'] >= exp_min]
    if out_name == '':
        rng = '%d_%d_%d' % (exp_start, exp_stop, delta) if exp_start >= 0 else 'all'
        out_name = 'XSens_%s_%s_bin%g.fits' % (drp_ver, rng, bin_width)
    info = {'DRPALL': (os.path.basename(drp_all) if drp_all else 'drpall-%s.fits' % drp_ver, 'drpall read'),
            'EMIN': (exp_min, 'Minimum exposure time (s)'),
            'EXPSTART': (exp_start, 'First exposure number selected (-1: all)'),
            'EXPSTOP': (exp_stop, 'Last exposure number selected (-1: all)'),
            'DELTA': (delta, 'Exposure-number stride')}
    make_summary(xtab, xtop, drp_ver, out_name, bin_width=bin_width, nproc=nproc, header_info=info)


def steer(argv):
    '''
    SummarizeSens [exp_start exp_stop delta]
    '''
    exp_start = -1
    exp_stop = -1
    delta = -1
    exp_min = 0
    out_name = ''
    ver = '1.3.2'
    drp_all = ''
    bin_width = 5.
    nproc = 1

    i = 1
    while i < len(argv):
        if argv[i][:2] == '-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i] == '-emin':
            i += 1
            exp_min = float(argv[i])
        elif argv[i] == '-ver':
            i += 1
            ver = argv[i]
        elif argv[i] == '-drp_all':
            i += 1
            drp_all = argv[i]
        elif argv[i] == '-out':
            i += 1
            out_name = argv[i]
        elif argv[i] == '-bin':
            i += 1
            bin_width = float(argv[i])
        elif argv[i] == '-np':
            i += 1
            nproc = int(argv[i])
        elif argv[i][0] == '-':
            print('Unknown option : ', argv)
            return
        elif exp_start < 0:
            exp_start = int(argv[i])
        elif exp_stop < 0:
            exp_stop = int(argv[i])
        elif delta < 0:
            delta = int(argv[i])
        i += 1

    if delta < 0:
        delta = 1

    doit(exp_start, exp_stop, delta, exp_min, out_name, drp_ver=ver, drp_all=drp_all,
         bin_width=bin_width, nproc=nproc)


# Next lines permit one to run the routine from the command line
if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
