#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Create a summary of CFrame data where each row contains the median or
percentile spectrum (across science fibers) from a single exposure. Useful
for comparing how spectra and sky levels vary across many exposures over time.

Command line usage (if any):

    usage: SummarizeCFrame [-h] [-out file_out] [-emin 900] [-ver drp_ver]
                           [-drp_all FILE] [-percent 50]
                           [-by pixel|fiber] [-navg 10] [-sigma 3.0] [-maxiters 5]
                           [-mask FILE] exp_start exp_stop delta

Description:

    This script processes multiple CFrame files and computes a summary spectrum
    across all science fibers for each exposure. The output contains one row per
    exposure, with columns for the science flux and both sky telescope spectra
    (SKY_EAST and SKY_WEST). CFrames from DRP 2.0 on no longer contain
    SKY_EAST/SKY_WEST; for those, the masked median of each telescope's
    sky fibers is used (GetTelData.get_tel_sky), and the output keeps the
    SKY_EAST/SKY_WEST names.

    Compare with the deprecated SumCframe.py (deprecated/), which combined
    multiple exposures into a single deep spectrum per fiber (averaging
    across time rather than across fibers) -- superseded by this script's
    -by fiber mode below.

    Options: -h prints out this help and quits; -out file_out changes the output
    filename from the default; -ver drp_ver selects a specific DRP version
    (default 1.3.2); -drp_all FILE reads a specific drpall table instead of
    the one located from drp_ver (FITS, or ascii if the name contains
    "txt"/".tab"); -emin sets minimum exposure time to include (default 900);
    -percent N sets the percentile to use (default 50).

    -by pixel|fiber selects how the summary spectrum is formed (default pixel):
    'pixel' computes the percentile independently at each wavelength pixel across
    fibers, as before -- the result is a per-pixel statistical composite, not any
    single fiber's real spectrum. 'fiber' instead ranks whole science fibers by
    sky-line-masked continuum flux, then averages the -navg fibers nearest the
    -percent rank via a sigma-clipped mean, applying that same fiber window to
    FLUX, SKY_EAST, SKY_WEST, and LSF so the output reflects a real, consistent
    set of fibers. In fiber mode: -navg N sets the number of nearest-rank fibers
    combined (default 10); -sigma S and -maxiters K set the sigma-clipping
    threshold and iteration limit for the robust mean (defaults 3.0, 5); -mask
    FILE gives the sky-line mask (default: sky_mask.fits searched in cwd then
    data/). Auto-generated output filenames get a '_fiber' suffix in fiber mode;
    an explicit -out name is used as given in either mode.

    Positional arguments: exp_start is the starting exposure number to consider;
    exp_stop is the exposure number to stop on; delta skips every Nth exposure. 

Primary routines:

    doit

Notes:
                                       
History::

    240726 ksl Coding begun
    260913 ksl get_med_spec()/get_fiber_spec() now read their Sci
        FLUX/IVAR/MASK/LSF and SKY_EAST/SKY_WEST via
        GetTelData.get_tel_data(filename, 'Sci', include_sky=True)
        instead of opening the file and indexing SLITMAP/scifib()
        directly; verified byte-for-byte identical output first.
    260919 ksl Default DRP version changed from 1.2.1 to 1.3.2; added
        -drp_all FILE to read_drpall()/doit()/steer() to read an explicit
        drpall table (FITS or ascii) instead of one located from -ver,
        matching SumCframe.py/SummarizeSciSky.py/SummarizeSkyHdr.py.
        Removed get_med_spec()'s hardcoded example-file default; filename
        is now a required argument.
    260919 ksl Added combine_pixel()/combine_fiber(), generalizing
        get_med_spec()'s/get_fiber_spec()'s percentile and fiber-ranked
        combination logic to a dict-of-named-arrays interface instead of
        hardcoded SKY_EAST/SKY_WEST columns. get_med_spec()/get_fiber_spec()
        are now thin wrappers around these two; SummarizeSframe.py's
        versions were converted the same way and now import combine_pixel/
        combine_fiber from here, alongside the existing _rank_window/
        _robust_mean import. Verified against the original inline
        algorithm with synthetic fiber arrays (both CFrame and SFrame
        column sets, several percentile/percent values) since no real
        CFrame/SFrame data is available outside Utah.
    260919 ksl Removed unused imports (matplotlib.pyplot, astropy.table.join,
        shutil, datetime, astropy.coordinates.Galactocentric), found via an
        AST-based unused-import scan; none were referenced anywhere in the
        file.
    261215 ksl Works on CFrames from DRP 2.0 on (no SKY_EAST/SKY_WEST):
        get_tel_data() supplies the masked median of the SkyE/SkyW sky
        fibers instead; no change in this file's code.
'''

import sys
from astropy.io import ascii,fits
import numpy as np
import os
from astropy.table import Table
from astropy.wcs import WCS
import warnings
from astropy.stats import sigma_clipped_stats
from astropy.utils.exceptions import AstropyWarning
from skycont_lib import load_mask, _interp_mask_to_wave
from GetTelData import get_tel_data


from astropy.coordinates import SkyCoord
import astropy.units as u


import re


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


def augment_drp_all(xtab):

    drp_all=xtab
    sci_ra=drp_all['sci_ra']
    sci_dec=drp_all['sci_dec']
    skye_ra=drp_all['skye_ra']
    skye_dec=drp_all['skye_dec']
    skyw_ra=drp_all['skyw_ra']
    skyw_dec=drp_all['skyw_dec']
    
    sci_coord = SkyCoord(ra=sci_ra*u.degree, dec=sci_dec*u.degree, frame='icrs')
    skye_coord = SkyCoord(ra=skye_ra*u.degree, dec=skye_dec*u.degree, frame='icrs')            
    skyw_coord = SkyCoord(ra=skyw_ra*u.degree, dec=skyw_dec*u.degree, frame='icrs') 
    de = sci_coord.separation(skye_coord).degree
    dw = sci_coord.separation(skyw_coord).degree    
    galactic_lat=sci_coord.galactic.b.degree
    print(galactic_lat)
    lmc=262.
    smc=146.
    lmc_pos=SkyCoord(ra=80.89416666666668*u.degree,dec=-69.75618*u.degree,frame='icrs')
    lmc_sep=lmc_pos.separation(sci_coord)
    lmc_sep=lmc_sep.degree
    smc_pos=SkyCoord(ra=13.1875*u.degree,dec=-72.8286*u.degree,frame='icrs')
    smc_sep=smc_pos.separation(sci_coord)
    smc_sep=smc_sep.degree


    xlocal=np.select([np.fabs(galactic_lat)>10],['HighLat'],default='Plane')

    xlocal=np.select([lmc_sep<8],['LMC'],default=xlocal)
    xlocal=np.select([smc_sep<5],['SMC'],default=xlocal)
    print(np.unique(xlocal,return_counts=True))
    drp_all['Survey']=xlocal
    near=np.select([de<dw],['SKY_EAST'],default='SKY_WEST')
    far=np.select([de>=dw],['SKY_EAST'],default='SKY_WEST')
    drp_all['Near']=near
    drp_all['Far']=far
    lmc=262.
    smc=146.
    drp_all['Redshift']=np.select([drp_all['Survey']=='LMC',drp_all['Survey']=='SMC'],[lmc,smc],default=0.0)
    return drp_all


def read_drpall(filename='',drp_ver='1.3.2'):

    if filename.count('txt') or filename.count('.tab'):
        try:
            drp_tab=ascii.read(filename)
            return augment_drp_all(drp_tab)
        except:
            print('Error: Could not locate : ', filename)
            return []

    DRPFILE=filename if filename else 'drpall-%s.fits' % (drp_ver)

    # First try to locate the DRP file locally, otherwise
    if os.path.isfile(DRPFILE):
        xfile=DRPFILE
    else:
        BASEDIR='/uufs/chpc.utah.edu/common/home/sdss51/sdsswork/lvm/spectro/redux/%s/' % (drp_ver)
        xfile='%s/%s' % (BASEDIR,DRPFILE)
        if os.path.isfile(xfile)==False:
            print('Error: Could not locate : ', xfile)
            return []

    try:
        drpall=fits.open(xfile)
        print('Succesfully opened ',xfile)
    except:
        print('Error: Locared but could not read  : ', xfile)
        return []

    drp_tab=Table(drpall[1].data)

    drp_tab=augment_drp_all(drp_tab)
    return  drp_tab


def select(ztab,exp_start=4000,exp_stop=8000,delta=5,exp_min=900.):
    '''
    select every nth exposure between two start and stop times
    '''
    xtab=ztab[ztab['expnum']>=exp_start]
    xtab=xtab[xtab['expnum']<=exp_stop]
    # print(len(xtab))
    # print(np.unique(xtab['exptime'],return_counts=True))
    if exp_min>0:
        xtab=xtab[xtab['exptime']>=exp_min]
    # print(len(xtab))
    # print(np.unique(xtab['exptime'],return_counts=True))
    if delta>1:
        xtab=xtab[::delta]
    return xtab


XTOP='/uufs/chpc.utah.edu/common/home/sdss51/'
XRAINBOW='/Users/long/Projects/lvm_data/sas'
XMUSKIE='/home/long/Projects/lvm_data/sas'

def find_top():
    if os.path.isdir(XTOP):
        loc='Utah'
        topdir=XTOP
    elif os.path.isdir(XRAINBOW):
        loc='Rainbow'
        topdir=XRAINBOW
    elif os.path.isdir(XMUSKIE):
        loc='Muskie'
        topdir=XMUSKIE
    else:
        print('Error: I donot know where I am:', os.pwd())
        return ''

    print('We am on : ', loc)
    return topdir

        

def scifib(xtab,select='all',telescope=''):
    '''
    Select good fibers from a telescope, of a spefic
    type or all from a telescope from the slitmap table
    of a calbrated file
    '''
    # print(np.unique(xtab['fibstatus']))
    # print(np.unique(xtab['targettype']))
    ztab=xtab[xtab['fibstatus']==0]
    if select=='all':
        ztab=ztab[ztab['targettype']!='standard']
    else:
        ztab=ztab[ztab['targettype']==select]

    if telescope!='' and telescope!='all':
        ztab=ztab[ztab['telescope']==telescope]


    # print('Found %d fibers' % len(ztab))
    return ztab


def _rank_window(order, i_target, navg):
    '''Return up to navg entries of order centred on rank i_target.

    The window is shifted inward at the ends of the array so it still has
    navg entries where possible, rather than being truncated.

    Canonical definition -- SkySubSci.py, SummarizeSciSky.py, and
    SummarizeSframe.py import this rather than keeping their own copies.
    '''
    n = len(order)
    navg = max(1, min(navg, n))
    lo = i_target - navg // 2
    lo = max(0, min(lo, n - navg))
    hi = lo + navg
    return order[lo:hi]


def _robust_mean(flux_window, sigma=3.0, maxiters=5):
    '''Per-pixel sigma-clipped mean across a window of fiber spectra.

    flux_window : ndarray, shape (n_fib_in_window, n_pix)

    Returns a 1-D array of length n_pix.  Pixels where every fiber in the
    window is NaN (e.g. a detector column masked bad for all fibers) come
    back as NaN; numpy's "empty slice"/"all-NaN slice" RuntimeWarnings for
    those columns are expected and suppressed here, along with the
    AstropyWarning sigma_clipped_stats raises for the same reason.

    Canonical definition -- see _rank_window above.
    '''
    if flux_window.shape[0] == 1:
        return flux_window[0].copy()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', AstropyWarning)
        warnings.simplefilter('ignore', RuntimeWarning)
        mean, _, _ = sigma_clipped_stats(flux_window, sigma=sigma,
                                         maxiters=maxiters, axis=0)
    return np.asarray(mean)


def combine_pixel(arrays, mask, percentile=50):
    '''Per-pixel percentile/median combination across fibers.

    Shared core of get_med_spec() (here and in SummarizeSframe.py): each
    array in `arrays` is masked with the same `mask` (nonzero = bad, the
    DRP convention) and combined independently at each wavelength pixel.

    Parameters:
        arrays: dict of {name: 2-D array (n_fibers, n_wave)}.
        mask: 2-D array, same shape as each array in `arrays`; nonzero
            marks a bad pixel.
        percentile: percentile to compute across fibers (default 50 =
            median, via np.ma.median; anything else uses
            np.nanpercentile on a NaN-filled copy).

    Returns:
        dict of {name: 1-D combined array}, one entry per input key.
    '''
    out = {}
    if percentile == 50:
        for name, arr in arrays.items():
            out[name] = np.ma.median(np.ma.masked_array(arr, mask), axis=0)
    else:
        for name, arr in arrays.items():
            filled = np.ma.filled(np.ma.masked_array(arr, mask), np.nan)
            out[name] = np.nanpercentile(filled, percentile, axis=0)
    return out


def combine_fiber(wav, arrays, mask, slitmap, percent=50, navg=10, sigma=3.0,
                  maxiters=5, mask_wave=None, mask_bool=None, stat='median',
                  primary='flux', min_fibers=10, label='combine_fiber',
                  filename=''):
    '''Fiber-ranked combination across fibers (the ``-by fiber`` mode).

    Shared core of get_fiber_spec() (here and in SummarizeSframe.py): ranks
    fibers by sky-line-masked continuum flux in ``arrays[primary]``, then
    combines the ``navg`` fibers nearest the ``percent`` rank via a
    sigma-clipped mean, applying that same fiber window identically to
    every array in `arrays` so the output reflects one real, consistent
    set of fibers rather than being combined independently.

    Parameters:
        wav: 1-D wavelength array (float64).
        arrays: dict of {name: 2-D array (n_fibers, n_wave)}. Copied and
            NaN-filled at bad pixels internally; not modified in place.
        mask: 2-D array, same shape as each array in `arrays`; nonzero
            marks a bad pixel (the DRP convention).
        slitmap: astropy Table of the fiber rows, row-aligned with
            `arrays`; must have fiberid, ra, dec, spectrographid columns.
        percent, navg, sigma, maxiters: see get_fiber_spec().
        mask_wave, mask_bool: sky-line mask arrays, as returned by
            GetSkyCont.load_mask(), used to pick the continuum window.
        stat: 'median' (default) or 'mean' continuum statistic.
        primary: key of `arrays` used to rank fibers (default 'flux').
        min_fibers: minimum surviving fiber count required at each
            filtering stage (default 10).
        label: name used in diagnostic print()s, so callers keep their
            own function name in messages.
        filename: included in the "too few fibers" diagnostic, if given.

    Returns:
        (combined, meta), where combined is a dict of {name: 1-D array}
        (one entry per key of `arrays`) and meta is the usual per-exposure
        metadata dict; or (None, None) if too few fibers survive.
    '''
    bad = np.asarray(mask) != 0
    arrays = {name: np.array(arr, dtype=np.float64) for name, arr in arrays.items()}
    for arr in arrays.values():
        arr[bad] = np.nan

    flux = arrays[primary]
    clean = _interp_mask_to_wave(mask_wave, mask_bool, wav)
    if stat == 'mean':
        cont = np.nanmean(flux[:, clean], axis=1)
    else:
        cont = np.nanmedian(flux[:, clean], axis=1)

    good = np.isfinite(cont)
    if good.sum() < min_fibers:
        if filename:
            print('%s: too few fibers with valid continuum flux in %s, skipping.'
                 % (label, filename))
        else:
            print('%s: too few fibers with valid continuum flux, skipping.' % label)
        return None, None

    sci_tab = slitmap[good]
    cont = cont[good]
    arrays = {name: arr[good] for name, arr in arrays.items()}

    order = np.argsort(cont)
    n = len(order)
    i_target = int(round(percent / 100.0 * (n - 1)))
    win = _rank_window(order, i_target, navg)

    combined = {name: _robust_mean(arr[win], sigma=sigma, maxiters=maxiters)
                for name, arr in arrays.items()}

    def _mode_int(arr):
        arr = np.asarray(arr, int)
        return int(np.bincount(arr).argmax())

    meta = dict(
        n_sci_fibers         = n,
        n_avg                = len(win),
        fiberid_list         = ','.join(str(v) for v in sci_tab['fiberid'][win]),
        ra_fiber             = float(np.mean(sci_tab['ra'][win])),
        dec_fiber            = float(np.mean(sci_tab['dec'][win])),
        spectrographid_fiber = _mode_int(sci_tab['spectrographid'][win]),
        contflux_fiber       = float(np.mean(cont[win])),
    )

    return combined, meta


def get_med_spec(filename, percentile=50):

    sci_data = get_tel_data(filename, 'Sci', include_sky=True)
    if sci_data is None:
        print('get_med_spec: could not retrieve Sci data from %s' % filename)
        return

    wav = sci_data['wave']
    arrays = {
        'flux': sci_data['flux'],
        'skye': sci_data['skye_flux'],
        'skyw': sci_data['skyw_flux'],
        'lsf':  sci_data['lsf'],
    }
    combined = combine_pixel(arrays, sci_data['mask'], percentile=percentile)

    return (wav, combined['flux'], combined['skye'], combined['skyw'],
            combined['lsf'])


def get_fiber_spec(filename, percent=50, navg=10, sigma=3.0, maxiters=5,
                   mask_wave=None, mask_bool=None, stat='median'):
    '''
    Fiber-based (not per-pixel) analogue of get_med_spec(): rank science
    fibers by sky-line-masked continuum flux, then combine the -navg
    fibers nearest the target percentile rank via a sigma-clipped mean.

    Uses the same ranking metric and combination method as SkySubSci.py /
    SummarizeSciSky.py's pick_sky_sci(), but selects one target rank
    (percent) instead of a low/high sky-vs-science pair, and applies the
    resulting fiber window identically to FLUX, SKY_EAST, SKY_WEST, and
    LSF so the four extensions stay consistent with a single real set of
    fibers rather than being combined independently -- see combine_fiber()
    for the shared ranking/combination logic (also used by
    SummarizeSframe.py's get_fiber_spec()).

    Returns (wav, sci_flux, sky_e_flux, sky_w_flux, sci_lsf, meta), or
    None if the file could not be processed.
    '''
    sci_data = get_tel_data(filename, 'Sci', include_sky=True)
    if sci_data is None:
        print('get_fiber_spec: could not retrieve Sci data from %s' % filename)
        return None

    sci = sci_data['slitmap']
    if len(sci) < 10:
        print('get_fiber_spec: only %d science fibers found in %s, skipping.'
             % (len(sci), filename))
        return None

    wav = sci_data['wave'].astype(np.float64)
    arrays = {
        'flux': sci_data['flux'],
        'skye': sci_data['skye_flux'],
        'skyw': sci_data['skyw_flux'],
        'lsf':  sci_data['lsf'],
    }
    combined, meta = combine_fiber(wav, arrays, sci_data['mask'], sci,
                                   percent=percent, navg=navg, sigma=sigma,
                                   maxiters=maxiters, mask_wave=mask_wave,
                                   mask_bool=mask_bool, stat=stat,
                                   label='get_fiber_spec', filename=filename)
    if combined is None:
        return None

    return (wav, combined['flux'], combined['skye'], combined['skyw'],
            combined['lsf'], meta)


def make_med_spec(xtab,data_dir,outfile='',percentile=50,exp_start=None,
                  exp_stop=None,delta=None,exp_min=None,drp_ver=None,
                  by='pixel',navg=10,sigma=3.0,maxiters=5,mask_file=''):
    i=0
    select_idx=[]
    xfiles=[]
    while i < len(xtab):
        xfile='%s/%s' % (data_dir,xtab['location'][i])
        if xfile.count('SFrame'):
            xfile=xfile.replace('SFrame','CFrame')
        # print(xfile)
        if os.path.isfile(xfile):
            select_idx.append(i)
            xfiles.append(xfile)
        i+=1
    print('There are %d files to process' % (len(select_idx)))
    xtab=xtab[select_idx]
    # print(xfiles)

    mask_wave = mask_bool = None
    if by=='fiber':
        mask_wave, mask_bool = load_mask(mask_file)

    i=0
    xsci_flux=[]
    xsci_sky_e=[]
    xsci_sky_w=[]
    xsci_lsf=[]
    meta_list=[]
    good_rows=[]
    while i<len(xfiles):
        if by=='fiber':
            result=get_fiber_spec(xfiles[i],percent=percentile,navg=navg,
                                  sigma=sigma,maxiters=maxiters,
                                  mask_wave=mask_wave,mask_bool=mask_bool)
            if result is None:
                i+=1
                continue
            wav,sci_flux,sky_e_flux,sky_w_flux,sci_lsf,meta=result
            meta_list.append(meta)
        else:
            wav, sci_flux, sky_e_flux,sky_w_flux,sci_lsf=get_med_spec(xfiles[i],percentile)
        xsci_flux.append(sci_flux)
        xsci_sky_e.append(sky_e_flux)
        xsci_sky_w.append(sky_w_flux)
        xsci_lsf.append(sci_lsf)
        good_rows.append(i)
        if i%10==0:
            print('Finished %d of %d' % (i,len(xfiles)))

        i+=1

    if len(xsci_flux)==0:
        print('Warning: No valid data extracted from any files.')
        return

    if by=='fiber':
        xtab=xtab[good_rows]
        for col in meta_list[0]:
            xtab[col]=[m[col] for m in meta_list]

    # dtype=np.float32 here too: get_fiber_spec() upconverts wav to float64
    # internally for mask-interpolation precision, but that shouldn't leak
    # into the output -- pixel mode's wav is float32 already.
    wav=np.array(wav,dtype=np.float32)
    # dtype=np.float32 guards against np.nanpercentile/sigma_clipped_stats
    # silently upcasting to float64 (numpy 1.26 does this for any
    # percentile computation, even though the FITS extensions are float32)
    xsci_flux=np.array(xsci_flux,dtype=np.float32)
    xsci_sky_e=np.array(xsci_sky_e,dtype=np.float32)
    xsci_sky_w=np.array(xsci_sky_w,dtype=np.float32)
    xsci_lsf=np.array(xsci_lsf,dtype=np.float32)
    print(xsci_flux.shape,xsci_sky_e.shape,xsci_sky_w.shape)
    hdu1 = fits.PrimaryHDU(data=None)
    hdu1.header['Title'] = 'CFrame_Summmary'
    hdu1.header['ROUTINE'] = ('SummarizeCframe', 'Script that produced this file')
    hdu1.header['PERCENT'] = (percentile, 'Percentile used for flux')
    hdu1.header['DRPVER'] = (drp_ver, 'DRP version used for drpall lookup')
    hdu1.header['EMIN'] = (exp_min, 'Minimum exposure time (s)')
    hdu1.header['EXPSTART'] = (exp_start, 'First exposure number selected')
    hdu1.header['EXPSTOP'] = (exp_stop, 'Last exposure number selected')
    hdu1.header['DELTA'] = (delta, 'Exposure-number stride')
    hdu1.header['SELECT'] = (by, 'pixel or fiber selection mode')
    if by=='fiber':
        hdu1.header['NAVG'] = (navg, 'Nearest-rank fibers combined per exposure')
        hdu1.header['SIGCLIP'] = (sigma, 'Sigma-clipping threshold for robust mean')
        hdu1.header['MAXITER'] = (maxiters, 'Sigma-clipping iteration limit')
        hdu1.header['MASKFILE'] = (os.path.basename(mask_file), 'Sky-line mask used for fiber ranking')
    hdu2= fits.ImageHDU(data=wav,name='WAVE')
    hdu3=fits.ImageHDU(data=xsci_flux,name='FLUX')
    hdu4=fits.ImageHDU(data=xsci_sky_e,name='SKY_EAST')
    hdu5=fits.ImageHDU(data=xsci_sky_w,name='SKY_WEST')
    hdu5a=fits.ImageHDU(data=xsci_lsf,name='LSF')
    hdu6 = fits.BinTableHDU(xtab, name='drp_all')

    wmin=wav[0]
    dwave=0.5

    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [1, 1]  # Reference pixel (1-based index)
    wcs.wcs.crval = [wmin, 0]  # Coordinates at the reference pixel: minimum wavelength and line number 0
    wcs.wcs.cdelt = [dwave, 1]  # Pixel scale: 0.5 Angstroms per pixel in wavelength, 1 per pixel in line number
    wcs.wcs.ctype = ['WAVE', 'LINE']  # Coordinate types: wavelength and line number

    hdu3.header.update(wcs.to_header())
    hdu4.header.update(wcs.to_header())
    hdu5.header.update(wcs.to_header())
    hdu5a.header.update(wcs.to_header())

    hdul = fits.HDUList([hdu1, hdu2, hdu3,hdu4,hdu5,hdu5a,hdu6])

    if outfile=='':
        outfile='XCFrame_test.fits'
    else:
        if outfile.count('.fits')==0:
            outfile=outfile+'.fits'
    hdul.writeto(outfile,overwrite=True)
    print('Wrote results to %s' % outfile)
    return



def doit(exp_start=4000,exp_stop=8000,delta=5,exp_min=900.,out_name='',drp_ver='1.3.2',
        percentile=50,by='pixel',navg=10,sigma=3.0,maxiters=5,mask_file='',drp_all=''):
    xtop=find_top()
    xtab=read_drpall(drp_all,drp_ver)
    ztab=select(xtab,exp_start,exp_stop,delta)

    if by=='fiber' and not mask_file:
        _data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
        for _candidate in [os.path.join(os.getcwd(), 'sky_mask.fits'),
                           os.path.join(_data_dir,   'sky_mask.fits')]:
            if os.path.exists(_candidate):
                mask_file = _candidate
                print('Using default mask: %s' % mask_file)
                break
        if not mask_file:
            print('Error: -by fiber requires a mask file and sky_mask.fits was not '
                 'found in the current directory or data/')
            return

    if out_name=='':
        out_name='XCframe_%s_%d_%d_%d_%d.fits' % (drp_ver,exp_start,exp_stop,delta,percentile)
        if by=='fiber':
            out_name=out_name.replace('.fits','_fiber.fits')
    make_med_spec(xtab=ztab,data_dir=xtop,outfile=out_name,percentile=percentile,
                 exp_start=exp_start,exp_stop=exp_stop,delta=delta,
                 exp_min=exp_min,drp_ver=drp_ver,by=by,navg=navg,sigma=sigma,
                 maxiters=maxiters,mask_file=mask_file)

def steer(argv):
    '''
    SummarizeCFrame exp_start expstop delta
    '''
    exp_start=-1
    exp_stop=-1
    delta=-1

    exp_min=900
    percent=50
    out_name=''

    ver='1.3.2'
    by='pixel'
    navg=10
    sigma=3.0
    maxiters=5
    mask_file=''
    drp_all=''

    i=1
    while i<len(argv):
        if argv[i][:2]=='-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i]=='-emin':
            i+=1
            exp_min=int(argv[i])
        elif argv[i]=='-ver':
            i+=1
            ver=argv[i]
        elif argv[i]=='-drp_all':
            i+=1
            drp_all=argv[i]
        elif argv[i]=='-out':
            i+=1
            out_name=(argv[i])
        elif argv[i][:5]=='-perc':
            i+=1
            percent=eval(argv[i])
        elif argv[i]=='-by':
            i+=1
            by=argv[i]
        elif argv[i]=='-navg':
            i+=1
            navg=int(argv[i])
        elif argv[i]=='-sigma':
            i+=1
            sigma=float(argv[i])
        elif argv[i]=='-maxiters':
            i+=1
            maxiters=int(argv[i])
        elif argv[i]=='-mask':
            i+=1
            mask_file=argv[i]
        elif argv[i][0]=='-':
            print('Unknown option : ',argv)
        elif exp_start<0:
            exp_start=int(argv[i])
        elif exp_stop<0:
            exp_stop=int(argv[i])
        elif delta<0:
            delta=int(argv[i])
        i+=1

    if delta<0:
        delta=1

    if by not in ('pixel','fiber'):
        print('Error: -by must be pixel or fiber')
        return

    doit(exp_start,exp_stop,delta,exp_min,out_name,drp_ver=ver,percentile=percent,
        by=by,navg=navg,sigma=sigma,maxiters=maxiters,mask_file=mask_file,drp_all=drp_all)




# Next lines permit one to run the routine from the command line
if __name__ == "__main__":
    import sys
    if len(sys.argv)>1:
        steer(sys.argv)
    else:
        print (__doc__)
