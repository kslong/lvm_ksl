#!/usr/bin/env python
# coding: utf-8
'''
                    Space Telescope Science Institute

Synopsis:

    Sky-position and observation-time helpers shared by several routines.

Command line usage (if any):

    None; a module imported by other routines.

Description:

    Angular separations, reading a CSV catalog of named positions,
    matching observed positions to the nearest catalog name, and the
    precise MJD of an observation time.

Primary routines:

    angsep_deg, load_csv_positions, nearest_catalog_match, obstime_to_mjd

Notes:

    The functions were moved here unchanged from check_sky_positions.py
    and SkySubOrig.py (obstime_to_mjd), which now import them from this
    module, so that routines in py_progs do not depend on a development
    routine.

History::

    261215 ksl Split out of check_sky_positions.py and SkySubOrig.py
'''

import numpy as np
from astropy.time import Time


def angsep_deg(ra1, dec1, ra2, dec2):
    '''Vectorized great-circle separation (haversine formula), in degrees.'''
    ra1, dec1, ra2, dec2 = (np.radians(a) for a in (ra1, dec1, ra2, dec2))
    dra = ra2 - ra1
    ddec = dec2 - dec1
    a = np.sin(ddec / 2.0)**2 + np.cos(dec1) * np.cos(dec2) * np.sin(dra / 2.0)**2
    return np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0))))


def load_csv_positions(csv_file):
    '''Return (names, ra, dec) arrays of the CSV catalog, name stripped.'''
    data = np.genfromtxt(csv_file, delimiter=',', names=True, dtype=None,
                        encoding='utf-8', autostrip=True)
    names = np.char.strip(data['name'].astype(str))
    return names, np.array(data['ra'], dtype=float), np.array(data['dec'], dtype=float)


def nearest_catalog_match(ra, dec, cat_names, cat_ra, cat_dec, tol):
    '''
    For each (ra, dec) observation, find its nearest CSV catalog position
    and return the catalog name if that separation is <= tol, else ''.

    Vectorized over the full (n_obs, n_cat) separation matrix -- fine at
    this scale (tens of thousands of observations x hundreds of catalog
    entries is a few hundred MB, not a problem).

    NaN-safe: an observation with a NaN ra or dec (real for the
    reported/commanded SKY_HDR position columns -- e.g. SummarizeSkyHdr.py
    output has 62 NaN POSKYERA values in one real file, for exposures
    where that keyword was missing from the header) is treated as "no
    match" ('') directly, without computing separations for it -- an
    all-NaN row would otherwise make np.argmin's result undefined.
    '''
    matched = np.full(len(ra), '', dtype=cat_names.dtype)
    valid = np.isfinite(ra) & np.isfinite(dec)
    if not valid.any():
        return matched

    sep = angsep_deg(ra[valid, None], dec[valid, None], cat_ra[None, :], cat_dec[None, :])
    best_idx = np.argmin(sep, axis=1)
    best_sep = sep[np.arange(len(best_idx)), best_idx]
    matched[valid] = np.where(best_sep <= tol, cat_names[best_idx], '')
    return matched


def obstime_to_mjd(obstime):
    '''
    Precise MJD from OBSTIME (ISO-format timestamp string, or an array
    of them).

    DRP_ALL tables carry a truncated-integer MJD column alongside
    OBSTIME; that integer loses sub-day precision (all exposures on
    the same night share one value).  This recomputes MJD from OBSTIME
    directly via astropy so it can replace that column exactly.
    '''
    return Time(np.asarray(obstime, dtype=str), format='isot', scale='utc').mjd
