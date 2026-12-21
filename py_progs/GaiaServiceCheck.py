#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

    Check whether the Gaia DR3 services the DRP uses for the SCI flux
    calibration answer now, how fast, and whether they give the XP
    spectra of more (and fainter) field stars than the DRP asks for
    today.  Meant to be run from time to time; each run adds one line
    to a history file.

    For each test field (the science IFU of six survey exposures):

    1. the star list from the ESA Gaia archive (gaiadr3.gaia_source_lite
       inside the science IFU, has_xp_continuous), as the DRP asks
       today (15 stars, G < 13.5) and with more (-n, -gmax);
    2. the XP spectra (gaiadr3.xp_continuous_mean_spectrum) of the
       larger list from the Gaia service at AIP (gaia.aip.de), the
       route the DRP uses;
    3. the same XP spectra from the ESA archive itself (DataLink,
       XP_CONTINUOUS), a possible other route.

    The queries are those of lvmdrp.core.fluxcal (GaiaXPSpectra.
    fetch_sources and fetch_xp_coeffs); lvmdrp is not needed.  Nothing
    is written into any Gaia cache.

Command line usage (if any)::

    usage: GaiaServiceCheck.py [-h] [-n N] [-gmax G] [-fields K]
                               [-timeout S] [-noesaxp] [-history FILE]

    Options::

        -h            print this help and exit
        -n N          stars per field for the larger list (default 60)
        -gmax G       faint limit in G for the larger list (default 15.5)
        -fields K     use only the first K test fields (default all 6)
        -timeout S    give up on a query after S seconds (default 120)
        -noesaxp      skip the ESA DataLink route (3.)
        -history FILE the history file a line is added to (default
                      GaiaServiceCheck_history.txt here)

Description:

    One row per field and route: ok or the error, the time taken and
    the number of stars (or spectra) returned; then a summary line,
    which is also added to the history file with the date, the host
    and the options:

      <UTC time> <host> n=<N> gmax=<G> | ESA list ok k/K med t s |
      AIP XP ok k/K got/asked med t s | ESA XP ok k/K got/asked med t s

    A route counts as ok in a field if it answered within the time
    limit; for XP, got/asked compares the spectra returned with the
    stars asked for.

Primary routines:

    doit

Notes:

    The time limit is set as the default socket timeout, so a query
    that hangs on the network stops; one that is slow but keeps
    sending can still take longer.

History:

    261221 ksl Coding begun

'''

import datetime
import socket
import sys
import time

import numpy as np

# the science IFU of six survey exposures (60502 and 60516): expnum, ra, dec
FIELDS = [(21198, 273.3280, -20.7085), (21206, 278.1039, -12.8849), (21213, 352.3300, -27.9107),
          (22143, 272.1420, -17.4485), (22125, 283.3957, -7.5161), (22132, 262.0154, -32.5950)]
# as lvmdrp.core.fluxcal: the inner radius of the science IFU, in degrees
IFU_INNER_RADIUS = np.sqrt(3.0) / 2 * (30.2 / 2) / 60.0
NOW_N, NOW_GMAX = 15, 13.5


def star_query(ra, dec, n, gmax):
    return f"""
        SELECT TOP {n} * FROM gaiadr3.gaia_source_lite WHERE
        DISTANCE({ra}, {dec}, ra, dec) < {IFU_INNER_RADIUS}
        AND phot_g_mean_mag < {gmax} AND has_xp_continuous = 'True' ORDER BY phot_g_mean_mag ASC"""


def timed(func):
    '''Run func(); return (ok, seconds, result or error text)'''
    t0 = time.time()
    try:
        result = func()
        return True, time.time() - t0, result
    except Exception as e:
        text = ' '.join(str(e).split())
        return False, time.time() - t0, f'{type(e).__name__}: {text[:100]}'


def esa_stars(ra, dec, n, gmax):
    from astroquery.gaia import Gaia
    return Gaia.launch_job(star_query(ra, dec, n, gmax)).get_results()


def aip_xp(ids):
    import pyvo
    tap = pyvo.dal.TAPService('https://gaia.aip.de/tap')
    query = f"SELECT * FROM gaiadr3.xp_continuous_mean_spectrum WHERE source_id IN ({', '.join(map(str, ids))})"
    return tap.run_sync(query).to_table()


def esa_xp(ids):
    from astroquery.gaia import Gaia
    data = Gaia.load_data(ids=list(ids), retrieval_type='XP_CONTINUOUS', data_release='Gaia DR3',
                          data_structure='COMBINED', format='csv')
    return sum(len(tables[0]) if isinstance(tables, list) else len(tables) for tables in data.values())


def summary(name, rows, with_asked=False):
    ok = [r for r in rows if r[0]]
    times = [r[1] for r in ok]
    text = f'{name} ok {len(ok)}/{len(rows)}'
    if with_asked:
        text += f' {sum(r[2] for r in ok)}/{sum(r[3] for r in ok)}'
    text += f' med {np.median(times):.1f} s' if times else ' med - s'
    return text


def doit(n=60, gmax=15.5, nfields=6, timeout=120.0, esa_xp_route=True, history='GaiaServiceCheck_history.txt'):
    '''Query the services for each test field, print a row per field and route, add a line to the history'''
    socket.setdefaulttimeout(timeout)
    lists, aip, esa = [], [], []
    print(f'{"field":>6} {"route":24s} {"result":40s} {"time":>7s}')
    for expnum, ra, dec in FIELDS[:nfields]:
        ok, t, res = timed(lambda: esa_stars(ra, dec, NOW_N, NOW_GMAX))
        print(f'{expnum:6d} {"ESA list (as now)":24s} {(f"{len(res)} stars" if ok else res)[:40]:40s} {t:7.1f}')
        ok, t, res = timed(lambda: esa_stars(ra, dec, n, gmax))
        nstars = len(res) if ok else 0
        lists.append((ok, t))
        gtext = ''
        if ok and nstars:
            g = np.array(res['phot_g_mean_mag'], dtype=float)
            gtext = f', G {g.min():.1f}-{g.max():.1f}'
        print(f'{expnum:6d} {"ESA list (more)":24s} {(f"{nstars} stars{gtext}" if ok else res)[:40]:40s} {t:7.1f}')
        if not ok or not nstars:
            continue
        ids = [int(s) for s in res['source_id']]
        ok, t, res = timed(lambda: aip_xp(ids))
        got = len(set(int(s) for s in res['source_id'])) if ok else 0
        aip.append((ok, t, got, len(ids)))
        print(f'{expnum:6d} {"AIP XP spectra":24s} {(f"{got} of {len(ids)}" if ok else res)[:40]:40s} {t:7.1f}')
        if esa_xp_route:
            ok, t, res = timed(lambda: esa_xp(ids))
            esa.append((ok, t, res if ok else 0, len(ids)))
            print(f'{expnum:6d} {"ESA XP spectra":24s} {(f"{res} of {len(ids)}" if ok else res)[:40]:40s} {t:7.1f}')
        sys.stdout.flush()
    parts = [datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M'), socket.gethostname().split('.')[0],
             f'n={n} gmax={gmax}', '|', summary('ESA list', [(r[0], r[1]) for r in lists]), '|',
             summary('AIP XP', aip, with_asked=True)]
    if esa_xp_route:
        parts += ['|', summary('ESA XP', esa, with_asked=True)]
    line = ' '.join(parts)
    print(line)
    with open(history, 'a') as f:
        f.write(line + '\n')
    return line


def steer(argv):
    '''Parse the command line and run doit'''
    n, gmax, nfields, timeout, esa_xp_route, history = 60, 15.5, 6, 120.0, True, 'GaiaServiceCheck_history.txt'
    i = 1
    while i < len(argv):
        if argv[i][:2] == '-h':
            print(__doc__)
            return
        elif argv[i] == '-n':
            i += 1
            n = int(argv[i])
        elif argv[i] == '-gmax':
            i += 1
            gmax = float(argv[i])
        elif argv[i] == '-fields':
            i += 1
            nfields = int(argv[i])
        elif argv[i] == '-timeout':
            i += 1
            timeout = float(argv[i])
        elif argv[i] == '-noesaxp':
            esa_xp_route = False
        elif argv[i] == '-history':
            i += 1
            history = argv[i]
        else:
            print(f'Error: unknown option {argv[i]}')
            print(__doc__)
            return
        i += 1
    doit(n=n, gmax=gmax, nfields=nfields, timeout=timeout, esa_xp_route=esa_xp_route, history=history)


if __name__ == "__main__":
    steer(sys.argv)
