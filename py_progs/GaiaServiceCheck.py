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
       today (15 stars, G < 13.5) and with more (-n, -gmax), as a
       synchronous job as the DRP does; if that fails, again as an
       asynchronous job;
    2. the XP spectra (gaiadr3.xp_continuous_mean_spectrum) of the
       larger list from the Gaia service at AIP (gaia.aip.de), as a
       synchronous query (the route the DRP uses) and as an
       asynchronous job;
    3. the same XP spectra from the ESA archive itself (DataLink,
       XP_CONTINUOUS), the route gaiaxpy uses;
    4. the same XP spectra from the Gaia DR3 bulk files on the ESA
       CDN (cdn.gea.esac.esa.int, XpContinuousMeanSpectrum_*.csv.gz),
       which needs no query service: the file holding each star is
       found from its source_id, and is streamed only up to the
       stars wanted, without writing it to disk.

    The queries are those of lvmdrp.core.fluxcal (GaiaXPSpectra.
    fetch_sources and fetch_xp_coeffs); lvmdrp is not needed.  Nothing
    is written into any Gaia cache.

Command line usage (if any)::

    usage: GaiaServiceCheck.py [-h] [-n N] [-gmax G] [-fields K]
                               [-timeout S] [-noesaxp] [-nobulk]
                               [-history FILE] [-out ROOT]

    Options::

        -h            print this help and exit
        -n N          stars per field for the larger list (default 60)
        -gmax G       faint limit in G for the larger list (default 15.5)
        -fields K     use only the first K test fields (default all 6)
        -timeout S    give up on a query after S seconds (default 120)
        -noesaxp      skip the ESA DataLink route (3.)
        -nobulk       skip the bulk file route (4.)
        -history FILE the history file a line is added to (default
                      GaiaServiceCheck_history.txt here)
        -out ROOT     root name of this run's report and star table
                      (default GaiaServiceCheck_<yymmdd_hhmm>, UTC,
                      in the directory of the history file)

Description::

    Each run writes three things:

    ROOT.txt  the report: what was printed on the screen.  One row
              per field and route, with a status

                ok         the service answered in time
                TIMEOUT    it did not answer within -timeout seconds
                ERROR      it answered with an error (the full error,
                           with any HTTP code, is on the next line)
                NOT TRIED  skipped, because there was no star list

              the stars or spectra returned ("k of N returned" for
              XP, N being the stars asked for) and the time taken;
              then the summary line.  The report is written as the
              run goes, so an interrupted run still leaves one.

    ROOT_stars.txt  one line per star asked for: expnum, source_id,
              G, in_drp_list (yes if among the stars the DRP asks
              for today), and for each XP route (aip_sync,
              aip_async, esa_datalink, bulk)

                yes        its spectrum was returned
                MISSING    the service answered, without it
                failed     the service did not answer

    the history file  one summary line per run, ending with ROOT:

      <UTC time> <host> n=<N> gmax=<G> |
      ESA list answered k/K med t s (failures) |
      [ESA list async answered k/K med t s (failures) |]
      AIP XP sync answered k/K spectra got/asked med t s (failures) |
      AIP XP async answered k/K spectra got/asked med t s (failures) |
      ESA XP DataLink answered k/K spectra got/asked med t s
      (failures) |
      ESA bulk files answered k/K spectra got/asked med t s
      (failures) | ROOT

    For the bulk files the report also gives, per field, the files
    used and the GB read of their size.

    The ESA list async part appears only when the sync list failed
    in some field.

    "answered k/K" counts the fields where a route replied in time,
    of those where it was tried; "spectra got/asked" counts the
    spectra returned against those asked for in all fields, so a
    route that failed shows e.g. 0/300, not 0/0; the failures are
    given by kind, e.g. (5 timeout) or (2 error, 1 not tried).

Primary routines:

    doit

Notes:

    The time limit is set as the default socket timeout, so a query
    that hangs on the network stops; one that is slow but keeps
    sending can still take longer.  An asynchronous job is also given
    up after the time limit, and is deleted on the server either way.

    The bulk files total 3.6 TB in 3386 files of 0.3-2.2 GB (median
    1 GB); a field needs one or two.  Each is a single gzip stream,
    so it is read from its start, but rows are in source_id order,
    so reading stops after the last star wanted.  The file list is
    read once per run from the CDN's storage listing.

    Since Gaia DR4 the ESA data server takes only DATAMODEL_GAIA or
    DATAMODEL_STANDARD as the DataLink data_structure for
    XP_CONTINUOUS; it refuses 'raw', which gaiaxpy 2.1.2 sends (so
    gaiaxpy.calibrate on a list of source_ids fails), and 'COMBINED'.

    The ARI Heidelberg mirror (gaia.ari.uni-heidelberg.de) is not
    tested: since Gaia DR4 (2026-12-02) it serves only DR4.

History:

    261221 ksl Coding begun
    261221 ksl Each run writes a report and a per-star table of
               what each route returned; the history counts the
               spectra asked for even when a route fails, and
               records failures by kind (timeout, error, not
               tried) with the full error text and HTTP code;
               -out added; -history no longer read as -h;
               asynchronous routes added (AIP XP; ESA star list
               when the synchronous one fails); bulk file route
               added (-nobulk); ESA DataLink asks for
               DATAMODEL_GAIA, the only kind it takes since DR4

'''

import datetime
import os
import re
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


def _usage_from_doc(doc):
    m = re.search(r'^\s*(?:Version\s+)?History:{0,2}\s*$', doc, re.MULTILINE)
    return doc[:m.start()].rstrip() + '\n' if m else doc

_USAGE = _usage_from_doc(__doc__)


def star_query(ra, dec, n, gmax):
    return f"""
        SELECT TOP {n} * FROM gaiadr3.gaia_source_lite WHERE
        DISTANCE({ra}, {dec}, ra, dec) < {IFU_INNER_RADIUS}
        AND phot_g_mean_mag < {gmax} AND has_xp_continuous = 'True' ORDER BY phot_g_mean_mag ASC"""


def timed(func):
    """Run func(); return (status, seconds, result or full error text); status is ok, timeout or error"""
    t0 = time.time()
    try:
        result = func()
        return 'ok', time.time() - t0, result
    except Exception as e:
        text = f"{type(e).__name__}: {' '.join(str(e).split())}"
        code = getattr(e, 'code', None)
        if code:
            text += f' [HTTP {code}]'
        inner = e.__cause__ or e.__context__
        if inner is not None:
            text += f" [caused by {type(inner).__name__}: {' '.join(str(inner).split())}]"
        timeout = isinstance(e, (socket.timeout, TimeoutError)) or 'timed out' in text.lower() or 'timeout' in text.lower()
        return ('timeout' if timeout else 'error'), time.time() - t0, text


AIP_TAP = 'https://gaia.aip.de/tap'


def esa_stars(ra, dec, n, gmax):
    """The star list from the ESA archive, as a synchronous job (as the DRP asks)"""
    from astroquery.gaia import Gaia
    return Gaia.launch_job(star_query(ra, dec, n, gmax)).get_results()


def esa_stars_async(ra, dec, n, gmax):
    """The star list from the ESA archive, as an asynchronous job"""
    from astroquery.gaia import Gaia
    return Gaia.launch_job_async(star_query(ra, dec, n, gmax)).get_results()


def xp_query(ids):
    return f"SELECT * FROM gaiadr3.xp_continuous_mean_spectrum WHERE source_id IN ({', '.join(map(str, ids))})"


def aip_xp(ids):
    """The source_ids whose XP spectra the AIP service returned, as a synchronous query (as the DRP asks)"""
    import pyvo
    return set(int(s) for s in pyvo.dal.TAPService(AIP_TAP).run_sync(xp_query(ids)).to_table()['source_id'])


def aip_xp_async(ids, timeout=120.0):
    """The source_ids whose XP spectra the AIP service returned, as an asynchronous job

    The job is submitted, waited for up to timeout seconds and deleted afterwards."""
    import pyvo
    job = pyvo.dal.TAPService(AIP_TAP).submit_job(xp_query(ids))
    try:
        job.run()
        job.wait(timeout=timeout)
        job.raise_if_error()
        return set(int(s) for s in job.fetch_result().to_table()['source_id'])
    finally:
        try:
            job.delete()
        except Exception:
            pass


def esa_xp(ids):
    """The source_ids whose XP spectra the ESA DataLink returned"""
    from astroquery.gaia import Gaia
    # since Gaia DR4 the data server takes only DATAMODEL_GAIA or DATAMODEL_STANDARD here, and
    # refuses the 'raw' that gaiaxpy (2.1.2) sends and the 'COMBINED' this script sent before
    data = Gaia.load_data(ids=list(ids), retrieval_type='XP_CONTINUOUS', data_release='Gaia DR3',
                          data_structure='DATAMODEL_GAIA', format='csv', avoid_datatype_check=True)
    got = set()
    for tables in data.values():
        for tab in (tables if isinstance(tables, list) else [tables]):
            got.update(int(s) for s in tab['source_id'])
    return got


# the Gaia DR3 bulk files: one gzipped csv per range of HEALPix (level 8, nested) pixels, rows in
# source_id order; the level-8 pixel of a source is source_id // 2**43
BULK_URL = 'https://cdn.gea.esac.esa.int/Gaia/gdr3/Spectroscopy/xp_continuous_mean_spectrum/'
BULK_LIST = 'https://gaia-dr4.eu-1.cdn77-storage.com/?prefix=Gaia/gdr3/Spectroscopy/xp_continuous_mean_spectrum/'
_bulk_files = []


def bulk_files():
    """The bulk XP files, as (first pixel, last pixel, name, bytes), read from the CDN once per run"""
    import urllib.parse
    import urllib.request
    if _bulk_files:
        return _bulk_files
    marker = ''
    while True:
        url = BULK_LIST + '&delimiter=/' + (f'&marker={urllib.parse.quote(marker)}' if marker else '')
        text = urllib.request.urlopen(url).read().decode()
        keys = re.findall(r'<Key>([^<]+)</Key>', text)
        sizes = [int(x) for x in re.findall(r'<Size>(\d+)</Size>', text)]
        for key, size in zip(keys, sizes):
            m = re.search(r'_(\d+)-(\d+)\.csv\.gz$', key)
            if m:
                _bulk_files.append((int(m.group(1)), int(m.group(2)), key.split('/')[-1], size))
        if '<IsTruncated>true' not in text or not keys:
            break
        marker = keys[-1]
    if not _bulk_files:
        raise RuntimeError(f'no XpContinuousMeanSpectrum files listed at {BULK_LIST}')
    return _bulk_files


def bulk_xp(ids):
    """The source_ids found in the bulk files, and a note of the files and bytes read

    Each file needed is streamed and decompressed as it arrives, only up to the last source_id
    wanted from it; nothing is written to disk."""
    import urllib.request
    import zlib
    files = bulk_files()
    wanted = {}
    for sid in ids:
        pix = sid // 2**43
        match = [f for f in files if f[0] <= pix <= f[1]]
        if match:
            wanted.setdefault(match[0], set()).add(sid)
    got, nread, total = set(), 0, 0
    for (_, _, name, size), want in wanted.items():
        total += size
        last = max(want)
        decomp, rest, done = zlib.decompressobj(31), b'', False
        with urllib.request.urlopen(BULK_URL + name) as resp:
            while not done:
                chunk = resp.read(8 << 20)
                if not chunk:
                    break
                nread += len(chunk)
                lines = (rest + decomp.decompress(chunk)).split(b'\n')
                rest = lines.pop()
                for line in lines:
                    if not line[:1].isdigit():  # comments and the header
                        continue
                    sid = int(line[:line.index(b',')])
                    if sid in want:
                        got.add(sid)
                    if sid >= last:
                        done = True
                        break
    note = f'{len(wanted)} file(s), {nread / 1e9:.2f} of {total / 1e9:.2f} GB read'
    return got, note


def summary(name, rows):
    """Summarize one route: rows are dicts with status, t and, for XP, got and asked"""
    tried = [r for r in rows if r['status'] != 'not tried']
    ok = [r for r in tried if r['status'] == 'ok']
    text = f'{name} answered {len(ok)}/{len(tried)}'
    if rows and 'asked' in rows[0]:
        text += f" spectra {sum(r['got'] for r in ok)}/{sum(r['asked'] for r in rows)}"
    times = [r['t'] for r in ok]
    text += f' med {np.median(times):.1f} s' if times else ' med - s'
    failed = [f"{sum(r['status'] == s for r in rows)} {s}" for s in ('timeout', 'error', 'not tried')
              if any(r['status'] == s for r in rows)]
    if failed:
        text += f" ({', '.join(failed)})"
    return text


def doit(n=60, gmax=15.5, nfields=6, timeout=120.0, esa_xp_route=True, history='GaiaServiceCheck_history.txt',
         root=None, bulk_route=True):
    """Query the services for each test field; write a report and a star table; add a line to the history"""
    socket.setdefaulttimeout(timeout)
    now = datetime.datetime.now(datetime.timezone.utc)
    host = socket.gethostname().split('.')[0]
    if root is None:
        root = os.path.join(os.path.dirname(history), f"GaiaServiceCheck_{now.strftime('%y%m%d_%H%M')}")
    report = open(root + '.txt', 'w')

    def out(text=''):
        print(text)
        report.write(text + '\n')
        report.flush()

    def row(expnum, route, status, result, t, detail=''):
        tstr = '-' if t is None else f'{t:6.1f}'
        out(f"{expnum:6d} {route:20s} {status.upper() if status != 'ok' else 'ok':10s} {result:32s} {tstr:>7s}")
        if status in ('timeout', 'error'):
            out(f'{"":6s}   {detail}')

    # the XP routes: label, column in the star table, function of the source_ids
    routes = [('AIP XP sync', 'aip_sync', aip_xp), ('AIP XP async', 'aip_async', lambda ids: aip_xp_async(ids, timeout))]
    if esa_xp_route:
        routes.append(('ESA XP DataLink', 'esa_datalink', esa_xp))
    if bulk_route:
        routes.append(('ESA bulk files', 'bulk', bulk_xp))

    out(f"GaiaServiceCheck  {now.strftime('%Y-%m-%dT%H:%M')} UTC  on {host}")
    out(f'n={n} gmax={gmax} timeout={timeout} s fields={nfields} XP routes: {", ".join(r[0] for r in routes)}')
    out(f'today the DRP asks for {NOW_N} stars with G < {NOW_GMAX}, sync, ESA list and AIP XP')
    out()
    out(f'{"field":>6} {"route":20s} {"status":10s} {"result":32s} {"time s":>7s}')
    lists, lists_async = [], []
    xp = {label: [] for label, _, _ in routes}
    stars = []
    for expnum, ra, dec in FIELDS[:nfields]:
        status, t, res = timed(lambda: esa_stars(ra, dec, NOW_N, NOW_GMAX))
        now_ids = set(int(s) for s in res['source_id']) if status == 'ok' else None
        row(expnum, 'ESA list (as now)', status, f'{len(res)} stars' if status == 'ok' else '', t, res)

        status, t, res = timed(lambda: esa_stars(ra, dec, n, gmax))
        lists.append(dict(status=status, t=t))
        row(expnum, 'ESA list sync', status, f'{len(res)} stars' if status == 'ok' else '', t, res)
        if status != 'ok':
            # the archive may refuse synchronous jobs and still take asynchronous ones
            status, t, res = timed(lambda: esa_stars_async(ra, dec, n, gmax))
            lists_async.append(dict(status=status, t=t))
            row(expnum, 'ESA list async', status, f'{len(res)} stars' if status == 'ok' else '', t, res)
        nstars = len(res) if status == 'ok' else 0
        if nstars:
            g = np.array(res['phot_g_mean_mag'], dtype=float)
            out(f'{"":6s}   list: {nstars} stars, G {g.min():.1f}-{g.max():.1f}')
        else:
            why = 'no star list' if status != 'ok' else 'no stars'
            for label, _, _ in routes:
                xp[label].append(dict(status='not tried', t=None, got=0, asked=0))
                row(expnum, label, 'not tried', why, None)
            continue
        ids = [int(s) for s in res['source_id']]

        got = {}
        for label, _, func in routes:
            status, t, res = timed(lambda: func(ids))
            note = ''
            if status == 'ok' and isinstance(res, tuple):
                res, note = res
            got[label] = res if status == 'ok' else None
            ngot = len(res & set(ids)) if status == 'ok' else 0
            xp[label].append(dict(status=status, t=t, got=ngot, asked=len(ids)))
            row(expnum, label, status, f'{ngot} of {len(ids)} returned', t, res)
            if note:
                out(f'{"":6s}   {note}')

        for sid, gm in zip(ids, g):
            star = dict(expnum=expnum, source_id=sid, G=round(float(gm), 3),
                        in_drp_list='-' if now_ids is None else ('yes' if sid in now_ids else 'no'))
            for label, key, _ in routes:
                star[key] = 'failed' if got[label] is None else ('yes' if sid in got[label] else 'MISSING')
            stars.append(star)
        sys.stdout.flush()

    parts = [now.strftime('%Y-%m-%dT%H:%M'), host, f'n={n} gmax={gmax}', '|', summary('ESA list', lists)]
    if lists_async:
        parts += ['|', summary('ESA list async', lists_async)]
    for label, _, _ in routes:
        parts += ['|', summary(label, xp[label])]
    line = ' '.join(parts)
    out()
    out('Summary (answered = fields where the service replied in time; spectra = returned/asked for, all fields;')
    out('ESA list async is tried only where the sync list failed)')
    out(line)

    if stars:
        from astropy.table import Table
        Table(rows=stars).write(root + '_stars.txt', format='ascii.fixed_width_two_line', overwrite=True)
        out(f'one line per star (yes / MISSING / failed for each route): {root}_stars.txt')
    else:
        out('no star lists, so no star table')
    report.close()
    print(f'report: {root}.txt')

    with open(history, 'a') as f:
        f.write(f'{line} | {os.path.basename(root)}\n')
    return line


def steer(argv):
    """Parse the command line and run doit"""
    n, gmax, nfields, timeout, esa_xp_route, history, root = 60, 15.5, 6, 120.0, True, 'GaiaServiceCheck_history.txt', None
    bulk_route = True
    i = 1
    while i < len(argv):
        if argv[i] == '-h':
            print(_USAGE)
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
        elif argv[i] == '-nobulk':
            bulk_route = False
        elif argv[i] == '-history':
            i += 1
            history = argv[i]
        elif argv[i] == '-out':
            i += 1
            root = argv[i]
        else:
            print(f'Error: unknown option {argv[i]}')
            print(_USAGE)
            return
        i += 1
    doit(n=n, gmax=gmax, nfields=nfields, timeout=timeout, esa_xp_route=esa_xp_route, history=history, root=root,
         bulk_route=bulk_route)


if __name__ == "__main__":
    steer(sys.argv)
