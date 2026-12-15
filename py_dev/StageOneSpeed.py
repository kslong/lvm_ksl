#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Time stage 1 (the master twilight flats) of one calibration epoch with two
versions of lvmdrp, e.g. dev and the speed-up branch fast_profile_lookup, and
check that they make the same flats.

Command line usage (if any)::

    usage: StageOneSpeed.py [-h] [-par] [-dry] -epoch EPOCH -code DIR1 LABEL1 DIR2 LABEL2
           StageOneSpeed.py [-h] -compare EPOCH LABEL1 LABEL2

    -epoch     the calibration epoch whose stage 1 is run (its twilight nights are those
               of lvmcore's calibration-epochs.yaml)
    -code      two lvmdrp checkouts and a version label for each, e.g.
               ~/lvmdrp_dev 1.3.3sp0 ~/lvmdrp_fast 1.3.3sp1; each version is run with
               PYTHONPATH=<DIR>/python and LVMDRP_VERSION=<LABEL>, so it writes its own
               tree redux/<LABEL>/
    -par       run the two versions at the same time (default: one after the other,
               which gives the cleaner timing on a shared machine)
    -dry       check the set-up and show what would be run
    -compare   only compare two finished runs (timing and flats)

Description:

    For each version: TwilightFlats.py -link EPOCH (the masters from the sandbox into
    the version's tree), then TwilightFlats.py -epoch EPOCH, timed, with the output in
    stage1_<LABEL>.log in the current directory.  Then:

    - the total time of each run, the per-step times logged by lvmdrp (Preproc,
      Detrend, Straylight) and, since extraction and the later steps are not timed in
      the log, the time per kind of intermediate product estimated from the write times
      of the files in the ancillary directories (lvm-xflat = extraction, lvm-wflat,
      lvm-dflat = detrend, lvm-lflat = stray light, ...), written to
      stage1speed_<EPOCH>.txt;
    - the master twilight flats lvm-mfiberflat_twilight-{b,r,z} and the per-exposure
      flats lvm-fflat-* of the two runs, compared extension by extension (identical,
      or the largest relative difference).

    The speed-up branch is meant to give identical products: the extraction, the
    cosmic-ray rejection and the stray-light model are bit-identical in tests; only
    the stray-light QA figure differs.

Primary routines:

    doit
    run_version
    compare

Notes:

    Run in the conda environment lvmdrp26 with LVM_DATA_S and SAS_BASE_DIR set, from a
    scratch directory.  TwilightFlats.py must be in the same directory as this script.
    A stage-1 run of one epoch (two twilight nights) took 6.2 h of one core on a Mac
    with dev; each process needs about 11 GB.

    Both versions use the same compiled fast_median module (it is installed in the
    environment, not in the checkout); the script stops if it isn't importable,
    since the fallback is much slower and would spoil the comparison.

History:

261120 ksl Coding begun, to time the speed-up branch fast_profile_lookup at Utah

'''

import glob
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TWIFLATS = os.path.join(HERE, 'TwilightFlats.py')


def _usage_from_doc(doc):
    '''__doc__ cut just before the History: line, so that -h stays short'''
    m = re.search(r'^\s*(?:Version\s+)?History:{0,2}\s*$', doc, re.MULTILINE)
    return doc[:m.start()] if m else doc


def _tree(label, epoch):
    '''the calib directory of stage 1 and the redux directory of a version'''
    redux = os.path.join(os.environ['SAS_BASE_DIR'], 'sdsswork', 'lvm', 'spectro', 'redux', label)
    return os.path.join(redux, '0011XX', '11111', str(epoch), 'calib'), redux


def _env(code, label):
    env = dict(os.environ)
    env['PYTHONPATH'] = os.path.join(os.path.expanduser(code), 'python')
    env['LVMDRP_VERSION'] = label
    return env


def check_setup(versions):
    '''
    Description:
        True if the environment, TwilightFlats.py, both checkouts and fast_median are usable
    '''
    ok = True
    for k in ('LVM_DATA_S', 'SAS_BASE_DIR'):
        if k not in os.environ:
            print(f'Error: {k} is not set')
            ok = False
    if not os.path.isfile(TWIFLATS):
        print(f'Error: {TWIFLATS} not found')
        ok = False
    for code, label in versions:
        pkg = os.path.join(os.path.expanduser(code), 'python', 'lvmdrp')
        if not os.path.isdir(pkg):
            print(f'Error: {pkg} is not an lvmdrp checkout')
            ok = False
            continue
        r = subprocess.run([sys.executable, '-c',
                            'import lvmdrp, fast_median; print(lvmdrp.__file__)'],
                           env=_env(code, label), capture_output=True, text=True)
        if r.returncode != 0:
            print(f'Error: lvmdrp or fast_median does not import for {code}:\n{r.stderr[-500:]}')
            ok = False
            continue
        commit = subprocess.run(['git', '-C', os.path.expanduser(code), 'log', '-1', '--format=%h %s'],
                                capture_output=True, text=True).stdout.strip()
        print(f'{label}: {r.stdout.strip()}  ({commit})')
        if not r.stdout.strip().startswith(os.path.realpath(pkg)) and not r.stdout.strip().startswith(pkg):
            print(f'Error: {label} imports lvmdrp from {r.stdout.strip()}, not from {pkg}')
            ok = False
    return ok


def run_version(code, label, epoch, wait=True):
    '''
    Description:
        Links the masters and runs stage 1 of epoch with one version; returns the
        Popen of the stage-1 run (finished if wait)
    '''
    env = _env(code, label)
    subprocess.run([sys.executable, TWIFLATS, '-link', str(epoch)], env=env, check=True)
    log = open(f'stage1_{label}.log', 'w')
    log.write(f'start {time.ctime()} code {code} label {label} epoch {epoch}\n')
    log.flush()
    p = subprocess.Popen([sys.executable, TWIFLATS, '-epoch', str(epoch)], env=env,
                         stdout=log, stderr=subprocess.STDOUT)
    p.t0, p.log, p.label = time.time(), log, label
    if wait:
        _finish(p)
    return p


def _finish(p):
    p.wait()
    p.log.write(f'end {time.ctime()} elapsed {time.time() - p.t0:.0f} s exit {p.returncode}\n')
    p.log.close()
    print(f'{p.label}: stage 1 exit {p.returncode}, {(time.time() - p.t0) / 3600:.2f} h', flush=True)


def log_times(label):
    '''total time and the per-step times lvmdrp logs, from stage1_<label>.log'''
    steps, total = {}, np.nan
    if not os.path.isfile(f'stage1_{label}.log'):
        return total, steps
    for line in open(f'stage1_{label}.log', errors='ignore'):
        m = re.search(r'\[0m(\w[\w ]*?) /\S+: elapsed time: ([0-9.]+)', line)
        if m:
            steps[m.group(1)] = steps.get(m.group(1), 0.0) + float(m.group(2))
        m = re.match(r'end .* elapsed ([0-9.]+) s', line)
        if m:
            total = float(m.group(1))
    return total, steps


def product_times(label, epoch):
    '''
    Description:
        Time per kind of intermediate product (lvm-xflat, lvm-dflat, ...) from the write
        times of the files in the ancillary directories of the twilight nights: each file
        is charged the time since the file written before it
    '''
    calib, redux = _tree(label, epoch)
    files = [f for f in glob.glob(os.path.join(redux, '0011XX', '11111', '*', 'ancillary', 'lvm-*.fits'))]
    files.sort(key=os.path.getmtime)
    out, prev = {}, None
    for f in files:
        t = os.path.getmtime(f)
        kind = re.sub(r'-[brz][123]?-\d{8}\.fits$|-\d{8}\.fits$', '', os.path.basename(f))
        if prev is not None:
            out[kind] = out.get(kind, 0.0) + t - prev
        prev = t
    return out


def _compare_files(a, b):
    '''"identical", or the largest relative difference over the image extensions'''
    from astropy.io import fits
    worst = 0.0
    with fits.open(a) as ha, fits.open(b) as hb:
        for x, y in zip(ha, hb):
            if x.data is None or y.data is None:
                continue
            if x.data.tobytes() == y.data.tobytes():
                continue
            if x.data.dtype.names is not None:
                return f'{x.name} table differs'
            xa, ya = np.asarray(x.data, float), np.asarray(y.data, float)
            if xa.shape != ya.shape:
                return f'{x.name} shapes differ'
            ok = np.isfinite(xa) & np.isfinite(ya)
            if np.any(np.isfinite(xa) != np.isfinite(ya)):
                return f'{x.name}: NaNs differ'
            with np.errstate(all='ignore'):
                rel = np.abs(xa[ok] - ya[ok]) / np.maximum(np.abs(xa[ok]), 1e-30)
            worst = max(worst, float(np.max(rel)) if rel.size else 0.0)
    return 'identical' if worst == 0.0 else f'max relative difference {worst:.2e}'


def compare(epoch, label1, label2, outfile=None):
    '''
    Description:
        Timing and products of two finished runs; writes stage1speed_<epoch>.txt
    '''
    lines = [f'stage 1 of calibration epoch {epoch}: {label1} against {label2}', '']
    t1, s1 = log_times(label1)
    t2, s2 = log_times(label2)
    lines.append(f'{"":28s} {label1:>12s} {label2:>12s} {"ratio":>7s}')
    lines.append(f'{"total (s)":28s} {t1:12.0f} {t2:12.0f} {t2 / t1:7.2f}')
    for k in sorted(set(s1) | set(s2)):
        a, b = s1.get(k, np.nan), s2.get(k, np.nan)
        lines.append(f'{"logged: " + k:28s} {a:12.0f} {b:12.0f} {b / a:7.2f}')
    p1, p2 = product_times(label1, epoch), product_times(label2, epoch)
    for k in sorted(set(p1) | set(p2), key=lambda k: -p1.get(k, 0)):
        a, b = p1.get(k, np.nan), p2.get(k, np.nan)
        lines.append(f'{"files: " + k:28s} {a:12.0f} {b:12.0f} {b / a:7.2f}')
    lines.append('')
    c1, _ = _tree(label1, epoch)
    c2, _ = _tree(label2, epoch)
    for ch in 'brz':
        name = f'lvm-mfiberflat_twilight-{ch}.fits'
        a, b = os.path.join(c1, name), os.path.join(c2, name)
        res = _compare_files(a, b) if os.path.isfile(a) and os.path.isfile(b) else 'missing'
        lines.append(f'{name}: {res}')
    _, r1 = _tree(label1, epoch)
    _, r2 = _tree(label2, epoch)
    ff = sorted(glob.glob(os.path.join(r1, '0011XX', '11111', '*', 'ancillary', 'lvm-fflat-*.fits')))
    res = {}
    for a in ff:
        b = a.replace(r1, r2, 1)
        r = _compare_files(a, b) if os.path.isfile(b) else 'missing'
        res[r] = res.get(r, 0) + 1
    lines.append(f'per-exposure flats lvm-fflat ({len(ff)}): ' + ', '.join(f'{v} {k}' for k, v in res.items()))
    text = '\n'.join(lines)
    print(text)
    with open(outfile or f'stage1speed_{epoch}.txt', 'w') as f:
        f.write(text + '\n')


def doit(epoch, versions=None, parallel=False, dry_run=False, compare_only=False):
    '''
    Description:
        Runs stage 1 of epoch with both versions (unless compare_only), then compares them
    '''
    if compare_only:
        compare(epoch, versions[0][1], versions[1][1])
        return
    if not check_setup(versions):
        return
    for code, label in versions:
        calib, _ = _tree(label, epoch)
        if glob.glob(os.path.join(calib, 'lvm-mfiberflat_twilight-*.fits')):
            print(f'Error: {calib} already has twilight flats; use a new label or remove them')
            return
    if dry_run:
        for code, label in versions:
            print(f'would run: PYTHONPATH={code}/python LVMDRP_VERSION={label} {TWIFLATS} -link {epoch}; '
                  f'... -epoch {epoch} > stage1_{label}.log')
        return
    if parallel:
        procs = [run_version(code, label, epoch, wait=False) for code, label in versions]
        for p in procs:
            _finish(p)
    else:
        for code, label in versions:
            run_version(code, label, epoch, wait=True)
    compare(epoch, versions[0][1], versions[1][1])


def steer(argv):
    '''
    Description:
        Parses the command line and calls doit
    '''
    epoch, versions, parallel, dry_run, compare_only = None, None, False, False, False
    i = 1
    while i < len(argv):
        if argv[i][0:2] == '-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i] == '-par':
            parallel = True
        elif argv[i] == '-dry':
            dry_run = True
        elif argv[i] == '-epoch':
            i += 1
            epoch = int(argv[i])
        elif argv[i] == '-code':
            versions = [(argv[i + 1], argv[i + 2]), (argv[i + 3], argv[i + 4])]
            i += 4
        elif argv[i] == '-compare':
            epoch = int(argv[i + 1])
            versions = [(None, argv[i + 2]), (None, argv[i + 3])]
            compare_only = True
            i += 3
        else:
            print(f'StageOneSpeed: unknown option {argv[i]}')
            print(_usage_from_doc(__doc__))
            return
        i += 1
    if epoch is None or versions is None:
        print(_usage_from_doc(__doc__))
        return
    doit(epoch, versions, parallel=parallel, dry_run=dry_run, compare_only=compare_only)


if __name__ == '__main__':
    steer(sys.argv)
