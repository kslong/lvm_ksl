#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Make twilight fiber flats with the current lvmdrp: the per-exposure flats of
whole nights (for measuring the twilight gradients, e.g. at other K-mirror
angles), or stage 1 (the master twilight flats) of calibration epochs, in a
separate version tree.

Command line usage (if any)::

    usage: TwilightFlats.py [-h] -link EPOCH [EPOCH ...]
           TwilightFlats.py [-h] [-dry] -night MJD EPOCH
           TwilightFlats.py [-h] [-np 4] -nights nights.txt
           TwilightFlats.py [-h] [-dry] -epoch EPOCH [EPOCH ...]

    -link      link the masters that stage 1 needs (bias, centroids, sigmas, model,
               wave, lsf of the 9 cameras, and the pixel masks) of the given
               calibration epochs from the sandbox into the LVMDRP_VERSION tree
    -night     the per-exposure flats (ancillary/lvm-fflat-*) of every twilight of
               night MJD (the raw directory, i.e. the SJD), made with the masters of
               calibration epoch EPOCH; no master flat is made
    -nights    as -night for every line "MJD EPOCH [comment]" of a file, as separate
               processes, NP at a time; each night logs to twiflat_<MJD>.log in the
               current directory, and nights whose log ends "exit 0" are skipped
    -epoch     stage 1 of the given calibration epochs, with the twilight nights of
               lvmcore's calibration-epochs.yaml
    -np        processes at a time for -nights (default 4; each needs ~11 GB)
    -dry       show what would be done

Description:

    Everything is written to, and the masters read from, the tree of LVMDRP_VERSION
    (redux/<version>/0011XX/11111/<epoch>/calib/), so the released calibrations are
    not touched; set it up with -link first.

    create_twilight_fiberflats is called directly, because drp calibrations
    fiberflats does not pass the calibration epochs (the twilight nights would
    default to the -m date itself).

    The per-exposure flats are measured with drp calibrations qa-twilights --trends
    (-d <version>, and -k for the position angle and the direction of the Sun).

Primary routines:

    doit
    link_masters
    do_night
    do_nights
    do_epochs

Notes:

    Run in the conda environment lvmdrp26, with LVMDRP_VERSION, LVM_DATA_S and
    SAS_BASE_DIR set.  A night takes ~7 h of one core.

History:

261115 ksl Coding begun, from run_stage1.py, run_kmirror_stage1.sh and link_1.3.2rb.sh
           of the flat-gradient study (K-mirror twilights, issue #268)

'''

import os
import re
import subprocess
import sys
import time

CAMS = [f'{c}{s}' for c in 'brz' for s in (1, 2, 3)]
KINDS = ['bias', 'centroids', 'sigmas', 'model', 'wave', 'lsf']


def _usage_from_doc(doc):
    '''__doc__ cut just before the History: line, so that -h stays short'''
    m = re.search(r'^\s*(?:Version\s+)?History:{0,2}\s*$', doc, re.MULTILINE)
    return doc[:m.start()].rstrip() + '\n' if m else doc


def _check_env():
    '''LVMDRP_VERSION, LVM_DATA_S and SAS_BASE_DIR must be set, SAS_BASE_DIR reachable'''
    ok = True
    for k in ('LVMDRP_VERSION', 'LVM_DATA_S', 'SAS_BASE_DIR'):
        if not os.environ.get(k):
            print('Error: %s is not set' % k)
            ok = False
    if ok and not os.path.isdir(os.environ['SAS_BASE_DIR']):
        print('Error: SAS_BASE_DIR=%s is not a directory (drive not mounted?)' % os.environ['SAS_BASE_DIR'])
        ok = False
    return ok


def link_masters(epochs):
    '''
    Description:
        Links the masters of each calibration epoch from the sandbox into the
        LVMDRP_VERSION tree, and the pixel masks once
    '''
    lvm = os.path.join(os.environ['SAS_BASE_DIR'], 'sdsswork', 'lvm')
    src = os.path.join(lvm, 'sandbox', 'calib')
    dst = os.path.join(lvm, 'spectro', 'redux', os.environ['LVMDRP_VERSION'], '0011XX', '11111')
    os.makedirs(dst, exist_ok=True)
    if not os.path.exists(os.path.join(dst, 'pixelmasks')):
        os.symlink(os.path.join(src, 'pixelmasks'), os.path.join(dst, 'pixelmasks'))
    n = miss = 0
    for e in epochs:
        out = os.path.join(dst, str(e), 'calib')
        os.makedirs(out, exist_ok=True)
        missing_here = 0
        for k in KINDS:
            for c in CAMS:
                f = os.path.join(src, str(e), 'lvm-m%s-%s.fits' % (k, c))
                if not os.path.isfile(f):
                    miss += 1
                    missing_here += 1
                    continue
                link = os.path.join(out, os.path.basename(f))
                if os.path.lexists(link):
                    os.remove(link)
                os.symlink(f, link)
                n += 1
        if missing_here:
            print('epoch %s: %d of %d masters missing in %s' % (e, missing_here, len(KINDS) * len(CAMS),
                                                                  os.path.join(src, str(e))))
    print('%d links, %d missing, in %s' % (n, miss, dst))


def do_night(night, epoch, dry_run=False):
    '''
    Description:
        The per-exposure twilight flats of one night with the masters of one epoch
    '''
    from lvmdrp.functions.run_calseq import create_twilight_fiberflats
    print('=== per-exposure twilight flats of night %d with the masters of epoch %d' % (night, epoch), flush=True)
    create_twilight_fiberflats(mjd=night, epochs=None, cals_mjd=epoch, skip_sequence_selection=True,
                               skip_combination=True, dry_run=dry_run)


def _done(log):
    '''True if the log of a night ends with a successful end line'''
    if not os.path.isfile(log):
        return False
    with open(log) as f:
        return any(line.startswith('end ') and line.rstrip().endswith('exit 0') for line in f)


def do_nights(filename, nproc=4):
    '''
    Description:
        Runs -night for every night of a file, nproc processes at a time
    '''
    nights = []
    with open(filename) as f:
        for line in f:
            w = line.split()
            if w and not w[0].startswith('#'):
                nights.append((int(w[0]), int(w[1])))
    todo = [(n, e) for n, e in nights if not _done('twiflat_%d.log' % n)]
    print('%d nights in %s, %d to do, %d at a time' % (len(nights), filename, len(todo), nproc), flush=True)
    running = []
    while todo or running:
        while todo and len(running) < nproc:
            n, e = todo.pop(0)
            log = open('twiflat_%d.log' % n, 'w')
            log.write('start %s\n' % time.ctime())
            log.flush()
            p = subprocess.Popen([sys.executable, os.path.abspath(__file__), '-night', str(n), str(e)],
                                 stdout=log, stderr=subprocess.STDOUT)
            running.append((p, n, log, time.time()))
            print('started night %d (epoch %d)' % (n, e), flush=True)
        time.sleep(30)
        for item in running[:]:
            p, n, log, t0 = item
            if p.poll() is not None:
                log.write('end %s elapsed %.1f h exit %d\n' % (time.ctime(), (time.time() - t0) / 3600, p.returncode))
                log.close()
                running.remove(item)
                print('night %d finished, exit %d' % (n, p.returncode), flush=True)
    print('all done %s' % time.ctime(), flush=True)


def do_epochs(epochs_list, dry_run=False):
    '''
    Description:
        Stage 1 (master twilight flats) of the given calibration epochs
    '''
    from lvmdrp.functions.run_calseq import create_twilight_fiberflats, load_epochs_file
    epochs = load_epochs_file(epochs_kind='calibration', verbose=False)
    for e in epochs_list:
        print('=== stage 1 for calibration epoch %d: twilights %s' % (e, epochs[e]['flavors']['twilight']), flush=True)
        create_twilight_fiberflats(mjd=e, epochs=epochs, cals_mjd=e, dry_run=dry_run)


def doit(mode, values, nproc=4, dry_run=False):
    '''
    Description:
        Carries out one of the modes link, night, nights or epoch
    '''
    if not _check_env():
        return
    if mode == 'link':
        link_masters(values)
    elif mode == 'night':
        do_night(values[0], values[1], dry_run=dry_run)
    elif mode == 'nights':
        do_nights(values, nproc=nproc)
    elif mode == 'epoch':
        do_epochs(values, dry_run=dry_run)


def steer(argv):
    '''
    Description:
        Parses the command line and calls doit
    '''
    mode = ''
    values = None
    nproc = 4
    dry_run = False
    i = 1
    while i < len(argv):
        if argv[i][0:2] == '-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i] == '-dry':
            dry_run = True
        elif argv[i] == '-np':
            i += 1
            nproc = int(argv[i])
        elif argv[i] in ('-link', '-epoch'):
            mode = argv[i][1:]
            values = [int(x) for x in argv[i + 1:] if x[0] != '-']
            i += len(values)
        elif argv[i] == '-night':
            if i + 2 >= len(argv):
                print('TwilightFlats: -night needs MJD EPOCH')
                return
            mode = 'night'
            values = (int(argv[i + 1]), int(argv[i + 2]))
            i += 2
        elif argv[i] == '-nights':
            i += 1
            mode = 'nights'
            values = argv[i]
        else:
            print('Unknown option :', argv[i])
            return
        i += 1
    if mode == '' or not values:
        print(_usage_from_doc(__doc__))
        return
    doit(mode, values, nproc=nproc, dry_run=dry_run)


# Next lines permit one to run the routine from the command line
if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
