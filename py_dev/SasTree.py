#!/usr/bin/env python
# coding: utf-8

'''
                    Space Telescope Science Institute

Synopsis:

Make a private SAS tree for reductions whose redux directory can't be created in the
real SAS: everything is a link to the real SAS except redux/<label>, which is a real
directory of one's own.

Command line usage (if any)::

    usage: SasTree.py [-h] [-dry] [-sas REAL_SAS] [-out DIR] AREA LABEL

    AREA       directory to make the tree in; the tree is AREA/sas/
    LABEL      the version label (LVMDRP_VERSION, or drpver in lvmdrp.yaml), e.g. 2.0.0dev
    -sas       the real SAS_BASE_DIR to link to (default: $SAS_BASE_DIR)
    -out       where the real output directory goes, e.g. a directory of one's own in the
               real redux (redux/knox/xdev_2.0.0dev); redux/LABEL in the tree links to it.
               Default: a directory in the tree itself
    -dry       show what would be done

Description:

    Under AREA/sas/sdsswork/ every entry of the real sdsswork/ is linked, except lvm/;
    under lvm/ every entry except spectro/; under spectro/ every entry except redux/;
    and redux/ holds links to the real redux versions plus the real directory LABEL.
    So raw data (data/), the sandbox with every calibration set (lvm/sandbox/) and the
    other reductions are read through links, and only redux/LABEL is written.

    With -out, redux/LABEL is a link to that directory instead. Putting it inside a redux
    directory one owns on the same disk (e.g. -out $SAS_BASE_DIR/sdsswork/lvm/spectro/
    redux/knox/xdev_2.0.0dev) keeps the output where the compute nodes see it and where
    there is room, and when redux/LABEL can be created it is a rename (mv) on that disk.

    Then:

        export SAS_BASE_DIR=AREA/sas/

    and drp (or Reduce.py) reads and writes as with the real SAS. A calibration set
    named relative to $SAS_BASE_DIR/sdsswork/lvm/ (e.g. sandbox/calib_2.0.0dev in
    lvmdrp.yaml) is found through the sandbox link. When the real redux/LABEL exists,
    copy AREA/sas/sdsswork/lvm/spectro/redux/LABEL there and set SAS_BASE_DIR back.

    Running it again adds links for new entries of the real SAS and keeps what is there.

Primary routines:

    doit
    make_tree

Notes:

    The paths recorded in the products (CALIBDIR, the drpall location column) contain
    AREA/sas, not the real SAS path. Stage 1 of 45 calibration epochs needs about
    170 GB in redux/LABEL.

History:

261121 ksl Coding begun, from the pass-2 setup_tree.sh of the two-epoch flat-field test
           (twilight-only calibrations at Utah, issue #268)
261121 ksl Added -out, to keep the output in a redux directory one owns (e.g. redux/knox/...)

'''

import os
import re
import sys


def _usage_from_doc(doc):
    '''__doc__ cut just before the History: line, so that -h stays short'''
    m = re.search(r'^\s*(?:Version\s+)?History:{0,2}\s*$', doc, re.MULTILINE)
    return doc[:m.start()].rstrip() + '\n' if m else doc


def _link_entries(src, dst, skip, dry_run):
    '''
    Description:
        Links every entry of directory src into dst, except the names in skip and those
        dst already has; returns the number of links made
    '''
    n = 0
    for name in sorted(os.listdir(src)):
        if name in skip or os.path.lexists(os.path.join(dst, name)):
            continue
        if not dry_run:
            os.symlink(os.path.join(src, name), os.path.join(dst, name))
        n += 1
    return n


def make_tree(area, label, real_sas, out_dir=None, dry_run=False):
    '''
    Description:
        Makes AREA/sas/ as described above and returns its path
    '''
    real = os.path.join(os.path.abspath(real_sas), 'sdsswork')
    tree = os.path.join(os.path.abspath(area), 'sas')
    if os.path.realpath(tree).startswith(os.path.realpath(os.path.abspath(real_sas)) + os.sep):
        print('Error: the tree %s would be inside the real SAS %s' % (tree, real_sas))
        return None
    levels = [('sdsswork', 'lvm'), (os.path.join('sdsswork', 'lvm'), 'spectro'),
              (os.path.join('sdsswork', 'lvm', 'spectro'), 'redux'),
              (os.path.join('sdsswork', 'lvm', 'spectro', 'redux'), label)]
    for rel, keep in levels:
        src = os.path.join(os.path.dirname(real), rel)
        dst = os.path.join(tree, rel)
        if not os.path.isdir(src):
            print('Error: %s not found' % src)
            return None
        if not dry_run:
            os.makedirs(dst, exist_ok=True)
        n = _link_entries(src, dst, {keep}, dry_run)
        print('%s: %d links%s' % (dst, n, ' (dry run)' if dry_run else ''))
    out = os.path.join(tree, 'sdsswork', 'lvm', 'spectro', 'redux', label)
    if out_dir:
        out_dir = os.path.abspath(out_dir)
        if os.path.lexists(out) and not (os.path.islink(out) and os.readlink(out) == out_dir):
            print('Error: %s exists and is not a link to %s; remove it first' % (out, out_dir))
            return None
        if not dry_run:
            os.makedirs(out_dir, exist_ok=True)
            if not os.path.lexists(out):
                os.symlink(out_dir, out)
        print('redux/%s: %s -> %s (real directory)' % (label, out, out_dir))
    else:
        if os.path.islink(out):
            print('Error: %s is a link; remove it first' % out)
            return None
        if not dry_run:
            os.makedirs(out, exist_ok=True)
        print('redux/%s: %s (real directory)' % (label, out))
    print('\nNow:  export SAS_BASE_DIR=%s/' % tree)
    return tree


def doit(area, label, real_sas=None, out_dir=None, dry_run=False):
    '''
    Description:
        Checks the real SAS and makes the tree
    '''
    real_sas = real_sas or os.environ.get('SAS_BASE_DIR')
    if not real_sas or not os.path.isdir(real_sas):
        print('Error: no real SAS (give -sas, or set SAS_BASE_DIR): %s' % real_sas)
        return None
    return make_tree(area, label, real_sas, out_dir=out_dir, dry_run=dry_run)


def steer(argv):
    '''
    Description:
        Parses the command line and calls doit
    '''
    real_sas = None
    out_dir = None
    dry_run = False
    words = []
    i = 1
    while i < len(argv):
        if argv[i][0:2] == '-h':
            print(_usage_from_doc(__doc__))
            return
        elif argv[i] == '-dry':
            dry_run = True
        elif argv[i] == '-sas':
            i += 1
            real_sas = argv[i]
        elif argv[i] == '-out':
            i += 1
            out_dir = argv[i]
        elif argv[i][0] == '-':
            print('Error: unknown switch %s' % argv[i])
            return
        else:
            words.append(argv[i])
        i += 1
    if len(words) != 2:
        print(_usage_from_doc(__doc__))
        return
    doit(words[0], words[1], real_sas=real_sas, out_dir=out_dir, dry_run=dry_run)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        steer(sys.argv)
    else:
        print(__doc__)
