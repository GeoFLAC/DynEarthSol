#!/usr/bin/env python
'''Check that the current tools and DES still use the output of an earlier build.

usage: python tests/backward-compat/check_backward_compat.py OLD_DIR EXE [-w WORK] [-y]

OLD_DIR holds the output of compat-2d.cfg (model "compat") from an earlier build, in
either format; EXE is the current dynearthsol2d. The check
  1. converts every frame to .vtu and .vtp: des-binary frames with 2vtk-legacy.py,
     .vtkhdf frames with 2vtk.py, which reads them through Dynearthsol.py;
  2. converts the last checkpoint with utils/convert_checkpoint.py: the last .chkpt
     file, or for a build without them the last frame that holds the checkpoint,
     with its marker file if the build wrote the markers apart;
  3. restarts EXE from it for one more frame, whose datasets must be finite; the run's first
     frame, which repeats the checkpoint's step, must hold the checkpoint's strain rate,
     viscosity, stress, plastic strain and plastic strain rate (with -y, a non-zero one);
  3a. for a frame of revision 5.1, restarts EXE from the unconverted frame too, which
     compat-2d.cfg's velocity walls allow, and requires the frames of step 3's restart;
  4. converts that frame with 2vtk.py.
It stops at the first step that fails. WORK (default: a new temporary directory)
receives the converted files and the restarted run.
'''
import argparse
import glob
import os
import re
import subprocess
import sys
import tempfile

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'utils'))
from convert_checkpoint import FILE_REVISION, PAIR_REVISION   # the revisions' one place
SIDE_SUPPORT_DIRECT = 1   # the restart revision before the side wall support reference
MODEL = 'compat'
CFG = os.path.join(HERE, 'compat-2d.cfg')
TIMEOUT = 900       # seconds per command; the case runs in seconds


def fail(msg):
    sys.exit('FAIL: ' + msg)


def run(cmd, cwd, what):
    r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       universal_newlines=True, timeout=TIMEOUT)
    if r.returncode != 0:
        fail('%s exited with %d:\n%s' % (what, r.returncode, r.stdout[-3000:]))
    return r.stdout


def frames(old, kind, required=True):
    '''The frame numbers of OLD_DIR's save or chkpt files, and whether they are .vtkhdf.'''
    pat = re.compile(r'%s\.%s\.(\d{6})(\.vtkhdf)?$' % (MODEL, kind))
    found = [pat.match(os.path.basename(f)) for f in glob.glob(os.path.join(old, '%s.%s.*' % (MODEL, kind)))]
    found = [m for m in found if m]
    if not found:
        if not required:
            return [], False
        fail('no %s.%s.* files in %s' % (MODEL, kind, old))
    if len({bool(m.group(2)) for m in found}) != 1:
        fail('%s holds both des-binary and .vtkhdf %s files' % (old, kind))
    return sorted(int(m.group(1)) for m in found), bool(found[0].group(2))


def last_checkpoint(old, saves, is_vtkhdf):
    '''The frame of the last checkpoint: of the last .chkpt file, or, where the build wrote
    the checkpoint into the frames, of the last frame that holds "segment".'''
    chkpts, _ = frames(old, 'chkpt', required=False)
    if chkpts:
        return chkpts[-1]
    if is_vtkhdf:
        for f in reversed(saves):
            with h5py.File(os.path.join(old, '%s.save.%06d.vtkhdf' % (MODEL, f)), 'r') as h:
                if 'segment' in h:
                    return f
    fail('%s holds no checkpoint' % old)


def convert(tool, model, outdir, numbers):
    '''Run TOOL (2vtk.py or 2vtk-legacy.py) on MODEL into OUTDIR; each frame of NUMBERS must
    give a .vtu and a .vtp file.'''
    os.makedirs(outdir, exist_ok=True)
    run([sys.executable, os.path.join(ROOT, tool), '-c', '-m', model], outdir, tool)
    name = os.path.basename(model)
    for f in numbers:
        for ext in ('vtu', 'vtp'):
            out = os.path.join(outdir, '%s.%06d.%s' % (name, f, ext))
            if not os.path.isfile(out):
                fail('%s wrote no %s' % (tool, out))


def check_first_frame(old, work, last, is_vtkhdf, yielding):
    '''The restarted run's first frame repeats the checkpoint's step from the values the restart
    read, which frame last + 1 does not show. It must hold the checkpoint's strain rate,
    viscosity, stress and plastic strain, and its plastic strain rate: the frame's own, where the
    frame holds the checkpoint; for a pair, the window's rate of an averaged frame and the
    increment over the step's dt otherwise. With YIELDING, that rate must be non-zero somewhere,
    or this check covers nothing. Returns a note.'''
    converted = os.path.join(work, 'restart', '%s.save.%06d.vtkhdf' % (MODEL, last))
    first = os.path.join(work, 'run', 'rst.save.%06d.vtkhdf' % last)
    if not os.path.isfile(first):
        fail('the restart wrote no %s' % first)
    pair = True
    if is_vtkhdf:
        with h5py.File(os.path.join(old, '%s.save.%06d.vtkhdf' % (MODEL, last)), 'r') as h:
            pair = int(h.attrs['revision']) <= PAIR_REVISION
    with h5py.File(converted, 'r') as c, h5py.File(first, 'r') as r:
        for name in ('strain-rate', 'viscosity', 'stress', 'plastic strain'):
            if not np.array_equal(c[name][()].reshape(-1), r[name][()].reshape(-1)):
                fail('%s: %s differs from the checkpoint\'s' % (first, name))
        rate = c['plastic strain-rate'][()]
        if yielding and not np.any(rate):
            fail('frame %d of %s holds no plastic strain rate, and -y asks for one' % (last, old))
        averaged = 'stress averaged' in c
        if pair and not averaged:
            rate = rate / c['dt'][0]
        # An averaged pair's rate went through * dt in the converter and / dt in DES: a few
        # roundings, far below 1e-12.
        if not np.allclose(r['plastic strain-rate'][()], rate, rtol=1e-12, atol=0):
            fail('%s: plastic strain-rate is not the checkpoint\'s %s' % (
                first, 'rate' if averaged or not pair else 'increment over its dt'))
    return ('the first restarted frame holds the checkpoint\'s fields and its plastic strain rate '
            '(%s, max %.3e)' % ('a frame' if not pair else 'an averaged pair' if averaged else 'a pair',
                               np.abs(rate).max()))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('old', help='directory with the earlier build\'s output of compat-2d.cfg')
    p.add_argument('exe', help='the current dynearthsol2d')
    p.add_argument('-w', dest='work', help='work directory (default: a new temporary one)')
    p.add_argument('-y', dest='yielding', action='store_true',
                   help='the checkpoint\'s step yields: its plastic strain rate must be non-zero')
    args = p.parse_args()
    old = os.path.abspath(args.old)
    exe = os.path.abspath(args.exe)
    work = os.path.abspath(args.work or tempfile.mkdtemp(prefix='compat-'))
    for sub in ('restart', 'run'):
        os.makedirs(os.path.join(work, sub), exist_ok=True)

    # 1. every frame converts
    saves, is_vtkhdf = frames(old, 'save')
    tool = '2vtk.py' if is_vtkhdf else '2vtk-legacy.py'
    convert(tool, os.path.join(old, MODEL), os.path.join(work, 'vtk'), saves)
    print('1. %s converted %d %s frames' % (tool, len(saves), '.vtkhdf' if is_vtkhdf else 'des-binary'))

    # 2. the last checkpoint converts
    last = last_checkpoint(old, saves, is_vtkhdf)
    msg = run([sys.executable, os.path.join(ROOT, 'utils', 'convert_checkpoint.py'),
               os.path.join(old, MODEL), str(last), '-o', os.path.join(work, 'restart')],
              work, 'convert_checkpoint.py')
    marker = '%s.marker.%06d.vtkhdf' % (MODEL, last)
    if (os.path.isfile(os.path.join(old, marker))
            and not os.path.isfile(os.path.join(work, 'restart', marker))):
        fail('convert_checkpoint.py did not copy %s' % marker)
    print('2. ' + msg.splitlines()[0])

    # 3. the current DES restarts from it and writes one more finite frame
    # The step as the restart takes it, from the converted frame. The restart averages as its run
    # did: an averaged run writes frames only on quality-check steps, which step + 100 may miss.
    with h5py.File(os.path.join(work, 'restart', '%s.save.%06d.vtkhdf' % (MODEL, last)), 'r') as h:
        step = int(h['steps'][0])
        averaged = 'stress averaged' in h
    keys = ('[sim]\nis_restarting = yes\nrestarting_from_modelname = %s\nrestarting_from_frame = %d\n'
            'is_outputting_averaged_fields = %s\n'
            % (os.path.join(work, 'restart', MODEL), last, 'yes' if averaged else 'no'))
    cfg = open(CFG).read()
    cfg = re.sub(r'^max_steps = .*$', 'max_steps = %d' % (step + 100), cfg, flags=re.M)
    cfg = re.sub(r'^modelname = .*$', 'modelname = rst', cfg, flags=re.M)
    if '[sim]\n' not in cfg:
        fail('%s has no "[sim]" line for the restart keys' % CFG)
    cfg = cfg.replace('[sim]\n', keys, 1)
    with open(os.path.join(work, 'run', 'rst.cfg'), 'w') as f:
        f.write(cfg)
    run([exe, 'rst.cfg'], os.path.join(work, 'run'), os.path.basename(exe))
    new = os.path.join(work, 'run', 'rst.save.%06d.vtkhdf' % (last + 1))
    if not os.path.isfile(new):
        fail('the restart wrote no %s' % new)
    if os.path.isfile(os.path.join(work, 'run', 'rst.save.000000.vtkhdf')):
        fail('the run wrote frame 0: it started from step 0, not from the checkpoint')
    # Every dataset but reference_frame_time, which is infinite without a time interval.
    with h5py.File(new, 'r') as h:
        new_step = int(h['steps'][0])
        bad = []
        def check(name, obj):
            if (isinstance(obj, h5py.Dataset) and obj.dtype.kind == 'f'
                    and name.split('/')[-1] != 'reference_frame_time'
                    and not np.all(np.isfinite(obj[()]))):
                bad.append(name)
        for group in ('VTKHDF', 'Checkpoint'):
            h[group].visititems(check)
    if new_step != step + 100:
        fail('%s is step %d, not %d' % (new, new_step, step + 100))
    if bad:
        fail('%s has non-finite values in %s' % (new, ', '.join(bad)))
    print('3. %s restarted from frame %d (step %d) and wrote frame %d, all fields finite'
          % (os.path.basename(exe), last, step, last + 1))
    print('   ' + check_first_frame(old, work, last, is_vtkhdf, args.yielding))

    # 3a. a frame of restart revision 1 restarts directly, to the converted restart's bits
    if is_vtkhdf:
        with h5py.File(os.path.join(old, '%s.save.%06d.vtkhdf' % (MODEL, last)), 'r') as h:
            revision = (int(h.attrs['revision']), int(h.attrs.get('restart_revision', 0)))
        if revision == (FILE_REVISION, SIDE_SUPPORT_DIRECT):
            direct = cfg
            for a, b in (('modelname = rst', 'modelname = direct'),
                         ('restarting_from_modelname = %s' % os.path.join(work, 'restart', MODEL),
                          'restarting_from_modelname = %s' % os.path.join(old, MODEL))):
                if a not in direct:
                    fail('the restart cfg has no "%s" for the direct restart' % a)
                direct = direct.replace(a, b, 1)
            with open(os.path.join(work, 'run', 'direct.cfg'), 'w') as f:
                f.write(direct)
            run([exe, 'direct.cfg'], os.path.join(work, 'run'), os.path.basename(exe))
            for frame in (last, last + 1):
                a, b = (os.path.join(work, 'run', '%s.save.%06d.vtkhdf' % (m, frame))
                        for m in ('rst', 'direct'))
                with h5py.File(a, 'r') as x, h5py.File(b, 'r') as y:
                    names = []
                    x.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
                    differ = [n for n in names if n.split('/')[-1] not in ('walltime_sec', 'frame id')
                              and n.split('/')[0] != 'provenance'
                              and (n not in y or x[n][()].tobytes() != y[n][()].tobytes())]
                if differ:
                    fail('the direct restart differs from the converted one in frame %d: %s'
                         % (frame, ', '.join(differ)))
            print('3a. %s restarted directly from the frame of revision %d.%d, to the bits of '
                  'the converted restart' % (os.path.basename(exe), *revision))

    # 4. the current 2vtk.py converts the restarted run's new frame
    convert('2vtk.py', os.path.join(work, 'run', 'rst'), os.path.join(work, 'vtk-rst'), [last + 1])
    print('4. 2vtk.py converted the restarted frame %d' % (last + 1))


if __name__ == '__main__':
    main()
