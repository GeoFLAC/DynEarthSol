#!/usr/bin/env python3
"""Check that slant-boundary velocity conditions hold at every saved step, alone and at corners.

    python3 tests/functional/bc/check_slant_corners.py ./dynearthsol3d --ndims 3 [--workdir DIR]

Each case runs the current executable alone, six steps with a frame every two, on the
meshes of run_bc_cases.py. At every frame and every node on exactly the listed sides, each
slant boundary there must move at its value along its unit normal (code 11: its unit
horizontal normal), and each side wall or z side that holds its normal must keep its value.
Frame 0 alone is not enough: a condition applied only in part drifts over the steps.

Cases: a lone n0 node with codes 1 and 11; n0 at its edge with x1 and with z1, both holding
nonzero normals; and in 3D, the edge of two slant boundaries, n0 and n1, for every pair of
codes 1 and 11.
"""
import argparse
import itertools
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from run_bc_cases import base
from des_test_utils import run_des

BITS = dict(x0=1, x1=2, y0=4, y1=8, z0=16, z1=32, n0=64, n1=128)
N0, N1 = 1.2e-9, 7e-10


def cases(nd):
    """(name, mesh, bc, the sides of the checked nodes)."""
    found = []
    for code in ('1', '11'):
        free = dict(vbc_x0='0', vbc_x1='0', vbc_z0='0', vbc_z1='0', vbc_n0=code, vbc_val_n0=repr(N0))
        if nd == 3:
            free.update(vbc_y0='0', vbc_y1='0')
        found.append((f'lone-c{code}', 'cut', free, ('n0',)))
    for side in ('x1', 'z1'):
        found.append((f'n0-{side}', 'cut', {f'vbc_{side}': '1', 'vbc_n0': '1', 'vbc_val_n0': repr(N0)},
                      ('n0', side)))
    if nd == 3:
        for c0, c1 in itertools.product(('1', '11'), repeat=2):
            found.append((f'n0-c{c0}-n1-c{c1}', 'cuts',
                          dict(vbc_n0=c0, vbc_val_n0=repr(N0), vbc_n1=c1, vbc_val_n1=repr(N1)),
                          ('n0', 'n1')))
    return found


def check(folder, nd, cfg, sides):
    import h5py
    import numpy as np
    frames = sorted(folder.glob('bc.save.*.vtkhdf'))
    if len(frames) < 3:
        raise RuntimeError('{} frames'.format(len(frames)))
    flag_set = sum(BITS[s] for s in sides)
    worst = 0.0
    for path in frames:
        with h5py.File(path, 'r') as stream:
            grid = stream['VTKHDF/grid']
            flag = grid['PointData/bcflag'][()]
            v = grid['PointData/velocity'][()].reshape(flag.size, -1)[:, :nd]
            normals = stream['boundary normals'][()].reshape(-1, nd)
        on = flag == flag_set
        if not on.any():
            raise RuntimeError('no node lies on {} only'.format('+'.join(sides)))
        for side in sides:
            value = float(cfg['bc']['vbc_val_' + side])
            if side[0] == 'n':
                n = normals[BITS[side].bit_length() - 1].copy()
                if cfg['bc']['vbc_' + side] == '11':
                    n[-1] = 0
                n /= np.linalg.norm(n)
                got = v[on] @ n
            else:
                got = v[on, dict(x=0, y=1, z=nd - 1)[side[0]]]
            off = float(np.max(np.abs(got - value)))
            if off > 1e-9 * abs(value):
                raise RuntimeError('{} at {}: {} m/s instead of {} at {} nodes'.format(
                    side, path.name, got.tolist(), value, int(on.sum())))
            worst = max(worst, off)
    return '{} frames, {} nodes, off by at most {:.2g} m/s'.format(len(frames), int(on.sum()), worst)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('exe', type=Path)
    p.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    p.add_argument('--workdir', type=Path)
    a = p.parse_args()
    work = a.workdir or Path(tempfile.mkdtemp(prefix='slant-corners-'))
    failed = 0
    for name, mesh, bc, sides in cases(a.ndims):
        cfg = base(a.ndims, mesh)
        cfg['bc'].update(bc)
        folder = work/f'{a.ndims}d-{name}'
        try:
            run_des(a.exe, folder, 'bc', cfg)
            print('PASS {}d-{}: {}'.format(a.ndims, name, check(folder, a.ndims, cfg, sides)))
        except Exception as error:
            failed += 1
            print('FAIL {}d-{}: {}'.format(a.ndims, name, error))
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
