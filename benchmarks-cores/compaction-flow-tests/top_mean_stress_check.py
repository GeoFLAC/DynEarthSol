"""Top-row mean stress check (T0 regression, test-top-mean-stress-tiny.cfg).

Uniform elastic shortening of a free-topped box without gravity has a uniform exact state, so at the
last frame the elements touching the top boundary (side-wall elements excluded) must carry the
interior's stress:

    teeth:    the interior is loaded, sxx_int <= -DES_MIN_MPA (measured -98.2 MPa);
    top row:  |sxx_top / sxx_int - 1| <= DES_TOP_TOL (measured 2.0e-4).

The top row froze at +0.008 MPa (ratio -8e-5) when correct_surface_element left each top element's
volume_old equal to its volume: the maxwell update's dv = volume/volume_old - 1 was 0 there.

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/top-mean-stress-test python benchmarks-cores/compaction-flow-tests/top_mean_stress_check.py
DES_JSON=1 writes benchmarks-cores/top_mean_stress_check_<modelname>.json and exits 0/1.
"""
import glob
import json
import os
import sys

import h5py
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/top-mean-stress-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
MIN_MPA = float(os.environ.get('DES_MIN_MPA', '10'))       # a guess: loaded, far below the -98.2 measured
TOP_TOL = float(os.environ.get('DES_TOP_TOL', '0.01'))     # 50x the measured deviation
BOUNDX = 1 | 2    # bcflag bits of the x walls (constants.hpp)
BOUNDZ1 = 32      # bcflag bit of the top boundary

frames = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
assert len(frames) >= 2, frames
with h5py.File(frames[-1], 'r') as f:
    conn, bc, s = f['connectivity'][:], f['bcflag'][:], f['stress'][:]
    t_yr = float(f['time_yr'][0])
top = ((bc[conn] & BOUNDZ1) > 0).any(1)
wall = ((bc[conn] & BOUNDX) > 0).any(1)
sel_top, sel_int = top & ~wall, ~top & ~wall
assert sel_top.sum() > 0 and sel_int.sum() > 0, (sel_top.sum(), sel_int.sum())
sxx = s[:, 0] / 1e6
sxx_top, sxx_int = sxx[sel_top].mean(), sxx[sel_int].mean()
ratio = sxx_top / sxx_int

checks = {'teeth': sxx_int <= -MIN_MPA, 'top_row': abs(ratio - 1.0) <= TOP_TOL}
res = dict(model=MODEL, frames=len(frames), time_yr=t_yr, n_top=int(sel_top.sum()),
           n_interior=int(sel_int.sum()), sxx_top_mpa=sxx_top, sxx_interior_mpa=sxx_int,
           ratio=ratio, checks=checks)
res['pass'] = all(checks.values())

for k, v in res.items():
    if k != 'checks':
        print(f'{k:18s} {v}')
for k, v in checks.items():
    print(f'  {k:10s} {"PASS" if v else "FAIL"}')
print('Status:', 'PASS' if res['pass'] else 'FAIL')
if JSON_MODE:
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       f'top_mean_stress_check_{os.path.basename(MODEL)}.json')
    with open(out, 'w') as f:
        json.dump(res, f, indent=1, default=float)
    sys.exit(0 if res['pass'] else 1)
