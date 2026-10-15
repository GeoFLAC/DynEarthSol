"""Extruded-deposit depletion check (bc.surface_extrusion + fluid_source.melting_law): analytic.

Erupted melt solidifies like consolidated melt, so every marker the deposit seeds (genesis 2,
mat.mattype_extrusive) must carry mat.rock_melt_solid_depletion EXACTLY -- the value is copied, not
computed. test-cf-extrude-rockmelt-tiny.cfg makes the conversion inert (melt_time_in_yr = 1e12 yr),
so every other marker stays fertile to within the conversion's trace: D <= (F - m)*t/tau ~ 6e-9 over
the 12-kyr run (measured 3.6e-9). A deposit marker left fertile reads |D - D_sol| = 0.7, a host
marker wrongly given D_sol reads 0.7 -- both eight orders above the tolerances.

Usage (from the repo root):
    DES_MODEL_PATH=benchmarks-cores/cf-extrude-rockmelt-test \\
    DES_JSON=1 python benchmarks-cores/compaction-flow-tests/cf_extr_fmelt_check.py

DES_JSON=1 writes benchmarks-cores/cf_extr_fmelt_check_<modelname>.json and exits 0/1.
Param overrides (defaults = test-cf-extrude-rockmelt-tiny.cfg values): DES_DSOL, DES_MATX.
"""
import glob
import json
import os
import sys

import h5py
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-extrude-rockmelt-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'

D_SOL = float(os.environ.get('DES_DSOL', '-0.7'))   # mat.rock_melt_solid_depletion
MAT_X = int(os.environ.get('DES_MATX', '1'))        # mat.mattype_extrusive
GENESIS_DEPOSIT = 2                                 # set_surface_marker (markerset.cxx)
HOST_TOL = 1.0e-6                                   # ~280x the measured 3.6e-9 conversion trace


def main():
    files = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
    if not files:
        sys.exit(f'no {MODEL}.save.*.vtkhdf frames found')
    with h5py.File(files[-1], 'r') as h:
        m = h['VTKHDF/markerset/PointData']
        mt = m['markerset.mattype'][:]
        ge = m['markerset.genesis'][:]
        fm = m['markerset.fmelt'][:]

    dep = (ge == GENESIS_DEPOSIT) & (mt == MAT_X)
    host = mt != MAT_X
    if not dep.any():
        sys.exit(f'{files[-1]}: no deposit markers (genesis {GENESIS_DEPOSIT}, mattype {MAT_X}) -- '
                 'the case did not erupt enough to seed one, so it tests nothing')
    checks = [('deposit_fmelt_abs_err', float(np.max(np.abs(fm[dep] - D_SOL))), 0.0),
              ('host_fmelt_abs_max', float(np.max(np.abs(fm[host]))), HOST_TOL)]

    ok = True
    print(f'extruded-deposit depletion check: {os.path.basename(files[-1])}, {mt.size} markers, '
          f'{int(dep.sum())} deposit markers, D_sol = {D_SOL}')
    for name, val, tol in checks:
        good = val <= tol
        ok &= good
        print(f'  {name:24s} = {val:.3e}  (tol {tol:.0e})  {"ok" if good else "FAIL"}')

    if JSON_MODE:
        out = os.path.join('benchmarks-cores', f'cf_extr_fmelt_check_{os.path.basename(MODEL)}.json')
        with open(out, 'w') as f:
            json.dump({'model': MODEL, 'frame': files[-1], 'nmarker': int(mt.size),
                       'ndeposit': int(dep.sum()), 'D_sol': D_SOL,
                       'checks': {n: {'value': v, 'tol': t} for n, v, t in checks},
                       'pass': bool(ok)}, f, indent=1)
        print(f'verdict -> {out}')

    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


main()
