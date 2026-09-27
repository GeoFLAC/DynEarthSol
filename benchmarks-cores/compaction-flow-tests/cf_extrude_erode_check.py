"""Extrusion-under-erosion check (T0 regression, test-cf-extrude-erode-tiny.cfg).

A sustained source feeds one vent that 10x surface diffusion erodes about as fast as lava lands, the
condition that ran the c22pwsrc0r50v025 vent's marker count away. At the last frame:

    the case erupts:            d led_extruded >= DES_MIN_EXTR (measured 1.39e4 m^2);
    markers follow the deposit: deposited (genesis 2) markers <= DES_DEP_MAX x the deposit volume at
        the initial marker density, with >= DES_MIN_DEP of them or the case tests nothing (measured
        0.94 with 68). Booking the gross deposit into the extrusive balance counts twice what
        diffusion carries off the vent, there and again as sediment on the flanks: 1.82;
    the vent does not densify:  the densest top element's marker density <= DES_DENS_MAX x frame 0's.
        Measured 1.09; 1.84 with gross booking, where erosion keeps a vent element from growing, n/V
        grows, set_surface_marker's V/n shrinks and the count compounds;
    the melt budget closes:     |d led_total - booked| <= DES_CLOSE_TOL * led_total at EVERY frame.
        Measured -5.9e-7 worst on cotopaxi with a melt-free deposit, erosion at constant phi and the
        top elements' melt change booked in led_voladv; -1.46e-3 on the Mac with a per-deposit
        phi*(V-dV)/V dilution of the facet owner (which grows by ~1/NDIMS of the deposit).

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/cf-extrude-erode-tiny-test python benchmarks-cores/compaction-flow-tests/cf_extrude_erode_check.py
DES_JSON=1 writes benchmarks-cores/cf_extrude_erode_check_<modelname>.json and exits 0/1.
"""
import glob
import json
import os
import sys

import h5py
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-extrude-erode-tiny-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
MIN_EXTR = float(os.environ.get('DES_MIN_EXTR', '5e3'))      # m^2 of melt erupted
MIN_DEP = int(os.environ.get('DES_MIN_DEP', '30'))           # deposited markers
DEP_MAX = float(os.environ.get('DES_DEP_MAX', '1.3'))
DENS_MAX = float(os.environ.get('DES_DENS_MAX', '1.3'))
CLOSE_TOL = float(os.environ.get('DES_CLOSE_TOL', '1e-5'))   # 17x the residual, 10x under the gap
BOUNDZ1 = 32      # bcflag bit of the top boundary (constants.hpp)
SLOTS = ['led_clamped', 'led_pinned_base', 'led_outflux_raw', 'led_clip', 'melt_plastic',   # as
         'led_voladv', 'led_source', 'led_pinned_top']                             # cf_facet_gate_check


def read_compaction(path):
    with open(path) as f:
        lines = [l for l in f if l.strip()]
    names = [n.split('[')[0].strip() for n in lines[0].lstrip('#').split('\t')]
    rows = np.array([np.array(l.split(), dtype=float) for l in lines if not l.lstrip().startswith('#')])
    assert rows.shape[1] == len(names), (rows.shape, len(names))
    return {n: rows[:, i] for i, n in enumerate(names)}


def markers(path):
    """Element areas, marker counts, top-element mask and deposited-marker count of one frame."""
    with h5py.File(path, 'r') as f:
        x, conn, bc = f['coordinate'][:], f['connectivity'][:], f['bcflag'][:]
        elem, gen = f['markerset.elem'][:], f['markerset.genesis'][:]
    assert x.shape[1] == 2, 'the element areas below are 2-D'
    p = x[conn]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    n = np.bincount(elem, minlength=len(conn))
    top = ((bc[conn] & BOUNDZ1) > 0).any(1)
    return area, n, top, int((gen == 2).sum())


frames = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
assert len(frames) >= 2, frames
a0, n0, top0, _ = markers(frames[0])
rho0 = n0.sum() / a0.sum()                       # initial marker density [1/m^2]
a1, n1, top1, ndep = markers(frames[-1])
dens0 = (n0 / a0)[top0].max() / rho0
dens1 = (n1 / a1)[top1].max() / rho0

d = read_compaction(MODEL + '.compaction')
m0 = d['led_total'][0]
delta = {k: d[k][-1] - d[k][0] for k in SLOTS + ['led_total', 'led_extruded', 'led_deposit']}
booked = -sum(delta[k] for k in SLOTS)
resid = (d['led_total'] - m0 + sum(d[k] - d[k][0] for k in SLOTS)) / m0   # per frame: an identity holds at every row
worst = resid[np.argmax(np.abs(resid))]
dep_ratio = ndep / (delta['led_deposit'] * rho0) if delta['led_deposit'] > 0 else float('nan')

checks = {
    'erupted': delta['led_extruded'] >= MIN_EXTR,
    'dep_teeth': ndep >= MIN_DEP,
    'deposit': dep_ratio <= DEP_MAX,
    'vent': dens1 <= DENS_MAX * dens0,
    'closure': abs(worst) <= CLOSE_TOL,
}
res = dict(model=MODEL, frames=len(frames), d_melt_extruded=delta['led_extruded'],
           d_depo_extruded=delta['led_deposit'], deposited_markers=ndep, deposit_ratio=dep_ratio,
           top_density_first=dens0, top_density_last=dens1,
           closure_last=(delta['led_total'] - booked) / m0, closure_worst=worst, checks=checks)
res['pass'] = all(checks.values())

for k, v in res.items():
    if k != 'checks':
        print(f'{k:20s} {v}')
for k, v in checks.items():
    print(f'  {k:10s} {"PASS" if v else "FAIL"}')
print('Status:', 'PASS' if res['pass'] else 'FAIL')
if JSON_MODE:
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       f'cf_extrude_erode_check_{os.path.basename(MODEL)}.json')
    with open(out, 'w') as f:
        json.dump(res, f, indent=1, default=float)
    sys.exit(0 if res['pass'] else 1)
