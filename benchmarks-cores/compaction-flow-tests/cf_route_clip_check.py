"""Routed lower clip check (T0 regression, test-cf-route-tiny.cfg).

The one-way percolation gate zeroes div(q) > 0 in elements with phi <= phi_c; unrouted, that
created melt (.compaction led_clip), because the percolating neighbours still import it through the
shared nodes. The gate now charges the cancelled outflow to those neighbours, so:

    the gate must act: >= DES_MIN_SRC gated elements with raw div q > 0 at the last frame
        (raw div q rebuilt from the saved nodal Darcy flux; measured 6);
    led_clip must stay at round-off: |d led_clip| <= DES_CLIP_TOL * led_total  (default 1e-12;
        measured 8e-23 routed vs 3.0e-6 unrouted on the same cfg, 2026-09-24);
    the ledger must close: |d led_total - booked| <= DES_CLOSE_TOL * led_total  (default 1e-6;
        measured 5.2e-8, identical with routing off).

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/cf-route-tiny-test python benchmarks-cores/compaction-flow-tests/cf_route_clip_check.py
DES_JSON=1 writes benchmarks-cores/cf_route_clip_check_<modelname>.json and exits 0/1.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-route-tiny-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
PHI_C = float(os.environ.get('DES_PHI_C', '0.02'))
MIN_SRC = int(os.environ.get('DES_MIN_SRC', '3'))
CLIP_TOL = float(os.environ.get('DES_CLIP_TOL', '1e-12'))
CLOSE_TOL = float(os.environ.get('DES_CLOSE_TOL', '1e-6'))
SLOTS = ['led_clamped', 'led_pinned_base', 'led_outflux_raw', 'led_clip',
         'led_voladv', 'led_source', 'led_pinned_top']


def read_compaction(path):
    with open(path) as f:
        lines = [l for l in f if l.strip()]
    names = [n.split('[')[0].strip() for n in lines[0].lstrip('#').split('\t')]
    rows = np.array([np.array(l.split(), dtype=float) for l in lines if not l.lstrip().startswith('#')])
    assert rows.shape[1] == len(names), (rows.shape, len(names))
    return {n: rows[:, i] for i, n in enumerate(names)}


d = read_compaction(MODEL + '.compaction')
m0 = d['led_total'][0]
d_clip = d['led_clip'][-1] - d['led_clip'][0]
d_melt = d['led_total'][-1] - d['led_total'][0]
booked = -sum(d[k][-1] - d[k][0] for k in SLOTS)

last = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))[-1]
with h5py.File(last, 'r') as f:
    co = f['coordinate'][:]
    conn = f['connectivity'][:].reshape(-1, 3)
    q = f['darcy flux'][:]
    phi = f[record_name(f, 'liquid porosity')][:]
p = co[conn]
x1, y1, x2, y2, x3, y3 = p[:, 0, 0], p[:, 0, 1], p[:, 1, 0], p[:, 1, 1], p[:, 2, 0], p[:, 2, 1]
det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
dNdx = np.stack([y2 - y3, y3 - y1, y1 - y2], 1) / det[:, None]
dNdy = np.stack([x3 - x2, x1 - x3, x2 - x1], 1) / det[:, None]
divq = (q[conn][:, :, 0] * dNdx).sum(1) + (q[conn][:, :, 1] * dNdy).sum(1)
n_src = int(((phi <= PHI_C) & (divq > 0)).sum())

res = {
    'model': MODEL, 'last_frame': last,
    'n_gated_exporters': n_src, 'min_src': MIN_SRC,
    'melt_clip_change_rel': abs(d_clip) / m0, 'clip_tol': CLIP_TOL,
    'closure_rel': abs(d_melt - booked) / m0, 'close_tol': CLOSE_TOL,
}
res['pass'] = bool(n_src >= MIN_SRC and res['melt_clip_change_rel'] <= CLIP_TOL
                   and res['closure_rel'] <= CLOSE_TOL)
print(f"gated elements with raw div q > 0: {n_src} (need >= {MIN_SRC})")
print(f"|d led_clip| / led_total = {res['melt_clip_change_rel']:.3e} (tol {CLIP_TOL:.0e})")
print(f"|d led_total - booked| / led_total = {res['closure_rel']:.3e} (tol {CLOSE_TOL:.0e})")
print('PASS' if res['pass'] else 'FAIL')
if JSON_MODE:
    out = os.path.join('benchmarks-cores', f"cf_route_clip_check_{os.path.basename(MODEL)}.json")
    with open(out, 'w') as f:
        json.dump(res, f, indent=2)
    sys.exit(0 if res['pass'] else 1)
