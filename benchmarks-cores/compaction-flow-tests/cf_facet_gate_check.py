"""Facet gate check (T0 regression: test-cf-facet-tiny.cfg, test-cf-facet-extrude-tiny.cfg).

control.compaction_facet_gate gates the facet fluxes of the nodal Darcy scheme and smooths the porosity update
among ungated, unlimited elements only (doc/dev/compaction-flow-transport.md), so:

    no gated element loses melt: between consecutive frames on an unchanged mesh, no element with
        phi <= DES_PHI_C - DES_PHI_MARGIN loses melt volume phi*A: it ends at or above
        min(phi_a*A_a/A_b, phi_c - margin) (the mesh move scales phi at constant phi*A; a compaction that
        lifts it over phi_c lets it drain back to the threshold) (boundary rows excluded: the base pin rewrites
        them and a deposit dilutes them), and one within the margin of phi_c does not end below
        phi_c - DES_PHI_MARGIN (it can cross the threshold within the interval and come back
        through the smoothed percolating row, by <= 7.5e-8 measured), and >= DES_MIN_BORDER of
        them share a node with percolating melt,
        or the case tests nothing. The gate floor is phi_c only without damage (D = 0): a
        damaged element drains to its own lower floor, so this check does not apply there;
    the phi_min clamp (nearly) never fires: |d led_clamped| <= DES_CLAMP_TOL * led_total;
    the ledger closes: |d led_total - booked| <= DES_CLOSE_TOL * led_total;
    DES_MODE=extrude also: the deposit is exactly the melt through the top facets,
        |d led_extruded - d led_outflux| <= DES_EXTR_TOL * d led_extruded (closed base, so the
        transport outflux is the top outflux), with d led_extruded >= DES_MIN_EXTR, and
        >= DES_MIN_TOP_GATED frame samples of a gated top element whose top facet carries upward
        raw flux -- where a deposit booked before the gate would differ from the transport (2-D).

DES_MODE=clamp checks the clamp alone, for the limiter cases (led_clamped is the net of phi_min creation,
negative, and phi_max removal, positive, so a case must drive only one bound). The positivity limiter's
case remeshes every frame (no frame pairs) and its damaged elements drain to their own floors by design.
With DES_PHI_MAX (the ceiling case) it also requires the initial maximum below the ceiling (a seed above
it would be clamped at step 1 on any binary) and some later frame within 1e-5 of it, or it tests nothing;
DES_CLAMP_SIDE=max there lets the phi_max clamp remove what transport pushes past the ceiling (it is not
conservative): the net d led_clamped >= -tolerance (creation cannot exceed the removal), and, as in the
default mode, no gated element loses melt and enough of them border percolating melt.

On the flag-off twin (cf-route-tiny-test, cf-extrude-tiny-test) the same check must FAIL: the soft
trap drains sub-threshold elements, and the nodal extrusion matches the outflux only to ~1e-6.

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/cf-facet-tiny-test python benchmarks-cores/compaction-flow-tests/cf_facet_gate_check.py
DES_JSON=1 writes benchmarks-cores/cf_facet_gate_check_<modelname>.json and exits 0/1.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-facet-tiny-test')
MODE = os.environ.get('DES_MODE', 'gate')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
PHI_C = float(os.environ.get('DES_PHI_C', '0.02'))
PHI_MARGIN = float(os.environ.get('DES_PHI_MARGIN', '1e-6'))
MIN_BORDER = int(os.environ.get('DES_MIN_BORDER', '3'))   # teeth: facet-tiny has 52
LOSS_TOL = float(os.environ.get('DES_LOSS_TOL', '1e-14'))    # phi round-off; the gate gives 0 exactly
CLAMP_TOL = float(os.environ.get('DES_CLAMP_TOL', '1e-12'))  # x led_total; the gate gives 0 exactly
CLOSE_TOL = float(os.environ.get('DES_CLOSE_TOL', '1e-6'))   # facet-tiny closes to ~1.5e-7, facet-
                                                             # extrude ~1e-8; 3-D ~1e-5 (not re-measured)
EXTR_TOL = float(os.environ.get('DES_EXTR_TOL', '1e-8'))     # .compaction prints 9 digits (1.6e-9 at 6e4
                                                             # m^2); case 17's flag-off twin misses by
                                                             # ~1e-4 (7.8e-5 to 1.4e-4 by host)
MIN_EXTR = float(os.environ.get('DES_MIN_EXTR', '1.0'))      # m^2: the case must erupt
MIN_TOP_GATED = int(os.environ.get('DES_MIN_TOP_GATED', '1'))
PHI_MAX = float(os.environ['DES_PHI_MAX']) if os.environ.get('DES_PHI_MAX') else None
CLAMP_SIDE = os.environ.get('DES_CLAMP_SIDE', 'both')   # 'max': phi_max removal allowed (ceiling case)
assert CLAMP_SIDE in ('both', 'max'), CLAMP_SIDE
BOUNDZ0, BOUNDZ1 = 16, 32
SLOTS = ['led_clamped', 'led_pinned_base', 'led_outflux_raw', 'led_clip',
         'led_voladv', 'led_source', 'led_pinned_top']


def measure(X, c):
    """Element area (2-D, triangles) or volume (3-D, tetrahedra)."""
    nd = c.shape[1] - 1
    p = X[:, :nd][c]
    return np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / (2.0 if nd == 2 else 6.0)


def read_compaction(path):
    with open(path) as f:
        lines = [l for l in f if l.strip()]
    names = [n.split('[')[0].strip() for n in lines[0].lstrip('#').split('\t')]
    rows = np.array([np.array(l.split(), dtype=float) for l in lines if not l.lstrip().startswith('#')])
    assert rows.shape[1] == len(names), (rows.shape, len(names))
    return {n: rows[:, i] for i, n in enumerate(names)}


d = read_compaction(MODEL + '.compaction')
m0 = d['led_total'][0]
delta = {k: d[k][-1] - d[k][0] for k in SLOTS + ['led_total', 'led_outflux', 'led_extruded']}
booked = -sum(delta[k] for k in SLOTS)

frames = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
assert len(frames) >= 2, frames
worst, border, pairs, nsub, nband = 0.0, 0, 0, 0, 0
for fa, fb in zip(frames[:-1], frames[1:]):
    with h5py.File(fa, 'r') as f:
        ca, pa, bc, Xa = f['connectivity'][:], f[record_name(f, 'liquid porosity')][:], f['bcflag'][:], f['coordinate'][:]
    with h5py.File(fb, 'r') as f:
        cb, pb, Xb = f['connectivity'][:], f[record_name(f, 'liquid porosity')][:], f['coordinate'][:]
    if ca.shape != cb.shape or not np.array_equal(ca, cb):
        continue                                       # remeshed in between: elements differ
    conn = ca.reshape(len(pa), -1)
    pa_b = pa * measure(Xa, conn) / measure(Xb, conn)  # phi at frame b's size with frame a's melt volume
    floor = np.minimum(pa_b, PHI_C - PHI_MARGIN)
    pairs += 1
    edge = ((bc[conn] & (BOUNDZ0 | BOUNDZ1)) > 0).any(1)
    sub = (pa <= PHI_C - PHI_MARGIN) & ~edge
    nsub += int(sub.sum())
    melt_node = np.zeros(len(bc), bool)
    melt_node[conn[pa > PHI_C].ravel()] = True
    border += int((sub & melt_node[conn].any(1)).sum())
    if sub.any():
        worst = max(worst, float((floor - pb)[sub].max()))
    band = (pa > PHI_C - PHI_MARGIN) & (pa <= PHI_C) & ~edge
    nband += int(band.sum())
    if band.any():
        worst = max(worst, float((floor - pb)[band].max()))

checks = {
    'no_loss': worst <= LOSS_TOL,
    'teeth': border >= MIN_BORDER,
    'clamp': abs(delta['led_clamped']) <= CLAMP_TOL * m0,
    'closure': abs(delta['led_total'] - booked) <= CLOSE_TOL * m0,
}
res = dict(model=MODEL, mode=MODE, frame_pairs=pairs, sub_threshold_checked=nsub, band_checked=nband,
           bordering_melt=border, worst_phi_loss=worst, d_melt_clamped=delta['led_clamped'],
           closure=(delta['led_total'] - booked) / m0)
if MODE == 'extrude':
    de, do = delta['led_extruded'], delta['led_outflux']
    top_gated = 0
    for fb in frames:
        with h5py.File(fb, 'r') as f:
            co, conn, phi, bc, q = (f['coordinate'][:], f['connectivity'][:], f[record_name(f, 'liquid porosity')][:],
                                    f['bcflag'][:], f['darcy flux'][:])
        assert co.shape[1] == 2, 'the top-facet sample is 2-D'
        conn = conn.reshape(len(phi), -1)
        on = (bc[conn] & BOUNDZ1) > 0
        for e in np.flatnonzero((on.sum(1) == 2) & (phi <= PHI_C)):
            a, b = conn[e][on[e]]
            n = np.array([co[a, 1] - co[b, 1], co[b, 0] - co[a, 0]])     # edge normal, length L
            n *= np.sign(n[1]) if n[1] != 0 else 1.0                     # pointing up
            top_gated += int(n @ (0.5 * (q[a] + q[b])) > 0)
    res.update(d_melt_extruded=de, d_melt_outflux=do,
               extrusion_rel=abs(de - do) / abs(de) if de else float('nan'), top_gated=top_gated)
    checks['erupted'] = de >= MIN_EXTR
    checks['extrusion'] = abs(de - do) <= EXTR_TOL * abs(de)
    checks['top_teeth'] = top_gated >= MIN_TOP_GATED
if MODE == 'clamp':
    if CLAMP_SIDE == 'both':
        checks = {'clamp': checks['clamp']}
    else:
        checks = {'clamp_net': delta['led_clamped'] >= -CLAMP_TOL * m0,
                  'no_loss': checks['no_loss'], 'teeth': checks['teeth']}
    if PHI_MAX is not None:
        peaks = []
        for fb in frames:
            with h5py.File(fb, 'r') as f:
                peaks.append(float(f[record_name(f, 'liquid porosity')][:].max()))
        res.update(phi_peak_first=peaks[0], phi_peak_later=max(peaks[1:]))
        checks['ceiling_valid'] = peaks[0] <= PHI_MAX
        checks['ceiling_teeth'] = max(peaks[1:]) >= PHI_MAX - 1e-5
res['checks'] = checks
res['pass'] = all(checks.values())

for k, v in res.items():
    if k != 'checks':
        print(f'{k:22s} {v}')
for k, v in checks.items():
    print(f'  {k:10s} {"PASS" if v else "FAIL"}')
print('Status:', 'PASS' if res['pass'] else 'FAIL')
if JSON_MODE:
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       f'cf_facet_gate_check_{os.path.basename(MODEL)}.json')
    with open(out, 'w') as f:
        json.dump(res, f, indent=1, default=float)
    sys.exit(0 if res['pass'] else 1)
