"""Compaction flow BACKGROUND-FLUX invariant check (T0 regression, analytic, the case runs 6 kyr; the check reads the frames of its last 2 kyr).

On a uniform-phi0 column (benchmarks-cores/compaction-flow-tests/test-cf-noflow.cfg: the melt-blob amplitude set
to zero) the pore pressure relaxes onto the ref_pressure lithostat attractor and the column
carries the analytic McKenzie background segregation flux
    q0 = perm0 * phi0^n * delta_rho_eff * g / eta_f
UNIFORMLY upward (delta_rho_eff from the ref_pressure gradient: rho0 - fluid_rho0 = 600 for
ref_pressure_option 1 in this cfg; the thermal-expansion-corrected value for option 3).
The lithostat-centered psi projection makes this exact to ~7 digits in the interior
(measured 2026-07-03: median qz/q0 - 1 = -3.0e-7, interior spread 3.2e-5*q0, lateral (legacy path; the flag-on default settles ~3.9e-5 off nominal as phi self-adjusts)
|qx| < 5e-5*q0, interior |phi*J-phi0|/phi0 < 5e-6). Any regression in the projection
centering, the flux coefficients, the no-flux/valve BCs, or the porosity transport shows up
here orders of magnitude above those floors. Boundary bands (top drain/relaxation, bottom
reservoir) are excluded by the interior mask (central 50% in z).

Checks (the frames of the last 2 kyr, DES_WINDOW_FRAMES = 21; the phi check reads the last frame):
    |mean over the frames of median(qz_interior)/q0 - 1| <= DES_QZ_TOL (default 1e-4)
    largest spread(qz_interior)/q0    <= DES_SPREAD_TOL (default 1e-3)
    largest max|qx_interior|/q0       <= DES_QX_TOL   (default 1e-3)
    max|phi*J - phi0|/phi0 interior   <= DES_PHI_TOL  (default 1e-4; J = volume/vol_ref: the mesh move keeps
                                                     phi*volume, so the elastic swing moves phi, not phi*J)

Run from the DynEarthSol/ root with a python carrying h5py+numpy (e.g. the conda one):
    DES_MODEL_PATH=path/to/output/cf-noflow-test \
        python benchmarks-cores/compaction-flow-tests/cf_noflow_check.py
DES_JSON=1 writes benchmarks-cores/cf_noflow_check_<modelname>.json and exits 0/1
(regression mode).
Param overrides (defaults = test-cf-noflow.cfg values): DES_PHI0, DES_PERM0, DES_NPERM,
DES_ETAF, DES_DRHO_EFF, DES_G.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

BASE = '/VTKHDF/Assembly/grid/grid/'

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-noflow-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
# 1e-4 since the compaction_solid_vel_state default (2026-08-20): the settled flag-on state
# self-adjusts phi slightly during its startup transient, landing the median 3.9e-5 off
# the NOMINAL analytic q0 (legacy read 6.7e-6; measured on the 2-kyr extended column).
# 2.5x headroom on the measured value; the spread/qx/phi invariants keep their pins.
QZ_TOL = float(os.environ.get('DES_QZ_TOL', '1e-4'))
SPREAD_TOL = float(os.environ.get('DES_SPREAD_TOL', '1e-3'))
# test-cf-noflow runs viscous as the Maxwell update (control.compaction_viscous_as_maxwell), so the
# start-up transient of qz_spread is long: about 1.3e-2 at 0.5 kyr, 1.1e-3 at 2 kyr, 4e-4 at 4 kyr,
# 2e-4 to 3e-4 after 5 kyr. The median flux also swings by up to 2e-4, with a period near 1.9 kyr,
# about a settled value 6e-5 below q0. So the check reads the frames of the last 2 kyr of the 6-kyr
# run: the mean of the median over one swing, and the largest spread. One frame gave a verdict that
# depended on the end time of the run. DEV(provisional, 2026-12-22): these numbers are from one host
# (clang, arm64); test-cf-noflow.cfg.
WINDOW = int(os.environ.get('DES_WINDOW_FRAMES', '21'))   # 2 kyr of the cfg's 100-yr frames
QX_TOL = float(os.environ.get('DES_QX_TOL', '1e-3'))
PHI_TOL = float(os.environ.get('DES_PHI_TOL', '1e-4'))

PHI0 = float(os.environ.get('DES_PHI0', '0.03'))
PERM0 = float(os.environ.get('DES_PERM0', '1e-9'))
NPERM = float(os.environ.get('DES_NPERM', '3.0'))
ETAF = float(os.environ.get('DES_ETAF', '1e1'))
DRHO_EFF = float(os.environ.get('DES_DRHO_EFF', '600.0'))   # ref_pressure_option 1: rho0 - fluid_rho0
G = float(os.environ.get('DES_G', '9.81'))

Q0 = PERM0 * PHI0 ** NPERM * DRHO_EFF * G / ETAF   # background Darcy flux


def frame_numbers(path):
    """median(qz)/q0 - 1, spread(qz)/q0, max|qx|/q0 and the phi drift in the interior of one frame"""
    with h5py.File(path, 'r') as h:
        q = h[BASE + 'PointData/darcy flux'][:]
        phi = h[record_name(h, 'liquid porosity')][:]
        vol_ref = h[BASE + 'CellData/vol ref'][:]
        pts = h[BASE + 'Points'][:]
        conn_flat = h[BASE + 'Connectivity'][:]

    # VTK points are always 3-column; in 2-D the third component is zero and z is column 1
    # (triangles, 3 nodes/elem); in 3-D z is column 2 (tets, 4 nodes/elem).
    is2d = bool(np.allclose(pts[:, 2], 0.0))
    zcol = 1 if is2d else 2
    conn = conn_flat.reshape(-1, 3 if is2d else 4)

    z = pts[:, zcol]
    zc = pts[conn, zcol].mean(axis=1)
    zmin, zmax = z.min(), z.max()
    lo, hi = zmin + 0.25 * (zmax - zmin), zmax - 0.25 * (zmax - zmin)
    in_n = (z > lo) & (z < hi)
    in_e = (zc > lo) & (zc < hi)

    # Nodal vectors share the coordinate layout: z-component = column zcol (VTK pads 2-D
    # vectors to 3 columns with a zero third component).
    qz = q[in_n, zcol]
    qz_med = np.median(qz) / Q0 - 1.0
    spread = (qz.max() - qz.min()) / Q0
    lateral = [c for c in range(q.shape[1]) if c != zcol and not np.allclose(q[:, c], 0.0)]
    qx_max = max((np.max(np.abs(q[in_n, c])) for c in lateral), default=0.0) / Q0
    pe = pts[conn]
    if is2d:
        vol = 0.5 * np.abs((pe[:, 1, 0] - pe[:, 0, 0]) * (pe[:, 2, 1] - pe[:, 0, 1])
                           - (pe[:, 2, 0] - pe[:, 0, 0]) * (pe[:, 1, 1] - pe[:, 0, 1]))
    else:
        vol = np.abs(np.einsum('ij,ij->i', pe[:, 1] - pe[:, 0],
                               np.cross(pe[:, 2] - pe[:, 0], pe[:, 3] - pe[:, 0]))) / 6.0
    phi_err = np.max(np.abs(phi[in_e] * vol[in_e] / vol_ref[in_e] - PHI0)) / PHI0
    return qz_med, spread, qx_max, phi_err


def main():
    files = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
    if not files:
        sys.exit(f'no {MODEL}.save.*.vtkhdf frames found')

    if len(files) < WINDOW:
        sys.exit(f'{len(files)} frames of {MODEL}: the check reads the last {WINDOW}')
    rows = [frame_numbers(f) for f in files[-WINDOW:]]
    qz_err = abs(np.mean([r[0] for r in rows]))
    spread = max(r[1] for r in rows)
    qx_max = max(r[2] for r in rows)
    phi_err = rows[-1][3]

    checks = {
        'qz_median_rel_err': (qz_err, QZ_TOL),
        'qz_spread': (spread, SPREAD_TOL),
        'qx_max': (qx_max, QX_TOL),
        'phi_interior_drift': (phi_err, PHI_TOL),
    }
    ok = all(v <= tol for v, tol in checks.values())

    print(f'frames: {os.path.basename(files[-WINDOW])} to {os.path.basename(files[-1])}   q0 = {Q0:.4e} m/s')
    for name, (v, tol) in checks.items():
        print(f'  {name:22s} = {v:.3e}  (tol {tol:g})  {"ok" if v <= tol else "FAIL"}')
    print('PASS' if ok else 'FAIL')

    if JSON_MODE:
        verdict = {
            'metric': 'background_flux_invariant',
            'value': {k: float(v) for k, (v, _) in checks.items()},
            'target': 0.0,
            'tol': {k: t for k, (_, t) in checks.items()},
            'pass': bool(ok),
            'model': MODEL,
        }
        jpath = f'benchmarks-cores/cf_noflow_check_{os.path.basename(MODEL)}.json'
        with open(jpath, 'w') as f:
            json.dump(verdict, f, indent=1)
        print(f'verdict -> {jpath}')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
