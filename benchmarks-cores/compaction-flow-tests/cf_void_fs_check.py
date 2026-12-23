"""Finite-strain cavitation void check (T0, test-cf-void-fs-tiny.cfg + its restart leg -back.cfg;
control.compaction_cavitation_finite_strain).

The sealed box stretches in x to J = 1.51 (0-16 kyr), then shrinks back to J = 1.13 (16-28 kyr, the open void
COMPRESSED), between fixed top and bottom walls with gravity off, and carries no melt
flux. The solid and the melt keep their volumes, so phi = phi0/J and the finite-strain void must be the
closed form vap = 1 - (1 - phi0)/J - phi0/J = (J - 1)/J (vap0 = 0: the void opens with the first dilation). J is the element's dilation AS THE KERNEL SEES IT: dvol = edvoldt*dt,
the element -> node -> element patch average, so ln J = that average of each element's own ln(A/A0)
(the stretch is not uniform: own J spreads 0.12 at 16 kyr, which alone puts 7e-3 between vap and
the closed form on the element's own J; on the averaged J the residual is 1.1e-4, a ~2-step lag of
the strain rate behind the coordinates). At every frame, on the interior elements (the pinned top
band never cavitates):

    the melt volume is kept:          max |phi*J_own - phi0| <= 1e-12 (J_own: the element's own A/A0);
    the frame fields keep it too:     max |(porosity - vapour porosity)*J_own - phi0| <= 1e-12, frame 0
                                      included: the liquid volume a reader recovers from a frame, across
                                      the restart of the second leg while the void is open (#157);
    the void follows the closed form: max |vap - (J - 1)/J| <= DES_VAP_TOL (default 5e-4;
                                      the small-strain void misses it by 0.077 at 16 kyr);
    the void is open everywhere:      vap > 0, and phi + vap < 1;
    the stretch is real:              peak mean J >= DES_J_MIN (default 1.4), where the small-strain
                                      void ln J sits > 0.05 above the closed form;
    the compression leg ran:          the last mean J is >= 0.2 below the peak (the closed form is
                                      path-independent, so it must hold on the way back too);
    no remesh:                        every frame keeps frame 0's connectivity (each element's own J).

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/cf-void-fs-tiny-test python benchmarks-cores/compaction-flow-tests/cf_void_fs_check.py
DES_JSON=1 writes benchmarks-cores/cf_void_fs_check_<modelname>.json and exits 0/1.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-void-fs-tiny-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
VAP_TOL = float(os.environ.get('DES_VAP_TOL', '5e-4'))
J_MIN = float(os.environ.get('DES_J_MIN', '1.4'))
TOP = 32      # BOUNDZ1 bit of bcflag (constants.hpp)


def area(X, c):
    return 0.5 * np.abs((X[c[:, 1], 0] - X[c[:, 0], 0]) * (X[c[:, 2], 1] - X[c[:, 0], 1])
                        - (X[c[:, 2], 0] - X[c[:, 0], 0]) * (X[c[:, 1], 1] - X[c[:, 0], 1]))


def patch_avg(x, X, c):
    """compute_dvoldt + compute_edvoldt: element -> node (volume-weighted) -> element mean."""
    V = area(X, c)
    num, den = np.zeros(len(X)), np.zeros(len(X))
    for j in range(c.shape[1]):
        np.add.at(num, c[:, j], V * x)
        np.add.at(den, c[:, j], V)
    return (num / den)[c].mean(axis=1)


frames = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
assert len(frames) >= 2, 'need >= 2 frames of ' + MODEL
with h5py.File(frames[0], 'r') as f:
    X0, c0, phi0 = f['coordinate'][:], f['connectivity'][:], f[record_name(f, 'liquid porosity')][:]
    inner = ~np.any((f['bcflag'][:][c0] & TOP) > 0, axis=1)
    frame0_err = float(np.abs(f['porosity'][:] - f['vapour porosity'][:] - phi0)[inner].max())
A0 = area(X0, c0)
rows, same_conn = [], True
for p in frames[1:]:
    with h5py.File(p, 'r') as f:
        X, c = f['coordinate'][:], f['connectivity'][:]
        if not np.array_equal(c, c0):
            same_conn = False
            break
        phi, vap, t = f[record_name(f, 'liquid porosity')][:][inner], f['vapour porosity'][:][inner], float(f['time_yr'][0])
        pore = f['porosity'][:][inner]
    J_own = area(X, c) / A0
    J = np.exp(patch_avg(np.log(J_own), X, c))[inner]
    J_own = J_own[inner]
    closed = (J - 1.0) / J
    rows.append({'t_kyr': t / 1e3, 'J_mean': float(J.mean()), 'J_spread': float(J_own.max() - J_own.min()),
                 'vap_mean': float(vap.mean()), 'closed_form_mean': float(closed.mean()),
                 'small_strain_mean': float(np.log(J).mean()), 'err_max': float(np.abs(vap - closed).max()),
                 'dphi_max': float(np.abs(phi * J_own - phi0[inner]).max()), 'vap_min': float(vap.min()),
                 'dframe_max': float(np.abs((pore - vap) * J_own - phi0[inner]).max()),
                 'fill_max': float((phi + vap).max())})

res = {'model': MODEL, 'n_inner': int(inner.sum()), 'same_connectivity': same_conn, 'frames': rows,
       'frame0_err': frame0_err,
       'vap_tol': VAP_TOL, 'j_min': J_MIN}
j_peak = max((r['J_mean'] for r in rows), default=0.0)
res['j_peak'] = j_peak
res['pass'] = bool(same_conn and rows and frame0_err <= 1e-12 and j_peak >= J_MIN and rows[-1]['J_mean'] <= j_peak - 0.2
                   # 1e-12: round-off slack (phi*V has no flux and no melting here)
                   and all(r['err_max'] <= VAP_TOL and r['dphi_max'] <= 1e-12 and r['dframe_max'] <= 1e-12
                           and r['vap_min'] > 0.0
                           and r['fill_max'] < 1.0 for r in rows))
print(f"{res['n_inner']} interior elements; connectivity kept: {same_conn}")
for r in rows:
    print(f"  {r['t_kyr']:5.1f} kyr: J {r['J_mean']:.4f} (spread {r['J_spread']:.1e}), vap {r['vap_mean']:.5f} vs closed "
          f"form {r['closed_form_mean']:.5f} (max err {r['err_max']:.1e}, tol {VAP_TOL:.0e}); small strain "
          f"{r['small_strain_mean']:.5f}; |d(phi J)| {r['dphi_max']:.1e}, frame fields {r['dframe_max']:.1e}; min vap {r['vap_min']:.4f}; "
          f"max phi + vap {r['fill_max']:.4f}")
print('PASS' if res['pass'] else 'FAIL')
if JSON_MODE:
    out = os.path.join('benchmarks-cores', f"cf_void_fs_check_{os.path.basename(MODEL)}.json")
    with open(out, 'w') as f:
        json.dump(res, f, indent=2)
    sys.exit(0 if res['pass'] else 1)
