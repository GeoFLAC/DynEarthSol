"""Linear-geotherm IC check (ic.temperature_option = 104): analytic, not a snapshot.

Option 4 sets  T(z) = T_top + (T_bot - T_top) * (-z / zlength)  on the fixed datum z = 0, the same
profile control.ref_pressure_option = 3 integrates for its lithostat. Two things are then true in
closed form, and this script tests both rather than pinning fields (compare.py is a differ: it has
no notion of an analytic profile, so a snapshot would lock in whatever the code produced, bug
included).

  (1) IC EXACTNESS, frame 0. Every node must lie on the closed form to floating-point precision.
      This is the direct test of the new case: the formula, the NDIMS-1 vertical index, and the
      z = 0 datum. Also checks the two ends land exactly on bc.surface_temperature and
      bc.mantle_temperature -- the second is what lets option 104 run without
      bc.has_bottom_temperature_bc, since the profile already reaches the mantle value at the floor.

  (2) STEADY STATE, last frame, measured NODE-WISE. A linear profile is the exact steady state of
      1-D conduction with fixed end temperatures and uniform conductivity: for a linear field on
      any mesh the FE conduction residual vanishes at every interior node, so in the Lagrangian
      frame dT/dt = 0 and each node must KEEP its temperature. Under option 104 the sources really
      are absent -- it never writes var.radiogenic_source, which stays at the zero fields.cxx
      allocates, and this cfg arms no shear heating. What WOULD break the
      prediction, and would show up here: a non-constant therm_cond, an armed heat source,
      melt-borne advection, or a wrong sign in the conduction assembly.

      The instrument matters more than the tolerance here. Comparing the LAST frame against the
      closed form at each node's CURRENT position measures node displacement, not thermal drift:
      the mesh is Lagrangian, so a node carries its temperature while its z changes, and the
      apparent error is dT/dz times the displacement. Measured on this case, max|dz| = 0.35 m
      over 8.6 yr gives 0.35 * 26 K/km = 9.1e-3 K of pure artefact -- which is exactly what that
      comparison reported (7.0e-6 relative). The node-wise difference max|T_last - T_first| on the
      same run is 7.1e-9 K, i.e. 5.5e-12 relative: machine precision, six orders below the
      artefact. Node-wise is only meaningful while the node ordering is stable, so the script
      asserts the node count did not change -- a remesh would break the correspondence.

Usage (from the repo root):
    DES_MODEL_PATH=benchmarks-cores/linear-geotherm-test \\
    DES_JSON=1 python benchmarks-cores/compaction-flow-tests/linear_geotherm_check.py

DES_JSON=1 writes benchmarks-cores/linear_geotherm_check_<modelname>.json and exits 0/1.
Param overrides (defaults = test-linear-geotherm-tiny.cfg values): DES_TTOP, DES_TBOT,
DES_ZLENGTH. Tolerance overrides: DES_IC_TOL, DES_DRIFT_TOL, DES_END_TOL.
"""
import glob
import json
import os
import sys

import h5py
import numpy as np

BASE = '/VTKHDF/Assembly/grid/grid/'

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/linear-geotherm-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'

T_TOP = float(os.environ.get('DES_TTOP', '273.0'))
T_BOT = float(os.environ.get('DES_TBOT', '1573.0'))
ZLEN = float(os.environ.get('DES_ZLENGTH', '50e3'))

# The IC is one multiply and one add per node from exactly representable inputs, so the only error
# is rounding: a few ulp of T_BOT. 1e-13 relative is ~4 ulp of double at this magnitude -- tight
# enough that a datum slip of even one element row (1 km here = 26 K = 2e-2 relative) cannot pass.
IC_TOL = float(os.environ.get('DES_IC_TOL', '1e-13'))
# The ends must be EXACT, not just close: they are the profile's anchors.
END_TOL = float(os.environ.get('DES_END_TOL', '1e-13'))
# Node-wise drift measured 5.5e-12 relative on test-linear-geotherm-tiny (4 steps, 8.6 yr).
# 1e-10 is ~20x headroom over that; any real source or sign error lands orders above it (the
# displacement artefact alone, if the instrument were wrong, would read 7e-6).
DRIFT_TOL = float(os.environ.get('DES_DRIFT_TOL', '1e-10'))

SCALE = abs(T_BOT - T_TOP)


def load(path):
    with h5py.File(path, 'r') as h:
        T = h[BASE + 'PointData/temperature'][:]
        pts = h[BASE + 'Points'][:]
    # VTK points are always 3-column; in 2-D the third component is zero and z is column 1.
    zcol = 1 if bool(np.allclose(pts[:, 2], 0.0)) else 2
    return np.asarray(T, dtype=float).ravel(), pts[:, zcol]


def analytic(z):
    return T_TOP + (T_BOT - T_TOP) * (-z / ZLEN)


def main():
    files = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
    if not files:
        sys.exit(f'no {MODEL}.save.*.vtkhdf frames found')

    checks, ok = [], True

    T0, z0 = load(files[0])
    ic_err = float(np.max(np.abs(T0 - analytic(z0))) / SCALE)
    checks.append(('ic_profile_rel_err', ic_err, IC_TOL))

    # the two anchors, on the nodes that actually sit at the ends
    top = np.isclose(z0, 0.0, atol=1e-9 * ZLEN)
    bot = np.isclose(z0, -ZLEN, atol=1e-9 * ZLEN)
    if not top.any() or not bot.any():
        sys.exit(f'mesh has no node at z = 0 ({top.sum()}) or z = -{ZLEN} ({bot.sum()}); '
                 'option 104 assumes the mesh spans that range')
    checks.append(('top_anchor_rel_err', float(np.max(np.abs(T0[top] - T_TOP)) / SCALE), END_TOL))
    checks.append(('bot_anchor_rel_err', float(np.max(np.abs(T0[bot] - T_BOT)) / SCALE), END_TOL))

    Tn, zn = load(files[-1])
    if Tn.size != T0.size:
        sys.exit(f'node count changed ({T0.size} -> {Tn.size}): a remesh breaks the node-wise '
                 'correspondence this check depends on')
    drift = float(np.max(np.abs(Tn - T0)) / SCALE)
    checks.append(('steady_state_drift_rel', drift, DRIFT_TOL))
    # Reported, never gated: this is the displacement artefact, not an error. See the docstring.
    moved = float(np.max(np.abs(zn - z0)))

    print(f'linear-geotherm check: {len(files)} frames, {T0.size} nodes, '
          f'{T_TOP:.0f} K at z=0 to {T_BOT:.0f} K at z={-ZLEN:.0f} m '
          f'({SCALE / (ZLEN / 1e3):.3f} K/km)')
    print(f'  node motion over the run: max|dz| = {moved:.4f} m, which would read '
          f'{moved * SCALE / ZLEN / SCALE:.3e} relative if compared at current positions')
    for name, val, tol in checks:
        good = val <= tol
        ok &= good
        print(f'  {name:26s} = {val:.3e}  (tol {tol:.0e})  {"ok" if good else "FAIL"}')

    if JSON_MODE:
        out = os.path.join('benchmarks-cores',
                           f'linear_geotherm_check_{os.path.basename(MODEL)}.json')
        with open(out, 'w') as f:
            json.dump({'model': MODEL, 'nframe': len(files), 'nnode': int(T0.size),
                       'T_top': T_TOP, 'T_bot': T_BOT, 'zlength': ZLEN,
                       'checks': {n: {'value': v, 'tol': t} for n, v, t in checks},
                       'pass': bool(ok)}, f, indent=1)
        print(f'verdict -> {out}')

    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


main()
