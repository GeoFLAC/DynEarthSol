"""Phase change vs the porosity clamp (fluid_source.melting_law): analytic.

Rock melting and freezing move phi through the porosity update, but the clamp to
[mat.porosity_min, mat.porosity_max] belongs to melt TRANSPORT. With the melt immobile
(hydraulic_perm = 1e-15) the phase change is the only phi change, so the clamp must never act:
  DES_MODE=freeze (test-cf-rockfreeze-tiny, -pair-tiny): a subsolidus column at phi 0.03 freezes
    toward the floor 0 at tau 200 yr. Every element must end far below porosity_min (the analytic
    0.03*exp(-t*rho_f/(rho_s*tau)), e-fold 244 yr, is 8.4e-6 at 2 kyr; the runs lag it by 0.4-2.8%
    because the cache's frozen-rate factor keys on tau, not the e-fold); a clamp that refills to
    porosity_min holds phi AT 0.005 and books the refill as created melt (~1e7 m^2 here).
  DES_MODE=melt (test-cf-rockmelt-ceiling-tiny): a supersolidus column whose Katz equilibrium (~0.3)
    exceeds the transport ceiling porosity_max = 0.1 and the phase-change ceiling melt_porosity_ceiling =
    0.2. Melting must carry every element past 0.1 to min(phi_eq, 0.2) (phi_eq = the saved 'rock melt
    phi_eq'); a transport clamp holds it AT 0.1 and deletes the excess.
  DES_MODE=nofreeze (test-cf-rockfreeze-off-tiny): the freeze case with fluid_source.has_freezing = no. The
    column keeps phi 0.03 (drift = the immobile melt's transport, ~1e-7) and led_rock stays exactly 0.
All: led_clamped (budget slot 0) stays at round-off, and heat_rock == L*rho_s*led_rock (the
latent heat matches the melt the phase change actually moved).
DES_CB_TOL [Pa] (the pair freeze case): the rms over the deeper half of the element pressure minus its
node-averaged part stays below it in every frame from CB_T_MIN on. Without compute_dt's Courant bound on the
xReyn-capped K_u mass this checkerboard comes and goes (1.7, 13.5, 17 MPa at 1, 1.5, 2 kyr on gcc; 0.8 MPa
with the bound) and ran the FMA GPU build away (analysis/examples/333).

Usage (from the repo root):
    DES_MODE=freeze DES_MODEL_PATH=benchmarks-cores/cf-rockfreeze-test \\
    DES_JSON=1 python benchmarks-cores/compaction-flow-tests/cf_rock_clamp_check.py

DES_JSON=1 writes benchmarks-cores/cf_rock_clamp_check_<modelname>.json and exits 0/1.
Param overrides (defaults = the cfg values): DES_PHI_MIN, DES_PHI_MAX, DES_PHI_CEIL, DES_PHI0, DES_L, DES_RHO.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

MODE = os.environ.get('DES_MODE', 'freeze')
MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-rockfreeze-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'

PHI_MIN = float(os.environ.get('DES_PHI_MIN', '0.005'))   # mat.porosity_min of the freeze cases
PHI_MAX = float(os.environ.get('DES_PHI_MAX', '0.1'))     # mat.porosity_max of the melt case
PHI_CEIL = float(os.environ.get('DES_PHI_CEIL', '0.2'))   # fluid_source.melt_porosity_ceiling of the melt case
PHI0 = float(os.environ.get('DES_PHI0', '0.03'))          # ic.porosity_blob_background of the nofreeze case
CB_TOL = float(os.environ.get('DES_CB_TOL', '0'))         # deep checkerboard rms [Pa]; 0 = not checked
CB_T_MIN = 1.0e3       # yr: skips the early transient (7-11 MPa at 250-500 yr in every arm, the fix included)
L = float(os.environ.get('DES_L', '4e5'))                 # fluid_source.latent_heat (default)
RHO_S = float(os.environ.get('DES_RHO', '3300'))          # rho0[mattype_ref]
CLAMP_TOL = 1.0e-9     # |led_clamped| / melt_total(0): the transport of an immobile melt, round-off
HEAT_TOL = 1.0e-8      # relative latent-heat identity: the heat is booked at the thermal step's element
                       # volume, the melt at the substeps', and the mesh moves in between (measured
                       # 1.3e-9 to 3.2e-9 on these cases, before and after the clamp change)
FREEZE_FRAC = 0.1      # freeze: max phi <= 0.1*porosity_min, 60x above the analytic 8.4e-6
DRIFT_TOL = 1.0e-6     # nofreeze: max |phi*J/phi0 - 1|, J = volume/vol_ref (the move keeps phi*volume; measured 2e-11)
EQ_FRAC = 1.0e-3       # melt: within 1e-3 of min(phi_eq, ceiling); analytic 0.85*exp(-t/(tau*M/rho_f)) = 1.75e-4 at 2 kyr


def read_compaction(path):
    with open(path) as f:
        head = f.readline().lstrip('#').strip().split('\t')
    names = [h.strip().split('[')[0] for h in head]
    rows = np.loadtxt(path, comments='#', ndmin=2)
    return {n: rows[:, i] for i, n in enumerate(names)}


def deep_checkerboard_rms(g):
    """rms over the deeper half of the element pressure minus the mean of its node averages (the P0 mode
    the nodal operators cannot see)."""
    X = g['Points'][:]
    nodes = int(g['Offsets'][1] - g['Offsets'][0])
    c = g['Connectivity'][:].reshape(-1, nodes)
    z = X[:, nodes - 2]                    # the vertical axis: column 1 in 2-D, 2 in 3-D
    P = -g['CellData/stress'][:, :nodes - 1].mean(axis=1)
    s, k = np.zeros(len(X)), np.zeros(len(X))
    np.add.at(s, c.ravel(), np.repeat(P, nodes))
    np.add.at(k, c.ravel(), 1.0)
    cb = P - (s / k)[c].mean(axis=1)
    deep = z[c].mean(axis=1) < 0.5 * (z.min() + z.max())
    return float(np.sqrt((cb[deep] ** 2).mean()))


def deep_checkerboard_max(files):
    vals = []
    for p in files:
        with h5py.File(p, 'r') as h:
            if float(h['time_yr'][0]) >= CB_T_MIN:
                vals.append(deep_checkerboard_rms(h['VTKHDF/Assembly/grid/grid']))
    assert vals, f'no frame at t >= {CB_T_MIN:g} yr for the DES_CB_TOL check'
    return max(vals)


def main():
    files = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
    if not files:
        sys.exit(f'no {MODEL}.save.*.vtkhdf frames found')
    with h5py.File(files[-1], 'r') as h:
        cd = h['VTKHDF/Assembly/grid/grid/CellData']
        phi = h[record_name(h, 'liquid porosity')][:]
        phi_eq = cd['rock melt phi_eq'][:]
        vol_ref = cd['vol ref'][:]
        pe = h['VTKHDF/Assembly/grid/grid/Points'][:][:, :2][h['VTKHDF/Assembly/grid/grid/Connectivity'][:].reshape(-1, 3)]
    J = 0.5 * np.abs((pe[:, 1, 0] - pe[:, 0, 0]) * (pe[:, 2, 1] - pe[:, 0, 1])
                     - (pe[:, 2, 0] - pe[:, 0, 0]) * (pe[:, 1, 1] - pe[:, 0, 1])) / vol_ref   # 2-D cases
    cb_rms = deep_checkerboard_max(files) if CB_TOL > 0 else 0.0
    b = read_compaction(MODEL + '.compaction')
    m0 = b['led_total'][0]
    checks = [('melt_clamped_rel', float(abs(b['led_clamped'][-1]) / m0), CLAMP_TOL),
              ('heat_identity_rel', float(abs(b['heat_rock'][-1] - L * RHO_S * b['led_rock'][-1])
                                          / max(abs(b['heat_rock'][-1]), 1e-300)), HEAT_TOL)]
    if MODE == 'freeze':
        checks.append(('phi_max_over_phi_min', float(phi.max() / PHI_MIN), FREEZE_FRAC))
        if CB_TOL > 0:
            checks.append(('deep_checkerboard_rms', cb_rms, CB_TOL))
    elif MODE == 'melt':
        target = np.minimum(phi_eq, PHI_CEIL)
        checks.append(('phi_under_porosity_max_rel', float(max(PHI_MAX - phi.min(), 0.0) / PHI_MAX), 0.0))
        checks.append(('phi_target_gap_rel', float(np.max(np.abs(target - phi) / target)), EQ_FRAC))
    elif MODE == 'nofreeze':
        checks.append(('phi_drift_rel', float(np.max(np.abs(phi * J / PHI0 - 1.0))), DRIFT_TOL))
        checks.append(('melt_rock_rel', float(abs(b['led_rock'][-1]) / m0), 0.0))
    else:
        sys.exit(f'unknown DES_MODE {MODE!r} (freeze, nofreeze or melt)')

    ok = True
    print(f'rock phase-change clamp check ({MODE}): {os.path.basename(files[-1])}, {phi.size} elements, '
          f'phi {phi.min():.3e}..{phi.max():.3e}, led_clamped {b["led_clamped"][-1]:.3e} m^2, '
          f'led_rock {b["led_rock"][-1]:.3e} m^2')
    for name, val, tol in checks:
        good = val <= tol
        ok &= good
        print(f'  {name:22s} = {val:.3e}  (tol {tol:.0e})  {"ok" if good else "FAIL"}')

    if JSON_MODE:
        out = os.path.join('benchmarks-cores', f'cf_rock_clamp_check_{os.path.basename(MODEL)}.json')
        with open(out, 'w') as f:
            json.dump({'model': MODEL, 'mode': MODE, 'frame': files[-1],
                       'checks': {n: {'value': v, 'tol': t} for n, v, t in checks},
                       'pass': bool(ok)}, f, indent=1)
        print(f'verdict -> {out}')

    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


main()
