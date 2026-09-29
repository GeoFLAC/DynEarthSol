"""Phase change vs the porosity clamp (control.has_rock_melting): analytic.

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
import numpy as np

MODE = os.environ.get('DES_MODE', 'freeze')
MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-rockfreeze-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'

PHI_MIN = float(os.environ.get('DES_PHI_MIN', '0.005'))   # mat.porosity_min of the freeze cases
PHI_MAX = float(os.environ.get('DES_PHI_MAX', '0.1'))     # mat.porosity_max of the melt case
PHI_CEIL = float(os.environ.get('DES_PHI_CEIL', '0.2'))   # fluid_source.melt_porosity_ceiling of the melt case
PHI0 = float(os.environ.get('DES_PHI0', '0.03'))          # ic.porosity_blob_background of the nofreeze case
L = float(os.environ.get('DES_L', '4e5'))                 # fluid_source.latent_heat (default)
RHO_S = float(os.environ.get('DES_RHO', '3300'))          # rho0[mattype_ref]
CLAMP_TOL = 1.0e-9     # |led_clamped| / melt_total(0): the transport of an immobile melt, round-off
HEAT_TOL = 1.0e-8      # relative latent-heat identity: the heat is booked at the thermal step's element
                       # volume, the melt at the substeps', and the mesh moves in between (measured
                       # 1.3e-9 to 3.2e-9 on these cases, before and after the clamp change)
FREEZE_FRAC = 0.1      # freeze: max phi <= 0.1*porosity_min, 60x above the analytic 8.4e-6
DRIFT_TOL = 1.0e-6     # nofreeze: max |phi/phi0 - 1|, transport of an immobile melt (measured 8e-8)
EQ_FRAC = 1.0e-3       # melt: within 1e-3 of min(phi_eq, ceiling); analytic 0.85*exp(-t/(tau*M/rho_f)) = 1.75e-4 at 2 kyr


def read_compaction(path):
    with open(path) as f:
        head = f.readline().lstrip('#').strip().split('\t')
    names = [h.strip().split('[')[0] for h in head]
    rows = np.loadtxt(path, comments='#', ndmin=2)
    return {n: rows[:, i] for i, n in enumerate(names)}


def main():
    files = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
    if not files:
        sys.exit(f'no {MODEL}.save.*.vtkhdf frames found')
    with h5py.File(files[-1], 'r') as h:
        cd = h['VTKHDF/Assembly/grid/grid/CellData']
        phi = cd['melt fraction'][:]
        phi_eq = cd['rock melt phi_eq'][:]
    b = read_compaction(MODEL + '.compaction')
    m0 = b['led_total'][0]
    checks = [('melt_clamped_rel', float(abs(b['led_clamped'][-1]) / m0), CLAMP_TOL),
              ('heat_identity_rel', float(abs(b['heat_rock'][-1] - L * RHO_S * b['led_rock'][-1])
                                          / max(abs(b['heat_rock'][-1]), 1e-300)), HEAT_TOL)]
    if MODE == 'freeze':
        checks.append(('phi_max_over_phi_min', float(phi.max() / PHI_MIN), FREEZE_FRAC))
    elif MODE == 'melt':
        target = np.minimum(phi_eq, PHI_CEIL)
        checks.append(('phi_under_porosity_max_rel', float(max(PHI_MAX - phi.min(), 0.0) / PHI_MAX), 0.0))
        checks.append(('phi_target_gap_rel', float(np.max(np.abs(target - phi) / target)), EQ_FRAC))
    elif MODE == 'nofreeze':
        checks.append(('phi_drift_rel', float(np.max(np.abs(phi / PHI0 - 1.0))), DRIFT_TOL))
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
