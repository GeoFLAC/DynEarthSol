#!/usr/bin/env python3
"""DES coupled gravity drainage of a partly saturating column (U9).

The column of benchmarks/poromechanics/drainage_reference.py: 1 m high,
laterally confined, saturated and hydrostatic with its water table at the
top; at t = 0+ the base pressure drops to zero (a 1 ms ramp of the scheduled
boundary pressure), the top stays sealed and traction-free. Water drains,
the top desaturates and the column settles under the Bishop stress and its
changing weight. Pressure at the nodes and the settlement (integrated layer
strain change) are compared with the independent reference at 300, 1200,
3600 and 7200 s, for PT (fixed-stress with the Bishop correction) and the
explicit strain form.

--check-convergence refines the mesh at the standard 15 s step, then the step
on the finest mesh, and compares every run at the same four times.

    check_unsaturated_drainage.py EXECUTABLE OUTPUT [--ndims 2] [--spacings 0.05 0.025 0.0125]
                                  [--steps 480] [--explicit] [--check-convergence]
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'benchmarks'/'poromechanics')]
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames
from drainage_reference import Drainage, liakopoulos_like

PROPS = liakopoulos_like()
REF = Drainage(**PROPS)
TIMES = (300.0, 1200.0, 3600.0, 7200.0)
DURATION, G, RHO = 7200.0, 9.81, 1000.0
RAMP = 1e-3                                          # s, base pressure ramp to zero
SPACINGS, STEPS = [0.05, 0.025, 0.0125], 480
# Finest-run error budgets, relative to rho_f g H and to the reference settlement.
LIMITS = dict(pressure_error=.01, settlement_error=.01)
# (spacing, steps) from coarse to fine; the step counts keep 300 s outputs.
SPATIAL_CASES = tuple((h, STEPS) for h in SPACINGS)
TEMPORAL_CASES = tuple((SPACINGS[-1], n) for n in (120, 240, STEPS))


from des_case import (assert_accuracy, digest, layer_strain, provenance, read_config, refinement_failures,
                      refinement_report, run_des, write_json)


def config(ndims, h, steps):
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    explicit = steps == 0
    cfg['sim'].update(modelname='drain', max_time_in_yr=repr(DURATION/YEAR2SEC), max_steps=str(10**9 if explicit else steps),
                      output_step_interval=str(10**9 if explicit else steps//24),
                      output_time_interval_in_yr=repr(300.0/YEAR2SEC) if explicit else '1e9')
    H = PROPS['height']
    cfg['mesh'].update(meshing_elem_shape='1', xlength=repr(h), ylength=repr(h), zlength=repr(H), resolution=repr(h),
                       largest_size=repr(h), smallest_size=repr(h))
    control = dict(gravity=repr(G), has_thermal_diffusion='false', has_poroelastic_pressure_feedback='true',
                   PT_max_iter='100000')
    if explicit:
        # No boundary moves, so the explicit pseudo-mass needs an explicit characteristic speed.
        control.update(has_PT='false', inertial_scaling='1e5', fixed_dt='0', use_global_velocity_scaling='false',
                       characteristic_speed='1e-5', dt_fraction='0.5')
    else:
        control.update(fixed_dt=repr(DURATION/steps))
    cfg['control'].update(control)
    bc = cfg['bc']
    for side in ('x0', 'x1', 'y0', 'y1', 'z0'):
        bc[f'vbc_{side}'], bc[f'vbc_val_{side}'], bc[f'hbc_{side}'] = '1', '0', '0'
    bc.update(hbc_z0='2', hbc_z1='0', hbc_val_z0=repr(RHO*G*H), num_hbc_period_z0='2',
              hbc_period_z0_time_in_yr=f'[0, {RAMP/YEAR2SEC!r}]', hbc_period_z0_ratio='[1, 0]')
    p = PROPS
    cfg['ic'].update(hydrostatic_head='0', pore_pressure_option='0', porosity_by_mattype=f"[{p['porosity']!r}]")
    cfg['mat'].update(rho0='[2650]', bulk_modulus=f"[{p['bulk']!r}]", shear_modulus=f"[{p['shear']!r}]",
                      biot_coeff=f"[{p['biot']!r}]",
                      fluid_bulk_modulus=f"[{p['fluid_bulk']!r}]",
                      hydraulic_perm=f"[{p['permeability']!r}]", fluid_visc=f"[{p['viscosity']!r}]",
                      fluid_rho0=f'[{RHO!r}]', fluid_alpha='[0]', pore_saturation_option='[1]',
                      pore_saturation_alpha=f"[{p['vg_alpha']!r}]", pore_saturation_n=f"[{p['vg_n']!r}]",
                      pore_saturation_residual=f"[{p['sr']!r}]")
    return cfg


def compare(folder, h, reference):
    model = Dynearthsol(str(folder/'drain')); rows = scan_frames(str(folder/'drain'))
    coord = model.read_field(0, 'coordinate'); conn = model.read_field(0, 'connectivity')
    zz = coord.shape[1] - 1; zn = coord[:, -1] + PROPS['height']
    # Element layers count down from the surface z = 0.
    e0 = layer_strain(coord, conn, model.read_field(0, 'strain')[:, zz], h, 0., PROPS['height'])
    scale = RHO*G*PROPS['height']
    out = []
    for ref in reference:
        row = min(rows[1:], key=lambda r: abs(r['time'] - ref['time']))
        assert abs(row["time"] - ref["time"]) < 1.0, (row["time"], ref["time"])   # explicit runs pick their own step
        p = model.read_field(row['frame'], 'pore pressure')
        e = layer_strain(coord, conn, model.read_field(row['frame'], 'strain')[:, zz], h, 0., PROPS['height']) - e0
        settle = float(np.sum(e)*h)
        pref = np.interp(zn, ref['z'], ref['p'])
        out.append(dict(time=ref['time'], pressure_error=float(np.max(np.abs(p - pref)))/scale,
                        settlement=settle, settlement_ref=ref['settlement'],
                        settlement_error=abs(settle/ref['settlement'] - 1), p_min=float(p.min())))
    return out


def study(exe, out, ndims, spacings, steps, explicit, *, check_convergence=False):
    out.mkdir(parents=True, exist_ok=False)
    reference = REF.solve(200, TIMES)
    np.savez_compressed(out/'reference.npz', time=[r['time'] for r in reference],
                        z=reference[0]['z'], p=[r['p'] for r in reference],
                        saturation=[r['saturation'] for r in reference],
                        settlement=[r['settlement'] for r in reference])
    result = dict(provenance(exe, __file__, out),
                  ndims=ndims, steps=steps, reference_grid=200,
                  properties={k: v if math.isfinite(v) else repr(v) for k, v in PROPS.items()},
                  reference_sha256=digest(out/'reference.npz'),
                  reference=[dict(time=r['time'], settlement=r['settlement'], p_top=float(r['p'][-1]),
                                  saturation_top=float(r['saturation'][-1])) for r in reference], cases=[])
    runs = (list(dict.fromkeys(SPATIAL_CASES + TEMPORAL_CASES)) if check_convergence else
            [(h, steps) for h in spacings] + ([(spacings[0], 0)] if explicit else []))
    for h, n in runs:
        name = 'explicit' if n == 0 else f'n{n}' if check_convergence else ''
        folder = out/'-'.join(filter(None, (f'h{h:g}', name))); folder.mkdir()
        run_des(exe, folder, 'drain', config(ndims, h, n), timeout=40000)
        assert Dynearthsol(str(folder/'drain')).ndims == ndims, 'the executable and --ndims disagree'
        frames = compare(folder, h, reference)
        item = dict(spacing_m=h, mode='explicit' if n == 0 else 'PT', steps=n, frames=frames,
                    pressure_error=max(f['pressure_error'] for f in frames),
                    settlement_error=max(f['settlement_error'] for f in frames), input_sha256=digest(folder/'drain.cfg'))
        result['cases'].append(item)
        write_json(out/'summary.json', result)
        print(json.dumps({k: v for k, v in item.items() if k != 'frames'}), flush=True)
    if check_convergence:
        report = refinement_report(dict(zip(runs, result['cases'])),
                                   dict(spatial=SPATIAL_CASES, temporal=TEMPORAL_CASES), LIMITS)
        result['convergence'] = dict(spatial_cases=SPATIAL_CASES, temporal_cases=TEMPORAL_CASES, **report)
        write_json(out/'summary.json', result)
        failures = refinement_failures(report)
        if failures:
            raise SystemExit('Drainage errors fail refinement: ' + '; '.join(failures))
    return result


def check_accuracy(result):
    cases = result['cases']
    for mode in sorted({c['mode'] for c in cases}):
        finest = min((c for c in cases if c['mode'] == mode), key=lambda c: c['spacing_m'])
        assert_accuracy(finest, **LIMITS)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable', type=Path); p.add_argument('output', type=Path)
    p.add_argument('--ndims', type=int, default=2)
    p.add_argument('--spacings', type=float, nargs='+', help=f'default: {SPACINGS}')
    p.add_argument('--steps', type=int, help=f'default: {STEPS}')
    p.add_argument('--explicit', action='store_true', help='also run the explicit strain form on the first mesh')
    p.add_argument('--measure', action='store_true', help='report errors for an exploratory run')
    p.add_argument('--check-convergence', action='store_true', help='run the fixed refinement regression')
    a = p.parse_args()
    if a.check_convergence and (a.spacings or a.steps is not None or a.explicit or a.measure):
        p.error('--check-convergence uses the standard spacings and steps, without --explicit or --measure')
    result = study(a.executable.resolve(), a.output.resolve(), a.ndims, a.spacings or SPACINGS,
                   STEPS if a.steps is None else a.steps, a.explicit, check_convergence=a.check_convergence)
    if not a.measure:
        check_accuracy(result)
