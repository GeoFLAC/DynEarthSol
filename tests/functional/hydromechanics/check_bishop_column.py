#!/usr/bin/env python3
"""DES Bishop column (unsaturated verification level U8).

A laterally confined elastic column 0 <= z <= H (DES z = z - H) starts drained
and at rest with a hydrostatic water table at TABLE0. The base pressure is
then lowered to that of a table at TABLE1; the sealed top and sides let the
column drain to the new hydrostatic state. Between the two drained states the
Bishop effective stress sigma' = sigma + alpha*Se*p and the bulk weight
rho_s*(1-phi) + rho_f*phi*S change; the exact vertical displacement is
benchmarks/poromechanics/unsaturated_reference.py:bishop_column.

The 'layered' case puts van Genuchten below z = INTERFACE and Gardner above,
inside the zone that drains, so the interface nodes are shared by two laws; its reference integrates the same
formula numerically, law by layer.

Storage does not enter either drained state, so a compressible pore fluid
shortens the explicit drainage. Strains are differences from the drained
starting frame; element-layer strains are integrated from the fixed base.

--check-convergence refines the mesh at the standard 40 steps, then the step
on the finest mesh, for each law; every run ends at the same time.

    check_bishop_column.py EXECUTABLE OUTPUT [--ndims 2] [--spacings 1 0.5 0.25] [--check-convergence]
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'benchmarks'/'poromechanics')]
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames
from scipy.integrate import cumulative_trapezoid
from unsaturated_reference import SaturationLaw, bishop_column, equivalent_pore_pressure

G, RHO, MU = 9.81, 1000.0, 1e-3
GAMMA = RHO*G
H, TABLE0, TABLE1 = 10.0, 9.0, 5.0
COLUMN = dict(height=H, phi=0.4, biot=0.9, bulk=2e7, shear=1e7)
GRAIN = COLUMN['bulk']/(1 - COLUMN['biot'])      # consistent with the Biot coefficient
FLUID_BULK, PERM = 1e5, 1e-10                    # compressible pore fluid; permeable column
LAWS = dict(van_genuchten=SaturationLaw('van_genuchten', 1/2e4, 1.6, 0.1),
            brooks_corey=SaturationLaw('brooks_corey', 1/1e4, 0.8, 0.05),
            gardner=SaturationLaw('gardner', 0.5/GAMMA))
LAYERED = ('van_genuchten', 'gardner')          # below and above z = INTERFACE
INTERFACE = 7.0                                  # between TABLE1 and TABLE0
DURATION = 4e5                                   # end time (s)
SPACINGS, STEPS = [1, 0.5, 0.25], 40
LIMITS = dict(max_error=.005)                    # finest-run error, relative to the largest displacement
# (spacing, steps) from coarse to fine; the base pressure drops at DURATION/10 in each.
SPATIAL_CASES = tuple((h, STEPS) for h in SPACINGS)
TEMPORAL_CASES = tuple((SPACINGS[-1], n) for n in (20, STEPS, 80))


from des_case import (assert_accuracy, digest, layer_strain, provenance, read_config, refinement_failures,
                      refinement_report, pore_saturation_options, run_des, write_json)


def layered_column(z):
    """bishop_column for the two-law column, by integration on a fine grid."""
    zf = np.unique(np.concatenate((np.linspace(0, H, 400001), z)))
    upper = zf >= INTERFACE
    dpi, dse = np.empty_like(zf), np.empty_like(zf)
    for side, key in ((~upper, LAYERED[0]), (upper, LAYERED[1])):
        ret = LAWS[key]
        p0, p1 = -GAMMA*(zf[side] - TABLE0), -GAMMA*(zf[side] - TABLE1)
        dpi[side] = equivalent_pore_pressure(ret, p1) - equivalent_pore_pressure(ret, p0)
        dse[side] = (1 - ret.sr)*(ret.se(p1) - ret.se(p0))
    above = cumulative_trapezoid(dse[::-1], zf[::-1], initial=0)[::-1]    # -int_z^H dSe (reversed grid)
    dsig = GAMMA*COLUMN['phi']*above
    eps = (dsig + COLUMN['biot']*dpi)/(COLUMN['bulk'] + 4*COLUMN['shear']/3)
    return np.interp(z, zf, cumulative_trapezoid(eps, zf, initial=0))


def reference(law, z):
    if law == 'layered': return layered_column(z)
    return bishop_column(LAWS[law], z, table0=TABLE0, table1=TABLE1, rho=RHO, g=G, **COLUMN)


def config(ndims, h, law, steps):
    laws = LAYERED if law == 'layered' else (law,)
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    dt, hold = DURATION/steps, max(1, steps//10)    # first output frame is the drained start
    cfg['sim'].update(modelname='bishop', max_steps=str(steps), max_time_in_yr=repr(2*DURATION/YEAR2SEC),
                      output_step_interval=str(hold), output_time_interval_in_yr='1e9')
    cfg['mesh'].update(meshing_elem_shape='1', xlength=repr(h), ylength=repr(h), zlength=repr(H), resolution=repr(h),
                       largest_size=repr(h), smallest_size=repr(h))
    cfg['control'].update(gravity=repr(G), fixed_dt=repr(dt), has_thermal_diffusion='false', PT_max_iter='100000',
                          has_poroelastic_pressure_feedback='true')
    bc = cfg['bc']
    for side in ('x0', 'x1', 'y0', 'y1', 'z0'):
        bc[f'vbc_{side}'], bc[f'vbc_val_{side}'] = '1', '0'
    bc.update(hbc_x1='0', hbc_z0='2', hbc_z1='0', hbc_val_z0=repr(GAMMA*TABLE0),
              num_hbc_period_z0='3',
              hbc_period_z0_time_in_yr='[0, ' + ', '.join(repr(k*dt/YEAR2SEC) for k in (hold, hold+1)) + ']',
              hbc_period_z0_ratio=f'[1, 1, {TABLE1/TABLE0!r}]')
    cfg['ic'].update(hydrostatic_head=repr(TABLE0 - H), pore_pressure_option='0')
    n = len(laws)
    if n > 1:
        cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[1, 0]',
                         mattype_layer_depths=f'[{(H - INTERFACE)/H!r}]')

    def each(value):
        return '[' + ', '.join([repr(value)]*n) + ']'
    cfg['ic']['porosity_by_mattype'] = each(COLUMN['phi'])
    cfg['mat'].update(num_materials=str(n), rho0=each(2650.0), bulk_modulus=each(COLUMN['bulk']),
                      shear_modulus=each(COLUMN['shear']), biot_coeff=each(COLUMN['biot']),
                      bulk_modulus_s=each(GRAIN), fluid_bulk_modulus=each(FLUID_BULK),
                      hydraulic_perm=each(PERM), fluid_visc=each(MU), fluid_rho0=each(RHO), fluid_alpha=each(0.0),
                      **pore_saturation_options(*(LAWS[k] for k in laws)))
    return cfg


def compare(folder, h, law):
    model = Dynearthsol(str(folder/'bishop')); rows = scan_frames(str(folder/'bishop'))
    coord = model.read_field(0, 'coordinate'); conn = model.read_field(0, 'connectivity')
    base = rows[1]                                  # step steps//10, before the base pressure drops
    last = rows[-1]
    z = coord[:, -1] + H
    p = model.read_field(last['frame'], 'pore pressure')
    drained = float(np.max(np.abs(p - (-GAMMA*(z - TABLE1)))))/(GAMMA*(TABLE0 - TABLE1))
    zz = coord.shape[1] - 1                         # strain is (xx, zz, xz) in 2D, (xx, yy, zz, ...) in 3D
    # Layers count upward from the fixed base; equal-volume elements make their mean volume-weighted.
    e0 = layer_strain(coord, conn, model.read_field(base['frame'], 'strain')[:, zz], h, -H, H)
    e1 = layer_strain(coord, conn, model.read_field(last['frame'], 'strain')[:, zz], h, -H, H)
    zn = np.arange(len(e0) + 1)*h
    u = np.concatenate(([0], np.cumsum((e1 - e0)*h)))
    ref = reference(law, zn)
    scale = float(np.max(np.abs(ref)))
    return dict(spacing_m=h, law=law, baseline_step=base['steps'], final_time=last['time'],
                drained_residual=drained, top_des_m=float(u[-1]), top_ref_m=float(ref[-1]),
                max_error=float(np.max(np.abs(u - ref)))/scale, z=zn.tolist(), u_des=u.tolist(), u_ref=ref.tolist())


def study(exe, out, ndims, spacings, steps, laws, *, check_convergence=False):
    out.mkdir(parents=True, exist_ok=False)
    result = dict(provenance(exe, __file__, out),
                  ndims=ndims, duration_s=DURATION, column=COLUMN, tables=[TABLE0, TABLE1], cases=[])
    if not check_convergence:
        result['steps'] = steps
    runs = list(dict.fromkeys(SPATIAL_CASES + TEMPORAL_CASES)) if check_convergence else [
        (h, steps) for h in spacings]
    keys = []
    for law in laws:
        for h, n in runs:
            folder = out/(f'{law}-h{h:g}' + (f'-n{n}' if check_convergence else '')); folder.mkdir()
            run_des(exe, folder, 'bishop', config(ndims, h, law, n), timeout=20000)
            assert Dynearthsol(str(folder/'bishop')).ndims == ndims, 'the executable and --ndims disagree'
            item = compare(folder, h, law)
            item.update(steps=n, input_sha256=digest(folder/'bishop.cfg'))
            result['cases'].append(item)
            keys.append((law, h, n))
            write_json(out/'summary.json', result)
            print(json.dumps({k: v for k, v in item.items() if k not in ('z', 'u_des', 'u_ref')}), flush=True)
    assert digest(exe) == result['executable_sha256']
    if check_convergence:
        paths = {f'{law} {name}': [(law,) + case for case in cases] for law in laws
                 for name, cases in (('spatial', SPATIAL_CASES), ('temporal', TEMPORAL_CASES))}
        report = refinement_report(dict(zip(keys, result['cases'])), paths, LIMITS)
        result['convergence'] = dict(spatial_cases=SPATIAL_CASES, temporal_cases=TEMPORAL_CASES, **report)
        write_json(out/'summary.json', result)
        failures = refinement_failures(report)
        if failures:
            raise SystemExit('Bishop column errors fail refinement: ' + '; '.join(failures))
    return result


def check_accuracy(result):
    cases = result['cases']
    for case in cases:
        assert_accuracy(case, drained_residual=.001)
    for law in sorted({c['law'] for c in cases}):
        finest = min((c for c in cases if c['law'] == law), key=lambda c: c['spacing_m'])
        assert_accuracy(finest, **LIMITS)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable', type=Path); p.add_argument('output', type=Path)
    p.add_argument('--ndims', type=int, default=2)
    p.add_argument('--spacings', type=float, nargs='+', help=f'default: {SPACINGS}')
    p.add_argument('--steps', type=int, help=f'default: {STEPS}')
    p.add_argument('--laws', nargs='+', default=list(LAWS) + ['layered'])
    p.add_argument('--measure', action='store_true', help='report errors for an exploratory run')
    p.add_argument('--check-convergence', action='store_true', help='run the fixed refinement regression')
    a = p.parse_args()
    if a.check_convergence and (a.spacings or a.steps is not None or a.measure):
        p.error('--check-convergence uses the standard spacings and steps, without --measure')
    result = study(a.executable.resolve(), a.output.resolve(), a.ndims, a.spacings or SPACINGS,
                   STEPS if a.steps is None else a.steps, a.laws, check_convergence=a.check_convergence)
    if not a.measure:
        check_accuracy(result)
