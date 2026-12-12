#!/usr/bin/env python3
"""Verify partly saturated pores with physical inertia (control.is_quasi_static = no).

Usage: check_unsaturated_inertia.py EXECUTABLE OUTPUT_DIRECTORY [--ndims 3]

- free fall: an unconstrained single-cell block under gravity, whose pore
  pressure is prescribed on every node and dries the pores along a ramp. The
  stress gradients sum to zero over the nodes, so the volume-weighted mean
  velocity is exactly -g t when every step's mass carries the water that
  gravity weighs at that step's pressure. Exact restart from a middle frame.
- column: a compressive traction T applied at once to the top of a laterally
  confined, sealed column at a uniform suction, without gravity. The first
  mode of the vertical velocity is that of a fixed-free bar of density
  rho = rho_s(1-phi) + rho_f phi S and constrained modulus M:
  a1 c lambda1 sin(c lambda1 t), with a1 = -2T/(M H lambda1^2),
  c = sqrt(M/rho) and lambda1 = pi/(2H). Its error falls with resolution, and
  the finest is far below the phase shift a mass of saturated pores gives.
- wave limit: the column's accepted timestep is the wave limit of the
  residual-saturation density, which bounds the wave speed of every
  saturation.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT / 'benchmarks/poromechanics'), str(ROOT / 'tests/functional')]
from unsaturated_reference import SaturationLaw
from Dynearthsol import YEAR2SEC, scan_frames

from des_case import (pore_saturation_options, read_config, reset_boundaries, run_model,
                      write_json)
from des_test_utils import SIDES, compare_continuation, mesh_measures

G, PHI, RHO_S, RHO_F = 10.0, 0.3, 2650.0, 1000.0
BULK = SHEAR = 1e7
LAW = SaturationLaw('van_genuchten', 1e-4, 2.0, 0.05)


def density(sat):
    return RHO_S * (1 - PHI) + RHO_F * PHI * sat


def saturation(p):
    return LAW.sr + (1 - LAW.sr) * LAW.se(p)


def inertia_config(dim, gravity):
    """A sealed elastic block with physical inertia, lithostatic under gravity."""
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['control'].update(has_PT='false', damping_option='0', is_quasi_static='false',
                          gravity=repr(gravity), has_thermal_diffusion='false')
    cfg['ic'].update(has_body_force_adjustment='false', weakzone_option='0',
                     pore_pressure_option='2', porosity_by_mattype=f'[{PHI!r}]')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0')
    cfg['mat'].update(is_plane_strain=str(dim == 2).lower(), rho0=f'[{RHO_S!r}]',
                      fluid_rho0=f'[{RHO_F!r}]', bulk_modulus=f'[{BULK!r}]',
                      shear_modulus=f'[{SHEAR!r}]', biot_coeff='[0.6]', alpha='[0]',
                      **pore_saturation_options(LAW))
    return cfg


def free_fall(exe, out, dim):
    """Mean velocity -g t of a free block while its pores dry. The stress
    terms of an element's nodal forces sum to zero, whatever the stress."""
    steps, dt, suction = 40, 1e-4, 5e4
    cfg = inertia_config(dim, G)
    cfg['sim'].update(max_steps=str(steps), output_step_interval=str(steps // 4),
                      max_time_in_yr='1', output_time_interval_in_yr='1')
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control'].update(fixed_dt=repr(dt))
    cfg['ic']['pore_pressure_value'] = '0'
    # Every node sits on a face, so every node follows the same pressure ramp.
    reset_boundaries(cfg['bc'], vbc='0', hbc='2', hbc_val=repr(-suction))
    ramp = json.dumps([0., steps * dt / YEAR2SEC])
    for side in SIDES:
        cfg['bc'].update({f'num_hbc_period_{side}': '2', f'hbc_period_{side}_time_in_yr': ramp,
                          f'hbc_period_{side}_ratio': '[0,1]'})
    folder = out / 'free-fall'
    folder.mkdir()
    model = run_model(exe, folder, cfg, 'fresh')
    x, _, volume = mesh_measures(model)
    assert model.ndims == dim and model.frames == [0, 1, 2, 3, 4]
    errors, drying = [], []
    for row in scan_frames(model.modelname):
        p = model.read_field(row['frame'], 'pore pressure')
        np.testing.assert_allclose(p, p[0], rtol=0, atol=0)
        drying.append(1 - density(saturation(p[0])) / density(1.0))
        mean = volume @ model.read_field(row['frame'], 'velocity') / volume.sum()
        expected = np.zeros(dim)
        expected[-1] = -G * row['time']
        errors.append(float(np.max(np.abs(mean - expected))) / (G * steps * dt))
    # The pressure ramp must change the density each step for this to test the mass.
    assert drying[-1] > 0.05, drying
    assert max(errors) < 1e-12, errors

    cfg['sim'].update(is_restarting='true', restarting_from_modelname='fresh', restarting_from_frame='2')
    resumed = run_model(exe, folder, cfg, 'resumed')
    assert resumed.frames == [2, 3, 4]
    payloads = compare_continuation(folder, 'fresh', resumed)
    return dict(nodes=len(x), max_relative_velocity_error=max(errors),
                final_density_drop=drying[-1], exact_restart_payloads=payloads)


def column_velocity(exe, out, dim, h):
    """First-mode velocity of a column after a sudden top load, against the analytic series."""
    height, suction, load = 1.0, 4e4, 1e3
    sat = saturation(-suction)
    rho = density(sat)
    modulus = BULK + 4 * SHEAR / 3
    speed = math.sqrt(modulus / rho)
    period = 4 * height / speed
    fraction, frames, end = 0.5, 30, 1.5 * period
    cfg = inertia_config(dim, 0.0)
    width = repr(2 * h)
    cfg['mesh'].update(xlength=width, ylength=width, zlength=repr(height), resolution=repr(h),
                       largest_size=repr(h), smallest_size=repr(h))
    cfg['control'].update(fixed_dt='0', dt_fraction=repr(fraction),
                          has_poroelastic_pressure_feedback='false')
    cfg['bc'].update(vbc_z1='0', stress_bc_z1='3', stress_val_z1=repr(-load))
    cfg['ic']['pore_pressure_value'] = repr(-suction)
    cfg['mat']['hydraulic_perm'] = '[0]'
    cfg['sim'].update(max_time_in_yr=repr(end / YEAR2SEC),
                      output_time_interval_in_yr=repr(end / frames / YEAR2SEC),
                      max_steps='100000000', output_step_interval='100000000')
    folder = out / f'column-{h:g}'
    folder.mkdir()
    model = run_model(exe, folder, cfg, 'column')
    rows = scan_frames(model.modelname)
    assert model.ndims == dim and len(rows) > frames, len(rows)
    # The wave limit of the residual-saturation density, at dt_fraction.
    x, hmin, volume = mesh_measures(model)
    expected_dt = fraction * hmin / (5 * math.sqrt(modulus / density(LAW.sr)))
    steps = [row['dt'] for row in rows[1:]]
    dt = steps[0]
    assert all(abs(d / expected_dt - 1) < 2e-13 for d in steps), (steps, expected_dt)

    lam = math.pi / (2 * height)
    zeta = x[:, -1] + height
    weight = 2 * volume * np.sin(lam * zeta) / volume.sum()
    amplitude = -2 * load * speed / (modulus * height * lam)
    # A mass with saturated pores slows the mode by this factor.
    slower = math.sqrt(rho / density(1.0))
    errors, shifts = [], []
    for row in rows:
        p = model.read_field(row['frame'], 'pore pressure')
        np.testing.assert_allclose(p, -suction, rtol=0, atol=0)
        mode = weight @ model.read_field(row['frame'], 'velocity')[:, -1]
        phase = lam * speed * row['time']
        errors.append(abs(mode / amplitude - math.sin(phase)))
        shifts.append(abs(math.sin(phase * slower) - math.sin(phase)))
    return dict(h=h, saturation=sat, dt=dt, expected_dt=expected_dt, steps=rows[-1]['steps'],
                periods=rows[-1]['time'] / period, max_error=max(errors),
                saturated_mass_shift=max(shifts))


def column(exe, out, dim):
    sizes = (0.1, 0.05, 0.025) if dim == 2 else (0.1, 0.05)
    rows = [column_velocity(exe, out, dim, h) for h in sizes]
    errors = [r['max_error'] for r in rows]
    assert all(b < a for a, b in zip(errors, errors[1:])), rows
    # Lumped linear elements shift the first-mode frequency by (lambda1 h)^2/24.
    assert errors[-1] < 0.02 and rows[-1]['saturated_mass_shift'] > 10 * errors[-1], rows
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    a = p.parse_args()
    exe, out, ndims = a.executable.resolve(), a.output.resolve(), a.ndims
    out.mkdir(parents=True, exist_ok=False)
    summary = dict(ndims=ndims, free_fall=free_fall(exe, out, ndims), column=column(exe, out, ndims))
    write_json(out / 'summary.json', summary)
    print(json.dumps(summary, indent=2))
    print('PASS: unsaturated free fall, exact restart, column first mode and wave limit')


if __name__ == '__main__':
    main()
