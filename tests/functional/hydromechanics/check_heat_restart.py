#!/usr/bin/env python3
"""Check pending shear heat, aging EP-RSF work and checkpoint guards."""

import argparse
import copy
import json
from pathlib import Path
import shutil
import struct
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'benchmarks/poromechanics'), str(ROOT/'tests/functional')]
import plastic_heat as heat
from Dynearthsol import YEAR2SEC
from des_case import expect_exit, read_config, reset_boundaries, write_json
from des_test_utils import (checkpoint_arrays, checkpoint_file, edit_checkpoint, fields,
                            physical_differences, record_name, simplex_heights, simplex_volumes)

HEAT_STATE = ('shear heat version', 'pending shear heat', 'shear heating')


def checkpoint_copy(prefix, frame, target, drop=(), replace=None):
    """Modify a copied fixture, preserving every unrelated serialized field."""
    for suffix in ('info', 'manifest'):
        source = Path(f'{prefix}.{suffix}')
        if source.exists():
            shutil.copy2(source, Path(f'{target}.{suffix}'))
    source = checkpoint_file(f'{prefix}.save.{frame:06d}')
    assert source is not None, (prefix, frame)
    shutil.copy2(source, Path(f'{target}.save.{frame:06d}.vtkhdf'))
    def payload(value):
        return lambda data: np.frombuffer(value, dtype=data.dtype).reshape(data.shape)
    edit_checkpoint(f'{target}.save.{frame:06d}', drop=drop,
                    replace={name: payload(value) for name, value in (replace or {}).items()})


def reject(exe, folder, cfg, name, reason):
    """Run cfg as model name, which must exit with status 22 and log reason."""
    cfg = copy.deepcopy(cfg)
    cfg['sim']['modelname'] = name
    expect_exit(exe, folder, name, cfg, 22, message=reason)


def ti_maxwell_case(exe, folder, dim):
    dt, steps = 0.005, 8
    tau0, viscosity, ratio = 5e7, 1e8, 0.25
    cfg = heat.configuration(dim, 'explicit', dt, steps)
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0')
    initial = [0., 0., tau0] if dim == 2 else [0., 0., 0., 0., tau0, 0.]
    cfg['ic']['initial_stress'] = repr(initial)
    cfg['mat'].update(rheology_type='maxwell', ti_axis='[0, 0, 1]',
                      ti_viscosity_ratios=repr([ratio, 0.5, 2]),
                      min_viscosity=repr(viscosity), max_viscosity=repr(viscosity))

    # With fixed strain the midpoint update relaxes the axis-containing shear
    # by the factor below. Its lost elastic energy must enter the heat budget.
    half_step = 0.5 * heat.SHEAR * dt / (viscosity * ratio)
    factor = (1 - half_step) / (1 + half_step)

    def lost_elastic_energy(time):
        shear = tau0 * factor**np.rint(time/dt)
        return (tau0*tau0 - shear*shear) / (2 * heat.SHEAR)

    base = heat.run(exe, folder, cfg)
    assert base.ndims == dim
    result = heat.analyze(base, reference=lost_elastic_energy)
    assert len(result['rows']) == steps + 1 and result['rows'][1]['pending'] > 0
    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true', restarting_from_modelname=base.modelname,
                          restarting_from_frame=str(steps//2))
    resumed = heat.run(exe, folder, restart, 'resumed')
    result['exact_continuation_payloads'] = heat.continuation(base, resumed)
    write_json(folder/'summary.json', result)
    return result


def legacy_dt_checkpoint(exe, legacy_exe, folder):
    """Compare ordinary wet conduction and resume a version 1 checkpoint."""
    folder.mkdir()
    cfg = read_config(ROOT/'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['control']['fixed_dt'] = '.01'
    cfg['bc'].update(hbc_x1='0', mantle_temperature='1600')
    cfg['ic'].update(temperature_option='0', oceanic_plate_age_in_yr='1')
    # Use equal, temperature-independent capacities to isolate the checkpoint schema.
    cfg['ic']['porosity_by_mattype'] = '[0.25]'
    cfg['mat'].update(alpha='[0]', heat_capacity='[1000]', fluid_rho0=str(json.loads(cfg['mat']['rho0'])[0]),
                      fluid_heat_capacity='1000')
    old_cfg = copy.deepcopy(cfg)
    del old_cfg['mat']['fluid_heat_capacity']
    for key in ('fluid_rho0', 'fluid_alpha', 'fluid_bulk_modulus', 'fluid_visc'):
        old_cfg['mat'][key] = f"[{old_cfg['mat'][key]}]"
    legacy = heat.run(legacy_exe, folder, old_cfg, 'legacy')
    fresh = heat.run(exe, folder, cfg, 'fresh')
    assert np.ptp(legacy.read_field(0, 'temperature')) > 1
    step = 1
    keys = ('dt controls version', 'dt controls')
    old = checkpoint_arrays(folder/f'legacy.save.{step:06d}', keys)
    new = checkpoint_arrays(folder/f'fresh.save.{step:06d}', keys)
    assert old[keys[0]].item() == 1 and len(old[keys[1]]) == 11
    assert new[keys[0]].item() == 3 and len(new[keys[1]]) == 14
    np.testing.assert_array_equal(new[keys[1]], np.r_[old[keys[1]], 0., 0., 0.])
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=legacy.modelname,
                      restarting_from_frame=str(step))
    resumed = heat.run(exe, folder, cfg, 'legacy-resumed')
    reference = {r['steps']: r for r in heat.scan_frames(legacy.modelname)}
    counts = {}
    for model in (fresh, resumed):
        count = 0
        for row in heat.scan_frames(model.modelname):
            original = reference[row['steps']]
            assert original['time'] == row['time']
            a = fields(f"{legacy.modelname}.save.{original['frame']:06d}")
            b = fields(f"{model.modelname}.save.{row['frame']:06d}")
            diff = [key for key in physical_differences(a, b) if record_name(key) not in keys]
            assert not diff, (model.modelname, row, diff)
            count += 1
        counts[Path(model.modelname).name] = count
    assert counts['legacy-resumed'] > 0
    return counts


def initial_temperature_checks(exe, folder, dim):
    cfg = read_config(ROOT/'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim']['max_steps'] = '1'
    cfg['mesh'].update(resolution='.25', largest_size='.25', smallest_size='.25')
    cfg['control'].update(has_PT='false', is_quasi_static='false', gravity='0', fixed_dt='.01',
                          has_thermal_diffusion='true', has_thermal_pressurization='true')
    cfg['ic'].update(temperature_option='4', temperature_background='400', weakzone_option='0',
                     has_body_force_adjustment='false', isostasy_adjustment_time_in_yr=repr(.025/YEAR2SEC))
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
    cfg['bc'].update(surface_temperature='400', mantle_temperature='400')
    cfg['mat']['alpha'] = '[3e-5]'
    model = heat.run(exe, folder, cfg, 'isothermal-isostasy')
    assert model.ndims == dim
    assert 'Adjusted isostasy for 2 steps.' in (folder/'isothermal-isostasy.log').read_text()
    np.testing.assert_array_equal(model.read_field(0, 'temperature'), 400.)
    np.testing.assert_array_equal(model.read_field(0, 'stress'), 0.)

    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                          restarting_from_frame='0', modelname='conflicting-temperature')
    for face, legacy in (('z0', 'mantle_temperature'), ('z1', 'surface_temperature')):
        conflict = copy.deepcopy(restart)
        conflict['bc'].update({f'tbc_{face}': '1', f'tbc_val_{face}': '410'})
        expect_exit(exe, folder, f'conflicting-temperature-{face}', conflict, 11,
                    message=f'Conflicting boundary temperatures in bc.{legacy} and bc.tbc_val_{face}')
    del restart['bc']['surface_temperature']
    restart['bc'].update(tbc_x0='1', tbc_val_x0='400', tbc_z1='1', tbc_val_z1='410')
    expect_exit(exe, folder, 'conflicting-temperature', restart, 11,
                message='Intersecting temperature boundaries require equal finite values')

    cfg['sim']['has_output_during_remeshing'] = 'true'
    cfg['control'].update(has_moving_mesh='true', has_thermal_diffusion='false',
                          has_thermal_pressurization='false', has_hydraulic_diffusion='false')
    cfg['ic'].update(isostasy_adjustment_time_in_yr='0', temperature_anomaly_amplitude='40',
                     temperature_anomaly_xcenter='.5', temperature_anomaly_ycenter='.5', temperature_anomaly_zcenter='-.5',
                     temperature_anomaly_xwidth='.2', temperature_anomaly_ywidth='.2', temperature_anomaly_zwidth='.2')
    cfg['mesh'].update(quality_check_step_interval='1', min_quality='.95')
    for option, fixed in ((1, None), (13, 360.)):
        cfg['mesh']['remeshing_option'] = str(option)
        if fixed is not None:
            cfg['bc'].update(tbc_z0='1', mantle_temperature=str(fixed))
        model = heat.run(exe, folder, cfg, f'gaussian-remesh-{option}')
        rows = heat.scan_frames(model.modelname)
        pairs = [(a, b) for a, b in zip(rows, rows[1:]) if a['steps'] == b['steps'] > 0]
        assert pairs, rows
        frame = pairs[-1][1]['frame']
        z = model.read_field(frame, 'coordinate')[:, -1]
        temperature = model.read_field(frame, 'temperature')
        bottom = temperature[np.isclose(z, -1.)]
        assert len(bottom) and np.max(temperature) > 401.
        if fixed is None:
            assert np.max(np.abs(bottom-400.)) < 1., bottom
        else:
            np.testing.assert_array_equal(bottom, fixed)


def default_boundary_remesh(exe, folder):
    """Writing the default top boundary preserves legacy bottom recovery."""
    core = ROOT/'benchmarks-cores'
    cfg = read_config(core/'test-tiny-long.cfg')
    cfg['sim'].update(max_steps='20', output_step_interval='1', has_output_during_remeshing='true')
    cfg['mesh'].update(poly_filename=str(core/'cube.poly'), min_quality='1', quality_check_step_interval='1')
    implicit = heat.run(exe, folder, cfg, 'implicit-top')
    cfg['bc'].update(tbc_z1='1', tbc_val_z1=cfg['bc']['surface_temperature'])
    explicit = heat.run(exe, folder, cfg, 'explicit-top')
    rows = heat.scan_frames(implicit.modelname)
    assert [(r['steps'], r['time']) for r in rows] == [
        (r['steps'], r['time']) for r in heat.scan_frames(explicit.modelname)]
    assert any(a['steps'] == b['steps'] > 0 for a, b in zip(rows, rows[1:])), rows
    for row in rows:
        frame = row['frame']
        diff = physical_differences(fields(f'{implicit.modelname}.save.{frame:06d}'),
                                    fields(f'{explicit.modelname}.save.{frame:06d}'))
        assert not diff, (frame, diff)


# Sealed, constant-volume shear cell with no heat conduction.
BIOT, FAILURE_COEFF, POROSITY = .8, 1., .2
FLUID_BULK, FLUID_ALPHA = 2.2e9, 2e-4
WET_CAPACITY = (1-POROSITY)*heat.CAPACITY+POROSITY*1000*4180
STORAGE = POROSITY/FLUID_BULK+(BIOT-POROSITY)*(1-BIOT)/heat.BULK
THERMAL_CONTENT = POROSITY*FLUID_ALPHA


def rsf_reference(times, theta0, widths, conn, volume, coupled, split_storage):
    """Aging Euler solution and scalar boundary work minus elastic storage."""
    a, b, distance, speed0 = .01, .015, .01, .001
    speed = 2*heat.RATE*widths
    intervals = np.diff(times)
    equilibrium = distance/speed
    factors = np.vstack((np.ones(len(widths)), np.cumprod(1-intervals[:, None]*speed/distance, axis=0)))
    theta = equilibrium+(theta0-equilibrium)*factors
    mu = np.tan(np.pi/6)+a*np.log(speed/speed0)+b*np.log(speed0*theta/distance)
    tau, energy = np.zeros_like(theta), np.zeros_like(theta)
    pressure = None
    if coupled:
        vertices = conn.ravel()
        weights = np.repeat(volume, conn.shape[1])
        node_volume = np.bincount(vertices, weights)

        def lump(values):
            return np.bincount(vertices, weights*np.repeat(values, conn.shape[1]))/node_volume

        pressure = np.zeros((len(times), len(node_volume)))
        dp = np.zeros(len(node_volume))
        pending_heat = np.zeros(len(volume))

    for i, dt in enumerate(intervals, 1):
        confinement = heat.CONFINING
        if coupled:
            # The previous step's work heats the nodes. Pressure uses element
            # means of the nodal source, then distributes it back to the nodes.
            source = THERMAL_CONTENT*lump(pending_heat)/WET_CAPACITY+split_storage*dp
            dp = lump(source[conn].mean(axis=1))/(STORAGE+split_storage)
            pressure[i] = pressure[i-1]+dp
            # PT updates stress before pressure. Explicit stepping reverses them.
            p = pressure[i-1] if split_storage else pressure[i]
            confinement = heat.CONFINING+(BIOT-FAILURE_COEFF)*p[conn].mean(axis=1)
        strength = (heat.YIELD+confinement*mu[i])/np.sqrt(1+mu[i]*mu[i])
        tau[i] = np.minimum(tau[i-1]+2*heat.SHEAR*heat.RATE*dt, strength)
        external = (tau[i-1]+tau[i])*heat.RATE*dt
        stored = (tau[i]*tau[i]-tau[i-1]*tau[i-1])/(2*heat.SHEAR)
        pending_heat = np.maximum(0., external-stored)
        energy[i] = energy[i-1]+pending_heat
    return theta, mu, tau, energy, pressure


def rsf_case(exe, folder, dim, dt=.005, steps=12, coupled=False, method='pt1'):
    folder.mkdir()
    cfg = heat.configuration(dim, method, dt, steps)
    cfg['mat'].update(rheology_type='elasto-plastic-rate-state-friction',
                      direct_a='[.01]', evolution_b='[.015]', state_var_model='1',
                      characteristic_distance='[.01]', characteristic_velocity='[.001]',
                      friction_angle0='[30]', friction_angle1='[30]')
    cfg['control']['rsf_slip_rate_projection_option'] = '1'
    capacity, split_storage = heat.CAPACITY, 0.
    if coupled:
        cfg['control'].update(has_hydraulic_diffusion='true', has_thermal_diffusion='true',
                              has_darcy_heat_advection='true', has_thermal_pressurization='true')
        cfg['ic']['porosity_by_mattype'] = repr([POROSITY])
        # Derive grain stiffness from the shear cell's drained modulus and Biot coefficient.
        cfg['mat'].pop('bulk_modulus_s', None)
        cfg['mat'].update(biot_coeff=repr([BIOT]), failure_pressure_coeff=repr([FAILURE_COEFF]),
                          fluid_bulk_modulus=repr(FLUID_BULK), hydraulic_perm='[0]',
                          fluid_rho0='1000', fluid_heat_capacity='4180', fluid_alpha=repr(FLUID_ALPHA))
        capacity = WET_CAPACITY
        if method.startswith('pt'):
            split_storage = BIOT**2/(heat.BULK+(heat.SHEAR/3 if dim == 2 else 0))
    model = heat.run(exe, folder, cfg)
    times = np.array([row['time'] for row in heat.scan_frames(model.modelname)])
    theta0 = model.read_field(model.frames[0], 'friction state variable')
    x, conn = (model.read_field(model.frames[0], key) for key in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, conn)
    widths = simplex_heights(x, conn, volume)

    def reference(ts):
        return rsf_reference(ts, theta0, widths, conn, volume, coupled, split_storage)

    theta, mu, tau, energy, expected_pressure = reference(times)
    result = heat.analyze(model, capacity=capacity, reference=lambda ts: energy @ volume / volume.sum())
    for i, frame in enumerate(model.frames[1:], 1):
        np.testing.assert_allclose(model.read_field(frame, 'friction state variable'), theta[i], rtol=2e-13)
        np.testing.assert_allclose(model.read_field(frame, 'dynamic friction coefficient'), mu[i], rtol=2e-13)
        if coupled:
            # Accumulated temperature roundoff, converted to pressure in Pa.
            tolerance = i*np.finfo(float).eps*heat.T0*THERMAL_CONTENT/STORAGE
            np.testing.assert_allclose(model.read_field(frame, 'pore pressure'), expected_pressure[i],
                                       rtol=2e-12, atol=tolerance)
        stress = model.read_field(frame, 'stress')
        np.testing.assert_allclose((stress[:, 0]-stress[:, dim-1])/2, tau[i], rtol=2e-12)
    restart = copy.deepcopy(cfg)
    middle = steps//2
    restart['sim'].update(is_restarting='true', restarting_from_modelname=str(folder/'cell'),
                          restarting_from_frame=str(middle))
    resumed = heat.run(exe, folder, restart, 'resumed')
    extra = ('friction state variable', 'dynamic friction coefficient')
    if coupled:
        extra += ('pore pressure',)
    result['exact_continuation_payloads'] = heat.continuation(model, resumed, extra)
    restart['control']['fixed_dt'] = repr(.4*dt)
    changed = heat.run(exe, folder, restart, 'changed')
    result['changed_timestep'] = heat.analyze(changed, initial_generated=energy[middle] @ volume, capacity=capacity,
        reference=lambda ts: reference(np.r_[times[:middle], ts])[3][middle:] @ volume / volume.sum())
    result['element_widths_m'] = widths.tolist()
    result['coupled'] = coupled
    result['heat_capacity_J_m3_K'] = capacity
    if coupled:
        epsilon0 = model.read_field(model.frames[0], 'strain')[:, :dim].sum(axis=1)
        balances = []
        for frame in model.frames:
            pressure = model.read_field(frame, 'pore pressure')[conn].mean(axis=1)
            temperature = model.read_field(frame, 'temperature')[conn].mean(axis=1)
            epsilon = model.read_field(frame, 'strain')[:, :dim].sum(axis=1)-epsilon0
            pending = heat.water.checkpoint_field(model, frame, 'pending pore pressure increment')
            content = STORAGE*pressure+BIOT*epsilon-THERMAL_CONTENT*(temperature-heat.T0)
            balance = (content-split_storage*pending[conn].mean(axis=1)) @ volume
            balances.append(float(balance))
        assert max(abs(value) for value in balances) < 1e-15, balances
        result['split_fluid_budget_m3'] = balances
    result['scope'] = 'Nonzero a/b, evolving aging state and friction; scalar boundary work minus elastic storage.'
    write_json(folder/'summary.json', result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    case = parser.add_mutually_exclusive_group()
    case.add_argument('--study', action='store_true', help='Run only the prescribed RSF shear-cell study.')
    case.add_argument('--ti-maxwell', action='store_true', help='Run the CPU TI Maxwell relaxation and restart check.')
    parser.add_argument('--coupled', action='store_true', help='With --study, include sealed porosity and fluid thermal expansion.')
    parser.add_argument('--dt', type=float, default=.005)
    parser.add_argument('--steps', type=int, default=12)
    parser.add_argument('--legacy-executable', type=Path,
                        help='Version 1 executable for wet conduction and nonzero-step restart.')
    args = parser.parse_args()
    if args.coupled and not args.study:
        parser.error('--coupled requires --study')
    exe, folder = args.executable.resolve(), args.output.resolve()
    if args.ti_maxwell:
        folder.mkdir(parents=True, exist_ok=False)
        result = ti_maxwell_case(exe, folder, args.ndims)
        print(json.dumps({key: result[key] for key in ('dimensions', 'saved_frames',
                          'balance_error_over_yield_volume', 'work_error_over_yield_volume',
                          'exact_continuation_payloads')}, indent=2))
        return
    if args.study:
        result = rsf_case(exe, folder, args.ndims, args.dt, args.steps, args.coupled)
        shutil.copy2(__file__, folder/'checker.py')
        print(json.dumps({key: result[key] for key in ('dimensions', 'saved_frames', 'coupled',
                          'balance_error_over_yield_volume', 'work_error_over_yield_volume')}, indent=2))
        return
    folder.mkdir(parents=True, exist_ok=False)
    initial_temperature_checks(exe, folder/'initial-temperature', args.ndims)
    if args.ndims == 2:
        default_boundary_remesh(exe, folder/'default-temperature-boundary')
    cfg = heat.configuration(args.ndims, 'pt1', .005, 6)
    base = heat.run(exe, folder, cfg)
    reference = heat.analyze(base)
    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true', restarting_from_modelname=str(folder/'cell'),
                          restarting_from_frame='3')
    resumed = heat.run(exe, folder, restart, 'resumed')
    exact = heat.continuation(base, resumed)
    changed = copy.deepcopy(restart)
    changed['control']['fixed_dt'] = '.002'
    changed_model = heat.run(exe, folder, changed, 'changed')
    changed_result = heat.analyze(changed_model, initial_generated=reference['rows'][3]['generated'])

    checkpoint_copy(folder/'cell', 0, folder/'legacy-zero', drop=HEAT_STATE)
    zero = copy.deepcopy(restart)
    zero['sim'].update(restarting_from_modelname=str(folder/'legacy-zero'), restarting_from_frame='0')
    legacy_zero = heat.run(exe, folder, zero, 'zero-resumed')
    legacy_exact = heat.continuation(base, legacy_zero)

    for key in HEAT_STATE:
        name = 'missing-'+key.replace(' ', '-')
        checkpoint_copy(folder/'cell', 3, folder/name, drop=(key,))
        broken = copy.deepcopy(restart)
        broken['sim']['restarting_from_modelname'] = str(folder/name)
        reject(exe, folder, broken, name+'-run', 'Incomplete shear-heat checkpoint')
    disabled = copy.deepcopy(restart)
    disabled['control']['has_shear_heating'] = 'false'
    reject(exe, folder, disabled, 'disable-pending', 'Cannot disable shear heating')
    checkpoint_copy(folder/'cell', 3, folder/'unknown-version',
                    replace={'shear heat version': struct.pack('i', 2)})
    unknown = copy.deepcopy(restart)
    unknown['sim']['restarting_from_modelname'] = str(folder/'unknown-version')
    reject(exe, folder, unknown, 'unknown-version-run', 'Unsupported shear-heat checkpoint version')
    result = dict(dimensions=args.ndims, exact_continuation_payloads=exact,
                  legacy_zero_exact_payloads=legacy_exact, rejected_schemas=5,
                  reference=reference, changed_timestep=changed_result,
                  rsf=rsf_case(exe, folder/'rsf', args.ndims),
                  scope='Plastic and aging EP-RSF work and checkpoint ownership; this is not a complete earthquake cycle.')
    if args.legacy_executable:
        result['version_1_checkpoint'] = legacy_dt_checkpoint(
            exe, args.legacy_executable.resolve(), folder/'version-1')
    write_json(folder/'summary.json', result)
    shutil.copy2(__file__, folder/'checker.py')
    print(json.dumps({k: result[k] for k in ('dimensions', 'exact_continuation_payloads',
                                           'legacy_zero_exact_payloads', 'rejected_schemas')}, indent=2))


if __name__ == '__main__':
    main()
