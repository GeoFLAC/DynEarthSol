#!/usr/bin/env python3
"""Check explicit and GVS fluid content, wave limits and restart.

Usage: check_explicit.py EXECUTABLE OUTPUT_DIRECTORY

On a sealed fixed mesh with zero hydraulic mobility, the pressure storage
change must equal minus the projected volumetric strain. Uniform compression
checks Maxwell stress, and a nonuniform pressure ramp checks stress projection.
"""

import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'tests/functional'))
sys.path.insert(0, str(ROOT / "benchmarks/poromechanics"))
from unsaturated_reference import SaturationLaw
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames

from des_case import (digest, material_properties, mean_stress_modulus,
                      read_config, reset_boundaries, pore_saturation_options, run_model, write_json)
from des_test_utils import (SIDES, checkpoint_arrays, compare_continuation, fields,
                            lumped_volumes, mesh_measures, record_name, run_des,
                            runtime_key, simplex_volumes)


SOIL = SaturationLaw('van_genuchten', 2e-4, 1.6, .1)

def stress_coupling(executable, output, dim, method, rheology):
    """An isochoric pressure ramp and decaying shear select the viscous EVP branch."""
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    dt, viscosity, shear, biot, pressure = .01, 1e5, 1e7, .6, 4e4
    cfg['sim'].update(modelname='ramp', max_steps='2')
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control'].update(has_PT='false', gravity='0', has_thermal_diffusion='false',
                          fixed_dt=repr(dt), is_using_mixed_stress='false',
                          use_global_velocity_scaling=str(method == 'gvs'))
    initial = [5000., -5000.] + [0.] * (1 if dim == 2 else 4)
    cfg['ic'].update(has_body_force_adjustment='false', weakzone_option='0',
                     initial_stress_option='1', initial_stress=json.dumps(initial),
                     pore_pressure_option='2', pore_pressure_value='0')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', stress_bc='0', hbc='2', hbc_val=repr(pressure))
    times = json.dumps([0., 2*dt/YEAR2SEC])
    for side in SIDES:
        cfg['bc'].update({f'num_hbc_period_{side}': '2', f'hbc_period_{side}_time_in_yr': times,
                          f'hbc_period_{side}_ratio': '[0,1]'})
    cfg['mat'].update(rheology_type=rheology, is_plane_strain=str(dim == 2),
                      min_viscosity=repr(viscosity), max_viscosity=repr(viscosity),
                      biot_coeff=f'[{biot}]', hydraulic_perm='[0]',
                      cohesion0='[1e7]', cohesion1='[1e7]')
    output.mkdir()
    run_des(executable, output, 'input', cfg, timeout=60)
    model = Dynearthsol(str(output/'ramp'))
    rows = scan_frames(model.modelname)
    assert model.ndims == dim and [row['steps'] for row in rows] == [0, 1, 2]
    relax = (1 - dt*shear/(2*viscosity))/(1 + dt*shear/(2*viscosity))
    errors = []
    for row in rows[1:]:
        frame, step = row['frame'], row['steps']
        p = pressure*step/2
        np.testing.assert_allclose(model.read_field(frame, 'pore pressure'), p, rtol=1e-12, atol=0)
        np.testing.assert_array_equal(model.read_field(frame, 'strain'), 0.)
        effective = np.zeros(len(initial)) if rheology == 'viscous' else np.array(initial)*relax**step
        total = effective.copy()
        total[:dim] -= biot*p
        s = model.read_field(frame, 'stress')
        np.testing.assert_allclose(s, np.broadcast_to(total, s.shape), rtol=0, atol=1e-10)
        errors.append(float(np.max(np.abs(s-total))))
        if dim == 2:
            yy = checkpoint_arrays(output/f'ramp.save.{frame:06d}', ['stressyy'])['stressyy']
            np.testing.assert_allclose(yy, -biot*p, rtol=0, atol=1e-10)
    return max(errors)


def single_step(executable, output, cfg, dim):
    run_des(executable, output, 'case', cfg, timeout=60)
    model = Dynearthsol(str(output/'case'))
    assert model.ndims == dim and [row['steps'] for row in scan_frames(model.modelname)] == [0, 1]
    normal = model.read_field(1, 'stress')[:, :dim]
    if dim == 2:
        yy = checkpoint_arrays(output/'case.save.000001', ['stressyy'])['stressyy']
        normal = np.column_stack((normal, yy))
    return model, normal


def saturated_block(dim):
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(modelname='case', max_steps='1')
    cfg['control'].update(has_PT='false', gravity='0', has_thermal_diffusion='false', fixed_dt='.01')
    cfg['ic'].update(has_body_force_adjustment='false', weakzone_option='0',
                     pore_pressure_option='2', pore_pressure_value='0')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0')
    cfg['mat'].update(is_plane_strain=str(dim == 2).lower(), biot_coeff='[0.6]', hydraulic_perm='[0]')
    return cfg


def physical_wave_limit(exe, folder, dim, feedback, source=None, permeability=0., rheology='elastic'):
    cfg = saturated_block(dim)
    cfg['sim']['max_steps'] = '3'
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control'].update(is_quasi_static='false', fixed_dt='0', dt_fraction='.5',
                          has_poroelastic_pressure_feedback=str(feedback).lower(),
                          has_local_time_stepping='true')
    speed, rho_s, rho_f = .01, 2650., 1000.
    cfg['bc'].update(vbc_z1='3', vbc_val_z1=repr(-speed))
    cfg['mat'].update(rheology_type=rheology, bulk_modulus='[1e7]', shear_modulus='[6e6]', alpha='[0]',
                      rho0=f'[{rho_s}]', fluid_rho0=repr(rho_f), hydraulic_perm=f'[{permeability}]')
    if rheology == 'viscous':
        cfg['mat'].update(min_viscosity='5e5', max_viscosity='5e5')
    if source is not None:
        cfg['sim'].update(is_restarting='true', restarting_from_modelname=str(source), restarting_from_frame='1')
    name = 'fresh' if source is None else 'resumed'
    model = run_model(exe, folder, cfg, name)
    rows = scan_frames(model.modelname)
    first_step = 0 if source is None else 1
    assert model.ndims == dim and [r['steps'] for r in rows] == list(range(first_step, 4))
    _, h, _ = mesh_measures(model)
    mat = material_properties(cfg)
    phi, alpha = mat['porosity'], mat['biot']
    rho = (1-phi)*rho_s + phi*rho_f
    inverse_biot = phi/mat['fluid_bulk'] + (alpha-phi)/mat['grain_bulk']
    feedback_bulk = alpha**2/inverse_biot if feedback or rheology == 'viscous' else 0.
    # The dynamic CFL branch uses the drained P-wave modulus K + 4G/3.
    # The pressure term follows from the lumped P1 trace bound; the old
    # reference omitted the shear contribution and therefore underpredicted
    # the accepted step whenever G was nonzero.
    wave_modulus = mat['bulk'] + 4*mat['shear']/3
    stiffness = 4*wave_modulus + .25*(dim+1)**2*feedback_bulk
    expected = .5*h*math.sqrt(rho/stiffness)
    if permeability:
        storage = inverse_biot
        if not feedback:
            storage += alpha**2/mean_stress_modulus(dim, mat['bulk'], mat['shear'])
        diffusion = .25*h*h*storage*mat['viscosity']/permeability
        assert diffusion < expected
        expected = diffusion

    before, after = rows[0]['frame'], rows[1]['frame']
    dt = rows[1]['time']-rows[0]['time']
    checkpoint = folder/f'{name}.save.{after:06d}'
    saved = checkpoint_arrays(checkpoint, ['dt'])['dt'][0]
    np.testing.assert_allclose(saved, expected, rtol=2e-13, atol=0,
                               err_msg='Hydraulic fine wave timestep')
    # LTS stores the fine mechanics interval as `dt`; output time can span
    # one or two such intervals when the wave schedule is active.
    assert saved*(1-2e-13) <= dt <= saved*2*(1+2e-13), (
        f'LTS outer interval {dt:.17g} s exceeds its one-to-two fine-step range '
        f'({saved:.17g} s)')
    strain = model.read_field(after, 'strain') - model.read_field(before, 'strain')
    np.testing.assert_allclose(strain[:, :dim].sum(axis=1), -speed*dt, rtol=2e-13, atol=0)
    p = model.read_field(before, 'pore pressure')
    if feedback:
        p += alpha*speed*dt/inverse_biot
    np.testing.assert_allclose(model.read_field(after, 'pore pressure'), p, rtol=2e-13, atol=0)
    return model, dict(dimension=dim, expected_dt_s=expected, accepted_dt_s=dt)


def dry_wave_limit(exe, folder, dim):
    """Compare a sealed block to the identical dry mesh as phi and alpha vanish."""
    report = {}
    for mode in ('physical', 'scaled', 'gvs', 'gvs-floor'):
        cfg = saturated_block(dim)
        cfg['control'].update(fixed_dt='0', dt_fraction='1', damping_option='0',
                              is_quasi_static=str(mode != 'physical').lower(),
                              use_global_velocity_scaling=str(mode.startswith('gvs')).lower(),
                              characteristic_speed='1e-5', inertial_scaling='1e5',
                              has_local_time_stepping='true')
        # Cross the shear-speed ceiling, where the mass and dry step
        # use the same speed but the dry Courant factor becomes 1/5.
        if mode == 'gvs-floor':
            cfg['control']['inertial_scaling'] = '1e8'
        courant = .2 if mode == 'gvs-floor' else .5
        rho_s, rho_f = 2650., 1000.
        cfg['mat'].update(alpha='[0]', fluid_alpha='0', shear_modulus='[6e6]', biot_coeff='[0]',
                          rho0=f'[{rho_s}]', fluid_rho0=repr(rho_f))
        cfg['ic']['porosity_by_mattype'] = '[0]'
        cfg['control']['has_hydraulic_diffusion'] = 'false'
        dry = run_model(exe, folder/mode, cfg, 'dry')
        reference_dt = checkpoint_arrays(folder/mode/'dry.save.000001', ['dt'])['dt'][0]
        cfg['control']['has_hydraulic_diffusion'] = 'true'
        if mode != 'physical':
            cfg['control'].update(fluid_mass_option='1', porosity_evolution_option='2')
        ratios = []
        for phi in (.1, 1.e-3, 1.e-7, 0.):
            alpha = 2*phi
            cfg['ic']['porosity_by_mattype'] = f'[{phi}]'
            cfg['mat']['biot_coeff'] = f'[{alpha}]'
            wet = run_model(exe, folder/mode, cfg, f'phi-{phi:g}')
            # LTS may extend the saved outer interval after adding pressure
            # stiffness. Compare the same fine mechanics interval on both runs.
            wet_dt = checkpoint_arrays(
                folder/mode/f'phi-{phi:g}.save.000001', ['dt'])['dt'][0]
            ratio = wet_dt/reference_dt
            if phi:
                mat = material_properties(cfg)
                storage = phi/mat['fluid_bulk'] + (alpha-phi)/mat['grain_bulk']
                mass = 1-phi*(1-rho_f/rho_s) if mode == 'physical' else 1.
                # Dynamic inertia uses the drained P-wave modulus; scaled
                # quasistatic inertia uses the bulk modulus in its pressure
                # wave bound.
                pressure_modulus = mat['bulk'] + (4*mat['shear']/3 if mode == 'physical' else 0.)
                increment = (.5*(dim+1)*courant*alpha)**2/(pressure_modulus*storage)
                expected = math.sqrt(mass/(1+increment))
                np.testing.assert_allclose(ratio, expected, rtol=1.e-11)
            else:
                assert ratio == 1.
            ratios.append(ratio)
        assert np.all(np.diff(ratios) > 0)
        report[mode] = ratios
    return report


def wave_limits(exe, output, dim):
    sources, report = {}, {}
    for mode, feedback in (('drained', False), ('undrained', True)):
        folder = output/mode
        _, record = physical_wave_limit(exe, folder, dim, feedback)
        sources[mode] = folder/'fresh'
        resumed, _ = physical_wave_limit(exe, folder, dim, feedback, source=sources[mode])
        record['exact_restart_payloads'] = compare_continuation(folder, 'fresh', resumed)
        report[mode] = record
    for original, feedback in (('drained', True), ('undrained', False)):
        name = f'{original}-switch'
        _, report[name] = physical_wave_limit(exe, output/name, dim, feedback, source=sources[original])
    _, report['diffusion'] = physical_wave_limit(exe, output/'diffusion', dim, False, permeability=1e-6)
    _, report['viscous-cap'] = physical_wave_limit(exe, output/'viscous-cap', dim, False, rheology='viscous')
    return report


def maxwell_compression(executable, output, dim, rheology, moving):
    cfg = saturated_block(dim)
    bulk, shear, viscosity, biot, dt = 2e7, 1e7, 1e5, .6, .01
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control'].update(has_moving_mesh=str(moving).lower(), is_using_mixed_stress='false')
    cfg['bc'].update(vbc_z1='3', vbc_val_z1='-.01')
    cfg['mat'].update(rheology_type=rheology, bulk_modulus=f'[{bulk}]', shear_modulus=f'[{shear}]',
                      min_viscosity=repr(viscosity), max_viscosity=repr(viscosity),
                      cohesion0='[1e7]', cohesion1='[1e7]')
    model, normal = single_step(executable, output, cfg, dim)

    # Uniaxial kinematics in a 1 m specimen, with zero fluid exchange.
    delta = -.01*dt
    storage = .3/2.17e9 + (biot - .3)*(1-biot)/bulk
    expected_pressure = -biot*delta/storage
    strain = model.read_field(1, 'strain')[:, :dim].sum(axis=1)
    np.testing.assert_allclose(strain, delta, rtol=5e-13, atol=0)
    np.testing.assert_allclose(model.read_field(1, 'pore pressure'), expected_pressure, rtol=5e-13, atol=0)
    deviatoric = np.full(3, -delta/3)
    deviatoric[dim-1] += delta
    effective = bulk*delta + 2*shear*deviatoric/(1 + dt*shear/(2*viscosity))
    expected = effective - biot*expected_pressure
    np.testing.assert_allclose(normal, np.broadcast_to(expected, normal.shape), rtol=0, atol=1e-7)
    return float(np.max(np.abs(normal - expected)))


def mixed_pressure_stress(executable, output, dim):
    cfg = saturated_block(dim)
    cfg['control'].update(is_using_mixed_stress='true')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0')
    cfg['bc'].update(hbc_z1='2', hbc_val_z1='1e4', num_hbc_period_z1='2',
                     hbc_period_z1_time_in_yr=json.dumps([0, .01/YEAR2SEC]),
                     hbc_period_z1_ratio='[0,1]')
    model, normal = single_step(executable, output, cfg, dim)
    np.testing.assert_array_equal(model.read_field(1, 'strain'), 0.)
    x, _, nodal_volume = mesh_measures(model)
    conn = model.read_field(0, 'connectivity')
    pressure = np.where(x[:, -1] == 0, 1e4, 0)
    np.testing.assert_allclose(model.read_field(1, 'pore pressure'), pressure, rtol=5e-13, atol=0)
    raw = -.6*pressure[conn].mean(axis=1)
    nodal = lumped_volumes(x, conn, raw*simplex_volumes(x, conn))/nodal_volume
    projected = nodal[conn].mean(axis=1)
    assert np.max(np.abs(projected - raw)) > 100
    np.testing.assert_allclose(normal, np.broadcast_to(projected[:, None], normal.shape), rtol=0, atol=1e-8)
    return float(np.max(np.abs(normal - projected[:, None])))


def main():
    executable, output = (Path(p).resolve() for p in sys.argv[1:])
    output.mkdir(parents=True, exist_ok=False)
    executable_hash = digest(executable)
    summary = {}
    for method in ('explicit', 'gvs-shear', 'gvs-bulk'):
        baseline = None
        for law, initial in [(0, 1000), (1, 1000), (2, 1000), (3, 1000), (1, -1e4)]:
            name = f'{method}-law{law}-p{initial:g}'
            folder = output / name
            folder.mkdir()
            cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
            cfg['sim'].update(modelname='fresh', max_steps='64', max_time_in_yr='1',
                              output_step_interval='1')
            cfg['control'].update(has_PT='false', is_quasi_static='true',
                                  has_thermal_diffusion='false', gravity='0',
                                  has_moving_mesh='false', fixed_dt='0', dt_fraction='.5',
                                  inertial_scaling='1e5', characteristic_speed='1e-5',
                                  has_local_time_stepping='false',
                                  use_global_velocity_scaling=str(method != 'explicit').lower(),
                                  mass_scaling_reference_speed=method.split('-')[-1]
                                      if method != 'explicit' else 'shear')
            cfg['bc'].update(vbc_x1='1', stress_val_z1='-1000')
            reset_boundaries(cfg['bc'], hbc='0')
            cfg['ic'].update(has_body_force_adjustment='false',
                             pore_pressure_value=str(initial), pore_pressure_option='2')
            cfg['mat'].update(bulk_modulus='[2e7]', shear_modulus='[1e7]', alpha='[0]', hydraulic_perm='[0]')
            # Every law takes the parameters of SOIL, the reference of the unsaturated case.
            cfg['mat'].update(pore_saturation_options(SOIL), pore_saturation_option=f'[{law}]')
            run_des(executable, folder, 'fresh', cfg, timeout=60)
            model = Dynearthsol(str(folder / 'fresh'))
            rows = scan_frames(str(folder / 'fresh'))
            assert len(rows) == 65
            x, height, nodal_volume = mesh_measures(model)
            conn = model.read_field(0, 'connectivity')
            dim = int(model.ndims)
            volume = simplex_volumes(x, conn)
            p0 = model.read_field(0, 'pore pressure')
            np.testing.assert_array_equal(p0, initial)
            eps0 = model.read_field(0, 'strain')[:, :dim].sum(axis=1)
            material = material_properties(cfg)
            inverse_biot = (material['porosity']/material['fluid_bulk'] +
                            (material['biot']-material['porosity'])/material['grain_bulk'])
            feedback = material['biot']**2/inverse_biot
            wave_modulus = material['bulk'] + 4*material['shear']/3 + feedback
            speed = checkpoint_arrays(folder/'fresh.save.000000', ['max_vbc_val'])['max_vbc_val'][0]
            if method != 'explicit':
                # GVS uses the larger of its saved boundary speed and the initial
                # element-mean speed when converting the pressure length to time.
                velocity = model.read_field(0, 'velocity')
                element_velocity = velocity[conn].mean(axis=1)
                speed = max(speed, float(np.linalg.norm(element_velocity, axis=1).max()))
            pressure_wave_dt = height*math.sqrt(material['bulk']/wave_modulus)/(5*speed*1e5)
            expected_dt = .5*pressure_wave_dt
            np.testing.assert_allclose(rows[1]['time'], expected_dt, atol=0, rtol=2e-14)
            storage = inverse_biot
            previous_p, previous_eps = p0, np.zeros(len(conn))
            mechanical_content = np.zeros(len(x))
            max_content_error = 0.
            for row in rows:
                frame = row['frame']
                p = model.read_field(frame, 'pore pressure')
                eps = model.read_field(frame, 'strain')[:, :dim].sum(axis=1) - eps0
                content = storage*(p-p0) + lumped_volumes(x, conn, volume*eps)/nodal_volume
                if initial < 0:
                    # The rate law contains alpha*chi*d(eps_v), not alpha*d(eps_v)
                    # or d(alpha*chi*eps_v). This zero-mobility fixture takes one
                    # hydraulic interval per saved mechanical step.
                    chi = SOIL.se(previous_p[conn]).mean(axis=1)
                    change = volume*chi*(eps-previous_eps)/(dim+1)
                    np.add.at(mechanical_content, conn, np.broadcast_to(change[:, None], conn.shape))
                    content = storage*(p-p0) + mechanical_content/nodal_volume
                    content += .3*(SOIL.sat(p)-SOIL.sat(p0))
                    previous_p, previous_eps = p, eps
                else:
                    assert np.min(p) > 0, 'Wet-law equivalence left the saturated range'
                max_content_error = max(max_content_error, float(np.max(np.abs(content))))
                for field in ('velocity', 'stress', 'strain', 'pore pressure'):
                    assert np.isfinite(model.read_field(frame, field)).all()
                if baseline is not None and initial > 0:
                    a = fields(baseline / f'fresh.save.{frame:06d}')
                    b = fields(folder / f'fresh.save.{frame:06d}')
                    # A pore saturation law adds four diagnostics even on a wet branch;
                    # every other field must equal the saturated baseline byte for byte.
                    diagnostics = {'pore saturation', 'effective pore saturation',
                                   'relative permeability', 'bulk density'}
                    assert a.keys() <= b.keys()
                    assert all(record_name(k) in diagnostics for k in b.keys()-a.keys())
                    assert all(a[k] == b[k] for k in a if not runtime_key(k))
                    for field in ('pore saturation', 'effective pore saturation', 'relative permeability'):
                        np.testing.assert_array_equal(model.read_field(frame, field), 1.0)
            assert max_content_error < 2e-13, (name, max_content_error)
            if law == 0:
                baseline = folder
            cfg['sim'].update(modelname='resumed', is_restarting='true',
                              restarting_from_modelname='fresh', restarting_from_frame='16')
            run_des(executable, folder, 'resumed', cfg, timeout=60)
            resumed = Dynearthsol(str(folder / 'resumed'))
            fresh_by_step = {r['steps']: r for r in rows}
            for row in scan_frames(str(folder / 'resumed')):
                original = fresh_by_step[row['steps']]
                assert row['time'] == original['time']
                for field in ('coordinate', 'velocity', 'stress', 'strain', 'pore pressure', 'temperature'):
                    np.testing.assert_array_equal(model.read_field(original['frame'], field),
                                                  resumed.read_field(row['frame'], field))
                if row['steps'] > 16:
                    a = fields(folder / f'fresh.save.{original["frame"]:06d}')
                    b = fields(folder / f'resumed.save.{row["frame"]:06d}')
                    for key in ('dt', 'pending pore pressure increment', 'physical hydraulic step',
                                'fluid balance', 'max_global_vel_mag'):
                        assert a[key] == b[key], (name, key)
            summary[name] = dict(dimension=dim, frames=len(rows), exact_physical_restart=True,
                                 saturated_payloads_exact=initial > 0,
                                 max_local_content_error=max_content_error)
            write_json(output / 'summary.json', dict(executable_sha256=executable_hash, cases=summary))
            print(name, 'PASS', flush=True)
    for method in ('explicit', 'gvs'):
        rheologies = ['viscous', 'maxwell', 'elasto-visco-plastic']
        if method == 'gvs':
            rheologies.append('elasto-visco-plastic-rsf')
        for rheology in rheologies:
            name = f'{method}-{rheology}'
            error = stress_coupling(executable, output/name, dim, method, rheology)
            summary[name] = dict(dimension=dim, max_stress_error_pa=error)
            print(name, 'PASS', flush=True)
    for rheology in ('maxwell', 'elasto-visco-plastic', 'elasto-visco-plastic-rsf'):
        for moving in (False, True):
            name = f'compression-{rheology}-' + ('moving' if moving else 'fixed')
            error = maxwell_compression(executable, output/name, dim, rheology, moving)
            summary[name] = dict(dimension=dim, max_stress_error_pa=error)
            print(name, 'PASS', flush=True)
    error = mixed_pressure_stress(executable, output/'mixed-pressure', dim)
    summary['mixed-pressure'] = dict(dimension=dim, max_stress_error_pa=error)
    print('mixed-pressure', 'PASS', flush=True)
    summary['dry-wave'] = dry_wave_limit(executable, output/'dry-wave', dim)
    summary['physical-wave'] = wave_limits(executable, output/'physical-wave', dim)
    print('physical-wave', 'PASS', flush=True)
    assert digest(executable) == executable_hash
    write_json(output / 'summary.json', dict(executable_sha256=executable_hash, cases=summary))


if __name__ == '__main__':
    main()
