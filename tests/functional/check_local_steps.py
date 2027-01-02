#!/usr/bin/env python3
"""Explicit local steps on graded simplices. Run with EXECUTABLE OUTPUT."""
import argparse
import math
from pathlib import Path
import re
import sys

import numpy as np

from check_stress_remap import seed_config
from des_test_utils import (edit_checkpoint, fields, lumped_volumes, physical_differences,
                            simplex_gradients, simplex_heights, simplex_volumes)

sys.path.insert(0, str(Path(__file__).resolve().parent/'hydromechanics'))
from check_mass import configuration
from des_case import expect_exit, run_model


def graded_mesh():
    cfg = seed_config('all-free', .025)
    cfg['control'].update(fixed_dt='0', dt_fraction='.6', characteristic_speed='1.e-10')
    cfg['mesh'].update(quality_check_step_interval='10000', min_quality='.1', meshing_option='2',
                       smallest_size='1', largest_size='60', refined_zonex='[.45,.55]',
                       refined_zonez='[.45,.55]', refined_zoney='[.45,.55]')
    cfg['sim'].update(max_steps='0', output_step_interval='1', has_marker_output='true')
    cfg['mat'].update(shear_modulus='[2e6]', bulk_modulus='[1.e7]')
    cfg['debug'] = {'dt':'true'}
    return cfg


def initial_mesh(exe, out, cfg):
    seed = run_model(exe, out, cfg, 'seed')
    assert seed.ndims == args.ndims
    cfg['sim'].update(is_restarting='true', restarting_from_frame='0',
                      restarting_from_modelname='seed', max_steps='1')
    return seed, seed.read_field(0,'coordinate'), seed.read_field(0,'connectivity')


def pulse(exe, out, thermal):
    cfg = graded_mesh()
    if thermal:
        cfg['control'].update(has_thermal_diffusion='true')
        cfg['bc'].update(tbc_z0='0', tbc_z1='0')
        cfg['mat'].update(therm_cond='[26000000]', heat_capacity='[1000]', max_thermal_diffusivity='10')
        cfg['ic'].update(temperature_option='4', temperature_background='273',
                         temperature_anomaly_amplitude='12', temperature_anomaly_xwidth='.12',
                         temperature_anomaly_zwidth='.08')
    _, x, cells = initial_mesh(exe, out, cfg)
    weights = lumped_volumes(x, cells, simplex_volumes(x, cells))
    if not thermal:
        v = np.zeros_like(x)
        v[:,0] = 1.e-5*np.exp(-((x[:,0]-.3)**2+(x[:,-1]+.53)**2)/.02)
        v -= weights@v/weights.sum()
        edit_checkpoint(out/'seed.save.000000', replace={'velocity':v})

    field = 'temperature' if thermal else 'velocity'
    steps, fraction = (32,.12) if thermal else (64,.6)
    final = {}
    cases = [('reference',4,False)]
    if not thermal:
        cases += [('standard',2,False), ('double_dt',1,False)]
    cases += [('local',1,True), ('refined',2,True)]
    for name, ratio, local in cases:
        cfg['sim'].update(max_steps=str(steps*ratio), output_step_interval=str(steps*ratio//2))
        # Isolate the wave correction at the same outer step. Only this
        # diagnostic bypasses the automatic step limit on the graded mesh.
        fixed = name == 'double_dt'
        dt_fraction = fraction if fixed else fraction*(1 if local else 2)/ratio
        cfg['control'].update(dt_fraction=str(dt_fraction), has_local_time_stepping=str(local),
                              fixed_dt=str(target/steps) if fixed else '0')
        m = run_model(exe, out, cfg, name)
        log = (out/f'{name}.log').read_text()
        assert ('heat=1' if thermal else 'wave=1') in log or not local
        if name == 'reference':
            target = m.time[-1]
        np.testing.assert_allclose(m.time[-1], target, rtol=1.e-12)
        outer_dt = target/(steps*ratio)
        for frame in m.frames:
            np.testing.assert_allclose(m.meta(frame)['dt'], outer_dt, rtol=1.e-12)
        y = final[name] = m.read_field(m.frames[-1], field)
        start = m.read_field(0, field)
        scale = weights@np.abs(start).reshape(len(x),-1).sum(axis=1)
        assert np.max(abs(weights@(y-start))) < 1.e-11*scale
        if not thermal:
            moment = x.T@(weights[:,None]*(y-start))
            assert np.max(abs(moment-moment.T)) < 1.e-11*scale

    def norm(y):
        return np.sqrt(weights@(y.reshape(len(x),-1)**2).sum(axis=1))

    ref = final['reference']
    size = norm(ref-273 if thermal else ref)
    coarse, fine = (norm(final[name]-ref)/size for name in ('local','refined'))
    assert fine < .6*coarse and coarse < (.003 if thermal else .04), (field,coarse,fine)
    print(field, 'relative error', coarse, fine)
    if not thermal:
        for name in ('standard','double_dt'):
            error = norm(final[name]-ref)/size
            assert np.isfinite(error), (name,error)
            print(field, name, 'relative error', error)

    cfg['sim'].update(restarting_from_frame='1', restarting_from_modelname='refined')
    restart = run_model(exe, out, cfg, 'resume')
    np.testing.assert_array_equal(restart.read_field(restart.frames[-1],field), final['refined'])

    # The same checkpoint must also be safe with local steps disabled.
    cfg['control']['has_local_time_stepping'] = 'false'
    cfg['sim'].update(max_steps=str(steps+1), output_step_interval='1')
    single = run_model(exe, out, cfg, 'single')
    np.testing.assert_allclose(single.time[-1]-single.time[0], .5*outer_dt, rtol=1.e-12)


def wave_polynomial(exe, out):
    """Check the free elastic update against the expanded matrix polynomial."""
    cfg = graded_mesh()
    _, x, cells = initial_mesh(exe, out, cfg)
    # Move one interior vertex toward its nearest opposite face. Taking a
    # fraction of that distance keeps its entire star positively oriented.
    dim = x.shape[1]
    n = np.argmin(np.linalg.norm(x-x.mean(axis=0), axis=1))
    rows, corners = np.where(cells == n)
    normals = simplex_gradients(x, cells[rows])[np.arange(len(rows)), corners]
    normal = normals[np.argmax(np.linalg.norm(normals, axis=1))]
    x[n] -= .94*normal/(normal@normal)
    v = np.zeros_like(x)
    v[n,0] = 1.e-5
    volume = simplex_volumes(x, cells)
    grad = simplex_gradients(x, cells)
    weights = lumped_volumes(x, cells, volume)
    heights = simplex_heights(x, cells, volume)
    edit_checkpoint(out/'seed.save.000000', replace={'coordinate':x, 'coord0':x,
                                                     'volume_old':volume, 'velocity':v})
    rho, bulk, mu = (float(cfg['mat'][k].strip('[]')) for k in ('rho0','bulk_modulus','shear_modulus'))

    def project(value):
        nodal = lumped_volumes(x, cells, value*volume)/weights
        return nodal[cells].mean(axis=1)

    def acceleration(u):
        gradient = np.einsum('eij,eik->ejk', u[cells], grad)
        trace = gradient.trace(axis1=1, axis2=2)
        dev = gradient+gradient.swapaxes(1,2)-np.eye(dim)*(2*trace[:,None,None]/dim)
        pressure = (bulk+2*mu*(1/dim-1/3))*project(project(trace))
        stress = mu*dev+np.eye(dim)*pressure[:,None,None]
        force = np.zeros_like(x)
        np.add.at(force, cells, -np.einsum('eij,ekj,e->eki',stress,grad,volume))
        return force/(rho*weights[:,None])

    # In this uniform dynamic model the P wave sets the shorter crossing time.
    p_wave_speed = np.sqrt((bulk + 4*mu/3)/rho)
    wave_limit = .5*heights.min()/p_wave_speed
    for p in (2,3,4):
        name = f'wave{p}'
        cfg['control'].update(has_local_time_stepping='true', local_wave_max_substeps=str(p))
        m = run_model(exe, out, cfg, name)
        assert f'wave_steps={p}' in (out/f'{name}.log').read_text()
        dt = m.time[-1]
        np.testing.assert_allclose(dt,p*.6*wave_limit,rtol=1.e-11)
        fine = np.unique(cells[heights < p*heights.min()])
        t = np.polynomial.Chebyshev.basis(p)
        delta = 1 + (0 if p == 2 else .01/p**2)
        omega = 2*t.deriv()(delta)/t(delta)
        power = acceleration(dt*v)
        expected = v.copy()
        for j in range(1,p+1):
            expected += dt*power*2*t.deriv(j)(delta)/(math.factorial(j)*omega**j*t(delta))
            if j < p:
                u = np.zeros_like(v)
                u[fine] = dt**2*power[fine]
                power = acceleration(u)
        actual = m.read_field(m.frames[-1],'velocity')
        error = np.linalg.norm(actual-expected)/np.linalg.norm(actual-v)
        assert error < 1.e-10, (p,error)
        print('wave polynomial', p, 'relative update error', error)

    # Relaxation fits two wave steps but not three. Raising the ceiling
    # cannot move an unsplit constitutive process past its own limit.
    viscosity = str(2*mu*2.5*wave_limit)
    cfg['mat'].update(rheology_type='maxwell', min_viscosity=viscosity, max_viscosity=viscosity)
    result = run_model(exe, out, cfg, 'relaxation')
    assert 'wave_steps=2' in (out/'relaxation.log').read_text()
    np.testing.assert_allclose(result.time[-1],2*.6*wave_limit,rtol=1.e-11)


def moving_mesh_fallback(exe, out):
    # A plastic mesh needs full wave updates. Changing element heights must
    # not change the cadence of the ordinary timestep calculation.
    cfg = graded_mesh()
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mat']['rheology_type'] = 'elasto-plastic'
    _, x, _ = initial_mesh(exe, out, cfg)
    v = np.zeros_like(x)
    v[:,0] = -.01*x[:,0]
    edit_checkpoint(out/'seed.save.000000', replace={'velocity':v})
    cfg['sim'].update(max_steps='6', output_step_interval='6')
    ref = run_model(exe, out, cfg, 'reference')
    cfg['control']['has_local_time_stepping'] = 'true'
    m = run_model(exe, out, cfg, 'local')
    assert 'Local steps' not in (out/'local.log').read_text()
    assert m.time[-1] == ref.time[-1]
    for key in ('coordinate', 'velocity', 'stress'):
        np.testing.assert_array_equal(m.read_field(1, key), ref.read_field(1, key))
    print('moving mesh fallback OK')


def remesh_restart(exe, out):
    cfg = graded_mesh()
    cfg['control'].update(has_moving_mesh='true', has_local_time_stepping='true')
    _, x, _ = initial_mesh(exe, out, cfg)
    v = np.zeros_like(x)
    v[:,0] = .01*np.sin(np.pi*x[:,0])*np.cos(np.pi*x[:,-1])
    edit_checkpoint(out/'seed.save.000000', replace={'velocity':v})
    cfg['mesh'].update(quality_check_step_interval='3', min_quality='.85')
    cfg['sim'].update(max_steps='5', output_step_interval='1')
    m = run_model(exe, out, cfg, 'fresh')
    assert 'wave=1' in (out/'fresh.log').read_text()
    for frame, following in zip(m.frames, m.frames[1:]):
        here, after = m.meta(frame), m.meta(following)
        if after['steps'] > here['steps']:
            np.testing.assert_allclose(here['dt'], after['time']-here['time'], rtol=1.e-12)

    # A regular frame and both sides of the same remesh must resume identically.
    checkpoints = [i for i in m.frames if m.meta(i)['steps'] == 3]
    assert len(checkpoints) == 3
    final = fields(out/f'fresh.save.{m.frames[-1]:06d}')
    for frame in checkpoints:
        cfg['sim'].update(restarting_from_frame=str(frame), restarting_from_modelname='fresh')
        name = f'resume{frame}'
        restart = run_model(exe, out, cfg, name)
        resumed = fields(out/f'{name}.save.{restart.frames[-1]:06d}')
        different = physical_differences(final, resumed)
        assert not different, (frame, different)
    print('local steps across remeshing OK')


def aging(exe, out, yielding=False):
    cfg = graded_mesh()
    cfg['mat'].update(rheology_type='elasto-plastic-rsf', direct_a='[.02]', evolution_b='[.03]',
                      characteristic_distance='[1e-8]', characteristic_velocity='[1e-5]',
                      state_var_model='1', pls0='[0]', pls1='[.1]', cohesion0='[1e6]',
                      cohesion1='[1e6]', friction_angle0='[30]', friction_angle1='[30]',
                      dilation_angle0='[0]', dilation_angle1='[0]')
    cfg['control'].update(rsf_slip_rate_projection_option='1', rsf_dtheta_max='.2',
                          has_local_time_stepping='true')
    if yielding:
        cfg['control']['has_shear_heating'] = 'true'
        cfg['mat'].update(rheology_type='elasto-visco-plastic-rsf', cohesion0='[.001]',
                          cohesion1='[.001]', min_viscosity='1.e7', max_viscosity='1.e7', max_tension='1.e2')
    seed, x, cells = initial_mesh(exe, out, cfg)
    v = np.zeros_like(x)
    v[:,0] = .01*x[:,-1]
    theta = seed.read_field(0,'friction state variable')
    theta[:] = 1.e-3
    theta[::20] = 1.e-6
    edit_checkpoint(out/'seed.save.000000', replace={'velocity':v,'friction state variable':theta})
    m = run_model(exe, out, cfg, 'local')
    dt = m.time[-1]
    np.testing.assert_allclose(dt, 2*.6*.2*theta.min(), rtol=1.e-12)
    # Simple shear gives V = height * |dv_x/dz|. Fast cells age twice.
    rate = .01*simplex_heights(x,cells)/1.e-8
    expected = theta + dt*(1-rate*theta)
    half = theta + .5*dt*(1-rate*theta)
    expected[::20] = (half + .5*dt*(1-rate*half))[::20]
    np.testing.assert_allclose(m.read_field(1,'friction state variable'), expected, rtol=1.e-12)
    if yielding:
        plastic = m.read_field(1,'plastic strain')
        power = m.read_field(1,'shear heating')
        assert np.min(plastic) > 0 and np.min(power) > 0
        np.testing.assert_allclose(dt*m.read_field(1,'plastic strain-rate'), plastic, rtol=1.e-12)
        np.testing.assert_allclose(m.read_field(1,'pending shear heat'),
                                   simplex_volumes(x,cells)*dt*power, rtol=1.e-12)
    print('aging and plastic work OK' if yielding else 'aging law OK')


def fallback(exe, out):
    cfg = graded_mesh()
    cfg['sim'].update(max_steps='10', output_step_interval='10')
    cfg['control'].update(has_local_time_stepping='true', has_PT='true')
    expect_exit(exe, out, 'pt', cfg, 11, message='requires explicit mechanics')
    # Under PT mechanics Darcy flow keeps local time stepping, and the mechanics takes common steps.
    wet = configuration()
    wet['sim'].update(max_steps='2', output_step_interval='2')
    wet['debug'] = {'dt': 'true'}
    run_model(exe, out, wet, 'pt-wet')
    assert 'Local wave substeps' not in (out/'pt-wet.log').read_text()
    cfg['control']['has_PT'] = 'false'
    for cap in (1,5):
        cfg['control']['local_wave_max_substeps'] = str(cap)
        expect_exit(exe, out, f'cap{cap}', cfg, 11, message='must be between 2 and 4')
    cfg['control']['local_wave_max_substeps'] = '4'
    cfg['mat'].update(num_materials='2', phase_change_option='101')
    m = run_model(exe, out, cfg, 'phase')
    assert 'Local steps' not in (out/'phase.log').read_text()
    cfg['control']['has_local_time_stepping'] = 'false'
    ref = run_model(exe, out, cfg, 'reference')
    assert m.time[-1] == ref.time[-1]
    print('PT and phase-change guards OK')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, required=True, choices=(2,3))
    args = parser.parse_args()
    pulse(args.exe, args.out/'wave', False)
    wave_polynomial(args.exe, args.out/'polynomial')
    aging(args.exe, args.out/'aging')
    aging(args.exe, args.out/'yield', True)
    fallback(args.exe, args.out/'fallback')
    moving_mesh_fallback(args.exe, args.out/'moving')
    remesh_restart(args.exe, args.out/'remesh')
