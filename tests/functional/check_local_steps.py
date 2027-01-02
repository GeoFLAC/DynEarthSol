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
from unsaturated_reference import SaturationLaw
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


def moving_plastic_waves(exe, out):
    cfg = graded_mesh()
    cfg['control'].update(has_moving_mesh='true', has_local_time_stepping='true')
    cfg['mat']['rheology_type'] = 'elasto-plastic'
    _, x, _ = initial_mesh(exe, out, cfg)
    v = np.zeros_like(x)
    v[:,0] = -.01*x[:,0]
    edit_checkpoint(out/'seed.save.000000', replace={'velocity':v})
    cfg['sim'].update(max_steps='6', output_step_interval='1')
    local = run_model(exe, out, cfg, 'local')
    assert 'Local wave substeps' in (out/'local.log').read_text()
    assert np.any(local.read_field(6, 'coordinate') != x)
    cfg['sim'].update(restarting_from_frame='3', restarting_from_modelname='local')
    resume = run_model(exe, out, cfg, 'resume')
    np.testing.assert_allclose(resume.time[-1], local.time[-1], rtol=1.e-12)
    for key in ('coordinate', 'velocity', 'stress'):
        ref = local.read_field(6, key)
        assert np.isfinite(ref).all()
        np.testing.assert_allclose(resume.read_field(6, key), ref, rtol=0.,
                                   atol=max(1.e-15, 1.e-11*np.max(np.abs(ref))), err_msg=key)
    print('moving plastic waves and restart OK')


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


def surface(exe, out):
    cfg = graded_mesh()
    cfg['control'].update(has_moving_mesh='true', surface_process_option='1',
                          surface_diffusivity='1.e5', has_local_time_stepping='true')
    _, x, cells = initial_mesh(exe, out, cfg)
    top = abs(x[:,-1]) < 1.e-9
    x[top,-1] += .001*np.sin(np.pi*x[top,0])
    edit_checkpoint(out/'seed.save.000000', replace={'coordinate':x})
    m = run_model(exe, out, cfg, 'local')
    # Local elevation updates alone cannot refresh mechanical loads.
    cfg['control']['has_local_time_stepping'] = 'false'
    reference = run_model(exe, out, cfg, 'global')
    np.testing.assert_equal(m.time[-1], reference.time[-1])
    np.testing.assert_array_equal(m.read_field(1,'coordinate'), reference.read_field(1,'coordinate'))
    y = m.read_field(1,'coordinate')
    assert np.max(abs(y[top]-x[top])) > 0
    np.testing.assert_array_equal(y[~top], x[~top])
    np.testing.assert_allclose(simplex_volumes(y,cells).sum(), simplex_volumes(x,cells).sum(), rtol=1.e-12)
    print('surface volume OK')


def coupled(exe, out):
    cfg = configuration()
    cfg['sim'].update(max_steps='6', output_step_interval='1')
    cfg['mesh'].update(resolution='.25', smallest_size='.25', largest_size='.25')
    cfg['control'].update(fixed_dt='.0015', has_PT='false', has_thermal_diffusion='true',
                          has_darcy_heat_advection='true', has_thermal_pressurization='true')
    cfg['debug'] = {'dt':'true'}
    cfg['ic'].update(mattype_option='1', layer_mattypes='[0,1]', mattype_layer_depths='[.25]',
                     num_mattype_layers='2', pore_pressure_value='50000',
                     temperature_anomaly_amplitude='12', temperature_anomaly_xwidth='.4',
                     temperature_anomaly_zwidth='.3')
    cfg['mat'].update(num_materials='2', hydraulic_perm='[1e-10,1e-12]', fluid_visc='.001', therm_cond='[4]')
    cfg['bc'].update(hbc_x0='2', hbc_val_x0='20000', hbc_x1='2', hbc_val_x1='80000')
    ref = run_model(exe, out, cfg, 'reference')
    cfg['control']['has_local_time_stepping'] = 'true'
    m = run_model(exe, out, cfg, 'local')
    assert re.search(r'Hydraulic local intervals at step 1: [1-9]', (out/'local.log').read_text())
    for i in range(1,7):
        assert abs(m.read_field(i,'fluid mass balance')[-1]) < 1.e-10
        assert abs(m.read_field(i,'sensible energy balance')[-1]) < 1.e-5
        for key, atol in [('temperature',1.e-7), ('pore pressure',10.)]:
            np.testing.assert_allclose(m.read_field(i,key), ref.read_field(i,key), atol=atol, rtol=0.)
    print('coupled balance OK')


def wet_wave_config(dim):
    cfg = configuration()
    cfg['control'].update(gravity='0', fixed_dt='0', has_PT='false', dt_fraction='.5', is_quasi_static='true',
                          characteristic_speed='5e-4', damping_option='0', has_moving_mesh='false',
                          has_local_time_stepping='true')
    cfg['mesh'].update(resolution='.09', meshing_option='2', meshing_elem_shape='0', largest_size=str(4**dim),
                       refined_zonex='[.4,.6]', refined_zoney='[.4,.6]', refined_zonez='[.4,.6]')
    cfg['debug'] = {'dt': 'true'}
    cfg['sim'].update(has_marker_output='true', output_step_interval='1', max_steps='2')
    for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc']['vbc_'+face] = '0'
    cfg['mat'].pop('bulk_modulus_s')
    cfg['mat'].update(biot_coeff='[1]', fluid_bulk_modulus='1.e7')
    cfg['ic'].update(pore_pressure_value='0')
    return cfg


def moving_wet_waves(exe, out, dim):
    """The grid must drift with the half-step velocity, even across a flow update."""
    cfg = wet_wave_config(dim)
    cfg['sim']['max_steps'] = '0'
    cfg['control'].update(has_moving_mesh='true', is_using_mixed_stress='true',
                          hydraulic_dt_multiplier='1')
    _, x, cells = initial_mesh(exe, out, cfg)
    velocity = np.zeros_like(x)
    velocity[cells[simplex_heights(x,cells).argmin(),0], 0] = 1.e-5
    edit_checkpoint(out/'seed.save.000000', replace={'velocity':velocity})
    cfg['sim'].update(max_steps='4')
    m = run_model(exe, out, cfg, 'pulse')
    assert (out/'pulse.log').read_text().count('Local wave substeps') == 4
    force = np.zeros_like(x)
    for frame in range(1,5):
        dt = m.time[frame]-m.time[frame-1]
        mass = lumped_volumes(x,cells,simplex_volumes(x,cells))*2.e7/(5.e-4*1.e5)**2
        midpoint = velocity + .5*dt*force/mass[:,None]
        position = m.read_field(frame,'coordinate')
        np.testing.assert_allclose(position,x+dt*midpoint,rtol=0.,atol=1.e-14)
        force = m.read_field(frame,'force')
        velocity = m.read_field(frame,'velocity')
        np.testing.assert_allclose(velocity,midpoint+.5*dt*force/mass[:,None],rtol=1.e-11,atol=1.e-16)
        assert abs(m.read_field(frame,'fluid mass balance')[-1]) < 1.e-10
        x = position
    print('moving wet half steps OK')


def undrained_wave(exe, out, dim, retention=None, linear=False, mixed=False):
    """Expand the two-half-step operator for a sealed frame with or without suction."""
    cfg = wet_wave_config(dim)
    if linear:
        cfg['control'].update(fluid_mass_option='0', hydraulic_dt_multiplier='1',
                              porosity_evolution_option='0')
    cfg['control']['is_using_mixed_stress'] = str(mixed)
    if retention:
        cfg['mat'].update(pore_saturation_option='[1]', pore_saturation_n=str([retention.n]),
                          pore_saturation_alpha=str([retention.alpha]),
                          pore_saturation_residual=str([retention.sr]))
        cfg['ic'].update(pore_pressure_value='-7500')
    seed = run_model(exe, out, cfg, 'seed')
    assert 'Local wave substeps at step 2: 2' in (out/'seed.log').read_text()
    x, cells = (seed.read_field(1, k) for k in ('coordinate','connectivity'))
    assert not np.any(seed.read_field(1, 'force'))
    volume = simplex_volumes(x, cells)
    grad = simplex_gradients(x, cells)
    heights = simplex_heights(x, cells, volume)
    fine = np.unique(cells[heights < 2*heights.min()])
    v = np.zeros_like(x)
    v[cells[heights.argmin(),0], 0] = 1.e-3
    edit_checkpoint(out/'seed.save.000001', replace={'velocity':v})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='1')
    local = run_model(exe, out, cfg, 'local')
    h = local.time[-1]-local.time[0]
    cfg['control'].update(fixed_dt=repr(float(h)), has_local_time_stepping='false', hydraulic_dt_multiplier='1')
    full = run_model(exe, out, cfg, 'global')
    np.testing.assert_allclose(local.time[-1],full.time[-1],rtol=1.e-12)
    impulse = full.read_field(2,'velocity')-v
    displacement = np.zeros_like(v)
    displacement[fine] = h*impulse[fine]/16
    gradient = np.einsum('eij,eik->ejk', displacement[cells], grad)
    trace = gradient.trace(axis1=1,axis2=2)
    weights = lumped_volumes(x,cells,volume)
    dilation = (lumped_volumes(x,cells,volume*trace)/weights)[cells].mean(1)
    p = local.read_field(2,'pore pressure')
    slope = (1-retention.sr)*retention.dse(p) if retention else 0.
    if linear:
        # The source uses mean Se, while the stress load is Se(p)*p.
        chi = retention.se(p) if retention else np.ones_like(p)
        derivative = retention.dse(p) if retention else 0.
        storage = weights*.25*(slope+1/1.e7)
        drop = lumped_volumes(x,cells,volume*dilation*chi[cells].mean(1))/storage
        load = (chi+p*derivative)*drop
    else:
        # For alpha = 1, density cancels locally in d(rho S phi V) = 0.
        strain = local.read_field(2,'strain')
        current = volume*np.exp(strain[:,:dim].sum(axis=1))
        saturation = retention.sat(p) if retention else 1.
        if retention:
            assert np.all((saturation > retention.sr) & (saturation < 1.))
        pore_volume = lumped_volumes(x,cells,current*local.read_field(2,'porosity'))
        storage = pore_volume*(slope+saturation/1.e7)
        load = saturation**2*lumped_volumes(x,cells,current*dilation)/storage
    dev = gradient + gradient.swapaxes(1,2) - np.eye(dim)*(2*trace[:,None,None]/dim)
    # In plane strain the mixed mean includes the out-of-plane stress.
    # Project the 3D mean before restoring the in-plane deviator.
    pressure = 2.e7*dilation + load[cells].mean(1)
    if mixed:
        pressure = (lumped_volumes(x,cells,volume*pressure)/weights)[cells].mean(1)
    pressure += 2.e7*(1/dim-1/3)*dilation
    stress = 1.e7*dev + np.eye(dim)*pressure[:,None,None]
    force = np.zeros_like(v)
    np.add.at(force,cells,-np.einsum('eij,ekj,e->eki',stress,grad,volume))
    mass = weights*2.e7/(5.e-4*1.e5)**2
    kick = 1. if linear else .5
    correction = kick*h*force/mass[:,None]
    observed = local.read_field(2,'velocity')-v-kick*impulse
    error = np.linalg.norm(observed-correction)/np.linalg.norm(correction)
    print('wave tangent', dim, 'linear' if linear else 'finite density',
          'mixed' if mixed else 'direct', 'partial' if retention else 'saturated', error)
    assert error < 1.e-8, error


def layered_aquifers(dim):
    """Resolve short elastic waves below two aquifers with different diffusivities."""
    cfg = configuration()
    cfg['sim'].update(has_marker_output='true', max_steps='40', output_step_interval='1')
    # largest_size is a volume ratio. Keep the same length ratio in 2D and 3D.
    cfg['mesh'].update(resolution='.025', meshing_option='2', meshing_elem_shape='0',
                       smallest_size='1', largest_size=str(8**dim),
                       refined_zonex='[.45, .55]', refined_zoney='[.45, .55]', refined_zonez='[.72, .82]')
    cfg['control'].update(fixed_dt='0', has_PT='false', dt_fraction='.35', is_quasi_static='true', characteristic_speed='5e-4',
                          damping_option='0', has_thermal_diffusion='true', has_darcy_heat_advection='true',
                          has_thermal_pressurization='true', has_local_time_stepping='true',
                          hydraulic_dt_multiplier='0')
    cfg['debug'] = {'dt': 'true'}
    cfg['ic'].update(mattype_option='1', num_mattype_layers='3', layer_mattypes='[0, 1, 2]',
                     mattype_layer_depths='[.17, .38]', porosity_by_mattype='[.25, .25, 0]',
                     pore_pressure_value='50000', temperature_anomaly_amplitude='12',
                     temperature_anomaly_xwidth='.4', temperature_anomaly_zwidth='.3')
    cfg['mat'].pop('bulk_modulus_s')
    cfg['mat'].update(num_materials='3', hydraulic_perm='[1e-9, 1e-13, 0]', biot_coeff='[.98, .98, 0]',
                      fluid_visc='.001', therm_cond='[4]')
    cfg['bc'].update(hbc_x0='2', hbc_val_x0='49000', hbc_x1='2', hbc_val_x1='51000')
    return cfg


def coupled_waves(exe, out, dim):
    cfg = layered_aquifers(dim)
    model = run_model(exe, out, cfg, 'joint')
    log = (out/'joint.log').read_text()
    assert model.ndims == dim
    waves = {int(step) for step in re.findall(r'Local wave substeps at step (\d+): 2', log)}
    water = {int(step): int(n) for step, n in re.findall(r'Hydraulic local intervals at step (\d+): (\d+)', log)}
    joint = sorted(waves.intersection(water))
    assert 1 not in waves and joint
    first = joint[0]
    mass = max(abs(model.read_field(i, 'fluid mass balance')[-1]) for i in model.frames[1:])
    heat = max(abs(model.read_field(i, 'sensible energy balance')[-1]) for i in model.frames[1:])
    print('joint balance', dim, first, water[first], mass, heat)
    assert mass < 1.e-10 and heat < 1.e-5

    # Restart once after the initial pressure transient and once with
    # a local interval already selected for the next step.
    keys = ('velocity', 'pore pressure', 'temperature')
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='joint')
    for start in sorted({1, first-1}):
        cfg['sim'].update(restarting_from_frame=str(start), max_steps=str(start+1))
        resume = run_model(exe, out, cfg, f'resume{start}')
        np.testing.assert_allclose(resume.time[-1], model.time[start+1], rtol=1.e-12)
        for key in keys:
            ref = model.read_field(start+1, key)
            v = resume.read_field(resume.frames[-1], key)
            np.testing.assert_allclose(v, ref, atol=1.e-12*np.max(abs(ref)), rtol=0.)

    compare_sync_interval(exe, out, cfg, first, model, keys)

    # Fine cells now touch the aquifer. A balanced column must stay at rest.
    overlap = layered_aquifers(dim)
    overlap['ic'].update(layer_mattypes='[2, 1, 0]', temperature_anomaly_amplitude='0',
                         pore_pressure_value='0')
    overlap['mat']['hydraulic_perm'] = '[1e-13, 1e-13, 0]'
    overlap['bc'].update(hbc_val_x0='0', hbc_val_x1='0')
    overlap['sim'].update(max_steps='3')
    wet = run_model(exe, out, overlap, 'overlap')
    assert 'Local wave substeps' in (out/'overlap.log').read_text()
    for key in ('velocity', 'pore pressure'):
        assert not np.any(wet.read_field(wet.frames[-1], key))


def compare_sync_interval(exe, out, cfg, first, model, keys):
    """Compare local and uniform updates from the same pre-step checkpoint."""
    dim = model.ndims
    start = first-1
    cfg['sim'].update(restarting_from_frame=str(start), max_steps=str(start+2))
    cfg['control']['dt_fraction'] = str(float(cfg['control']['dt_fraction'])/2)
    refined = run_model(exe, out, cfg, 'refined')
    log = (out/'refined.log').read_text()
    assert log.count('Local wave substeps') == 2 and 'Hydraulic local intervals' in log

    # The second half step adapts to the new stiffness. Match each end time.
    cfg['control'].update(has_local_time_stepping='false', hydraulic_dt_multiplier='1')

    def uniform(steps, end, name):
        cfg['control']['fixed_dt'] = repr(float((end-model.time[start])/steps))
        cfg['sim'].update(max_steps=str(start+steps), output_step_interval=str(steps))
        m = run_model(exe, out, cfg, name)
        np.testing.assert_allclose(m.time[-1], end, rtol=1.e-12)
        return m

    solutions = [uniform(n, model.time[first], f'uniform{n}') for n in (1, 4, 8, 16)]
    reference = uniform(16, refined.time[-1], 'refined_reference')
    for key in keys:
        single, four, eight, sixteen = (m.read_field(m.frames[-1], key) for m in solutions)
        initial = model.read_field(start, key)
        changes = np.linalg.norm(sixteen-initial)
        local = model.read_field(first, key)
        assert changes > 0.
        error = [np.linalg.norm(v-sixteen)/changes for v in (local, single, four, eight)]
        local_error, single_error, four_error, eight_error = error
        extra = np.linalg.norm(local-single)/changes
        print('joint errors', dim, key, changes, extra, *error)
        assert eight_error < four_error < single_error, (key, error)
        assert local_error < single_error, (key, error)
        # Apply the coarse 1% check when the last two reference levels
        # agree to 1%. Always check that target on the refined interval.
        tolerance = .01
        if eight_error < tolerance:
            assert local_error < tolerance, (key, error)
        if key == 'pore pressure':
            assert local_error < four_error, (key, error)
        target = reference.read_field(reference.frames[-1], key)
        change = np.linalg.norm(target-initial)
        assert change > 0.
        refined_error = np.linalg.norm(refined.read_field(refined.frames[-1], key)-target)/change
        print('refined joint error', dim, key, refined_error)
        assert refined_error < tolerance, (key, refined_error)


def wave_controls(exe, out):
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
    assert 'Local wave substeps' in (out/'phase.log').read_text()
    cfg['control']['has_local_time_stepping'] = 'false'
    ref = run_model(exe, out, cfg, 'reference')
    assert ref.time[-1] < m.time[-1] <= 4*ref.time[-1]
    assert np.isfinite(m.read_field(1, 'stress')).all()
    print('explicit wave controls and phase change OK')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, required=True, choices=(2,3))
    args = parser.parse_args()
    pulse(args.exe, args.out/'wave', False)
    pulse(args.exe, args.out/'heat', True)
    wave_polynomial(args.exe, args.out/'polynomial')
    aging(args.exe, args.out/'aging')
    aging(args.exe, args.out/'yield', True)
    coupled(args.exe, args.out/'coupled')
    undrained_wave(args.exe, args.out/'undrained', args.ndims)
    retention = SaturationLaw('van_genuchten', 2e-4, 1.6, .1)
    undrained_wave(args.exe, args.out/'partial', args.ndims, retention)
    undrained_wave(args.exe, args.out/'linear', args.ndims, retention, linear=True)
    undrained_wave(args.exe, args.out/'mixed', args.ndims, retention, mixed=True)
    moving_wet_waves(args.exe, args.out/'drift', args.ndims)
    coupled_waves(args.exe, args.out/'joint', args.ndims)
    surface(args.exe, args.out/'surface')
    wave_controls(args.exe, args.out/'controls')
    moving_plastic_waves(args.exe, args.out/'moving')
    remesh_restart(args.exe, args.out/'remesh')
