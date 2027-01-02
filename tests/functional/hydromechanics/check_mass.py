#!/usr/bin/env python3
"""Finite-density water, sensible heat and remap qualification.

The physical inventory M and numerical fixed-stress buffer R are distinct:
the split closes M+R, while sensible heat is (Cs+cf*M)*T. References use a
constant-compressibility EOS and Eulerian Biot porosity, with explicit
reservoir mass/enthalpy reactions and geometric loss/import at remeshing.

    check_mass.py EXECUTABLE OUTPUT [--cases CASE ...]
"""
import argparse
from ast import literal_eval
from collections import namedtuple
import copy
from functools import partial
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, root

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT),str(ROOT/'benchmarks/poromechanics'),str(ROOT/'tests/functional')]
import check_plastic_content as cell_tests
import check_fluid_remap as remap_tests
from mass_reference import Cell, Transport, saturated_volumes, spherical_factors, spherical_mixture
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames
from unsaturated_reference import SaturationLaw, retention_pressure
from des_case import expect_exit, material_one_fraction, reset_boundaries, run_des, run_model, write_json, write_poly
from des_test_utils import (checkpoint_arrays, compare_continuation, edit_checkpoint, facet_areas, lumped_volumes,
                            probe_interpolation, simplex_gradients, simplex_heights, simplex_volumes)


def write_summary(output, result):
    write_json(output/'summary.json', result)
    return result


def configuration():
    cfg = cell_tests.configuration('pt',0,elastic=True)
    cfg['sim'].update(max_time_in_yr='1e9',has_marker_output='false')
    cfg['mesh'].update(xlength='1',ylength='1',zlength='1',resolution='1',smallest_size='1',largest_size='1')
    cfg['control'].update(fluid_mass_option='1',has_thermal_diffusion='false',has_local_time_stepping='true',
                          has_darcy_heat_advection='false',is_using_mixed_stress='false',inertial_scaling='1e5')
    cfg['bc'].update(vbc_val_z1='0',surface_temperature='273',mantle_temperature='273')
    reset_boundaries(cfg['bc'], tbc='0')
    cfg['ic'].update(temperature_option='4',temperature_background='273',temperature_anomaly_amplitude='0',
                     weakzone_option='0',has_body_force_adjustment='false')
    cfg['ic']['porosity_by_mattype'] = '[0.25]'
    cfg['control']['porosity_evolution_option'] = '1'
    cfg['mat'].update(biot_coeff='[.98]',rho0='[2650]',
                      bulk_modulus='[2e7]',shear_modulus='[1e7]',bulk_modulus_s='[1e9]',fluid_bulk_modulus='1e8',
                      alpha='[0]',fluid_alpha='.0002',heat_capacity='[1000]',fluid_heat_capacity='4180',
                      therm_cond='[0]',hydraulic_perm='[0]')
    return cfg


def local_steps_check(exe, out, timeout=600):
    """Check both explicit integrators against independent P1 mass transport."""
    out.mkdir()
    results = {'automatic': layered_timestep(exe, out, timeout)}
    for name in ('fast-block', 'isolated', 'separated', 'connected', 'small-gradient', 'drift',
                 'hydrostatic-drift'):
        results[name] = fast_pressure_check(exe, out, timeout, name)
    results['coupled'] = coupled_timestep(exe, out/'coupled', timeout)
    for name, dt in [('local', '.0015'), ('stabilized', '.005')]:
        results[name] = layered_transport(exe, out, name, dt, timeout)
    # A constant pressure needs no transient damping.
    results['steady'] = layered_transport(exe, out, 'steady', '.004', timeout, jump=0)
    # Smaller pressure perturbation, same diffusion operator and mechanical step.
    results['smooth'] = layered_transport(exe, out, 'smooth', '.005', timeout, jump=1000)
    results['settled'] = layered_transport(exe, out, 'settled', '.004', timeout, jump=1000)
    results['stiff'] = layered_transport(exe, out, 'stiff', '.020', timeout, jump=1000)
    # Hydrostatic pressure across the column equals one fluid bulk modulus.
    results['gravity'] = layered_transport(exe, out, 'gravity', '.020', timeout, jump=1000, gravity=1000.)
    results['wave-flow'] = layered_transport(exe, out, 'wave-flow', '0', timeout, jump=1000)
    draining_history(exe, out/'draining', timeout)
    check_opening_tip(exe, out/'startup', timeout, stiff=True)
    # With less supply, the 2D corner stays vented and the 3D corner
    # fills during Euler startup without a rejected polynomial.
    check_opening_tip(exe, out/'slower-inlet', timeout, stiff=True, slower=True)
    return write_summary(out, results)


def fast_pressure_check(exe, out, timeout, name='fast-block'):
    """A small saturated diffusion block with two fixed pressure reservoirs."""
    cfg = configuration()
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    cfg['mesh'].update(resolution='.5', smallest_size='.5', largest_size='.5')
    cfg['control'].update(fixed_dt='.01', has_PT='false')
    cfg['debug'] = {'dt': 'true'}
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='50000')
    cfg['mat'].update(hydraulic_perm='[1e-8]', fluid_visc='.001')
    cfg['bc'].update(hbc_x0='2', hbc_val_x0='30000', hbc_x1='2', hbc_val_x1='60000')
    gravity = 0.
    if name == 'hydrostatic-drift':
        # Perturb a one-metre hydrostatic column by 100 Pa at its base.
        gravity = 1000.
        bulk = float(cfg['mat']['fluid_bulk_modulus'])
        density = float(cfg['mat']['fluid_rho0'])
        bottom = -bulk*math.log1p(-density*gravity/bulk)
        cfg['control'].update(gravity=str(gravity), fixed_dt='.2', characteristic_speed='1e-12')
        cfg['ic'].update(pore_pressure_option='0', hydrostatic_head='0')
        cfg['bc'].update(hbc_x0='0', hbc_x1='0', hbc_val_x0='0', hbc_val_x1='0',
                         hbc_z0='2', hbc_val_z0=str(bottom+100), hbc_z1='2', hbc_val_z1='0')
    if name == 'drift':
        # Density upwinding restricts the explicit residual even without
        # gravity. A long interval requires repeated local windows.
        cfg['control']['fixed_dt'] = '5'
    if name == 'small-gradient':
        # Keep the same fast diffusion with a nearly linear density response.
        cfg['bc'].update(hbc_val_x0='49990', hbc_val_x1='50020')
    if name == 'connected':
        # One connected free region larger than the dense stencil budget.
        cfg['mesh'].update(resolution='.125', smallest_size='.125', largest_size='.125')
        cfg['control']['fixed_dt'] = '.000625'
    if name == 'separated':
        # Two saturated aquifers with distinct decay times. The zero
        # conductance layer separates their free pressure unknowns.
        cfg['mesh'].update(resolution='.25', smallest_size='.25', largest_size='.25')
        cfg['ic'].update(mattype_option='1', num_mattype_layers='3',
                         layer_mattypes='[0,1,2]', mattype_layer_depths='[.25,.75]')
        cfg['mat'].update(num_materials='3', hydraulic_perm='[1e-8,0,3e-9]')
    if name == 'isolated':
        # A no-flow buffer gives every conducting node the same saturated
        # storage stencil, even with an initially intact bottom layer.
        cfg['mesh'].update(resolution='.25', smallest_size='.25', largest_size='.25')
        cfg['ic'].update(mattype_option='1', num_mattype_layers='3', layer_mattypes='[0,1,2]',
                         mattype_layer_depths='[.25,.75]', porosity_by_mattype='[.25,.25,0]')
        cfg['mat'].pop('bulk_modulus_s')
        cfg['mat'].update(num_materials='3', hydraulic_perm='[1e-8,0,0]', biot_coeff='[.98,.98,0]')
    model = run_model(exe, out, cfg, name, timeout=timeout)
    log = (out/f'{name}.log').read_text()
    report = re.search(r'Hydraulic exponential stages at step 1: (\d+)', log)
    assert report, log[-1600:]
    updates = int(report[1])
    if name == 'drift':
        # This interval exceeded the former seven windows of eight stages.
        assert updates > 7*8, updates
    if name == 'small-gradient':
        # Include a nonlinear flux refresh, without paying for seven RKL cycles.
        assert 1 < updates < 7, updates
    ref = Transport(model, model.read_field(0,'permeability')[:,None])
    if name == 'hydrostatic-drift':
        z = ref.x[:,-1]
        ref.fixed = np.isclose(z,-1) | np.isclose(z,0)
        # The common gravity load must not dictate many local windows.
        assert updates <= 7*8 and 'retry at step' not in log, updates
    if name == 'connected':
        assert 'Hydraulic matrix-free degree' in log, log[-1600:]
    if name in ('separated', 'connected'):
        blocks = re.search(r'Hydraulic exponential stages at step 1: \d+ \((\d+) rows\) in (\d+) blocks', log)
        active = np.unique(ref.conn[model.read_field(0,'permeability') > 0])
        expected = 2 if name == 'separated' else 1
        assert blocks and int(blocks[2]) == expected, log[-1600:]
        assert int(blocks[1]) == np.count_nonzero(~ref.fixed[active])
    if name == 'isolated':
        active = np.unique(ref.conn[model.read_field(0,'permeability') > 0])
        assert np.any(ref.phi0 == 0)
        np.testing.assert_array_equal(ref.phi0[np.isin(ref.conn,active).any(axis=1)], .25)
        ref.fixed |= ~np.isin(np.arange(ref.nn), active)
    assert np.count_nonzero(~ref.fixed) >= 2
    def rhs(t, p):
        _, slope, _, motion = ref.state(p, ref.t0, t/ref.duration)
        _, flux = ref.darcy_fluxes(p, ref.t0, gravity=gravity)
        rate = (ref.scatter(-flux.sum(axis=2))-motion)/slope
        rate[ref.fixed] = 0
        return rate
    pattern = None
    if name == 'connected':
        # Only vertices of a common element enter each reference row.
        from scipy.sparse import coo_matrix
        i,j = np.broadcast_arrays(ref.conn[:,:,None],ref.conn[:,None,:])
        pattern = coo_matrix((np.ones(i.size),(i.ravel(),j.ravel())),shape=(ref.nn,ref.nn)).tocsc()
    solution = solve_ivp(rhs, (0.,ref.duration), ref.p0, method='Radau', rtol=1e-10, atol=1e-6,
                         jac_sparsity=pattern)
    assert solution.success
    pressure = model.read_field(1,'pore pressure')
    error = float(np.max(abs(pressure-solution.y[:,-1])))
    if name == 'hydrostatic-drift':
        assert error < 1.e-4*100, error
    else:
        assert error < 1.e-4*np.ptp(ref.p0[active] if name == 'isolated' else ref.p0), error
    defect = float(abs(model.read_field(1,'fluid mass balance')[-1]))
    assert defect < 1e-10*model.read_field(0,'fluid mass').sum()
    if name == 'separated':
        # Both graphs persist while pressure changes their EOS tangents.
        # A restart has no cached labels or response matrices.
        cfg['sim'].update(max_steps='3', has_marker_output='true')
        warm = run_model(exe, out, cfg, 'blocks', timeout=timeout)
        cfg['sim'].update(is_restarting='true', restarting_from_modelname=warm.modelname,
                          restarting_from_frame='1')
        cold = run_model(exe, out, cfg, 'resumed', timeout=timeout)
        assert compare_continuation(out, warm.modelname, cold) > 0
    return dict(pressure_error_Pa=error, mass_defect=defect, exponential_updates=updates)


def layered_timestep(exe, out, timeout):
    """Place the most permeable layer away from the finest cells."""
    cfg = configuration()
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    cfg['mesh'].update(meshing_option='2', meshing_elem_shape='0', resolution='.1', smallest_size='.01',
                       largest_size='10', refined_zonez='[0,.35]')
    cfg['control'].update(fixed_dt='0', has_PT='false', dt_fraction='1',
                          characteristic_speed='1e-11', hydraulic_dt_multiplier='4')
    cfg['ic'].update(mattype_option='1', layer_mattypes='[0,1]', mattype_layer_depths='[.65]',
                     num_mattype_layers='2')
    cfg['mat'].update(num_materials='2', hydraulic_perm='[1e-12,1e-10]', fluid_visc='.001')
    model = run_model(exe, out, cfg, 'automatic', timeout=timeout)
    h = simplex_heights(model.read_field(0,'coordinate'), model.read_field(0,'connectivity'))
    k = model.read_field(0,'permeability')
    storage = .25/1e8 + (.98-.25)/1e9
    rate = k / (.001 * storage * h**2)
    expected = 4 * .5 / rate.max()
    separate = 4 * .5 * h.min()**2 * .001 * storage / k.max()
    assert expected > 1.01*separate, (expected, separate)
    actual = scan_frames(model.modelname)[1]['time']
    np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=0)

    # With the default multiplier, the same rock and mesh should reach
    # the undrained wave limit even when diffusion would stop much sooner.
    stiffness = 4*2e7 + .25*(model.ndims+1)**2*.98**2/storage
    speed = 1.e-6
    wave = h.min()*math.sqrt(2e7/stiffness)/(1e5*speed)
    assert wave > expected
    cfg['control']['characteristic_speed'] = repr(speed)
    cfg['control']['hydraulic_dt_multiplier'] = '0'
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='0')
    free = run_model(exe, out, cfg, 'wave', timeout=timeout)
    np.testing.assert_allclose(free.time[1], wave, rtol=1.e-11, atol=0)
    log = (out/'wave.log').read_text()
    substeps = int(re.search(r'Finite-density transport: (\d+) substeps', log)[1])
    assert substeps > 1
    return dict(step_s=actual, separate_extrema_s=separate, wave_s=wave, substeps=substeps)


def coupled_timestep(exe, out, timeout):
    """Resolve an imposed traction with two-way pressure feedback."""
    out.mkdir()
    cfg = configuration()
    cfg['mesh'].update(resolution='.5', smallest_size='.5', largest_size='.5')
    cfg['control'].update(has_PT='false', characteristic_speed='.001', damping_option='0',
                          fixed_dt='0', dt_fraction='1', hydraulic_dt_multiplier='0')
    cfg['bc'].update(vbc_z1='0', stress_bc_z1='3', stress_val_z1='-10000',
                     hbc_z1='2', hbc_val_z1='0')
    cfg['mat']['hydraulic_perm'] = '[1e-8]'
    cfg['sim'].update(max_steps='18', output_step_interval='1', has_marker_output='true')
    cfg['debug'] = {'dt': 'true'}
    model = run_model(exe, out, cfg, 'loaded', timeout=timeout)
    log = (out/'loaded.log').read_text()
    rows = re.findall(r'Coupled step \d+: h=(\S+) ceiling=(\S+) stress=(\S+) volume=(\S+) next=(\S+)', log)
    assert len(rows) == 18
    h, ceiling, stress, volume, selected = np.asarray(rows, float).T
    np.testing.assert_allclose(np.diff(model.time), h, rtol=1.e-12)
    np.testing.assert_array_equal(selected[:-1], h[1:])
    # Initially only the velocity changes. The ratio is the fraction
    # of the longitudinal modulus supplied by undrained pressure.
    feedback = .98**2/(.25/1.e8 + (.98-.25)/1.e9)
    np.testing.assert_allclose(volume[0], feedback/(2.e7 + 4.e7/3 + feedback), rtol=1.e-10)
    assert stress[0] == 0 and stress[1] > volume[1]
    ratio = np.maximum(stress, volume)
    factor = np.sqrt(.1*h/(ceiling*ratio))
    np.testing.assert_allclose(selected, ceiling*np.clip(factor, .25, 1.), rtol=1.e-12)
    assert selected[0] < ceiling[0] and np.any(selected[1:] == ceiling[1:])

    # A restart must preserve the controller's saved cutback.
    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                          restarting_from_frame='2', max_steps='4')
    resumed = run_model(exe, out, restart, 'resumed', timeout=timeout)
    assert compare_continuation(out, model.modelname, resumed) > 0

    # Resolve the same elapsed time with both fields free to evolve.
    # Two fixed refinements check the accuracy of the comparison itself.
    reports = {}
    for count in (72, 288):
        cfg['sim'].update(max_steps=str(count), output_step_interval=str(count))
        cfg['control'].update(fixed_dt=repr(float(model.time[-1]/count)), hydraulic_dt_multiplier='1')
        refined = run_model(exe, out, cfg, f'fixed-{count}', timeout=timeout)
        np.testing.assert_allclose(refined.time[-1], model.time[-1], rtol=1.e-12)
        reports[count] = refined
    errors = {}
    for field in ('pore pressure', 'stress', 'strain', 'velocity'):
        fine = reports[288].read_field(reports[288].frames[-1], field)
        scale = np.max(abs(fine))
        assert scale > 0
        coarse = reports[72].read_field(reports[72].frames[-1], field)
        errors[field] = float(np.max(abs(model.read_field(model.frames[-1], field)-fine))/scale)
        assert np.max(abs(coarse-fine)) < .03*scale and errors[field] < .1, errors
    return errors


def layered_transport(exe, out, name, dt, timeout, jump=30000, gravity=0.):
    cfg = configuration()
    steps = 2 if name in ('smooth','settled','stiff') else 1
    cfg['sim'].update(max_steps=str(steps), output_step_interval='1')
    cfg['mesh'].update(resolution='.25', smallest_size='.25', largest_size='.25')
    cfg['control'].update(fixed_dt=dt, has_PT='false',
                          hydraulic_dt_multiplier='0' if dt == '0' else '1')
    if dt == '0':
        cfg['control']['dt_fraction'] = '.6'
    cfg['debug'] = {'dt':'true'}
    cfg['ic'].update(mattype_option='1', layer_mattypes='[0,1]', mattype_layer_depths='[.25]',
                     num_mattype_layers='2', porosity_by_mattype='[.25]', pore_pressure_value='50000')
    cfg['mat'].update(num_materials='2', hydraulic_perm='[1e-10,1e-12]', fluid_visc='.001')
    cfg['bc'].update(hbc_x0='2', hbc_val_x0=str(50000-jump), hbc_x1='2', hbc_val_x1=str(50000+jump))
    if gravity:
        cfg['control'].update(gravity=str(gravity), characteristic_speed='1e-12')
        cfg['mat'].update(fluid_bulk_modulus='1e6', hydraulic_perm='[1e-8,1e-10]')
    model = run_model(exe, out, cfg, name, timeout=timeout)
    assert model.frames[-1] == steps
    log = (out/f'{name}.log').read_text()
    intervals = int(re.search(r'Hydraulic local intervals at step 1: (\d+)', log)[1])
    assert intervals > 0, name
    stabilized = re.search(r'Hydraulic RKL2 stages at step 1: [1-9]', log)
    assert bool(stabilized) == (name != 'local'), name
    cycles = [int(x) for x in re.findall(r'Hydraulic RKL2 cycles at step \d+: (\d+)', log)]
    if gravity:
        # The drift limit applies to each complete Legendre polynomial.
        assert len(cycles) == 1 and cycles[0] > 7, cycles
    if steps == 2:
        # Clock grouping depends on the observed flux curvature and cost.
        # Reject missing cycles or a return to Euler throughout the step.
        assert len(cycles) == 2 and min(cycles) > 0, cycles
        stages = [int(x) for x in re.findall(r'Hydraulic RKL2 stages at step \d+: (\d+)', log)]
        assert len(stages) == 2 and all(s >= 3*n for s,n in zip(stages, cycles)), stages
    k = model.read_field(0,'permeability')
    assert k.max() > 50*k.min() > 0
    defect = max(float(abs(model.read_field(i,'fluid mass balance')[-1])) for i in range(1, steps+1))
    assert defect < 1e-10*model.read_field(0,'fluid mass').sum()
    if jump == 0:
        actual = model.read_field(1,'pore pressure')
        assert cycles == [1], cycles
        np.testing.assert_allclose(actual, 50000, rtol=1e-12)
        return dict(intervals=intervals, mass_defect=defect)
    ref = Transport(model,k[:,None])
    if gravity:
        ref.cell = Cell(fluid_bulk=1.e6)
        assert np.max(abs(ref.de)) < 1e-12
    if steps == 2:
        # The first stress update starts at rest. All of the measured
        # strain change therefore belongs to the second interval.
        np.testing.assert_array_equal(model.read_field(0,'strain'), model.read_field(1,'strain'))
        ref.duration = model.time[1]

    def rhs(time, pressure):
        _, slope, _, motion = ref.state(pressure, ref.t0, time/ref.duration)
        _, flux = ref.darcy_fluxes(pressure, ref.t0, gravity=gravity)
        rate = (ref.scatter(-flux.sum(axis=2))-motion)/slope
        rate[ref.fixed] = 0
        return rate
    strain = ref.de
    exact = ref.p0
    error = 0.
    for i in range(1, steps+1):
        ref.de = strain if i == steps else np.zeros_like(strain)
        solution = solve_ivp(rhs, (0.,ref.duration), exact, method='DOP853',
                             first_step=ref.duration/256, rtol=1e-10, atol=1e-6)
        assert solution.success
        exact = solution.y[:,-1]
        slow = (~ref.fixed) & (ref.x[:,-1] < -.5)
        assert np.max(abs(exact[slow]-ref.p0[slow])) > jump/3000
        actual = model.read_field(i,'pore pressure')
        error = max(error, float(np.max(abs(actual-exact))))
    if name == 'stiff':
        assert cycles[1] < cycles[0] and error < 5e-4*np.ptp(ref.p0), (cycles,error)
    elif gravity:
        assert error < 1.e-4*np.ptp(exact), error
    else:
        assert error < .01*np.ptp(ref.p0), error
    return dict(pressure_error_Pa=error, mass_defect=defect, cycles=cycles)


def long_substeps_check(exe, out, timeout=600):
    """Retain weak mass increments over many accepted transport substeps."""
    out.mkdir()
    cfg = configuration()
    cfg['sim'].update(max_steps='2', output_step_interval='1')
    cfg['mesh'].update(xlength='.1', ylength='.1', resolution='.05', smallest_size='.05', largest_size='.05')
    cfg['control'].update(fixed_dt='.5', has_local_time_stepping='false')
    reset_boundaries(cfg['bc'], hbc='0')
    cfg['bc'].update(hbc_z0='2', hbc_z1='3', hbc_val_z1='-1e-6')
    cfg['mat'].update(hydraulic_perm='[1e-12]', fluid_bulk_modulus='2.17e9',
                      bulk_modulus='[1e10]', shear_modulus='[1e10]', biot_coeff='[1]')
    cfg['mat'].pop('bulk_modulus_s')
    model = run_model(exe, out, cfg, 'flow', timeout=timeout)
    balances = np.array([model.read_field(frame, 'fluid mass balance') for frame in model.frames[1:]])
    scale = float(model.read_field(model.frames[0], 'fluid mass').sum())
    assert len(balances) == 2
    np.testing.assert_allclose(balances[:, -1], 0, atol=512*np.finfo(float).eps*scale, rtol=0)
    return dict(maximum_relative_mass_defect=float(np.max(np.abs(balances[:, -1]))/scale))


def hydrostatic_checks(exe, out, timeout=600):
    out.mkdir()
    cfg = configuration()
    rho0, bulk, gravity, alpha, t0, temperature = 1000., 2e5, 10., .0002, 273., 303.
    cfg['sim'].update(max_steps='3', output_step_interval='1')
    cfg['mesh'].update(resolution='.25', smallest_size='.25', largest_size='.25')
    cfg['control'].update(gravity=str(gravity), fixed_dt='.0001')
    cfg['ic'].update(pore_pressure_option='0', hydrostatic_head='0', temperature_background=str(temperature))
    cfg['mat'].update(fluid_bulk_modulus=repr(bulk), fluid_rho0=repr(rho0),
                      fluid_alpha=repr(alpha), hydraulic_perm='[1e-8]')
    model = run_model(exe, out, cfg, 'column', timeout=timeout)
    z = model.read_field(0, 'coordinate')[:, -1]
    weight = rho0*gravity*np.exp(-alpha*(temperature-t0))
    exact = -bulk*np.log1p(weight*z/bulk)
    pressure = model.read_field(0, 'pore pressure')
    np.testing.assert_allclose(pressure, exact, rtol=2e-13, atol=1e-11)
    assert len(model.frames) == 4
    drift = max(float(np.max(np.abs(model.read_field(frame, 'pore pressure')-pressure)))
                for frame in model.frames[1:])
    assert drift < .002*float(exact.max()), drift
    return write_summary(out, dict(initial_error_Pa=float(np.max(np.abs(pressure-exact))),
                                   maximum_step_drift_Pa=drift, analytical_base_Pa=float(exact.max())))


def check_reversible_frame(exe, folder, initial, timeout, retention=None):
    """Drained, rotation-free strain paths and conjugate pressure probes."""
    folder.mkdir()
    cfg = copy.deepcopy(initial)
    cfg['sim'].update(has_marker_output='true', output_step_interval='8')
    cfg['mat']['hydraulic_perm'] = '[0]'
    cfg['bc'].update(hbc_x0='2', hbc_x1='2')
    if retention:
        cfg['mat'].update(pore_saturation_option='[1]', pore_saturation_n=str([retention.n]),
                          pore_saturation_alpha=str([retention.alpha]),
                          pore_saturation_residual=str([retention.sr]))

    def leg(name, ex=0., ez=0., pressure=0., previous=None):
        cfg['sim']['is_restarting'] = 'true' if previous else 'false'
        start = previous.frames[-1] if previous else 0
        if previous:
            cfg['sim'].update(restarting_from_modelname=previous.modelname,
                              restarting_from_frame=str(start))
        cfg['sim']['max_steps'] = str(8*(start+1))
        cfg['bc'].update(vbc_val_x1=str(ex/.08), vbc_val_z1=str(ez/.08),
                         hbc_val_x0=str(pressure), hbc_val_x1=str(pressure))
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        end = model.frames[-1]
        assert end == start+1
        axes = [0,model.ndims-1]
        de = model.read_field(end,'strain')[:,axes]-model.read_field(start,'strain')[:,axes]
        np.testing.assert_allclose(de, np.broadcast_to([ex,ez],de.shape), rtol=0, atol=1e-14)
        np.testing.assert_allclose(model.read_field(end,'pore pressure'), pressure, rtol=0, atol=1e-9)
        return model

    seed = leg('seed')
    shear, squeeze = np.array([.005,-.005]), np.array([-.0025,-.0025])
    # The zero-pressure paths are identical for both laws.
    paths = [('shear',shear,squeeze), ('squeeze',squeeze,shear)]
    for label, a, b in ([] if retention else paths):
        m = seed
        for i, de in enumerate((a,b,-a,-b)):
            m = leg(f'{label}{i}', *de, previous=m)
        for field, tol in [('strain',1e-14),('porosity',1e-12),('stress',1e-5)]:
            np.testing.assert_allclose(m.read_field(m.frames[-1],field), seed.read_field(0,field),
                                       rtol=0, atol=tol)

    # One common checkpoint, two independent perturbations. J = 1 here.
    p, dp = (-7500., .05) if retention else (5e5, 50.)
    sat = retention.sat(p) if retention else 1.
    h = 1e-6
    base = leg('pressurize', pressure=p, previous=seed)
    def probe(state, label, sign):
        fixed = leg(f'{label}p{sign}', pressure=p+sign*dp, previous=state)
        stress = fixed.read_field(fixed.frames[-1],'stress')[:,fixed.ndims-1].mean()
        drained = leg(f'{label}e{sign}', ez=sign*h, pressure=p, previous=state)
        volume = drained.read_field(drained.frames[-1],'fluid mass').sum()/(1000*math.exp(p/1e6))
        return np.array([stress, volume])
    ds, dv = probe(base,'',1)-probe(base,'',-1)
    alpha = base.read_field(base.frames[-1],'Biot coefficient').mean()
    np.testing.assert_allclose([-ds/(2*dp),dv/(2*h)], alpha*sat, rtol=0, atol=1e-8)

    # Pressure changes G_phi even at fixed, nonzero shear. A closed path
    # including a pressure excursion must restore the original pore volume.
    m = leg('distort', *shear, previous=seed)
    m = leg('fill', pressure=p, previous=m)
    # Differentiate y + G_phi(phi(y)) Q/Ks = log J + Pi(p)/Ks. For the
    # quadratic frame G/Ks = 3/4 (1-2 phi)^2 and D_zz = -a.
    phi = m.read_field(m.frames[-1],'porosity').mean()
    a = shear[0]
    slope = 1-(1-2*phi)**2-phi
    tangent = phi+slope*(1-6*(1-2*phi)*a)/(1+12*slope*a*a)
    ds, dv = probe(m,'sheared',1)-probe(m,'sheared',-1)
    np.testing.assert_allclose([-ds/(2*dp),dv/(2*h)], tangent*sat, rtol=0, atol=1e-8)
    m = leg('unload', *(-shear), pressure=p, previous=m)
    m = leg('vent', previous=m)
    for field, tol in [('porosity',1e-12),('stress',1e-5),('fluid mass',1e-10)]:
        np.testing.assert_allclose(m.read_field(m.frames[-1],field),seed.read_field(0,field),
                                   rtol=0,atol=tol)


def check_rigidity_limit(exe, folder, initial, timeout):
    """Open a drained two-rock mesh through its rigidity limit in two tensile steps."""
    cfg = copy.deepcopy(initial)
    cfg['sim'].update(modelname='stretch', max_steps='2', output_step_interval='1', has_marker_output='true')
    cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0,1]',
                     mattype_layer_depths='[.5]', porosity_by_mattype='[.499,.499]')
    cfg['mat'].update(num_materials='2', bulk_modulus='[3.2e7,6.4e7]', shear_modulus='[2.4e7,4.8e7]',
                      bulk_modulus_s='[5e7,1e8]', hydraulic_perm='[0]')
    reset_boundaries(cfg['bc'], hbc='2', hbc_val='0')
    cfg['bc']['vbc_val_z1'] = '0.1'
    expect_exit(exe, folder, 'stretch', cfg, 50, timeout,
                message='Accepted pore state outside the DEM rigidity range')
    model = Dynearthsol(str(folder/'stretch'))
    assert model.frames == [0, 1]
    phi = model.read_field(1, 'porosity')
    assert np.all((model.read_field(0, 'porosity') < phi) & (phi < .5))
    # Both rocks have G/K = 3/4, so the same DEM factor scales their mixture.
    f = material_one_fraction(model, 1, len(phi))
    mixed = (0 < f) & (f < 1)
    assert mixed.any()
    k, g, _ = spherical_mixture(np.column_stack((1-f, f)), [5e7, 1e8], [3.75e7, 7.5e7], [0])
    factor = (1-2*phi)**2
    alpha = model.read_field(1, 'Biot coefficient')
    # The mixed frame uses K/Ks = 1 - alpha. Check alpha on its own scale
    # before testing that identity near loss of rigidity.
    np.testing.assert_allclose(alpha, 1-factor, rtol=0, atol=4*np.finfo(float).eps)
    np.testing.assert_allclose(model.read_field(1, 'drained bulk modulus')/k,
                               np.where(mixed, 1-alpha, factor), rtol=1e-10, atol=0)
    np.testing.assert_allclose(model.read_field(1, 'drained shear modulus')/g, factor, rtol=1e-10, atol=0)


def check_material_reference(exe, folder, timeout):
    """One sealed rock measured at different porosities. For G/K = 3/4,
    both moduli follow (1-phi/limit)^2 exactly. Use limit=.5, Ks=50 MPa.
    """
    cfg = configuration()
    cfg['sim'].update(max_steps='10', output_step_interval='10')
    cfg['control'].update(has_PT='false', fixed_dt='.01')
    cfg['bc']['vbc_val_z1'] = '-1e-4'
    cfg['ic'].pop('porosity_by_mattype')
    cfg['mat'].update(reference_porosity='[0.1]', bulk_modulus='[3.2e7]', shear_modulus='[2.4e7]',
                      bulk_modulus_s='[5e7]', biot_coeff='[0.36]', fluid_bulk_modulus='1e6',
                      permeability_evolution_option='1', hydraulic_perm='[1e-14]')
    def run(name, case):
        return run_model(exe, folder, case, name, timeout=timeout)
    default = run('default', cfg)
    np.testing.assert_allclose(default.read_field(0,'porosity'), .1, rtol=1e-14)
    explicit = copy.deepcopy(cfg)
    explicit['ic']['porosity_by_mattype'] = '[0.1]'
    explicit['mat'].pop('reference_porosity')
    initial = run('initial', explicit)
    for field in ('porosity','permeability','fluid mass','pore pressure','stress'):
        np.testing.assert_array_equal(default.read_field(default.frames[-1],field),
                                      initial.read_field(initial.frames[-1],field))

    cfg['ic']['porosity_by_mattype'] = '[0]'
    dense = run('dense', cfg)
    for field in ('porosity','permeability','fluid mass','Biot coefficient'):
        np.testing.assert_array_equal(dense.read_field(0,field), 0.)
    np.testing.assert_allclose(dense.read_field(0,'drained bulk modulus'), 5e7, rtol=1e-14)
    np.testing.assert_allclose(dense.read_field(0,'drained shear modulus'), 3.75e7, rtol=1e-14)

    # Approach loss of rigidity from below. Compression must stiffen the frame.
    cfg['ic']['porosity_by_mattype'] = '[0.499]'
    soft = run('soft', cfg)
    for f in soft.frames:
        factor = (1-2*soft.read_field(f,'porosity'))**2
        np.testing.assert_allclose(soft.read_field(f,'Biot coefficient'), 1-factor, atol=1e-14, rtol=0)
        for field, solid in [('drained bulk modulus',5e7), ('drained shear modulus',3.75e7)]:
            np.testing.assert_allclose(soft.read_field(f,field), solid*factor, rtol=1e-11)
    assert soft.read_field(f,'porosity').max() < .499
    check_rigidity_limit(exe, folder, cfg, timeout)

    cfg['ic']['porosity_by_mattype'] = '[0.2]'
    check_reversible_frame(exe, folder/'cycle', cfg, timeout)
    pt = copy.deepcopy(cfg)
    pt['control']['has_PT'] = 'true'
    check_reversible_frame(exe, folder/'pt-cycle', pt, timeout)
    retention = SaturationLaw('van_genuchten', 2e-4, 1.6, .1)
    check_reversible_frame(exe, folder/'suction', cfg, timeout, retention)
    check_reversible_frame(exe, folder/'pt-suction', pt, timeout, retention)
    rock = run('rock', cfg)
    np.testing.assert_allclose(rock.read_field(0,'permeability'), 1e-14*8*(.9/.8)**2, rtol=1e-14)
    cell = Cell(alpha=.64, phi0=.2, grain_bulk=5e7, fluid_bulk=1e6, shear=1.35e7)
    pressure,expected,_ = cell.axial(-1e-5,10)
    last, axis = rock.frames[-1], rock.ndims-1
    np.testing.assert_allclose(rock.read_field(last,'pore pressure'), pressure, rtol=0, atol=1e-5)
    stress = rock.read_field(last,'stress')[:,axis]-rock.read_field(0,'stress')[:,axis]
    np.testing.assert_allclose(stress, expected, rtol=0, atol=1e-5)

    # Remeasuring at 30% changes neither the initial inventory nor its response.
    other = copy.deepcopy(cfg)
    other['mat'].pop('bulk_modulus_s')
    other['mat'].update(reference_porosity='[0.3]', biot_coeff='[0.84]', bulk_modulus='[8e6]',
                        shear_modulus='[6e6]', hydraulic_perm=repr([1e-14*27*(.9/.7)**2]))
    again = run('remeasured', other)
    for field in ('permeability','fluid mass','porosity','stress','pore pressure'):
        np.testing.assert_allclose(again.read_field(last,field), rock.read_field(last,field),
                                   rtol=1e-9, atol=1e-8 if field in ('stress','pore pressure') else 0)

    # A material boundary cuts the mesh. Convert the measurements before
    # averaging even when the two constituents have different exponents.
    mixed = copy.deepcopy(cfg)
    mixed['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0,1]',
                       mattype_layer_depths='[0.5]', porosity_by_mattype='[0.02,0.06]')
    mixed['mat'].update(num_materials='2', permeability_evolution_option='2',
                        permeability_exponent='[2,4]')
    shared = run('shared', mixed)
    mixed['mat'].update(reference_porosity='[0.1,0.3]', biot_coeff='[0.36,0.84]',
                        bulk_modulus='[3.2e7,8e6]', shear_modulus='[2.4e7,6e6]',
                        hydraulic_perm='[1e-14,8.1e-13]')
    separate = run('separate', mixed)
    np.testing.assert_allclose(shared.read_field(0,'permeability'),
                               separate.read_field(0,'permeability'), rtol=1e-13, atol=0)

    cfg['mat']['permeability_reference_porosity'] = '[0.1]'
    expect_exit(exe, folder, 'duplicate', cfg, 11, message='Specify only mat.reference_porosity')
    cfg['mat'].pop('permeability_reference_porosity')
    cfg['ic']['porosity_by_mattype'] = '[0.6]'
    expect_exit(exe, folder, 'beyond', cfg, 11, message='rigidity limit')


def check_phase_volumes(exe, folder, timeout):
    """Check the liquid inventory and its changing bulk-volume denominator."""
    folder.mkdir()
    rho_s, rho_l = 3000., 2500.
    volumes = partial(saturated_volumes, 1., .1, rho_s, rho_l)
    # Phase transfer targets only. The two DES runs below have no melting.
    np.testing.assert_allclose(volumes(30., 0.), [1.002, .112], rtol=1e-15)
    np.testing.assert_allclose(volumes(30., .002), [1., .110], rtol=1e-15)

    cfg = configuration()
    cfg['sim'].update(max_steps='10', output_step_interval='10')
    cfg['control'].update(has_PT='false', fixed_dt='.01')
    cfg['ic']['porosity_by_mattype'] = '[.1]'
    cfg['mat'].pop('bulk_modulus_s')
    cfg['mat'].update(biot_coeff='[1]', rho0=repr([rho_s]), fluid_rho0=repr(rho_l))
    reset_boundaries(cfg['bc'], hbc='2', hbc_val='0')
    for name, discharge in [('drain', .01), ('fill', -.01)]:
        bulk, liquid = volumes(0., discharge)
        # Fixed mesh, unit height, total logarithmic volume strain over 0.1 s.
        cfg['bc']['vbc_val_z1'] = repr(math.log(bulk)/.1)
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        end = model.frames[-1]
        np.testing.assert_allclose(model.read_field(end, 'porosity'), liquid/bulk, rtol=1e-12)
        np.testing.assert_allclose(model.read_field(end, 'fluid mass').sum(), rho_l*liquid, rtol=1e-12)


def biot_limit_checks(exe, out, timeout=600):
    """Recover the signed Biot tangent of a sealed, saturated elastic cell."""
    out.mkdir()
    check_phase_volumes(exe, out/'phases', timeout)
    check_material_reference(exe, out/'reference', timeout)
    reports = []
    # Same alpha/phi0 ratio, hence the same sealed pressure tangent,
    # but much smaller water inventory and pressure work in the second cell.
    for phi0, alpha in ((.2, .6), (1e-4, 3e-4)):
        cell = Cell(alpha=alpha, phi0=phi0, grain_bulk=5e7, fluid_bulk=1e6)
        drained = (1-alpha)*cell.grain_bulk
        shear = 1e7
        storage = cell.phi0/cell.fluid_bulk + (cell.alpha-cell.phi0)/cell.grain_bulk
        for loading, sign in (('compression', -1), ('extension', 1)):
            errors = []
            for magnitude in (1e-3, 1e-4, 1e-5):
                folder = out/f'{phi0:g}-{loading}-{magnitude:g}'
                folder.mkdir()
                cfg = configuration()
                legacy = magnitude == 1e-3 and loading == 'compression' and phi0 == .2
                cfg['sim'].update(max_steps='10', output_step_interval='5' if legacy else '10',
                                  has_marker_output=str(legacy))
                # Explicit coupling avoids a fixed-stress buffer in this comparison.
                cfg['control'].update(has_PT='false', is_quasi_static='true', fixed_dt='.01')
                cfg['ic'].update(porosity_by_mattype=repr([cell.phi0]), pore_pressure_option='2',
                                 pore_pressure_value='0')
                cfg['mat'].update(biot_coeff=repr([cell.alpha]), bulk_modulus=repr([drained]),
                                  shear_modulus=repr([shear]),
                                  bulk_modulus_s=repr([cell.grain_bulk]), fluid_bulk_modulus=repr(cell.fluid_bulk))
                cfg['bc']['vbc_val_z1'] = repr(sign*magnitude/.1)
                cfg['debug'] = {'dt': 'true'}
                model = run_model(exe, folder, cfg, 'column', timeout=timeout)
                frame = model.frames[-1]
                strain = sign*magnitude
                pressure = model.read_field(frame, 'pore pressure')
                linear = -cell.alpha*strain/storage
                exact,expected,_ = cell.axial(strain,10)
                np.testing.assert_allclose(pressure, exact, rtol=0, atol=1e-5)
                # Isolate the first mean stress correction from the
                # independent axial law, removing deviatoric stress and
                # the elastic predictor at the initial bulk modulus.
                eps = strain/10
                _, axial, y = cell.axial(eps,1)
                correction = axial - 4*cell.frame(y)[2]*eps/3 - drained*eps
                log = (folder/'column.log').read_text()
                impulses = re.findall(r'Coupling impulse defect at step \d+: (\S+) Pa s', log)
                assert len(impulses) == 10
                np.testing.assert_allclose(float(impulses[0]),.005*abs(correction),rtol=1e-8,atol=5e-8)
                if magnitude == 1e-3:
                    # Freezing transport porosity must not remove elastic storage.
                    cfg['control']['porosity_evolution_option'] = '2'
                    plastic = run_model(exe, folder, cfg, 'plastic', timeout=timeout)
                    np.testing.assert_array_equal(plastic.read_field(frame, 'structural porosity'), phi0)
                    np.testing.assert_array_equal(plastic.read_field(frame, 'porosity'),
                                                  model.read_field(frame, 'porosity'))
                    np.testing.assert_array_equal(plastic.read_field(frame, 'pore pressure'), pressure)
                    if legacy:
                        # Restart with distinct storage and structural porosities
                        # saved under their original option 2 field names.
                        start = plastic.frames[1]
                        assert np.any(plastic.read_field(start, 'porosity') != phi0)
                        edit_checkpoint(folder/f'plastic.save.{start:06d}', rename={
                            'porosity': 'storage porosity', 'structural porosity': 'porosity'})
                        cfg['sim'].update(is_restarting='true', restarting_from_modelname='plastic',
                                          restarting_from_frame=str(start))
                        resumed = run_model(exe, folder, cfg, 'resumed', timeout=timeout)
                        assert compare_continuation(folder, 'plastic', resumed) > 0
                # The same alpha must couple pressure to total stress.
                axis = model.ndims-1
                stress = model.read_field(frame, 'stress')[:, axis] - model.read_field(0, 'stress')[:, axis]
                np.testing.assert_allclose(stress, expected, rtol=0, atol=1e-5)
                mass = float(model.read_field(frame, 'fluid mass').sum())
                np.testing.assert_allclose(mass, cell.initial_mass, rtol=3e-12)
                errors.append(float(np.max(abs(pressure/linear-1))))
                reports.append(dict(phi0=phi0, alpha=alpha, strain=strain, biot_Pa=linear,
                                    pressure_Pa=float(pressure.mean()),
                                    relative_error=errors[-1], mass_error_kg=mass-cell.initial_mass))
            # The nonlinear pressure correction is quadratic in strain.
            assert all(8 < a/b < 12 for a, b in zip(errors, errors[1:])), errors
            assert errors[-1] < 2e-5, errors
    return write_summary(out, dict(passed=True, cases=reports))


def column_pore_capacity(model, frame, mesh, cfg, donor):
    """Check the stored porosity and reconstruct corner storage and the projected pore fraction."""
    x, cells, p = mesh
    solid = model.read_field(frame, 'material volume fractions').reshape(len(cells), -1)
    # The interfaces are resolved. An empty cut must not seed a trace
    # material and a spurious filling history.
    assert not np.any((solid > 0.) & (solid <= np.finfo(float).eps))
    host_share = solid[:, 0]
    pressure = p[cells]
    assert pressure.min() >= 0  # the supplied aquifer stays saturated
    # All three rocks have the same drained K and G. Only the host has
    # initial pores and its alpha is one, so the mixed alpha is its share.
    bulk = literal_eval(cfg['mat']['bulk_modulus'])[0]
    beta = (1-host_share)/bulk
    strain = model.read_field(frame, 'pore strain')
    ref = literal_eval(cfg['ic']['porosity_by_mattype'])[0]
    transition = ref/(1+ref)
    join = np.log((1-ref)/(1-transition))

    def host_porosity(x):
        return np.where(x < join, transition*np.exp((x-join)/ref), 1-(1-ref)*np.exp(-x))

    opened = model.read_field(frame, 'created pore volume fractions').reshape(cells.shape).mean(axis=1)
    anchor = host_share*host_porosity(strain)+opened
    phi = model.read_field(frame, 'porosity')
    np.testing.assert_allclose(phi, anchor, atol=1e-14, rtol=3e-11)
    mean = pressure.mean(axis=1)
    corners = strain[:,None]+beta[:,None]*(pressure-mean[:,None])
    storage = host_share*host_porosity(corners).mean(axis=1)+opened
    if donor is None:
        return phi, storage, phi

    # Remapping transfers the pore fraction at the interpolated pressure.
    # Recovering nodal mass then adds a reversible mean strain of dp/Ks.
    old_x, old_cells, old_p = donor
    nodes, weights = probe_interpolation(old_x, old_cells, x)
    interpolated = (weights*old_p[nodes]).sum(axis=1)
    projected_strain = strain-beta*(mean-interpolated[cells].mean(axis=1))
    projected = host_share*host_porosity(projected_strain)+opened
    return phi, storage, projected


def check_opening_remap(exe, folder, initial, timeout, connected=None):
    """Seal a deformed mesh, rebuild it at the same time and restart."""
    cfg = copy.deepcopy(initial)
    steps = int(cfg['sim']['max_steps'])
    cfg['control']['has_moving_mesh'] = 'true'
    thermal = cfg['control'].getboolean('has_thermal_diffusion', fallback=False)
    kf = 2.2e9 if connected is None and not thermal else 1e6
    cfg['mat']['fluid_bulk_modulus'] = repr(kf)
    cfg['sim'].update(output_step_interval='20', has_output_during_remeshing='true')
    cfg['mesh'].update(quality_check_step_interval='20', min_quality='.001',
                       max_boundary_distortion='1', smallest_size='.01', largest_size='1')
    before = run_model(exe, folder, cfg, 'before', timeout=timeout)
    last = before.frames[-1]
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=before.modelname,
                      restarting_from_frame=str(last), max_steps=str(steps+2), output_step_interval='1')
    cfg['mesh'].update(quality_check_step_interval='1', min_quality='.95')
    mapped = run_model(exe, folder, cfg, 'mapped', timeout=timeout)

    def inventory(model, f, donor=None):
        x, cells = (model.read_field(f, k) for k in ('coordinate', 'connectivity'))
        volume = simplex_volumes(x, cells)
        mass = model.read_field(f, 'fluid mass')
        filling = model.read_field(f, 'created pore saturation')
        assert np.all(mass >= 0) and np.all((filling >= 0) & (filling <= 1))
        if connected is False:
            # Include shared boundary nodes and every repeated transfer.
            np.testing.assert_array_equal(mass[x[:,0] > .5], 0.)
        pressure = model.read_field(f, 'pore pressure')
        mesh = x, cells, pressure
        if connected is not None and model is mapped and f >= after:
            phi, storage, projected = column_pore_capacity(model, f, mesh, cfg, donor)
        else:
            phi = storage = projected = model.read_field(f, 'porosity')
        # Compare occupied volume from the corner quadrature and the water inventory.
        rho = 1000*np.exp(pressure/kf)
        saturation = model.read_field(f, 'pore saturation')
        np.testing.assert_allclose(volume @ (storage*saturation), (mass/rho).sum(), rtol=3e-11)
        # Between physical steps PT can exchange mass with the split
        # buffer. A remesh at fixed time must preserve both separately.
        totals = [mass.sum(), volume @ model.read_field(f, 'structural porosity')]
        if thermal:
            water = mass + model.read_field(f, 'hydraulic split buffer')
            totals.insert(0, water.sum())
            temperature = model.read_field(f, 'temperature')
            np.testing.assert_allclose(temperature, 273., atol=2e-9, rtol=0)
            capacity = model.read_field(f, 'solid heat capacity')
            totals.extend([capacity.sum(), (capacity + 4180*water) @ temperature])
        return np.array(totals + [volume @ phi]), np.array(totals + [volume @ projected]), mesh

    rows = list(scan_frames(mapped.modelname))
    same_time = [r['frame'] for r in rows if r['steps'] == steps]
    assert len(same_time) >= 2
    after = same_time[-1]
    original, _, mesh = inventory(before, last)
    assert np.all(original > 0)
    x = mapped.read_field(after, 'coordinate')
    assert not np.array_equal(x, before.read_field(last, 'coordinate'))
    worst = 0.
    previous, previous_step = original, steps
    for row in rows:
        same_step = row['steps'] == previous_step
        current, projected, mesh = inventory(mapped, row['frame'], mesh if same_step else None)
        np.testing.assert_allclose(current[0], original[0], rtol=3e-11)
        if same_step:
            np.testing.assert_allclose(projected, previous, rtol=3e-11)
            worst = max(worst, float(np.max(np.abs(projected/previous-1))))
        previous, previous_step = current, row['steps']
    if connected is None:
        # Mixing saturated and empty volume cannot raise the maximum
        # pressure in this uniform isothermal solid at fixed time.
        pressure = mapped.read_field(after, 'pore pressure')
        assert np.max(np.abs(pressure)) <= 8000.01
        fill = mapped.read_field(after, 'created pore saturation')
        assert np.any((fill > 0) & (fill < 1))
    else:
        # Exclude interface nodes whose support straddles the barrier.
        cells = mapped.read_field(after, 'connectivity')
        interior = x[:, 0] > .5
        interior[cells[np.min(x[cells, 0], axis=1) < .5]] = False
        assert interior.any()
        water = mapped.read_field(after, 'fluid mass')[interior].sum()
        assert water > 0 if connected else water == 0
    cfg['sim'].update(restarting_from_modelname=mapped.modelname, restarting_from_frame=str(after))
    resumed = run_model(exe, folder, cfg, 'resumed', timeout=timeout)
    assert compare_continuation(folder, mapped.modelname, resumed) > 0
    return worst


def check_tensile_opening(exe, out, initial, timeout):
    """A zero tensile strength puts the entire axial extension into plastic flow."""
    cfg = copy.deepcopy(initial)
    # One element layer lets the face velocities prescribe an affine extension.
    cfg['mesh'].update(resolution='1', smallest_size='1', largest_size='1')
    cfg['sim'].update(max_steps='10', output_step_interval='5')
    cfg['bc'].update(vbc_val_z1='.02')
    cfg['mat'].update(cohesion0='[1e9]', cohesion1='[1e9]', max_tension='0',
                      critical_state_porosity='[.0001]')
    for option in (1, 2):
        cfg['control']['porosity_evolution_option'] = str(option)
        model = run_model(exe, out, cfg, f'tensile-{option}', timeout=timeout)
        for frame, time in zip(model.frames[1:], model.time[1:]):
            # At b = 1, integrate dphi_p = (1-phi_p) de_p from intact rock.
            expected = -math.expm1(-.02*time)
            assert expected > .0001
            for field in ('porosity', 'structural porosity'):
                np.testing.assert_allclose(model.read_field(frame, field), expected, rtol=0, atol=2e-13)
            np.testing.assert_array_equal(model.read_field(frame, 'fluid mass'), 0.)


def check_dilation_limit(exe, out, template, timeout):
    """Drained affine pure shear. Keep shearing past the weakening strain."""
    out.mkdir()
    cfg = copy.deepcopy(template)
    cfg['bc'].update(hbc_val_x0='0', hbc_val_x1='0', vbc_val_x1='.1', vbc_val_z1='-.1')
    cfg['mat'].update(dilation_angle1='[0]', pls1='[.05]')
    cfg['sim'].update(max_steps='900', output_step_interval='300')
    # One plane-strain face gives 2 sin(psi) per unit plastic history.
    # Integrate the linear decay from ten degrees to zero independently.
    angle = math.radians(10)
    dilation = .1*(1-math.cos(angle))/angle
    estimate = 1-math.exp(-dilation)
    for ref in (0., .12):
        cfg['ic']['porosity_by_mattype'] = repr([ref])
        cfg['mat']['biot_coeff'] = '[1]' if ref else '[0]'
        model = run_model(exe, out, cfg, f'auto-{ref}', timeout=timeout)
        end = model.frames[-1]
        limit = ref+(1-ref)*estimate
        assert model.read_field(end, 'plastic strain').min() > .5
        np.testing.assert_allclose(model.read_field(end, 'structural porosity'), limit, atol=2e-12, rtol=0)
        for frame in model.frames:
            assert model.read_field(frame, 'structural porosity').max() <= limit+2e-12

    # The first shear step alone would exceed this measured capacity.
    cfg['mat']['critical_state_porosity'] = '[.1201]'
    cfg['sim'].update(max_steps='2', output_step_interval='1')
    coarse = run_model(exe, out, cfg, 'large-step', timeout=timeout)
    alias = copy.deepcopy(cfg)
    alias['mat']['critical_porosity'] = alias['mat'].pop('critical_state_porosity')
    equivalent = run_model(exe, out, alias, 'alias', timeout=timeout)
    for f in coarse.frames[1:]:
        structure = coarse.read_field(f, 'structural porosity')
        np.testing.assert_allclose(structure, .1201, atol=2e-13, rtol=0)
        np.testing.assert_array_equal(equivalent.read_field(f, 'structural porosity'), structure)

    # At the reference porosity the current friction angle limits dilation.
    friction = copy.deepcopy(cfg)
    friction['mat']['critical_state_porosity'] = '[.15]'
    first = []
    for psi in (20, 30):
        friction['mat']['dilation_angle0'] = repr([psi])
        m = run_model(exe, out, friction, f'friction-{psi}', timeout=timeout)
        first.append(m.read_field(m.frames[1], 'structural porosity'))
    assert np.all(first[0] > .12)
    np.testing.assert_allclose(first[0], first[1], atol=1e-13, rtol=0)

    # Both choices of transport geometry use the same structural history.
    # Plastic compaction should restore dilation even after pls1.
    cfg['mat']['critical_state_porosity'] = '[.124]'
    for option in (1, 2):
        case = copy.deepcopy(cfg)
        case['control']['porosity_evolution_option'] = str(option)
        history = []
        for name, psi, steps in [('open', 10, 300), ('hold', 0, 310),
                                 ('compact', -10, 322), ('reopen', 10, 622)]:
            case['mat'].update(dilation_angle0=repr([psi]), dilation_angle1=repr([min(0,psi)]))
            case['sim'].update(max_steps=str(steps), output_step_interval='50')
            m = run_model(exe, out, case, f'{name}-{option}', timeout=timeout)
            last = m.frames[-1]
            history.append(m.read_field(last, 'structural porosity'))
            assert m.read_field(last, 'plastic strain').min() > .05
            case['sim'].update(is_restarting='true', restarting_from_modelname=m.modelname,
                               restarting_from_frame=str(last))
        opened, held, compacted, reopened = history
        np.testing.assert_allclose(held, opened, atol=1e-13, rtol=0)
        assert np.all(compacted < opened-.001)
        np.testing.assert_allclose([opened,reopened], .124, atol=1e-11, rtol=0)
        if option == 1:
            total = history
        else:
            np.testing.assert_allclose(history, total, atol=1e-12, rtol=0)


def check_opened_frame(exe, out, initial, filled, timeout):
    """Freeze plastic history after the first pores fill, then unload elastically."""
    cfg = copy.deepcopy(initial)
    cfg['mat'].update(cohesion0='[1e9]', cohesion1='[1e9]')
    cfg['sim'].update(is_restarting='true', output_step_interval='8')
    model = filled
    first = filled.frames[-1]
    shear, squeeze = np.array([.001,-.001]), np.array([-.0005,-.0005])
    hold = np.zeros(2)
    path = [(shear,8000.),(squeeze,8000.),(-shear,8000.),(-squeeze,8000.),
            (shear,8000.),(hold,2e5),(hold,8000.),(-shear,8000.)]
    for i, ((ex, ez), pressure) in enumerate(path):
        cfg['sim'].update(restarting_from_modelname=model.modelname,
                          restarting_from_frame=str(model.frames[-1]), max_steps=str(360+8*(i+1)))
        cfg['bc'].update(vbc_val_x1=str(ex/.08), vbc_val_z1=str(ez/.08),
                         hbc_val_x0=str(pressure), hbc_val_x1=str(pressure))
        model = run_model(exe, out, cfg, f'opened-{i}', timeout=timeout)
        end = model.frames[-1]
        np.testing.assert_array_equal(model.read_field(end, 'plastic strain'),
                                      filled.read_field(first, 'plastic strain'))
        np.testing.assert_allclose(model.read_field(end, 'pore pressure'), pressure, rtol=0, atol=1e-9)
        if i in (3,7):
            for field, tol in [('strain',1e-14),('stress',1e-5),('porosity',1e-12),('fluid mass',1e-10)]:
                np.testing.assert_allclose(model.read_field(end, field), filled.read_field(first, field),
                                           rtol=0, atol=tol)
            if model.ndims == 2:
                read = cell_tests.water.checkpoint_field
                np.testing.assert_allclose(read(model,end,'stressyy'), read(filled,first,'stressyy'),
                                           rtol=0, atol=1e-5)


def check_closure(exe, out, cfg, timeout):
    """No Darcy flow. All corner velocities are prescribed in a unit cell."""
    out.mkdir()
    host = configuration()
    host['control'].update(has_PT='false', fixed_dt='.01')
    host['sim'].update(max_steps='100', output_step_interval='10', has_marker_output='true')
    host['ic'].update(porosity_by_mattype='[.02]', pore_pressure_option='2', pore_pressure_value='0')
    host['mat'].update(biot_coeff='[.6]', bulk_modulus_s='[5e7]', fluid_bulk_modulus='1e6')
    reset_boundaries(host['bc'], hbc='2')
    host['bc']['vbc_val_z1'] = '-.08'
    drained = run_model(exe, out, host, 'drained', timeout=timeout)
    cell = Cell(alpha=.6, phi0=.02, grain_bulk=5e7, fluid_bulk=1e6)
    for frame, time in zip(drained.frames, drained.time):
        phi, k, g = cell.frame(cell.axial_coordinate(-.08*time))
        for field, expected in [('porosity',phi),('drained bulk modulus',k),
                                ('drained shear modulus',g),('Biot coefficient',1-k/cell.grain_bulk)]:
            np.testing.assert_allclose(drained.read_field(frame,field), expected, rtol=2e-11)

    def check_axial_stress(model, expected):
        axis = model.ndims-1
        start = model.read_field(model.frames[0], 'stress')[:, axis]
        end = model.read_field(model.frames[-1], 'stress')[:, axis]
        np.testing.assert_allclose(end-start, expected, rtol=0, atol=1e-5)

    _,drained_stress,_ = cell.axial(-.08,100,sealed=False)
    check_axial_stress(drained, drained_stress)
    host['sim'].update(is_restarting='true', restarting_from_modelname=drained.modelname,
                       restarting_from_frame=str(drained.frames[-1]), max_steps='110')
    reset_boundaries(host['bc'], hbc='0')
    host['bc']['vbc_val_z1'] = '-.01'
    sealed = run_model(exe, out, host, 'sealed', timeout=timeout)
    pressure,sealed_stress,_ = cell.axial(-.081,10,start=-.08)
    np.testing.assert_allclose(sealed.read_field(sealed.frames[-1], 'pore pressure'), pressure,
                               rtol=1e-9, atol=1e-6)
    check_axial_stress(sealed, sealed_stress-drained_stress)
    host['bc']['vbc_val_z1'] = '.08'
    reset_boundaries(host['bc'], hbc='2')
    host['sim']['max_steps'] = '200'
    unloaded = run_model(exe, out, host, 'unload', timeout=timeout)
    np.testing.assert_allclose(unloaded.read_field(unloaded.frames[-1], 'porosity'), .02, atol=1e-13, rtol=0)

    # Contractive shear cannot create the first pore in intact rock.
    case = copy.deepcopy(cfg)
    case['mesh'].update(resolution='1', smallest_size='1', largest_size='1')
    case['sim'].update(max_steps='360', output_step_interval='360')
    case['mat']['hydraulic_perm'] = '[0]'
    intact = copy.deepcopy(case)
    intact['mat'].update(dilation_angle0='[-5]', dilation_angle1='[-5]')
    intact['bc'].update(hbc_x0='0', hbc_val_x0='0')
    solid = run_model(exe, out, intact, 'intact', timeout=timeout)
    last = solid.frames[-1]
    assert solid.read_field(last, 'plastic strain').max() > 0
    for key in ('structural porosity', 'porosity', 'Biot coefficient', 'fluid mass'):
        np.testing.assert_array_equal(solid.read_field(last, key), 0.)

    # Start every contraction from the same fully filled checkpoint.
    case['bc'].update(hbc_x1='2', hbc_val_x1='8000')
    check_dilation_limit(exe, out/'limit', case, timeout)
    wet = run_model(exe, out, case, 'filled', timeout=timeout)
    last = wet.frames[-1]
    np.testing.assert_array_equal(wet.read_field(last, 'pore pressure'), 8000.)
    initial = wet.read_field(last, 'fluid mass')
    assert initial.min() > 0
    check_opened_frame(exe, out, case, wet, timeout)
    case['mat'].update(dilation_angle0='[-5]', dilation_angle1='[-5]')
    case['bc'].update(hbc_x0='0', hbc_x1='0', hbc_val_x0='0', hbc_val_x1='0')
    case['sim'].update(is_restarting='true', restarting_from_modelname=wet.modelname,
                       restarting_from_frame=str(last))
    pressures = []
    for scale in (1, 8, 16):
        case['control']['fixed_dt'] = repr(.01/scale)
        case['sim'].update(max_steps=str(360+60*scale), output_step_interval=str(60*scale))
        closed = run_model(exe, out, case, f'contract-{scale}', timeout=timeout)
        end = closed.frames[-1]
        np.testing.assert_allclose(closed.time[-1], 4.2, rtol=0, atol=1e-11)
        np.testing.assert_allclose(closed.read_field(end, 'fluid mass'), initial, rtol=3e-12, atol=1e-13)
        p = closed.read_field(end, 'pore pressure')
        assert p.min() > 8000.
        pressures.append(float(p.mean()))
        for key in ('structural porosity', 'porosity'):
            value = closed.read_field(end, key)
            assert np.all((value > 0) & (value < wet.read_field(last, key)))
    assert abs(pressures[2]-pressures[1]) < 1e-4*pressures[2], pressures
    return pressures


def check_remeasured_opening(exe, out, initial, timeout):
    """Same solid on both sides of a marker contact, measured at 10% and 20%."""
    case = copy.deepcopy(initial)
    case['mat'].pop('permeability_reference_porosity')
    case['mat'].update(num_materials='2', reference_porosity='[.1]', bulk_modulus='[1.28e7]',
                       shear_modulus='[9.6e6]', biot_coeff='[.36]')
    case['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0,1]',
                      mattype_layer_depths='[.35]')
    case['markers'] = dict(markers_per_element='16', random_seed='1')
    case['sim'].update(has_marker_output='yes',output_step_interval='60')
    case['bc'].update(hbc_x0='2',hbc_val_x0='8000')
    a = run_model(exe,out,case,'common',timeout=timeout)
    case['mat'].update(reference_porosity='[.1,.2]',bulk_modulus='[1.28e7,7.2e6]',
                       shear_modulus='[9.6e6,5.4e6]',biot_coeff='[.36,.64]',
                       hydraulic_perm='[1e-9,1.0125e-8]')
    b = run_model(exe,out,case,'second',timeout=timeout)
    f = material_one_fraction(a, 0, len(a.read_field(0, 'connectivity')))
    assert np.any((0 < f) & (f < 1))
    for model in (a,b):
        for f in model.frames:
            phi = model.read_field(f,'porosity')
            factor = (1-2*phi)**2
            for field, target in [('drained bulk modulus',2e7*factor),
                                  ('drained shear modulus',1.5e7*factor),
                                  ('Biot coefficient',1-factor)]:
                np.testing.assert_allclose(model.read_field(f,field),target,rtol=1e-12,atol=1e-14)
            p = model.read_field(f,'structural porosity')
            np.testing.assert_allclose(model.read_field(f,'permeability'),
                                       1e-9*(p/.1)**3*(.9/(1-p))**2,rtol=1e-12,atol=0)
        assert phi.min()>0 and model.read_field(f,'fluid mass').sum()>0
    np.testing.assert_allclose(a.read_field(f,'fluid mass'), b.read_field(f,'fluid mass'),
                               atol=1e-10, rtol=1e-9)


def seed_draining_film(exe, folder, cfg, film, timeout):
    """A thin top film drains by gravity into a thicker vented layer."""
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    x, c = (seed.read_field(0, k) for k in ('coordinate', 'connectivity'))
    volume = lumped_volumes(x, c, simplex_volumes(x, c))
    fill = np.where(x[:, -1] == x[:, -1].max(), film, .1)
    water = 1000*.01*volume*fill
    edit_checkpoint(folder/'seed.save.000000', replace={
        'structural porosity': np.full(len(c), .01),
        'created pore volume fractions': np.full(c.size, .01),
        'created pore saturation': fill, 'fluid mass': water})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=str(folder/'seed'), restarting_from_frame='0')
    return seed, x, water


def draining_history(exe, folder, timeout=600):
    """Exhaust the film during an RKL2 cycle and retain the limited flux in later stages."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['debug'] = dict(dt='true')
    cfg['control'].update(has_moving_mesh='false', gravity='10')
    cfg['mat'].update(fluid_bulk_modulus='1e7', hydraulic_perm='[1e-5]', fluid_visc='.001')
    seed_draining_film(exe, folder, cfg, 1.e-8, timeout)
    model = run_model(exe, folder, cfg, 'result', timeout=timeout)
    x = model.read_field(0, 'coordinate')
    top = x[:, -1] == x[:, -1].max()
    before, after = (model.read_field(f, 'fluid mass') for f in (0, 1))
    assert before[top].min() > 0 and after.min() >= 0
    assert after[top].sum() < 1.e-10*before[top].sum()
    np.testing.assert_allclose(after.sum(), before.sum(), rtol=1.e-12)
    np.testing.assert_array_equal(model.read_field(1, 'pore pressure'), 0.)
    assert abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-12
    assert re.search(r'Hydraulic donor-limited RKL2 stages at step 1: [1-9]', (folder/'result.log').read_text())
    cfg['sim']['modelname'] = 'result'
    # The stored mass term sums signed nodal changes. A closed system
    # cancels that sum even when a large amount of water moves.
    return cfg, float(np.abs(after-before).sum()/model.time[1])


def check_draining_retry(exe, folder, timeout):
    """Compare a rejected thermal step to two explicit half steps on a fixed mesh."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['control'].update(has_moving_mesh='false', gravity='10', has_local_time_stepping='false',
                          has_thermal_diffusion='true',
                          has_darcy_heat_advection='true', has_thermal_pressurization='true')
    cfg['mat'].update(fluid_bulk_modulus='1e6', hydraulic_perm='[1e-8]',
                      fluid_heat_capacity='4180', heat_capacity='[1000]', therm_cond='[3e7]')
    seed, x, water = seed_draining_film(exe, folder, cfg, 1.e-7, timeout)
    # Remove just over one node's initial sensible energy. A full
    # Euler prediction is inadmissible. Two halves stay positive
    # because conduction supplies heat during the second half.
    dt = float(cfg['control']['fixed_dt'])
    sink = x[:, -1].argmin()
    capacity = seed.read_field(0, 'solid heat capacity')[sink]+4180*water[sink]
    power = -1.002*273*capacity/dt
    cfg['heat_source'] = dict(num_points='1', point_rate=f'[{power}]',
                              point_x=f'[{x[sink,0]}]', point_z=f'[{x[sink,-1]}]')
    if seed.ndims == 3:
        cfg['heat_source']['point_y'] = f'[{x[sink,1]}]'
    retry = run_model(exe, folder, cfg, 'retry', timeout=timeout)
    cfg['control']['fixed_dt'] = repr(.5*dt)
    cfg['sim']['max_steps'] = '2'
    split = run_model(exe, folder, cfg, 'split', timeout=timeout)
    assert 0 < retry.read_field(1, 'temperature')[sink] < 273/2
    np.testing.assert_array_equal(retry.read_field(1, 'pore pressure'), 0.)
    for field in ('fluid mass', 'created pore saturation', 'temperature'):
        np.testing.assert_allclose(retry.read_field(1, field), split.read_field(2, field),
                                   rtol=2e-12, atol=1e-13)
    assert abs(retry.read_field(1, 'fluid mass balance')[-1]) < 1.e-12
    assert abs(retry.read_field(1, 'sensible energy balance')[-1]) < 1.e-12*abs(power)*dt


def opening_heat_checks(exe, out, timeout=600):
    """Open dry or at fixed pressure, then seal and heat a confined specimen."""
    out.mkdir()
    results = {}
    for method in ('explicit','pt'):
        cfg = cell_tests.configuration(method,10)
        cfg['mesh'].update(resolution='1',smallest_size='1',largest_size='1')
        cfg['sim'].update(max_steps='40',output_step_interval='1',has_marker_output='true')
        cfg['control'].update(fixed_dt='.01',fluid_mass_option='1',porosity_evolution_option='2',
                              has_thermal_diffusion='true',has_darcy_heat_advection='true',
                              has_thermal_pressurization='true',is_using_mixed_stress='false')
        cfg['ic'].update(porosity_by_mattype='[0]',temperature_option='4',
                         temperature_background='273',temperature_anomaly_amplitude='0')
        cfg['mat'].update(biot_coeff='[0]',hydraulic_perm='[0]',alpha='[3e-5]',
                          fluid_alpha='.0002',heat_capacity='[1000]',fluid_heat_capacity='4180',
                          therm_cond='[0]')
        cfg['bc'].update(vbc_val_z1='-.02',surface_temperature='273',mantle_temperature='273')
        reset_boundaries(cfg['bc'], tbc='0', hbc='0')
        folder = out/method
        folder.mkdir()
        dry = run_model(exe,folder,cfg,'dry',timeout=timeout)
        assert dry.read_field(40,'porosity').min() > 0
        np.testing.assert_array_equal(dry.read_field(40,'fluid mass'),0.)
        cfg['bc'].update(hbc_x0='2',hbc_x1='2',hbc_val_x0='8000',hbc_val_x1='8000')
        wet = run_model(exe,folder,cfg,'filled',timeout=timeout)
        initial = wet.read_field(40,'fluid mass')
        assert initial.min() > 0
        np.testing.assert_allclose(wet.read_field(40,'temperature'),273.,atol=2e-9,rtol=0)
        supplied = sum(wet.read_field(f,'sensible energy balance')[3] for f in wet.frames[1:])
        np.testing.assert_allclose(supplied,initial.sum()*4180*273,rtol=3e-12)
        # Add the same power per initial bulk volume at each lumped node.
        x,c = (wet.read_field(40,k) for k in ('coordinate','connectivity'))
        watts = 2.65e7*lumped_volumes(x,c,simplex_volumes(x,c))
        cfg['heat_source'] = dict(num_points=str(len(x)),point_rate=json.dumps(watts.tolist()),
                                  point_x=json.dumps(x[:,0].tolist()),point_z=json.dumps(x[:,-1].tolist()))
        if wet.ndims == 3:
            cfg['heat_source']['point_y'] = json.dumps(x[:,1].tolist())
        cfg['mat'].update(cohesion0='[1e9]',cohesion1='[1e9]')
        cfg['bc'].update(vbc_val_z1='0',hbc_x0='0',hbc_x1='0',hbc_val_x0='0',hbc_val_x1='0')
        cfg['sim'].update(is_restarting='true',restarting_from_modelname=wet.modelname,
                          restarting_from_frame='40',max_steps='60')
        sealed = run_model(exe,folder,cfg,'sealed',timeout=timeout)
        capacity = wet.read_field(40,'solid heat capacity') + 4180*initial
        for f,t in zip(sealed.frames,sealed.time):
            mass = sealed.read_field(f,'fluid mass') + sealed.read_field(f,'hydraulic split buffer')
            np.testing.assert_allclose(mass,initial,rtol=3e-12,atol=1e-14)
            np.testing.assert_allclose(sealed.read_field(f,'temperature'),
                                       273.+watts*(t-sealed.time[0])/capacity,atol=2e-8,rtol=0)
        rise = sealed.read_field(60,'pore pressure')-8000.
        # Independent sealed tangent at fixed strain. For spherical voids,
        # dphi=(alpha-phi)*(dp/Ks-alpha_s*dT). Differentiate rho*phi
        # at fixed mass, neglecting the second-order change in shear energy.
        phi = wet.read_field(40,'porosity')
        alpha = 1-wet.read_field(40,'drained bulk modulus')/cell_tests.BULK
        chi = (alpha-phi)/phi
        tangent = (2e-4+chi*3e-5)/(1/cell_tests.FLUID+chi/cell_tests.BULK)
        heating = sealed.read_field(60,'temperature')-273.
        np.testing.assert_allclose(rise,tangent.mean()*heating,rtol=2e-4,atol=0)
        cfg['sim'].update(restarting_from_modelname=sealed.modelname,restarting_from_frame='50')
        resumed = run_model(exe,folder,cfg,'resumed',timeout=timeout)
        assert compare_continuation(folder,sealed.modelname,resumed) > 0
        results[method] = dict(pressure_rise_Pa=float(rise.mean()),inlet_heat=float(supplied))
    check_draining_retry(exe, out/'draining-retry', timeout)
    return write_summary(out,results)


def check_empty_cut(exe, folder, initial, timeout):
    # Leaning contacts far from the origin: the last of three rocks in a cut cell gets its share by
    # subtraction, which leaves a rounding residue where the new cell holds none of it.
    folder.mkdir()
    cfg = copy.deepcopy(initial)
    set_column_geometry(folder, cfg, origin=1000.1, lean=.13)
    cfg['mesh'].update(resolution='.28', quality_check_step_interval='20', min_quality='.001',
                       max_boundary_distortion='1', smallest_size='.01', largest_size='1')
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mat']['fluid_bulk_modulus'] = '1e6'
    for speed in ('-.019', '-.0194'):
        cfg['bc'].update(vbc_val_z1=speed)
        cfg['sim'].update(max_steps='300', output_step_interval='20')
        before = run_model(exe, folder, cfg, 'before'+speed, timeout=timeout)
        remeshing = copy.deepcopy(cfg)
        remeshing['bc'].update(hbc_x0='0', hbc_val_x0='0')
        remeshing['mesh'].update(quality_check_step_interval='1', min_quality='.95')
        remeshing['sim'].update(is_restarting='true', restarting_from_modelname=before.modelname,
                                restarting_from_frame=str(before.frames[-1]), max_steps='302', output_step_interval='1')
        mapped = run_model(exe, folder, remeshing, 'mapped'+speed, timeout=timeout)
        old, new = (m.read_field(m.frames[-1], 'connectivity') for m in (before, mapped))
        assert len(old) != len(new)     # it remeshed
        shares = mapped.read_field(mapped.frames[-1], 'material volume fractions')
        assert not np.any((shares > 0) & (shares <= 1e-12)), shares[(shares > 0) & (shares <= 1e-12)]


def check_column_connectivity(exe, out, timeout, cfg, check_frame, result):
    for name, connected in (('blocked', False), ('connected', True)):
        folder = out/name
        folder.mkdir()
        case = copy.deepcopy(cfg)
        case['sim']['max_steps'] = '360'
        kref = 1.40625e-5
        case['mat']['hydraulic_perm'] = repr([1e-9, kref if connected else 0., kref])
        m = run_model(exe, folder, case, 'opening', timeout=timeout)
        x, conn = (m.read_field(0, key) for key in ('coordinate', 'connectivity'))
        interior = x[:,0] > .5
        intact = x[conn,0].mean(axis=1) > .5
        start = m.frames[-1]
        check_frame(m, start, intact)
        geometry = m.read_field(start, 'structural porosity')[intact]
        k = m.read_field(start, 'permeability')[intact]
        np.testing.assert_allclose(k, kref*(geometry/.2)**3*(.8/(1-geometry))**2, rtol=2e-13)
        initial = m.read_field(start, 'fluid mass')
        received = float(initial[interior].sum())
        assert received > 0 if connected else received == 0
        result[name+'_kg_per_m'] = received
        moving = copy.deepcopy(case)
        if connected:
            # The reservoir stays saturated. Neither its retention law nor
            # a law on a material absent from the mesh can block the front.
            moving['mat'].update(pore_saturation_option='[3,0,0]', pore_saturation_alpha='[1e-5]')
            unused = copy.deepcopy(moving)
            unused['ic']['porosity_by_mattype'] = '[.2,0,0,.2]'
            unused['mat'].update(num_materials='4', biot_coeff='[1,0,0,1]',
                                 hydraulic_perm=repr([1e-9,kref,kref,1e-9]),
                                 pore_saturation_option='[0,0,0,3]')
            for label, trial in (('retention', moving), ('unused', unused)):
                other = run_model(exe, folder, trial, label, timeout=timeout)
                for field in ('fluid mass', 'pore pressure', 'stress', 'created pore saturation'):
                    np.testing.assert_allclose(other.read_field(start, field), m.read_field(start, field),
                                               rtol=2e-11, atol=1e-11)
                np.testing.assert_array_equal(other.read_field(start, 'relative permeability')[intact], k > 0)
        result[name+'_remap_relative_error'] = check_opening_remap(
            exe, folder/'moving', moving, timeout, connected)
        if not connected:
            # Here a new element only touches an old one of another rock, with an overlap of rounding
            # size. Neither its rock nor its created pores may cross.
            for speed, size in (('-.016', '.2'), ('-.022', '.25')):
                touching = copy.deepcopy(moving)
                touching['bc']['vbc_val_z1'] = speed
                touching['mesh']['resolution'] = size
                check_opening_remap(exe, folder/f'touching{speed}', touching, timeout, connected)
        if connected:
            partial_samples = 0
            for frame in m.frames:
                filling = m.read_field(frame, 'created pore saturation')
                assert np.all((0 <= filling) & (filling <= 1))
                partial = (0 < filling) & (filling < 1)
                if partial.any():
                    partial_samples += int(partial.sum())
                    np.testing.assert_array_equal(m.read_field(frame, 'pore pressure')[partial], 0.)
            assert partial_samples > 0
            result['partial_samples'] = partial_samples
            check_empty_cut(exe, folder/'far', moving, timeout)

            mixed_stress = copy.deepcopy(case)
            mixed_stress['control']['is_using_mixed_stress'] = 'true'
            smoothed = run_model(exe, folder, mixed_stress, 'smoothed', timeout=timeout)
            inflow = smoothed.read_field(start, 'fluid mass')[interior].sum()
            assert inflow > .5*received
            result['mixed_stress_kg_per_m'] = float(inflow)
        case['sim'].update(is_restarting='true', restarting_from_modelname=m.modelname,
                           restarting_from_frame=str(m.frames[len(m.frames)//2]))
        resumed = run_model(exe, folder, case, 'resumed', timeout=timeout)
        assert compare_continuation(folder, m.modelname, resumed) > 0

        # Keep compressing with a contractive plastic flow rule and seal
        # the exterior. The wet column must sustain pressure as it compacts.
        case['sim'].update(restarting_from_frame=str(start), max_steps='420')
        case['bc'].update(hbc_x0='0', hbc_val_x0='0')
        angles = '[10,-5,-5]' if connected else '[10,-25,-25]'
        case['mat'].update(dilation_angle0=angles, dilation_angle1=angles)
        close = run_model(exe, folder, case, 'compact', timeout=timeout)
        for f in close.frames[1:]:
            check_frame(close, f, intact)
            mass = close.read_field(f, 'fluid mass')
            assert np.min(mass) >= 0
            np.testing.assert_allclose(mass.sum(), initial.sum(), rtol=3e-12)
        final = close.read_field(f, 'structural porosity')[intact]
        assert final.mean() < geometry.mean()
        if connected:
            pressure = close.read_field(f, 'pore pressure')[interior]
            assert pressure.max() > m.read_field(start, 'pore pressure')[interior].max()
            result['compression_maximum_Pa'] = float(pressure.max())
        else:
            np.testing.assert_array_equal(mass[interior], 0.)
            # A dry contracting pore loses volume continuously and stays
            # positive at finite strain. No water crosses the barrier.
            opened = geometry > 0
            assert opened.any() and np.all(final[opened] > 0)
            assert np.any(final[opened] < geometry[opened])


def check_filled_elastic_response(exe, out, timeout, cfg, result, supplied):
    # Hold the plastic history fixed and seal each node. The elastic part
    # of the volume change must still pressurize the filled pores.
    elastic = copy.deepcopy(cfg)
    elastic['sim'].update(is_restarting='true', restarting_from_modelname=supplied.modelname,
                          restarting_from_frame=str(supplied.frames[-1]), max_steps='130')
    elastic['mat'].update(hydraulic_perm='[0]', cohesion0='[1e9]', cohesion1='[1e9]')
    elastic['bc'].update(hbc_x0='0', hbc_val_x0='0')
    cycle = run_model(exe, out, elastic, 'elastic', timeout=timeout)
    first, last = cycle.frames[0], cycle.frames[-1]
    np.testing.assert_array_equal(cycle.read_field(last, 'structural porosity'),
                                  cycle.read_field(first, 'structural porosity'))
    np.testing.assert_allclose(cycle.read_field(last, 'fluid mass'), cycle.read_field(first, 'fluid mass'),
                               rtol=3e-12, atol=1e-13)
    full = cycle.read_field(first, 'created pore saturation') == 1
    rise = (cycle.read_field(last, 'pore pressure')-cycle.read_field(first, 'pore pressure'))[full]
    assert full.any() and rise.max() > 0
    result['elastic_pressure_rise_Pa'] = float(rise.max())

    # Extension of a filled, isolated pore must allow negative gauge
    # pressure, even though new empty pores in the same mesh admit gas.
    elastic['bc']['vbc_val_z1'] = '.02'
    elastic['sim']['max_steps'] = '160'
    extension = run_model(exe, out, elastic, 'extension', timeout=timeout)
    last = extension.frames[-1]
    np.testing.assert_allclose(extension.read_field(last, 'fluid mass'),
                               extension.read_field(first, 'fluid mass'), rtol=3e-12, atol=1e-13)
    np.testing.assert_array_equal(extension.read_field(last, 'created pore saturation')[full], 1.)
    minimum = float(extension.read_field(last, 'pore pressure')[full].min())
    assert minimum < 0
    result['elastic_minimum_Pa'] = minimum


def check_isolated_pressure(exe, out, timeout, cfg, result):
    sealed = copy.deepcopy(cfg)
    sealed['mat'].update(rheology_type='elastic', biot_coeff='[.6,0,0]')
    sealed['bc'].update(hbc_x0='0', vbc_val_z1='.02')
    for remote in (0., 1e-9):
        sealed['mat']['hydraulic_perm'] = repr([1e-9, 0., remote])
        m = run_model(exe, out, sealed, 'isolated-'+str(remote), timeout=timeout)
        p = m.read_field(m.frames[-1], 'pore pressure')
        if remote == 0:
            assert p.min() < 0
            original = p
        else:
            np.testing.assert_array_equal(p, original)
    result['isolated_minimum_Pa'] = float(p.min())


def check_mixed_contact(exe, out, timeout, cfg, result):
    # A material contact cuts across the triangles. Only the existing
    # porous share contributes (b-alpha)*eps_p to plastic pore content.
    mixed = copy.deepcopy(cfg)
    mixed['sim'].update(max_steps='60', output_step_interval='1')
    mixed['ic'].update(mattype_option='1', num_mattype_layers='2',
                       layer_mattypes='[0,1]', mattype_layer_depths='[.4]')
    mixed['mat'].update(hydraulic_perm='[0]', biot_coeff='[.6,0,0]')
    mixed['bc'].update(hbc_x0='0', hbc_val_x0='0')
    m = run_model(exe, out, mixed, 'contact', timeout=timeout)
    phi0 = m.read_field(0, 'structural porosity')
    fraction = phi0/.2
    geometry = m.read_field(m.frames[-1], 'structural porosity')
    eps_p = np.log((1-phi0)/(1-geometry))
    contact = (fraction > 0) & (fraction < 1) & (eps_p > 1e-6)
    assert np.any(contact)
    extra = m.read_field(m.frames[-1], 'plastic pore content')
    # Only the existing constituent contributes (b-alpha) to extra
    # content. Use its independent strain path at the start of each step.
    host = Cell(alpha=.6,phi0=.2,grain_bulk=5e7,fluid_bulk=1e6)
    expected = np.zeros_like(extra)
    for before, after in zip(m.frames,m.frames[1:]):
        _, k, _ = host.frame(m.read_field(before,'pore strain'))
        dplastic = np.log((1-m.read_field(before,'structural porosity')) /
                          (1-m.read_field(after,'structural porosity')))
        expected += fraction*k/host.grain_bulk*dplastic
    np.testing.assert_allclose(extra[contact], expected[contact], atol=1e-14)
    result['mixed_elements'] = int(contact.sum())

    # Without yield, the intact share contributes no pressure load. Check
    # both signs with the same fractions used by the mass balance.
    mixed['mat']['rheology_type'] = 'elastic'
    mixed['control']['porosity_evolution_option'] = '1'
    for name, speed in (('compression', '-.02'), ('extension', '.02')):
        mixed['bc']['vbc_val_z1'] = speed
        m = run_model(exe, out, mixed, 'contact_'+name, timeout=timeout)
        last = m.frames[-1]
        conn = m.read_field(0, 'connectivity')
        stress = (m.read_field(last, 'stress')-m.read_field(0, 'stress'))[:, :2]
        # Integrate the mean tangent independently with Gauss-Legendre
        # quadrature. For this contact, both constituents have the same
        # reference K and G. Integrate the effective DEM shear law in phi.
        nodes, weights = np.polynomial.legendre.leggauss(4)
        dev = np.zeros((len(conn),3))
        mean = np.zeros(len(conn))
        ks = 2e7/(1-.6*fraction)
        paths = {}
        for w in np.unique(fraction):
            if w == 0: continue
            cell = Cell(alpha=.6*w,phi0=.2*w,grain_bulk=2e7/(1-.6*w),shear=1e7)
            limit = cell.path[2]
            def dem(phi, moduli, limit=limit):
                return -moduli*np.array(spherical_factors(*moduli))/(limit-phi)
            paths[w] = (limit, solve_ivp(dem,(.2*w,.2*w+np.sign(float(speed))*.1*w),
                [2e7,1e7],method='DOP853',rtol=3e-14,atol=1e-9,dense_output=True).sol)

        def shear_terms(x):
            pore = fraction*host.frame(x)[0]
            shear = np.full(len(x),1e7)
            slope = np.zeros(len(x))
            for w,(limit,path) in paths.items():
                mask = fraction == w
                k,g = path(pore[mask])
                shear[mask] = g
                slope[mask] = -g*spherical_factors(k,g)[1]/(limit-pore[mask])
            q = (dev**2).sum(axis=1)+dev[:,2]**2+(dev[:,0]+dev[:,1])**2
            return shear,(shear+(1-pore)*slope)*q

        points = m.read_field(0,'coordinate')[conn]
        inv = np.linalg.inv(points[:,1:]-points[:,:1])
        dt = float(mixed['control']['fixed_dt'])
        for before, after in zip(m.frames,m.frames[1:]):
            x, y = (m.read_field(f,'pore strain') for f in (before,after))
            dp = (m.read_field(after,'pore pressure')-m.read_field(before,'pore pressure'))[conn].mean(axis=1)
            _, k, _ = host.frame(x+.5*(nodes[:,None]+1)*(y-x))
            alpha = .5*weights @ (fraction*(1-k/host.grain_bulk))
            kd = ks*(1-alpha)
            _, start = shear_terms(x)
            de = m.read_field(after,'strain-rate')*dt
            dev += de
            dev[:,:2] -= de[:,:2].sum(axis=1)[:,None]/3
            shear, end = shear_terms(y)
            mean += kd*(y-x-dp/ks)-alpha*dp+end-start
            velocity = m.read_field(after,'velocity')[conn]
            grad = inv @ (velocity[:,1:]-velocity[:,:1])
            angle = dt*(grad[:,0,1]-grad[:,1,0])/2
            xx,zz,xz = dev.T
            dev += angle[:,None]*np.stack((-2*xz,2*xz,xx-zz),axis=1)
        expected = mean[:,None]+2*shear[:,None]*dev[:,:2]
        np.testing.assert_allclose(stress[contact], expected[contact], atol=2e-8, rtol=1e-12)


def check_reference_permeability(exe, out, timeout, cfg, dry):
    # A permeability reference changes the normalization, not the pore law.
    relative = copy.deepcopy(cfg)
    relative['control']['porosity_evolution_option'] = '1'
    relative['mat'].update(permeability_evolution_option='2', permeability_exponent='[2.5]')
    total = run_model(exe, out, relative, 'total', timeout=timeout)
    last = total.frames[-1]
    phi = total.read_field(last, 'porosity')
    np.testing.assert_allclose(total.read_field(last, 'permeability'), 1e-9*(phi/.2)**2.5, rtol=1e-12)
    np.testing.assert_allclose(phi, dry.read_field(dry.frames[-1], 'porosity'), atol=1e-14)


def dem_frame_check():
    # Integrate the ordinary DEM equations directly in porosity.
    def rate(phi, moduli):
        return -moduli*np.array(spherical_factors(*moduli))/(1-phi)

    path = solve_ivp(rate, (0,.5), [2e7,1e7], method='DOP853', dense_output=True, rtol=3e-14)
    assert path.success

    def check_frame(model, frame, intact):
        phi = model.read_field(frame, 'porosity')[intact]
        kd = model.read_field(frame, 'drained bulk modulus')[intact]
        g = model.read_field(frame, 'drained shear modulus')[intact]
        alpha = model.read_field(frame, 'Biot coefficient')[intact]
        assert phi.max() <= path.t[-1]
        np.testing.assert_allclose([kd,g], path.sol(phi), rtol=1e-13)
        np.testing.assert_allclose(alpha, 1-kd/2e7, rtol=0, atol=1e-14)
        assert np.all(phi >= 0)
        return phi
    return check_frame


def set_column_geometry(out, cfg, origin=0., lean=0.):
    # Three columns. The first is a sealed or pressurized aquifer.
    # The middle column can interrupt flow to the initially intact interior.
    poly = out/'columns.poly'
    def place(x, z):
        return x+origin+(lean*z if 0 < x < 1 else 0), z
    points = [place(x/4., z/4.) for z in range(-4,1) for x in range(5)]
    sides = [(range(5),16), (range(4,25,5),2), (range(20,25),32),
             (range(0,21,5),1), (range(1,22,5),0), (range(2,23,5),0)]
    edges = [(i,j,tag) for nodes,tag in sides for i,j in zip(nodes,nodes[1:])]
    write_poly(poly, points, edges, [(*place(x,-.375),m,.04) for m,x in enumerate((.125,.375,.625))])
    cfg['mesh'].update(meshing_option='90', meshing_elem_shape='0', poly_filename=str(poly),
                       xlength='1', zlength='1', resolution='.25', min_angle='0')
    cfg['ic'].update(mattype_option='0', porosity_by_mattype='[.2,0,0]')
    cfg['mat'].update(num_materials='3', biot_coeff='[1,0,0]')


def pore_cycle_checks(exe, out, timeout=600):
    """Dilate an intact solid, then compare a supplied and a sealed region."""
    out.mkdir()
    cfg = cell_tests.configuration('explicit', 10)
    cfg['sim'].update(max_steps='120', output_step_interval='10')
    cfg['control'].update(fixed_dt='.01', fluid_mass_option='1', porosity_evolution_option='2',
                          is_using_mixed_stress='false')
    cfg['bc'].update(vbc_val_z1='-.02')
    cfg['ic']['porosity_by_mattype'] = '[0]'
    cfg['mat'].update(permeability_evolution_option='1', hydraulic_perm='[1e-9]', biot_coeff='[0]')
    expect_exit(exe, out, 'missing-reference', cfg, 11, message='mat.reference_porosity')
    # Legacy files specify the intact moduli and a permeability-only reference.
    cfg['mat']['permeability_reference_porosity'] = '[0.2]'

    check_frame = dem_frame_check()

    check_remeasured_opening(exe, out/'remeasured', cfg, timeout)
    check_tensile_opening(exe, out, cfg, timeout)
    dry = run_model(exe, out, cfg, 'dry', timeout=timeout)
    for frame in dry.frames:
        phi = check_frame(dry, frame, slice(None))
        np.testing.assert_array_equal(dry.read_field(frame, 'fluid mass'), 0.)
        np.testing.assert_array_equal(dry.read_field(frame, 'pore saturation'), 0.)
        np.testing.assert_array_equal(dry.read_field(frame, 'relative permeability'), phi > 0)
        np.testing.assert_array_equal(dry.read_field(frame, 'pore pressure'), 0.)
    assert phi.max() > 0
    result = dict(dry_opening=float(phi.max()))

    check_reference_permeability(exe, out, timeout, cfg, dry)
    # Supply water to a newly opened face. There are no pre-existing pores.
    cfg['bc'].update(hbc_x0='2', hbc_val_x0='8000')
    supplied = run_model(exe, out, cfg, 'supplied', timeout=timeout)
    water = float(supplied.read_field(supplied.frames[-1], 'fluid mass').sum())
    assert water > 0
    np.testing.assert_array_equal(supplied.read_field(0, 'fluid mass'), 0.)
    result['supplied_mass'] = water
    result['sealed_contraction_Pa'] = check_closure(exe, out/'closure', cfg, timeout)
    result['remap_relative_error'] = check_opening_remap(exe, out/'moving', cfg, timeout)

    check_filled_elastic_response(exe, out, timeout, cfg, result, supplied)
    if dry.ndims == 3:
        # Nearly repeated principal stresses must not stall PT as the
        # tetrahedra deform. Keep the strict cell tolerances through restart.
        warm = copy.deepcopy(cfg)
        warm['control'].update(has_PT='true', PT_max_iter='5000', has_local_time_stepping='false',
                               has_thermal_diffusion='true',
                               has_darcy_heat_advection='true', has_thermal_pressurization='true')
        warm['mat'].update(alpha='[3e-5]', fluid_alpha='.0002', heat_capacity='[1000]',
                           therm_cond='[2]', fluid_heat_capacity='4180')
        warm['ic'].update(temperature_option='4', temperature_background='273',
                          temperature_anomaly_amplitude='0')
        reset_boundaries(warm['bc'], tbc='0')
        result['pt_remap_relative_error'] = check_opening_remap(exe, out/'moving-pt', warm, timeout)
        return write_summary(out, result)

    set_column_geometry(out, cfg)
    check_mixed_contact(exe, out, timeout, cfg, result)

    check_isolated_pressure(exe, out, timeout, cfg, result)

    check_column_connectivity(exe, out, timeout, cfg, check_frame, result)
    return write_summary(out, result)


def lag_checks(exe, out, timeout=600):
    out.mkdir(parents=True,exist_ok=False)
    reference = Cell()
    reports = []
    for steps in (1000,2000,4000):
        folder = out/str(steps);folder.mkdir()
        cfg = configuration()
        cfg['sim'].update(max_steps=str(steps),output_step_interval=str(steps//10))
        cfg['control']['fixed_dt'] = repr(.1/steps)
        cfg['bc']['vbc_val_z1'] = '-.01'
        model = run_model(exe,folder,cfg,'column',timeout=timeout)
        history = []
        for frame,time in zip(model.frames,model.time):
            mass = float(model.read_field(frame,'fluid mass').sum())
            buffer = float(model.read_field(frame,'hydraulic split buffer').sum())
            pressure = float(model.read_field(frame,'pore pressure').mean())
            exact = reference.sealed_pressure(273.,-.01*time)
            assert abs(mass+buffer-reference.initial_mass)<2e-9
            history.append([time,pressure,exact,mass,buffer,reference.initial_mass])
        time,pressure,exact,mass,buffer,total = history[-1]
        error = abs(pressure/exact-1)
        reports.append(dict(steps=steps,dt=.1/steps,pressure_error=error,
                            physical_mass_defect_kg=mass-total,numerical_buffer_kg=buffer))
        np.savetxt(folder/'history.csv',history,delimiter=',',comments='',
                   header='time_s,p_Pa,exact_p_Pa,M_kg,R_kg,initial_M_kg')
    errors = [row['pressure_error'] for row in reports]
    assert all(1.8<errors[i]/errors[i+1]<2.2 for i in range(len(errors)-1)),errors
    assert errors[-1]<.005,errors
    return write_summary(out,dict(passed=True,cases=reports,
        scope='First-order fixed-stress splitting error; exact budget is M+R, not physical M alone'))


def retention_column(exe, out, option, law, pressure, timeout):
    """Confined 1 m column with uniform suction, free top and fixed base."""
    out.mkdir()
    cfg = configuration()
    cfg['sim'].update(max_steps='1',output_step_interval='1',has_marker_output='true')
    cfg['control'].update(fixed_dt='.01',has_PT='true')
    cfg['ic'].update(porosity_by_mattype='[.2]',pore_pressure_option='2',pore_pressure_value='0')
    cfg['mat'].update(bulk_modulus='[1.8e7]',shear_modulus='[1.35e7]',biot_coeff='[.64]',
                      bulk_modulus_s='[5e7]',fluid_bulk_modulus='1e6',hydraulic_perm='[0]',
                      pore_saturation_option=str([option]),pore_saturation_alpha=str([law.alpha]),
                      pore_saturation_n=str([law.n]),pore_saturation_residual=str([law.sr]))
    reset_boundaries(cfg['bc'], hbc='0')
    cfg['bc'].update(hbc_x0='2',hbc_x1='2',vbc_z1='0',stress_bc_z1='0')
    seed = run_model(exe,out,cfg,'seed',timeout=timeout)
    cfg['sim'].update(is_restarting='true',restarting_from_modelname=seed.modelname,
                      restarting_from_frame='1',max_steps='4')
    cfg['bc'].update(hbc_val_x0=str(pressure),hbc_val_x1=str(pressure))
    model = run_model(exe,out,cfg,'drain',timeout=timeout)
    cell = Cell(alpha=.64,phi0=.2,grain_bulk=5e7,shear=1.35e7,fluid_bulk=1e6)
    load = retention_pressure(law,pressure)
    def stress(eps):
        return cell.axial_stress(cell.axial_coordinate(eps,load),eps,load)
    expected = brentq(stress,-.01,.01,xtol=1e-17)
    return model,cell,load,expected


def check_retention_column(exe, out, timeout):
    # Integrate S(p) independently across air entry. In the fixed unit
    # cell the settlement in the small-strain convention is -epsilon_zz.
    for option,name,n,p in ((1,'van_genuchten',1.6,-7500.), (1,'van_genuchten',2.4,-2500.),
                            (2,'brooks_corey',1.,-7500.), (3,'gardner',2.,-7500.)):
        law = SaturationLaw(name,2e-4,n,.1)
        m,cell,load,eps = retention_column(exe,out/f'{name}-{n}',option,law,p,timeout)
        end = m.frames[-1]
        np.testing.assert_allclose(m.read_field(end,'pore pressure'),p,rtol=0,atol=1e-8)
        np.testing.assert_allclose(m.read_field(end,'strain')[:,m.ndims-1],eps,rtol=0,atol=1e-12)
        phi = cell.frame(cell.axial_coordinate(eps,load))[0]
        np.testing.assert_allclose(m.read_field(end,'porosity'),phi,rtol=0,atol=1e-12)
        mass = np.exp(eps)*cell.density(p,273.)*phi*law.sat(p)
        np.testing.assert_allclose(m.read_field(end,'fluid mass').sum(),mass,rtol=3e-12)


def unsaturated_checks(exe, out, timeout=600):
    """Compress a sealed cell through air entry with an independent mass root."""
    out.mkdir()
    cell = Cell()
    alpha, sr, initial_permeability = 2e-4, .1, 1e-15
    check_retention_column(exe,out,timeout)
    cases = []
    for option, law, initial, pt in (
        (1, 'van_genuchten', -200., True),
        (2, 'brooks_corey', -5005., False),
        (3, 'gardner', -5., True),
    ):
        retention = SaturationLaw(law, alpha, 2., sr)
        folder = out/law
        folder.mkdir()
        cfg = configuration()
        cfg['sim'].update(max_steps='12', output_step_interval='1', has_marker_output='true')
        cfg['control'].update(has_PT=str(pt).lower(), is_quasi_static='true', fixed_dt='.01')
        cfg['bc']['vbc_val_z1'] = '-.01'
        reset_boundaries(cfg['bc'], hbc='0')
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(initial))
        cfg['mat'].update(pore_saturation_option=repr([option]), pore_saturation_n='[2]',
                          pore_saturation_alpha=repr([alpha]), pore_saturation_residual=repr([sr]),
                          permeability_evolution_option='1', hydraulic_perm=repr([initial_permeability]))
        model = run_model(exe, folder, cfg, 'column', timeout=timeout)
        elastic_stress = 0.
        initial_stress = model.read_field(0,'stress')[:,model.ndims-1]
        previous_pressure, previous_strain = initial, 0.
        initial_load = previous_load = retention_pressure(retention,initial)
        x = trial = 0.
        def pore_state(p, strain):
            phi = cell.frame(trial+(retention_pressure(retention,p)-previous_load)/cell.grain_bulk)[0]
            saturation = retention.sat(p)
            return phi, saturation, np.exp(strain)*cell.density(p,273.)*phi*saturation

        initial_mass = pore_state(initial,0.)[2]
        max_pressure_error = max_mass_error = 0.
        history = []
        for frame,time in zip(model.frames,model.time):
            strain = -.01*time
            trial = cell.axial_coordinate(strain,previous_load-initial_load)
            lag = (np.exp(previous_strain)*cell.density(previous_pressure,273.)*cell.lag(model.ndims,x)
                   if pt else 0.)
            reference = brentq(lambda p: pore_state(p,strain)[2]+lag*(p-previous_pressure)-initial_mass,
                               initial-1e4, initial+1e6, xtol=1e-10)
            phi, saturation, mass = pore_state(reference,strain)
            pressure = model.read_field(frame,'pore pressure')
            stored = model.read_field(frame,'fluid mass').sum()
            buffer = model.read_field(frame,'hydraulic split buffer').sum()
            max_pressure_error = max(max_pressure_error,float(np.max(abs(pressure-reference))))
            max_mass_error = max(max_mass_error,abs((stored+buffer)/initial_mass-1))
            np.testing.assert_allclose(model.read_field(frame,'porosity'),phi,rtol=0,atol=3e-13)
            np.testing.assert_allclose(model.read_field(frame,'pore saturation'),saturation,rtol=0,atol=3e-12)
            porosity_ratio = phi/cell.phi0
            permeability = initial_permeability*porosity_ratio**3*((1-cell.phi0)/(1-phi))**2
            np.testing.assert_allclose(model.read_field(frame,'permeability'),permeability,rtol=3e-11)
            np.testing.assert_allclose(stored,mass,rtol=3e-12)
            load = retention_pressure(retention,reference)-previous_load
            end = trial+load/cell.grain_bulk
            kd = quad(lambda u: cell.frame(x+u*(end-x))[1],0,1)[0]
            elastic_stress += kd*(trial-x) - (1-kd/cell.grain_bulk)*load
            stress = initial_stress + elastic_stress + cell.axial_shear(end,strain)[1]
            np.testing.assert_allclose(model.read_field(frame,'stress')[:,model.ndims-1],
                                       stress,rtol=0,atol=1e-5)
            x = end
            history.append((time,float(pressure.mean()),reference,
                            float(model.read_field(frame,'pore saturation').mean()),saturation))
            previous_pressure, previous_strain = reference, strain
            previous_load = retention_pressure(retention,reference)
        assert initial < retention.p_sat < previous_pressure and len(model.frames) == 13
        assert max_pressure_error < 1e-5 and max_mass_error < 3e-12,(max_pressure_error,max_mass_error)
        cfg['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                          restarting_from_frame='6')
        resumed = run_model(exe, folder, cfg, 'resumed', timeout=timeout)
        count = compare_continuation(folder,model.modelname,resumed)
        np.savetxt(folder/'history.csv',history,delimiter=',',comments='',
                   header='time_s,pressure_Pa,reference_pressure_Pa,saturation,reference_saturation')
        cases.append(dict(law=law,initial_pressure_Pa=initial,final_pressure_Pa=previous_pressure,
                          max_pressure_error_Pa=max_pressure_error,relative_mass_error=max_mass_error,
                          exact_restart_payloads=count))
        print('PASS',law,max_pressure_error,max_mass_error,flush=True)
    return write_summary(out,dict(passed=True,cases=cases))


def check_mixed_checkpoint(exe, out, cfg, model, old_strain, old_cell_mass, timeout):
    """Recover an inventory assembled with constituent-specific pore volumes."""
    frame = model.frames[1]
    cells = model.read_field(frame, 'connectivity')
    saved = np.zeros(len(model.read_field(frame, 'coordinate')))
    np.add.at(saved, cells, old_cell_mass[:,None]/cells.shape[1])
    assert not np.allclose(saved, model.read_field(frame, 'fluid mass'), rtol=1e-10, atol=0)
    checkpoint = out/f'mixed.save.{frame:06d}'
    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                          restarting_from_frame=str(frame))
    # Invalid input must fail before any pressure correction.
    invalid = saved.copy()
    invalid[0] = -saved[0]
    import h5py
    with h5py.File(str(checkpoint) + '.vtkhdf', 'r+') as stream:
        stream.attrs.modify('restart_revision', 2)
    edit_checkpoint(checkpoint, drop=['mixture version'], replace={
        'pore closure version': 1, 'pore strain': old_strain, 'fluid mass': invalid})
    expect_exit(exe, out, 'invalid-mass', restart, 22, timeout=timeout,
                message='Invalid saved water state')

    edit_checkpoint(checkpoint, replace={'fluid mass': saved})
    restored = run_model(exe, out, restart, 'restored', timeout=timeout)
    np.testing.assert_allclose(restored.read_field(frame, 'fluid mass'), saved, rtol=2e-12, atol=0)
    for field in ('hydraulic split buffer', 'temperature', 'solid heat capacity', 'stress'):
        np.testing.assert_array_equal(restored.read_field(frame, field), model.read_field(frame, field))
    pressure = restored.read_field(frame, 'pore pressure')
    assert np.any(pressure != -5000.)
    pending = restored.read_field(frame, 'pending pore pressure increment')
    np.testing.assert_allclose(pressure+pending, -5000., rtol=0, atol=1e-10)
    # The reservoir acts during the first physical step, after conversion.
    last = restored.frames[-1]
    np.testing.assert_array_equal(restored.read_field(last, 'pore pressure'), -5000.)
    exchange = restored.read_field(last, 'fluid mass balance')[3]
    change = restored.read_field(last, 'fluid mass').sum() - saved.sum()
    np.testing.assert_allclose(change, exchange, rtol=0, atol=2e-12*saved.sum())
    restart['sim']['restarting_from_modelname'] = restored.modelname
    resumed = run_model(exe, out, restart, 'resumed', timeout=timeout)
    assert compare_continuation(out, restored.modelname, resumed) > 0


def check_mixed_retention(exe, out, timeout):
    """Two spherical frames at fixed suction, with different retention and permeability laws."""
    cfg = configuration()
    cfg['sim'].update(max_steps='2', output_step_interval='1', has_marker_output='true')
    cfg['markers'] = dict(markers_per_element='64', random_seed='1')
    cfg['control'].update(has_PT='false', fixed_dt='.01')
    reset_boundaries(cfg['bc'], hbc='0')
    cfg['bc'].update(hbc_x0='2',hbc_val_x0='-5000',hbc_x1='2',hbc_val_x1='-5000',vbc_val_z1='-.01')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='-5000', porosity_by_mattype='[.2]',
                     mattype_option='1', num_mattype_layers='2', layer_mattypes='[0,1]', mattype_layer_depths='[.5]')
    cfg['mat'].update(num_materials='2', bulk_modulus_s='[5e7]', bulk_modulus='[3.2e7,1.8e7]',
                      shear_modulus='[2.4e7,1.35e7]', biot_coeff='[.36,.64]',
                      permeability_evolution_option='2', permeability_exponent='[2,3]',
                      permeability_reference_porosity='[.1,.2]', hydraulic_perm='[1e-15]',
                      pore_saturation_option='[3,3]', pore_saturation_alpha='[1e-4,3e-4]',
                      pore_saturation_residual='[.1,.2]')
    model = run_model(exe,out,cfg,'mixed',timeout=timeout)
    markers = model.read_field(0,'markerset.mattype').astype(int)
    elements = model.read_field(0,'markerset.elem').astype(int)
    counts = np.bincount(2*elements+markers, minlength=2*len(model.read_field(0,'connectivity'))).reshape(-1,2)
    assert (counts > 0).all(axis=1).any()
    w = counts/counts.sum(axis=1,keepdims=True)
    volume = simplex_volumes(model.read_field(0,'coordinate'),model.read_field(0,'connectivity'))
    limit = np.array([1.,.5])
    cap = limit*(2-limit)
    se = np.exp(-5000*np.array([1e-4,3e-4]))
    sat = se+(1-se)*np.array([.1,.2])
    def pores(x):
        return cap/(1+(cap/.2-1)*np.exp(-(2/limit-1)*x))

    kd0,g0,a0 = spherical_mixture(w,[3.2e7,1.8e7],[2.4e7,1.35e7],[.36,.64])
    # Gs/Ks=3/4 gives analytic DEM shear and a logistic phase law.
    np.testing.assert_allclose(g0,.75*kd0,rtol=1e-13)
    rigidity = .2/(1-np.sqrt(kd0/5e7))
    scale = (a0-.2)/(w@[.16,.44])
    def response(x):
        phase_phi = pores((scale*x)[:,None])
        phase_a = 1-(1-phase_phi/limit)**2
        u = np.sum(w*phase_phi,axis=1)
        a = u+scale*np.sum(w*(phase_a-phase_phi),axis=1)
        return u,a

    for frame,time in zip(model.frames,model.time):
        np.testing.assert_array_equal(model.read_field(frame,'pore pressure'), -5000.)
        strain = -.01*time
        def residual(x):
            pore,_ = response(x)
            slope = -2*3.75e7*(1-pore/rigidity)/rigidity
            return x+slope*(2/3)*strain**2/5e7-strain
        x = root(residual,np.full(len(w),strain)).x
        np.testing.assert_allclose(residual(x),0,atol=1e-14)
        pore,a = response(x)
        shares = w*pore[:,None]
        k = 1e-15*(pore[:,None]/[.1,.2])**[2,3]
        resistance = (w/k).sum(axis=1)
        kr = resistance/(w/(k*se)).sum(axis=1)
        mass = (volume @ (shares@sat))*1000*np.exp(-.01*time-5000/1e8)
        np.testing.assert_allclose(model.read_field(frame,'fluid mass').sum(),mass,rtol=2e-12)
        # A common grain modulus gives the unjacketed identity even
        # where the two calibrated frames have different pore fractions.
        bulk = 5e7*(1-a)
        np.testing.assert_allclose(model.read_field(frame,'drained shear modulus'),
                                   3.75e7*(1-pore/rigidity)**2,rtol=2e-12)
        np.testing.assert_allclose(model.read_field(frame,'drained bulk modulus'),bulk,rtol=2e-12)
        np.testing.assert_allclose(model.read_field(frame,'Biot coefficient'),1-bulk/5e7,atol=2e-12)
        for field,target in [('porosity',pore), ('pore saturation',(shares@sat)/pore),
                             ('effective pore saturation',(shares@se)/pore),
                             ('permeability',1/resistance), ('relative permeability',kr)]:
            np.testing.assert_allclose(model.read_field(frame,field),target,rtol=2e-12,atol=0,err_msg=field)

    # The unscaled strain law integrates the water in each constituent
    # before averaging. All corners are at the same imposed suction.
    old_strain = scale*model.read_field(model.frames[1], 'pore strain')
    occupied = (w*pores(old_strain[:,None]))@sat
    old_cell_mass = volume*occupied*1000*np.exp(-.01*model.time[1]-5000/1e8)
    check_mixed_checkpoint(exe, out, cfg, model, old_strain, old_cell_mass, timeout)

    # Change the constituent pore fractions at zero strain. Then perturb
    # suction and axial strain separately about the same checkpoint.
    cfg['ic']['pore_pressure_value'] = '500000'
    cfg['bc'].update(vbc_val_z1='0',hbc_val_x0='500000',hbc_val_x1='500000')
    cfg['sim']['max_steps'] = '1'
    seed = run_model(exe,out,cfg,'initial-load',timeout=timeout)
    cfg['sim'].update(is_restarting='true',restarting_from_modelname=seed.modelname,
                      restarting_from_frame='1',max_steps='2')
    cfg['bc'].update(hbc_val_x0='-5000',hbc_val_x1='-5000')
    base = run_model(exe,out,cfg,'suction',timeout=timeout)
    cfg['sim'].update(restarting_from_modelname=base.modelname,restarting_from_frame='2',max_steps='3')
    x = base.read_field(2,'pore strain')
    assert np.all(x < 0)
    _,a = response(x)
    target = a*(w@sat)
    def perturb(label,dp,eps):
        p = str(-5000+dp)
        cfg['bc'].update(hbc_val_x0=p,hbc_val_x1=p,vbc_val_z1=str(eps/.01))
        return run_model(exe,out,cfg,label,timeout=timeout)
    dp,h = .05,1e-6
    loads = [perturb(f'load-{s}',s*dp,0).read_field(3,'stress')[:,model.ndims-1] for s in (-1,1)]
    water = [perturb(f'volume-{s}',0,s*h).read_field(3,'fluid mass').sum() for s in (-1,1)]
    np.testing.assert_allclose((loads[0]-loads[1])/(2*dp),target,rtol=0,atol=1e-8)
    np.testing.assert_allclose((water[1]-water[0])/(2*h*1000*np.exp(-5000/1e8)),
                               volume@target,rtol=0,atol=1e-8)


def unsaturated_flux_check(exe, out, timeout=600):
    """Compare one isothermal flow step with independently assembled Darcy mass fluxes."""
    out.mkdir()
    cfg = configuration()
    check_mixed_retention(exe, out, timeout)
    dt, permeability = 1e-4, 1e-10
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    cfg['mesh'].update(resolution='.5', smallest_size='.5', largest_size='.5')
    cfg['control'].update(has_PT='false', is_quasi_static='true', fixed_dt=repr(dt))
    reset_boundaries(cfg['bc'], hbc='0')
    cfg['bc'].update(hbc_x0='2', hbc_val_x0='-6000', hbc_x1='2', hbc_val_x1='-1000')
    cfg['ic']['pore_pressure_option'] = '1'
    cfg['mat'].update(hydraulic_perm=repr([permeability]), fluid_visc='.001',
                      pore_saturation_option='[1]', pore_saturation_alpha='[2e-4]',
                      pore_saturation_n='[2]', pore_saturation_residual='[.1]')
    model = run_model(exe,out,cfg,'column',timeout=timeout)
    reference = Transport(model,permeability)
    retention = SaturationLaw('van_genuchten',2e-4,2.,.1)
    _, flux = reference.darcy_fluxes(reference.p0,reference.t0,retention)
    rate = reference.scatter(-flux.sum(axis=2))
    initial = model.read_field(0,'fluid mass')
    actual = model.read_field(1,'fluid mass')
    free = ~reference.fixed
    assert np.max(abs(rate[free]))*dt > 1e-6
    np.testing.assert_allclose(actual[free],(initial+dt*rate)[free],atol=2e-10,rtol=0)
    reaction = np.sum((actual-initial-dt*rate)[reference.fixed])
    np.testing.assert_allclose(actual.sum()-initial.sum(),reaction,atol=2e-10,rtol=0)
    return write_summary(out,dict(passed=True,maximum_nodal_mass_error_kg=
                                  float(np.max(abs(actual[free]-(initial+dt*rate)[free])))))


def shear_checks(exe, out, timeout=600):
    import plastic_heat as plastic
    out.mkdir(parents=True,exist_ok=False)
    seed = out/'seed';seed.mkdir()
    initial = configuration();initial['sim']['max_steps']='0'
    dimensions = run_model(exe,seed,initial,'column',timeout=timeout).ndims
    cfg = plastic.configuration(dimensions,'pt1',.0025,40)
    # The grain modulus follows from biot_coeff and the drained bulk modulus.
    cfg['mat'].pop('bulk_modulus_s',None)
    cfg['control'].update(has_hydraulic_diffusion='true',fluid_mass_option='1',
                          has_thermal_diffusion='true',has_darcy_heat_advection='true',
                          has_thermal_pressurization='true',has_poroelastic_pressure_feedback='true')
    cfg['ic']['porosity_by_mattype'] = '[.25]'
    cfg['control']['porosity_evolution_option'] = '1'
    cfg['mat'].update(hydraulic_perm='[0]',
                      fluid_rho0='1000',fluid_heat_capacity='4180')
    model = plastic.run(exe,out,cfg,timeout=timeout)
    def inspect(model, initial_energy=None):
        records = []
        for frame,time in zip(model.frames,model.time):
            mass = model.read_field(frame,'fluid mass')
            temperature = model.read_field(frame,'temperature')
            buffer = model.read_field(frame,'hydraulic split buffer')
            energy = float(np.sum((model.read_field(frame,'solid heat capacity')+4180*(mass+buffer))*temperature))
            if initial_energy is None:initial_energy=energy
            expected = float(plastic.work(time))
            assert abs(energy-initial_energy-expected)<3e-5
            assert np.max(abs(model.read_field(frame,'pore pressure')))<1e-4
            assert np.max(abs(model.read_field(frame,'pending shear heat')))==0
            records.append([time,energy-initial_energy,expected])
        return records,initial_energy
    history,initial_energy = inspect(model)
    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true',restarting_from_modelname=model.modelname,
                          restarting_from_frame='20',max_steps='40')
    resumed = plastic.run(exe,out,restart,'resumed',timeout=timeout)
    exact = compare_continuation(out,model.modelname,resumed)
    restart['control']['fixed_dt'] = '.005'
    restart['sim']['max_steps'] = '30'
    changed = plastic.run(exe,out,restart,'changed',timeout=timeout)
    inspect(changed,initial_energy)
    np.savetxt(out/'history.csv',history,delimiter=',',comments='',header='time_s,stored_heat_J,plastic_work_J')
    return write_summary(out,dict(passed=True,exact_restart_payloads=exact,changed_dt_pass=True))


def transport_checks(exe, out, timeout=600):
    out.mkdir(parents=True,exist_ok=False)
    seed = out/'seed';seed.mkdir()
    cfg = configuration();cfg['sim']['max_steps']='0'
    dim = int(run_model(exe,seed,cfg,'column',timeout=timeout).ndims)
    permeability = 1e-10
    def setup(dt, hot, balanced=0.):
        cfg = configuration()
        cfg['sim'].update(max_steps='1',output_step_interval='1')
        cfg['mesh'].update(resolution='.5',smallest_size='.5',largest_size='.5')
        cfg['control'].update(fixed_dt=repr(dt),has_local_time_stepping='false',
                              has_thermal_diffusion='true',
                              has_darcy_heat_advection='true',has_thermal_pressurization='true')
        cfg['bc'].update(hbc_x0='2',hbc_val_x0='20000',hbc_x1='2',hbc_val_x1='80000')
        cfg['ic'].update(pore_pressure_option='2',pore_pressure_value='50000',temperature_background='298',
                         temperature_anomaly_amplitude='10',temperature_anomaly_xcenter='.5',temperature_anomaly_ycenter='.5',
                         temperature_anomaly_zcenter='-.5',temperature_anomaly_xwidth='1',temperature_anomaly_ywidth='1',
                         temperature_anomaly_zwidth='1')
        cfg['mat'].update(hydraulic_perm=repr([permeability]),therm_cond='[2]')
        points = [[.25]*(dim-1)+[-.25],[.75]*(dim-1)+[-.75]]
        rates, starts, stops = [.001,-.0005],[.13*dt,0.],[.47*dt,dt]
        if balanced:
            points += [[.5]*(dim-1)+[-.5]]*2
            rates += [balanced,-balanced];starts += [0.,0.];stops += [dt,dt]
        source = dict(num_points=str(len(points)),
            point_x=json.dumps([p[0] for p in points]),point_z=json.dumps([p[-1] for p in points]),
            point_rate=json.dumps(rates),point_start_time_in_yr=json.dumps((np.array(starts)/YEAR2SEC).tolist()),
            point_end_time_in_yr=json.dumps((np.array(stops)/YEAR2SEC).tolist()))
        if dim==3:source['point_y']=json.dumps([p[1] for p in points])
        if hot:source['point_temperature']='[333]'
        cfg['fluid_source']=source
        return cfg
    folder = out/'flux';folder.mkdir()
    model = run_model(exe,folder,setup(1e-5,True),'column',timeout=timeout)
    reference = Transport(model, permeability)
    frame = model.frames[-1]
    p,t = (model.read_field(frame,k) for k in ('pore pressure','temperature'))
    mass,mp,mt,moving = reference.state(p,t,1.)
    rm,re = reference.rates(reference.p0,reference.t0,0.,reference.duration,True)
    m0 = model.read_field(0,'fluid mass')
    e0 = (reference.cs+4180*m0)*reference.t0
    predicted_mass = m0+reference.duration*rm
    predicted_heat = e0+reference.duration*re
    reservoir = np.where(reference.fixed,mass-predicted_mass,0.)
    split = np.where(reference.fixed,0.,reference.lag*(p-reference.p0))
    mass_error = float(np.max(np.abs(mass+split-predicted_mass-reservoir)))
    energy_error = float(np.max(abs((reference.cs+4180*(mass+split))*t-predicted_heat-4180*t*reservoir)))
    np.testing.assert_allclose(mass,model.read_field(frame,'fluid mass'),rtol=2e-13,atol=2e-11)
    assert mass_error<2e-10,mass_error
    assert energy_error<3e-5,energy_error
    errors = []
    # Co-located equal inflow/outflow at the local temperature leaves both
    # physical right-hand sides unchanged, while tightening the CFL bound.
    for label,balanced in (('subcycle',0.),('refined',200.)):
        folder = out/label;folder.mkdir()
        model = run_model(exe,folder,setup(1.,False,balanced),'column',timeout=timeout)
        reference = Transport(model, permeability)
        expected_p,expected_t = reference.solve()
        actual_p,actual_t = (model.read_field(model.frames[-1],k) for k in ('pore pressure','temperature'))
        error = max(float(np.max(abs(actual_p-expected_p)))/60000.,float(np.max(abs(actual_t-expected_t)))/50.)
        errors.append(error)
        np.savetxt(folder/'profile.csv',np.column_stack((reference.x,actual_p,expected_p,actual_t,expected_t)),
                   delimiter=',',comments='',header=','.join((['x','z'] if dim==2 else ['x','y','z'])+
                                                           ['p_Pa','reference_p_Pa','T_K','reference_T_K']))
        assert np.all(np.isfinite(actual_p)) and np.all(actual_t>0)
    assert errors[0]<.01 and errors[1]<.5*errors[0],errors
    return write_summary(out,dict(passed=True,flux_mass_error_kg=mass_error,flux_energy_error_J=energy_error,
        time_errors=errors,scope='Accepted-path spatial transport and explicit CFL refinement; independent Radau reference'))

def check_mass_history(exe, out, timeout):
    c = cell_tests
    ref=Cell(reference_temperature=273.)
    def config(method,drained):
        cfg=c.configuration(method,0,elastic=True)
        cfg['sim'].update(max_steps='100',has_marker_output='true')
        cfg['mesh'].update(resolution='1',smallest_size='1',largest_size='1')
        cfg['control'].update(fluid_mass_option='1',fixed_dt='.01',is_using_mixed_stress='false',use_global_velocity_scaling=str(method=='gvs'))
        cfg['bc'].update(vbc_val_z1='-.01',surface_temperature='273',mantle_temperature='273')
        if drained:
            reset_boundaries(cfg['bc'], hbc='2')
        cfg['control']['porosity_evolution_option'] = '1'
        cfg['mat'].update(biot_coeff='[.98]',bulk_modulus_s='[1e9]',fluid_bulk_modulus='1e8')
        cfg['ic'].update(temperature_option='4',temperature_background='273',temperature_anomaly_amplitude='0')
        return cfg
    reports=[]
    for method,drained,scaling in [('pt',False,1e5),('pt',True,1e5),('explicit',False,1e4),('gvs',False,1e6)]:
        folder=out/(method+('-drained' if drained else '-sealed'));folder.mkdir();cfg=config(method,drained);cfg['control']['inertial_scaling']=repr(scaling)
        m=run_model(exe,folder,cfg,'column',timeout=timeout);dim=int(m.ndims);bulk=2e7+(1e7/3 if dim==2 else 0)
        pprev=0.;epsprev=0.;boundary=0.;worst=0.;budget=0.;history=[]
        x = 0.
        for f,t in zip(m.frames,m.time):
            pressure=m.read_field(f,'pore pressure');mass=m.read_field(f,'fluid mass').sum();buf=m.read_field(f,'hydraulic split buffer').sum();balance=m.read_field(f,'fluid mass balance');boundary+=balance[3];eps=-.01*t
            budget=max(budget,abs(mass+buf-ref.initial_mass-boundary))
            trial = ref.axial_coordinate(eps,pprev)
            def inventory(p):
                return math.exp(eps)*ref.density(p,273.)*ref.frame(trial+(p-pprev)/ref.grain_bulk)[0]
            expected = 0.
            if drained:
                worst=max(worst,abs(mass-inventory(0.)));assert np.max(abs(pressure))==0
            elif f:
                lag=ref.density(pprev,273)*math.exp(epsprev)*ref.lag(dim,x) if method=='pt' else 0.
                expected=brentq(lambda p:inventory(p)+lag*(p-pprev)-ref.initial_mass,-1e7,1e7,xtol=1e-7)
                worst=max(worst,float(abs(pressure-expected).max()))
            np.testing.assert_allclose(mass,inventory(float(pressure.mean())),rtol=2e-13,atol=2e-11)
            x = trial+(expected-pprev)/ref.grain_bulk
            pprev,epsprev = expected,eps
            history.append([t,float(pressure.mean()),mass,buf,boundary])
        assert budget<2e-9,budget
        assert worst<(1e-8 if drained else 1e-4),worst
        resume=copy.deepcopy(cfg);resume['sim'].update(is_restarting='true',restarting_from_modelname=m.modelname,restarting_from_frame='50',max_steps='100')
        resumed=run_model(exe,folder,resume,'resumed',timeout=timeout);count=compare_continuation(folder,m.modelname,resumed)
        resume['control']['fixed_dt']='.025';resume['sim']['max_steps']='70';changed=run_model(exe,folder,resume,'changed',timeout=timeout)
        # A changed dt must retain the old extensive buffer without rescaling it.
        changed_boundary=sum(m.read_field(f,'fluid mass balance')[3] for f in m.frames if f<=50)
        for f in changed.frames[1:]:
            changed_boundary+=changed.read_field(f,'fluid mass balance')[3]
            actual=changed.read_field(f,'fluid mass').sum()+changed.read_field(f,'hydraulic split buffer').sum()
            assert abs(actual-ref.initial_mass-changed_boundary)<2e-9
        np.savetxt(folder/'history.csv',history,delimiter=',',comments='',header='time_s,mean_pressure_Pa,fluid_mass_kg,split_buffer_kg,boundary_in_kg')
        reports.append(dict(method=method,drained=drained,ndims=dim,scaling=scaling,budget_error_kg=float(budget),reference_error=float(worst),exact_restart_payloads=count,changed_dt_mass_pass=True))
        print('PASS',folder.name,flush=True)
    return reports


def check_periodic_face_flux(exe, out, timeout, dt, density):
    # A step change on z1 and a separate ramp on x0 give distinct integrated
    # fluxes in the two physical steps. The stiff fluid keeps density at rho0.
    folder = out/'face-periods'
    folder.mkdir()
    cfg = configuration()
    cfg['sim'].update(max_steps='2', output_step_interval='1')
    cfg['control'].update(fixed_dt=repr(dt), has_PT='false', has_local_time_stepping='false')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='0')
    cfg['mat'].update(fluid_rho0=repr(density), fluid_bulk_modulus='1e20')
    shut_in = .5*dt
    cfg['bc'].update(hbc_x0='3', hbc_val_x0='1e-5', num_hbc_period_x0='2',
                     hbc_period_x0_time_in_yr=f'[0, {2*dt/YEAR2SEC}]', hbc_period_x0_ratio='[0,1]',
                     hbc_z1='3', hbc_val_z1='-2e-5', num_hbc_period_z1='3',
                     hbc_period_z1_time_in_yr=f'[0, {shut_in/YEAR2SEC}, {shut_in/YEAR2SEC}]',
                     hbc_period_z1_ratio='[1,1,0]')
    model = run_model(exe, folder, cfg, 'column', timeout=timeout)
    expected = density*np.array([2e-5*shut_in - 1e-5*dt/4, -1e-5*3*dt/4])
    supplied = np.array([model.read_field(f,'fluid mass balance')[3] for f in model.frames[1:]])
    mass = [model.read_field(f,'fluid mass').sum() + model.read_field(f,'hydraulic split buffer').sum()
            for f in model.frames]
    np.testing.assert_allclose(supplied, expected, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(np.diff(mass), expected, rtol=0, atol=1e-9)
    print('PASS face-periods', flush=True)
    return supplied


def check_last_substep(exe, out, timeout):
    # A short flux pulse bounds the first substep to about a third of the step; the second covers the
    # rest. With this fixed_dt their sum rounds to just below the step in about a quarter of the steps.
    # The nodes of this cell do not move, so the pore strain is the pressure change over the bulk
    # modulus of the solid. A third substep would lose the change of its step.
    folder = out/'last-substep'
    folder.mkdir()
    cfg = configuration()
    steps, dt, initial = 20, .0613, 1e5
    times = [(step + offset)*dt/YEAR2SEC for step in range(steps) for offset in (1e-4, 1e-4, .01, .01)]
    ratios = [ratio for step in range(steps) for ratio in ((0, -1, -1, 0), (0, 1, 1, 0))[step % 2]]
    cfg['sim'].update(max_steps=repr(steps), output_step_interval='1')
    # This test uses time-varying boundary periods, which require global clocks.
    cfg['control'].update(fixed_dt=repr(dt), has_PT='false', has_local_time_stepping='false')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(initial))
    cfg['bc'].update(hbc_x0='3', hbc_val_x0='1.7', num_hbc_period_x0=repr(len(times)),
                     hbc_period_x0_time_in_yr=repr(times), hbc_period_x0_ratio=repr(ratios))
    model = run_model(exe, folder, cfg, 'column', timeout=timeout)
    assert len(model.frames) == steps + 1
    bulk_modulus_s = float(cfg['mat']['bulk_modulus_s'].strip('[]'))
    connectivity = model.read_field(model.frames[0], 'connectivity')
    for frame in model.frames[1:]:
        change = model.read_field(frame, 'pore pressure').ravel()[connectivity].mean(axis=1) - initial
        strain = model.read_field(frame, 'pore strain').ravel()
        np.testing.assert_allclose(strain*bulk_modulus_s, change, rtol=0, atol=1e-6)
    print('PASS last-substep', flush=True)


def check_well_balance(exe, out, timeout, dt, density):
    well_checks = []
    for name, rate in (('well-injection', 1e-5), ('well-extraction', -1e-5)):
        folder = out/name
        folder.mkdir()
        cfg = configuration()
        cfg['sim'].update(max_steps='1', output_step_interval='1')
        cfg['control'].update(fixed_dt=repr(dt), has_local_time_stepping='false')
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='0')
        cfg['mat']['fluid_rho0'] = repr(density)
        cfg['fluid_source'] = dict(num_wells='1', well_x='[.5]', well_y='[.5]',
                                   well_screen_bottom='[-1]', well_screen_top='[0]',
                                   well_rate=repr([rate]))
        model = run_model(exe, folder, cfg, 'column', timeout=timeout)
        initial, final = model.frames
        mass_change = float(model.read_field(final, 'fluid mass').sum() -
                            model.read_field(initial, 'fluid mass').sum())
        split_change = float(model.read_field(final, 'hydraulic split buffer').sum() -
                             model.read_field(initial, 'hydraulic split buffer').sum())
        extracted = float(model.read_field(final, 'fluid mass balance')[2])
        supplied = density*rate*dt
        np.testing.assert_allclose(extracted, -supplied, rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(mass_change+split_change, supplied, rtol=0, atol=1e-9)
        well_checks.append(dict(well_rate=rate, supplied_mass=supplied, extracted_mass=extracted,
                                augmented_mass_change=mass_change+split_change))
        print('PASS', name, flush=True)
    return well_checks


def mass_checks(exe, out, timeout=600):
    out.mkdir(parents=True,exist_ok=False)
    reports = check_mass_history(exe, out, timeout)

    dt, density = .01, 1000.
    well_checks = check_well_balance(exe, out, timeout, dt, density)
    supplied = check_periodic_face_flux(exe, out, timeout, dt, density)
    check_last_substep(exe, out, timeout)
    return write_summary(out,dict(passed=True,cases=reports,wells=well_checks,
                                  face_period_mass_kg=supplied.tolist()))


def heat_checks(exe, out, timeout=600):
    out.mkdir(parents=True,exist_ok=False)
    c = cell_tests
    ref=Cell();duration=5.;power=3e7;inlet=323.;volume_rate=.01
    cfg=c.configuration('pt',0,elastic=True)
    cfg['sim'].update(max_steps='0',has_marker_output='true',max_time_in_yr='1e9')
    cfg['mesh'].update(resolution='1',smallest_size='1',largest_size='1')
    cfg['control'].update(fluid_mass_option='1',fixed_dt='.05',is_using_mixed_stress='false',
        has_thermal_diffusion='true',has_darcy_heat_advection='true',has_thermal_pressurization='true')
    cfg['bc'].update(vbc_val_z1='0',surface_temperature='273',mantle_temperature='273')
    reset_boundaries(cfg['bc'], tbc='0')
    cfg['control']['porosity_evolution_option'] = '1'
    cfg['mat'].update(biot_coeff='[.98]',bulk_modulus_s='[1e9]',fluid_bulk_modulus='1e8',
        rho0='[2650]',alpha='[0]',fluid_alpha='.0002',heat_capacity='[1000]',fluid_heat_capacity='4180',therm_cond='[0]')
    cfg['ic'].update(temperature_option='4',temperature_background='273',temperature_anomaly_amplitude='0')
    seed=out/'mesh';seed.mkdir();m=run_model(exe,seed,cfg,'column',timeout=timeout)
    x,conn=(m.read_field(0,key) for key in ('coordinate','connectivity'));dim=int(m.ndims)
    vol=simplex_volumes(x,conn);weights=lumped_volumes(x,conn,vol)
    assert abs(vol.sum()-1)<1e-12
    num_sources=str(len(x))
    source_x,source_z=(json.dumps(x[:,axis].tolist()) for axis in (0,-1))
    source_y=json.dumps(x[:,1].tolist()) if dim==3 else None
    fluid_rates=json.dumps((volume_rate*weights).tolist())
    heat_rates=json.dumps((power*weights).tolist())
    reports=[]
    for kind in ('drained','sealed','mixing','expanding-mixing'):
        errors=[]
        for steps in (100,200):
            path=out/(kind+'-'+str(steps));path.mkdir();case=copy.deepcopy(cfg)
            case['sim']['max_steps']=str(steps);case['control']['fixed_dt']=repr(duration/steps)
            if kind!='sealed':
                reset_boundaries(case['bc'], hbc='2')
            if 'mixing' in kind:
                case['fluid_source']=dict(num_points=num_sources,point_x=source_x,point_z=source_z,
                    point_rate=fluid_rates,point_temperature=f'[{inlet}]')
                if dim==3:case['fluid_source']['point_y']=source_y
                expansion=0 if kind=='mixing' else .0002
                case['mat']['fluid_alpha']=repr(expansion)
                cell=Cell(fluid_expansion=expansion)
            else:
                case['heat_source']=dict(num_points=num_sources,point_x=source_x,
                                         point_z=source_z,point_rate=heat_rates)
                if dim==3:case['heat_source']['point_y']=source_y
                cell=ref
            model=run_model(exe,path,case,'column',timeout=timeout)
            supplied=well=carried=reaction=boundary=buffer_reset=0.;worst=0.;pold=0.;told=273.
            history=[]
            for f,t in zip(model.frames,model.time):
                pn=model.read_field(f,'pore pressure');tn=model.read_field(f,'temperature')
                mass=float(model.read_field(f,'fluid mass').sum());buffer=float(model.read_field(f,'hydraulic split buffer').sum())
                cs=float(model.read_field(f,'solid heat capacity').sum())
                ledger=model.read_field(f,'sensible energy balance');water=model.read_field(f,'fluid mass balance')
                supplied+=ledger[1];well+=ledger[2];carried+=ledger[3];reaction+=ledger[4];boundary+=water[3]
                split_energy=model.read_field(f,'fixed-stress energy balance')
                buffer_reset+=split_energy[1]
                buffer_heat=float(np.sum(cell.fluid_heat*model.read_field(f,'hydraulic split buffer')*tn))
                energy=float(np.sum((model.read_field(f,'solid heat capacity')+cell.fluid_heat*model.read_field(f,'fluid mass'))*tn))
                assert abs(energy+buffer_heat-cell.energy(0.,273.)-supplied-well-carried-reaction-buffer_reset)<2e-5
                np.testing.assert_allclose(mass,cell.mass(float(pn.mean()),float(tn.mean())),rtol=2e-12)
                np.testing.assert_allclose(tn,tn.mean(),rtol=0,atol=2e-8)
                if kind=='sealed' and f:
                    bulk=2e7+(1e7/3 if dim==2 else 0)
                    lag=cell.density(pold,told)*cell.lag(dim,pold/cell.grain_bulk)
                    target=cell.energy(0.,273.)+power*t
                    # At fixed total water, the unsplit heat equation has a constant heat capacity.
                    expected_t=target/(cell.solid_capacity+cell.fluid_heat*cell.initial_mass)
                    np.testing.assert_allclose(tn,expected_t,rtol=0,atol=2e-8)
                    solved=root(lambda v:[(cell.mass(v[0],v[1])+lag*(v[0]-pold)-cell.initial_mass)/cell.initial_mass,
                        (cell.energy(v[0],v[1])+cell.fluid_heat*lag*(v[0]-pold)*v[1]-target)/target],[pold,told])
                    assert solved.success,solved.message
                    pold,told=solved.x
                    worst=max(worst,abs(float(pn.mean())-pold)/1e5,abs(float(tn.mean())-told))
                if kind=='drained':
                    expected=brentq(lambda v:cell.drained_heat(v)-power*t,273.,400.,xtol=1e-10)
                    worst=max(worst,abs(float(tn.mean())-expected))
                if 'mixing' in kind:
                    expected=inlet-(inlet-273)*math.exp(-cell.fluid_heat*cell.rho0*volume_rate*t/(cell.solid_capacity+cell.fluid_heat*cell.initial_mass)) if kind=='mixing' else (273. if t==0 else brentq(lambda v:cell.injection_time(v,inlet,volume_rate)-t,273.,inlet-1e-8))
                    worst=max(worst,abs(float(tn.mean())-expected))
                history.append([t,float(pn.mean()),float(tn.mean()),mass,buffer,supplied,well,carried,reaction,energy])
            if kind=='sealed':assert worst<1e-5,worst
            else:assert worst<.1,worst
            resume=copy.deepcopy(case);resume['sim'].update(is_restarting='true',restarting_from_modelname=model.modelname,restarting_from_frame=str(steps//2))
            resumed=run_model(exe,path,resume,'resumed',timeout=timeout)
            count=compare_continuation(path,model.modelname,resumed)
            # Changing the prescribed reference boundary must not change the EOS
            # reference saved with the physical inventory. All actual T BCs are off.
            boundary_case=copy.deepcopy(resume);boundary_case['bc']['surface_temperature']='303'
            boundary_model=run_model(exe,path,boundary_case,'boundary',timeout=timeout)
            for frame in boundary_model.frames[1:]:
                for field in ('fluid mass','hydraulic split buffer','solid heat capacity','pore pressure','temperature','pending temperature increment'):
                    np.testing.assert_array_equal(model.read_field(frame,field),boundary_model.read_field(frame,field))
            incompatible=copy.deepcopy(resume);incompatible['sim']['modelname']='bad-law'
            incompatible['mat']['fluid_bulk_modulus']='2e8'
            expect_exit(exe,path,'bad-law',incompatible,22,timeout=timeout)
            np.savetxt(path/'history.csv',history,delimiter=',',comments='',header='time_s,p_Pa,T_K,M_kg,R_kg,Q_J,well_heat_J,boundary_heat_J,thermal_reaction_J,E_J')
            reports.append(dict(kind=kind,steps=steps,reference_error=worst,exact_restart_payloads=count))
            errors.append(worst);print('PASS',kind,steps,worst,flush=True)
        if kind!='sealed':assert errors[1]<.6*errors[0],errors
    return write_summary(out,dict(passed=True,cases=reports))


def check_remap_pressure_shift(repeated, kind, cfg, log, pairs):
    max_pressure_shift = None
    if kind == 'thermal' or repeated:
        diagnostic = re.escape('maximum |dp| [Pa] / |dT| [K] = ')
        shifts = re.findall(diagnostic + r'(\S+) (\S+)', log)
        assert len(shifts) == len(pairs), (shifts, len(pairs))
        max_pressure_shift = max(float(pressure) for pressure, _ in shifts)
        # In the isothermal column, the remap kick stays small beside the applied traction.
        limit = .1 if repeated and kind == 'drained' else 5
        assert max_pressure_shift < limit*abs(cfg['bc'].getfloat('stress_val_z1')), shifts
    return max_pressure_shift


def configure_remap(out, partly_saturated, repeated, kind):
    c = remap_tests
    prescribed = kind.startswith('domain-prescribed')
    folder=out/kind;folder.mkdir()
    cfg=c.configuration('domain-add' if prescribed else 'thermal' if kind == 'uniform-thermal' else kind)
    cfg['control'].update(fluid_mass_option='1',inertial_scaling='1e5',surface_process_option='0',has_thermal_diffusion='false',has_darcy_heat_advection='false')
    cfg['control']['porosity_evolution_option']='1'
    reset_boundaries(cfg['bc'], tbc='0')
    if repeated:
        cfg['sim'].update(max_steps='40', max_time_in_yr='1', has_marker_output='false')
    if kind in ('thermal', 'uniform-thermal'):
        cfg['control'].update(has_thermal_diffusion='true',has_darcy_heat_advection='true')
    if kind == 'uniform-thermal':
        cfg['ic']['temperature_anomaly_amplitude'] = '0'
    boundary_pressures = {}
    if prescribed:
        cfg['sim']['max_steps'] = '2'
        cfg['control']['gravity'] = '10'
        cfg['bc'].update(hbc_z0='2', hbc_val_z0='100000')
        boundary_pressures['z0'] = 100000.
    if kind == 'domain-prescribed-depth':
        cfg['bc']['hbc_reference_depth_z0'] = '1'
    if kind == 'domain-prescribed-thermal':
        cfg['control'].update(has_thermal_diffusion='true', has_thermal_pressurization='true',
                              has_darcy_heat_advection='true')
        cfg['ic'].update(temperature_option='4', temperature_background='293', temperature_anomaly_amplitude='0')
        jump = .00075/YEAR2SEC
        cfg['bc'].update(hbc_z1='2', hbc_val_z1='80000', num_hbc_period_z0='3',
                         hbc_period_z0_time_in_yr=json.dumps([0, jump, jump]),
                         hbc_period_z0_ratio='[0.5, 0.5, 1]')
        boundary_pressures['z1'] = 80000.
    if partly_saturated:
        cfg['control']['gravity'] = '0'
        cfg['ic'].update(pore_pressure_option='2',pore_pressure_value='-50000',has_body_force_adjustment='false')
        cfg['mat'].update(pore_saturation_option='[3]',pore_saturation_alpha='[1e-5]',pore_saturation_residual='[.1]')
        cfg['bc']['stress_val_z1'] = '-1000'
    return prescribed, folder, cfg, boundary_pressures


def remap_events(repeated, cfg, rows, log):
    by_frame={row['frame']:row for row in rows};pairs=[];last=None;before=None
    for event in re.finditer(r'Output #\s*(\d+)|Remeshing starts',log):
        if event.group(1) is None:
            before=last
        else:
            last=int(event.group(1))
            if before is not None:
                pairs.append((by_frame[before],by_frame[last]));before=None
    assert pairs
    if repeated:
        assert len(pairs) == rows[-1]['steps'] == cfg['sim'].getint('max_steps'), len(pairs)
    return pairs


def check_remap_case(exe, out, timeout, kind, partly_saturated, repeated):
    c = remap_tests
    prescribed, folder, cfg, boundary_pressures = configure_remap(out, partly_saturated, repeated, kind)
    run_des(exe,folder,'input',cfg,timeout=timeout)
    model=Dynearthsol(str(folder/'flow'));rows=scan_frames(model.modelname)
    log=(folder/'input.log').read_text()
    pairs = remap_events(repeated, cfg, rows, log)
    masses=re.findall(r'Fluid mass remap: removed/added/boundary \[kg\] = (\S+) (\S+) (\S+); numerical reset \[kg\] = (\S+)',log)
    heats=re.findall(r'Sensible heat remap: removed/added/carried/reaction \[J\] = (\S+) (\S+) (\S+) (\S+);',log)
    solids=re.findall(r'Solid remap: removed/added mass \[kg\] = (\S+) (\S+); capacity \[J/K\] = (\S+) (\S+)',log)
    buffers=re.findall(r'Numerical buffer remap: removed/added/reset \[kg\] = (\S+) (\S+) (\S+)',log)
    buffer_heat=re.findall(r'Numerical buffer heat remap: removed/reset \[J\] = (\S+) (\S+)',log)
    assert len(solids)==len(buffers)==len(masses)==len(heats)==len(buffer_heat)==len(pairs),(kind,len(masses),len(pairs))
    max_pressure_shift = check_remap_pressure_shift(repeated, kind, cfg, log, pairs)
    worst=0.;topologies=0
    boundary_remaps = []
    thermal=cfg['control'].getboolean('has_thermal_diffusion')
    def state(frame):
        mass=model.read_field(frame,'fluid mass');capacity=model.read_field(frame,'solid heat capacity');t=model.read_field(frame,'temperature')
        buffer=model.read_field(frame,'hydraulic split buffer')
        return dict(mass=float(mass.sum()),buffer=float(buffer.sum()),
            energy=float(np.sum((capacity+4180*mass)*t)),buffer_heat=float(np.sum(4180*buffer*t)) if thermal else 0.,
            solid=float(model.read_field(frame,'solid mass').sum()),capacity=float(capacity.sum()),
            cells=model.read_field(frame,'connectivity'),nodes=model.read_field(frame,'coordinate'))
    for (before,after),mi,ei,si,bi,hi in zip(pairs,masses,heats,solids,buffers,buffer_heat):
        x,y=state(before['frame']),state(after['frame']);removed,added,boundary,reset=map(float,mi);eremoved,eadded,carried,reaction=map(float,ei)
        bheat_removed,bheat_reset=map(float,hi)
        heat_residual=y['energy']-x['energy']+y['buffer_heat']-x['buffer_heat']+eremoved-eadded+bheat_removed-carried-reaction-bheat_reset
        if kind == 'sealed':
            assert boundary == carried == 0
        if prescribed:
            assert (before['steps'], before['time']) == (after['steps'], after['time'])
            assert before['time'] >= .001 and added > 0
            for row in (before, after):
                flags = model.read_field(row['frame'], 'bcflag')
                pressure = model.read_field(row['frame'], 'pore pressure')
                for face, value in boundary_pressures.items():
                    nodes = (flags & c.PRESSURE_FACES[face]) != 0
                    assert nodes.any()
                    if kind == 'domain-prescribed-depth':
                        z = model.read_field(row['frame'], 'coordinate')[nodes.ravel(), -1]
                        weights = c.material_properties(cfg)
                        bulk = weights['fluid_bulk']
                        rho = float(cfg['mat'].get('fluid_rho0',1000))
                        expected = value - bulk*np.log1p((rho*10./bulk)*np.exp(value/bulk)*(z+1.))
                        np.testing.assert_allclose(pressure[nodes], expected, rtol=0, atol=3e-10)
                    else:
                        np.testing.assert_array_equal(pressure[nodes], value)
            # Same accepted step: reservoir exchange belongs to the remap ledger.
            np.testing.assert_array_equal(model.read_field(before['frame'], 'fluid mass balance'),
                                          model.read_field(after['frame'], 'fluid mass balance'))
            if thermal:
                for ledger in ('sensible energy balance', 'fixed-stress energy balance'):
                    np.testing.assert_array_equal(model.read_field(before['frame'], ledger),
                                                  model.read_field(after['frame'], ledger))
            boundary_remaps.append(dict(time=after['time'], removed=removed, added=added,
                                        exchange=boundary, carried_heat=carried,
                                        mass_residual=y['mass']-x['mass']+removed-added-boundary,
                                        heat_residual=heat_residual))
        if partly_saturated:
            for row in (before,after):
                saturation = model.read_field(row['frame'],'pore saturation')
                assert ((saturation > .1) & (saturation < 1)).all()
        mass_error=abs(y['mass']-x['mass']+removed-added-boundary)/x['mass']
        heat_error=abs(heat_residual)/x['energy']
        assert mass_error<3e-12,(kind,mass_error)
        assert heat_error<3e-12,(kind,heat_error)
        sremoved,sadded,cremoved,cadded=map(float,si);bremoved,badded,breset=map(float,bi)
        assert abs(y['solid']-x['solid']+sremoved-sadded)<3e-12*x['solid']
        assert abs(y['capacity']-x['capacity']+cremoved-cadded)<3e-12*x['capacity']
        assert abs(y['buffer']-x['buffer']+bremoved-badded-breset)<1e-9
        worst=max(worst,mass_error,heat_error)
        topologies+=not np.array_equal(x['cells'],y['cells']) or not np.array_equal(x['nodes'],y['nodes'])
    assert topologies
    if prescribed:
        assert boundary_remaps[0]['exchange'] != 0
        checkpoint = pairs[0][1]['frame']
        exact = c.continuation(exe, folder, cfg, rows, checkpoint=checkpoint)
        assert exact and any(row['steps'] > pairs[0][1]['steps']
                             for row in scan_frames(str(folder/'continued')))
    else:
        exact = 0 if kind.startswith('domain') or repeated else c.continuation(exe, folder, cfg, rows)
    if partly_saturated:
        changed_law = copy.deepcopy(cfg)
        changed_law['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                                  restarting_from_frame=str(pairs[0][1]['frame']))
        changed_law['mat']['pore_saturation_option'] = '[0]'
        expect_exit(exe, folder, 'changed-saturation-law', changed_law, 22, timeout=timeout,
                    message='Finite-density restart requires its saved EOS, porosity law and geometry ownership.')
    report = dict(case=kind,remaps=len(pairs),changed_meshes=topologies,relative_inventory_defect=worst,exact_restart_payloads=exact)
    if max_pressure_shift is not None:
        report['max_remap_pressure_shift_pa'] = max_pressure_shift
    if repeated and kind in ('thermal','uniform-thermal'):
        initial=model.read_field(rows[0]['frame'],'temperature')
        lo, hi = min(initial.min(),273.), initial.max()
        tolerance = 1e-8 if kind == 'uniform-thermal' else .5
        bounds=[(t.min(),t.max()) for row in rows
                for t in (model.read_field(row['frame'],'temperature'),)]
        min_t, max_t = min(x[0] for x in bounds), max(x[1] for x in bounds)
        assert lo-tolerance <= min_t <= max_t <= hi+tolerance, (kind,min_t,max_t)
        report.update(min_temperature_k=float(min_t),max_temperature_k=float(max_t))
    if prescribed:
        report.update(pressure_pa=boundary_pressures, boundary_remaps=boundary_remaps)
    print('PASS',kind,worst,exact,flush=True)
    return report, int(model.ndims)


def remap_checks(exe, out, timeout=600, partly_saturated=False, repeated=False):
    out.mkdir(parents=True,exist_ok=False)
    c = remap_tests
    reports=[]
    kinds = ('sealed',) if partly_saturated else (
        'sealed', 'drained', 'thermal', 'explicit', 'gvs', 'domain-add', 'domain-remove',
        'domain-prescribed', 'domain-prescribed-thermal', 'domain-prescribed-depth')
    if repeated:
        kinds = ('drained', 'thermal', 'uniform-thermal')
    for kind in kinds:
        report, dimension = check_remap_case(exe, out, timeout, kind, partly_saturated, repeated)
        reports.append(report)
    if partly_saturated:
        for hbc in (0, 1, 3):
            reports.append(c.unsaturated_bottom_remap(exe, out/f'unsaturated-bottom-{hbc}', dimension,
                                                     finite_density=True, hbc=hbc))
        reports.append(c.mixed_basal_remap(exe, out/'mixed-basal', dimension, finite_density=True))
        print('PASS sealed unsaturated bottom extension', flush=True)
    elif not repeated:
        reports.append(c.local_pressure_remap(exe, out/'two-repairs', dimension, None, 0,
                                              thermal=True, finite_density=True))
        print('PASS finite-density local water and heat recovery',flush=True)
    return write_summary(out,dict(passed=True,cases=reports))


def large_remap_check(exe, out, timeout=600):
    """Remap a uniform closed cube with enough overlap terms to test summation."""
    cfg = configuration()
    cfg['sim'].update(max_steps='1', output_step_interval='1', has_output_during_remeshing='true')
    cfg['mesh'].update(meshing_elem_shape='1', resolution='.05', largest_size='.05', smallest_size='.05',
                       remeshing_option='1', quality_check_step_interval='1', min_quality='.95')
    cfg['control'].update(has_PT='false', gravity='0', fixed_dt='.001', has_moving_mesh='true',
                          has_local_time_stepping='false', has_thermal_diffusion='true', has_darcy_heat_advection='true',
                          has_thermal_pressurization='true', use_global_velocity_scaling='false')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0', tbc='0')
    model = run_model(exe, out, cfg, 'cube', timeout=timeout)
    assert model.ndims == 3
    rows = scan_frames(model.modelname)
    assert len([row for row in rows if row['steps'] == 1]) >= 2, rows
    phi = json.loads(cfg['ic']['porosity_by_mattype'])[0]
    rho_f = float(cfg['mat']['fluid_rho0'])
    rho_s = json.loads(cfg['mat']['rho0'])[0]
    cf = float(cfg['mat']['fluid_heat_capacity'])
    cs = json.loads(cfg['mat']['heat_capacity'])[0]
    temperature = float(cfg['ic']['temperature_background'])
    expected_mass = phi*rho_f
    expected_heat = ((1-phi)*rho_s*cs+cf*expected_mass)*temperature
    worst = 0.
    for row in rows:
        frame = row['frame']
        mass = model.read_field(frame,'fluid mass')
        capacity = model.read_field(frame,'solid heat capacity')
        t = model.read_field(frame,'temperature')
        worst = max(worst, abs(math.fsum(mass)/expected_mass-1.),
                    abs(math.fsum((capacity+cf*mass)*t)/expected_heat-1.))
    assert worst < 3e-12, worst
    elements = len(model.read_field(rows[-1]['frame'],'connectivity'))
    return write_summary(out,dict(passed=True,elements=elements,relative_inventory_defect=worst))


def corner_configuration():
    cfg = cell_tests.moving_surface_configuration('explicit', 0)
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    # The opening corners exercise the local pressure clocks and stages.
    cfg['control'].update(fluid_mass_option='1', porosity_evolution_option='2', gravity='0',
                          has_thermal_diffusion='false', fixed_dt='.001', has_local_time_stepping='true')
    reset_boundaries(cfg['bc'], tbc='0', hbc='0')
    cfg['bc'].update(vbc_val_z1='0', surface_temperature='273', mantle_temperature='273')
    cfg['ic'].update(porosity_by_mattype='[0]', pore_pressure_option='2', pore_pressure_value='0',
                     temperature_option='4', temperature_background='273')
    cfg['mat'].update(biot_coeff='[0]', hydraulic_perm='[1e-20]',
                      permeability_reference_porosity='[.1]', permeability_evolution_option='1')
    return cfg


def check_filling_limit(exe, folder, timeout):
    """An affine tensile opening fills from a prescribed Darcy flux."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['control']['has_moving_mesh'] = 'false'
    cfg['bc'].update(vbc_val_z1='.1', vbc_z1='1', stress_bc_z1='0')
    cfg['mat'].update(rheology_type='elasto-plastic', cohesion0='[1e9]',
                      cohesion1='[1e9]', max_tension='0', hydraulic_perm='[0]')
    seed = run_model(exe, folder, cfg, 'dry', timeout=timeout)
    x, conn = (seed.read_field(1, k) for k in ('coordinate', 'connectivity'))
    dim = x.shape[1]
    top = np.isclose(x[conn, -1], 0.)
    faces = conn[top & (top.sum(axis=1) == dim)[:, None]].reshape(-1, dim)
    area = np.zeros(len(x))
    np.add.at(area, faces, facet_areas(x[faces])[:, None]/dim)
    np.testing.assert_allclose(area.sum(), 1.)
    dt = seed.time[1]
    strain = .1*dt
    np.testing.assert_allclose(seed.read_field(1, 'porosity'), -math.expm1(-strain), atol=2e-13)
    np.testing.assert_array_equal(seed.read_field(1, 'fluid mass'), 0.)
    # At zero tensile strength b=1 gives V_p = V_0 (exp(eps_p)-1).
    # A dry first step makes the inflow start at a known, open surface.
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=seed.modelname,
                      restarting_from_frame='1', max_steps='2')
    volume = lumped_volumes(x, conn)*math.expm1(2*strain)
    share = area/volume
    # Integrate the spherical frame independently at the end of the
    # plastic increment, then integrate the reversible pressure shift.
    phi = -math.expm1(-2*strain)
    bulk, shear = cell_tests.BULK, cell_tests.SHEAR
    frame = solve_ivp(lambda u, m: -m*np.array(spherical_factors(*m))/(1-u),
                      (0., phi), [bulk, shear], method='DOP853', rtol=3e-14)
    assert frame.success
    k, g = frame.y[:, -1]
    target = .001*cell_tests.FLUID

    def rate(p, state):
        u, k, g = state
        du = (1-k/bulk-u)/bulk
        a, b = spherical_factors(k, g)
        return [du, -k*a*du/(1-u), -g*b*du/(1-u)]

    sol = solve_ivp(rate, (0., 1.01*target), [phi, k, g], method='DOP853', rtol=3e-14,
                    atol=1e-16, dense_output=True)
    assert sol.success

    def ratio(p):
        return math.exp(p/cell_tests.FLUID)*sol.sol(p)[0]/phi

    for name, amount in [('partial', .5), ('full', 1.), ('compressed', ratio(target))]:
        flux = amount/(dt*max(share))
        cfg['bc'].update(hbc_z1='3', hbc_val_z1=repr(float(-flux)))
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        demand = amount*share/max(share)
        expected = np.zeros(len(x))
        for n in np.flatnonzero(demand > 1):
            expected[n] = brentq(lambda p: ratio(p)-demand[n], 0., target*1.01)
        np.testing.assert_allclose(model.read_field(2, 'fluid mass'), 1000*flux*area*dt,
                                   rtol=2e-11, atol=1e-14)
        np.testing.assert_allclose(model.read_field(2, 'created pore saturation'),
                                   np.minimum(1., demand), atol=2e-10, rtol=0)
        np.testing.assert_allclose(model.read_field(2, 'pore pressure'), expected, atol=2e-4, rtol=0)
        assert abs(model.read_field(2, 'fluid mass balance')[-1]) < 1.e-10


def check_vented_front(exe, folder, timeout):
    """Flatten a deformed base across a partially filled layer at fixed time."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['sim']['has_output_during_remeshing'] = 'true'
    cfg['mesh'].update(quality_check_step_interval='1', remeshing_option='1',
                       min_quality='.01', max_boundary_distortion='.01',
                       resolution='.5', smallest_size='.01', largest_size='4')
    bulk = 1.e6
    cfg['mat']['fluid_bulk_modulus'] = repr(bulk)
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    x, c = (seed.read_field(1, k) for k in ('coordinate', 'connectivity'))
    bottom = x[:, -1] < -.75
    x[bottom, -1] += .05
    v = simplex_volumes(x, c)
    phi = np.full(len(c), .01)
    fill = np.where(bottom, .25, 1.)
    pressure = np.where(bottom, 0., 8000.)
    water = 1000*np.exp(pressure/bulk)*lumped_volumes(x, c, v*phi)*fill
    edit_checkpoint(folder/'seed.save.000001', replace={
        'coordinate': x, 'coord0': x, 'structural porosity': phi,
        'created pore volume fractions': np.repeat(phi, c.shape[1]),
        'created pore saturation': fill, 'pore pressure': pressure, 'fluid mass': water,
        'solid mass': 2650*lumped_volumes(x, c, v*(1-phi))})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed',
                      restarting_from_frame='1', max_steps='2')
    model = run_model(exe, folder, cfg, 'mapped', timeout=timeout)
    frames = [r['frame'] for r in scan_frames(model.modelname) if r['steps'] == 1]
    assert len(frames) >= 2, frames
    coords, conn, p, sat, mass, porosity = (model.read_field(frames[-1], k) for k in
        ('coordinate', 'connectivity', 'pore pressure', 'created pore saturation', 'fluid mass', 'porosity'))
    assert abs(coords[:, -1].min()+1.) < 1.e-12
    base = coords[:, -1] < -.75
    assert np.all((p[base] == 0) & (sat[base] >= 0) & (sat[base] < 1))
    assert np.all((p[~base] > 0) & (sat[~base] == 1)) and p.max() <= pressure.max()+1.e-6
    # Isothermal EOS. Total mass alone would miss the loss of the compressed
    # fraction when a trace of empty volume vents the entire pressure field.
    np.testing.assert_allclose(
        [simplex_volumes(coords, conn) @ porosity, mass.sum(), mass @ -np.expm1(-p/bulk)],
        [v @ phi, water.sum(), water @ -np.expm1(-pressure/bulk)], rtol=3.e-10)


def check_corner_limit(exe, folder, timeout):
    """A remeshed opening can end at a closed corner of a permeable cell."""
    folder.mkdir()
    cfg = corner_configuration()
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    c = seed.read_field(0, 'connectivity')
    pressure = seed.read_field(0, 'pore pressure')
    fill = np.ones_like(pressure)
    fill[0] = 0
    cfg['control']['fixed_dt'] = '0'
    cfg['control']['hydraulic_dt_multiplier'] = '0'
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    dt = []
    for name, tip in [('closed', 0.), ('thin', 1e-12)]:
        corners = np.where(c == 0, tip, .01)
        edit_checkpoint(folder/'seed.save.000000', replace={
            'created pore volume fractions': corners.ravel(),
            'structural porosity': corners.mean(axis=1),
            'created pore saturation': fill,
            'pore pressure': 100*fill if not tip else pressure})
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        last = model.frames[-1]
        assert model.read_field(last, 'fluid mass')[0] == 0
        dt.append(scan_frames(model.modelname)[-1]['time'])
    # The mechanical wave speed has a finite limit as storage and coupling vanish together.
    assert dt[0] > 0 and .99*dt[0] < dt[1] < 1.01*dt[0], dt


def check_relaxed_corner(exe, folder, timeout):
    """A vanishing storage volume still transmits a P1 pressure field."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['debug'] = {'dt': 'true'}
    cfg['mat'].update(hydraulic_perm='[1e-12]', fluid_visc='.001')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    x, c = (seed.read_field(0, k) for k in ('coordinate', 'connectivity'))
    tip = 0
    # The vent fixes the tip pressure while it is dry or only draining.
    # A small saturated tangent must not restrict these mass-only updates.
    for name, head, fraction in [('dry', 0., 0.), ('draining', -1000., .01)]:
        p = np.full(len(x), head)
        p[tip] = 0.
        fill = np.ones(len(x))
        fill[tip] = fraction
        corners = np.where(c == tip, 1.e-12, .01)
        edit_checkpoint(folder/'seed.save.000000', replace={
            'created pore volume fractions': corners.ravel(),
            'structural porosity': corners.mean(axis=1),
            'created pore saturation': fill, 'pore pressure': p})
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        log = (folder/(name+'.log')).read_text()
        assert 'Finite-density transport:' not in log, log[-1500:]
        assert model.read_field(1, 'pore pressure')[tip] == 0
        mass = model.read_field(1, 'fluid mass')
        if fraction:
            assert 0 <= mass[tip] < model.read_field(0, 'fluid mass')[tip]
        else:
            assert mass[tip] == 0
        assert abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-12*mass.sum()

    # With uniform exterior pressure, both the finite, well-separated
    # time scale and the vanishing-storage limit give the same pressure.
    for name, head, fraction, tip_porosity in [
            ('finite', 1000., 1., 1.e-14), ('wet', 1000., 0., 1.e-23),
            ('tension', -1000., 1., 1.e-23)]:
        corners = np.where(c == tip, tip_porosity, .01)
        p = np.full(len(x), head)
        p[tip] = 0.
        fill = np.ones(len(x))
        fill[tip] = fraction
        edit_checkpoint(folder/'seed.save.000000', replace={
            'created pore volume fractions': corners.ravel(),
            'structural porosity': corners.mean(axis=1),
            'created pore saturation': fill, 'pore pressure': p})
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        assert 'Hydraulic relaxed rows at step 1:' in (folder/(name+'.log')).read_text()
        # Constant neighbour pressure and zero gravity give exactly zero
        # steady gradient, irrespective of the simplex aspect ratios.
        np.testing.assert_allclose(model.read_field(1, 'pore pressure'), head, rtol=0, atol=1.e-5)
        assert model.read_field(1, 'created pore saturation')[tip] == 1
        mass = model.read_field(1, 'fluid mass')
        assert np.all(mass > 0)
        assert abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-12*mass.sum()


    # The Schur complement of the P1 diffusion row is the small-storage
    # limit. At low pressure the upstream density differs from rho0 by
    # O(p/Kf). The remaining nodes have finite storage.
    cfg['mat']['hydraulic_perm'] = '[1e-10]'
    p = 50.*(1+x[:, 0])
    p[tip] = 0.
    edit_checkpoint(folder/'seed.save.000000', replace={
        'created pore saturation': np.ones(len(x)), 'pore pressure': p})
    through = run_model(exe, folder, cfg, 'through', timeout=timeout)
    mobility = through.read_field(0, 'permeability')/.001
    gradients = simplex_gradients(x, c)
    blocks = np.einsum('e,eik,ejk->eij', simplex_volumes(x, c)*mobility, gradients, gradients)
    matrix = np.zeros((len(x), len(x)))
    for ids, block in zip(c, blocks):
        matrix[np.ix_(ids, ids)] += block
    p[tip] = -(matrix[tip] @ p)/matrix[tip, tip]
    expected = -1000*through.time[1]*(matrix @ p)
    actual = through.read_field(1, 'fluid mass')-through.read_field(0, 'fluid mass')
    assert np.max(abs(expected)) > 1.e-11
    np.testing.assert_allclose(through.read_field(1, 'pore pressure')[tip], p[tip], rtol=3.e-4)
    np.testing.assert_allclose(actual, expected, atol=3.e-4*np.max(abs(expected)), rtol=0)


def check_connected_corners(exe, folder, timeout):
    """Connected saturated corners approach the zero-storage P1 pressure solution."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['mesh']['resolution'] = '.4'
    cfg['debug'] = {'dt': 'true'}
    cfg['mat'].update(hydraulic_perm='[1e-12]', fluid_visc='.001')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    x, c = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    incident = [(c == n).any(axis=1) for n in range(len(x))]
    patch = [set(c[mask].ravel()) for mask in incident]
    # Find a path with an independent conducting element at its first node.
    path = next([i, j, k] for i in range(len(x)) for j in sorted(patch[i] - {i})
                if np.any(incident[i] & ~incident[j]) for k in sorted(patch[j] - patch[i]))
    gradients = simplex_gradients(x, c)
    volumes = simplex_volumes(x, c)
    # Equal conductance scales create mutually coupled pressure rows.
    # In the graded case, consecutive rows relax on separated time scales.
    for tips, graded, tip_porosity in (
            (path[:2], True, 1.e-27), (path, True, 1.e-27),
            (path, False, 1.e-27), (path, False, 1.e-14)):
        corners = np.full(c.shape, .01)
        if graded:
            for order, n in enumerate(tips):
                corners[incident[n]] = .01**(order+1)
        corners[np.isin(c, tips)] = tip_porosity
        for case, p in [('tension', np.full(len(x), -1000.)), ('gradient', 50.*(1+x[:, 0]))]:
            name = case + (str(len(tips)) if graded else '-coupled') + f'-{tip_porosity:g}'
            p[tips] = 0.
            edit_checkpoint(folder/'seed.save.000000', replace={
                'created pore volume fractions': corners.ravel(),
                'structural porosity': corners.mean(axis=1),
                'created pore saturation': np.ones(len(x)), 'pore pressure': p})
            model = run_model(exe, folder, cfg, name, timeout=timeout)
            assert 'Hydraulic relaxed rows at step 1:' in (folder/(name+'.log')).read_text()
            # Solve the coupled steady rows independently of the relaxation order.
            mobility = model.read_field(0, 'permeability')/.001
            blocks = np.einsum('e,eik,ejk->eij', volumes*mobility, gradients, gradients)
            matrix = np.zeros((len(x), len(x)))
            for ids, block in zip(c, blocks):
                matrix[np.ix_(ids, ids)] += block
            rows = matrix[tips]
            p[tips] = np.linalg.solve(rows[:, tips], -(rows @ p))
            actual = model.read_field(1, 'pore pressure')
            np.testing.assert_allclose(actual, p, rtol=0 if case == 'tension' else 3.e-4, atol=1.e-5)
            mass = model.read_field(1, 'fluid mass')
            assert np.all(mass > 0)
            assert abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-12*mass.sum()
            if case == 'gradient':
                # Equilibrium pressure can coexist with through-flow.
                # Check each signed transfer against the low-pressure P1 limit.
                expected = -1000*(model.time[1]-model.time[0])*(matrix @ p)
                delta = mass-model.read_field(0, 'fluid mass')
                peak = np.max(abs(expected))
                assert peak > 0
                np.testing.assert_allclose(delta, expected, rtol=0, atol=3.e-4*peak)


def partial_pressure_reference(model, x, cells, corners, pressure, viscosity, bulk):
    """Freeze the geometry. Open pairs exchange mass using the full P1 gradient."""
    volumes = simplex_volumes(x, cells)
    gradients = simplex_gradients(x, cells)
    mobility = model.read_field(0, 'permeability')/viscosity
    share = volumes[:, None]*corners/cells.shape[1]
    pore_volume = np.bincount(cells.ravel(), weights=share.ravel(), minlength=len(x))
    wet = pore_volume > 0
    i, j = np.triu_indices(cells.shape[1], 1)
    opened = (corners[:, i] > 0) & (corners[:, j] > 0)
    left, right = cells[:, i][opened], cells[:, j][opened]
    faces = (gradients[:, i]-gradients[:, j])*(volumes*mobility/cells.shape[1])[:, None, None]

    def rate(time, p):
        gradient = np.einsum('ei,eid->ed', p[cells], gradients)
        flow = np.einsum('eid,ed->ei', faces, gradient)[opened]
        # The reference density cancels between flux and storage.
        rho = np.exp(p/bulk)
        mass = flow*np.where(flow >= 0, rho[left], rho[right])
        net = np.bincount(right, weights=mass, minlength=len(x))
        net -= np.bincount(left, weights=mass, minlength=len(x))
        net[wet] *= bulk/(rho[wet]*pore_volume[wet])
        return net

    sol = solve_ivp(rate, (0., model.time[1]-model.time[0]), pressure, method='Radau',
                    rtol=1.e-9, atol=1.e-7)
    assert sol.success
    return sol.y[:, -1]


def check_partial_pressure_rows(exe, folder, timeout):
    """A blocked corner must not impose the clock of another pair on a small pore."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['mesh']['resolution'] = '.4'
    cfg['debug'] = {'dt': 'true'}
    cfg['control']['has_moving_mesh'] = 'false'
    # Approach the rigid-frame limit so that the independent mass
    # law depends on liquid compressibility alone.
    cfg['mat'].update(hydraulic_perm='[1e-8]', fluid_visc='.001',
                      bulk_modulus='[2e13]', shear_modulus='[1e13]')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    x, cells = (seed.read_field(0, k) for k in ('coordinate', 'connectivity'))
    tip = max(cells[0], key=lambda n: (cells == n).sum())
    other = next(n for n in cells[0] if n != tip)
    for case in ('dry-neighbor', 'blocked-tip', 'single-corner', 'rapid-pressure'):
        pressure = 10.*(1+x[:, 0])
        fill = np.ones(len(x))
        corners = np.full(cells.shape, .01)
        corners[cells == tip] = 1.e-9
        if case == 'dry-neighbor':
            # A weak explicit connection next to a fast, intact element.
            corners[(cells == other).any(axis=1)] = 1.e-4
            corners[cells == tip] = 1.e-9
            corners[cells == other] = 0.
            pressure[other] = fill[other] = 0.
        elif case == 'blocked-tip':
            corners[0, cells[0] == tip] = 0.
        elif case == 'single-corner':
            corners[0, cells[0] != other] = 0.
        else:
            # A separate row is stable at the proposed step but the
            # density excursion makes a frozen exterior flux inaccurate.
            slow = np.linalg.norm(x-x[tip], axis=1).argmax()
            corners[cells == slow] = 1.5e-4
            pressure.fill(0.)
            pressure[slow] = -.15*cell_tests.FLUID
        edit_checkpoint(folder/'seed.save.000000', replace={
            'created pore volume fractions': corners.ravel(),
            'structural porosity': corners.mean(axis=1),
            'created pore saturation': fill, 'pore pressure': pressure})
        model = run_model(exe, folder, cfg, case, timeout=timeout)
        log = (folder/(case+'.log')).read_text()
        if case != 'rapid-pressure':
            assert 'Hydraulic exponential stages at step 1:' in log and 'retry at step' not in log
        expected = partial_pressure_reference(model, x, cells, corners, pressure, .001, cell_tests.FLUID)
        change = np.max(abs(expected-pressure))
        assert change > 0
        np.testing.assert_allclose(model.read_field(1, 'pore pressure'), expected, rtol=0, atol=.01*change)
        mass = model.read_field(1, 'fluid mass')
        assert np.all(mass >= 0) and abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-12*mass.sum()


def check_closure_strength(exe, folder, timeout):
    """Uniaxial strain in an initially intact cell, at rest before loading."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['control'].update(has_moving_mesh='false', has_local_time_stepping='false', has_shear_heating='true',
                          has_thermal_diffusion='true', has_thermal_pressurization='true',
                          has_darcy_heat_advection='true')
    cfg['mat'].update(rheology_type='elasto-plastic', hydraulic_perm='[0]')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    x, c = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    dual = lumped_volumes(x, c)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    # Two equal lateral stresses. The zero-dilation shear return has
    # principal plastic strains (-a, a/2, a/2). Tension returns axially.
    g = cell_tests.SHEAR
    lame = cell_tests.BULK - 2*g/3
    s = math.sin(math.radians(20))
    n = (1+s)/(1-s)
    drive = (2*g+(1-n)*lame)*1e-4-200*math.sqrt(n)
    a = drive/(g*(2+n))
    shear_work = .5*a*(2e-4*g-3*g*a)
    tensile_work = .5*300*(3e-5-300/(lame+2*g))
    for name, speed, work in [('shear', -.1, shear_work), ('tension', .03, tensile_work)]:
        cfg['bc']['vbc_val_z1'] = str(speed)
        if name == 'tension':
            cfg['mat'].update(cohesion0='[1e8]', cohesion1='[1e8]', max_tension='300')
        # A vented pore has zero gauge pressure. At initial suction of
        # 1 kPa the b=1 yield surface contains both elastic predictors.
        for state, phi, p in [('intact', 0., 0.), ('vented', 1e-30, 0.), ('filled', 1e-30, -1000.)]:
            fill = np.full(len(x), float(state == 'filled'))
            edit_checkpoint(folder/'seed.save.000000', replace={
                'created pore volume fractions': np.full(c.size, phi),
                'structural porosity': np.full(len(c), phi), 'created pore saturation': fill,
                'pore pressure': p*fill, 'fluid mass': 1000*math.exp(p/cell_tests.FLUID)*dual*phi*fill})
            model = run_model(exe, folder, cfg, name+'-'+state, timeout=timeout)
            yielded = model.read_field(1, 'plastic strain increment') > 0
            np.testing.assert_array_equal(yielded, state != 'filled')
            np.testing.assert_allclose(model.read_field(1, 'shear heating')*model.time[1],
                                       work if state != 'filled' else 0., rtol=1e-10, atol=1e-14)
            if name == 'tension' and state != 'filled':
                np.testing.assert_allclose(model.read_field(1, 'structural porosity'),
                                           -math.expm1(-2*tensile_work/300), rtol=1e-10)

    # For trapped liquid S/phi tends to 1/Kf + 3/(4G). The term
    # (b-alpha)^2/S dominates the dilatant edge return as phi -> 0.
    # The plastic volume shrinks with phi, while its pressure effect survives.
    cfg['mat'].update(dilation_angle0='[10]', dilation_angle1='[10]',
                      cohesion0='[100]', cohesion1='[100]', max_tension='1e9',
                      critical_state_porosity='[.1]')
    cfg['bc']['vbc_val_z1'] = '-.1'
    ratio = drive*(1/cell_tests.FLUID+3/(4*g))/(n-1)
    for phi in (1e-12, 1e-30, 1e-64):
        water = 1000*dual*phi
        edit_checkpoint(folder/'seed.save.000000', replace={
            'created pore volume fractions': np.full(c.size, phi),
            'structural porosity': np.full(len(c), phi), 'created pore saturation': np.ones(len(x)),
            'pore pressure': np.zeros(len(x)), 'fluid mass': water})
        model = run_model(exe, folder, cfg, f'trapped-{phi}', timeout=timeout)
        np.testing.assert_allclose(model.read_field(1,'structural porosity')/phi-1,
                                   ratio, rtol=1e-8, atol=0.)
        np.testing.assert_allclose(model.read_field(1,'fluid mass'), water, rtol=1e-10, atol=0.)
        p = model.read_field(1,'pore pressure')
        if phi == 1e-12:
            assert np.all(p < 0)
            reference = p
        else:
            np.testing.assert_allclose(p, reference, rtol=1e-8, atol=0.)


def check_mixed_work(exe, folder, timeout):
    """A tensile return in a mixture of saturated rock and vented openings."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['control'].update(has_moving_mesh='false', has_local_time_stepping='false', has_shear_heating='true',
                          has_thermal_diffusion='true', has_thermal_pressurization='true',
                          has_darcy_heat_advection='true')
    cfg['mat'].update(rheology_type='elasto-plastic', hydraulic_perm='[0]', num_materials='2',
                      biot_coeff='[1,0]', cohesion0='[1e8]', cohesion1='[1e8]', max_tension='300')
    cfg['ic'].update(porosity_by_mattype='[.25,0]', mattype_option='1', num_mattype_layers='2',
                     layer_mattypes='[0,1]', mattype_layer_depths='[.5]', pore_pressure_value='-100')
    cfg['bc']['vbc_val_z1'] = '.03'
    model = run_model(exe, folder, cfg, 'contact', timeout=timeout)
    host = model.read_field(0, 'structural porosity')/.25
    assert np.any((host > 0) & (host < 1))
    np.testing.assert_array_equal(model.read_field(1, 'created pore saturation'), 0.)
    # Only the host carries suction. At the cap sigma_zz + q = 300 Pa,
    # and only the axial plastic strain contributes to midpoint work.
    q = -100*host
    axial = 300-q
    plastic = .03*model.time[1] - axial/(cell_tests.BULK+4*cell_tests.SHEAR/3)
    expected = (.5*axial+q)*plastic
    np.testing.assert_allclose(model.read_field(1,'shear heating')*model.time[1],
                               expected, rtol=1e-10, atol=1e-14)


def check_pressure_faces(exe, folder, timeout):
    """A wet element must expose a facet to feel the pressure boundary."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['control']['has_moving_mesh'] = 'false'
    cfg['bc'].update(vbc_val_z1='-.1', hbc_val_z1='0')
    cfg['mat'].update(rheology_type='elasto-plastic', critical_state_porosity='[.1]',
                      dilation_angle0='[10]', dilation_angle1='[10]', hydraulic_perm='[0]')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    x, conn = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    top = np.isclose(x[conn,-1], 0.)
    count = top.sum(axis=1)
    volume = simplex_volumes(x, conn)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    for name, corners in [('point', 1), ('face', x.shape[1])]:
        e = np.flatnonzero(count == corners)[0]
        phi, fill = np.zeros(len(conn)), np.zeros(len(x))
        phi[e], fill[conn[e]] = .0001, 1.
        edit_checkpoint(folder/'seed.save.000000', replace={
            'created pore volume fractions': np.repeat(phi, conn.shape[1]),
            'structural porosity': phi, 'created pore saturation': fill,
            'fluid mass': 1000*lumped_volumes(x, conn, volume*phi)})
        cfg['bc']['hbc_z1'] = '0'
        free = run_model(exe, folder, cfg, name+'-free', timeout=timeout)
        cfg['bc']['hbc_z1'] = '2'
        fixed = run_model(exe, folder, cfg, name+'-fixed', timeout=timeout)
        nodes = conn[e,top[e]]
        assert np.all(free.read_field(1, 'pore pressure')[nodes] < 0)
        if name == 'point':
            for key in ('structural porosity', 'pore pressure', 'stress', 'fluid mass'):
                np.testing.assert_array_equal(fixed.read_field(1, key), free.read_field(1, key))
        else:
            np.testing.assert_array_equal(fixed.read_field(1, 'pore pressure')[nodes], 0.)
            assert fixed.read_field(1, 'structural porosity')[e] > free.read_field(1, 'structural porosity')[e]


def check_wet_dilation(exe, folder, timeout, *, tau=None):
    """Axial compression on the Mohr-Coulomb edge with two equal lateral stresses."""
    folder.mkdir()
    cfg = corner_configuration()
    cfg['bc']['vbc_val_z1'] = '-.1'
    cfg['mat'].update(rheology_type='elasto-plastic', critical_state_porosity='[.1]',
                      dilation_angle0='[10]', dilation_angle1='[10]', fluid_visc='.001')
    if tau is not None:
        cfg['mat'].update(rheology_type='elasto-duvautlions', duvaut_lions_time=f'[{tau}]')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    conn = seed.read_field(0, 'connectivity')
    full = np.ones_like(seed.read_field(0, 'pore pressure'))
    phi, p0 = .0001, 1000.
    edit_checkpoint(folder/'seed.save.000000', replace={
        'created pore volume fractions': np.full(conn.size, phi),
        'structural porosity': np.full(len(conn), phi),
        'created pore saturation': full, 'pore pressure': p0*full})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed',
                      restarting_from_frame='0', max_steps='1')
    for name, perm in [('sealed', '0'), ('mobile', '.01')]:
        cfg['mat']['hydraulic_perm'] = '['+perm+']'
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        k = model.read_field(0, 'drained bulk modulus')
        g = model.read_field(0, 'drained shear modulus')
        alpha = 1-k/cell_tests.BULK
        storage = phi/cell_tests.FLUID + (alpha-phi)/cell_tests.BULK
        modulus = (1-alpha)**2/storage
        if name == 'mobile':
            # Integrate the frozen-neighbour impulse response independently.
            gradients = simplex_gradients(model.read_field(0,'coordinate'), conn)
            mobility = model.read_field(0, 'permeability')/.001
            x = (.001*conn.shape[1]*mobility/storage)[:,None]*(gradients**2).sum(axis=2)
            assert np.all(x > 0)
            modulus *= np.mean([[quad(lambda t: math.exp(-t*r), 0, 1)[0] for r in row]
                                for row in x], axis=1)
        # Plastic principal strains are proportional to (-1, m/2, m/2).
        sf, sd = math.sin(math.radians(20)), math.sin(math.radians(10))*(1-phi/.1)
        n, m = (1+sf)/(1-sf), (1+sd)/(1-sd)
        lame = k-2*g/3
        drive = (2*g+(1-n)*lame)*1.e-4 - 200*math.sqrt(n) + (n-1)*p0
        # The hydraulic feedback sees only the accepted plastic volume.
        dt = model.time[1]
        w = dt/(dt+tau) if tau is not None else 1.
        volume = w*(m-1)*drive/(g*(2+n*m)+(n-1)*(m-1)*(lame+w*modulus))
        actual = model.read_field(1, 'structural porosity')
        np.testing.assert_allclose(actual-phi, -(1-phi)*np.expm1(-volume), rtol=1.e-8)
        assert abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-10
        if name == 'sealed' and not tau:
            assert np.all(model.read_field(1, 'pore pressure') < 0)


def seed_opening_tip(exe, folder, cfg, pressure, timeout):
    """Leave the farthest corner empty, with all other corners at the inlet pressure."""
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    c = seed.read_field(0, 'connectivity')
    tip = seed.read_field(0, 'coordinate')[:, 0].argmax()
    fill = np.ones_like(seed.read_field(0, 'pore pressure'))
    fill[tip] = 0
    corners = np.where(c == tip, 0., .01)
    edit_checkpoint(folder/'seed.save.000000', replace={
        'created pore volume fractions': corners.ravel(),
        'structural porosity': corners.mean(axis=1),
        'created pore saturation': fill, 'pore pressure': pressure*fill})
    return seed, c, tip, fill, corners


TipSupply = namedtuple('TipSupply', 'c tip corners x pressure inlet density')


def check_tip_supply(model, c, tip, corners, fill, pressure, bulk, active):
    # Supply-limited first step. The other corners all have the same
    # pressure, so the P1 inlet carries their common upstream density.
    x = model.read_field(1, 'coordinate')
    g = simplex_gradients(x, c)
    mobility = model.read_field(0, 'permeability')/.001
    grad_p = np.einsum('eij,ei->ej', g, pressure*fill[c])
    q = -mobility[:, None]*grad_p
    inlet = np.einsum('eij,ej->ei', g, q)*(c == tip)
    density = 1000*math.exp(pressure/bulk)
    if active is not None:
        inlet *= active[:, None]
    expected = model.time[1]*density*(simplex_volumes(x, c) @ inlet.sum(axis=1))
    assert expected > 0
    np.testing.assert_allclose(model.read_field(1, 'fluid mass')[tip], expected, rtol=1.e-10)
    assert model.read_field(1, 'pore pressure')[tip] == 0
    assert 0 < model.read_field(1, 'created pore saturation')[tip] < 1
    if active is None:
        assert model.read_field(2, 'fluid mass')[tip] > expected
        assert abs(model.read_field(2, 'fluid mass balance')[-1]) < 1.e-10
    return TipSupply(c, tip, corners, x, pressure, inlet, density)


def check_tip_feedback(exe, folder, cfg, timeout, tau, model, supply, k, shear, n, drive):
    """Compare the relaxed shear return before and after the tip fills."""
    c, tip, corners, x, pressure, inlet, density = supply
    patch = (c == tip).any(axis=1)
    fixed = np.all((c == tip) | (x[c, 0] == 0), axis=1)
    assert fixed.any() and (patch & ~fixed).any()
    strain = model.read_field(1, 'plastic strain')
    # With the other corners held at fixed pressure, the first dry
    # return is D/A. Supply 3/4 of its dilation during the active
    # fraction of the step, between the w=1 and w=1/2 thresholds.
    v = c.shape[1]
    sd = math.sin(math.radians(10))*(1-corners[fixed].mean(axis=1)/.1)
    m = (1+sd)/(1-sd)
    a = shear[fixed]*(2+n*m)+(n-1)*(m-1)*(k[fixed]-2*shear[fixed]/3)
    drive = drive[fixed]
    dry = (m-1)*drive/a
    supply = v*inlet[fixed].sum(axis=1)*model.time[1]*density/1000
    factor = .75*dry[0]/supply[0]
    reference = json.loads(cfg['mat']['hydraulic_perm'])[0]
    cfg['mat']['hydraulic_perm'] = f'[{factor*reference}]'
    crossed = run_model(exe, folder, cfg, 'crossed', timeout=timeout)
    supply *= factor
    w = model.time[1]/(model.time[1]+tau)
    # At zero initial storage the pressure response is 1/(D*r*dt).
    # Feedback starts only after the tip fills.
    wet = supply > w*dry
    shift = wet*(n-1)*pressure*(density/1000)/v
    gamma = w*(drive+shift)/(a+w*shift*(m-1)/supply)
    norm = (1+m/2)/2 if v == 3 else np.sqrt((1+m*m/2-2*(m-1)**2/9)/2)
    np.testing.assert_allclose(crossed.read_field(1, 'plastic strain')[fixed], norm*gamma, rtol=1.e-8)
    saturation = crossed.read_field(1, 'created pore saturation')[tip]
    pressure_tip = crossed.read_field(1, 'pore pressure')[tip]
    if tau == 0:
        assert not wet.any() and 0 < saturation < 1 and pressure_tip == 0
    else:
        assert wet.all() and saturation == 1 and pressure_tip > 0
    assert abs(crossed.read_field(1, 'fluid mass balance')[-1]) < 1.e-10
    return strain[patch], strain[fixed].mean()


def check_stiff_inlet(model, folder, connectivity, tip, pressure, slower):
    assert model.read_field(1, 'fluid mass')[tip] > 0
    saturation = model.read_field(1, 'created pore saturation')[tip]
    p = model.read_field(1, 'pore pressure')[tip]
    if not slower:
        # Use the axial Mohr-Coulomb edge where all other corners
        # have fixed pressure. At the tip S=0, so the Darcy response
        # to plastic volume is 1/(D dt). The effective intercept is
        # negative and a shear-only trial cannot supply this response.
        x = model.read_field(0, 'coordinate')
        at_tip = connectivity == tip
        patch = (at_tip.sum(axis=1) == 1) & np.all(at_tip | (x[connectivity,0] == 0), axis=1)
        assert patch.any()
        nodes_per_element = connectivity.shape[1]
        bulk_modulus = model.read_field(0, 'drained bulk modulus')[patch]
        shear_modulus = model.read_field(0, 'drained shear modulus')[patch]
        grad = simplex_gradients(x,connectivity)[patch][at_tip[patch]]
        mobility = model.read_field(0, 'permeability')[patch]/.001
        conductance = nodes_per_element*mobility*(grad**2).sum(axis=1)
        sf = math.sin(math.radians(20))
        sd = math.sin(math.radians(10))*(1-.01*(nodes_per_element-1)/(nodes_per_element*.1))
        n, m = (1+sf)/(1-sf), (1+sd)/(1-sd)
        intercept = 200*math.sqrt(n)-(n-1)*(nodes_per_element-1)*pressure/nodes_per_element
        assert intercept < 0
        lame = bulk_modulus-2*shear_modulus/3
        drive = (2*shear_modulus+(1-n)*lame)*2*model.time[1]-intercept
        drive += (n-1)*pressure*math.exp(pressure/cell_tests.FLUID)/nodes_per_element
        feedback = 1/(nodes_per_element*conductance*model.time[1])
        gamma = drive/(shear_modulus*(2+n*m)+(n-1)*(m-1)*(lame+feedback))
        # The plastic principal strains are gamma*(-1,m/2,m/2).
        norm = (1+m/2)/2 if nodes_per_element == 3 else math.sqrt((1+m*m/2-2*(m-1)**2/9)/2)
        np.testing.assert_allclose(model.read_field(1,'plastic strain')[patch], norm*gamma, rtol=1.e-8)
    if slower and model.read_field(0,'coordinate').shape[1] == 2:
        assert 0 < saturation < 1 and p == 0
    else:
        assert saturation == 1 and 0 < p < pressure
        log = (folder/'opening.log').read_text()
        assert 'Hydraulic Euler startup steps at step 1:' in log
        assert 'Hydraulic RKL2 stages at step 1:' in log


def check_opening_clock(exe, folder, cfg, c, tip, contact, timeout):
    # The full step crosses yield before the next forecast.
    initial_inertial_scaling = 2000.
    cfg['control'].update(fixed_dt='0', dt_fraction='1', characteristic_speed='.1',
                          inertial_scaling=repr(initial_inertial_scaling),
                          hydraulic_dt_multiplier='128')
    cfg['mat']['hydraulic_perm'] = '[1e-4]'
    first = run_model(exe, folder, cfg, 'first-step', timeout=timeout)
    assert np.all(contact < first.time[1])
    assert first.read_field(1, 'fluid mass')[tip] > 0
    assert abs(first.read_field(1, 'fluid mass balance')[-1]) < 1.e-10

    # Set the pseudo-wave interval from the measured contact window so its
    # first interval ends before every contact and the second ends after all.
    earliest_contact = float(np.min(contact))
    latest_contact = float(np.max(contact))
    assert 0 < earliest_contact and latest_contact < 2*earliest_contact, (
        f'contact window cannot fit in two equal intervals: '
        f'{earliest_contact:.17g}..{latest_contact:.17g} s')
    target_interval = math.sqrt(earliest_contact*latest_contact/2)
    cfg['control']['inertial_scaling'] = repr(
        initial_inertial_scaling*first.time[1]/target_interval)
    # Pressure coupling can shorten the post-contact steps. Allow enough
    # physical time for the tip to fill in either dimension.
    cfg['sim']['max_steps'] = '12'
    for name, perm in [('vented', '1e-4'), ('filled', '2e-4')]:
        cfg['mat']['hydraulic_perm'] = '['+perm+']'
        auto = run_model(exe, folder, cfg, name, timeout=timeout)
        dt = np.diff(auto.time)
        assert np.all((dt[0] < contact) & (contact < 2*dt[0])), (
            f'{name} first interval {dt[0]:.17g} s does not bracket '
            f'contact window {earliest_contact:.17g}..{latest_contact:.17g} s')
        wet = next((i for i in range(1,len(dt)) if auto.read_field(i, 'fluid mass')[tip] > 0), None)
        assert wet is not None and 1 < wet < len(dt), (
            f'{name} tip did not fill within {len(dt)} mechanics intervals')
        assert np.all((dt[1:wet] > 0) & (dt[1:wet] <= dt[0]/4*(1+1.e-4)))
        saturation = auto.read_field(wet, 'created pore saturation')[tip]
        p = auto.read_field(wet, 'pore pressure')[tip]
        assert 0 < saturation <= 1
        # The supplied volume does not guarantee the same saturation state
        # in 2D and 3D. A partial opening is vented; a filled one stores
        # pressure and must retain the coupled wave bound.
        if saturation < 1:
            assert p == 0
        else:
            assert p > 0
        # Even a vented tip can be coupled through pressure-bearing neighbors.
        assert 0 < dt[wet] <= dt[0]/4*(1+1.e-4)
        assert abs(auto.read_field(wet, 'fluid mass balance')[-1]) < 1.e-10
    # Automatic coupling chooses its own outer interval. Check its contact
    # forecast independently; it need not match the explicitly capped run.
    cfg['control']['hydraulic_dt_multiplier'] = '0'
    cfg['sim']['max_steps'] = '12'
    uncapped = run_model(exe, folder, cfg, 'uncapped', timeout=timeout)
    wet = next(i for i in range(1,len(uncapped.time))
               if uncapped.read_field(i, 'fluid mass')[tip] > 0)
    assert wet < len(uncapped.time)-1, 'tip must stay wet for a following coupled interval'
    first = contact[np.any(c == tip,axis=1)].min()
    assert uncapped.time[wet-1] <= first <= uncapped.time[wet]
    h = np.diff(uncapped.time)
    # The interval that first reaches the opening may remain at the coarse
    # wave step: before contact its storage is dry, so the coupled pressure
    # bound does not apply. Once water enters, the next interval must honor
    # the same pressure-wave limit as the explicitly capped runs.
    assert h[wet] > 0 and h[wet] <= h[0]/4*(1+1.e-4)
    assert abs(uncapped.read_field(wet, 'fluid mass balance')[-1]) < 1.e-10
    # Restart from the forecast, before any water enters.
    cfg['sim'].update(restarting_from_modelname=uncapped.modelname, restarting_from_frame='1')
    resumed = run_model(exe, folder, cfg, 'resumed', timeout=timeout)
    assert compare_continuation(folder,uncapped.modelname,resumed) > 0


def opening_tip_configuration(loading, tau, stiff, slower):
    cfg = corner_configuration()
    pressure = 10000 if stiff else 1000
    if loading in ('shear', 'reverse'):
        pressure = 100  # Start strictly inside the shear surface.
    inlet = '[2e-5]' if slower else '[8e-5]'
    cfg['mat'].update(hydraulic_perm=inlet if stiff else '[1e-14]', rheology_type='elasto-plastic',
                      dilation_angle0='[10]', dilation_angle1='[10]')
    cfg['bc'].update(vbc_val_z1='-2' if stiff else '-.2', hbc_x0='2', hbc_val_x0=str(pressure))
    if tau is not None:
        # A compressible liquid keeps the explicit filling test short.
        cfg['mat'].update(rheology_type='elasto-duvautlions', duvaut_lions_time=f'[{tau}]',
                          critical_state_porosity='[.1]', fluid_bulk_modulus='1e4')
    if loading:
        cfg['control']['has_moving_mesh'] = 'false'
    if loading == 'tension':
        tension = 3000
        cfg['bc'].update(vbc_val_z1='.1', vbc_z1='1', stress_bc_z1='0')
        cfg['mat'].update(cohesion0='[1e9]', cohesion1='[1e9]', max_tension=str(tension))
    if stiff:
        cfg['debug'] = {'dt': 'true'}
        if not slower:
            cfg['mat']['critical_state_porosity'] = '[.1]'
    return cfg, pressure


def check_opening_tip(exe, folder, timeout, *, stiff=False, loading=None, slower=False, tau=None):
    """A closed corner admits water in proportion to supply as it opens."""
    if tau is not None and loading != 'shear':
        raise ValueError('The relaxation reference requires shear loading.')
    folder.mkdir()
    cfg, pressure = opening_tip_configuration(loading, tau, stiff, slower)
    seed, c, tip, fill, corners = seed_opening_tip(exe, folder, cfg, pressure, timeout)
    if loading == 'reverse':
        # Start on the extension face. Axial compression first unloads
        # the cell, then crosses the opposite shear face.
        sine = math.sin(math.radians(20))
        n = (1+sine)/(1-sine)
        axial = (200*math.sqrt(n)-(n-1)*pressure*fill[c].mean(axis=1))/n
        stress = seed.read_field(0, 'stress').copy()
        stress[:, int(seed.ndims)-1] = axial
        edit_checkpoint(folder/'seed.save.000000', replace={'stress': stress})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed',
                      restarting_from_frame='0', max_steps='1' if stiff or loading else '2')
    model = run_model(exe, folder, cfg, 'opening', timeout=timeout)
    opened = model.read_field(1, 'created pore volume fractions').reshape(c.shape)
    assert np.all(opened[c == tip] > 0)
    assert abs(model.read_field(1, 'fluid mass balance')[-1]) < 1.e-10
    if stiff:
        check_stiff_inlet(model, folder, c, tip, pressure, slower)
        return None
    active = None
    if loading:
        # Affine loading with fixed lateral strain.
        # Solve the effective stress criterion along the elastic path.
        k = model.read_field(0, 'drained bulk modulus')
        shear = model.read_field(0, 'drained shear modulus')
        mean_p = pressure*fill[c].mean(axis=1)
        if loading == 'tension':
            margin = float(cfg['mat']['max_tension'])-mean_p
            trial = (k+4*shear/3)*.1*model.time[1]
        else:
            sine = math.sin(math.radians(20))
            n = (1+sine)/(1-sine)
            margin = 200*math.sqrt(n)-(n-1)*mean_p
            if loading == 'reverse':
                margin += axial
            trial = (2*shear+(1-n)*(k-2*shear/3))*.2*model.time[1]
        active = 1-margin/trial
        assert np.all((0 < active) & (active < 1))
    bulk = float(cfg['mat']['fluid_bulk_modulus'])
    supply = check_tip_supply(model, c, tip, corners, fill, pressure, bulk, active)
    if loading == 'tension':
        contact = margin/((k+4*shear/3)*.1)
        check_opening_clock(exe, folder, cfg, c, tip, contact, timeout)
    if tau is not None:
        return check_tip_feedback(exe, folder, cfg, timeout, tau, model, supply,
                                  k, shear, n, trial-margin)
    return None


def relaxed_opening_checks(exe, out, timeout=600):
    """At first yield, relaxation scales plastic strain but leaves the Darcy exposure time unchanged."""
    out.mkdir()
    dt = float(corner_configuration()['control']['fixed_dt'])
    for ratio in (0, 1, 9):
        tau = ratio*dt
        check_wet_dilation(exe, out/f'wet-{ratio}', timeout, tau=tau)
        strain, free = check_opening_tip(exe, out/f'tip-{ratio}', timeout, loading='shear', tau=tau)
        if ratio == 0:
            assert np.all(strain > 0)
            instant, unopposed = strain, free
            assert strain.min() < unopposed
        else:
            # On the same shear edge, strain = D / (A/w + H). The cell
            # with prescribed neighbours has H = 0. Eliminate H separately
            # for every other cell using its instantaneous return.
            expected = 1/(1/instant + ratio/unopposed)
            np.testing.assert_allclose(strain, expected, rtol=1.e-9)
            np.testing.assert_allclose(free, unopposed/(1+ratio), rtol=1.e-9)
    return dict(passed=True)


def opening_checks(exe, out, timeout=600):
    """Opening, wetting and undrained strength at hydraulic boundaries."""
    out.mkdir()
    check_corner_limit(exe, out/'corners', timeout)
    check_closure_strength(exe, out/'closure-strength', timeout)
    check_mixed_work(exe, out/'mixed-work', timeout)
    check_filling_limit(exe, out/'filling', timeout)
    check_wet_dilation(exe, out/'dilation', timeout)
    check_pressure_faces(exe, out/'pressure-faces', timeout)
    check_relaxed_corner(exe, out/'relaxation', timeout)
    check_connected_corners(exe, out/'connected-corners', timeout)
    check_partial_pressure_rows(exe, out/'partial-rows', timeout)
    check_opening_tip(exe, out/'opening-tip', timeout)
    for loading in ('tension', 'shear', 'reverse'):
        check_opening_tip(exe, out/('delayed-'+loading), timeout, loading=loading)
    check_vented_front(exe, out/'front', timeout)
    return dict(passed=True)


def surface_checks(exe, out, timeout=600):
    """Surface diffusion exchanges sediment and water without straining stationary rock."""
    out.mkdir()
    results = {}
    # The fast case exceeds the projected Euler interval on both meshes.
    # The conserved inventories below must see only the net displacement.
    cases = [('explicit', 'explicit', False, .25, .25, 8.),
             ('layered', 'explicit', True, .25, .25, 8.),
             ('fast-layered', 'explicit', True, .25, .25, 375.),
             ('pt', 'pt', True, .25, .35, 8.),
             ('intact', 'explicit', False, 0., .35, 8.),
             ('deposit', 'explicit', False, .25, 0., .5)]
    for name, method, thermal, initial, sediment, diffusivity in cases:
        layered = thermal and initial == sediment
        folder = out/name
        folder.mkdir()
        cfg = cell_tests.moving_surface_configuration(method, 0)
        cfg['sim'].update(max_steps='4', output_step_interval='1')
        cfg['mesh'].update(resolution='.5', smallest_size='.5', largest_size='.5',
                           conservative_material_remap='true')
        cfg['control'].update(fluid_mass_option='1', porosity_evolution_option='2',
                              surface_diffusivity=str(diffusivity), gravity='0', fixed_dt='.001',
                              has_thermal_diffusion=str(thermal), has_darcy_heat_advection=str(thermal),
                              has_thermal_pressurization=str(thermal))
        reset_boundaries(cfg['bc'], tbc='0', hbc='0')
        cfg['bc'].update(vbc_val_z1='0', surface_temperature='273', mantle_temperature='273')
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='0', temperature_option='4',
                         temperature_background='273', temperature_anomaly_amplitude='0')
        cfg['mat'].update(fluid_rho0='1000', rho0='[2600]', alpha='[0]', fluid_alpha='0',
                          heat_capacity='[800]', fluid_heat_capacity='4180', therm_cond='[0]')
        if layered:
            cfg['sim']['max_steps'] = '1'
            cfg['ic'].update(mattype_option='1', layer_mattypes='[0,1]', mattype_layer_depths='[.5]',
                             num_mattype_layers='2', porosity_by_mattype='[.25,.25]')
            cfg['mat'].update(num_materials='2', mattype_sediment='1', biot_coeff='[1,1]',
                              rho0='[2600,3200]', heat_capacity='[800,1200]')
        elif initial != sediment:
            cfg['mat'].update(num_materials='2', mattype_sediment='1',
                              biot_coeff=repr([int(initial > 0), int(sediment > 0)]))
            cfg['ic']['porosity_by_mattype'] = repr([initial, sediment])
        if sediment == 0:
            # Deposit on only part of the mesh between full MPI redistributions.
            cfg['mesh'].update(resolution='.125', smallest_size='.125', largest_size='.125',
                               quality_check_step_interval='10')
        seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
        x, c = (seed.read_field(0, name) for name in ('coordinate', 'connectivity'))
        x[:, -1] += .15*x[:, 0]*(x[:, -1]+1)
        volumes = simplex_volumes(x, c)
        dual = lumped_volumes(x, c, volumes)
        material = seed.read_field(0, 'material').astype(int) if layered else np.zeros(len(c), int)
        density = np.array([2600., 3200.])[material]
        heat = np.array([800., 1200.])[material]
        solid = lumped_volumes(x, c, volumes*(1-initial)*density)
        capacity = lumped_volumes(x, c, volumes*(1-initial)*density*heat)
        edit_checkpoint(folder/'seed.save.000000', replace={'coordinate': x, 'coord0': x,
                        'fluid mass': 1000*initial*dual, 'solid mass': solid,
                        'solid heat capacity': capacity})
        cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
        cfg['control']['surface_process_option'] = '1'
        if layered:
            cfg['mesh']['conservative_material_remap'] = 'false'
            expect_exit(exe, folder, 'nonconservative', cfg, 11,
                        message='requires conservative material fractions')
            del cfg['mesh']['conservative_material_remap']
        model = run_model(exe, folder, cfg, 'slope', timeout=timeout)
        if name == 'explicit':
            results['surface-coupling'] = surface_coupling_check(
                exe, folder, copy.deepcopy(cfg), model.ndims, timeout)
        phi = np.full(len(c), initial)
        for frame in model.frames[1:]:
            get = lambda key: model.read_field(frame, key)
            after = simplex_volumes(get('coordinate'), c)
            dv = after-volumes
            assert dv.min() < -1e-6 and dv.max() > 1e-6
            incoming = np.maximum(dv, 0)
            outgoing = np.minimum(dv, 0)
            exchange = 1000*(incoming*sediment+outgoing*phi).sum()
            # Integrate each material's actual swept volume independently.
            erosion = outgoing*(1-phi)*density
            deposit = incoming*(1-sediment)*(3200 if layered else 2600)
            solid += lumped_volumes(x, c, erosion+deposit)
            capacity_change = erosion*heat + deposit*(1200 if layered else 800)
            capacity += lumped_volumes(x, c, capacity_change)
            phi += (sediment-phi)*incoming/after
            volumes = after
            np.testing.assert_allclose(get('pore pressure'), 0, atol=1e-6)
            np.testing.assert_allclose(get('stress'), 0, atol=1e-6)
            for field in ('porosity', 'structural porosity'):
                np.testing.assert_allclose(get(field), phi, rtol=0, atol=2e-14)
            np.testing.assert_allclose(get('solid mass'), solid, rtol=2e-13)
            np.testing.assert_allclose(get('solid heat capacity'), capacity, rtol=2e-13)
            np.testing.assert_allclose(get('fluid mass'), 1000*lumped_volumes(x, c, phi*after),
                                       rtol=2e-13, atol=1e-12)
            np.testing.assert_allclose(get('fluid mass balance')[[0,3]], exchange, rtol=0, atol=1e-10)
            if thermal:
                np.testing.assert_allclose(get('temperature'), 273, rtol=0, atol=1e-10)
                sensible_heat = 273*(capacity_change.sum() + 4180*exchange)
                np.testing.assert_allclose(get('sensible energy balance')[[0, 3]], sensible_heat,
                                           rtol=0, atol=1e-5)
        if layered:
            assert len(np.unique(material)) == 2
            results[folder.name] = dict(ndims=int(model.ndims), steps=1)
            continue
        cfg['sim'].update(restarting_from_modelname='slope', restarting_from_frame='2')
        resumed = run_model(exe, folder, cfg, 'resumed', timeout=timeout)
        assert compare_continuation(folder, 'slope', resumed) > 0
        results[folder.name] = dict(ndims=int(model.ndims), steps=len(model.frames)-1)
    results['created-pores-pressure-temperature'] = surface_opening_check(
        exe, out/'created-pores-pressure-temperature', timeout)
    return write_summary(out, results)


def surface_coupling_check(exe, folder, cfg, dim, timeout):
    """Compress the sloping column while sediment and pore water move."""
    cfg['bc']['vbc_val_z1'] = '-.01'
    cfg['mat']['hydraulic_perm'] = '[1e-10]'
    # On the projected half-unit grid these rates give a 1 ms coupling
    # interval in both dimensions. The mechanical limit exceeds 8 ms.
    cfg['control']['surface_diffusivity'] = str(12.5 if dim == 2 else 12.5/3)

    def solve(name, dt, steps):
        cfg['control']['fixed_dt'] = str(dt)
        cfg['sim'].update(max_steps=str(steps), output_step_interval=str(steps))
        model = run_model(exe, folder, cfg, name, timeout=timeout)
        np.testing.assert_allclose(scan_frames(model.modelname)[-1]['time'], .008, rtol=1e-7)
        last = model.frames[-1]
        assert abs(model.read_field(last, 'fluid mass balance')[-1]) < 1e-10
        return {field: model.read_field(last, field)
                for field in ('coordinate', 'stress', 'pore pressure', 'fluid mass')}

    coarse = solve('surface-only-substeps', .008, 1)
    coupled = solve('automatic-coupling', 0, 8)
    reference = solve('fine-coupling', .008/256, 256)
    errors = {}
    for field, target in reference.items():
        large = float(np.max(np.abs(coarse[field] - target)))
        small = float(np.max(np.abs(coupled[field] - target)))
        assert small < large, (field, small, large)
        errors[field] = [large, small]
    return errors


def surface_opening_check(exe, folder, timeout):
    """Check opened-pore dilution and thermally expanded sediment exchange."""
    folder.mkdir()
    cfg = cell_tests.moving_surface_configuration('explicit', 0)
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    cfg['mesh'].update(resolution='.5', smallest_size='.5', largest_size='.5',
                       conservative_material_remap='true')
    cfg['control'].update(fluid_mass_option='1', porosity_evolution_option='2', gravity='0',
                          fixed_dt='.001', surface_diffusivity='8', has_thermal_diffusion='true',
                          has_darcy_heat_advection='true', has_thermal_pressurization='true')
    reset_boundaries(cfg['bc'], tbc='0', hbc='0')
    cfg['bc'].update(vbc_val_z1='0', surface_temperature='273', mantle_temperature='273')
    cfg['ic'].update(porosity_by_mattype='[0,.35]', pore_pressure_option='2', pore_pressure_value='50000',
                     temperature_option='4', temperature_background='273', temperature_anomaly_amplitude='0')
    cfg['mat'].update(num_materials='2', mattype_sediment='1', rheology_type='elasto-plastic',
                      critical_state_porosity='[.5,.5]', biot_coeff='[0,.6]', hydraulic_perm='[0,0]',
                      fluid_rho0='1000', fluid_bulk_modulus='1e8', fluid_alpha='.0002',
                      rho0='[2600,3200]', alpha='[3e-5,5e-5]', heat_capacity='[800,1200]',
                      cohesion0='[1e9,1e9]', cohesion1='[1e9,1e9]',
                      fluid_heat_capacity='4180', therm_cond='[0,0]')
    seed = run_model(exe, folder, cfg, 'seed', timeout=timeout)
    x, conn = (seed.read_field(0, name) for name in ('coordinate', 'connectivity'))
    x[:, -1] += .15*x[:, 0]*(x[:, -1]+1)
    volume = simplex_volumes(x, conn)
    created = .03
    pressure = np.full(len(x), 50000.)
    z = x[:, -1]
    temperature = 263. + 30.*(z-z.min())/(z.max()-z.min())
    rho_fluid = 1000.*np.exp(pressure/1e8-.0002*(temperature-273.))
    created_water_volume = lumped_volumes(x, conn, volume*created)
    host_temperature = temperature[conn].mean(axis=1)
    host_density = 2600.*(1-3e-5*(host_temperature-273.))
    solid_mass = lumped_volumes(x, conn, volume*(1-created)*host_density)
    solid_capacity = lumped_volumes(x, conn, volume*(1-created)*host_density*800.)
    edit_checkpoint(folder/'seed.save.000000', replace={
        'coordinate': x, 'coord0': x, 'pore pressure': pressure, 'temperature': temperature,
        'created pore volume fractions': np.full(conn.size, created),
        'created pore saturation': np.ones(len(x)), 'structural porosity': np.zeros(len(conn)),
        'fluid mass': rho_fluid*created_water_volume,
        'solid mass': solid_mass, 'solid heat capacity': solid_capacity})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')

    reference_cfg = copy.deepcopy(cfg)
    reference_cfg['control']['surface_process_option'] = '0'
    reference = run_model(exe, folder, reference_cfg, 'reference', timeout=timeout)
    cfg['control']['surface_process_option'] = '1'
    surface = run_model(exe, folder, cfg, 'surface', timeout=timeout)
    assert reference.ndims == surface.ndims
    np.testing.assert_array_equal(surface.read_field(1, 'pore pressure'),
                                  reference.read_field(1, 'pore pressure'))
    np.testing.assert_array_equal(surface.read_field(1, 'temperature'),
                                  reference.read_field(1, 'temperature'))
    x_before = reference.read_field(1, 'coordinate')
    x_after = surface.read_field(1, 'coordinate')
    volume_before = simplex_volumes(x_before, conn)
    volume_after = simplex_volumes(x_after, conn)
    change = volume_after-volume_before
    assert change.min() < -1e-8 and change.max() > 1e-8

    pore_name = 'created pore volume fractions'
    pore_before = checkpoint_arrays(folder/'reference.save.000001', (pore_name,))[pore_name].reshape(conn.shape)
    pore_after = checkpoint_arrays(folder/'surface.save.000001', (pore_name,))[pore_name].reshape(conn.shape)
    growth = change > 1e-8
    expected_pores = pore_before.copy()
    expected_pores[growth] *= (volume_before[growth]/volume_after[growth])[:, None]
    np.testing.assert_allclose(pore_after, expected_pores, rtol=3e-12, atol=3e-14)

    # Material fractions describe the solid, so retained rock excludes both
    # host pores and created pores before incoming sediment is mixed in.
    fraction_name = 'material volume fractions'
    fraction_after = checkpoint_arrays(folder/'surface.save.000001', (fraction_name,))[fraction_name]
    fraction_before = np.zeros((len(conn), 2))
    fraction_before[:, 0] = 1.
    fraction_after = fraction_after.reshape(len(conn), 2)
    porosity = reference.read_field(1, 'porosity')
    expected_fractions = fraction_before.copy()
    added = np.maximum(change, 0.)/volume_after
    for e in np.flatnonzero(growth):
        kept = fraction_before[e]*(1-porosity[e])*(1-added[e])
        deposited = (1-.35)*added[e]
        kept[1] += deposited
        expected_fractions[e] = kept/kept.sum()
    np.testing.assert_allclose(fraction_after, expected_fractions, rtol=3e-12, atol=3e-14)

    # Independently account for erosion by old cell inventories and deposition
    # with the sediment's temperature-dependent solid density.
    temperature = surface.read_field(1, 'temperature')
    fractions = fraction_before
    temperature_e = temperature[conn].mean(axis=1)
    material_rho = np.array([2600., 3200.])[:, None] * (
        1-np.array([3e-5, 5e-5])[:, None]*(temperature_e[None, :]-273.))
    density = (fractions*material_rho.T).sum(axis=1)/fractions.sum(axis=1)
    porosity_before = reference.read_field(1, 'porosity')
    cell_mass = volume_before*(1-porosity_before)*density
    cell_capacity = cell_mass*800.
    loss_fraction = np.maximum(0., -change/volume_before)
    nodal_mass = reference.read_field(1, 'solid mass')
    nodal_capacity = reference.read_field(1, 'solid heat capacity')
    mass_support = lumped_volumes(x_before, conn, cell_mass)
    capacity_support = lumped_volumes(x_before, conn, cell_capacity)
    lost_mass = lumped_volumes(x_before, conn, cell_mass*loss_fraction)*nodal_mass/mass_support
    lost_capacity = (lumped_volumes(x_before, conn, cell_capacity*loss_fraction)*
                     nodal_capacity/capacity_support)
    added_node_volume = lumped_volumes(x_before, conn, np.maximum(change, 0.))
    incoming_mass = (1-.35)*3200.*(1-5e-5*(temperature-273.))*added_node_volume
    expected_mass = nodal_mass+incoming_mass-lost_mass
    expected_capacity = nodal_capacity+incoming_mass*1200.-lost_capacity
    np.testing.assert_allclose(surface.read_field(1, 'solid mass'), expected_mass,
                               rtol=3e-12, atol=2e-10)
    np.testing.assert_allclose(surface.read_field(1, 'solid heat capacity'), expected_capacity,
                               rtol=3e-12, atol=2e-8)
    assert np.ptp(temperature) > 20 and np.any(5e-5*(temperature-273.) != 0)

    pressure = surface.read_field(1, 'pore pressure')
    fluid_mass = surface.read_field(1, 'fluid mass')
    # The cell porosity output averages the new-pore corners. At positive
    # pressure, each corner's opening responds to its own pressure path, so
    # that cell average is not an exact nodal fluid-mass reconstruction.
    # Check the independently reported water and heat budgets below instead.
    assert np.all(pressure > 0) and np.all(fluid_mass > 0)
    water_change = surface.read_field(1, 'fluid mass')-reference.read_field(1, 'fluid mass')
    assert np.any(np.abs(water_change) > 1e-10)
    balance = surface.read_field(1, 'fluid mass balance')
    np.testing.assert_allclose(balance[[0, 3]], water_change.sum(), rtol=2e-11, atol=2e-10)
    energy_change = (surface.read_field(1, 'solid heat capacity')-nodal_capacity+
                     4180.*water_change)*temperature
    energy = surface.read_field(1, 'sensible energy balance')
    np.testing.assert_allclose(energy[[0, 3]], energy_change.sum(), rtol=2e-11, atol=2e-7)
    return dict(ndims=int(surface.ndims), grown_elements=int(growth.sum()),
                eroded_elements=int(np.count_nonzero(change < -1e-8)),
                maximum_created_pore_fraction_error=float(np.max(np.abs(pore_after-expected_pores))),
                maximum_material_fraction_error=float(np.max(np.abs(fraction_after-expected_fractions))))


def main():
    checks = {
        'mass': mass_checks,
        'opening': opening_checks,
        'relaxed-opening': relaxed_opening_checks,
        'surface': surface_checks,
        'local-steps': local_steps_check,
        'biot-limit': biot_limit_checks,
        'pore-cycle': pore_cycle_checks,
        'opening-heat': opening_heat_checks,
        'heat': heat_checks,
        'remap': remap_checks,
        'lag': lag_checks,
        'shear': shear_checks,
        'transport': transport_checks,
        'hydrostatic': hydrostatic_checks,
        'unsaturated': unsaturated_checks,
        'unsaturated-flux': unsaturated_flux_check,
        'unsaturated-remap': partial(remap_checks, partly_saturated=True),
    }
    defaults = tuple(checks)
    # Select the longer checks explicitly.
    checks.update({
        'large-remap': large_remap_check,
        'long-substeps': long_substeps_check,
        'repeated-remap': partial(remap_checks, repeated=True),
    })

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--cases', nargs='+', choices=tuple(checks), default=defaults)
    parser.add_argument('--timeout', type=float, default=600,
                        help='Wall-clock limit in seconds per solver case, independent of physical timesteps')
    args = parser.parse_args()
    if not (args.timeout > 0 and math.isfinite(args.timeout)):
        parser.error('--timeout must be positive and finite')

    exe = args.executable.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    results = {}
    for name in args.cases:
        results[name] = checks[name](exe, output/name, timeout=args.timeout)
        print('PASS', name, flush=True)
    write_summary(output, dict(passed=True, checks=results))


if __name__ == '__main__':
    main()
