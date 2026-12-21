#!/usr/bin/env python3
"""Biot water budget through viscous relaxation, yielding and subcycling.

An imposed top velocity compresses a laterally confined unit column. A
mesh-volume integral of strain and pressure, plus the PT pending increment,
must stay zero. The same integral also supplies an independent mean-pressure
recurrence.
"""

import argparse
import configparser
import copy
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'benchmarks/poromechanics'), str(ROOT/'tests/functional')]
from Dynearthsol import Dynearthsol, scan_frames
import fluid_content as water

SPEED, DURATION, DT = .001, 1., .01
BULK, SHEAR, ALPHA, PHI, FLUID = 2e7, 1e7, 1., .25, 1e6
STORAGE = PHI/FLUID


from des_case import (digest, file_hashes, hydraulic_substeps, mean_stress_modulus, reset_boundaries,
                     pore_saturation_options, run_model, write_json)
from des_test_utils import (checkpoint_arrays, compare_continuation, edit_checkpoint,
                            lumped_volumes, simplex_gradients, simplex_volumes)
from unsaturated_reference import SaturationLaw

# Partly saturated sediment at -50 kPa, where Se is about 0.77.
SEDIMENT_LAW = SaturationLaw('van_genuchten', 2e-5, 1.6, .1)

def configuration(method, psi, elastic=False, flowing=False):
    cfg = water.configuration(.5, DT, DURATION, method, 1e5, inflow=0.)
    del cfg['mat']['bulk_modulus_s']
    cfg['sim'].update(max_steps='100', max_time_in_yr='1e9')
    cfg['control']['fixed_dt'] = repr(DT)
    reset_boundaries(cfg['bc'], vbc='1', hbc='0')
    cfg['bc'].update(vbc_val_z1=repr(-SPEED), stress_bc_z1='0')
    cfg['ic']['porosity_by_mattype'] = f'[{PHI}]'
    cfg['mat'].update(rheology_type='elastic' if elastic else 'elasto-plastic', is_plane_strain='true',
                      biot_coeff=f'[{ALPHA}]', bulk_modulus=f'[{BULK}]',
                      shear_modulus=f'[{SHEAR}]', fluid_bulk_modulus=f'[{FLUID}]',
                      hydraulic_perm='[1e-8]' if flowing else '[0]', cohesion0='[100]', cohesion1='[100]',
                      friction_angle0='[20]', friction_angle1='[20]', dilation_angle0=f'[{psi}]',
                      dilation_angle1=f'[{psi}]', max_tension='1e9')
    return cfg


def analyze(folder, method, continuation=None, open_boundary=False):
    model = Dynearthsol(str(folder/'column'))
    dim = int(model.ndims)
    records = [(model, row) for row in scan_frames(str(folder/'column'))]
    if continuation:
        resumed, start = continuation
        records = records[:start+1] + [(resumed, row) for row in scan_frames(resumed.modelname)[1:]]
    x, conn = (model.read_field(0, key) for key in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, conn)
    lag = ALPHA**2/mean_stress_modulus(dim, BULK, SHEAR) if method == 'pt' else 0.
    cfg = configparser.ConfigParser(); cfg.read(folder/'column.cfg')
    mobility = json.loads(cfg['mat']['hydraulic_perm'])[0]/json.loads(cfg['mat']['fluid_visc'])[0]
    substeps = 1
    if mobility:
        substeps = hydraulic_substeps(x, conn, STORAGE+lag, mobility, DT)
        assert substeps > 1, 'the flowing control must exercise hydraulic substeps'
    scale = SPEED*DURATION*volume.sum()
    pressure_scale = ALPHA*SPEED*DURATION/STORAGE
    history, expected_pressure = [], 0.
    cumulative_boundary, largest_step_residual = 0., 0.
    for current, row in records:
        frame, time = row['frame'], row['time']
        np.testing.assert_array_equal(current.read_field(frame, 'coordinate'), x)
        p = current.read_field(frame, 'pore pressure')
        strain = current.read_field(frame, 'strain')[:, :dim].sum(axis=1)
        dp = water.checkpoint_field(current, frame, 'pending pore pressure increment')
        strain_volume = float(volume @ strain)
        pressure_volume = float(volume @ p[conn].mean(axis=1))
        content = STORAGE*pressure_volume+ALPHA*strain_volume
        pending = -lag*float(volume @ dp[conn].mean(axis=1))
        balance = current.read_field(frame, 'fluid balance')
        cumulative_boundary += balance[3]
        largest_step_residual = max(largest_step_residual, abs(balance[4])/scale)
        if frame:
            expected_pressure = (cumulative_boundary/volume.sum()+ALPHA*SPEED*time+
                                 lag*expected_pressure)/(STORAGE+lag)
        else:
            expected_pressure = 0.
        plastic = float(np.max(current.read_field(frame, 'plastic strain')))
        history.append([time, content, pending, content+pending-cumulative_boundary,
                        pressure_volume/volume.sum(), expected_pressure, strain_volume, plastic,
                        cumulative_boundary])
    values = np.asarray(history)
    budget = float(np.max(np.abs(values[:, 3]))/scale)
    mean_pressure_error = float(np.max(np.abs(values[:, 4]-values[:, 5]))/pressure_scale)
    strain_error = float(np.max(np.abs(values[:, 6]+SPEED*values[:, 0]*volume.sum()))/scale)
    assert budget < 1e-9, ('physical content + pending reservoir', budget)
    assert mean_pressure_error < 1e-9, ('independent mean-pressure recurrence', mean_pressure_error)
    assert strain_error < 1e-9, ('imposed boundary-volume change', strain_error)
    assert largest_step_residual < 1e-10, largest_step_residual
    if open_boundary:
        assert cumulative_boundary < 0, 'compression must discharge water through the drain'
        top = np.isclose(x[:, -1], 0)
        np.testing.assert_array_equal(p[top], 0)
    else:
        assert cumulative_boundary == 0, cumulative_boundary
    if 'plastic' in cfg['mat']['rheology_type']:
        assert values[:, 7].max() > 1e-5, 'the budget must be checked after a plastic return'
    else:
        np.testing.assert_array_equal(values[:, 7], 0)
    destination = folder/('changed-step.csv' if continuation else 'history.csv')
    np.savetxt(destination, values, delimiter=',', comments='',
               header='time_s,physical_content_m3,pending_split_m3,budget_m3,mean_pressure_Pa,reference_mean_Pa,strain_volume_m3,max_plastic_strain,boundary_in_m3')
    return dict(dimension=dim, frames=len(records), max_budget_error_over_imposed_volume=budget,
                max_pressure_error_over_reference_scale=mean_pressure_error,
                max_imposed_volume_error=strain_error, largest_step_residual=largest_step_residual,
                max_plastic_strain=float(values[:, 7].max()), hydraulic_substeps=substeps,
                changed_step=continuation is not None, cumulative_boundary_in_m3=float(cumulative_boundary),
                pressure_reference='boundary-reaction budget' if open_boundary else 'closed-column recurrence')


def exact_continuation(exe, folder, cfg, source, restart_frame=20):
    cfg = copy.deepcopy(cfg)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=str(source),
                      restarting_from_frame=str(restart_frame), max_steps=str(restart_frame+4))
    resumed = run_model(exe, folder, cfg, 'resumed')
    return compare_continuation(folder, str(source), resumed)


def plastic_pore_coupling(exe, folder, ndims, method):
    """Recover the plastic strain with isotropic compliance in a sealed column."""
    alpha, failure, initial = 0.6, 1., 2e5
    specific_heat, fluid_density, fluid_specific_heat = 1000., 1000., 4180.
    cfg = configuration(method, 10)
    cfg['sim']['max_steps'] = '40'
    cfg['control'].update(has_shear_heating='true', is_using_mixed_stress='false')
    cfg['ic']['pore_pressure_value'] = repr(initial)
    cfg['mat'].update(biot_coeff=f'[{alpha}]', failure_pressure_coeff=f'[{failure}]',
                      heat_capacity=f'[{specific_heat}]', fluid_rho0=f'[{fluid_density}]',
                      fluid_heat_capacity=f'[{fluid_specific_heat}]')
    folder.mkdir()
    model = run_model(exe, folder, cfg, 'column')
    assert model.ndims == ndims
    x, conn = (model.read_field(0, key) for key in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, conn)
    storage = PHI/FLUID + (alpha-PHI)*(1-alpha)/BULK
    lag = alpha**2/mean_stress_modulus(ndims, BULK, SHEAR) if method == 'pt' else 0.
    lame = BULK - 2*SHEAR/3
    capacity = ((1-PHI)*json.loads(cfg['mat']['rho0'])[0]*specific_heat
                + PHI*fluid_density*fluid_specific_heat)
    initial_temperature = model.read_field(0, 'temperature')[conn].mean(axis=1)

    def state(frame):
        p, strain, stress = (model.read_field(frame, name) for name in ('pore pressure', 'strain', 'stress'))
        pressure_increment = water.checkpoint_field(model, frame, 'pending pore pressure increment')
        normal = stress[:, :ndims]
        if ndims == 2:
            normal = np.column_stack((normal, water.checkpoint_field(model, frame, 'stressyy')))
        return p[conn].mean(axis=1), pressure_increment[conn].mean(axis=1), strain, stress[:, ndims:], normal

    previous = state(0)
    content = np.zeros(len(volume))
    last_increment = content.copy()
    largest_increment, largest_heat, budget_error = 0., 0., 0.
    generated, heat_budget_error = 0., 0.
    first_dilatant_step = None
    for row in scan_frames(model.modelname)[1:]:
        frame = row['frame']
        p, dp, strain, shear, normal = state(frame)
        old_p, old_dp, old_strain, old_shear, old_normal = previous
        mech_p, mech_dp = (old_p, old_dp) if method == 'pt' else (p, dp)
        stress_change = normal - old_normal - alpha*mech_dp[:, None]
        elastic_trace = stress_change.sum(axis=1)/(3*BULK)
        de = strain - old_strain
        normal_de = de[:, :ndims]
        if ndims == 2:
            normal_de = np.column_stack((normal_de, np.zeros(len(volume))))
        plastic = normal_de - (stress_change - lame*elastic_trace[:, None])/(2*SHEAR)
        plastic_shear = de[:, ndims:] - (shear-old_shear)/(2*SHEAR)
        plastic_volume = plastic.sum(axis=1)
        increment = (failure-alpha)*plastic_volume
        if first_dilatant_step is None and increment.max() > 1e-7:
            first_dilatant_step = row['steps']
        if method == 'pt':
            content += increment
            pending = 0.
        else:
            content += last_increment
            pending = increment
        np.testing.assert_allclose(model.read_field(frame, 'plastic pore content'), content, atol=1e-12, rtol=0)
        np.testing.assert_allclose(model.read_field(frame, 'pending plastic pore content'), pending, atol=1e-12, rtol=0)

        residual = volume @ (storage*(p-initial) + alpha*strain[:, :ndims].sum(axis=1) + content - lag*dp)
        budget_error = max(budget_error, abs(residual))
        work = ((0.5*(normal+old_normal) + failure*(mech_p+0.5*mech_dp)[:, None])*plastic).sum(axis=1)
        work += ((shear+old_shear)*plastic_shear).sum(axis=1)
        np.testing.assert_allclose(model.read_field(frame, 'shear heating')*DT,
                                   np.maximum(0, work), atol=1e-7, rtol=1e-9)
        generated += volume @ np.maximum(0, work)
        temperature = model.read_field(frame, 'temperature')[conn].mean(axis=1)
        stored_heat = capacity * (volume @ (temperature-initial_temperature))
        pending_heat = model.read_field(frame, 'pending shear heat').sum()
        heat_budget_error = max(heat_budget_error, abs(stored_heat + pending_heat - generated))
        largest_increment = max(largest_increment, float(increment.max()))
        largest_heat = max(largest_heat, float(work.max()))
        previous, last_increment = (p, dp, strain, shear, normal), increment
    assert first_dilatant_step is not None and largest_heat > 1., (largest_increment, largest_heat)
    assert budget_error < 1e-10*volume.sum(), budget_error
    assert heat_budget_error < 1e-6*volume.sum(), heat_budget_error
    resumed = folder/'restart'
    resumed.mkdir()
    restart = exact_continuation(exe, resumed, cfg, folder/'column', first_dilatant_step)
    cfg['sim'].update(max_steps=str(first_dilatant_step+1), has_output_during_remeshing='true')
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mesh'].update(min_quality='.99', quality_check_step_interval=str(first_dilatant_step))
    remesh = folder/'remesh'
    remesh.mkdir()
    adapted = run_model(exe, remesh, cfg, 'column')
    frames = {water.checkpoint_field(adapted, row['frame'], 'checkpoint stage').item(): row['frame']
              for row in scan_frames(adapted.modelname) if row['steps'] == first_dilatant_step}
    before_remesh, after_remesh = 1, 2
    assert before_remesh in frames and after_remesh in frames, frames
    totals = []
    for frame in (frames[before_remesh], frames[after_remesh]):
        coords, cells = (adapted.read_field(frame, key) for key in ('coordinate', 'connectivity'))
        weights = simplex_volumes(coords, cells)
        totals.append([weights @ adapted.read_field(frame, name)
                       for name in ('plastic pore content', 'pending plastic pore content')])
    np.testing.assert_allclose(totals[1], totals[0], atol=1e-12, rtol=0)
    assert totals[0][0 if method == 'pt' else 1] > 0, totals
    return dict(method=method, dimension=ndims, max_plastic_pore_increment=largest_increment,
                max_plastic_work_J_per_m3=largest_heat, max_content_balance_error=budget_error,
                max_heat_balance_error_J=heat_budget_error, restart=restart,
                remap_content_error=float(np.max(np.abs(np.subtract(*totals)))))


def saturation_check(exe, folder, ndims, replay=False):
    """Independent scalar content inversion for uniform Gardner wetting.

    This checks the implemented strain-driven unsaturated content rate and raw pressure
    buffer, not a finite nonlinear porosity/deformation mass law.
    """
    cfg = configuration('pt', 10)
    initial, coefficient = -5000., 2e-4
    cfg['ic']['pore_pressure_value'] = repr(initial)
    cfg['mat'].update(pore_saturation_option='[3]', pore_saturation_alpha=f'[{coefficient}]', pore_saturation_residual='[0]')
    model = Dynearthsol(str(folder/'column')) if replay else run_model(exe, folder, cfg, 'column')
    assert int(model.ndims) == ndims
    rows = scan_frames(str(folder/'column'))
    x, conn = (model.read_field(0, key) for key in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, conn)
    lag = ALPHA**2/(BULK+(SHEAR/3 if ndims == 2 else 0))
    scale = SPEED*DURATION*volume.sum()
    reference, previous_increment, previous_time = initial, 0., 0.
    previous = np.full(len(x), initial)
    source, worst_budget, worst_pressure, plastic = 0., 0., 0., 0.
    history = []
    for row in rows:
        frame, time = row['frame'], row['time']
        p = model.read_field(frame, 'pore pressure')
        if frame:
            de = -SPEED*(time-previous_time)
            se = math.exp(coefficient*reference)
            increment = brentq(lambda d: (STORAGE+lag)*d + PHI*se*math.expm1(coefficient*d) +
                               ALPHA*se*de - lag*previous_increment, -1000, 1000, xtol=1e-12)
            reference += increment
            previous_increment = increment
            source += ALPHA*de*float(volume @ np.exp(coefficient*previous[conn]).mean(axis=1))
        dp = water.checkpoint_field(model, frame, 'pending pore pressure increment')
        content = float(volume @ (STORAGE*(p[conn].mean(axis=1)-initial) +
                                  PHI*(np.exp(coefficient*p[conn]).mean(axis=1)-math.exp(coefficient*initial))))
        pending = -lag*float(volume @ dp[conn].mean(axis=1))
        worst_budget = max(worst_budget, abs(content+source+pending)/scale)
        worst_pressure = max(worst_pressure, float(np.max(abs(p-reference)))/abs(initial))
        plastic = max(plastic, float(model.read_field(frame, 'plastic strain').max()))
        history.append([time, reference, float(p.mean()), content, source, pending])
        previous, previous_time = p, time
    assert plastic > 1e-5 and np.max(previous) < 0, (plastic, previous.max())
    assert worst_budget < 1e-8 and worst_pressure < 1e-9, (worst_budget, worst_pressure)
    np.savetxt(folder/'history.csv', history, delimiter=',', comments='',
               header='time_s,reference_pressure_Pa,mean_pressure_Pa,unsaturated_content_m3,strain_source_m3,pending_split_m3')
    return dict(case='pt-gardner', dimension=ndims, frames=len(rows),
                max_rate_budget_error_over_imposed_volume=worst_budget,
                max_pressure_error_over_initial_scale=worst_pressure, max_plastic_strain=plastic,
                scope='Uniform nonlinear unsaturated content rate and fixed-stress pressure buffer; no finite porosity-remapping claim.')


def edge_return(axial, lateral, nphi, npsi):
    """Sum of two equal lateral flow multipliers at the compression edge."""
    lame = BULK-2*SHEAR/3
    failure = axial-nphi*lateral+200*np.sqrt(nphi)
    denominator = SHEAR*(2+nphi*npsi)+lame*(nphi-1)*(npsi-1)
    multiplier = np.maximum(-failure/denominator, 0.)
    return (axial+(2*SHEAR-lame*(npsi-1))*multiplier,
            lateral-(SHEAR*npsi+lame*(npsi-1))*multiplier)


def rsf_check(exe, folder, ndims, replay=False):
    """Evolving pressure and RSF state against an independent MC edge return."""
    cfg = configuration('pt', 0)
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control']['rsf_slip_rate_projection_option'] = '1'
    a, b, dc, speed0 = .01, .015, .01, .0003
    cfg['mat'].update(rheology_type='elasto-plastic-rate-state-friction', direct_a=f'[{a}]',
                      evolution_b=f'[{b}]', characteristic_distance=f'[{dc}]',
                      characteristic_velocity=f'[{speed0}]', state_var_model='1')
    model = Dynearthsol(str(folder/'column')) if replay else run_model(exe, folder, cfg, 'column')
    assert int(model.ndims) == ndims and len(model.read_field(0, 'coordinate')) == 2**ndims
    report = analyze(folder, 'pt')
    x, conn = (model.read_field(0, key) for key in ('coordinate', 'connectivity'))
    gradient = simplex_gradients(x, conn)
    width = 1/np.linalg.norm(gradient, axis=2).max(axis=1)
    velocity = width*SPEED if ndims == 2 else 2*width*SPEED/math.sqrt(3)
    theta = np.full(len(conn), dc/speed0)
    axial, lateral = np.zeros(len(conn)), np.zeros(len(conn))
    lame = BULK-2*SHEAR/3
    previous_pressure, reference_pressure = 0., 0.
    lag = ALPHA**2/mean_stress_modulus(ndims, BULK, SHEAR)
    worst_state, worst_mu, worst_stress = 0., 0., 0.
    history = []
    for row in scan_frames(str(folder/'column'))[1:]:
        frame, time = row['frame'], row['time']
        theta += (1-velocity*theta/dc)*DT
        mu = math.tan(math.radians(20))+a*np.log(velocity/speed0)+b*np.log(speed0*theta/dc)
        angle = np.arctan(mu)
        nphi = (1+np.sin(angle))/(1-np.sin(angle))
        axial -= (lame+2*SHEAR)*SPEED*DT
        lateral -= lame*SPEED*DT
        axial, lateral = edge_return(axial, lateral, nphi, 1.)
        expected = np.zeros((len(conn), ndims*(ndims+1)//2))
        expected[:, :ndims] = (lateral-ALPHA*previous_pressure)[:, None]
        expected[:, ndims-1] = axial-ALPHA*previous_pressure
        actual = model.read_field(frame, 'stress')
        worst_stress = max(worst_stress, float(np.max(abs(actual-expected)))/(BULK*SPEED*DURATION))
        if ndims == 2:
            yy = water.checkpoint_field(model, frame, 'stressyy')
            worst_stress = max(worst_stress, float(np.max(abs(yy-lateral+ALPHA*previous_pressure)))/(BULK*SPEED*DURATION))
        actual_theta = model.read_field(frame, 'friction state variable')
        actual_mu = model.read_field(frame, 'dynamic friction coefficient')
        worst_state = max(worst_state, float(np.max(abs(actual_theta/theta-1))))
        worst_mu = max(worst_mu, float(np.max(abs(actual_mu-mu))))
        reference_pressure = (ALPHA*SPEED*time+lag*previous_pressure)/(STORAGE+lag)
        history.append([time, reference_pressure, float(mu.mean()), float(theta.mean()),
                        float(axial.mean()), float(lateral.mean())])
        previous_pressure = reference_pressure
    assert max(worst_state, worst_mu, worst_stress) < 1e-9, (worst_state, worst_mu, worst_stress)
    np.savetxt(folder/'rsf-reference.csv', history, delimiter=',', comments='',
               header='time_s,pressure_reference_Pa,friction_reference,state_reference_s,effective_axial_Pa,effective_lateral_Pa')
    report.update(case='pt-rsf', rsf_state_error=worst_state, rsf_friction_error=worst_mu,
                  effective_stress_reference_error=worst_stress,
                  scope='Strain-controlled sealed material cell with evolving pressure, one aging update per step and an independent two-face stress reference.')
    return report


def moving_surface_configuration(method, surface_process):
    cfg = configuration(method, 0, elastic=True)
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1',
                       quality_check_step_interval='2')
    cfg['control'].update(has_moving_mesh='true', is_using_mixed_stress='false',
                          surface_process_option=str(surface_process))
    cfg['bc']['vbc_val_z1'] = '.125'
    return cfg


def moving_surface(exe, folder, dim, method, surface_process, replay=False):
    """Check the sealed Biot state after material motion of a flat surface."""
    cfg = moving_surface_configuration(method, surface_process)
    cfg['sim']['max_steps'] = '3'
    speed = float(cfg['bc']['vbc_val_z1'])
    model = Dynearthsol(str(folder/'column')) if replay else run_model(exe, folder, cfg, 'column')
    assert model.ndims == dim
    rows = scan_frames(model.modelname)
    assert [row['steps'] for row in rows] == list(range(4)), rows
    x0, conn = (model.read_field(0, name) for name in ('coordinate', 'connectivity'))
    lag = ALPHA**2/mean_stress_modulus(dim, BULK, SHEAR) if method == 'pt' else 0.
    lame = BULK-2*SHEAR/3
    eps, p_prev = 0., 0.
    worst = dict(strain=0., strain_rate=0., stress_pa=0., pressure_pa=0., content=0.)
    pending = 'pending pore pressure increment'
    marker_fields = ('markerset.id', 'markerset.elem', 'markerset.eta')
    if not surface_process:
        initial_markers = checkpoint_arrays(folder/'column.save.000000', marker_fields)
        worst['marker_eta'] = 0.
    for row in rows[1:]:
        step, frame = row['steps'], row['frame']
        displacement = speed*step*DT
        # The P1 strain rate uses the height at the start of the step.
        rate = speed/(1+(step-1)*speed*DT)
        eps += rate*DT
        p = (lag*p_prev-ALPHA*eps)/(STORAGE+lag)
        p_mech = p_prev if method == 'pt' else p
        stress = np.full(model.nstr, 0.)
        stress[:dim] = lame*eps-ALPHA*p_mech
        stress[dim-1] += 2*SHEAR*eps

        np.testing.assert_array_equal(model.read_field(frame, 'connectivity'), conn)
        x, strain, strain_rate, total, pressure = (model.read_field(frame, name) for name in
            ('coordinate', 'strain', 'strain-rate', 'stress', 'pore pressure'))
        np.testing.assert_allclose(x[:, :-1], x0[:, :-1], rtol=0, atol=1e-13)
        np.testing.assert_allclose(x[:, -1], x0[:, -1]+displacement*(x0[:, -1]+1),
                                   rtol=0, atol=1e-13)
        names = (pending, 'stressyy') if dim == 2 else (pending,)
        state = checkpoint_arrays(folder/f'column.save.{frame:06d}', names)
        np.testing.assert_allclose(state[pending], p_prev-p, rtol=0, atol=1e-6)
        if dim == 2:
            np.testing.assert_allclose(state['stressyy'], stress[0], rtol=0, atol=1e-6)
        content = ALPHA*strain[:, :dim].sum(axis=1)
        content += (STORAGE*pressure[conn]-lag*state[pending][conn]).mean(axis=1)
        expected = np.zeros_like(stress)
        expected[dim-1] = eps
        errors = dict(strain=np.max(abs(strain-expected)), stress_pa=np.max(abs(total-stress)),
                      pressure_pa=np.max(abs(pressure-p)), content=abs(simplex_volumes(x, conn)@content))
        expected[dim-1] = rate
        errors['strain_rate'] = np.max(abs(strain_rate-expected))
        if not surface_process:
            markers = checkpoint_arrays(folder/f'column.save.{frame:06d}', marker_fields)
            for field in marker_fields[:2]:
                assert np.array_equal(markers[field], initial_markers[field]), ('Material-motion marker', field, frame)
            errors['marker_eta'] = np.max(abs(markers['markerset.eta']-initial_markers['markerset.eta']))
        for field, error in errors.items():
            assert np.isfinite(error), (field, error)
            worst[field] = max(worst[field], float(error))
        p_prev = p
    assert max(worst['strain'], worst['strain_rate'], worst['content']) < 1e-13, (
        'Material expansion diluted the accepted strain or Biot content', worst)
    assert max(worst['stress_pa'], worst['pressure_pa']) < 1e-6, worst
    assert worst.get('marker_eta', 0.) == 0., ('Material-motion marker', worst)
    return dict(case=folder.name, dimension=dim, surface_process=surface_process, errors=worst)


def sediment_stress(exe, folder, method, mesh_check, dim=2, viscous=False, saturation_law=None, replay=False):
    """Check stress through erosion and deposition on a sloping surface."""
    cfg = moving_surface_configuration(method, 0)
    cfg['sim']['max_steps'] = '1'
    cfg['mesh']['quality_check_step_interval'] = '1' if mesh_check else '2'
    cfg['control']['surface_diffusivity'] = '.03'
    eta = 1e5
    if viscous:
        cfg['ic']['pore_pressure_value'] = '50000' if saturation_law is None else '-50000'
        cfg['mat'].update(rheology_type='viscous', min_viscosity=str(eta), max_viscosity=str(eta))
        if saturation_law is not None:
            cfg['mat'].update(pore_saturation_options(saturation_law))
    if not replay:
        seed = run_model(exe, folder, cfg, 'seed')
        assert seed.ndims == dim

        def incline(x):
            x[:, -1] += .05*x[:, 0]*(x[:, -1]+1)
            return x

        edit_checkpoint(folder/'seed.save.000000', replace={'coordinate': incline})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    pending = 'pending pore pressure increment'
    checkpoint_fields = ('stressyy',) if dim == 2 else ()
    if viscous:
        checkpoint_fields += (pending,)
    data = []
    for name, option in (('material', '0'), ('sediment', '1')):
        cfg['control']['surface_process_option'] = option
        model = Dynearthsol(str(folder/name)) if replay else run_model(exe, folder, cfg, name)
        assert model.ndims == dim
        assert [row['steps'] for row in scan_frames(model.modelname)] == [0, 1]
        fields = ('coordinate', 'connectivity', 'stress')
        if viscous:
            fields += ('strain', 'strain-rate', 'pore pressure')
        state = {field: model.read_field(1, field) for field in fields}
        state.update(checkpoint_arrays(folder/f'{name}.save.000001', checkpoint_fields))
        nelem = len(state['connectivity'])
        assert state['stress'].shape == (nelem, dim*(dim+1)//2)
        if dim == 2:
            assert state['stressyy'].shape == (nelem,)
        assert all(np.isfinite(value).all() for value in state.values())
        data.append(state)
    material, sediment = data
    cells = material['connectivity']
    np.testing.assert_array_equal(sediment['connectivity'], cells)
    ratio = simplex_volumes(sediment['coordinate'], cells)/simplex_volumes(material['coordinate'], cells)
    eroded, deposited = ratio < 1-1e-6, ratio > 1+1e-6
    assert eroded.any() and deposited.any()
    if viscous:
        p, dp = material['pore pressure'], material[pending]
        np.testing.assert_array_equal(sediment['pore pressure'], p)
        np.testing.assert_array_equal(sediment[pending], dp)
        p_mech = p+dp if method == 'pt' else p
        assert np.min(np.abs(p_mech)) > 1e4 and np.max(np.abs(dp)) > 1
        bishop = p_mech if saturation_law is None else saturation_law.se(p_mech)*p_mech
        pore_load = ALPHA*bishop[cells].mean(axis=1)
        errors = {}
        for label, state in zip(('material', 'sediment'), data):
            edot = state['strain-rate']
            # Axis-normal deviatoric rates subtract one third of the 3D trace.
            # The out-of-plane strain rate is zero in 2D plane strain.
            mean_rate = edot[:, :dim].sum(axis=1)/3
            bulk_stress = BULK*state['strain'][:, :dim].sum(axis=1)-pore_load
            expected = 2*eta*edot
            expected[:, :dim] += (bulk_stress-2*eta*mean_rate)[:, None]
            errors[f'{label}_pa'] = float(np.max(np.abs(state['stress']-expected)))
            if dim == 2:
                expected_yy = bulk_stress-2*eta*mean_rate
                errors[f'{label}_yy_pa'] = float(np.max(np.abs(state['stressyy']-expected_yy)))
        assert max(errors.values()) < 1e-6, ('Viscous sediment constitutive stress', errors)
        return dict(case=folder.name, dimension=dim, sediment_mesh_check=mesh_check, viscous=True,
                    unsaturated=saturation_law is not None, errors=errors)

    assert np.all(np.abs(material['stressyy'][deposited]) > 1e3)
    retained = 1/np.maximum(1, ratio)
    trace = material['stress'][:, :dim].sum(axis=1)
    errors = dict(in_plane_pa=float(np.max(np.abs(sediment['stress'][:, :dim].sum(axis=1)-trace*retained))),
                  out_of_plane_pa=float(np.max(np.abs(sediment['stressyy']-material['stressyy']*retained))))
    assert max(errors.values()) < 1e-6, ('Sediment stress dilution', errors)
    return dict(case=folder.name, dimension=dim, sediment_mesh_check=mesh_check, errors=errors)


def sediment_porosity(exe, folder, method, dim, replay=False, hydraulic=True):
    """Track pore volume through sediment marker addition and storage when flow is on."""
    cfg = moving_surface_configuration(method, 0)
    dt, deposited_phi = .001, .55
    cfg['sim']['max_steps'] = '3'
    cfg['mesh'].update(resolution='.5', largest_size='.5', smallest_size='.5')
    cfg['control'].update(fixed_dt=repr(dt), gravity='10', surface_diffusivity='8',
                          is_quasi_static=str(method == 'pt').lower(),
                          has_hydraulic_diffusion=str(hydraulic).lower(),
                          has_poroelastic_pressure_feedback='false')
    cfg['ic'].update(pore_pressure_option='0', hydrostatic_head='.5')
    cfg['mat'].update(num_materials='2', mattype_sediment='1')
    cfg['ic']['porosity_by_mattype'] = f'[{PHI}, {deposited_phi}]'
    cfg['markers'] = {'markers_per_element': '1024'}
    if hydraulic:
        cfg['bc'].update(hbc_z1='3', hbc_val_z1='-.001')
    if not replay:
        run_model(exe, folder, cfg, 'seed')

        def incline(x):
            x[:, -1] += .15*x[:, 0]*(x[:, -1]+1)
            return x

        edit_checkpoint(folder/'seed.save.000000', replace={'coordinate': incline})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    cfg['control']['surface_process_option'] = '1'
    model = Dynearthsol(str(folder/'sediment')) if replay else run_model(exe, folder, cfg, 'sediment')
    assert model.ndims == dim
    assert [row['steps'] for row in scan_frames(model.modelname)] == [0, 1, 2, 3]

    x = model.read_field(0, 'coordinate')
    conn = model.read_field(0, 'connectivity')
    phi = model.read_field(0, 'porosity')
    np.testing.assert_array_equal(phi, PHI)
    if hydraulic:
        p = model.read_field(0, 'pore pressure')
        assert np.ptp(p) > 1000
        lag = ALPHA**2/mean_stress_modulus(dim, BULK, SHEAR)
    expected_phi = phi.copy()
    sediment_counts = []
    worst_phi = worst_storage = 0.
    for frame in range(4):
        markers = checkpoint_arrays(folder/f'sediment.save.{frame:06d}',
                                    ('markerset.elem', 'markerset.mattype'))
        elem, material = (markers['markerset.'+name] for name in ('elem', 'mattype'))
        assert len(elem) == len(material) and np.all((elem >= 0) & (elem < len(conn)))
        assert np.all((material == 0) | (material == 1))
        count = np.bincount(elem, minlength=len(conn))
        added = np.bincount(elem[material == 1], minlength=len(conn))
        sediment_counts.append(int(added.sum()))
        if frame:
            np.testing.assert_array_equal(model.read_field(frame, 'connectivity'), conn)
            v = model.read_field(frame, 'velocity')
            new_x = model.read_field(frame, 'coordinate')
            before = simplex_volumes(x + dt*v, conn)
            after = simplex_volumes(new_x, conn)
            change = after - before
            assert change.min() < -1e-5 and change.max() > 1e-5
            expected_phi += (deposited_phi-expected_phi)*np.maximum(change, 0)/after
            observed = model.read_field(frame, 'porosity')
            worst_phi = max(worst_phi, float(np.max(abs(observed-expected_phi))))

            if hydraulic:
                new_p = model.read_field(frame, 'pore pressure')
                expected_storage = (simplex_volumes(x, conn)*(storage+lag)) @ (new_p-p)[conn].mean(axis=1)
                balance = model.read_field(frame, 'fluid balance')
                assert balance[3] > 1e-7
                worst_storage = max(worst_storage, abs(balance[0]-expected_storage))
                p = new_p
            x = new_x
        if hydraulic:
            phi0 = PHI + (deposited_phi-PHI)*added/count
            storage = phi0/FLUID
    assert sediment_counts[0] == sediment_counts[1] == 0 and sediment_counts[2] > 0, sediment_counts
    assert worst_storage < 1e-13, ('Sediment Biot storage', worst_storage)
    assert worst_phi < 1e-13, ('Sediment pore volume', worst_phi)
    return dict(case=folder.name, dimension=dim, sediment_markers=sediment_counts,
                max_porosity_error=worst_phi, max_storage_error=worst_storage)


def pt_mixed_stress_content(exe, folder, dim, mixed, replay=False):
    """Check the local fixed-stress update after a pulse in a sealed box."""
    cfg = configuration('pt', 0, elastic=True)
    cfg['sim']['max_steps'] = '4'
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control']['is_using_mixed_stress'] = str(mixed).lower()
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0', stress_bc='0')
    cfg['ic'].update(mattype_option='1', layer_mattypes='[0, 1]', mattype_layer_depths='[0.5]')
    bulk = np.array([BULK/2, 3*BULK])
    cfg['mat'].update(num_materials='2', bulk_modulus=json.dumps(bulk.tolist()))
    cfg['markers'] = {'markers_per_element': '128'}
    cfg['fluid_source'] = dict(num_points='1', point_x='[0.37]', point_y='[0.42]', point_z='[-0.41]',
                               point_rate='[0.005]', point_end_time_in_yr=f'[{DT/water.YEAR2SEC}]')
    model = Dynearthsol(str(folder/'column')) if replay else run_model(exe, folder, cfg, 'column')
    assert model.ndims == dim and model.frames == list(range(5))
    x, cells = (model.read_field(1, field) for field in ('coordinate', 'connectivity'))
    assert len(x) == 2**dim
    volume = simplex_volumes(x, cells)
    markers = checkpoint_arrays(folder/'column.save.000001', ('markerset.elem', 'markerset.mattype'))
    element, material = (markers['markerset.'+name] for name in ('elem', 'mattype'))
    counts = np.bincount(element, minlength=len(cells))
    compliance = np.bincount(element, weights=1/bulk[material], minlength=len(cells))/counts
    lag = ALPHA**2/(1/compliance + (SHEAR/3 if dim == 2 else 0))
    assert np.ptp(lag) > .1*lag.mean()
    storage_mass = lumped_volumes(x, cells, STORAGE*volume)
    lag_mass = lumped_volumes(x, cells, lag*volume)
    p0 = model.read_field(1, 'pore pressure')
    pending = 'pending pore pressure increment'
    dp0 = checkpoint_arrays(folder/'column.save.000001', (pending,))[pending]
    assert np.ptp(dp0) > 1.
    p, dp = p0, dp0
    max_pressure = max_content = 0.
    for frame in model.frames[2:]:
        np.testing.assert_array_equal(model.read_field(frame, 'coordinate'), x)
        np.testing.assert_array_equal(model.read_field(frame, 'connectivity'), cells)
        np.testing.assert_array_equal(model.read_field(frame, 'strain'), 0.)
        np.testing.assert_array_equal(model.read_field(frame, 'velocity'), 0.)
        np.testing.assert_allclose(model.read_field(frame, 'fluid balance')[2:4], 0., rtol=0, atol=1e-18)
        new_p = model.read_field(frame, 'pore pressure')
        change = new_p - p
        p = new_p
        expected = -lumped_volumes(x, cells, volume*lag*dp[cells].mean(axis=1))/(storage_mass+lag_mass)
        dp = checkpoint_arrays(folder/f'column.save.{frame:06d}', (pending,))[pending]
        max_pressure = max(max_pressure, float(np.max(abs(change-expected))), float(np.max(abs(dp+expected))))
        max_content = max(max_content, abs(float(storage_mass @ (p-p0)-lag_mass @ (dp-dp0))))
    assert max_pressure < 1e-8 and max_content < 1e-14, ('Mixed-stress Biot update', max_pressure, max_content)
    return dict(case=folder.name, dimension=dim, mixed_stress=mixed,
                max_pressure_error_pa=max_pressure, max_content_error=max_content)
def thermal_check(exe, folder, ndims, replay=False):
    """Thermal source, plastic return and pending pressure on one affine path."""
    import thermal_cell as heat
    cfg = configuration('pt', 10)
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control'].update(has_thermal_diffusion='true', has_thermal_pressurization='true',
                          has_darcy_heat_advection='true')
    alpha_s, alpha_f = 1e-5, 2e-4
    cfg['mat'].update(alpha=f'[{alpha_s}]', fluid_alpha=f'[{alpha_f}]', heat_capacity='[1000]',
                      fluid_heat_capacity='[4180]', therm_cond='[0]')
    reset_boundaries(cfg['bc'], tbc='0')
    cfg['ic'].update(temperature_option='4', temperature_background='273', temperature_anomaly_amplitude='0')
    if replay:
        model = Dynearthsol(str(folder/'column'))
    else:
        cfg['sim']['max_steps'] = '1'
        seed = run_model(exe, folder, cfg, 'seed')
        x, _, _, lumped = heat.volumes(seed)
        heat.heating(cfg, x, lumped); cfg['sim']['max_steps'] = '100'
        model = run_model(exe, folder, cfg, 'column')
    x, conn, volume, lumped = heat.volumes(model)
    assert int(model.ndims) == ndims and len(x) == 2**ndims
    beta = PHI*alpha_f+(ALPHA-PHI)*alpha_s
    lag = ALPHA**2/(BULK+(SHEAR/3 if ndims == 2 else 0))
    nphi = (1+math.sin(math.radians(20)))/(1-math.sin(math.radians(20)))
    npsi = (1+math.sin(math.radians(10)))/(1-math.sin(math.radians(10)))
    lame = BULK-2*SHEAR/3
    axial = lateral = previous_pressure = previous_temperature = 0.
    scale = volume.sum()*(SPEED*DURATION+beta*heat.RATE*heat.STOP)
    worst_budget = worst_pressure = worst_stress = 0.
    history = []
    for row in scan_frames(str(folder/'column')):
        frame, time = row['frame'], row['time']
        theta = heat.RATE*min(time, heat.STOP)
        reference = (ALPHA*SPEED*time+beta*theta+lag*previous_pressure)/(STORAGE+lag) if frame else 0.
        if frame:
            axial -= (lame+2*SHEAR)*SPEED*DT+BULK*alpha_s*(theta-previous_temperature)
            lateral -= lame*SPEED*DT+BULK*alpha_s*(theta-previous_temperature)
            axial, lateral = edge_return(axial, lateral, nphi, npsi)
        stress = model.read_field(frame, 'stress')
        expected = np.zeros_like(stress)
        expected[:, :ndims] = lateral-ALPHA*previous_pressure
        expected[:, ndims-1] = axial-ALPHA*previous_pressure
        worst_stress = max(worst_stress, float(np.max(abs(stress-expected)))/(BULK*SPEED*DURATION))
        temperature = model.read_field(frame, 'temperature')
        np.testing.assert_allclose(temperature, heat.T0+theta, rtol=0, atol=1e-9)
        p = model.read_field(frame, 'pore pressure')
        strain = model.read_field(frame, 'strain')[:, :ndims].sum(axis=1)
        dp = water.checkpoint_field(model, frame, 'pending pore pressure increment')
        content = float(volume @ (STORAGE*p[conn].mean(axis=1)+ALPHA*strain-
                                  beta*(temperature[conn].mean(axis=1)-heat.T0)))
        pending = -lag*float(volume @ dp[conn].mean(axis=1))
        worst_budget = max(worst_budget, abs(content+pending)/scale)
        worst_pressure = max(worst_pressure, float(np.max(abs(p-reference)))*STORAGE/(SPEED*DURATION+beta*10))
        history.append([time, theta, reference, float(p.mean()), content, pending])
        previous_pressure, previous_temperature = reference, theta
    plastic = float(model.read_field(model.frames[-1], 'plastic strain').max())
    assert plastic > 1e-5 and max(worst_budget, worst_pressure, worst_stress) < 1e-9, (
        plastic, worst_budget, worst_pressure, worst_stress)
    np.savetxt(folder/'history.csv', history, delimiter=',', comments='',
               header='time_s,temperature_rise_K,reference_pressure_Pa,mean_pressure_Pa,physical_content_m3,pending_split_m3')
    return dict(case='pt-thermal', dimension=ndims, frames=len(history), max_plastic_strain=plastic,
                max_thermal_budget_error=worst_budget, max_pressure_reference_error=worst_pressure,
                max_stress_reference_error=worst_stress,
                scope='Uniform prescribed heating plus compression; nonzero solid expansion and two-face plastic return. No shear-heating or open-enthalpy claim.')


def check_constitutive_cases(args, exe, output, report):
    cases = [('pt', 0, 'elastic', False, True), ('pt', 0, 'elasto-plastic', False, True),
             ('pt', 10, 'elasto-plastic', False, True), ('pt', -10, 'elasto-plastic', False, True),
             ('explicit', 10, 'elasto-plastic', False, True), ('pt', 10, 'elasto-plastic', True, True),
             ('explicit', 10, 'elasto-plastic', True, True)]
    plane_strains = (False, True) if args.ndims == 2 else (False,)
    cases.extend(('pt', 0, rheology, False, plane_strain)
                 for rheology in ('maxwell', 'viscous') for plane_strain in plane_strains)
    for method, psi, rheology, flowing, plane_strain in cases:
        elastic = rheology == 'elastic'
        cfg = configuration(method, psi, elastic, flowing)
        if rheology in ('maxwell', 'viscous'):
            name = f'{method}-{rheology}' + ('-plane-strain' if plane_strain else '')
            cfg['mat'].update(rheology_type=rheology, is_plane_strain=str(plane_strain).lower(),
                              min_viscosity='1e5', max_viscosity='1e5')
        else:
            name = f'{method}-psi{psi}'+('-elastic' if elastic else '')+('-flow' if flowing else '')
        folder = output/name; folder.mkdir()
        model = run_model(exe, folder, cfg, 'column')
        assert int(model.ndims) == args.ndims
        item = dict(case=name, **analyze(folder, method))
        if method == 'pt' and psi == 10 and not flowing:
            same = folder/'restart'; same.mkdir()
            item['exact_restart_payloads'] = exact_continuation(exe, same, cfg, folder/'column')
            changed = folder/'changed'; changed.mkdir()
            switched = copy.deepcopy(cfg)
            switched['control']['fixed_dt'] = '.02'
            switched['sim'].update(is_restarting='true', restarting_from_modelname=str(folder/'column'),
                                    restarting_from_frame='20', max_steps='60')
            resumed = run_model(exe, changed, switched, 'column')
            item['changed_step'] = analyze(folder, method, (resumed, 20))
        report['cases'].append(item)
        write_json(output/'summary.json', report)
        print(json.dumps(item), flush=True)


def check_drained_and_sediment_cases(args, exe, output, report):
    for method in ('pt', 'explicit'):
        drained = output/f'{method}-drained'; drained.mkdir()
        cfg = configuration(method, 10, flowing=True)
        cfg['bc']['hbc_z1'] = '2'
        run_model(exe, drained, cfg, 'column')
        report['cases'].append(dict(case=drained.name, **analyze(drained, method, open_boundary=True)))
        print(json.dumps(report['cases'][-1]), flush=True)
        for surface_process in (0, 1):
            folder = output/f'{method}-moving-surface-{surface_process}'
            report['cases'].append(moving_surface(exe, folder, args.ndims, method, surface_process))
            print(json.dumps(report['cases'][-1]), flush=True)
        for viscous in ((False, True) if args.ndims == 2 else (True,)):
            for mesh_check in (False, True):
                rheology = '-viscous' if viscous else ''
                folder = output/f'{method}{rheology}-sediment-{int(mesh_check)}'
                report['cases'].append(sediment_stress(exe, folder, method, mesh_check,
                                                        dim=args.ndims, viscous=viscous))
                print(json.dumps(report['cases'][-1]), flush=True)
        if method == 'pt':
            folder = output/'pt-viscous-unsaturated-sediment-0'
            report['cases'].append(sediment_stress(exe, folder, method, False, dim=args.ndims,
                                                    viscous=True, saturation_law=SEDIMENT_LAW))
            print(json.dumps(report['cases'][-1]), flush=True)
        folder = output/f'{method}-sediment-porosity'
        report['cases'].append(sediment_porosity(exe, folder, method, args.ndims))
        print(json.dumps(report['cases'][-1]), flush=True)
    folder = output/'explicit-dry-sediment-porosity'
    report['cases'].append(sediment_porosity(exe, folder, 'explicit', args.ndims, hydraulic=False))
    print(json.dumps(report['cases'][-1]), flush=True)


def check_pressure_couplings(args, exe, output, report):
    retained = output/'pt-gardner'; retained.mkdir()
    report['cases'].append(saturation_check(exe, retained, args.ndims))
    print(json.dumps(report['cases'][-1]), flush=True)
    rsf = output/'pt-rsf'; rsf.mkdir()
    report['cases'].append(rsf_check(exe, rsf, args.ndims))
    print(json.dumps(report['cases'][-1]), flush=True)
    for mixed in (False, True):
        folder = output/f'pt-mixed-stress-content-{int(mixed)}'
        report['cases'].append(pt_mixed_stress_content(exe, folder, args.ndims, mixed))
        print(json.dumps(report['cases'][-1]), flush=True)
    thermal = output/'pt-thermal'; thermal.mkdir()
    report['cases'].append(thermal_check(exe, thermal, args.ndims))
    print(json.dumps(report['cases'][-1]), flush=True)


def replay_checks(exe, output):
    report = json.loads((output/'summary.json').read_text())
    assert report['passed']
    for name, sha in report['artifacts_sha256'].items():
        assert digest(output/name) == sha, name
    for index, previous in enumerate(report['cases']):
        name = previous['case']; folder = output/name
        dim = previous['dimension']
        if name == 'pt-gardner':
            current = saturation_check(exe, folder, dim, replay=True)
        elif 'mixed_stress' in previous:
            current = pt_mixed_stress_content(exe, folder, dim, previous['mixed_stress'], replay=True)
        elif 'sediment_markers' in previous:
            current = sediment_porosity(exe, folder, name.split('-', 1)[0], dim, replay=True,
                                        hydraulic='-dry-' not in name)
        elif 'sediment_mesh_check' in previous:
            method = name.split('-', 1)[0]
            current = sediment_stress(exe, folder, method, previous['sediment_mesh_check'],
                                      dim=dim, viscous=previous.get('viscous', False),
                                      saturation_law=SEDIMENT_LAW if previous.get('unsaturated') else None,
                                      replay=True)
        elif 'surface_process' in previous:
            method = name.split('-', 1)[0]
            current = moving_surface(exe, folder, dim, method, previous['surface_process'], replay=True)
        elif name == 'pt-rsf':
            current = rsf_check(exe, folder, dim, replay=True)
        elif name == 'pt-thermal':
            current = thermal_check(exe, folder, dim, replay=True)
        else:
            method = 'pt' if name.startswith('pt-') else 'explicit'
            current = dict(case=name, **analyze(folder, method,
                                               open_boundary=name.endswith('-drained')))
            if isinstance(previous['changed_step'], dict):
                resumed = Dynearthsol(str(folder/'changed/column'))
                current['changed_step'] = analyze(folder, method, (resumed, 20))
                same = Dynearthsol(str(folder/'restart/resumed'))
                current['exact_restart_payloads'] = compare_continuation(folder/'restart', str(folder/'column'), same)
        assert current == previous, (name, current, previous)
        report['cases'][index] = current
    for name, sha in report['artifacts_sha256'].items():
        assert digest(output/name) == sha, ('replay changed an artifact', name)
    report['analyzer_sha256'] = digest(__file__)
    write_json(output/'summary.json', report)
    print('PASS: all hashes, content references and restart payloads replayed')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path); parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--replay', action='store_true', help='Verify all hashes and reconstruct references without running DES')
    mode.add_argument('--pore-coupling', action='store_true', help='Check saturated plastic pore content and work')
    args = parser.parse_args()
    exe, output = args.executable.resolve(), args.output.resolve()
    if args.pore_coupling:
        output.mkdir(parents=True, exist_ok=False)
        cases = [plastic_pore_coupling(exe, output/method, args.ndims, method) for method in ('pt', 'explicit')]
        write_json(output/'summary.json', dict(cases=cases, executable_sha256=digest(exe)))
        print(json.dumps(cases, indent=2))
        return
    if args.replay:
        replay_checks(exe, output)
        return
    output.mkdir(parents=True, exist_ok=False)
    report = dict(executable=str(exe), executable_sha256=digest(exe), runner_sha256=digest(__file__), cases=[])
    check_constitutive_cases(args, exe, output, report)
    check_pressure_couplings(args, exe, output, report)
    check_drained_and_sediment_cases(args, exe, output, report)
    assert digest(exe) == report['executable_sha256']
    report['artifacts_sha256'] = file_hashes((p for p in output.rglob('*') if p.name != 'summary.json'), output)
    report['passed'] = True
    write_json(output/'summary.json', report)


if __name__ == '__main__':
    main()
