#!/usr/bin/env python3
"""Finite-grain plastic pore dilation, compaction and recovery.

Prescribed affine material paths isolate constitutive history from mechanical
equilibrium. Check the linear Biot source ledger and sealed finite-density mass.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

import check_plastic_content as plastic
from check_heat_restart import checkpoint_copy, reject

ROOT = plastic.ROOT
sys.path.insert(0, str(ROOT/'tests/functional'))

ALPHA, PHI, GRAIN, FLUID = .8, .25, 1e8, 1e8
T0, TAU = 293., .25


from des_case import reset_boundaries, restart_check, run_model, write_json
from des_test_utils import compare_continuation, simplex_volumes
from mass_reference import Cell


def configuration(method, psi, *, sealed=False, temperature=T0, energy=0.):
    cfg = plastic.configuration(method, psi)
    cfg['sim'].update(max_steps='100', has_marker_output='true')
    cfg['mesh'].update(resolution='1', largest_size='1', smallest_size='1')
    cfg['control'].update(fixed_dt='.01', is_using_mixed_stress='false',
                          use_global_velocity_scaling=str(method == 'gvs'))
    cfg['control']['porosity_evolution_option'] = '1'
    cfg['mat'].update(biot_coeff=repr([ALPHA]), bulk_modulus_s=repr([GRAIN]),
                      fluid_bulk_modulus=repr([FLUID]),
                      permeability_evolution_option='2', hydraulic_perm='[1e-18]', pore_recovery_time=repr([TAU]),
                      pore_recovery_temperature=repr([T0]), pore_recovery_energy=repr([energy]))
    cfg['ic'].update(temperature_option='4', temperature_background=repr(temperature),
                     temperature_anomaly_amplitude='0')
    if not sealed:
        reset_boundaries(cfg['bc'], hbc='2')
    return cfg


def check(model, cfg, method):
    dim = int(model.ndims)
    x, conn = (model.read_field(0, k) for k in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, conn)
    lag = ALPHA**2/(plastic.BULK+(plastic.SHEAR/3 if dim == 2 else 0)) if method == 'pt' else 0
    tau0 = json.loads(cfg['mat']['pore_recovery_time'])[0]
    energy = json.loads(cfg['mat']['pore_recovery_energy'])[0]
    old = None
    max_dilation = max_compaction = 0.
    errors = dict(plastic_volume=0., flow_rule=0., porosity=0., recoverable=0., source=0., pressure=0.)
    factor = lambda a: (1+math.sin(math.radians(a)))/(1-math.sin(math.radians(a)))
    nphi = factor(20)
    psi = json.loads(cfg['mat']['dilation_angle0'])[0]
    sine = math.sin(math.radians(psi))
    npsi = factor(psi)
    lame = plastic.BULK-2*plastic.SHEAR/3
    failure_coeff = json.loads(cfg['mat'].get('failure_pressure_coeff', '[1]'))[0]
    phi_ref = np.full(len(conn), PHI)
    dilation_ref = np.zeros(len(conn))
    for frame, time in zip(model.frames, model.time):
        data = {k: model.read_field(frame, k) for k in
                ('pore dilation', 'plastic volume increment', 'porosity', 'permeability',
                 'strain', 'stress', 'temperature', 'pore pressure', 'fluid balance')}
        data['syy'] = (plastic.water.checkpoint_field(model, frame, 'stressyy')
                       if dim == 2 else np.zeros(len(conn)))
        data['pending'] = plastic.water.checkpoint_field(model, frame, 'pending pore pressure increment')
        data['time'] = time
        if old:
            dt = time-old['time']
            t = data['temperature'][conn].mean(axis=1)
            rate = (T0/t)/tau0*np.exp(-energy/8.3144*(1/t-1/T0))
            recovered = dilation_ref*(-np.expm1(-dt*rate))
            de = (data['strain']-old['strain'])[:, :dim].sum(axis=1)
            dp = (data['pore pressure']-old['pore pressure'])[conn].mean(axis=1)
            used = old['pending'] if method == 'pt' else data['pending']
            # Full three-dimensional Hooke inverse, independently using saved
            # hidden plane-strain stress, excludes consumed pressure stress.
            trace0 = old['stress'][:, :dim].sum(axis=1)+(old['syy'] if dim == 2 else 0)
            trace1 = data['stress'][:, :dim].sum(axis=1)+(data['syy'] if dim == 2 else 0)
            dep = de-(trace1-trace0-3*ALPHA*used[conn].mean(axis=1))/(3*plastic.BULK)
            computed = data['plastic volume increment']
            # Independent two-face Mohr-Coulomb compression-edge flow rule.
            strength_pressure = old['pore pressure'] if method == 'pt' else data['pore pressure']
            shift = (ALPHA*used + failure_coeff*strength_pressure)[conn].mean(axis=1)
            axial = old['stress'][:, dim-1]+shift+(lame+2*plastic.SHEAR)*de
            lateral = old['stress'][:, 0]+shift+lame*de
            cohesion = json.loads(cfg['mat']['cohesion0'])[0]
            if psi > 0:
                # Constant input angle through 0.1 reference shear strain.
                # The surviving plastic volume gives the relaxed geometry.
                capacity = -(failure_coeff-PHI)*math.expm1(-.2*sine)
                structural = PHI-(failure_coeff-PHI)*np.expm1(-old['pore dilation'])
                excess = np.maximum(structural,old['porosity'])-PHI
                scaled = sine*np.clip(1-excess/capacity, 0., 1.)
                npsi = (1+scaled)/(1-scaled)
            multiplier = np.maximum(-(axial-nphi*lateral+2*cohesion*math.sqrt(nphi))/(
                plastic.SHEAR*(2+nphi*npsi)+lame*(nphi-1)*(npsi-1)), 0.)
            if float(cfg['bc']['vbc_val_z1']) < 0:
                errors['flow_rule'] = max(errors['flow_rule'], float(abs(computed-(npsi-1)*multiplier).max()))
            errors['plastic_volume'] = max(errors['plastic_volume'], float(abs(dep-computed).max()))
            dilation_ref = np.maximum(0., dilation_ref-recovered+dep)
            errors['recoverable'] = max(errors['recoverable'], float(abs(dilation_ref-data['pore dilation']).max()))
            # Store the accepted plastic pore volume in this step's porosity.
            # Explicit flow still consumes that pressure source at its next step.
            plastic_pores = (failure_coeff-ALPHA)*dep
            previous_phi = phi_ref
            phi_ref = ALPHA-(ALPHA-previous_phi)*np.exp(-de-dp/GRAIN+recovered)+plastic_pores
            errors['porosity'] = max(errors['porosity'], float(abs(phi_ref-data['porosity']).max()))
            loss = (ALPHA-previous_phi)*np.expm1(recovered)
            # PT consumes the accepted increment; explicit flow consumes it one step later.
            plastic_source = (failure_coeff-ALPHA)*(computed if method == 'pt'
                                                   else old['plastic volume increment'])
            driving = ALPHA*de + plastic_source - loss + lag*old['pending'][conn].mean(axis=1)
            source = float(volume@driving)
            errors['source'] = max(errors['source'], abs(source-data['fluid balance'][1]))
            p = data['pore pressure'][conn].mean(axis=1)
            p0 = old['pore pressure'][conn].mean(axis=1)
            if cfg['bc']['hbc_z1'] == '0':
                storage = previous_phi/FLUID+(ALPHA-previous_phi)/GRAIN
                reference = -driving/(storage+lag)
                errors['pressure'] = max(errors['pressure'], float(abs((p-p0)-reference).max()))
            max_dilation = max(max_dilation, float(computed.max()))
            max_compaction = max(max_compaction, float(-computed.min()))
        np.testing.assert_allclose(data['porosity'], phi_ref, rtol=0, atol=3e-13)
        np.testing.assert_allclose(data['permeability'],
            json.loads(cfg['mat']['hydraulic_perm'])[0]*(data['porosity']/PHI)**3, rtol=3e-14, atol=0)
        old = data
    for key in ('plastic_volume', 'flow_rule', 'recoverable', 'porosity', 'source'):
        assert errors[key] < 3e-13, (key, errors)
    assert errors['pressure'] < 1e-7, errors
    return dict(errors=errors, max_dilative_increment=max_dilation,
                max_compactive_increment=max_compaction, final_recoverable=float(old['pore dilation'].max()))


def check_finite_density(exe, folder, method):
    cfg = configuration(method, 10, sealed=True)
    cfg['control'].update(fluid_mass_option='1', is_quasi_static='true')
    cfg['mat'].update(hydraulic_perm='[0]', failure_pressure_coeff='[1]')
    folder.mkdir()
    model = run_model(exe, folder, cfg, 'column')
    conn = model.read_field(0, 'connectivity')
    assert len(model.frames) == 101
    initial_mass = model.read_field(0, 'fluid mass').sum()
    cell = Cell(phi0=PHI, alpha=ALPHA, grain_bulk=GRAIN, shear=plastic.SHEAR)
    x = np.zeros(len(conn))
    cumulative = np.zeros(len(conn))
    shear_shift = np.zeros(len(conn))
    dilation_ref = np.zeros(len(conn))
    porosity_error = mass_error = largest_increment = 0.
    old = None
    for frame, time in zip(model.frames, model.time):
        phi = model.read_field(frame, 'porosity')
        strain = model.read_field(frame, 'strain')[:, :model.ndims].sum(axis=1)
        pressure = model.read_field(frame, 'pore pressure')[conn].mean(axis=1)
        dilation = model.read_field(frame, 'pore dilation')
        if old is not None:
            old_strain, old_pressure, old_time = old
            recovery = dilation_ref*(-np.expm1(-(time-old_time)/TAU))
            # b = 1, so the extra volume is weighted by the previous Kd/Ks.
            bulk = cell.frame(x)[1]
            plastic_volume = model.read_field(frame, 'plastic volume increment')
            dilation_ref = np.maximum(0., dilation_ref-recovery+plastic_volume)
            increment = (bulk/GRAIN)*plastic_volume
            x += strain-old_strain-recovery
            trial = cell.frame(x)[0]
            for e in np.flatnonzero(increment):
                target = trial[e]+increment[e]
                x[e] = brentq(lambda z: cell.frame(z)[0]-target, cell.path[0].t_min,
                              cell.path[1].t_max, xtol=1e-17)
            # Infer the elastic deviator from the returned stress, including
            # the hidden normal component in a plane-strain checkpoint.
            stress = model.read_field(frame, 'stress')
            normal = stress[:,:model.ndims]
            if model.ndims == 2:
                normal = np.column_stack((normal,plastic.water.checkpoint_field(model,frame,'stressyy')))
            dev = normal-normal.mean(axis=1,keepdims=True)
            g = model.read_field(frame,'drained shear modulus')
            norm = ((dev**2).sum(axis=1)+2*(stress[:,model.ndims:]**2).sum(axis=1))/(4*g*g)
            target = x-shear_shift
            x = np.array([cell.coordinate(y,q) for y,q in zip(target,norm)])
            shear_shift = x-target
            x += (pressure-old_pressure)/GRAIN
            reference = cell.frame(x)[0]
            porosity_error = max(porosity_error, float(np.max(abs(phi-reference))))
            cumulative += increment
            largest_increment = max(largest_increment, float(np.max(abs(increment))))
        np.testing.assert_allclose(model.read_field(frame, 'plastic pore content'), cumulative,
                                   rtol=0, atol=3e-13)
        np.testing.assert_array_equal(model.read_field(frame, 'pending plastic pore content'), 0.)
        mass = model.read_field(frame, 'fluid mass').sum()
        buffer = model.read_field(frame, 'hydraulic split buffer').sum()
        mass_error = max(mass_error, abs((mass+buffer)/initial_mass-1))
        np.testing.assert_allclose(dilation, dilation_ref, rtol=0, atol=3e-13)
        old = strain, pressure, time
    assert largest_increment > 1e-9, largest_increment
    assert porosity_error < 3e-13 and mass_error < 3e-12, (porosity_error, mass_error)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                      restarting_from_frame='50')
    resumed = run_model(exe, folder, cfg, 'resumed')
    count = compare_continuation(folder, model.modelname, resumed)
    return dict(method=method, max_porosity_error=porosity_error, relative_mass_error=mass_error,
                exact_restart_payloads=count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, output = args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = []
    for method, psi, sealed, t, energy in (
        ('pt', 10, False, T0, 0), ('pt', -10, False, T0, 0), ('pt', 0, False, T0, 0),
        ('explicit', 10, False, T0, 0), ('gvs', 10, False, T0, 0),
        ('pt', 10, True, T0, 0), ('explicit', 10, True, T0, 0),
        ('pt', 10, False, 353., 25000.)):
        folder = output/f'{method}-psi{psi:g}-sealed{int(sealed)}-T{t:g}'
        folder.mkdir()
        cfg = configuration(method, psi, sealed=sealed, temperature=t, energy=energy)
        model = run_model(exe, folder, cfg, 'column')
        result = check(model, cfg, method)
        assert result['max_dilative_increment'] > 1e-9 if psi > 0 else (
            result['max_compactive_increment'] > 1e-9 if psi < 0 else
            result['max_dilative_increment'] < 1e-16 and result['max_compactive_increment'] < 1e-16)
        # Actual output continuation, including all optional history payloads.
        restart = copy.deepcopy(cfg)
        restart['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                               restarting_from_frame='50', max_steps='100')
        resumed = run_model(exe, folder, restart, 'resumed')
        count = compare_continuation(folder, model.modelname, resumed)
        result.update(method=method, dilation_degrees=psi, sealed=sealed,
                      temperature=t, exact_restart_payloads=count)
        # Stop loading, raise the cohesion to exclude further yielding and
        # change dt. The surviving dilation has an exponential reference.
        restart['bc']['vbc_val_z1'] = '0'
        restart['mat'].update(cohesion0='[1e9]', cohesion1='[1e9]')
        restart['control']['fixed_dt'] = '.025'
        hold = run_model(exe, folder, restart, 'hold')
        initial = hold.read_field(hold.frames[0], 'pore dilation')
        effective = TAU*(t/T0)*math.exp(energy/8.3144*(1/t-1/T0))
        worst = 0.
        for frame, time in zip(hold.frames, hold.time):
            target = initial*np.exp(-(time-hold.time[0])/effective)
            worst = max(worst, float(abs(hold.read_field(frame, 'pore dilation')-target).max()))
        assert worst < 1e-14, worst
        result['changed_step_hold_dilation_error'] = worst
        report.append(result)
        print('PASS', folder.name, flush=True)
    for elastic in (False, True):
        folder = output/('elastic-extension' if elastic else 'plastic-extension')
        folder.mkdir()
        cfg = configuration('pt', 10)
        cfg['bc']['vbc_val_z1'] = '.001'
        if elastic:
            cfg['mat'].update(cohesion0='[1e9]', cohesion1='[1e9]')
        model = run_model(exe, folder, cfg, 'column')
        result = check(model, cfg, 'pt')
        eta = model.read_field(100, 'pore dilation')
        assert eta.max() < 1e-16 if elastic else eta.min() > 1e-5
        restart = copy.deepcopy(cfg)
        restart['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                               restarting_from_frame='100', max_steps='150')
        restart['bc']['vbc_val_z1'] = '0'
        restart['mat'].update(cohesion0='[1e9]', cohesion1='[1e9]')
        restart['control']['fixed_dt'] = '.025'
        hold = run_model(exe, folder, restart, 'hold')
        phi0, phi1 = (hold.read_field(f, 'porosity') for f in (100, 150))
        k0, k1 = (hold.read_field(f, 'permeability') for f in (100, 150))
        if elastic:
            np.testing.assert_array_equal(phi0, phi1)
        else:
            assert (phi0 > PHI).all() and (k0 > 1e-18).all()
            assert (phi1 < phi0).all() and (k1 < k0).all()
            h = eta*(1-math.exp(-(hold.time[-1]-hold.time[0])/TAU))
            np.testing.assert_allclose(phi1, ALPHA-(ALPHA-phi0)*np.exp(h), atol=3e-14, rtol=0)
        result.update(case=folder.name, initial_hold_porosity=phi0.tolist(),
                      final_hold_porosity=phi1.tolist(), elastic_porosity_preserved=elastic)
        report.append(result)
    # Real changes of connectivity must preserve continuation of all history.
    cfg = configuration('pt', 10)
    cfg['sim']['has_output_during_remeshing'] = 'true'
    cfg['mesh'].update(meshing_elem_shape='0', quality_check_step_interval='1', min_quality='.999',
                        resolution='.5', largest_size='.5', smallest_size='.25')
    cfg['control']['has_moving_mesh'] = 'true'
    restart_check(exe, cfg, output/'remesh', 4, 1, require_remesh=True)
    # Partial and non-finite history cannot be reconstructed on restart.
    cfg = configuration('pt', 10)
    source = output/'pt-psi10-sealed0-T293'/'column'
    bad = output/'bad-history'
    checkpoint_copy(source, 50, bad, drop=('pore dilation',))
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=str(bad),
                      restarting_from_frame='50', max_steps='1')
    reject(exe, output, cfg, 'missing-history', 'requires saved recoverable dilation')
    count = len(plastic.Dynearthsol(str(source)).read_field(50, 'pore dilation'))
    checkpoint_copy(source, 50, bad, replace={'pore dilation': np.full(count, np.nan).tobytes()})
    reject(exe, output, cfg, 'nan-history', 'Invalid recoverable pore dilation')
    finite_density = [check_finite_density(exe, output/f'finite-density-{method}', method)
                      for method in ('pt', 'explicit')]
    write_json(output/'summary.json', dict(passed=True, cases=report, rejected_checkpoints=2,
        finite_density=finite_density))


if __name__ == '__main__':
    main()
