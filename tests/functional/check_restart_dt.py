#!/usr/bin/env python3
"""Check changed restart controls against independent timestep/mass identities.

The tiny elastic cell tests exact continuation with unchanged controls and the
first explicit interval after changing mechanical method, inertia, scaling or
fixed dt. --legacy-executable adds restarts from the PT checkpoints it writes.
"""

import argparse
import copy
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import (checkpoint_arrays, compare_continuation, digest,
                            fields, mesh_measures, read_config, roller_free, run_des, simplex_gradients, write_surface_poly)

BULK, SHEAR, DENSITY = 2e7, 1e7, 2650.


def config():
    cfg = read_config(ROOT/'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(max_time_in_yr='1e6', output_step_interval='1',
                      output_time_interval_in_yr='1e6', is_outputting_averaged_fields='false')
    cfg['control'].update(gravity='0', has_thermal_diffusion='false',
                          has_hydraulic_diffusion='false', has_moving_mesh='false',
                          use_global_velocity_scaling='false', inertial_scaling='1e5',
                          characteristic_speed='1e-5', dt_fraction='.2', fixed_dt='1',
                          mass_scaling_reference_speed='shear', is_using_mixed_stress='false')
    cfg['bc'].update(vbc_x1='1', stress_val_z1='-1000')
    cfg['ic'].update(has_body_force_adjustment='false', weakzone_option='0')
    cfg['mat'].update(bulk_modulus=f'[{BULK}]', shear_modulus=f'[{SHEAR}]',
                      rho0=f'[{DENSITY}]', alpha='[0]')
    return cfg


def run(executable, folder, cfg, name, steps, source=None):
    cfg = copy.deepcopy(cfg)
    cfg['sim'].update(modelname=name, max_steps=str(steps),
                      is_restarting=str(source is not None).lower())
    if source is not None:
        cfg['sim'].update(restarting_from_modelname=str(source), restarting_from_frame='1')
    run_des(executable, folder, name, cfg)
    return Dynearthsol(str(folder/name))


def characteristic_speed(cfg):
    speed = cfg.getfloat('control', 'characteristic_speed')
    return speed or abs(cfg.getfloat('bc', 'vbc_val_x1'))


def expected_dt(cfg, height):
    c = cfg['control']
    fixed = c.getfloat('fixed_dt')
    if fixed:
        return fixed
    speed = (characteristic_speed(cfg)*c.getfloat('inertial_scaling')
             if c.getboolean('is_quasi_static') else math.sqrt((BULK + 4*SHEAR/3)/DENSITY))
    return .5*height/speed*c.getfloat('dt_fraction')


def check_interval(folder, cfg, model):
    rows = scan_frames(str(folder/'resumed'))
    x, height, lumped = mesh_measures(model)
    expected = expected_dt(cfg,height)
    checkpoint = fields(folder/f'resumed.save.{model.frames[1]:06d}')
    saved = float(np.frombuffer(checkpoint['dt'],dtype=np.float64)[0])
    actual = rows[1]['time']-rows[0]['time']
    result = dict(expected_dt=expected,first_interval=actual,saved_next_dt=saved,
                  height=height,dimension=int(model.ndims))
    np.testing.assert_allclose([actual,saved],expected,rtol=2e-13,atol=2e-15)
    if not cfg['control'].getboolean('has_PT'):
        c = cfg['control']
        rho = BULK/(characteristic_speed(cfg)*c.getfloat('inertial_scaling'))**2 \
              if c.getboolean('is_quasi_static') else DENSITY
        free = roller_free(x)
        before = model.read_field(model.frames[0],'velocity')
        after = model.read_field(model.frames[1],'velocity')
        force = model.read_field(model.frames[1],'force')
        expected_increment = expected*force/(rho*lumped[:,None])
        error = float(np.max(np.abs((after-before-expected_increment)[free])))
        scale = max(float(np.max(np.abs(before))),float(np.max(np.abs(after))),1e-30)
        assert error <= 64*np.finfo(float).eps*scale+2e-12*float(np.max(np.abs(expected_increment)))
        result['velocity_mass_identity_absolute_error'] = error
    return result


def diffusion_dt(folder, name, model, c):
    frame = model.frames[0]
    # Read the projected surface directly and invert the P1 basis.
    data = checkpoint_arrays(folder/f'{name}.save.{frame:06d}', ('segment', 'segflag'))
    top = data['segment'].reshape(-1, model.ndims)[(data['segflag'] & 32) != 0]
    x = model.read_field(frame, 'coordinate')[:, :-1]
    if model.ndims == 2:
        nodes = np.unique(top)
        order = nodes[np.argsort(x[nodes, 0])]
        top = np.column_stack((order[:-1], order[1:]))
    gradients = simplex_gradients(x, top)
    height2 = 1 / np.sum(gradients**2, axis=2).max()
    kappa = c.getfloat('surface_diffusivity')
    if model.ndims == 2:
        kappa *= max(1., c.getfloat('surf_diff_ratio_terrig'), c.getfloat('surf_diff_ratio_marine'))
    return .5*height2 / model.ndims / kappa * c.getfloat('dt_fraction')


def surface_diffusion(executable, folder):
    import h5py

    cfg = config()
    c = cfg['control']
    c.update(has_PT='false', has_moving_mesh='true', fixed_dt='0', surface_process_option='1',
             surface_diffusivity='10', surf_diff_ratio_terrig='2', surf_diff_ratio_marine='3')
    result = {}

    def check(name, source=None):
        model = run(executable, folder, cfg, name, 2, source)
        if (c.getfloat('fixed_dt') or c.getint('surface_process_option') == 0
                or not c.getboolean('has_moving_mesh')):
            expected = expected_dt(cfg, mesh_measures(model)[1])
        else:
            expected = diffusion_dt(folder, name, model, c)
        a, b = scan_frames(str(folder/name))[:2]
        interval = b['time'] - a['time']
        np.testing.assert_allclose(interval, expected, rtol=2e-13, atol=2e-15)
        result[name] = interval
        return model.ndims

    dimension = check('fresh')
    c.update(surface_diffusivity='100', surf_diff_ratio_terrig='5')
    check('resumed', folder/'fresh')
    # Older frames had no surface limit. The saved interval is too large here.
    path = folder/'fresh.save.000001.vtkhdf'
    for version, size in ((2, 13), (1, 11)):
        with h5py.File(path, 'r+') as f:
            if version == 2:
                assert f['dt controls version'][0] == 3 and f['dt controls'].size == 14
            f['max_global_vel_mag'][...] = 7.e-6
            f['dt controls version'][...] = version
            controls = f['dt controls'][:size]
            del f['dt controls'], f['Checkpoint/dt controls']
            f['dt controls'] = controls
            f['Checkpoint/dt controls'] = f['dt controls']
        check(f'v{version}', folder/'fresh')
        with h5py.File(folder/f'v{version}.save.000002.vtkhdf') as f:
            assert f['max_global_vel_mag'][0] == 7.e-6
        # An old checkpoint may also carry a tighter, transient accuracy limit.
        with h5py.File(path, 'r+') as f:
            saved = f['dt'][0]
            short = min(saved, result['resumed'])*.25
            f['dt'][...] = short
        run(executable, folder, cfg, f'short-v{version}', 2, folder/'fresh')
        a, b = scan_frames(str(folder/f'short-v{version}'))[:2]
        np.testing.assert_allclose(b['time']-a['time'], short, rtol=1e-11, atol=2e-15)
        with h5py.File(path, 'r+') as f:
            f['dt'][...] = saved
    if dimension == 2:
        c.update(surface_process_option='102')
        check('with-deposition')
    c.update(surface_process_option='1', fixed_dt='1e-6')
    check('fixed')
    c.update(fixed_dt='0', surface_process_option='0')
    check('disabled')
    c.update(has_moving_mesh='false', surface_process_option='1')
    check('stationary')
    if dimension == 2:
        # Without motion the cliff stays vertical. The diffusion operator
        # must diagnose it after the automatic step has been selected.
        poly = folder/'cliff.poly'
        write_surface_poly(poly, [0, .5, .5, 1], [0, 0, .25, .25], 1, .05)
        cfg['mesh'].update(meshing_option='90', poly_filename=str(poly.resolve()))
        cfg['sim'].update(modelname='cliff', max_steps='1')
        c.update(has_moving_mesh='true', surface_diffusivity='1e-10')
        cfg['bc'].update(stress_val_z1='0', vbc_val_x1='0')
        cliff = run_des(executable, folder, 'cliff', cfg, check=False)
        assert cliff.returncode == 42 and 'Invalid horizontal projection' in cliff.stdout, cliff.stdout[-500:]

        # Horizontal compression on the same face separates its endpoints
        # before diffusion. Use a small diffusivity to resolve the narrow gap.
        cfg['bc'].update(stress_bc_z1='1', stress_val_z1='-1e6')
        opened = run(executable, folder, cfg, 'opening-cliff', 1)
        before, after = (opened.read_field(frame, 'coordinate') for frame in opened.frames[:2])
        edge = (before[:, 0] == .5) & (before[:, 1] >= 0)
        assert edge.sum() == 2 and np.ptp(after[edge, 0]) > 0
    return result


def changed_boundary(executable, folder):
    cfg = config()
    cfg['control'].update(has_PT='false', characteristic_speed='0', fixed_dt='0')
    cfg['bc']['vbc_val_x1'] = '1e-5'
    run(executable, folder, cfg, 'fresh', 1)
    cfg['bc']['vbc_val_x1'] = '2e-5'
    model = run(executable, folder, cfg, 'resumed', 3, folder/'fresh')
    first = model.frames[0]
    x = model.read_field(first, 'coordinate')[:, 0]
    np.testing.assert_array_equal(model.read_field(first, 'velocity')[x == x.max(), 0], 2e-5)
    return check_interval(folder, cfg, model)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--legacy-executable',type=Path)
    args = parser.parse_args()
    executable, output = args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    report = dict(executable_sha256=digest(executable),cases=[],passed=False)
    def save():
        (output/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    sources = {}
    for method in ('pt','explicit'):
        folder = output/(method+'-unchanged');folder.mkdir()
        cfg = config();cfg['control']['has_PT'] = str(method=='pt').lower()
        if method == 'explicit':
            cfg['control']['fixed_dt'] = '0'
        run(executable,folder,cfg,'fresh',4)
        resumed = run(executable,folder,cfg,'resumed',4,folder/'fresh')
        payloads = compare_continuation(folder,'fresh',resumed)
        report['cases'].append(dict(name=method+'-unchanged',exact_payloads=payloads))
        sources[method] = folder/'fresh',cfg
        save()
    changes = [('pt-to-explicit','pt',dict(has_PT='false',fixed_dt='0')),
               ('pt-to-physical','pt',dict(has_PT='false',is_quasi_static='false',fixed_dt='0')),
               ('scaling','explicit',dict(inertial_scaling='1e6')),
               ('velocity-scale','explicit',dict(characteristic_speed='2e-5')),
               ('fraction','explicit',dict(dt_fraction='.1')),
               ('explicit-fixed','explicit',dict(fixed_dt='.0125')),
               ('pt-fixed','pt',dict(fixed_dt='.5')),
               ('pt-fixed-increase','pt',dict(fixed_dt='2'))]
    if args.legacy_executable:
        folder = output/'legacy-source';folder.mkdir()
        cfg = config()
        run(args.legacy_executable.resolve(),folder,cfg,'fresh',1)
        sources['legacy'] = folder/'fresh',cfg
        changes += [('legacy-to-explicit','legacy',dict(has_PT='false',fixed_dt='0')),
                    ('legacy-to-physical','legacy',dict(has_PT='false',is_quasi_static='false',fixed_dt='0'))]
    for name,kind,change in changes:
        folder = output/name;folder.mkdir()
        source,original = sources[kind]
        cfg = copy.deepcopy(original);cfg['control'].update(change)
        model = run(executable,folder,cfg,'resumed',3,source)
        try:
            result = check_interval(folder,cfg,model)
        except AssertionError:
            report['failure'] = name;save();raise
        report['cases'].append(dict(name=name,**result));save()
    report['cases'].append(dict(name='surface-diffusion',
                                **surface_diffusion(executable, output/'surface-diffusion')))
    report['cases'].append(dict(name='boundary-velocity',
                                **changed_boundary(executable, output/'boundary-velocity')))
    assert digest(executable) == report['executable_sha256']
    report['passed'] = True;save()
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
