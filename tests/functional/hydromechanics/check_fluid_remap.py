#!/usr/bin/env python3
"""Check fluid content, Biot stress, and exact continuation across remeshes.

Fixed saturated material properties only. Across each remesh the mobile
content changes only by what the domain change removes and adds, as DES
reports it; a remesh that is not meant to change the domain changes its
volume by at most 1e-6, and the moving-domain controls, a rigid translation,
add or remove the uniform excess content of the swept volume. This does not
check total retained mass. Sealed viscous cases also check the pending
fixed-stress contribution at the next physical step.
"""
import argparse
import json
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'tests/functional')]
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames


from des_case import (initial_porosity, material_properties, mean_stress_modulus, read_config,
                      reset_boundaries, run_des, run_model, write_json)
from des_test_utils import (checkpoint_array, checkpoint_file, edit_checkpoint, fields,
                            physical_differences, runtime_key, simplex_heights, simplex_volumes)

def configuration(case):
    cfg = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='flow', max_steps='3', has_marker_output='true',
                      has_output_during_remeshing='true')
    cfg['control']['PT_absolute_tolerance'] = '1e-8'
    if case in ('sealed', 'porosity', 'stiff-fluid'):
        cfg['bc']['hbc_z1'] = '0'
    if case in ('porosity', 'stiff-fluid'):
        cfg['mat'].update(num_materials='2')
        cfg['mat'].pop('porosity')
        cfg['ic'].update(porosity='[0.15, 0.45]', mattype_option='1',
                         layer_mattypes='[0, 1]', mattype_layer_depths='[0.5]')
    if case == 'stiff-fluid':
        cfg['control'].update(has_PT='false', has_thermal_diffusion='false',
                              fixed_dt='.001', gravity='0', inertial_scaling='1e5')
        cfg['ic'].update(porosity='[0.125, 0.375]', weakzone_option='0',
                         pore_pressure_option='2', pore_pressure_value='0',
                         has_body_force_adjustment='false')
        reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
        cfg['mat'].update(biot_coeff='[0.125, 0.375]', bulk_modulus='[7e9, 5e9]',
                          shear_modulus='[3e9, 2e9]', bulk_modulus_s='[8e9]',
                          fluid_bulk_modulus='[1e12]', hydraulic_perm='[1e-22]')
    if case in ('explicit', 'gvs'):
        cfg['control'].update(has_PT='false', fixed_dt='.001', inertial_scaling='1e5',
                              use_global_velocity_scaling=str(case == 'gvs'))
    if case == 'uncoupled':
        cfg['control']['has_poroelastic_pressure_feedback'] = 'false'
    if case.startswith('domain'):
        cfg['sim']['max_steps'] = '1'
        cfg['mesh'].update(xlength='1', ylength='1', zlength='1', resolution='1',
                           smallest_size='.25', largest_size='1', remeshing_option='1',
                           min_quality='.01', max_boundary_distortion='1e-9')
        cfg['control'].update(gravity='0', fixed_dt='.001', has_thermal_diffusion='false')
        cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                         pore_pressure_option='2', pore_pressure_value='100000')
        reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
        velocity = '.1' if case == 'domain-add' else '-.1'
        cfg['bc'].update(vbc_val_z0=velocity, vbc_val_z1=velocity)
    if case == 'domain-prescribed':
        cfg['control'].update(has_PT='false', inertial_scaling='1e5',
                              has_poroelastic_pressure_feedback='false')
        cfg['mat']['hydraulic_perm'] = '[0]'
        jump = .00075/YEAR2SEC
        cfg['bc'].update(hbc_z0='2', hbc_val_z0='40000', num_hbc_period_z0='3',
                         hbc_period_z0_time_in_yr=json.dumps([0, jump, jump]),
                         hbc_period_z0_ratio='[0.4, 0.4, 1]')
    return cfg


def inventories(model, frame, cfg, *, cell_volumes=None):
    dim = int(model.ndims)
    x, cells = (model.read_field(frame, key) for key in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, cells) if cell_volumes is None else cell_volumes
    nmat = cfg.getint('mat', 'num_materials', fallback=1)
    fractions = None
    if nmat > 1:
        elem, kind = (model.read_field(frame, key).astype(int)
                      for key in ('markerset.elem', 'markerset.mattype'))
        counts = np.bincount(elem*nmat + kind, minlength=len(cells)*nmat).reshape(-1, nmat)
        fractions = counts/counts.sum(axis=1, keepdims=True)

    def average(values):
        return values[0] if len(values) == 1 else fractions @ values

    def compressibility(key):
        return average(1/np.asarray(json.loads(cfg['mat'][key]), dtype=float))

    phi = model.read_field(frame, 'porosity')
    phi0 = average(initial_porosity(cfg))
    alpha = average(json.loads(cfg['mat']['biot_coeff']))
    storage = phi0*compressibility('fluid_bulk_modulus')+(alpha-phi0)*compressibility('bulk_modulus_s')
    feedback = cfg.getboolean('control', 'has_poroelastic_pressure_feedback', fallback=True)
    if not feedback:
        storage += alpha**2/mean_stress_modulus(dim, 1/compressibility('bulk_modulus'),
                                               1/compressibility('shear_modulus'))
    pressure = model.read_field(frame, 'pore pressure')[cells].mean(axis=1)
    strain = model.read_field(frame, 'strain')[:, :dim].sum(axis=1)
    mobile = float(volume@(storage*pressure+(alpha*strain if feedback else 0)))
    return dict(volume=float(volume.sum()), pore_volume=float(volume@phi), mobile=mobile,
                max_pressure=float(np.max(np.abs(pressure))), nodes=len(x), cells=len(cells))


def continuation(exe, folder, cfg, rows):
    checkpoint = next(r['frame'] for r in rows if r['steps'] == 1)
    cfg['sim'].update(modelname='continued', is_restarting='true',
        restarting_from_modelname=str(folder/'flow'), restarting_from_frame=str(checkpoint))
    run_des(exe, folder, 'restart', cfg)
    count = 0
    for row in scan_frames(str(folder/'continued')):
        frame = row['frame']
        assert any(r['frame'] == frame and r['steps'] == row['steps'] and r['time'] == row['time'] for r in rows)
        for suffix in ('save', 'chkpt'):
            if frame == checkpoint and suffix == 'chkpt':
                continue
            a, b = (folder/f'{name}.{suffix}.{frame:06d}' for name in ('flow', 'continued'))
            assert (checkpoint_file(a) is None) == (checkpoint_file(b) is None)
            if checkpoint_file(a) is None:
                continue
            old, new = fields(a), fields(b)
            assert old.keys() == new.keys()
            different = physical_differences(old, new)
            assert not different, (frame, suffix, different)
            count += sum(not runtime_key(key) for key in old)
    return count


def depth_boundary_restart(exe, folder):
    cfg = configuration('gvs')
    cfg['mesh'].update(zlength='1', resolution='.25', smallest_size='.125', largest_size='.25')
    cfg['control'].update(inertial_scaling='10', gravity='0', has_thermal_diffusion='false')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     pore_pressure_option='2', pore_pressure_value='0')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0')
    cfg['bc'].update(vbc_val_x0='.04', vbc_val_z0='.1',
                     vbc_val_division_x0_min='.25', vbc_val_division_x0_max='.75',
                     vbc_val_x0_ratio0='.5', vbc_val_x0_ratio1='.75',
                     vbc_val_x0_ratio2='1.25', vbc_val_x0_ratio3='1.5')
    cfg['mat'].update(biot_coeff='[.6]', hydraulic_perm='[0]')
    run_des(exe, folder, 'input', cfg)
    model = Dynearthsol(str(folder/'flow'))
    assert model.ndims == 2
    rows = scan_frames(model.modelname)
    remeshes = (folder/'input.log').read_text().count('Remeshing finished.')
    assert remeshes > 0
    return dict(case='gvs-depth-boundary', remeshes=remeshes,
                exact_restart_payloads=continuation(exe, folder, cfg, rows))


def diffusion_timestep(exe, folder):
    cfg = configuration('domain-remove')
    cfg['sim']['max_steps'] = '2'
    cfg['control'].update(has_PT='false', fixed_dt='0', dt_fraction='.5',
                          inertial_scaling='1', has_poroelastic_pressure_feedback='false')
    cfg['mat']['hydraulic_perm'] = '[1e-7]'
    folder.mkdir()
    run_des(exe, folder, 'input', cfg)
    model = Dynearthsol(str(folder/'flow'))
    rows = scan_frames(model.modelname)
    first_step = [row for row in rows if row['steps'] == 1]
    assert len(first_step) > 1
    frame, time = first_step[-1]['frame'], first_step[-1]['time']
    x, cells = (model.read_field(frame, key) for key in ('coordinate', 'connectivity'))
    assert not np.array_equal(model.read_field(first_step[0]['frame'], 'coordinate'), x)
    h = simplex_heights(x, cells, simplex_volumes(x, cells)).min()
    mat = material_properties(cfg)
    phi, alpha = mat['porosity'], mat['biot']
    bulk = mean_stress_modulus(model.ndims, mat['bulk'], mat['shear'])
    storage = phi/mat['fluid_bulk'] + (alpha-phi)/mat['grain_bulk'] + alpha**2/bulk
    diffusivity = mat['permeability']/mat['viscosity']/storage
    expected = .5*.5*h*h/diffusivity
    accepted = next(row['time'] for row in rows if row['steps'] == 2) - time
    np.testing.assert_allclose(accepted, expected, rtol=2e-12, atol=0)
    return dict(observed=float(accepted), expected=float(expected))


def viscous_remap(exe, folder, dim, method):
    cfg = configuration('explicit')
    dt, rate = .001, 1e-4
    cfg['sim']['max_steps'] = '2'
    cfg['mesh']['zlength'] = '1'
    cfg['control'].update(gravity='0', has_thermal_diffusion='false', fixed_dt=repr(dt),
                          has_PT=str(method == 'pt').lower(), PT_relative_tolerance='1e-9')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     pore_pressure_option='2', pore_pressure_value='0')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', stress_bc='0', hbc='0')
    cfg['mat'].update(rheology_type='viscous', is_plane_strain=str(dim == 2).lower(),
                      min_viscosity='1e5', max_viscosity='1e5', biot_coeff='[0.6]', hydraulic_perm='[0]')
    cfg['fluid_source'] = dict(num_points='1', point_x='[0.33]', point_z='[-0.42]',
                               point_unit='m', point_rate_model='constant_rate', point_rate=f'[{rate}]',
                               point_start_time_in_yr='[0]', point_end_time_in_yr=json.dumps([dt/YEAR2SEC]))
    if dim == 3:
        cfg['fluid_source']['point_y'] = '[0.47]'
    run_des(exe, folder, 'input', cfg)
    model = Dynearthsol(str(folder/'flow'))
    assert model.ndims == dim
    rows = scan_frames(model.modelname)
    _, before, after = [r for r in rows if r['steps'] == 1]
    assert before['time'] == after['time'] == dt
    a, b = (inventories(model, r['frame'], cfg) for r in (before, after))
    assert (a['nodes'], a['cells']) != (b['nodes'], b['cells'])
    np.testing.assert_allclose(a['volume'], b['volume'], rtol=0, atol=1e-12)
    np.testing.assert_allclose(b['mobile'], a['mobile'], rtol=1e-10, atol=0,
                               err_msg='Biot content across viscous remesh')

    # The second pressure step uses the geometry before that step's mesh motion.
    current = next(r for r in rows if r['steps'] == 2)['frame']
    x, cells = (model.read_field(after['frame'], key) for key in ('coordinate', 'connectivity'))
    np.testing.assert_array_equal(model.read_field(current, 'connectivity'), cells)
    vol = simplex_volumes(x, cells)
    content = inventories(model, current, cfg, cell_volumes=vol)['mobile']
    buffer = 0.
    if method == 'pt':
        mat = material_properties(cfg)
        lag = mat['biot']**2/mean_stress_modulus(dim, mat['bulk'], mat['shear'])
        dp = checkpoint_array(folder/f'flow.chkpt.{current:06d}', 'pending pore pressure increment')
        buffer = -lag*float(vol @ dp[cells].mean(axis=1))
        assert buffer > 0
    supplied = dt*rate
    np.testing.assert_allclose(content + buffer, supplied, rtol=1e-10, atol=0)
    exact = continuation(exe, folder, cfg, rows)
    return dict(case=f'{method}-viscous', dimension=dim,
                maximum_relative_remap_defect=abs(b['mobile']/a['mobile']-1),
                relative_supplied_volume_defect=abs((content+buffer)/supplied-1),
                exact_restart_payloads=exact)


def stationary_remesh_configuration(dim):
    cfg = configuration('explicit')
    cfg['mesh'].update(zlength='1', resolution='1', smallest_size='.25', largest_size='1',
                       min_quality='.99')
    cfg['sim'].update(max_steps='1', max_time_in_yr='1')
    cfg['control'].update(gravity='0', has_thermal_diffusion='false', damping_option='2',
                          damping_factor='1', is_using_mixed_stress='false')
    cfg['ic'].update(has_body_force_adjustment='false', weakzone_option='0')
    cfg['mat'].update(biot_coeff='[0.6]', hydraulic_perm='[0]', is_plane_strain=str(dim == 2).lower())
    reset_boundaries(cfg['bc'], hbc='0', stress_bc='0', vbc='3', vbc_val='0')
    return cfg


def effective_stress_remap(exe, folder, dim, method):
    # A stationary elastic mesh has affine pressure and uniform Biot stress.
    effective, p0, gradient = -2e4, 1e5, 2e5
    pt = method == 'pt'
    cfg = stationary_remesh_configuration(dim)
    alpha = material_properties(cfg)['biot']
    dt = cfg.getfloat('control', 'fixed_dt')
    cfg['control']['has_PT'] = str(pt).lower()
    cfg['ic']['pore_pressure_option'] = '1'
    cfg['bc'].update(hbc_x0='2', hbc_x1='2', hbc_val_x0=repr(p0), hbc_val_x1=repr(p0 + gradient))
    if pt:
        # Change pressure after mechanics so p and p + dp are distinguishable.
        jump = .5 * dt / YEAR2SEC
        for side in ('x0', 'x1'):
            cfg['bc'].update({f'num_hbc_period_{side}': '3', f'hbc_period_{side}_ratio': '[1, 1, 2]',
                              f'hbc_period_{side}_time_in_yr': json.dumps([0, jump, jump])})
    seed = run_model(exe, folder, cfg, 'seed')
    assert seed.ndims == dim
    x, cells = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    total = effective - alpha * (p0 + gradient * x[cells, 0].mean(axis=1))

    def set_normal_stress(stress):
        stress[:, :dim] = total[:, None]
        return stress

    edit_checkpoint(folder/'seed.save.000000', replace={'stress': set_normal_stress})
    if dim == 2:
        edit_checkpoint(folder/'seed.chkpt.000000', replace={'stressyy': total})
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    model = run_model(exe, folder, cfg, 'flow')
    _, before, after = [r for r in scan_frames(model.modelname) if r['steps'] == 1]
    assert before['time'] == after['time'] == dt
    counts, errors = [], []
    for row in (before, after):
        frame = row['frame']
        x, cells, pressure, stress = (model.read_field(frame, key)
                                      for key in ('coordinate', 'connectivity', 'pore pressure', 'stress'))
        p_mechanical = p0 + gradient * x[:, 0]
        np.testing.assert_allclose(pressure, (2 if pt else 1) * p_mechanical, rtol=0, atol=1e-6)
        recovered = stress[:, :dim] + alpha * p_mechanical[cells].mean(axis=1)[:, None]
        np.testing.assert_allclose(recovered, effective, rtol=0, atol=1e-6)
        counts.append(len(cells))
        errors.append(float(np.max(np.abs(recovered - effective))))
    assert counts[0] != counts[1]
    return dict(case=f'{method}-effective-stress', dimension=dim, cells_before_after=counts,
                maximum_effective_stress_error_pa=max(errors))


def hydrostatic_remap(exe, folder, dim):
    cfg = stationary_remesh_configuration(dim)
    gravity, head, fluid_density = 10., .5, 1200.
    cfg['control']['gravity'] = repr(gravity)
    cfg['ic'].update(pore_pressure_option='0', hydrostatic_head=repr(head))
    cfg['mat']['fluid_rho0'] = f'[{fluid_density}]'
    model = run_model(exe, folder, cfg, 'flow')
    assert model.ndims == dim
    _, before, after = [r for r in scan_frames(model.modelname) if r['steps'] == 1]
    assert before['time'] == after['time'] == cfg.getfloat('control', 'fixed_dt')
    counts, integrals, pressure_errors = [], [], []
    for row in (before, after):
        x, cells, pressure, strain = (model.read_field(row['frame'], key)
                                      for key in ('coordinate', 'connectivity', 'pore pressure', 'strain'))
        counts.append(len(cells))
        integrals.append(float(simplex_volumes(x, cells) @ strain[:, :dim].sum(axis=1)))
        expected = (fluid_density * gravity) * (head - x[:, -1])
        np.testing.assert_allclose(pressure, expected, rtol=1e-9, atol=1e-6)
        pressure_errors.append(float(np.max(np.abs(pressure - expected))))
    assert counts[0] != counts[1]
    np.testing.assert_allclose(integrals[1], integrals[0], rtol=0, atol=1e-14)
    return dict(case='hydrostatic', dimension=dim, cells_before_after=counts,
                volumetric_strain_integrals=integrals, maximum_pressure_error_pa=max(pressure_errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3))
    args = parser.parse_args()
    exe, output = args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    records = []
    for case in ('drained', 'sealed', 'explicit', 'gvs',
                 'uncoupled', 'domain-add', 'domain-remove', 'domain-prescribed', 'porosity', 'stiff-fluid'):
        folder = output/case
        folder.mkdir()
        cfg = configuration(case)
        run_des(exe, folder, 'input', cfg)
        model = Dynearthsol(str(folder/'flow'))
        dim = int(model.ndims)
        if args.ndims is not None:
            assert dim == args.ndims
        rows = scan_frames(model.modelname)
        pairs = [(a, b) for a, b in zip(rows, rows[1:]) if a['steps'] == b['steps'] and a['time'] == b['time']]
        remeshes = [(a, b) for a, b in pairs
                    if not np.array_equal(*(model.read_field(r['frame'], 'coordinate') for r in (a, b)))]
        log = (folder/'input.log').read_text()
        mobile_changes = [added-removed+reaction for removed, added, reaction in
                          (map(float, m) for m in re.findall(
                              r'Biot content remap: removed/added/Dirichlet \[m\^\d\] = (\S+) (\S+) (\S+);', log))]
        assert remeshes and len(remeshes) == len(mobile_changes), (case, len(remeshes), len(mobile_changes))
        if case in ('porosity', 'stiff-fluid'):
            assert np.ptp(model.read_field(rows[0]['frame'], 'porosity')) > 0.2
        defects, pore_defects = [], []
        for i, (a, b) in enumerate(remeshes):
            before, after = (inventories(model, r['frame'], cfg) for r in (a, b))
            scale = max(abs(before['mobile']), 1e-20)
            if case == 'domain-prescribed':
                for row in (a, b):
                    frame = row['frame']
                    z = model.read_field(frame, 'coordinate')[:, -1]
                    pressure = model.read_field(frame, 'pore pressure')
                    np.testing.assert_array_equal(pressure[z == z.min()], 40000)
            elif case.startswith('domain'):
                swept = before['mobile']*(after['volume']/before['volume']-1)
                assert abs(mobile_changes[i]-swept) < 1e-10*scale, (case, a['frame'], mobile_changes[i], swept)
            else:
                assert abs(after['volume']/before['volume']-1) < 1e-6, (case, a['frame'], before['volume'], after['volume'])
            if case in ('porosity', 'stiff-fluid'):
                pore_defects.append(abs(after['pore_volume']/before['pore_volume']-1))
                assert pore_defects[-1] < 1e-6, (a['frame'], b['frame'], pore_defects[-1])
            defect = after['mobile']-before['mobile']-mobile_changes[i]
            defects.append(abs(defect)/scale)
            assert defects[-1] < 1e-10, (case, a['frame'], b['frame'], defect)
        if case.startswith('domain'):
            before, after = (inventories(model, r['frame'], cfg) for r in remeshes[-1])
            np.testing.assert_allclose(after['volume']-before['volume'],
                                      1e-4 if case == 'domain-add' else -1e-4, rtol=1e-7)
            exact = 0
        else:
            exact = continuation(exe, folder, cfg, rows)
        records.append(dict(case=case, maximum_relative_remap_defect=max(defects),
                            exact_restart_payloads=exact, remeshes=len(remeshes)))
        if pore_defects:
            records[-1]['maximum_relative_pore_volume_defect'] = max(pore_defects)
        print('PASS fluid remap', case, flush=True)
    if dim == 2:
        records.append(depth_boundary_restart(exe, output/'depth-boundary-restart'))
        print('PASS depth-dependent boundary remesh restart', flush=True)
    records.append(hydrostatic_remap(exe, output/'hydrostatic', dim))
    print('PASS hydrostatic remap', flush=True)
    for method in ('explicit', 'pt'):
        case = f'{method}-viscous'
        records.append(viscous_remap(exe, output/case, dim, method))
        print('PASS fluid remap', case, flush=True)
        case = f'{method}-effective-stress'
        records.append(effective_stress_remap(exe, output/case, dim, method))
        print('PASS fluid remap', case, flush=True)
    dt = diffusion_timestep(exe, output/'diffusion-timestep')
    print('PASS post-remesh diffusion timestep', flush=True)
    write_json(output/'summary.json', dict(passed=True, cases=records, dt_after_remesh_s=dt,
        scope='Fixed-property linear Biot inventories and stress'))


if __name__ == '__main__':
    main()
