#!/usr/bin/env python3
"""Check fluid content, Biot stress, and exact continuation across remeshes.

Fixed saturated properties include optional matrix storage. Across each remesh the mobile
content changes only by what the domain change removes and adds, as DES
reports it; a remesh that is not meant to change the domain changes its
volume by at most 1e-6, and the moving-domain controls, a rigid translation,
add or remove the uniform excess content of the swept volume. This does not
check total retained mass. Sealed viscous cases also check the pending
fixed-stress contribution at the next physical step.

With --unsaturated, check an independent sealed and drained unsaturated inventory,
and a Gardner column compacted until its Bishop-weighted dilatation would make
the content fall with pressure. The remesh correction leaves the strain
unchanged, so the inventory after it keeps the Bishop weight of the pressure
before it. --storage-option 1 runs these three cases with the fluid storage
of the pores weighted by saturation (mat.pore_saturation_storage_option),
which takes phi0/K_f*(1 - S)*p from the inventory.
"""
import argparse
import json
from itertools import combinations
from math import comb
from pathlib import Path
import re
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'tests/functional'), str(ROOT/'benchmarks/poromechanics')]
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames
from unsaturated_reference import SaturationLaw
from mass_reference import spherical_mixture


from des_case import (biot_materials, initial_porosity, material_properties, mean_stress_modulus, read_config,
                      reset_boundaries, pore_saturation_options, run_des, run_model, write_json)
from des_test_utils import (checkpoint_array, checkpoint_arrays, checkpoint_file, edit_checkpoint,
                            fields, lumped_volumes, physical_differences, record_name, runtime_key,
                            simplex_gradients, simplex_heights, simplex_volumes)

# Gardner soil of low porosity and high residual saturation. Compacted by
# more than phi*(1-Sr)/alpha_Biot = 1.25%, its Bishop-weighted dilatation
# alpha*Se*eps_v falls with pressure faster than its pore water rises.
COMPACTED_SOIL = SaturationLaw('gardner', 2e-4, sr=0.5)

# bcflag bits of the faces whose hydraulic type 1 or 2 holds or prescribes pressure.
PRESSURE_FACES = dict(x0=1, x1=2, y0=4, y1=8, z0=16, z1=32)


def configuration(case, saturation_law=None):
    cfg = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='flow', max_steps='3', has_marker_output='true',
                      has_output_during_remeshing='true')
    cfg['control']['PT_absolute_tolerance'] = '1e-8'
    if case in ('sealed', 'porosity', 'stiff-fluid'):
        cfg['bc']['hbc_z1'] = '0'
    if case in ('porosity', 'stiff-fluid'):
        cfg['mat'].update(num_materials='2')
        cfg['ic'].update(porosity_by_mattype='[0.15, 0.45]', mattype_option='1',
                         layer_mattypes='[0, 1]', mattype_layer_depths='[0.5]')
    if case == 'stiff-fluid':
        cfg['control'].update(has_PT='false', has_thermal_diffusion='false',
                              fixed_dt='.001', gravity='0', inertial_scaling='1e5')
        cfg['ic'].update(porosity_by_mattype='[0.125, 0.375]', weakzone_option='0',
                         pore_pressure_option='2', pore_pressure_value='0',
                         has_body_force_adjustment='false')
        reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
        cfg['mat'].update(biot_coeff='[0.125, 0.375]', bulk_modulus='[7e9, 5e9]',
                          shear_modulus='[3e9, 2e9]', bulk_modulus_s='[8e9]',
                          fluid_bulk_modulus='[1e12]', hydraulic_perm='[1e-22]')
    if case == 'evolving':
        cfg['control']['porosity_evolution_option'] = '1'
    if case in ('explicit', 'gvs', 'evolving'):
        cfg['control'].update(has_PT='false', fixed_dt='.001', inertial_scaling='1e5',
                              use_global_velocity_scaling=str(case == 'gvs'))
    if case == 'matrix':
        cfg['mat'].update(dual_porosity_storage='[1e-9]', dual_porosity_exchange='[1e-12]')
    if case in ('uncoupled', 'uncoupled-thermal'):
        cfg['control']['has_poroelastic_pressure_feedback'] = 'false'
    if saturation_law is not None:
        cfg['mat'].update(pore_saturation_options(saturation_law))
        cfg['ic']['hydrostatic_head'] = '-4'
        if case == 'sealed':
            cfg['control']['has_poroelastic_pressure_feedback'] = 'false'
    if case == 'compacted':
        # A 2 m column above the water table, 10-30 kPa of suction, compacted
        # about 2% by the top load in the first step.
        cfg['mesh']['zlength'] = '2'
        cfg['mat']['biot_coeff'] = '[0.8]'
        cfg['ic'].update(porosity_by_mattype='[0.02]', hydrostatic_head='-3')
        cfg['bc']['stress_val_z1'] = '-5e5'
    if case in ('thermal', 'uncoupled-thermal'):
        cfg['control']['has_thermal_pressurization'] = 'true'
        cfg['mat'].update(alpha='[3e-5]', fluid_alpha='[2e-4]')
        cfg['ic'].update(temperature_option='4', temperature_background='273',
                         temperature_anomaly_amplitude='10', temperature_anomaly_xcenter='.5',
                         temperature_anomaly_ycenter='.5', temperature_anomaly_zcenter='-5',
                         temperature_anomaly_xwidth='1', temperature_anomaly_ywidth='1',
                         temperature_anomaly_zwidth='3')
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


def free_pressure_nodes(model, frame, cfg):
    fixed = sum(bit for face, bit in PRESSURE_FACES.items()
                if cfg.getint('bc', f'hbc_{face}', fallback=0) in (1, 2))
    return (model.read_field(frame, 'bcflag').astype(int) & fixed) == 0


def inventories(model, frame, cfg, *, cell_volumes=None, saturation_law=None, frozen_dilatation=None):
    """Integrate water content with the remap's frozen Bishop-weighted dilatation, if supplied."""
    dim = int(model.ndims)
    x, cells = (model.read_field(frame, key) for key in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, cells) if cell_volumes is None else cell_volumes
    nmat = cfg.getint('mat', 'num_materials', fallback=1)
    fractions = None
    if nmat > 1:
        try:
            fractions = model.read_field(frame, 'material volume fractions').reshape(len(cells), nmat)
        except KeyError:
            elem, kind = (model.read_field(frame, key).astype(int)
                          for key in ('markerset.elem', 'markerset.mattype'))
            counts = np.bincount(elem*nmat + kind, minlength=len(cells)*nmat).reshape(-1, nmat)
            fractions = counts/counts.sum(axis=1, keepdims=True)

    def average(values):
        return values[0] if len(values) == 1 else fractions @ values

    phi = model.read_field(frame, 'porosity')
    phi0_m = np.asarray(initial_porosity(cfg))
    alpha_m, _ = biot_materials(cfg)
    bulk, shear, alpha = spherical_mixture(fractions if nmat > 1 else [[1.]],
        json.loads(cfg['mat']['bulk_modulus']), json.loads(cfg['mat']['shear_modulus']), alpha_m)
    grain_storage = (alpha-average(phi0_m))*(1-alpha)/bulk
    fluid_storage = average(phi0_m/json.loads(cfg['mat']['fluid_bulk_modulus']))
    storage = fluid_storage+grain_storage
    feedback = cfg.getboolean('control', 'has_poroelastic_pressure_feedback', fallback=True)
    if not feedback:
        storage += alpha**2/mean_stress_modulus(dim, bulk, shear)
    nodal_pressure = model.read_field(frame, 'pore pressure')[cells]
    pressure = nodal_pressure.mean(axis=1)
    content = storage*pressure
    chi = 1
    if saturation_law is not None:
        saturation = saturation_law.sat(nodal_pressure)
        assert np.any(saturation < 1)
        content += phi*(saturation.mean(axis=1)-1)
        if cfg.getint('mat', 'pore_saturation_storage_option', fallback=0) == 1:
            content -= fluid_storage*((1-saturation)*nodal_pressure).mean(axis=1)
        free = free_pressure_nodes(model, frame, cfg)[cells]
        chi = saturation_law.se(nodal_pressure).mean(axis=1)
    if feedback:
        strain = model.read_field(frame, 'strain')[:, :dim].sum(axis=1)
        if frozen_dilatation is None:
            content += alpha*chi*strain
    mobile = float(volume@content) + (frozen_dilatation if frozen_dilatation is not None else 0.)
    if cfg.getboolean('control', 'has_thermal_pressurization', fallback=False):
        expansion = average(json.loads(cfg['mat']['alpha']))
        fluid_expansion = average(json.loads(cfg['mat']['fluid_alpha']))
        beta = phi*fluid_expansion+(alpha-phi)*expansion
        if not feedback:
            beta -= alpha*bulk*expansion/mean_stress_modulus(dim, bulk, shear)
        temperature = model.read_field(frame, 'temperature')[cells].mean(axis=1)
        mobile -= float(volume@(beta*(temperature-cfg.getfloat('bc', 'surface_temperature'))))
    matrix = 0.
    if cfg.has_option('mat', 'dual_porosity_storage'):
        matrix = float(volume@(model.read_field(frame, 'matrix pressure') *
                                average(json.loads(cfg['mat']['dual_porosity_storage']))))
    result = dict(volume=float(volume.sum()), pore_volume=float(volume@phi), mobile=mobile, matrix=matrix,
                  max_pressure=float(np.max(np.abs(pressure))), nodes=len(x), cells=len(cells))
    if saturation_law is not None:
        result['wet'] = bool(np.any(saturation == 1))
        if feedback:
            # Slope of the free nodes' content under a uniform pressure shift
            # if the Bishop weight of the dilatation followed the shift.
            nodal = np.atleast_1d(storage)[:, None] + \
                (phi*(1-saturation_law.sr)+alpha*strain)[:, None]*saturation_law.dse(nodal_pressure)
            result['moving_weight_slope'] = float(np.sum(volume[:, None]/cells.shape[1]*nodal*free))
    return result


def balance_residual_roundoff(key, old, new):
    """Allow one budget ulp in the summed residual of parallel reductions."""
    if record_name(key) != 'fluid balance':
        return False
    a, b = (np.frombuffer(data[key]) for data in (old, new))
    # The four physical totals must still agree bit for bit. The residual
    # accumulates differences at each substep before the totals are rounded.
    if a.size != 5 or b.size != 5 or a[:4].tobytes() != b[:4].tobytes():
        return False
    scale = np.max(np.abs(a[:4]))
    return np.isfinite(scale) and abs(a[4]-b[4]) <= np.spacing(scale)


def continuation(exe, folder, cfg, rows, checkpoint=None):
    if checkpoint is None:
        checkpoint = next(r['frame'] for r in rows if r['steps'] == 1)
    cfg['sim'].update(modelname='continued', is_restarting='true',
        restarting_from_modelname=str(folder/'flow'), restarting_from_frame=str(checkpoint))
    run_des(exe, folder, 'restart', cfg)
    count = 0
    for row in scan_frames(str(folder/'continued')):
        frame = row['frame']
        assert any(r['frame'] == frame and r['steps'] == row['steps'] and r['time'] == row['time'] for r in rows)
        a, b = (folder/f'{name}.save.{frame:06d}' for name in ('flow', 'continued'))
        assert (checkpoint_file(a) is None) == (checkpoint_file(b) is None)
        if checkpoint_file(a) is None:
            continue
        old, new = fields(a), fields(b)
        assert old.keys() == new.keys()
        different = [key for key in physical_differences(old, new)
                     if not balance_residual_roundoff(key, old, new)]
        assert not different, (frame, different)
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
                               point_rate_model='constant_rate', point_rate=f'[{rate}]',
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
        dp = checkpoint_array(folder/f'flow.save.{current:06d}', 'pending pore pressure increment')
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


def boundary_remesh_configuration(dim, regular, option='1'):
    cfg = stationary_remesh_configuration(dim)
    cfg['mesh'].update(meshing_elem_shape='1' if regular else '0', remeshing_option=option,
                       min_quality='.01', max_boundary_distortion='.02')
    return cfg


def resume_seed(exe, folder, cfg):
    cfg['sim'].update(is_restarting='true', restarting_from_modelname='seed', restarting_from_frame='0')
    return run_model(exe, folder, cfg, 'flow')


def first_step_remesh(rows, dt):
    regular, before, after = [row for row in rows if row['steps'] == 1]
    assert before['time'] == after['time'] == dt
    return regular, before, after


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
        edit_checkpoint(folder/'seed.save.000000', replace={'stressyy': total})
    model = resume_seed(exe, folder, cfg)
    _, before, after = first_step_remesh(scan_frames(model.modelname), dt)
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


def viscous_bulk_stress_remap(exe, folder, dim, method, saturation_law=None):
    cfg = stationary_remesh_configuration(dim)
    dt = cfg.getfloat('control', 'fixed_dt')
    pt = method == 'pt'
    # The unsaturated run is at suction, where the equivalent pore pressure is Se*p.
    p0 = 4e4 if saturation_law is None else -4e4
    cfg['control'].update(has_PT=str(pt).lower(), is_using_mixed_stress='true')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(p0))
    cfg['mat'].update(rheology_type='viscous', is_plane_strain='false',
                      min_viscosity='1e5', max_viscosity='1e5')
    if pt:
        jump = .5 * dt / YEAR2SEC
        for side in ('x0', 'x1'):
            cfg['bc'].update({f'hbc_{side}': '2', f'hbc_val_{side}': repr(p0),
                              f'num_hbc_period_{side}': '3', f'hbc_period_{side}_ratio': '[1, 1, 2]',
                              f'hbc_period_{side}_time_in_yr': json.dumps([0, jump, jump])})
    if saturation_law is not None:
        cfg['mat'].update(pore_saturation_options(saturation_law))
    mat = material_properties(cfg)
    # Mechanical pressure: p0 in both methods, the PT pending increment included.
    bishop = p0 if saturation_law is None else float(saturation_law.se(p0))*p0
    seed = run_model(exe, folder, cfg, 'seed')
    assert seed.ndims == dim
    x, cells = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    dilatation = -1e-3 * x[cells, 0].mean(axis=1)
    total = mat['bulk'] * dilatation - mat['biot'] * bishop

    def with_normals(field, normal):
        field[:, :dim] = normal[:, None]
        return field

    edit_checkpoint(folder/'seed.save.000000', replace={
        'strain': lambda a: with_normals(a, dilatation/dim),
        'stress': lambda a: with_normals(a, total),
    })
    model = resume_seed(exe, folder, cfg)
    regular, before, after = first_step_remesh(scan_frames(model.modelname), dt)
    if pt:
        dp = checkpoint_array(folder/f"flow.save.{regular['frame']:06d}", 'pending pore pressure increment')
        np.testing.assert_allclose(dp, -p0, rtol=0, atol=1e-6)
    counts, errors = [], []
    for row in (before, after):
        frame = row['frame']
        strain, pressure, stress = (model.read_field(frame, key) for key in
                                    ('strain', 'pore pressure', 'stress'))
        np.testing.assert_allclose(pressure, (2 if pt else 1)*p0, rtol=1e-9, atol=1e-6)
        mean = stress[:, :dim].mean(axis=1)
        expected = mat['bulk'] * strain[:, :dim].sum(axis=1) - mat['biot'] * bishop
        counts.append(len(strain))
        errors.append(float(np.max(np.abs(mean - expected))))
    assert counts[0] != counts[1]
    np.testing.assert_allclose(errors, 0., rtol=0, atol=1e-5,
                               err_msg='Viscous mean total stress before and after remeshing (Pa)')
    suffix = '' if saturation_law is None else '-unsaturated'
    return dict(case=f'{method}-viscous-bulk-stress{suffix}', dimension=dim, cells_before_after=counts,
                mean_stress_errors_pa=errors)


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


def translated_remesh(exe, folder, cfg, dim, direction, advance, dilatation, pressure_at_z=None):
    axis = {'x': 0, 'z': dim-1}[direction]
    dt = cfg.getfloat('control', 'fixed_dt')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0')
    for side in (0, 1):
        cfg['bc'][f'vbc_val_{direction}{side}'] = repr(advance/dt)
    seed = run_model(exe, folder, cfg, 'seed')
    assert seed.ndims == dim
    x0, cells0 = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    initial_dilatation = dilatation(x0[cells0, axis].mean(axis=1))

    def set_dilatation(strain):
        strain[:, :dim] = initial_dilatation[:, None]/dim
        return strain

    def set_velocity(velocity):
        velocity[...] = 0.
        velocity[:, axis] = advance/dt
        return velocity

    edit_checkpoint(folder/'seed.save.000000', replace={
        'strain': set_dilatation, 'velocity': set_velocity, 'stress': 0.,
    })
    np.testing.assert_array_equal(seed.read_field(0, 'stress'), 0.)
    model = resume_seed(exe, folder, cfg)
    _, before, after = first_step_remesh(scan_frames(model.modelname), dt)
    shift = np.zeros(dim)
    shift[axis] = advance
    frame = before['frame']
    np.testing.assert_array_equal(model.read_field(frame, 'connectivity'), cells0)
    np.testing.assert_allclose(model.read_field(frame, 'coordinate'), x0+shift, rtol=0, atol=1e-12)
    eps0 = model.read_field(frame, 'strain')[:, :dim].sum(axis=1)
    np.testing.assert_allclose(eps0, initial_dilatation, rtol=0, atol=1e-14)
    expected_pressure = (cfg.getfloat('ic', 'pore_pressure_value') if pressure_at_z is None
                         else pressure_at_z(x0[:, -1] + shift[-1]))
    np.testing.assert_allclose(model.read_field(frame, 'pore pressure'), expected_pressure, rtol=0, atol=1e-6)
    fields_after = tuple(model.read_field(after['frame'], key) for key in
                         ('coordinate', 'connectivity', 'strain', 'pore pressure'))
    return float(simplex_volumes(x0, cells0) @ eps0), fields_after


def side_inflow_remap(exe, folder, dim, regular=True):
    cfg = boundary_remesh_configuration(dim, regular, option='13')
    advance, dilatation, p0 = (.5 if regular else .125), -1e-3, 4e4
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(p0))
    initial, (x, cells, eps, pressure) = translated_remesh(
        exe, folder, cfg, dim, 'x', advance, lambda c: np.full_like(c, dilatation))
    np.testing.assert_allclose([x[:, 0].min(), x[:, 0].max()], [0., 1.], rtol=0, atol=1e-12)
    element_strain = eps[:, :dim].sum(axis=1)
    volumes = simplex_volumes(x, cells)
    np.testing.assert_allclose(volumes.sum(), 1., rtol=0, atol=1e-12)
    integral_error = abs(float(volumes @ element_strain) - (1-advance)*initial)
    pressure_error = float(np.max(np.abs(pressure - p0)))
    assert integral_error <= 1e-14 and pressure_error <= 1e-5, (dim, regular, integral_error, pressure_error)
    result = dict(case='side-inflow' if regular else 'side-inflow-mmg', dimension=dim,
                  dilatation_integral_error=integral_error, maximum_pressure_error_pa=pressure_error)
    if regular:
        np.testing.assert_array_equal(np.unique(x[:, 0]), [0., 1.])
        # The Beta tail of the right-wall barycentric weights is the overlap fraction.
        right = np.count_nonzero(x[cells, 0] == 1., axis=1)
        covered = np.array([sum(comb(dim, k)*advance**k*(1-advance)**(dim-k)
                                for k in range(n)) for n in right])
        assert np.all((covered > 0) & (covered < 1))
        strain_error = float(np.max(np.abs(element_strain - covered*dilatation)))
        assert strain_error <= 1e-14, (dim, strain_error)
        result['maximum_dilatation_error'] = strain_error
    return result


def bottom_inflow_remap(exe, folder, dim, regular=True):
    cfg = boundary_remesh_configuration(dim, regular)
    advance, p0 = .125, 4e4
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(p0))
    initial, (x, cells, eps, pressure) = translated_remesh(
        exe, folder, cfg, dim, 'z', advance, lambda z: -1e-3*(1+z))
    np.testing.assert_allclose([x[:, -1].min(), x[:, -1].max()], [-1., advance], rtol=0, atol=1e-12)
    volumes = simplex_volumes(x, cells)
    np.testing.assert_allclose(volumes.sum(), 1+advance, rtol=0, atol=1e-12)
    # The restored domain contains the entire translated mesh plus an unstrained layer.
    integral_error = abs(float(volumes @ eps[:, :dim].sum(axis=1)) - initial)
    pressure_error = float(np.max(np.abs(pressure - p0)))
    assert integral_error <= 1e-14 and pressure_error <= 1e-5, (dim, regular, integral_error, pressure_error)
    return dict(case='bottom-inflow' if regular else 'bottom-inflow-mmg', dimension=dim,
                dilatation_integral_error=integral_error, maximum_pressure_error_pa=pressure_error)


def hydrostatic_bottom_remap(exe, folder, dim, regular):
    cfg = boundary_remesh_configuration(dim, regular)
    advance, gravity, head, density = .125, 10., .5, 1200.
    cfg['control'].update(gravity=repr(gravity), fixed_dt='1e-6')
    cfg['ic'].update(pore_pressure_option='0', hydrostatic_head=repr(head))
    cfg['mat'].update(fluid_rho0=f'[{density}]', hydraulic_perm='[1e-12]')
    weight = density * gravity

    def pressure_at_z(z):
        return weight * (head + advance - z)

    _, (x, cells, _, pressure) = translated_remesh(
        exe, folder, cfg, dim, 'z', advance, np.zeros_like, pressure_at_z)
    np.testing.assert_allclose([x[:, -1].min(), x[:, -1].max()], [-1., advance], rtol=0, atol=1e-12)
    np.testing.assert_allclose(simplex_volumes(x, cells).sum(), 1+advance, rtol=0, atol=1e-12)
    pressure_error = float(np.max(np.abs(pressure - pressure_at_z(x[:, -1]))))
    mat = material_properties(cfg)
    storage = mat['porosity']/mat['fluid_bulk'] + (mat['biot']-mat['porosity'])/mat['grain_bulk']
    expected_added = advance * storage * pressure_at_z(-1 + advance/2)
    log = (folder/'flow.log').read_text()
    added, = re.findall(r'Biot content remap: removed/added/Dirichlet \[m\^\d\] = \S+ (\S+) \S+;', log)
    added_error = abs(float(added) - expected_added)
    assert pressure_error <= 1e-5 and added_error <= 1e-14, (dim, regular, pressure_error, added_error)
    return dict(case='hydrostatic-bottom' if regular else 'hydrostatic-bottom-mmg', dimension=dim,
                maximum_pressure_error_pa=pressure_error, added_content_error=added_error)


def unsaturated_bottom_remap(exe, folder, dim, storage_option=0, *, finite_density=False, hbc=0):
    cfg = boundary_remesh_configuration(dim, regular=False)
    law = SaturationLaw('gardner', 1e-3, sr=.1)
    advance, pressure, gravity, density = .125, -500., 10., 1000.
    assert pressure + density*gravity*advance > 0
    cfg['sim']['max_steps'] = '2'
    cfg['control'].update(gravity=repr(gravity), fixed_dt='1e-6')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(pressure))
    cfg['mat'].update(pore_saturation_options(law))
    cfg['mat'].update(fluid_rho0=f'[{density}]', pore_saturation_storage_option=str(storage_option))
    cfg['bc'].update(hbc_z0=str(hbc), hbc_val_z0='0')
    if finite_density:
        cfg['control']['fluid_mass_option'] = '1'
        cfg['control']['porosity_evolution_option'] = '1'
        reset_boundaries(cfg['bc'], tbc='0')

    translated_remesh(exe, folder, cfg, dim, 'z', advance, np.zeros_like)
    model = Dynearthsol(str(folder/'flow'))
    rows = scan_frames(model.modelname)
    _, before, after = first_step_remesh(rows, cfg.getfloat('control', 'fixed_dt'))
    volumes, contents = [], []
    for row in (before, after):
        frame = row['frame']
        x, cells, p, saturation = (model.read_field(frame, field) for field in
                                   ('coordinate', 'connectivity', 'pore pressure', 'pore saturation'))
        np.testing.assert_allclose(p, pressure, rtol=0, atol=1e-6)
        np.testing.assert_allclose(saturation, law.sat(pressure), rtol=0, atol=1e-10)
        volumes.append(float(simplex_volumes(x, cells).sum()))
        if finite_density:
            contents.append(float(model.read_field(frame, 'fluid mass').sum()))
        else:
            contents.append(inventories(model, frame, cfg, saturation_law=law)['mobile'])
    np.testing.assert_allclose(volumes, [1., 1.+advance], rtol=0, atol=1e-12)

    log = (folder/'flow.log').read_text()
    ledger = r'Fluid mass remap: removed/added/boundary \[kg\]' if finite_density else \
        rf'Unsaturated content remap: removed/added/Dirichlet \[m\^{dim}\]'
    entries = re.findall(ledger + r' = (\S+) (\S+) (\S+);', log)
    removed, added, boundary = map(float, entries[0])
    expected = advance*contents[0]/volumes[0]
    if hbc == 1:
        np.testing.assert_allclose(boundary,0.,rtol=0,atol=64*np.finfo(float).eps*abs(expected))
    else:
        assert boundary == 0
    np.testing.assert_allclose(added, expected, rtol=3e-11, atol=1e-13)
    np.testing.assert_allclose(contents[1]-contents[0]+removed-boundary, added, rtol=3e-11, atol=1e-13)
    exact = continuation(exe, folder, cfg, rows)
    assert exact > 0
    return dict(case='unsaturated-bottom', dimension=dim, hbc=hbc, added=added, expected_added=expected,
                boundary_exchange=boundary,
                maximum_pressure_pa=float(p.max()), maximum_saturation=float(saturation.max()),
                exact_restart_payloads=exact)


def mixed_basal_remap(exe, folder, dim, storage_option=0, *, finite_density=False):
    cfg = boundary_remesh_configuration(dim, regular=True)
    pressure, advance, step = -500., .125, 1e-6
    cfg['mesh']['resolution'] = '.1'
    cfg['sim']['max_steps'] = '0'
    cfg['control'].update(gravity='10', fixed_dt=repr(step))
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(pressure))
    cfg['markers'] = {'markers_per_element': '16'}
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', tbc='0')
    cfg['bc'].update(vbc_val_z0=repr(advance/step), vbc_val_z1=repr(advance/step))
    laws = [SaturationLaw('gardner', .001*(1+.35*m), sr=.1) for m in range(5)]
    laws[1] = SaturationLaw('brooks_corey', .001, n=2, sr=.1)
    cfg['mat'].update(pore_saturation_options(*laws))
    cfg['mat'].update(num_materials='5', pore_saturation_storage_option=str(storage_option))
    if finite_density:
        cfg['control']['fluid_mass_option'] = '1'
        cfg['control']['porosity_evolution_option'] = '1'

    seed = run_model(exe, folder, cfg, 'seed')
    assert seed.ndims == dim
    x, cells, markers = (seed.read_field(0, field) for field in ('coordinate', 'connectivity', 'markerset.elem'))
    # A pure saturated Brooks–Corey band meets pure unsaturated Gardner bands at the old floor.
    material = np.array([0, 2, 3, 1, 4])[np.searchsorted([.09, .19, .28, .72], x[cells, 0].mean(axis=1))]
    initial = folder/'seed.save.000000'
    with h5py.File(checkpoint_file(initial), 'r+') as checkpoint:
        field = checkpoint['markerset.mattype']
        if field.is_virtual:
            source, = field.virtual_sources()
            field = checkpoint[source.dset_name]
        field[:] = np.asarray(material[markers], dtype=field.dtype)

    def translate(velocity):
        velocity[...] = 0
        velocity[:, -1] = advance/step
        return velocity

    edit_checkpoint(initial, replace={'velocity': translate, 'strain': 0., 'stress': 0.})
    cfg['sim']['max_steps'] = '1'
    model = resume_seed(exe, folder, cfg)
    _, before, after = first_step_remesh(scan_frames(model.modelname), step)
    a, b = before['frame'], after['frame']
    old_floor = model.read_field(a, 'coordinate')[:, -1].min()
    x, cells, p, markers, types = (model.read_field(b, field) for field in
                                   ('coordinate', 'connectivity', 'pore pressure', 'markerset.elem', 'markerset.mattype'))
    np.testing.assert_allclose([old_floor, x[:, -1].min()], [-1+advance, -1], atol=1e-12, rtol=0)
    np.testing.assert_allclose(model.read_field(a, 'pore pressure'), pressure, rtol=0, atol=1e-6)
    counts = np.bincount(markers*len(laws)+types, minlength=len(cells)*len(laws)).reshape(-1, len(laws))
    below = x[cells, -1] < old_floor - 1e-10
    wet_cells = counts[:, 1] == counts.sum(axis=1)
    dry_cells = counts[:, 1] < counts.sum(axis=1)
    assert np.any(below & wet_cells[:, None]) and np.any(below & dry_cells[:, None])
    dry_pressure = p[cells[below & dry_cells[:, None]]]
    assert dry_pressure.max() < 0
    assert p[cells[below & wet_cells[:, None]]].max() > 0
    return dict(case='mixed-basal', maximum_dry_pressure=float(dry_pressure.max()))


def prescribed_bottom_pt_remap(exe, folder, dim, regular, rheology):
    # Clip an affine flow pressure while the lagged mechanical pressure is uniform.
    dt, shift = .001, -.125
    p0, bottom_pressure, top_pressure = 4e4, 6e4, 5e4
    cfg = boundary_remesh_configuration(dim, regular)
    cfg['sim']['max_steps'] = '2'
    cfg['control'].update(has_PT='true', fixed_dt=repr(dt), PT_relative_tolerance='1e-9')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(p0))
    cfg['mat'].update(rheology_type=rheology, min_viscosity='1e5', max_viscosity='1e5')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0')
    cfg['bc'].update(vbc_val_z0=repr(shift/dt), vbc_val_z1=repr(shift/dt))
    jump = .5*dt/YEAR2SEC
    for side, end in (('z0', bottom_pressure), ('z1', top_pressure)):
        cfg['bc'].update({f'hbc_{side}': '2', f'hbc_val_{side}': repr(p0),
                          f'num_hbc_period_{side}': '3',
                          f'hbc_period_{side}_time_in_yr': json.dumps([0, jump, jump]),
                          f'hbc_period_{side}_ratio': json.dumps([1, 1, end/p0])})
    mat = material_properties(cfg)
    alpha = mat['biot']
    storage = mat['porosity']/mat['fluid_bulk'] + (alpha-mat['porosity'])/mat['grain_bulk']
    lag = alpha**2/mean_stress_modulus(dim, mat['bulk'], mat['shear'])
    seed = run_model(exe, folder, cfg, 'seed')
    assert seed.ndims == dim

    def velocity(v):
        v[:, -1] = shift/dt
        return v

    def stress(s):
        s[:, :dim] = -alpha*p0
        return s

    edit_checkpoint(folder/'seed.save.000000', replace={'velocity': velocity, 'stress': stress, 'strain': 0.})
    if dim == 2:
        edit_checkpoint(folder/'seed.save.000000', replace={'stressyy': -alpha*p0})
    model = resume_seed(exe, folder, cfg)
    rows = scan_frames(model.modelname)
    first, before, after = [row['frame'] for row in rows if row['steps'] == 1 and row['time'] == dt]
    second = next(row['frame'] for row in rows if row['steps'] == 2 and row['time'] == 2*dt)
    x, cells, p, strain, stress = (model.read_field(after, key) for key in
                                  ('coordinate', 'connectivity', 'pore pressure', 'strain', 'stress'))
    z = x[:, -1]
    np.testing.assert_allclose([z.min(), z.max()], [-1., shift], rtol=0, atol=1e-12)
    pressure_gradient = top_pressure - bottom_pressure
    affine = bottom_pressure + pressure_gradient*(z+1-shift)
    old_z = model.read_field(before, 'coordinate')[:, -1]
    np.testing.assert_allclose(old_z, seed.read_field(0, 'coordinate')[:, -1]+shift, rtol=0, atol=1e-12)
    old_p = bottom_pressure + pressure_gradient*(old_z+1-shift)
    np.testing.assert_allclose(model.read_field(before, 'pore pressure'), old_p, rtol=0, atol=1e-5)
    pending = 'pending pore pressure increment'
    dp = checkpoint_array(folder/f'flow.save.{first:06d}', pending)
    np.testing.assert_allclose(dp+old_p, p0, rtol=0, atol=1e-5)
    np.testing.assert_allclose(strain, 0, rtol=0, atol=1e-14)
    np.testing.assert_allclose(stress[:, :dim], -alpha*p0, rtol=0, atol=1e-5,
                               err_msg='Total stress must retain the lagged pressure at the remesh')

    volume = simplex_volumes(x, cells)
    np.testing.assert_allclose(volume.sum(), 1+shift, rtol=0, atol=1e-12)
    lump = lumped_volumes(x, cells, volume)
    bottom, top = np.isclose(z, -1., rtol=0, atol=1e-12), np.isclose(z, shift, rtol=0, atol=1e-12)
    free = ~(bottom | top)
    expected = affine.copy()
    expected[bottom], expected[top] = bottom_pressure, top_pressure
    cap = lump[free].sum()
    if cap > 0:
        expected[free] += (lump @ (affine-expected))/cap
    np.testing.assert_allclose(p, expected, rtol=0, atol=1e-5)
    remap_reaction = storage*(lump @ (expected-affine))
    reactions = re.findall(r'Biot content remap: removed/added/Dirichlet \[m\^\d\] = \S+ (\S+) (\S+);',
                           (folder/'flow.log').read_text())
    np.testing.assert_allclose([float(value) for value in reactions[0]], [0, remap_reaction],
                               rtol=0, atol=1e-14)

    np.testing.assert_array_equal(model.read_field(second, 'connectivity'), cells)
    # Reconstruct dilatation during the pressure solve, before surface updates.
    velocity = model.read_field(second, 'velocity')
    div = np.einsum('ejd,ejd->e', simplex_gradients(x, cells), velocity[cells])
    nodal_div = lumped_volumes(x, cells, volume*div)/lump
    eps_next = dt*nodal_div[cells].mean(axis=1)
    # With zero Darcy flux, the lumped coupled residual is alpha*dilatation + L*dp.
    source = volume*(alpha*eps_next + lag*(p0-expected[cells].mean(axis=1)))
    residual = lumped_volumes(x, cells, source)
    expected_next = expected.copy()
    expected_next[free] -= residual[free]/((storage+lag)*lump[free])
    p_next = model.read_field(second, 'pore pressure')
    np.testing.assert_allclose(p_next, expected_next, rtol=0, atol=1e-5)
    data = checkpoint_arrays(folder/f'flow.save.{second:06d}', (pending, 'fluid balance'))
    dp_next = data[pending]
    np.testing.assert_allclose(dp_next, expected-expected_next, rtol=0, atol=1e-5)
    balance = data['fluid balance']
    reaction = residual[~free].sum()
    defect = lump @ (storage*(p_next-p) - lag*(dp_next-(p0-expected))) + alpha*(volume @ eps_next) - reaction
    np.testing.assert_allclose([balance[3], defect], [reaction, 0], rtol=0, atol=1e-14)
    return dict(dimension=dim, regular=regular, rheology=rheology,
                maximum_current_pressure_error_pa=float(np.max(np.abs(p-expected))),
                maximum_mechanical_pressure_error_pa=float(np.max(np.abs(stress[:, :dim]/alpha+p0))),
                maximum_next_pressure_error_pa=float(np.max(np.abs(p_next-expected_next))),
                remap_reaction=float(remap_reaction), next_reaction=float(reaction),
                next_inventory_error=float(abs(defect)))


def remap_case(exe, folder, case, law, ndims=None, storage_option=0):
    """Remesh budget and exact restart of one configuration() case."""
    folder.mkdir()
    cfg = configuration(case, law)
    if storage_option:
        cfg['mat']['pore_saturation_storage_option'] = str(storage_option)
    run_des(exe, folder, 'input', cfg)
    model = Dynearthsol(str(folder/'flow'))
    dim = int(model.ndims)
    if ndims is not None:
        assert dim == ndims
    rows = scan_frames(model.modelname)
    pairs = [(a, b) for a, b in zip(rows, rows[1:]) if a['steps'] == b['steps'] and a['time'] == b['time']]
    remeshes = [(a, b) for a, b in pairs
                if not np.array_equal(*(model.read_field(r['frame'], 'coordinate') for r in (a, b)))]
    log = (folder/'input.log').read_text()
    budgets = [tuple(map(float, m)) for m in re.findall(
        r'(?:Biot|Unsaturated) content remap: removed/added/Dirichlet \[m\^\d\] = (\S+) (\S+) (\S+); '
        r'dp \[Pa\] = (\S+);', log)]
    mobile_changes = [added-removed+reaction for removed, added, reaction, _ in budgets]
    if law is None:
        frozen = [None] * len(budgets)
    else:
        frozen = list(map(float, re.findall(r'Unsaturated remap frozen dilatation \[m\^\d\] = (\S+)', log)))
        assert len(frozen) == len(budgets), log
    matrix_changes = [added-removed for removed, added in (map(float, m) for m in re.findall(
                          r'Matrix content remap: removed/added \[m\^\d\] = (\S+) (\S+)', log))]
    assert remeshes and len(remeshes) == len(mobile_changes), (case, len(remeshes), len(mobile_changes))
    if case in ('porosity', 'stiff-fluid'):
        assert np.ptp(model.read_field(rows[0]['frame'], 'porosity')) > 0.2
    defects, pore_defects, slopes = [], [], []
    for i, (a, b) in enumerate(remeshes):
        before = inventories(model, a['frame'], cfg, saturation_law=law)
        after = inventories(model, b['frame'], cfg, saturation_law=law, frozen_dilatation=frozen[i])
        if case in ('drained', 'sealed') and law is not None:
            assert before['wet'], (case, a['frame'])
        if 'moving_weight_slope' in before:
            slopes.append(before['moving_weight_slope'])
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
        matrix_change = matrix_changes[i] if matrix_changes else 0.
        np.testing.assert_allclose(after['matrix']-before['matrix'], matrix_change,
                                   rtol=0, atol=1e-10*abs(before['matrix'])+1e-15)
    if case == 'compacted':
        # The remesh reaches a state where the content would fall as the
        # free pressure rises if the dilatation weight followed it.
        assert min(slopes) < 0, slopes
    if case.startswith('domain'):
        before, after = (inventories(model, r['frame'], cfg, saturation_law=law) for r in remeshes[-1])
        np.testing.assert_allclose(after['volume']-before['volume'],
                                  1e-4 if case == 'domain-add' else -1e-4, rtol=1e-7)
        exact = 0
    else:
        exact = continuation(exe, folder, cfg, rows)
    record = dict(case=case, maximum_relative_remap_defect=max(defects),
                  exact_restart_payloads=exact, remeshes=len(remeshes))
    if pore_defects:
        record['maximum_relative_pore_volume_defect'] = max(pore_defects)
    if slopes:
        record['minimum_moving_weight_slope_m3_per_pa'] = min(slopes)
    return record, dim


def repair_quality(x, cells):
    volume = simplex_volumes(x, cells)
    v = x[cells]
    if x.shape[1] == 2:
        edges = sum(np.sum((v[:, i] - v[:, j])**2, axis=1)
                    for i, j in combinations(range(3), 2))
        return 4*np.sqrt(3)*volume/edges
    area = sum(.5*np.linalg.norm(np.cross(v[:, j] - v[:, i], v[:, k] - v[:, i]), axis=1)
               for i, j, k in combinations(range(4), 3))
    return np.cbrt(216*np.sqrt(3)*volume**2/area**3)


def damage_repair_neighborhood(x, cells, flags, center, threshold):
    # Distort an interior simplex without inverting any incident simplex.
    distance = np.linalg.norm(x - center, axis=1)
    for n in np.argsort(distance)[:20]:
        if flags[n] or distance[n] > .4:
            continue
        incident = cells[np.any(cells == n, axis=1)]
        neighbors = np.setdiff1d(incident, [n])
        neighbors = neighbors[np.argsort(np.linalg.norm(x[neighbors] - x[n], axis=1))]
        before = np.linalg.det(x[incident][:, 1:] - x[incident][:, :1])
        original = x[n].copy()
        for neighbor in neighbors:
            if flags[neighbor]:
                continue
            for part in (.65, .72, .80, .86, .92, .96):
                x[n] = original + part*(x[neighbor] - original)
                after = np.linalg.det(x[incident][:, 1:] - x[incident][:, :1])
                if (after/before).min() > .025 and .04 < repair_quality(x, incident).min() < .85*threshold:
                    return
            x[n] = original
    raise AssertionError(f'could not create a local mesh repair near {center}')


def check_finite_repair_inventory(x, flow, before, after, new_x, donor, untouched):
    temp_before = flow.read_field(before, 'temperature')
    temp_after = flow.read_field(after, 'temperature')
    np.testing.assert_array_equal(temp_after[untouched], temp_before[donor[untouched]])

    def finite_inventory(frame, points):
        mass = flow.read_field(frame, 'fluid mass')
        capacity = flow.read_field(frame, 'solid heat capacity')
        temperature = flow.read_field(frame, 'temperature')
        buffer = flow.read_field(frame, 'hydraulic split buffer')
        energy = (capacity + 4180*(mass+buffer))*temperature
        left = points[:, 0] < 4
        return np.array([[mass[region].sum(), energy[region].sum()] for region in (left, ~left)])

    target = finite_inventory(before, x)
    actual = finite_inventory(after, new_x)
    np.testing.assert_allclose(actual, target, rtol=3e-12, atol=0)
    return dict(case='two-finite-density-repairs', untouched_nodes=int(untouched.sum()),
                nodes=len(new_x), water_and_heat_relative_residuals=((actual-target)/target).tolist())


def local_repair_configuration(dim, law, storage_option, thermal, finite_density, matrix, evolving):
    cfg = stationary_remesh_configuration(dim)
    cfg['sim'].update(max_steps='0')
    cfg['mesh'].update(xlength='8', ylength='1.4', zlength='1.4',
                       resolution='.23' if dim == 2 else '.28', smallest_size='.12',
                       min_quality='.1', remeshing_option='13',
                       mmg_remesh_defensive_quality_ratio='1.1', mmg_remesh_size_recovery_ratio='0')
    cfg['control'].update(has_moving_mesh=str(finite_density).lower(), has_PT='true')
    if thermal:
        cfg['control'].update(has_thermal_diffusion='true', has_thermal_pressurization='true')
        cfg['mat'].update(alpha='[0]', fluid_alpha='[2e-4]')
    if law is not None:
        cfg['mat'].update(pore_saturation_options(law))
        cfg['mat']['pore_saturation_storage_option'] = str(storage_option)
    if finite_density:
        assert thermal
        cfg['control'].update(fluid_mass_option='1', has_darcy_heat_advection='true',
                              has_poroelastic_pressure_feedback='true', is_quasi_static='true')
        cfg['control']['porosity_evolution_option'] = '1'
        cfg['mat'].update(fluid_heat_capacity='[4180]', therm_cond='[0]')
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='30000', temperature_option='4',
                         temperature_background='273', temperature_anomaly_amplitude='0')
        reset_boundaries(cfg['bc'], tbc='0')
    if evolving:
        cfg['control']['porosity_evolution_option'] = '1'
    if matrix:
        cfg['mat'].update(dual_porosity_storage='[1e-9]', dual_porosity_exchange='[1e-12]')
    return cfg


def match_repaired_cells(x, cells, new_x, new_cells):
    nodal_distance, donor = cKDTree(x).query(new_x, p=np.inf)
    old_indices = {tuple(sorted(conn)): e for e, conn in enumerate(cells)}
    repeated = np.array([old_indices.get(tuple(sorted(donor[conn])), -1) for conn in new_cells])
    repeated[np.max(nodal_distance[new_cells], axis=1) > 1e-12] = -1
    movable = np.zeros(len(new_x), dtype=bool)
    movable[new_cells[repeated < 0]] = True
    untouched = ~movable
    assert untouched.any() and movable.any()
    np.testing.assert_array_equal(nodal_distance[untouched] < 1e-12, True)
    return donor, repeated, movable, untouched


def seed_two_repairs(exe, folder, dim, cfg):
    seed = run_model(exe, folder, cfg, 'seed')
    assert seed.ndims == dim
    x, cells, flags = (seed.read_field(0, name) for name in ('coordinate', 'connectivity', 'bcflag'))
    x = x.copy()
    threshold = min(.36, .86*repair_quality(x, cells).min())
    for horizontal in (1.2, 6.8):
        center = np.full(dim, .7)
        center[0], center[-1] = horizontal, -.7
        damage_repair_neighborhood(x, cells, flags.ravel(), center, threshold)
    return x, cells, threshold


def local_pressure_remap(exe, folder, dim, law, storage_option, thermal=False, *,
                         finite_density=False, matrix=False, evolving=False):
    cfg = local_repair_configuration(dim, law, storage_option, thermal, finite_density, matrix, evolving)
    x, cells, threshold = seed_two_repairs(exe, folder, dim, cfg)
    pressure = (3e4 if law is None else -2e4) + 7e3*np.sin(4*x[:, 0])*np.cos(3*x[:, -1])
    increment = 4e3*np.cos(3*x[:, 0])*np.sin(2*x[:, -1])
    if finite_density:
        increment.fill(0.)
    mat = material_properties(cfg)
    alpha = mat['biot']
    mechanical = pressure + increment
    equivalent = mechanical if law is None else law.se(mechanical)*mechanical
    total = -alpha*equivalent[cells].mean(axis=1)
    normal = np.zeros((len(cells), dim*(dim+1)//2))
    normal[:, :dim] = total[:, None]
    updates = {'coordinate': x, 'coord0': x, 'volume_old': simplex_volumes(x, cells),
               'pore pressure': pressure, 'pending pore pressure increment': increment,
               'steps': 1, 'strain': 0., 'stress': normal}
    if evolving or matrix:
        centers = x[cells].mean(axis=1)
    if evolving:
        updates['pore strain'] = .06*np.sin(3*centers[:, 0])*np.cos(4*centers[:, -1])
    if matrix:
        updates['matrix pressure'] = 4e4 + 8e3*np.sin(3*centers[:, 0])*np.cos(4*centers[:, -1])
    if thermal:
        cfg['mat']['therm_cond'] = '[0]'
        updates['temperature'] = cfg.getfloat('bc', 'surface_temperature') + \
            30*np.sin(np.pi*x[:, -1]/1.4)**2*(1 + .5*np.sin(4*x[:, 0]))
    if dim == 2:
        updates['stressyy'] = total
    edit_checkpoint(folder/'seed.save.000000', replace=updates)
    cfg['mesh'].update(min_quality=repr(threshold), smallest_size='.04')
    cfg['sim']['max_steps'] = '1'
    cfg['control']['has_moving_mesh'] = 'true'
    flow = resume_seed(exe, folder, cfg)
    before, after = [r['frame'] for r in scan_frames(flow.modelname) if r['steps'] == 1][-2:]
    for frame, stage in ((before, 1), (after, 2)):
        checkpoint = folder/f'flow.save.{frame:06d}'
        assert checkpoint_array(checkpoint, 'checkpoint stage').item() == stage
    np.testing.assert_array_equal(flow.read_field(before, 'pore pressure'), pressure)
    new_x, new_cells = (flow.read_field(after, name) for name in ('coordinate', 'connectivity'))
    donor, repeated, movable, untouched = match_repaired_cells(x, cells, new_x, new_cells)
    p_new = flow.read_field(after, 'pore pressure')
    dp_new = flow.read_field(after, 'pending pore pressure increment')
    np.testing.assert_array_equal(p_new[untouched], pressure[donor[untouched]])
    np.testing.assert_array_equal(dp_new[untouched], increment[donor[untouched]])
    kept = repeated >= 0
    effective = p_new + dp_new
    if law is not None:
        effective = law.se(effective)*effective
    stress = flow.read_field(after, 'stress')[kept, :dim]
    np.testing.assert_allclose(stress + alpha*effective[new_cells[kept]].mean(axis=1)[:, None],
                               0., rtol=0, atol=1e-6)

    storage = mat['porosity']/mat['fluid_bulk'] + (alpha-mat['porosity'])/mat['grain_bulk']
    lag = alpha**2/mean_stress_modulus(dim, mat['bulk'], mat['shear'])

    def side_content(points, connectivity, p, dp, frame):
        volumes = simplex_volumes(points, connectivity)
        values = p[connectivity]
        content = storage*values
        phi = flow.read_field(frame, 'porosity').ravel() if evolving else mat['porosity']
        if thermal:
            temperature = flow.read_field(frame, 'temperature')
            beta = np.asarray(phi).reshape(-1, 1)*2e-4
            content -= beta*(temperature[connectivity] - cfg.getfloat('bc', 'surface_temperature'))
        if law is not None:
            saturation = law.sat(values)
            content += mat['porosity']*(saturation-1)
            if storage_option:
                content -= mat['porosity']/mat['fluid_bulk']*(1-saturation)*values
        amounts = volumes[:, None]*np.column_stack((content.mean(axis=1), -lag*dp[connectivity].mean(axis=1)))
        if evolving:
            amounts = np.column_stack((amounts, volumes*phi))
        left = points[connectivity, 0].mean(axis=1) < 4
        return np.array([amounts[left].sum(axis=0), amounts[~left].sum(axis=0)]), phi

    changed_cells = new_cells[np.any(movable[new_cells], axis=1)]
    xs = new_x[changed_cells, 0]
    assert np.all((xs.max(axis=1) < 4) | (xs.min(axis=1) > 4))
    if finite_density:
        return check_finite_repair_inventory(x, flow, before, after, new_x, donor, untouched)
    target, old_phi = side_content(x, cells, pressure, increment, before)
    actual, new_phi = side_content(new_x, new_cells, p_new, dp_new, after)
    np.testing.assert_allclose(actual, target, rtol=1e-9, atol=1e-16)
    if evolving:
        assert np.ptp(old_phi) > .02
        np.testing.assert_array_equal(new_phi[kept], old_phi[repeated[kept]])
        np.testing.assert_allclose(actual[:, 2], target[:, 2], rtol=3e-12, atol=0.)
        return dict(case='two-evolving-pressure-repairs', untouched_nodes=int(untouched.sum()),
                    mobile_residuals=(actual-target)[:, 0].tolist(), buffer_residuals=(actual-target)[:, 1].tolist(),
                    pore_volume_residuals=(actual-target)[:, 2].tolist())
    if matrix:
        old_matrix = flow.read_field(before, 'matrix pressure').ravel()
        new_matrix = flow.read_field(after, 'matrix pressure').ravel()
        np.testing.assert_array_equal(old_matrix, updates['matrix pressure'])
        np.testing.assert_array_equal(new_matrix[kept], old_matrix[repeated[kept]])
        assert kept.any() and (~kept).any()

        def matrix_inventory(points, connectivity, p):
            left = points[connectivity, 0].mean(axis=1) < 4
            amounts = 1e-9 * simplex_volumes(points, connectivity) * p
            return np.array([amounts[left].sum(), amounts[~left].sum()])

        target = matrix_inventory(x, cells, old_matrix)
        actual = matrix_inventory(new_x, new_cells, new_matrix)
        np.testing.assert_allclose(actual, target, rtol=3e-12, atol=0)
        return dict(case='two-matrix-pressure-repairs', retained_cells=int(kept.sum()),
                    untouched_mobile_nodes=int(untouched.sum()),
                    matrix_relative_residuals=((actual-target)/target).tolist())
    case = 'two-thermal-pressure-repairs' if thermal else 'two-local-pressure-repairs'
    return dict(case=case, untouched_nodes=int(untouched.sum()),
                nodes=len(new_x), mobile_residuals=(actual-target)[:, 0].tolist(),
                buffer_residuals=(actual-target)[:, 1].tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3))
    parser.add_argument('--unsaturated', action='store_true')
    parser.add_argument('--storage-option', type=int, choices=(0, 1), default=0,
                        help='mat.pore_saturation_storage_option of the unsaturated remesh cases')
    args = parser.parse_args()
    if args.storage_option and not args.unsaturated:
        parser.error('--storage-option needs --unsaturated')
    exe, output = args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    records = []
    saturation_law = SaturationLaw('van_genuchten', 2e-4, 1.6, 0.1) if args.unsaturated else None
    cases = ('drained', 'sealed', 'compacted') if saturation_law else ('drained', 'sealed', 'explicit', 'gvs', 'matrix',
                                                    'thermal', 'uncoupled', 'uncoupled-thermal', 'domain-add', 'domain-remove',
                                                    'domain-prescribed', 'porosity', 'stiff-fluid')
    for case in cases:
        law = COMPACTED_SOIL if case == 'compacted' else saturation_law
        record, dim = remap_case(exe, output/case, case, law, args.ndims, args.storage_option)
        records.append(record)
        print('PASS fluid remap', case, flush=True)
    records.append(local_pressure_remap(exe, output/'local-pressure-remap', dim,
                                        saturation_law, args.storage_option))
    print('PASS two local pressure remaps', flush=True)
    if saturation_law is None:
        records.append(local_pressure_remap(exe, output/'thermal-pressure-remap', dim, None, 0, thermal=True))
        print('PASS two local pressure remaps with thermal pressurization', flush=True)
        records.append(local_pressure_remap(exe, output/'matrix-pressure-remap', dim, None, 0, matrix=True))
        print('PASS two local matrix pressure remaps', flush=True)
    else:
        for hbc in (0, 1, 3):
            records.append(unsaturated_bottom_remap(exe, output/f'unsaturated-bottom-{hbc}', dim,
                                                    args.storage_option, hbc=hbc))
        records.append(mixed_basal_remap(exe, output/'mixed-basal', dim, args.storage_option))
        print('PASS unsaturated bottom extension with sealed, held or zero flux boundary', flush=True)
    if args.storage_option:
        write_json(output/'summary.json', dict(passed=True, storage_option=args.storage_option, cases=records))
        return
    if saturation_law is not None:
        for method in ('explicit', 'pt'):
            case = f'{method}-viscous-bulk-stress-unsaturated'
            records.append(viscous_bulk_stress_remap(exe, output/case, dim, method, saturation_law))
            print('PASS fluid remap', case, flush=True)
        write_json(output/'summary.json', dict(passed=True, cases=records))
        return
    if dim == 2:
        records.append(depth_boundary_restart(exe, output/'depth-boundary-restart'))
        print('PASS depth-dependent boundary remesh restart', flush=True)
    records.append(hydrostatic_remap(exe, output/'hydrostatic', dim))
    print('PASS hydrostatic remap', flush=True)
    records.append(side_inflow_remap(exe, output/'side-inflow', dim))
    print('PASS side inflow remap', flush=True)
    records.append(side_inflow_remap(exe, output/'side-inflow-mmg', dim, regular=False))
    print('PASS MMG side inflow remap', flush=True)
    for regular in (True, False):
        case = 'bottom-inflow' if regular else 'bottom-inflow-mmg'
        records.append(bottom_inflow_remap(exe, output/case, dim, regular))
        print('PASS fluid remap', case, flush=True)
        result = hydrostatic_bottom_remap(exe, output/(f'hydrostatic-{case}'), dim, regular)
        records.append(result)
        print('PASS fluid remap', result['case'], flush=True)
        for rheology in ('elastic', 'viscous'):
            case = f'prescribed-bottom-{"regular" if regular else "mmg"}-{rheology}'
            result = prescribed_bottom_pt_remap(exe, output/case, dim, regular, rheology)
            records.append(dict(case=case, **result))
            print('PASS fluid remap', case, flush=True)
    for method in ('explicit', 'pt'):
        case = f'{method}-viscous'
        records.append(viscous_remap(exe, output/case, dim, method))
        print('PASS fluid remap', case, flush=True)
        case = f'{method}-effective-stress'
        records.append(effective_stress_remap(exe, output/case, dim, method))
        print('PASS fluid remap', case, flush=True)
        case = f'{method}-viscous-bulk-stress'
        records.append(viscous_bulk_stress_remap(exe, output/case, dim, method))
        print('PASS fluid remap', case, flush=True)
    dt = diffusion_timestep(exe, output/'diffusion-timestep')
    print('PASS post-remesh diffusion timestep', flush=True)
    write_json(output/'summary.json', dict(passed=True, cases=records, dt_after_remesh_s=dt,
        scope='Fixed-property linear Biot inventories and stress'))


if __name__ == '__main__':
    main()
