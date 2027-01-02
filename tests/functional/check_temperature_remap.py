#!/usr/bin/env python3
"""Check bounded sensible heat at a single dry MMG remesh in 2D or 3D."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from check_mmg_refinement import anomaly
from des_test_utils import edit_checkpoint, read_config, region_budget, run_des, simplex_volumes


def heat_below_floor(x, cells, density, temperature, floor, tilt=0.):
    """Integrate the reference P1 temperature in the added flat slab."""
    dim = x.shape[1]
    integrated = 0.
    for cell, rho in zip(cells, density):
        vertices = x[cell]
        depth = floor + tilt*vertices[:,0] - vertices[:, -1]
        below = depth > 0.
        if not below.any():
            continue
        points = np.column_stack((vertices, temperature[cell] - 273.))
        clipped = list(points[below])
        for i, j in combinations(range(dim + 1), 2):
            if below[i] != below[j]:
                fraction = depth[i]/(depth[i]-depth[j])
                clipped.append(points[i] + fraction*(points[j] - points[i]))
        clipped = np.array(clipped)
        hull = ConvexHull(clipped[:, :dim])
        # Cone each hull facet to the centroid. P1 integrates by the simplex's mean.
        centroid = clipped[hull.vertices].mean(axis=0)
        for facet in hull.simplices:
            simplex = np.vstack((clipped[facet], centroid))
            vol = simplex_volumes(simplex[:, :dim], np.arange(dim + 1)[None, :])[0]
            integrated += vol * 1000. * rho * simplex[:, -1].mean()
    return integrated


ALPHA = (4e-4, 2e-4)  # 1/K, for the cases with thermal expansion


def changed_cells(old, new):
    """Identify replaced simplices, ignoring coordinate roundoff."""
    old_x, old_cells = old[:2]
    new_x, new_cells = new[:2]
    distance, indices = cKDTree(old_x).query(new_x, p=np.inf)
    old_keys = {tuple(row): i for i, row in enumerate(np.sort(old_cells, axis=1))}
    tolerance = 16.*np.finfo(float).eps*np.abs(new_x[new_cells]).max(axis=(1, 2))
    old_changed = np.ones(len(old_cells), dtype=bool)
    new_changed = np.ones(len(new_cells), dtype=bool)
    for e, key in enumerate(np.sort(indices[new_cells], axis=1)):
        donor = old_keys.get(tuple(key))
        if donor is not None and np.all(distance[new_cells[e]] <= tolerance[e]):
            old_changed[donor] = False
            new_changed[e] = False
    return old_changed, new_changed


def check_unchanged_support(old, base, corrected):
    _, changed = changed_cells(old, base)
    untouched = np.ones(len(base[0]), dtype=bool)
    untouched[base[1][changed]] = False
    np.testing.assert_array_equal(corrected[3][untouched], base[3][untouched])
    return untouched


def cell_heat(state):
    x, cells, density, temperature = state
    return (1000.*density*simplex_volumes(x, cells)) * (temperature[cells] - 273.).mean(axis=1)


def simplex_quality(x, cells):
    points = x[cells]
    volume = simplex_volumes(x, cells)
    if x.shape[1] == 2:
        edge2 = sum(np.sum((points[:, a] - points[:, b])**2, axis=1)
                    for a, b in combinations(range(3), 2))
        return 4.*np.sqrt(3.)*volume/edge2
    area = sum(.5*np.linalg.norm(np.cross(points[:, b] - points[:, a],
                                         points[:, c] - points[:, a]), axis=1)
               for a, b, c in combinations(range(4), 3))
    return np.cbrt(216.*np.sqrt(3.)*volume**2/area**3)


def squeeze_vertex(x, cells, flags, center, threshold):
    # Tip one interior element below the quality gate without approaching inversion.
    for node in np.argsort(np.linalg.norm(x - center, axis=1))[:20]:
        if flags[node] or np.linalg.norm(x[node] - center) > .4:
            continue
        incident = cells[np.any(cells == node, axis=1)]
        neighbors = np.setdiff1d(incident, [node])
        neighbors = neighbors[np.argsort(np.linalg.norm(x[neighbors] - x[node], axis=1))]
        before = np.linalg.det(x[incident][:, 1:] - x[incident][:, :1])
        original = x[node].copy()
        for neighbor in neighbors:
            if flags[neighbor]:
                continue
            for fraction in (.65, .72, .80, .86, .92, .96):
                x[node] = original + fraction * (x[neighbor] - original)
                after = np.linalg.det(x[incident][:, 1:] - x[incident][:, :1])
                if (after / before).min() > .025:
                    quality = simplex_quality(x, incident).min()
                    if .04 < quality < .85 * threshold:
                        return
            x[node] = original
    raise AssertionError(f'Could not create a local defect near {center} with threshold {threshold}.')


def check_dry_mass(exe, folder, dim, mixed=False, local=False):
    """Check independent mass and heat targets on the same closed box."""
    cfg = anomaly(dim)
    cfg['sim']['modelname'] = 'seed'
    cfg['mesh'].update(conservative_temperature_remap='yes', remeshing_option='0',
                       mmg_refinement_criteria='[temperature-difference]', meshing_verbosity='0')
    cfg['mat'].update(therm_cond='[0]', heat_capacity='[1000]')
    if mixed:
        cfg['mat'].update(num_materials='2', rho0='[2600, 3200]', heat_capacity='[800, 1200]',
                          alpha='[1e-4, 2e-4]')
    cfg['control'].update(has_moving_mesh='no', has_thermal_diffusion='yes')
    cfg['bc'].update(vbc_val_z0='0', vbc_val_z1='0')
    run_des(exe, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x, cells, flags = (seed.read_field(0, key) for key in ('coordinate', 'connectivity', 'bcflag'))
    center = np.full(dim, .5)
    center[-1] = -.5
    squeeze_vertex(x, cells, flags.ravel(), center, .4)
    if mixed:
        share = .25 + .5*x[cells, 0].mean(axis=1)
        edit_checkpoint(folder/'seed.save.000000',
                        add={'material volume fractions': np.column_stack((share, 1.-share)).ravel()})
        # A temperature front still requires MMG even with local repair enabled.
        cfg['mesh'].update(conservative_material_remap='yes', mmg_local_repair='yes')
    edit_checkpoint(folder/'seed.save.000000',
                    replace={'coordinate': x, 'coord0': x, 'volume_old': simplex_volumes(x, cells)})

    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')
    cfg['control']['has_moving_mesh'] = 'yes'
    cfg['mesh'].update(min_quality='.4' if mixed else '.48', smallest_size='.01')

    if local:
        # Wall sizing must not disable an unrelated interior repair.
        cfg['mesh'].update(remeshing_option='13', mmg_aniso_wall_ratio='2')
        cfg['mesh'].update(mmg_local_repair='yes', mmg_refinement_criteria='[plastic-strain]',
                           mmg_remesh_size_recovery_ratio='0', min_quality='.4')

    def restart(label, mass, *, threads=1):
        cfg['sim']['modelname'] = label
        cfg['mesh']['conservative_mass_remap'] = mass
        log = run_des(exe, folder, label, cfg, threads=threads).stdout
        engine = 'local repair' if local else 'MMG'
        assert log.count('New mesh (') == 1 and f'New mesh ({engine}):' in log, log
        assert ('Local mesh repair:' in log) == local, log
        if mass == 'yes':
            assert 'Temperature remap: heat residual' not in log, log
        model = Dynearthsol(str(folder/label))
        before, after = scan_frames(model.modelname)[-2:]
        assert (before['steps'], before['time']) == (after['steps'], after['time'])
        return model, before['frame'], after['frame']

    def budget(model, frame):
        x, cells, temperature = (model.read_field(frame, k) for k in ('coordinate', 'connectivity', 'temperature'))
        volume = simplex_volumes(x, cells)
        excess = temperature.ravel()[cells].mean(axis=1) - 273.
        fractions = (model.read_field(frame, 'material volume fractions').reshape(-1, 2)
                     if mixed else np.ones((len(cells), 1)))
        rho, alpha, cp = (np.array(json.loads(cfg['mat'][k])) for k in ('rho0', 'alpha', 'heat_capacity'))
        partial = fractions * rho * (1. - alpha*excess[:, None])
        np.testing.assert_allclose(model.read_field(frame, 'density').ravel(), partial.sum(axis=1), rtol=1e-11)
        return [volume.sum(), volume @ partial.sum(axis=1), (volume*excess) @ (partial @ cp)]

    heat_only, _, frame = restart('heat', 'no')
    model, before, after = restart('mass', 'yes')
    for key in ('coordinate', 'connectivity'):
        np.testing.assert_array_equal(model.read_field(after, key), heat_only.read_field(frame, key))
    initial, final = np.array(budget(model, before)), np.array(budget(model, after))
    np.testing.assert_allclose(final, initial, rtol=1e-11, atol=0.)
    parallel, _, other = restart('parallel', 'yes', threads=4)
    for key in ('coordinate', 'connectivity', 'temperature'):
        np.testing.assert_array_equal(parallel.read_field(other, key), model.read_field(after, key))
    return dict(mass_error=(final[1]-initial[1])/initial[1], heat_error=(final[2]-initial[2])/initial[2],
                heat_only_mass_error=(budget(heat_only,frame)[1]-initial[1])/initial[1])


def check_hydraulic_mass_correction_rejected(exe, folder, dim):
    """Reject the dry-only correction when hydraulic remapping owns the inventories."""
    cfg = anomaly(dim)
    cfg['sim'].update(modelname='invalid', max_steps='0')
    cfg['control'].update(has_hydraulic_diffusion='true')
    cfg['mesh'].update(conservative_temperature_remap='true', conservative_mass_remap='true')
    rejected = run_des(exe, folder, 'invalid', cfg, check=False)
    assert rejected.returncode == 11, rejected.stdout
    assert ('hydraulic remapping already transfers water, solid mass and sensible heat together'
            in rejected.stdout), rejected.stdout
    return dict(exit_code=rejected.returncode)


def check_local_heat(x, cells, old, base, corrected, mapped, untouched):
    quiet = (x[:, 0] > 3.6) & (x[:, 0] < 4.4)
    assert quiet.any() and untouched[quiet].all(), 'The quiet band must separate the repairs'
    assert untouched.sum() > len(x)//2, (int(untouched.sum()), len(x))
    old_changed, new_changed = changed_cells(old, corrected)
    changed_nodes = np.zeros(len(x), dtype=bool)
    changed_nodes[cells[new_changed]] = True
    influenced = np.any(changed_nodes[cells], axis=1)
    # Include the surviving cells incident to corrected nodes when checking each side.
    vertices = x[cells[influenced], 0]
    assert np.all((vertices.max(axis=1) < 4.) | (vertices.min(axis=1) > 4.))
    assert np.any(influenced & ~new_changed), 'The fixture must exercise a surviving neighbor.'
    old_x, old_cells = old[:2]
    old_left = old_x[old_cells, 0].mean(axis=1) < 4.
    new_left = x[cells, 0].mean(axis=1) < 4.
    old_heat, base_heat, corrected_heat = map(cell_heat, (old, base, corrected))
    before = np.array([old_heat[old_left].sum(), old_heat[~old_left].sum()])
    default = np.array([base_heat[new_left].sum(), base_heat[~new_left].sum()])
    after = np.array([corrected_heat[new_left].sum(), corrected_heat[~new_left].sum()])
    assert new_left[new_changed].any() and (~new_left)[new_changed].any()
    assert old_left[old_changed].any() and (~old_left)[old_changed].any()
    assert np.all(np.abs(default / before - 1.) > 1e-7), default / before - 1.
    np.testing.assert_allclose(after, before, rtol=1e-9)
    np.testing.assert_allclose(corrected_heat.sum(), old_heat.sum(), rtol=1e-9)
    return dict(untouched_nodes=int(untouched.sum()), nodes=len(x),
                patch_relative_errors=(after / before - 1.).tolist(),
                total_relative_error=float(corrected_heat.sum()/old_heat.sum() - 1.),
                max_temperature_correction_k=float(np.max(np.abs(mapped - base[3]))))


def check_localized_profile(case, x, cells, old, mapped):
    if case == 'localized':
        # Exclude every target node whose support could touch a warm donor.
        # Bounding boxes overestimate that support, so the remaining nodes are cold.
        donor_x, donor_cells, _, donor_temperature = old
        warm = donor_x[donor_cells[np.any(donor_temperature[donor_cells] > 273., axis=1)]]
        lower, upper = warm.min(axis=1), warm.max(axis=1)
        near_warm = [np.any(np.all((upper >= verts.min(axis=0)) & (lower <= verts.max(axis=0)), axis=1))
                     for verts in x[cells]]
        cold = np.ones(len(x), dtype=bool)
        cold[cells[near_warm]] = False
        assert np.any(cold & (x[:, -1] < -1e-10))
        np.testing.assert_array_equal(mapped[cold], 273.)


def read_temperature_pair(folder, dim, saturated, cfg, states, label, exe):
    log = run_des(exe, folder, label, cfg).stdout
    assert log.count('New mesh (MMG):') == 1, log
    model = Dynearthsol(str(folder/label))
    assert model.ndims == dim
    _, before, after = (r for r in scan_frames(model.modelname) if r['steps'] == 1)
    assert before['time'] == after['time']
    states[label] = []
    for row in (before, after):
        frame = row['frame']
        x, cells, density, temperature = (model.read_field(frame, field) for field in
                                           ('coordinate', 'connectivity', 'density', 'temperature'))
        if saturated:
            pore = model.read_field(frame, 'porosity')
            density = (1 - pore)*density + pore*4180.
        states[label].append((x, cells, density, temperature))


def seed_temperature_repair(reference, folder, dim, case, insulated, tilt, cfg, side_shift, inlet_temperature, surface):
    run_des(reference, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x = seed.read_field(0, 'coordinate')
    temperature = np.full(len(x), surface) if case == 'uniform' or insulated else surface - 50.*x[:, -1]
    if case == 'layers':
        # A non-affine profile in both materials makes the remap correction measurable.
        temperature = 273. + 50.*x[:, -1]**2*(1. + x[:, 0])
    if case == 'localized':
        center = np.full(dim, .5)
        center[-1] = -.55
        distance_squared = np.sum((x-center)**2, axis=1)
        temperature = 273. + 100.*np.maximum(1.-distance_squared/.29**2, 0.)**2
    seed_fields = {'temperature': temperature, 'radiogenic source': 0.}
    if tilt:
        y = x.copy()
        y[:, -1] += tilt*y[:,0]
        seed_fields.update(coordinate=y, coord0=y)
    if case == 'local-repair':
        x = x.copy()
        cells = seed.read_field(0, 'connectivity')
        flags = seed.read_field(0, 'bcflag').ravel()
        threshold = min(.36, .86 * simplex_quality(x, cells).min())
        for horizontal in (1.2, 6.8):
            center = np.full(dim, .7)
            center[0], center[-1] = horizontal, -.7
            squeeze_vertex(x, cells, flags, center, threshold)
        seed_fields.update(coordinate=x, coord0=x, volume_old=simplex_volumes(x, cells),
                           temperature=273. + np.sin(np.pi*x[:, -1]/1.4)**2 * (50. + 20.*np.sin(4.*x[:, 0])))
        cfg['mesh'].update(min_quality=repr(threshold), smallest_size='.04')
        cfg['control']['has_moving_mesh'] = 'true'
        cfg['sim']['max_steps'] = '1'
    checkpoint_fields = {'bottom_temperature': 273. if case == 'local-repair' else 323.}
    if side_shift:
        velocity = np.zeros_like(x)
        velocity[:,0] = side_shift / cfg.getfloat('control', 'fixed_dt')
        seed_fields.update(temperature=273., velocity=velocity)
        checkpoint_fields.update(bottom_temperature=273.)
        checkpoint_fields['side_prof_node_temperature.x0'] = inlet_temperature
        cfg['control']['has_moving_mesh'] = 'true'
    edit_checkpoint(folder/'seed.save.000000', replace=seed_fields)
    edit_checkpoint(folder/'seed.save.000000', replace=checkpoint_fields)
    cfg['mat']['therm_cond'] = '[0]'
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')
    return checkpoint_fields['bottom_temperature']


def temperature_configuration(dim, case, expanding, saturated, adiabatic):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1')
    cfg['mesh'].update(zlength='1', resolution='.33', smallest_size='.25', largest_size='1', min_quality='.99')
    if case == 'localized':
        cfg['mesh']['resolution'] = '.2'
    if case == 'local-repair':
        cfg['sim']['max_steps'] = '0'
        cfg['mesh'].update(xlength='8', ylength='1.4', zlength='1.4',
                           resolution='.23' if dim == 2 else '.28', smallest_size='.12',
                           min_quality='.1', remeshing_option='13', mmg_remesh_defensive_quality_ratio='1.1',
                           mmg_remesh_size_recovery_ratio='0')
        cfg['control']['has_moving_mesh'] = 'false'
    cfg['control'].update(gravity='10' if adiabatic else '0', fixed_dt='.001', has_PT='false',
                          has_hydraulic_diffusion='false', has_thermal_diffusion='true')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false')
    cfg['mat'].update(alpha=json.dumps(list(ALPHA[:1])) if expanding else '[0]', heat_capacity='[1000]')
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '3', f'vbc_val_{side}': '0', f'hbc_{side}': '0',
                          f'stress_bc_{side}': '0'})
    if saturated:
        cfg['control']['has_hydraulic_diffusion'] = 'true'
        cfg['ic'].update(porosity_by_mattype='[0.3]', pore_pressure_option='2', pore_pressure_value='0')
        cfg['bc'].update(tbc_z0='1', tbc_val_z0='273')
        cfg['mat'].update(hydraulic_perm='[0]', fluid_rho0='1000', fluid_heat_capacity='4180')
    return cfg


def check_case(reference, candidate, folder, dim, case):
    # An 'expanding-' case repeats its base case with temperature-dependent density.
    expanding = case.startswith('expanding-')
    saturated = case.startswith('saturated-')
    case = case.removeprefix('expanding-').removeprefix('saturated-')
    legacy = case == 'legacy-insulated-expansion'
    insulated = case == 'insulated-expansion' or legacy
    adiabatic = case in ('adiabatic-bottom','tilted-adiabatic-bottom')
    tilt = 2e-4 if case == 'tilted-adiabatic-bottom' else 0.
    expanding = expanding or adiabatic
    cfg = temperature_configuration(dim, case, expanding, saturated, adiabatic)
    shift = {'expansion': 1e-4, 'contraction': -1e-4, 'bottom-material': 1e-4,
             'legacy-insulated-expansion': 1e-4, 'insulated-expansion': 1e-4,
             'adiabatic-bottom': 1e-4, 'tilted-adiabatic-bottom': 1e-4}.get(case, 0.)
    side_shift = 1e-4 if case == 'side-heat' else 0.
    inlet_temperature = 353.
    bottom_material = case == 'bottom-material' or adiabatic
    basal_temperature, reference_depth = 353., .6
    if shift:
        cfg['mesh'].update(remeshing_option='1', resolution='1', min_quality='.01',
                           max_boundary_distortion='1e-9')
        velocity = repr(shift/cfg.getfloat('control', 'fixed_dt'))
        cfg['bc'].update(vbc_z0='1', vbc_z1='1', vbc_val_z0=velocity, vbc_val_z1=velocity)
        if not (insulated or adiabatic):
            cfg['bc'].update(tbc_z0='1', tbc_val_z0='323', mantle_temperature='323')
        for side in ('x0', 'x1', 'y0', 'y1'):
            cfg['bc'][f'vbc_{side}'] = '1'
    if case == 'layers':
        cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0, 1]',
                         mattype_layer_depths='[.47]')
        cfg['mat'].update(num_materials='2', rho0='[2600, 3200]')
    if bottom_material:
        cfg['mat'].update(num_materials='2', rho0='[2600, 3200]')
    if expanding and cfg['mat'].get('num_materials') == '2':
        cfg['mat']['alpha'] = json.dumps(list(ALPHA))
    if side_shift:
        cfg['mesh'].update(remeshing_option='13', resolution='.25',
                           smallest_size='.01', min_quality='.01', max_boundary_distortion='1e-9')
        cfg['control'].update(fixed_dt='.0001', is_quasi_static='false',
                              has_moving_mesh='false', has_thermal_diffusion='false')
        for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
            cfg['bc'][f'vbc_{side}'] = '1'
        cfg['bc'].update(vbc_val_x0='1', vbc_val_x1='1')
    surface = 303. if case == 'uniform' or insulated else 273.
    cfg['bc']['surface_temperature'] = repr(surface)
    bottom_temperature = seed_temperature_repair(reference, folder, dim, case, insulated, tilt, cfg,
                                                 side_shift, inlet_temperature, surface)

    states = {}
    if legacy:
        cfg['mesh']['remesh_bottom_material'] = '0'
    for label, exe in (('reference', reference), ('candidate', candidate)):
        cfg['sim']['modelname'] = label
        if label == 'candidate':
            cfg['mesh']['conservative_temperature_remap'] = 'true'
            if bottom_material:
                cfg['mesh']['remesh_bottom_material'] = '1'
            if insulated and not legacy:
                cfg['mesh'].update(remesh_bottom_material='0', remesh_bottom_temperature=repr(surface))
            if adiabatic:
                cfg['mesh'].update(remesh_bottom_temperature=repr(basal_temperature),
                                   remesh_bottom_reference_depth=repr(reference_depth))
        read_temperature_pair(folder, dim, saturated, cfg, states, label, exe)
    old, base = states['reference']
    for expected, got in zip(old, states['candidate'][0]):
        np.testing.assert_array_equal(got, expected)
    # With thermal expansion the corrected temperature also changes the density.
    for expected, got in zip(base[:2 if expanding else 3], states['candidate'][1][:3]):
        np.testing.assert_array_equal(got, expected)

    corrected = states['candidate'][1]
    x, cells, rho, mapped = corrected
    if legacy:
        floor = np.abs(x[:, -1] + 1.) < 1e-10
        assert floor.any() and old[0][:, -1].min() > -1.
        np.testing.assert_array_equal(base[3][floor], bottom_temperature)
        np.testing.assert_array_equal(mapped[floor], bottom_temperature)
        return dict(floor_temperature_k=float(mapped[floor][0]))
    untouched = check_unchanged_support(old, base, corrected)
    if case == 'local-repair':
        return check_local_heat(x, cells, old, base, corrected, mapped, untouched)

    def heat(state):
        return cell_heat(state).sum()

    np.testing.assert_allclose([simplex_volumes(*old[:2]).sum(), simplex_volumes(x, cells).sum()],
                               [1., 1. + shift + .5*tilt], rtol=0, atol=1e-10)
    expected = heat(old)
    if shift:
        np.testing.assert_allclose([old[0][:, -1].min(), x[:, -1].min(), x[:, -1].max()],
                                   [-1. + shift, -1., shift+tilt], rtol=0, atol=1e-10)
        if not (insulated or adiabatic):
            np.testing.assert_array_equal(mapped[np.abs(x[:, -1] + 1.) < 1e-10], 323.)
    if insulated:
        np.testing.assert_allclose(mapped, surface, rtol=0, atol=1e-10)
        expected += shift * old[2][0] * 1000. * (surface - 273.)
        assert np.max(base[3]) > surface + 1.
    elif adiabatic:
        inlet = basal_temperature * np.exp(ALPHA[1] * 10. / 1000. * (-x[:, -1] - reference_depth))
        specific = (1. - ALPHA[1] * (inlet - 273.)) * (inlet - 273.)
        expected += heat_below_floor(x, cells, np.full(len(cells), 3200.), 273. + specific, -1. + shift, tilt)
    elif shift < 0:
        removed = -shift
        expected -= 1000.*old[2][0]*50.*(removed - removed**2/2)
    elif bottom_material:
        inlet_density = 3200. * (1. - (ALPHA[1] if expanding else 0.) * 50.)
        expected += shift * inlet_density * 1000. * 50.
    elif shift > 0:
        expected += heat_below_floor(*base, floor=-1. + shift)
    if side_shift:
        np.testing.assert_allclose([old[0][:, 0].min(), old[0][:, 0].max(), x[:, 0].min(), x[:, 0].max()],
                                   [side_shift, 1. + side_shift, 0., 1.], rtol=0, atol=1e-10)
        np.testing.assert_array_equal(old[3], 273.)
        expected = side_shift * 1000. * old[2][0] * (inlet_temperature - 273.)
    np.testing.assert_allclose(heat(states['candidate'][1]), expected, rtol=1e-9, atol=0)
    if not side_shift:
        np.testing.assert_array_equal(mapped[np.abs(x[:, -1] - shift - tilt*x[:,0]) < 1e-10], surface)
    upper = inlet.max() if adiabatic else inlet_temperature if side_shift else old[3].max()
    assert old[3].min() - 1e-12 <= mapped.min() <= mapped.max() <= upper + 1e-12
    if case in ('uniform', 'affine'):
        exact = surface if case == 'uniform' else 273. - 50.*x[:, -1]
        np.testing.assert_allclose(mapped, exact, rtol=0, atol=1e-10)
    check_localized_profile(case, x, cells, old, mapped)
    result = dict(relative_existing_error=float(heat(base)/expected - 1.),
                  relative_heat_error=float(heat(states['candidate'][1])/expected - 1.),
                  max_temperature_correction_k=float(np.max(np.abs(mapped - base[3]))))
    if expanding:
        # The same corrected temperature weighted by the uncorrected densities: the
        # budget a correction would close if it kept the capacities fixed.
        fixed = heat((x, cells, base[2], mapped))/expected - 1.
        assert abs(fixed) > 1e3*abs(result['relative_heat_error'])
        result['relative_error_with_fixed_capacity'] = float(fixed)
    return result


def check_inlet_corner(exe, folder, dim):
    """The side inlet supplies its own fallback heat where it meets a prescribed floor."""
    dx, dz, dt = .035, .04, 1e-4
    bottom_t, bottom_h, old_h, rho, cp = 323., 3e-8, 2e-9, 2650., 1000.
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1')
    cfg['mesh'].update(zlength='1', resolution='.25', smallest_size='.01', largest_size='1',
                       min_quality='.01', remeshing_option='13', max_boundary_distortion='1e-9',
                       remesh_bottom_material='0')
    cfg['control'].update(gravity='0', fixed_dt=str(dt), has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false', damping_option='0')
    # Use the free floor of the linear conduction initial condition in both runs.
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false', temperature_option='5')
    cfg['mat'].update(alpha='[0]', rho0=f'[{rho}]', heat_capacity=f'[{cp}]',
                      radiogenic_heat_prod=f'[{bottom_h}]')
    for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{face}': '1', f'vbc_val_{face}': '0',
                          f'hbc_{face}': '0', f'stress_bc_{face}': '0'})
    cfg['bc'].update(vbc_val_x0=str(dx/dt), vbc_val_x1=str(dx/dt),
                     vbc_val_z0=str(dz/dt), vbc_val_z1=str(dz/dt))
    cfg['mesh']['remesh_bottom_temperature'] = repr(bottom_t)
    rejected = run_des(exe, folder, 'invalid-inlet', cfg, check=False)
    assert rejected.returncode == 11
    assert 'An inlet temperature requires conservative_temperature_remap' in rejected.stdout
    del cfg['mesh']['remesh_bottom_temperature']
    run_des(exe, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x = seed.read_field(0, 'coordinate')
    v = np.zeros_like(x)
    v[:, 0], v[:, -1] = dx/dt, dz/dt
    edit_checkpoint(folder/'seed.save.000000',
                    replace={'velocity': v, 'temperature': 273. - 50.*x[:, -1], 'radiogenic source': old_h})
    edit_checkpoint(folder/'seed.save.000000', replace={
        'bottom_temperature': bottom_t,
        'side_prof_node_temperature.x0': lambda t: np.linspace(278., 298., len(t)),
        'side_prof_elem_radiogenic_source.x0': lambda h: np.linspace(5e-9, 8e-9, len(h)),
    })
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')
    results = {}
    for mode in ('native', 'conservative'):
        cfg['sim']['modelname'] = mode
        active = str(mode == 'conservative').lower()
        cfg['mesh'].update(conservative_temperature_remap=active, conservative_radiogenic_remap=active)
        if mode == 'conservative':
            cfg['mesh']['remesh_bottom_temperature'] = repr(bottom_t)
        log = run_des(exe, folder, mode, cfg).stdout
        assert log.count('New mesh (MMG):') == 1
        model = Dynearthsol(str(folder/mode))
        assert model.ndims == dim
        before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
        assert before['time'] == after['time']
        if mode == 'native':
            old_x, old_t, source = (model.read_field(before['frame'], key) for key in
                                    ('coordinate', 'temperature', 'radiogenic source'))
            np.testing.assert_allclose(old_t, 273. - 50.*(old_x[:, -1] - dz), rtol=0, atol=1e-10)
            np.testing.assert_allclose(source, old_h, rtol=1e-12, atol=0)
        results[mode] = tuple(model.read_field(after['frame'], key) for key in
                              ('coordinate', 'connectivity', 'temperature', 'radiogenic source'))
    x, cells, t0, h0 = results['native']
    y, conn, t, h = results['conservative']
    np.testing.assert_array_equal(x, y)
    np.testing.assert_array_equal(cells, conn)
    volumes = simplex_volumes(x, cells)
    side = ((0, dx, -1),)
    floor = ((dim-1, -1.+dz, -1), (0, dx, 1))
    temperature = np.zeros_like(x)
    temperature[:, -1] = t0 - 273.
    sensible = (x, cells, np.full(len(cells), rho*cp), temperature)
    vs, _, side_heat = region_budget(sensible, side)
    vb, _, _ = region_budget(sensible, floor)
    _, side_power, _ = region_budget((x, cells, rho*h0, temperature), side)
    np.testing.assert_allclose([vs, vb, volumes.sum()], [dx*(1+dz), (1-dx)*dz, 1+dz], rtol=1e-10)
    retained = 1. - dx
    expected_heat = retained*rho*cp*25. + side_heat[-1] + vb*rho*cp*(bottom_t-273.)
    expected_power = side_power + rho*(vb*bottom_h + retained*old_h)
    heat = (volumes*rho*cp) @ (t[cells]-273.).mean(axis=1)
    power = (volumes*rho) @ h
    np.testing.assert_allclose([heat, power], [expected_heat, expected_power], rtol=1e-10, atol=0)
    return dict(relative_heat_error=float(heat/expected_heat - 1.),
                relative_radiogenic_error=float(power/expected_power - 1.))


def check_basal_locality(exe, folder, dim):
    depth, lift, dt = 8., .001, .001
    rho, cp = 2650., 1000.
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='0', max_time_in_yr='1')
    cfg['mesh'].update(xlength='2', ylength='2', zlength=str(depth), resolution='.4',
                       smallest_size='.05', largest_size='1', min_quality='.01',
                       remeshing_option='1', max_boundary_distortion='1e-9',
                       remesh_bottom_material='0', conservative_temperature_remap='true')
    cfg['control'].update(gravity='0', fixed_dt=str(dt), has_PT='false',
                          has_hydraulic_diffusion='false', has_thermal_diffusion='true')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false', temperature_option='5')
    cfg['mat'].update(alpha='[0]', therm_cond='[0]', rho0=f'[{rho}]', heat_capacity=f'[{cp}]')
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '1', f'vbc_val_{side}': '0', f'hbc_{side}': '0',
                          f'stress_bc_{side}': '0'})
    cfg['bc'].update(vbc_val_z0=str(lift/dt), vbc_val_z1=str(lift/dt),
                     surface_temperature='303', mantle_temperature='503')
    run_des(exe, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    velocity = np.zeros_like(seed.read_field(0, 'coordinate'))
    velocity[:, -1] = lift/dt
    edit_checkpoint(folder/'seed.save.000000', replace={'velocity': velocity})
    cfg['sim'].update(max_steps='1', is_restarting='true', restarting_from_modelname='seed',
                      restarting_from_frame='0')

    runs = []
    for inlet in (540., 590.):
        label = 'inlet-' + str(int(inlet))
        cfg['sim']['modelname'] = label
        cfg['mesh']['remesh_bottom_temperature'] = repr(inlet)
        log = run_des(exe, folder, label, cfg).stdout
        assert log.count('New mesh (MMG):') == 1, log
        model = Dynearthsol(str(folder/label))
        assert model.ndims == dim
        before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
        assert before['time'] == after['time']
        runs.append([tuple(model.read_field(row['frame'], key) for key in
                           ('coordinate', 'connectivity', 'density', 'temperature'))
                     for row in (before, after)])
    old, first = runs[0]
    _, second = runs[1]
    for a, b in zip(old, runs[1][0]):
        np.testing.assert_array_equal(a, b)
    for a, b in zip(first[:3], second[:3]):
        np.testing.assert_array_equal(a, b)

    x, cells = first[:2]
    old_floor = np.min(old[0][:, -1])
    basal = x[cells, -1].min(axis=1) < old_floor
    shallow = x[:, -1] > -depth/3
    _, changed = changed_cells(old, first)
    reached = np.zeros(len(x), dtype=bool)
    reached[cells[basal & changed]] = True
    while True:
        spread = cells[changed & reached[cells].any(axis=1)]
        count = reached.sum()
        reached[spread] = True
        if reached.sum() == count:
            break
    assert reached[shallow].any(), 'The same patch must reach the shallow mesh.'
    np.testing.assert_array_equal(first[3][shallow], second[3][shallow])
    added_volume = simplex_volumes(x,cells).sum() - simplex_volumes(*old[:2]).sum()
    expected_difference = 50.*added_volume*rho*cp
    actual_difference = (cell_heat(second) - cell_heat(first)).sum()
    np.testing.assert_allclose(actual_difference,expected_difference,rtol=1e-9)
    return dict(shallow_nodes=int(shallow.sum()), inlet_heat_difference=float(actual_difference))


def check_fixed_temperature_profile(exe, folder, dim, corner=False):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='0', max_time_in_yr='1')
    cfg['mesh'].update(remeshing_option='1', zlength='1', resolution='1', smallest_size='.25', largest_size='1',
                       min_quality='.01', max_boundary_distortion='1e-9', conservative_material_remap='true')
    cfg['control'].update(gravity='10', fixed_dt='.001', has_PT='false',
                          has_hydraulic_diffusion='false', has_thermal_diffusion='true')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false', temperature_option='4',
                     temperature_background='300', temperature_anomaly_amplitude='0',
                     mattype_option='1', layer_mattypes='[0,1]', mattype_layer_depths='[.5]')
    cfg['mat'].update(num_materials='2', alpha='[0, 3e-4]', heat_capacity='[1500, 1000]',
                      therm_cond='[0]', mattype_asthenosphere='1')
    for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{face}': '1', f'vbc_val_{face}': '0', f'tbc_{face}': '0',
                          f'hbc_{face}': '0', f'stress_bc_{face}': '0'})
    cfg['bc'].update(vbc_val_z0='.1', vbc_val_z1='.1', mantle_temperature='300', tbc_z0='1',
                     tbc_val_z0='300', tbc_reference_depth_z0='.75', tbc_adiabatic_z0='true')
    active_faces = 16  # z0
    if corner:
        active_faces |= 1  # x0
        cfg['ic']['mattype_layer_depths'] = '[.9]'
        cfg['bc'].update(tbc_x0='1', tbc_val_x0='300', tbc_reference_depth_x0='.75', tbc_adiabatic_x0='true')
    run_des(exe,folder,'seed',cfg)
    seed = Dynearthsol(str(folder/'seed'))
    velocity = np.zeros_like(seed.read_field(0,'coordinate'))
    velocity[:,-1] = .1
    edit_checkpoint(folder/'seed.save.000000',replace={'velocity':velocity})
    cfg['sim'].update(modelname='profile',max_steps='1',is_restarting='true',
                      restarting_from_modelname='seed',restarting_from_frame='0')
    run_des(exe,folder,'profile',cfg)
    model = Dynearthsol(str(folder/'profile'))
    assert model.ndims == dim
    frames = scan_frames(model.modelname)
    before, after = [row for row in frames if row['steps'] == 1][-2:]
    assert before['time'] == after['time']
    cfg['sim'].update(modelname='stationary',max_steps='2',restarting_from_modelname='profile',
                      restarting_from_frame=str(before['frame']))
    cfg['control']['has_moving_mesh'] = 'false'
    run_des(exe,folder,'stationary',cfg)
    stationary = Dynearthsol(str(folder/'stationary'))
    last = scan_frames(stationary.modelname)[-1]
    assert last['steps'] == 2
    errors = []
    mixed_boundary_cells = 0
    for result, row in ((model,frames[0]), (model,after), (stationary,last)):
        n = row['frame']
        flags = result.read_field(n,'bcflag').ravel() & active_faces
        boundary = flags != 0
        if corner:
            assert (flags == active_faces).any()
        x = result.read_field(n,'coordinate')
        cells = result.read_field(n,'connectivity')
        try:
            weights = result.read_field(n,'material volume fractions').reshape(-1, 2)
        except KeyError:  # Before the first material remap the solver uses marker counts.
            element = result.read_field(n,'markerset.elem').ravel()
            material = result.read_field(n,'markerset.mattype').ravel()
            weights = np.zeros((len(cells),2))
            np.add.at(weights,(element,material),1.)
            weights[~weights.any(axis=1),0] = 1.
        # Count facets once to exclude interior faces. Integrate the cell
        # gradients against the nodal shape functions on the prescribed faces.
        local = np.asarray(list(combinations(range(dim + 1), dim)))
        facets = cells[:,local].reshape(-1,dim)
        _, ids, counts = np.unique(np.sort(facets,axis=1), axis=0, return_inverse=True, return_counts=True)
        mask = (counts[ids] == 1) & (np.bitwise_and.reduce(flags[facets],axis=1) != 0)
        owners = np.repeat(np.arange(len(cells)), dim + 1)[mask]
        facets = facets[mask]
        edges = x[facets[:,1:]] - x[facets[:,:1]]
        measure = (np.linalg.norm(edges[:,0],axis=1) if dim == 2 else
                   np.linalg.norm(np.cross(edges[:,0],edges[:,1]),axis=1)/2.)
        mixed_boundary_cells = max(mixed_boundary_cells, int(np.count_nonzero((weights[owners] > 0.).all(axis=1))))
        # The boundary uses material volumes for expansion and masses for
        # specific heat, both evaluated at the prescribed reference temperature.
        volumes = weights[owners]
        fractions = volumes / volumes.sum(axis=1, keepdims=True)
        expansion = np.array([0., 3e-4])
        masses = fractions * (2650. * (1. - expansion * (300. - 273.)))
        specific_heat = (masses @ [1500., 1000.]) / masses.sum(axis=1)
        gradient = 10. * (fractions @ expansion) / specific_heat
        numerator, denominator = np.zeros(len(x)), np.zeros(len(x))
        for column in facets.T:
            np.add.at(numerator, column, measure*gradient)
            np.add.at(denominator, column, measure)
        assert (denominator[boundary] > 0.).all()
        expected = 300.*np.exp(-(numerator[boundary]/denominator[boundary])*(x[boundary,-1]+.75))
        t = result.read_field(n,'temperature').ravel()[boundary]
        np.testing.assert_allclose(t,expected,rtol=0,atol=1e-12)
        errors.append(float(np.max(np.abs(t-expected))))
    if corner:
        return dict(max_temperature_error_k=max(errors), mixed_boundary_cells=mixed_boundary_cells)
    cfg['sim'].update(modelname='initial-adiabat', max_steps='0', is_restarting='false')
    cfg['mesh']['conservative_material_remap'] = 'false'
    cfg['bc']['surface_temperature'] = '1000'
    cfg['ic'].update(temperature_option='3', radiogenic_heat_dome_width='1')
    cfg['mat']['therm_cond'] = '[3]'
    # Every marker becomes the asthenosphere, from mixed elements and from ones of material 0 only.
    for depth in ('.5', '1'):
        cfg['ic']['mattype_layer_depths'] = f'[{depth}]'
        run_des(exe,folder,'initial-adiabat',cfg)
        initial = Dynearthsol(str(folder/'initial-adiabat'))
        z = initial.read_field(0,'coordinate')[:,-1]
        expected = 300.*np.exp(-(3e-4*10./1000.)*(z+.75))
        initial_temperature = initial.read_field(0,'temperature').ravel()
        np.testing.assert_allclose(initial_temperature,expected,rtol=0,atol=1e-12)
    cfg['sim']['modelname'] = 'continental-adiabat'
    cfg['bc'].update(tbc_z0='0', tbc_adiabatic_z0='false')
    del cfg['bc']['tbc_reference_depth_z0']
    run_des(exe,folder,'continental-adiabat',cfg)
    continental = Dynearthsol(str(folder/'continental-adiabat'))
    z = continental.read_field(0,'coordinate')[:,-1]
    expected = 300.*np.exp(-10.*z*4e-8)
    np.testing.assert_allclose(continental.read_field(0,'temperature').ravel(),expected,rtol=0,atol=1e-12)
    return dict(max_temperature_error_k=max(errors), mixed_floor_cells=mixed_boundary_cells,
                initial_adiabat_error_k=float(np.max(np.abs(initial_temperature-expected))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    cases = ('uniform', 'affine', 'layers', 'expansion', 'contraction',
             'localized', 'local-repair', 'saturated-local-repair', 'side-heat', 'bottom-material',
             'legacy-insulated-expansion', 'insulated-expansion', 'adiabatic-bottom', 'tilted-adiabatic-bottom',
             'expanding-layers', 'expanding-expansion', 'expanding-bottom-material')
    results = {case: check_case(args.reference, args.candidate, args.output/case, args.ndims, case)
               for case in cases}
    for mixed in (False, True):
        case = 'dry-mixture' if mixed else 'dry-single'
        results[case] = check_dry_mass(args.candidate, args.output/case, args.ndims, mixed)
    results['local-mass'] = check_dry_mass(args.candidate, args.output/'local-mass', args.ndims, local=True)
    results['hydraulic-mass-correction-rejected'] = check_hydraulic_mass_correction_rejected(
        args.candidate, args.output/'hydraulic-mass-correction-rejected', args.ndims)
    results['inlet-corner'] = check_inlet_corner(args.candidate, args.output/'inlet-corner', args.ndims)
    results['basal-locality'] = check_basal_locality(args.candidate, args.output/'basal-locality', args.ndims)
    results['fixed-temperature-profile'] = check_fixed_temperature_profile(
        args.candidate, args.output/'fixed-temperature-profile', args.ndims)
    results['adiabatic-corner'] = check_fixed_temperature_profile(
        args.candidate, args.output/'adiabatic-corner', args.ndims, corner=True)
    print(json.dumps(results, indent=2, allow_nan=False))
