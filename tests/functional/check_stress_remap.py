#!/usr/bin/env python3
"""Check conservative stress remapping over successive accepted DES steps."""
import argparse
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import (edit_checkpoint, lumped_volumes, read_config, region_budget, run_des,
                            simplex_gradients, simplex_volumes)

RHO = 2600.
GRAVITY = 10.
DT = 4e-4
CONTACT = -.43
CASES = ('lithostat', 'elastic-contact', 'maxwell-contact', 'yield-affine', 'accelerating',
         'free-surface', 'elastic-high', 'all-free', 'fully-prescribed', 'uniform-pressure', 'platen', 'column',
         'hydraulic-yield', 'hydraulic-yield-unmixed')
ELASTIC_SHEAR = 80000.
COHESION = 17000.  # yield cases: zero friction angle, so the yield limit is a Mohr radius
YIELD_TOLERANCE = 1e-6  # the remapped stress's yield excess, a fraction of the shear strength


def seed_config(case, resolution):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1')
    cfg['mesh'].update(zlength='1', resolution=str(resolution), smallest_size=str(resolution),
                       largest_size='1', min_quality='.99')
    cfg['control'].update(gravity=str(GRAVITY), fixed_dt=str(DT), has_PT='false',
                          is_quasi_static='false', has_moving_mesh='false',
                          has_hydraulic_diffusion='false', has_thermal_diffusion='false',
                          damping_option='0')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false')
    cfg['mat'].update(alpha='[0]', rho0=f'[{RHO}]')
    for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{face}': '3', f'vbc_val_{face}': '0',
                          f'hbc_{face}': '0', f'stress_bc_{face}': '0'})
    if case == 'maxwell-contact':
        cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0, 1]',
                         mattype_layer_depths=json.dumps([-CONTACT]))
        cfg['mat'].update(rheology_type='maxwell', num_materials='2', shear_modulus='[1e7, 3e7]',
                          min_viscosity='2e4', max_viscosity='2e4')
        cfg['mesh']['conservative_material_remap'] = 'true'
        cfg['markers'] = {'markers_per_element': '16'}
    if case == 'free-surface':
        # Free top, free-slip sides and a fixed bottom: the force is matched on every free
        # component, the tangential ones on the sides included.
        for face in ('x0', 'x1', 'y0', 'y1'):
            cfg['bc'][f'vbc_{face}'] = '1'
        cfg['bc']['vbc_z1'] = '0'
    if case == 'all-free':
        for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
            cfg['bc'][f'vbc_{face}'] = '0'
        cfg['control']['gravity'] = '0'
    if case == 'elastic-high':
        cfg['mat'].update(rheology_type='elastic', cohesion0=f'[{COHESION:g}]',
                          cohesion1=f'[{COHESION:g}]', friction_angle0='[0]',
                          friction_angle1='[0]')
    if case in ('yield-affine', 'free-surface'):
        cfg['mat'].update(rheology_type='elasto-plastic', cohesion0=f'[{COHESION:g}]', cohesion1=f'[{COHESION:g}]',
                          friction_angle0='[0]', friction_angle1='[0]', max_tension='1e6')
    if case == 'hydraulic-yield':
        cfg['control'].update(has_hydraulic_diffusion='true', has_PT='false', gravity='0',
                              has_thermal_diffusion='false', has_poroelastic_pressure_feedback='false')
        cfg['ic'].update(porosity_by_mattype='[0.3]', pore_pressure_option='2',
                         pore_pressure_value='10000', weakzone_option='0')
        cfg['mat'].update(rheology_type='elasto-plastic', cohesion0=f'[{COHESION:g}]', cohesion1=f'[{COHESION:g}]',
                          friction_angle0='[30]', friction_angle1='[30]', max_tension='1e6',
                          hydraulic_perm='[0]', failure_pressure_coeff='[1]')
    return cfg


def seed_stress(x, cells, case):
    dim = x.shape[1]
    center = x[cells].mean(axis=1)
    stress = np.zeros((len(cells), dim*(dim+1)//2))
    stress[:, :dim] = (RHO*GRAVITY*center[:, -1])[:, None]
    if case == 'lithostat':
        return stress
    shear = 2 if dim == 2 else 4
    if case == 'hydraulic-yield':
        stress[:, shear] = 26000.
        return stress
    if case == 'elastic-high':
        stress[:, shear] = ELASTIC_SHEAR
        return stress
    if case == 'all-free':
        stress[:, :dim] = 0.
        stress[:, 0] = 20000.*center[:, 0]**2*center[:, -1]
        stress[:, shear] = 30000.*np.sin(5*center[:, 0] + 3*center[:, -1])
        return stress
    stress[:, shear] = 13000.
    if case == 'accelerating':
        stress[:, 0] += 15000.*(center[:, 0] - .5)
    elif case.endswith('contact'):
        volume = simplex_volumes(x, cells)
        planes = [(x.shape[1]-1, CONTACT, -1.)]
        zeros = np.zeros_like(x)
        for e in np.flatnonzero((x[cells, -1] < CONTACT).any(axis=1)):
            measure = region_budget((x, cells[e:e+1], [1.], zeros), planes)[0]
            stress[e, 0] -= 30000.*measure/volume[e]
        stress[:, 0] -= 2000.
    else:
        stress[:, 0] -= 2000. - 30000.*center[:, -1]
    return stress


def interior_nodes(x):
    return ((x > x.min(axis=0) + 1e-9) & (x < x.max(axis=0) - 1e-9)).all(axis=1)


def free_components(x, case):
    """The velocity components that the boundary conditions of the case leave free."""
    if case == 'all-free':
        return np.ones(x.shape, dtype=bool)
    if case != 'free-surface':
        return np.repeat(interior_nodes(x)[:, None], x.shape[1], axis=1)
    low, high = x <= x.min(axis=0) + 1e-9, x >= x.max(axis=0) - 1e-9
    free = np.ones(x.shape, dtype=bool)
    for d in range(x.shape[1] - 1):
        free[low[:, d] | high[:, d], d] = False
    free[low[:, -1]] = False
    return free


def stress_force(x, cells, volume, density, stress, gravity):
    dim = x.shape[1]
    tensor = np.zeros((len(cells), dim, dim))
    for d in range(dim):
        tensor[:, d, d] = stress[:, d]
    shear = ((0, 1),) if dim == 2 else ((0, 1), (0, 2), (1, 2))
    for d, (a, b) in enumerate(shear, start=dim):
        tensor[:, a, b] = tensor[:, b, a] = stress[:, d]
    local = simplex_gradients(x, cells) @ tensor
    local[:, :, -1] += density[:, None] * gravity / (dim + 1)
    force = np.zeros_like(x)
    np.add.at(force, cells, -volume[:, None, None] * local)
    return force


def locate(x, cells, points):
    """Find the enclosing simplex and P1 coordinates on the actual DES mesh, and mark the points
    whose DES value depends on its search order: those outside every old cell by less than
    1e-10 in barycentric coordinates but more than its inside tolerance (1e-12 in 2D, 5e-11 in
    3D) take either the extrapolated cell value or the nearest old node's value."""
    vertices = x[cells]
    gradients = np.linalg.inv(vertices[:, 1:] - vertices[:, :1])
    count = min(16, len(cells))
    tree = cKDTree(vertices.mean(axis=1))
    unresolved = np.arange(len(points))
    found = np.empty(len(points), dtype=int)
    weights = np.empty((len(points), cells.shape[1]))
    strict = 1e-12 if x.shape[1] == 2 else 5e-11
    while len(unresolved):
        candidates = tree.query(points[unresolved], k=list(range(1, count+1)))[1]
        displacement = points[unresolved, None, :] - vertices[candidates, 0]
        coordinates = np.einsum('pki,pkij->pkj', displacement, gradients[candidates])
        barycentric = np.concatenate((1. - coordinates.sum(axis=-1, keepdims=True), coordinates), axis=-1)
        inside = (barycentric > -1e-10).all(axis=-1)
        ok = inside.any(axis=1)
        r = np.flatnonzero(ok)
        j = inside[ok].argmax(axis=1)
        found[unresolved[ok]] = candidates[r, j]
        weights[unresolved[ok]] = barycentric[r, j]
        unresolved = unresolved[~ok]
        if count == len(cells) and len(unresolved):
            # As DES does, a point outside the old mesh takes its nearest old node's value.
            nearest = cKDTree(x).query(points[unresolved])[1]
            found[unresolved] = [np.flatnonzero((cells == n).any(axis=1))[0] for n in nearest]
            weights[unresolved] = cells[found[unresolved]] == nearest[:, None]
            break
        count = min(4*count, len(cells))
    ambiguous = (weights < -strict).any(axis=1)
    return found, weights, ambiguous


def cell_keys(x, cells):
    # A cell's vertices, rounded to 1e-9 m and sorted.
    return [tuple(sorted(map(tuple, np.round(x[c], 9)))) for c in cells]


def rms(vector):
    return float(np.sqrt(np.mean(np.sum(vector**2, axis=-1))))


def state(model, row):
    names = ('coordinate', 'connectivity', 'density', 'stress', 'force', 'velocity',
             'plastic strain', 'plastic strain-rate')
    fields = [model.read_field(row['frame'], name) for name in names]
    assert all(np.isfinite(field).all() for field in fields), (model.modelname, row)
    return fields


def shear_excess(stress, dim):
    """Largest Mohr radius over the cohesion, less one: the yield excess with zero friction."""
    if dim == 2:
        radius = np.hypot(.5*(stress[:, 0] - stress[:, 1]), stress[:, 2])
    else:
        tensor = np.zeros((len(stress), 3, 3))
        for k, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
            tensor[:, i, j] = tensor[:, j, i] = stress[:, k]
        principal = np.linalg.eigvalsh(tensor)
        radius = .5*(principal[:, -1] - principal[:, 0])
    return float(np.max(radius/COHESION - 1.))


def hydraulic_yield_margins(model, row, dim):
    """Return Mohr-Coulomb and tension margins with the remapped pore pressure."""
    stress = model.read_field(row['frame'], 'stress')
    cells = model.read_field(row['frame'], 'connectivity')
    pressure = model.read_field(row['frame'], 'pore pressure')[cells].mean(axis=1)
    if dim == 2:
        tensor = np.zeros((len(stress), 2, 2))
        tensor[:, 0, 0], tensor[:, 1, 1] = stress[:, 0], stress[:, 1]
        tensor[:, 0, 1] = tensor[:, 1, 0] = stress[:, 2]
    else:
        tensor = np.zeros((len(stress), 3, 3))
        tensor[:, 0, 0], tensor[:, 1, 1], tensor[:, 2, 2] = stress[:, 0], stress[:, 1], stress[:, 2]
        tensor[:, 0, 1] = tensor[:, 1, 0] = stress[:, 3]
        tensor[:, 0, 2] = tensor[:, 2, 0] = stress[:, 4]
        tensor[:, 1, 2] = tensor[:, 2, 1] = stress[:, 5]
    principal = np.linalg.eigvalsh(tensor)
    anphi = (1 + np.sin(np.deg2rad(30.))) / (1 - np.sin(np.deg2rad(30.)))
    amc = 2*COHESION*np.sqrt(anphi)
    ten_max = min(1e6, COHESION/np.tan(np.deg2rad(30.)))
    shear = principal[:, 0] - anphi*principal[:, -1] + amc - (anphi - 1)*pressure
    tension = principal[:, -1] - ten_max + pressure
    return shear, tension, pressure


def geometry(x, cells):
    order = np.lexsort(x.T)
    numbers = np.argsort(order)
    mapped = np.sort(numbers[cells], axis=1)
    return x[order], mapped[np.lexsort(mapped.T)]


def measures(fields, samples=None, gravity=GRAVITY):
    x, cells, density, stress, _, velocity, plastic, delta = fields
    volume = simplex_volumes(x, cells)
    mass = lumped_volumes(x, cells, density*volume)
    inside = interior_nodes(x)
    assert inside.any()
    force = stress_force(x, cells, volume, density, stress, gravity)
    cell_velocity = velocity[cells]
    speed_p1 = np.sum(cell_velocity**2, axis=(1, 2)) + np.sum(cell_velocity.sum(axis=1)**2, axis=1)
    speed_p1 /= cells.shape[1]*(cells.shape[1]+1)
    centered = stress.copy()
    centered[:, :x.shape[1]] -= (RHO*gravity*x[cells, -1].mean(axis=1))[:, None]
    yielded_now = delta.ravel() > 1e-12
    yielded_ever = plastic.ravel() > 1e-12
    values = {
        'nnode': len(x), 'nelem': len(cells),
        'force_rms': rms(force[inside]),
        'acceleration_rms_m_s2': rms(force[inside] / mass[inside, None]),
        'velocity_rms_m_s': float(np.sqrt(volume @ speed_p1 / volume.sum())),
        'yielding_fraction': float(volume[yielded_now].sum() / volume.sum()),
        'yielded_fraction': float(volume[yielded_ever].sum() / volume.sum()),
        'plastic_strain_mean': float(volume @ plastic.ravel() / volume.sum()),
        'centered_stress_integral': (volume @ centered).tolist(),
        'centered_stress_scale': float(max(volume @ np.linalg.norm(centered, axis=1),
                                           RHO*gravity*volume.sum())),
    }
    mask = None if samples is None else yielded_ever[locate(x, cells, samples)[0]]
    return values, mass, force, mask


def check_yield_transfer(model, before, old, new, dim, shear, tension, tolerance, step, held, unmixed):
    """Check rebuilt cells against yield and untouched cells against their incoming state."""
    if step == 1:
        # The seeded overload must reach shear yield. Later steps can unload.
        assert abs(shear).min() <= tolerance, (step, abs(shear).min())
    elif held:
        assert np.minimum(abs(shear), abs(tension)).min() <= tolerance, (step, held)
    if not unmixed and step > 1:
        # Mixed stress averaging follows return mapping. Only a retained,
        # unchanged stress may carry an excess into the next step.
        prior_shear, prior_tension, _ = hydraulic_yield_margins(model, before, dim)
        donors = {key: i for i, key in enumerate(cell_keys(*old[:2]))}
        donor = np.array([donors.get(key, -1) for key in cell_keys(*new[:2])])
        unchanged = (donor >= 0) & np.all(abs(new[3] - old[3][donor]) <= tolerance, axis=1)
        shear = shear - np.where(unchanged, np.minimum(prior_shear[donor], 0.), 0.)
        tension = tension - np.where(unchanged, np.maximum(prior_tension[donor], 0.), 0.)
    assert shear.min() >= -tolerance, (step, shear.min(), tolerance)
    assert tension.max() <= tolerance, (step, tension.max(), tolerance)


def compare(exe, reference, folder, dim, case, resolution, steps):
    unmixed = case == 'hydraulic-yield-unmixed'
    if unmixed:
        case = 'hydraulic-yield'
    cfg = seed_config(case, resolution)
    if case == 'hydraulic-yield':
        cfg['control']['is_using_mixed_stress'] = 'false' if unmixed else 'true'
    gravity = float(cfg['control']['gravity'])
    run_des(reference, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x, cells = (seed.read_field(1, key) for key in ('coordinate', 'connectivity'))
    edit_checkpoint(folder/'seed.save.000001',
                    replace={'stress': seed_stress(x, cells, case), 'velocity': np.zeros_like(x)})
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='1', max_steps=str(steps))
    points = None
    if case == 'yield-affine':
        count = 64 if dim == 2 else 24
        axes = [(np.arange(count)+.5)/count] * (dim-1) + [(np.arange(count)+.5)/count - 1.]
        points = np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, dim)
    output, masks = {}, {}
    initial = None

    for mode in ('control', 'native', 'conservative'):
        cfg['sim']['modelname'] = mode
        cfg['control']['has_moving_mesh'] = 'false' if mode == 'control' else 'true'
        if mode == 'conservative':
            cfg['mesh']['force_balanced_stress_remap'] = 'true'
        log = run_des(exe if mode == 'conservative' else reference, folder, mode, cfg, timeout=300).stdout
        remesh_logs = log.split('Remeshing finished.')[:-1]
        assert len(remesh_logs) == (0 if mode == 'control' else steps), (mode, len(remesh_logs))
        assert 'not converged' not in log, mode
        reports = []
        for remesh_log in remesh_logs:
            summary = re.findall(r'Stress remap \(.*removed rigid-mode RMS ([^,]+), .* (\d+) cells held at them',
                                 remesh_log)
            patch = re.findall(r'Stress remap cells: (\d+) rebuilt.*patches with (\d+) free nodes', remesh_log)
            assert len(summary) == len(patch) <= (1 if mode == 'conservative' else 0), (mode, remesh_log)
            if summary:
                (rigid_rms, held), (rebuilt, free_nodes) = summary[0], patch[0]
                assert int(rebuilt) > 0
                reports.append((int(held), int(rebuilt), float(rigid_rms), int(free_nodes)))
            else:
                reports.append((0, 0, 0., 0))
        model = Dynearthsol(str(folder/mode))
        assert model.ndims == dim
        rows = scan_frames(model.modelname)
        series = []
        for step in range(1, steps+1):
            frames = [row for row in rows if row['steps'] == step]
            assert len(frames) >= (1 if mode == 'control' else 2), (mode, step, frames)
            before = frames[-1] if mode == 'control' else frames[-2]
            after = frames[-1]
            assert before['time'] == after['time']
            np.testing.assert_allclose(before['time'], step*DT, rtol=0., atol=1e-12)
            old = state(model, before)
            if step == 1:
                if initial is None:
                    initial = old
                else:
                    for calc, ref in zip(old[:4], initial[:4]):
                        np.testing.assert_array_equal(calc, ref)
            new = old if mode == 'control' else state(model, after)
            pre, old_mass, old_force, mask = measures(old, points, gravity)
            post, mass, force, _ = (pre, old_mass, old_force, None) if mode == 'control' else measures(new, gravity=gravity)
            if mode != 'control':
                np.testing.assert_allclose(force[interior_nodes(new[0])], new[4][interior_nodes(new[0])],
                                           rtol=1e-7, atol=1e-7)
            changed = mode != 'control' and any(
                not np.array_equal(a, b) for a, b in zip(geometry(*old[:2]), geometry(*new[:2]))
            )
            delta = np.subtract(post['centered_stress_integral'], pre['centered_stress_integral'])
            rel_integral_error = float(np.linalg.norm(delta) / pre['centered_stress_scale'])
            entry = {'step': step, 'time_s': before['time'], 'mesh_changed': changed,
                     'pre': pre, 'post': post, 'relative_stress_integral_error': rel_integral_error}
            if mode == 'conservative':
                held, rebuilt, rigid_rms, free_nodes = reports[step-1]
                if not rebuilt:
                    assert set(cell_keys(*old[:2])) == set(cell_keys(*new[:2])), (step, case)
                # The overlap mean keeps the stress integral. Where the remesh rebuilt every cell
                # or none, so does the force match if every boundary component is prescribed;
                # cells held at the yield limits change it. A patch of rebuilt cells among kept
                # cells changes it by the first moment of the force target it matches.
                entry['cells_at_yield'] = held
                entry['rebuilt_cells'] = rebuilt
                whole = rebuilt in (0, len(new[1]))
                if whole and held == 0 and case not in ('free-surface', 'all-free'):
                    assert rel_integral_error < 1e-9, (step, rel_integral_error)
                if case in ('yield-affine', 'free-surface'):
                    excess = shear_excess(new[3], dim)
                    assert excess <= YIELD_TOLERANCE, (step, excess)
                    entry['yield_excess'] = excess
                elif case == 'hydraulic-yield':
                    shear, tension, pressure = hydraulic_yield_margins(model, after, dim)
                    tolerance = 1e-6*max(2*COHESION*np.sqrt(3), float(np.max(np.abs(pressure))), 1.)
                    assert np.min(pressure) > 0., float(np.min(pressure))
                    check_yield_transfer(model, before, old, new, dim, shear, tension, tolerance,
                                         step, held, unmixed)
                    entry.update(min_hydraulic_shear_margin_pa=float(np.min(shear)),
                                 max_hydraulic_tension_margin_pa=float(np.max(tension)),
                                 min_pore_pressure_pa=float(np.min(pressure)))
                else:
                    assert held == 0, (case, step, held)
                free = free_components(new[0], case)
                matched = free.any(axis=1)
                src, w, ambiguous = locate(old[0], old[1], new[0][matched])
                # A prescribed component takes the nearest fully free node's acceleration.
                old_free = free_components(old[0], case)
                full = old_free.all(axis=1)
                acceleration = old_force / old_mass[:, None]
                nearest = cKDTree(old[0][full]).query(old[0])[1]
                acceleration = np.where(old_free, acceleration, acceleration[full][nearest])
                target = mass[matched, None] * np.einsum('pi,pid->pd', w, acceleration[old[1][src]])
                if case == 'all-free' and whole:
                    # Independent least-squares removal of the resultant and torque.
                    x = new[0] - new[0].mean(axis=0)
                    motions = [np.broadcast_to(axis, x.shape).ravel() for axis in np.eye(dim)]
                    for i in range(dim):
                        for j in range(i+1, dim):
                            rotation = np.zeros_like(x)
                            rotation[:, i], rotation[:, j] = -x[:, j], x[:, i]
                            motions.append(rotation.ravel())
                    motions = np.column_stack(motions)
                    removed = motions @ np.linalg.lstsq(motions, target.ravel(), rcond=None)[0]
                    target -= removed.reshape(target.shape)
                    entry['removed_rigid_force_rms'] = rms(removed.reshape(target.shape))
                if case == 'elastic-high':
                    np.testing.assert_allclose(new[3][:, 2 if dim == 2 else 4],
                                               ELASTIC_SHEAR, rtol=1e-9, atol=1e-7)
                # A free surface that MMG moves can leave a node just outside the old mesh.
                checked = free[matched] & ~ambiguous[:, None]
                assert ambiguous.sum() <= max(1, .02*matched.sum()), (step, ambiguous.sum())
                force_error = rms(np.where(checked, force[matched] - target, 0.))
                tolerance = 1e-7 + 1e-8*rms(target)
                if whole:
                    assert force_error < tolerance, (step, force_error)
                else:
                    # A patch of rebuilt cells among kept cells cannot change the resultant and
                    # moment of its nodal forces: the force target's part along the patch's rigid
                    # motions stays unmatched, and the remap reports it as an RMS over the
                    # patches' free nodes. The printed value carries six significant digits.
                    reported = rigid_rms*np.sqrt(free_nodes)
                    assert force_error*np.sqrt(len(target)) <= (1 + 1e-5)*reported + tolerance*np.sqrt(len(target)), \
                        (step, force_error*np.sqrt(len(target)), reported)
                    entry['reported_rigid_force_rms'] = rigid_rms
                entry['nodes_outside_old_mesh'] = int(ambiguous.sum())
                if case == 'accelerating' and step == 1:
                    expected = np.zeros_like(target)
                    expected[:, 0] = 15000. / RHO
                    np.testing.assert_allclose(target/mass[matched, None], expected, rtol=1e-9, atol=1e-9)
                entry.update(target_force_rms=rms(target), target_force_error_rms=force_error)
            if case == 'lithostat':
                assert post['force_rms'] < 1e-7 and post['velocity_rms_m_s'] < 1e-12
            if points is not None:
                masks[mode, step] = mask
            series.append(entry)
        if mode != 'control':
            assert any(row['mesh_changed'] for row in series), mode
        output[mode] = series

    if points is not None:
        for row in output['conservative']:
            step = row['step']
            mask = masks['conservative', step]
            for other in ('native', 'control'):
                reference_mask = masks[other, step]
                union = (mask | reference_mask).sum()
                row[f'yielded_region_jaccard_vs_{other}'] = float((mask & reference_mask).sum()/union) if union else 1.
        assert output['control'][-1]['pre']['yielded_fraction'] > 0.
    if case == 'free-surface':
        assert any(row['cells_at_yield'] for row in output['conservative']), output['conservative']
    if case == 'all-free':
        assert max(row.get('removed_rigid_force_rms', 0.) for row in output['conservative']) > 1e-3
    if case == 'accelerating':
        assert output['conservative'][-1]['pre']['velocity_rms_m_s'] > .5*output['control'][-1]['pre']['velocity_rms_m_s']
        assert output['conservative'][0]['target_force_rms'] > 1.
    return output


def check_fully_prescribed(exe, reference, folder, dim):
    # A one-cell-tall regular mesh keeps every node on the prescribed boundary
    # during remeshing. Put the trial stress in a checkpoint immediately before
    # the remesh so the physical timestep's plasticity does not project it first.
    cfg = seed_config('yield-affine', 1.)
    cfg['mesh'].update(meshing_elem_shape='1', xlength='3')
    cfg['control']['gravity'] = '0'
    run_des(reference, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    coord, cells = (seed.read_field(1, key) for key in ('coordinate', 'connectivity'))
    assert not interior_nodes(coord).any()
    high_shear = seed_stress(coord, cells, 'elastic-high')
    # Shear the nodes between the end walls along x, within the top and bottom walls they lie
    # on, so that the lattice's cells turn thin and the remesh rebuilds them.
    x, depth = coord[:, 0], coord[:, -1]
    inner = (x > x.min() + 1e-9) & (x < x.max() - 1e-9)
    assert inner.any()
    shear = .4 * np.diff(np.unique(np.round(x, 9))).min() * np.where(depth > depth.mean(), 1., -1.)

    def shift(points):
        points[inner, 0] += shear[inner]
        return points
    edit_checkpoint(folder/'seed.save.000001', replace={'stress': high_shear, 'coordinate': shift})
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mesh']['force_balanced_stress_remap'] = 'true'
    cfg['sim'].update(modelname='prescribed', max_steps='2', is_restarting='yes',
                      restarting_from_modelname='seed', restarting_from_frame='1')
    log = run_des(exe, folder, 'prescribed', cfg).stdout
    assert 'Stress remap (0 Newton steps, 0 CG iterations)' in log
    assert re.search(r'Stress remap cells: [1-9]\d* rebuilt', log), log
    model = Dynearthsol(str(folder/'prescribed'))
    assert model.ndims == dim
    before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
    assert before['time'] == after['time']
    x = model.read_field(after['frame'], 'coordinate')
    assert not interior_nodes(x).any()
    # The remap projects the cells it rebuilt; a kept cell keeps its stress.
    old_keys = {key: e for e, key in enumerate(cell_keys(model.read_field(before['frame'], 'coordinate'),
                                                         model.read_field(before['frame'], 'connectivity')))}
    donor = np.array([old_keys.get(key, -1) for key in
                      cell_keys(x, model.read_field(after['frame'], 'connectivity'))])
    rebuilt = donor < 0
    assert rebuilt.any()
    pre_stress = model.read_field(before['frame'], 'stress')
    post_stress = model.read_field(after['frame'], 'stress')
    np.testing.assert_allclose(post_stress[~rebuilt], pre_stress[donor[~rebuilt]], rtol=1e-12, atol=1e-6)
    pre_excess = shear_excess(pre_stress, dim)
    post_excess = shear_excess(post_stress[rebuilt], dim)
    assert pre_excess > 1., pre_excess
    assert abs(post_excess) <= YIELD_TOLERANCE, post_excess
    return dict(pre_yield_excess=pre_excess, post_yield_excess=post_excess, rebuilt_cells=int(rebuilt.sum()))


def check_column(exe, reference, folder, dim):
    """Use an analytic column to check the sign and integral of the reference load."""
    report = {}
    for label, slope in [('constant', 0.), ('linear', .1*RHO)]:
        cfg = seed_config('lithostat', .22)
        cfg['control'].update(hydrostatic_density=json.dumps([RHO, RHO+slope] if slope else [RHO]),
                              ref_pressure_option='0')
        cfg['sim']['modelname'] = label
        run_des(exe, folder, label, cfg)
        model = Dynearthsol(str(folder/label))
        assert model.ndims == dim
        x, cells, stress = (model.read_field(0, k) for k in ('coordinate', 'connectivity', 'stress'))
        depth = -x[cells, -1].mean(axis=1)
        pressure = GRAVITY*depth*(RHO + .5*slope*depth)
        np.testing.assert_allclose(stress[:, :dim], np.broadcast_to(-pressure[:, None], (len(cells),dim)),
                                   rtol=1e-11, atol=1e-10)
        if slope == 0.:
            velocity = model.read_field(1, 'velocity')
            np.testing.assert_allclose(velocity, 0., atol=1e-11, rtol=0.)
        report[label] = float(np.max(abs(stress[:, 0]+pressure)))
    # A uniform column has zero perturbation both before and after remeshing.
    # Projecting the perturbation must not hide an unbalanced reference load.
    for project in (False, True):
        label = 'column-project' if project else 'column-remap'
        cfg = seed_config('lithostat', .22)
        cfg['control'].update(hydrostatic_density=json.dumps([RHO]), ref_pressure_option='0',
                              has_moving_mesh='true')
        cfg['mesh']['force_balanced_stress_remap'] = str(project)
        cfg['sim'].update(modelname=label, max_steps='2')
        log = run_des(exe, folder, label, cfg).stdout
        assert 'Remeshing finished.' in log
        model = Dynearthsol(str(folder/label))
        error = 0.
        for frame in model.frames:
            x, cells, stress = (model.read_field(frame, k) for k in ('coordinate', 'connectivity', 'stress'))
            reference_stress = RHO * GRAVITY * x[cells, -1].mean(axis=1)
            error = max(error, float(np.max(abs(stress[:, :dim]-reference_stress[:, None]))))
            np.testing.assert_allclose(stress[:, dim:], 0., atol=1.e-9, rtol=0.)
            np.testing.assert_allclose(model.read_field(frame,'velocity'), 0., atol=1.e-11, rtol=0.)
        assert error < 1.e-10*RHO*GRAVITY, (label, error)
        report[label] = error
    return report


def check_uniform_pressure(exe, reference, folder, dim):
    # Constant pressure is in equilibrium with zero gravity and a fixed wall.
    # Individual cell loads still set the accuracy of force cancellation.
    cfg = seed_config('elastic-high', .21)
    cfg['control']['gravity'] = '0'
    run_des(reference, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    stress = np.zeros_like(seed.read_field(1, 'stress'))
    pressure = 7.23e8
    stress[:, :dim] = -pressure
    edit_checkpoint(folder/'seed.save.000001', replace={'stress': stress})
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mesh']['force_balanced_stress_remap'] = 'true'
    cfg['sim'].update(modelname='pressure', max_steps='2', is_restarting='yes',
                      restarting_from_modelname='seed', restarting_from_frame='1')
    run_des(exe, folder, 'pressure', cfg)
    model = Dynearthsol(str(folder/'pressure'))
    assert model.ndims == dim
    before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
    assert before['time'] == after['time']
    frame = after['frame']
    x, cells, sigma = (model.read_field(frame, key) for key in
                       ('coordinate', 'connectivity', 'stress'))
    free = interior_nodes(x)
    assert free.any()
    np.testing.assert_allclose(sigma[:, :dim], -pressure, rtol=1e-12, atol=0)
    np.testing.assert_allclose(sigma[:, dim:], 0, rtol=0, atol=1e-12*pressure)
    force = stress_force(x, cells, simplex_volumes(x, cells), np.zeros(len(cells)), sigma, 0.)
    force_ratio = np.max(np.abs(force[free])) / (pressure * np.ptp(x, axis=0).max()**(dim - 1))
    assert force_ratio < 1e-12, force_ratio
    return dict(max_free_force_ratio=float(force_ratio))


def check_rigid_platen(exe, reference, folder, dim):
    # All components are free, with one shared vertical motion at the top.
    cfg = seed_config('all-free', .25)
    cfg['bc']['vbc_z1'] = '8'
    run_des(reference, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x, cells = (seed.read_field(1, key) for key in ('coordinate', 'connectivity'))
    edit_checkpoint(folder/'seed.save.000001',
                    replace={'stress': seed_stress(x, cells, 'all-free'), 'velocity': np.zeros_like(x)})
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mesh']['force_balanced_stress_remap'] = 'true'
    cfg['sim'].update(modelname='platen', max_steps='2', is_restarting='yes',
                      restarting_from_modelname='seed', restarting_from_frame='1')
    log = run_des(exe, folder, 'platen', cfg).stdout
    assert 'Stress remap (' in log
    model = Dynearthsol(str(folder/'platen'))
    assert model.ndims == dim
    before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
    assert before['time'] == after['time']

    def nodal_load(row):
        x, cells, density, stress = state(model, row)[:4]
        volume = simplex_volumes(x, cells)
        mass = lumped_volumes(x, cells, density * volume)
        force = stress_force(x, cells, volume, density, stress, 0.)
        top = np.isclose(x[:, -1], x[:, -1].max(), atol=1e-11, rtol=0.)
        assert top.sum() > 1
        return x, cells, mass, force, top

    x, cells, mass, force, top = nodal_load(before)
    acceleration = force / mass[:, None]
    acceleration[top, -1] = force[top, -1].sum() / mass[top].sum()
    y, _, new_mass, new_force, new_top = nodal_load(after)
    src, weights, ambiguous = locate(x, cells, y)
    assert not ambiguous.any()
    target = new_mass[:, None] * np.einsum('pi,pid->pd', weights, acceleration[cells[src]])
    # The sum of the vertical top forces does work on the shared platen motion.
    target[new_top, -1] = target[new_top, -1].mean()
    new_force[new_top, -1] = new_force[new_top, -1].mean()
    # Translations and, in 3D, rotation about the vertical axis are the rigid
    # motions with a common vertical displacement at every top node.
    motions = [np.broadcast_to(axis, y.shape).ravel() for axis in np.eye(dim)]
    if dim == 3:
        xy = y[:, :2] - y[:, :2].mean(axis=0)
        rotation = np.zeros_like(y)
        rotation[:, 0], rotation[:, 1] = -xy[:, 1], xy[:, 0]
        motions.append(rotation.ravel())
    motions = np.column_stack(motions)
    removed = (motions @ np.linalg.lstsq(motions, target.ravel(), rcond=None)[0]).reshape(y.shape)
    target -= removed
    error = rms(new_force - target)
    assert error < 1e-7 + 1e-8*rms(target), error
    # On a fixed mesh, compute the common initial velocity and the next
    # impulse independently, with a nonuniform top load across partitions.
    cfg['control'].update(has_moving_mesh='false', is_using_mixed_stress='false')
    cfg['sim']['modelname'] = 'motion'
    cfg['mesh']['force_balanced_stress_remap'] = 'false'
    initial = np.zeros_like(x)
    initial[top, -1] = x[top, 0]**2
    v0 = np.average(initial[top, -1], weights=mass[top])
    initial[~top, -1] = v0  # rigid translation after the initial projection
    stress = seed_stress(x, cells, 'all-free')
    stress[:, dim-1] = 10000.*(1. + x[cells, 0].mean(axis=1))
    edit_checkpoint(folder/'seed.save.000001', replace={'velocity': initial, 'stress': stress})
    run_des(exe, folder, 'motion', cfg)
    motion = Dynearthsol(str(folder/'motion'))
    # Use the loading stress before the objective rotation at the end of the step.
    load = stress_force(x, cells, simplex_volumes(x, cells), np.full(len(cells), RHO), stress, 0.)
    v1 = v0 + DT * load[top, -1].sum()/mass[top].sum()
    for frame, expected in ((1, v0), (2, v1)):
        actual = motion.read_field(frame, 'velocity')[top, -1]
        assert np.ptp(actual) == 0.
        np.testing.assert_allclose(actual, expected, rtol=1.e-11, atol=1.e-13)
    return dict(target_force_rms=rms(target), target_force_error_rms=error)


def check_startup_boundary(exe, folder):
    cfg = read_config(ROOT/'tests/functional/pt_oblique_restart.cfg')
    cfg['mesh'].update(force_balanced_stress_remap='true',
                       poly_filename=str(ROOT/'tests/functional/pt_oblique_restart.poly'))
    cfg['control'].update(has_PT='false', has_moving_mesh='false')
    cfg['sim']['max_steps'] = '0'
    process = run_des(exe, folder, 'oblique', cfg, check=False)
    assert process.returncode == 11, process.stdout
    assert 'requires fully prescribed velocities on angled boundaries' in process.stdout
    return dict(exit_code=process.returncode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('reference', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, required=True, choices=(2, 3))
    parser.add_argument('--case', choices=(*CASES, 'startup-boundary'), required=True)
    parser.add_argument('--resolution', type=float, default=.25)
    parser.add_argument('--steps', type=int, default=9)
    args = parser.parse_args()
    if args.case == 'startup-boundary':
        assert args.ndims == 2
        print(json.dumps(check_startup_boundary(args.exe, args.output.resolve())))
        return
    standalone_checks = {'column': check_column,
                         'fully-prescribed': check_fully_prescribed,
                         'uniform-pressure': check_uniform_pressure,
                         'platen': check_rigid_platen}
    if args.case in standalone_checks:
        report = standalone_checks[args.case](args.exe, args.reference, args.output.resolve(), args.ndims)
        (args.output/'results.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
        print(json.dumps(report, allow_nan=False))
        return
    report = compare(args.exe, args.reference, args.output.resolve(), args.ndims,
                     args.case, args.resolution, args.steps)
    (args.output/'results.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    for mode, series in report.items():
        print(mode, 'mesh changes', sum(row['mesh_changed'] for row in series),
              'max post-remesh force RMS', max(row['post']['force_rms'] for row in series),
              'end velocity RMS', series[-1]['pre']['velocity_rms_m_s'])


if __name__ == '__main__':
    main()
