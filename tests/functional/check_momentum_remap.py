#!/usr/bin/env python3
"""Check physical linear momentum at same-time MMG frames."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import ConvexHull, QhullError

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import edit_checkpoint, read_config, run_des, simplex_volumes


def state(model, frame):
    x, cells, density, velocity = (model.read_field(frame, key) for key in
                                   ('coordinate', 'connectivity', 'density', 'velocity'))
    return x, cells, density, velocity


def budget(record):
    x, cells, density, velocity = record
    volume = simplex_volumes(x, cells)
    mass = volume*density
    return (float(mass.sum()), mass @ velocity[cells].mean(axis=1),
            float(mass @ np.linalg.norm(velocity[cells], axis=2).mean(axis=1)))


def clip(vertices, axis, limit, sign):
    distance = sign * (vertices[:, axis] - limit)
    if np.all(distance >= 0.):
        return vertices
    if not np.any(distance > 0.):
        return vertices[:0]
    kept = list(vertices[distance >= 0.])
    for i, j in combinations(range(len(vertices)), 2):
        if min(distance[i], distance[j]) < 0. < max(distance[i], distance[j]):
            weight = distance[i] / (distance[i] - distance[j])
            crossing = vertices[i] + weight*(vertices[j] - vertices[i])
            crossing[axis] = limit
            kept.append(crossing)
    vertices = np.unique(kept, axis=0)
    return vertices[ConvexHull(vertices).vertices]


def region_budget(record, planes, inlet_density=None):
    """Independently integrate a P1 velocity on the axis-clipped simplex hull."""
    x, cells, density, velocity = record
    density = density if inlet_density is None else np.broadcast_to(inlet_density, density.shape)
    total_mass = 0.
    total_volume = 0.
    momentum = np.zeros(x.shape[1])
    for cell, rho in zip(cells, density):
        points = x[cell]
        vertices = points
        for plane in planes:
            vertices = clip(vertices, *plane)
            if not len(vertices):
                break
        if not len(vertices):
            continue
        if vertices is points:
            volume = float(simplex_volumes(x, cell[None, :])[0])
            integral = volume*velocity[cell].mean(axis=0)
        else:
            hull = ConvexHull(vertices)
            center = vertices[hull.vertices].mean(axis=0)
            gradient = np.linalg.solve(points[1:] - points[0], velocity[cell[1:]] - velocity[cell[0]])
            volume = 0.
            integral = np.zeros(x.shape[1])
            for facet in hull.simplices:
                simplex = np.vstack((vertices[facet], center))
                part = float(simplex_volumes(simplex, np.arange(len(cell))[None, :])[0])
                volume += part
                integral += part*(velocity[cell[0]] + (simplex.mean(axis=0) - points[0]) @ gradient)
        total_volume += volume
        total_mass += rho*volume
        momentum += rho*integral
    return total_volume, total_mass, momentum


def intersection_simplices(a, b):
    """Simplices filling the intersection of two simplices.

    The intersection's vertices are the vertices of each simplex inside the other
    and the crossings of each simplex's edges with the other's facets. A flat or
    empty intersection has no volume and returns no simplices.
    """
    dim = a.shape[1]
    lo, hi = np.maximum(a.min(axis=0), b.min(axis=0)), np.minimum(a.max(axis=0), b.max(axis=0))
    if np.any(hi - lo <= 0.):
        return []
    planes = {0: ConvexHull(a).equations, 1: ConvexHull(b).equations}
    tolerance = 1e-12*max(np.ptp(a, axis=0).max(), np.ptp(b, axis=0).max())

    def inside(points, which):
        eq = planes[which]
        return np.all(points @ eq[:, :dim].T + eq[:, dim] <= tolerance, axis=-1)

    found = [a[inside(a, 1)], b[inside(b, 0)]]
    for own, other, simplex in ((0, 1, a), (1, 0, b)):
        eq = planes[other]
        for i, j in combinations(range(dim + 1), 2):
            p, q = simplex[i], simplex[j]
            dp, dq = eq[:, :dim] @ p + eq[:, dim], eq[:, :dim] @ q + eq[:, dim]
            cross = dp*dq < 0.
            if not cross.any():
                continue
            t = dp[cross]/(dp[cross] - dq[cross])
            points = p + t[:, None]*(q - p)
            found.append(points[inside(points, other)])
    vertices = np.unique(np.vstack(found), axis=0)
    if len(vertices) <= dim:
        return []
    try:
        hull = ConvexHull(vertices)
    except QhullError:
        return []
    middle = vertices[hull.vertices].mean(axis=0)
    return [np.vstack((vertices[facet], middle)) for facet in hull.simplices]


def retained_momentum(old, new, density):
    """Integrate the old P1 velocity over every old/new cell intersection.

    density(k, e) is the density of old cell k's material in new cell e.
    Returns the retained mass and momentum.
    """
    x0, cells0, _, v0 = old
    x1, cells1 = new[0], new[1]
    mass = 0.
    momentum = np.zeros(x0.shape[1])
    boxes0 = np.stack((x0[cells0].min(axis=1), x0[cells0].max(axis=1)), axis=1)
    for e, cell in enumerate(cells1):
        b = x1[cell]
        near = np.flatnonzero(np.all((boxes0[:, 0] < b.max(axis=0)) & (boxes0[:, 1] > b.min(axis=0)), axis=1))
        for k in near:
            points = x0[cells0[k]]
            gradient = np.linalg.solve(points[1:] - points[0], v0[cells0[k][1:]] - v0[cells0[k][0]])
            rho = density(k, e)
            for simplex in intersection_simplices(points, b):
                part = float(simplex_volumes(simplex, np.arange(len(cell))[None, :])[0])
                mass += rho*part
                momentum += rho*part*(v0[cells0[k][0]] + (simplex.mean(axis=0) - points[0]) @ gradient)
    return mass, momentum


def material_density(densities, alphas, material, temperature):
    """Density of a material at a temperature; mat.rho0 applies at 273 K."""
    return densities[material]*(1. - alphas[material]*(temperature - 273.))


def marker_density(model, frame, nelem, densities, alphas):
    """Marker-weighted density at each cell's mean temperature."""
    elem, kind = (model.read_field(frame, name).astype(int)
                  for name in ('markerset.elem', 'markerset.mattype'))
    cells, temperature = (model.read_field(frame, name) for name in ('connectivity', 'temperature'))
    cell_temperature = temperature[cells].mean(axis=1)
    counts = np.bincount(elem, minlength=nelem)
    rho = material_density(densities, alphas, kind, cell_temperature[elem])
    return np.bincount(elem, weights=rho, minlength=nelem)/counts


SIDE_TEMPERATURE, BOTTOM_TEMPERATURE = 573., 773.  # K, inlet temperatures with thermal expansion


def check_case(exe, folder, dim, nmat, case, thermal_expansion=False, conservative_temperature=False):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1', has_marker_output='yes')
    cfg['mesh'].update(zlength='1', resolution='.25', smallest_size='.25', largest_size='1',
                       min_quality='.99')
    cfg['control'].update(gravity='0', fixed_dt='1e-7', has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false', damping_option='0')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     mattype_option='1', num_mattype_layers=str(nmat),
                     layer_mattypes=json.dumps(list(range(nmat))),
                     mattype_layer_depths=json.dumps((np.arange(1, nmat)/nmat).tolist()))
    densities = np.linspace(2600., 3200., nmat)
    # The interface reconstruction moves volume between the materials of a donor cell. With
    # equal rho0*alpha its expansion leaves the retained mass of each overlap at the donor
    # composition's, which the target below integrates; the uniform case varies rho0*alpha.
    if not thermal_expansion:
        alphas = np.zeros(nmat)
    elif case == 'uniform':
        alphas = np.linspace(2e-5, 4e-5, nmat)
    else:
        alphas = 7.8e-2/densities
    cfg['mat'].update(num_materials=str(nmat), alpha=json.dumps(alphas.tolist()),
                      rho0=json.dumps(densities.tolist()))
    cfg['markers'] = {'markers_per_element': str(4*nmat)}
    for name in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{name}': '0' if case == 'uniform' else '1',
                          f'vbc_val_{name}': '0', f'hbc_{name}': '0', f'stress_bc_{name}': '0'})
    change = case not in ('closed', 'uniform')
    side = case in ('shift', 'corner')
    dx = -.025 if side else 0.
    dz = {'add': 1e-4, 'fallback': 1e-4, 'cut': -1e-4, 'corner': .005}.get(case, 0.)
    floor_type = max(nmat - 2, 0) if side else nmat - 1
    imposed = np.zeros(dim)
    if change:
        cfg['control']['fixed_dt'] = '.0001'
        imposed[0] = dx / .0001
        imposed[-1] = dz / .0001
        cfg['bc'].update(vbc_val_x0=str(imposed[0]), vbc_val_x1=str(imposed[0]),
                         vbc_val_z0=str(imposed[-1]), vbc_val_z1=str(imposed[-1]))
        cfg['mesh'].update(remeshing_option='13' if side else '1', max_boundary_distortion='1e-9',
                           min_quality='.01', smallest_size='.01' if side else '.25',
                           remesh_bottom_material=str(-1 if case == 'fallback' else floor_type))
    run_des(exe, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x = seed.read_field(0, 'coordinate')
    amplitude = np.linspace(.2, .6, dim)
    if case == 'uniform':
        imposed = amplitude
        velocity = np.broadcast_to(imposed, x.shape)
    else:
        point = x - x.min(axis=0)
        velocity = imposed + np.prod(np.sin(np.pi*point), axis=1)[:, None]*amplitude*(1.+.45*point)
    seed_fields = {'velocity': velocity}
    checkpoint_fields = {}
    if thermal_expansion:
        # Temperature varying in every direction, and uniform but different inlet temperatures.
        point = x - x.min(axis=0)
        seed_fields['temperature'] = 273. + 900.*point[:, -1]*(1. + .3*point[:, 0])
        checkpoint_fields['bottom_temperature'] = BOTTOM_TEMPERATURE
        if side:
            checkpoint_fields['side_prof_node_temperature.x1'] = SIDE_TEMPERATURE
    edit_checkpoint(folder/'seed.save.000000', replace=seed_fields)
    if side:
        checkpoint_fields['side_prof_elem_mattype.x1'] = nmat-1
    if checkpoint_fields:
        edit_checkpoint(folder/'seed.chkpt.000000', replace=checkpoint_fields)
    cfg['mesh']['conservative_material_remap'] = str(nmat > 1).lower()
    if conservative_temperature:
        cfg['mesh']['conservative_temperature_remap'] = 'true'
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')

    frames = {}
    for mode in ('baseline', 'momentum'):
        cfg['sim']['modelname'] = mode
        cfg['mesh']['conservative_momentum_remap'] = str(mode == 'momentum').lower()
        log = run_des(exe, folder, mode, cfg).stdout
        assert log.count('New mesh (MMG):') == 1
        model = Dynearthsol(str(folder/mode))
        assert model.ndims == dim
        before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
        assert before['time'] == after['time']
        frames[mode] = state(model, before['frame']), state(model, after['frame'])
        if mode == 'momentum':
            temperature_frames = [(model, before['frame']), (model, after['frame'])]
            donor_markers = {name: model.read_field(before['frame'], name)
                             for name in ('markerset.elem', 'markerset.mattype')}
            new_temperature = model.read_field(after['frame'], 'temperature')
        if mode == 'baseline' and case == 'fallback':
            fallback_density = marker_density(model, after['frame'], len(frames[mode][1][1]), densities, alphas)

    old, baseline = frames['baseline']
    for observed, expected in zip(frames['momentum'][0], old):
        np.testing.assert_array_equal(observed, expected)
    new = frames['momentum'][1]
    for observed, expected in zip(new[:3], baseline[:3]):
        np.testing.assert_array_equal(observed, expected)
    old_mass, old_p, scale = budget(old)
    retained_mass, retained_p = old_mass, old_p.copy()
    inflow_mass, inflow_p = 0., np.zeros(dim)
    volumes = {}
    if change:
        np.testing.assert_allclose(old[0].min(axis=0)[[0,-1]], [dx,-1.+dz], rtol=0., atol=1e-10)
        np.testing.assert_allclose(new[0].min(axis=0)[[0,-1]], [0.,-1.], rtol=0., atol=1e-10)
        if side or dz < 0.:
            plane = (0, 0., -1.) if side else (dim-1, -1., -1.)
            volume, mass, momentum = region_budget(old, (plane,))
            volumes['cut'] = volume
            np.testing.assert_allclose(volume, abs(dx if side else dz), rtol=0., atol=1e-10)
            retained_mass -= mass
            retained_p -= momentum
        if side:
            side_density = material_density(densities, alphas, nmat-1, SIDE_TEMPERATURE)
            volume, mass, momentum = region_budget(baseline, ((0,1.+dx,1.),), side_density)
            volumes['side_added'] = volume
            np.testing.assert_allclose(volume, -dx*(1.+dz), rtol=0., atol=1e-10)
            inflow_mass += mass
            inflow_p += momentum
        if dz > 0.:
            planes = [(dim-1,-1.+dz,-1.)]
            if side:
                planes.append((0,1.+dx,-1.))
            rho = (fallback_density if case == 'fallback' else
                   material_density(densities, alphas, floor_type, BOTTOM_TEMPERATURE))
            volume, mass, momentum = region_budget(baseline, planes, rho)
            volumes['floor_added'] = volume
            np.testing.assert_allclose(volume, dz*(1.+dx), rtol=0., atol=1e-10)
            inflow_mass += mass
            inflow_p += momentum
    if thermal_expansion and case != 'uniform':
        # Retained material keeps the donor composition at the receiving cell's
        # temperature. The same integral with the donor density must reproduce
        # the old budget less the cut region, which checks the integrator.
        counts = np.zeros((len(old[1]), nmat))
        np.add.at(counts, (donor_markers['markerset.elem'].astype(int),
                           donor_markers['markerset.mattype'].astype(int)), 1.)
        weights = counts/counts.sum(axis=1)[:, None]
        at_273, expansion = weights @ densities, weights @ (densities*alphas)
        cell_temperature = new_temperature[new[1]].mean(axis=1)
        donor_mass, donor_p = retained_momentum(old, new, lambda k, e: old[2][k])
        np.testing.assert_allclose(donor_mass, retained_mass, rtol=1e-10, atol=0.)
        np.testing.assert_allclose(donor_p, retained_p, rtol=0, atol=1e-10*scale)
        retained_mass, retained_p = retained_momentum(
            old, new, lambda k, e: at_273[k] - expansion[k]*(cell_temperature[e] - 273.))
    target_mass, target_p = retained_mass + inflow_mass, retained_p + inflow_p
    new_mass, new_p, _ = budget(new)
    if case == 'uniform' and thermal_expansion:
        # The moved volume's expansion changes the retained mass, which the uniform velocity carries.
        target_mass, target_p = new_mass, imposed*new_mass
    if case == 'shift':
        np.testing.assert_allclose(volumes['side_added'], volumes['cut'], rtol=0., atol=1e-10)
        assert np.linalg.norm(target_p-old_p)/scale > 1e-8
    baseline_error = float(np.linalg.norm(budget(baseline)[1]-target_p)/scale)
    residual = float(np.linalg.norm(new_p-target_p)/scale)
    # Thermal expansion makes the cell densities follow the remapped temperature, so
    # the mass may move by up to max |alpha| times the temperature span; momentum may not.
    temperatures = [model.read_field(frame, 'temperature') for model, frame in temperature_frames]
    span = max(t.max() for t in temperatures) - min(t.min() for t in temperatures)
    mass_tolerance = 1e-10 + np.abs(alphas).max()*span
    # The interface reconstruction decides which materials leave with a removed volume, which
    # the target above takes at its cells' mean composition: the retained mass may differ by
    # the removed volume times the density contrast, and its momentum by that times the speed.
    recomposed = volumes.get('cut', 0.)*np.ptp(densities)
    speed = np.linalg.norm(old[3], axis=1).max()
    assert abs(new_mass - target_mass) <= mass_tolerance*target_mass + recomposed
    if not thermal_expansion:
        np.testing.assert_allclose(new_mass, target_mass, rtol=1e-10, atol=recomposed)
    # Overlap moments carry about 1e-12 of roundoff in 3D; an unchanged dry domain
    # without thermal expansion restores the donor total instead.
    tolerance = 1e-10 if change or thermal_expansion else 1e-12
    assert residual < tolerance + recomposed*speed/scale
    boundary = ((abs(new[0]-new[0].min(axis=0)) < 1e-10) |
                (abs(new[0]-new[0].max(axis=0)) < 1e-10)).any(axis=1)
    np.testing.assert_array_equal(new[3][boundary], baseline[3][boundary])
    if case == 'uniform':
        np.testing.assert_allclose(new[3], np.broadcast_to(imposed, new[3].shape), rtol=0., atol=tolerance)
    else:
        assert baseline_error > 1e-8
    return dict(baseline_momentum_error=baseline_error, conserved_momentum_error=residual,
                mass_change=float(target_mass-old_mass), momentum_change=(target_p-old_p).tolist(),
                relative_mass_mismatch=float(new_mass/target_mass - 1.),
                changed_measure=volumes,
                max_velocity_correction=float(np.max(abs(new[3]-baseline[3]))))


def check_planar_cut(exe, folder, dim):
    """Test a cut through mixed donors against the retained P1 momentum integral."""
    floor, shift, contact = -1., -.05, -.955
    dt = 1e-4
    densities = [2600., 3200.]
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1')
    cfg['mesh'].update(zlength='1', resolution='.05' if dim == 2 else '.1', smallest_size='1',
                       largest_size='1', min_quality='.01', remeshing_option='1',
                       max_boundary_distortion='1e-9', conservative_material_remap='true')
    cfg['control'].update(gravity='0', fixed_dt=str(dt), has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false', damping_option='0')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false', mattype_option='1',
                     num_mattype_layers='2', layer_mattypes='[0, 1]', mattype_layer_depths=json.dumps([-contact]))
    cfg['mat'].update(rho0=json.dumps(densities), num_materials='2', alpha='[0]',
                      bulk_modulus='[1e-6]', shear_modulus='[1e-6]')
    for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{face}': '1', f'vbc_val_{face}': '0',
                          f'hbc_{face}': '0', f'stress_bc_{face}': '0'})
    cfg['bc']['vbc_val_z0'] = str(shift/dt)
    run_des(exe, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    x, cells = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    fraction = np.zeros(len(cells))
    for e, (points, volume) in enumerate(zip(x[cells], simplex_volumes(x, cells))):
        clipped = clip(points, dim - 1, contact, 1)
        if clipped is points:
            fraction[e] = 1.
        elif len(clipped):
            fraction[e] = ConvexHull(clipped).volume / volume
    velocity = np.zeros_like(x)
    velocity[:, -1] = x[:, -1] * (-shift/dt)
    edit_checkpoint(folder/'seed.save.000000', replace={'velocity': velocity},
                    add={'material volume fractions': np.column_stack([fraction, 1. - fraction]).ravel()})
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mesh']['conservative_momentum_remap'] = 'true'
    cfg['sim'].update(modelname='cut', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    log = run_des(exe, folder, 'cut', cfg).stdout
    assert log.count('New mesh (MMG):') == 1
    model = Dynearthsol(str(folder/'cut'))
    before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1][-2:]
    assert before['time'] == after['time']
    old, new = state(model, before['frame']), state(model, after['frame'])
    x0, cells, density, v = old
    # The first step stretches the column uniformly. Both planes are known on the donor mesh.
    np.testing.assert_allclose(x0[:, -1], (1. - shift)*x[:, -1], rtol=0, atol=1e-12)
    np.testing.assert_allclose(new[0][:, -1].min(), floor, rtol=0, atol=1e-12)
    removed_plane = ((dim - 1, floor, -1),)
    material_planes = [(dim - 1, (1. - shift)*contact, sign) for sign in (1, -1)]
    mass, target, scale = budget(old)
    correction = np.zeros(dim)
    mean_density_target = target.copy()
    single_cell = np.arange(dim + 1)[None, :]
    for k in np.flatnonzero((x0[cells, -1] < floor).any(axis=1)):
        record = x0[cells[k]], single_cell, density[k:k+1], v[cells[k]]
        volume, _, discrete = region_budget(record, ())
        removed, _, mean_momentum = region_budget(record, removed_plane)
        integral = np.zeros(dim)
        for plane, rho in zip(material_planes, densities):
            _, removed_mass, momentum = region_budget(record, removed_plane + (plane,), rho)
            _, _, whole = region_budget(record, (plane,), rho)
            mass -= removed_mass
            target -= momentum
            integral += whole
        # Subtracting this constant per unit volume from rho*v keeps the full donor's
        # discrete momentum. The removed part loses its volume share of that constant.
        correction += (integral - discrete) * (removed/volume)
        mean_density_target -= mean_momentum
    observed_mass, observed, _ = budget(new)
    np.testing.assert_allclose(observed_mass, mass, rtol=1e-9, atol=0)
    error = float(np.linalg.norm(observed - (target + correction))/scale)
    assert error < 1e-9, error
    assert np.linalg.norm(correction)/scale > 1e-5
    assert np.linalg.norm(target + correction - mean_density_target)/scale > 1e-4
    return dict(relative_mass_error=float(observed_mass/mass - 1.), relative_momentum_error=error)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    parser.add_argument('--num-materials', type=int, default=32)
    parser.add_argument('--thermal-expansion', action='store_true',
                        help='Give each material a thermal expansivity, a varying temperature and hot inlets.')
    parser.add_argument('--conservative-temperature', action='store_true',
                        help='Correct sensible heat before evaluating the momentum budget.')
    all_cases = ('closed', 'uniform', 'add', 'fallback', 'cut', 'shift', 'corner')
    parser.add_argument('--case', choices=all_cases + ('planar-cut',), action='append',
                        help='Check only the selected case. Repeat to select more than one.')
    args = parser.parse_args()
    if args.num_materials < 1:
        parser.error('--num-materials must be positive')
    cases = {}
    for name in args.case or all_cases:
        if name == 'planar-cut':
            cases[name] = check_planar_cut(args.exe, args.out/name, args.ndims)
        else:
            cases[name] = check_case(args.exe, args.out/name, args.ndims, args.num_materials, name,
                                     args.thermal_expansion, args.conservative_temperature)
    print(json.dumps(cases, indent=2, allow_nan=False))
