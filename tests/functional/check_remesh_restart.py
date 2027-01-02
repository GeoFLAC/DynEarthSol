#!/usr/bin/env python3
"""Check surface displacement and exact explicit, GVS and surface-diffusion restart.

GVS runs once with the fixture's fixed dt and once choosing dt itself, so the
dt of the last mesh motion differs from the next step's and must survive the
restart."""
import argparse
import copy
from itertools import combinations
import json
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT/'tests/functional')]
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames
from des_test_utils import checkpoint_file, fields, lumped_volumes, physical_differences, read_config, run_des, runtime_key, simplex_volumes


def configuration():
    cfg = read_config(ROOT/'tests/functional/displacement_output/displacement_output.cfg')
    cfg['sim'].update(modelname='reset', max_steps='1', has_output_during_remeshing='true',
                      has_marker_output='true')
    cfg['mesh'].update(meshing_elem_shape='0', resolution='.5', quality_check_step_interval='1',
        min_quality='.99', max_boundary_distortion='2e-7', remeshing_option='0')
    cfg['control']['fixed_dt'] = '.001'
    cfg['bc'].update(vbc_val_x0='.001', vbc_val_x1='.001', vbc_val_z0='-.001', vbc_val_z1='-.001')
    return cfg


def diffusing_surface(poly):
    """A peaked top whose diffusion is faster than the boundaries and so sets the time step."""
    poly.write_text('5 2 0 0\n0 0 -1\n1 1 -1\n2 1 0\n3 .5 .1\n4 0 0\n'
                    '5 1\n0 0 1 16\n1 1 2 2\n2 2 3 32\n3 3 4 32\n4 4 0 1\n'
                    '0\n1\n0 .5 -.5 0 .05\n')
    cfg = configuration()
    cfg['mesh'].update(meshing_option='90', poly_filename=str(poly))
    cfg['control'].update(fixed_dt='0', surface_process_option='1', surface_diffusivity='1e-5')
    cfg['bc'].update(vbc_z1='0', vbc_val_x0='1e-7', vbc_val_x1='1e-7', vbc_val_z0='0',
                     vbc_val_z1='0')
    return cfg


def check_surface_plastic_strain(exe, out):
    # Diffuse a peak with fixed walls. Only added sediment dilutes the
    # initial strain. Erosion removes material with the same strain.
    out.mkdir()
    cfg = diffusing_surface(out/'peak.poly')
    cfg['mesh'].update(resolution='.2', min_quality='.01')
    cfg['control'].update(fixed_dt='1', surface_diffusivity='.001', characteristic_speed='1e-9')
    cfg['bc'].update(vbc_z1='1', vbc_val_x0='0', vbc_val_x1='0')
    run_des(exe, out/'seed', 'input', cfg)
    with h5py.File(out/'seed/reset.save.000000.vtkhdf', 'r+') as f:
        f['plastic strain'][...] = .5
        conn = f['connectivity'][()]
        initial = simplex_volumes(f['coordinate'][()], conn)

    cfg['sim'].update(is_restarting='yes', restarting_from_modelname=str(out/'seed/reset'),
                      restarting_from_frame='0')
    for interval in (1, 100):
        cfg['mesh']['quality_check_step_interval'] = str(interval)
        run = out/str(interval)
        run_des(exe, run, 'input', cfg)
        with h5py.File(run/'reset.save.000001.vtkhdf') as f:
            np.testing.assert_array_equal(f['connectivity'][()], conn)
            volume = simplex_volumes(f['coordinate'][()], conn)
            assert np.any(volume > 1.0001*initial) and np.any(volume < .9999*initial)
            expected = .5 * np.minimum(initial/volume, 1.)
            np.testing.assert_allclose(f['plastic strain'][()].ravel(), expected,
                                       rtol=0, atol=5e-14)


def check_surface_displacement(before, after):
    with h5py.File(before, 'r') as old, h5py.File(after, 'r') as new:
        np.testing.assert_array_equal(old['steps'][()], new['steps'][()])
        np.testing.assert_array_equal(old['time_sec'][()], new['time_sec'][()])
        old_reference = old['coord0'][()]
        ndims = old_reference.shape[1]
        original = old['displacement'][()][:, :ndims - 1]
        flags = new['bcflag'][()].ravel()
        top = (flags & 32) != 0  # BOUNDZ1 in constants.hpp
        assert top.any(), after
        updated = new['displacement'][()][flags != 0, :ndims - 1]
        lower, upper = original.min(axis=0), original.max(axis=0)
        # P1 interpolation and nearest-point extension preserve the old nodal bounds.
        # Allow for cancellation in x - coord0 and the remapper's face tolerance.
        tolerance = (128 * np.finfo(float).eps * np.abs(old_reference).max()
                     + 1e-9 * np.max(upper - lower))
        assert np.all((lower - tolerance <= updated) & (updated <= upper + tolerance)), (
            after, lower, upper, updated.min(axis=0), updated.max(axis=0))
        old_top = (old['bcflag'][()].ravel() & 32) != 0
        old_height = old_reference[old_top, -1]
        new_height = new['coord0'][()][top, -1]
        assert np.all((old_height.min() - tolerance <= new_height)
                      & (new_height <= old_height.max() + tolerance)), (
            after, 'surface reference elevation', old_height.min(), old_height.max(),
            new_height.min(), new_height.max())


def check_remesh_frames(model):
    rows = scan_frames(str(model))
    pairs = [(a, b) for a, b in zip(rows, rows[1:]) if (a['steps'], a['time']) == (b['steps'], b['time'])]
    assert pairs, 'No before/after remesh frames'
    for before, after in pairs:
        check_surface_displacement(Path(f"{model}.save.{before['frame']:06d}.vtkhdf"),
                                   Path(f"{model}.save.{after['frame']:06d}.vtkhdf"))
    return rows


def check_sloped_reference(exe, out, cfg, model, row):
    # Start just before a remesh with a nonconstant reference on the curved surface.
    seed = out/'seed'
    seed.mkdir(parents=True)
    saved = Path(f"{model}.save.{row['frame']:06d}.vtkhdf")
    for path in (saved, Path(f'{model}.info')):
        shutil.copyfile(path, seed/path.name)

    original = Dynearthsol(str(model))
    points = original.read_field(row['frame'], 'coordinate')
    with h5py.File(saved, 'r') as frame:
        facets = frame['segment'][()][(frame['segflag'][()].ravel() & 32) != 0]
    reference = (points[:, :-1] * np.array([.1, -.2])[:points.shape[1]-1]).sum(axis=1)
    with h5py.File(seed/saved.name, 'r+') as frame:
        surface = np.unique(facets)
        frame['coord0'][surface, -1] = reference[surface]

    cfg['sim'].update(modelname='sloped', max_steps=str(row['steps'] + 1), is_restarting='yes',
                      restarting_from_modelname=str(seed/model.name),
                      restarting_from_frame=str(row['frame']))
    resumed = out/'resumed'
    run_des(exe, resumed, 'input', cfg)
    child_model = resumed/'sloped'
    at_remesh = [r for r in scan_frames(str(child_model)) if r['steps'] == row['steps']]
    assert len(at_remesh) >= 2, at_remesh
    remeshed = at_remesh[-1]['frame']
    child = Dynearthsol(str(child_model))
    with h5py.File(f'{child_model}.save.{remeshed:06d}.vtkhdf', 'r') as frame:
        top = (frame['bcflag'][()].ravel() & 32) != 0
        actual = frame['coord0'][()][top, -1]
    query = child.read_field(remeshed, 'coordinate')[top]

    # Independent projection: try the unconstrained least-squares point on
    # every face, edge and vertex, and retain the nearest admissible point.
    nearest = np.full(len(query), np.inf)
    expected = np.full(len(query), np.nan)
    for facet in facets:
        for size in range(1, len(facet) + 1):
            for subset in combinations(facet, size):
                vertices = points[list(subset)]
                basis = (vertices[1:] - vertices[0]).T
                w = np.linalg.lstsq(basis, (query - vertices[0]).T, rcond=None)[0].T
                weights = np.column_stack((1 - w.sum(axis=1), w))
                distance = ((query - weights @ vertices)**2).sum(axis=1)
                take = (distance < nearest) & (weights.min(axis=1) >= -1e-12)
                nearest[take] = distance[take]
                expected[take] = weights[take] @ reference[list(subset)]
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-7)


def regular_stage(path):
    with h5py.File(path, 'r') as frame:
        return int(frame['checkpoint stage'][()].item()) == 0


def check_curved_surface(exe, out, ndims):
    # Extension and surface diffusion curve the top of the core-complex model, and
    # remeshing at every quality check resamples it on both sides of the old surface.
    cfg = read_config(ROOT/'examples/core-complex-mmg.cfg')
    cfg['sim'].update(modelname='surface', max_steps='196', max_time_in_yr='1e20',
                      output_step_interval='10', output_time_interval_in_yr='1e20',
                      has_output_during_remeshing='yes', has_marker_output='yes')
    cfg['mesh'].update(resolution='1000', quality_check_step_interval='10', min_quality='.95',
                       max_boundary_distortion='1e-6', mmg_verbose='-1')
    cfg['control']['has_moving_mesh'] = 'yes'
    if ndims == 3:
        cfg['mesh'].update(xlength='10000', ylength='4000', zlength='4000')
    run = run_des(exe, out, 'input', cfg)
    assert 'Remeshing starts' in run.stdout, out
    # The initially flat surface keeps its reference elevation of 0 through every remesh. MMG
    # rescales coordinates, so the initial surface itself can sit a round-off away from 0.
    model = out/'surface'
    rows = check_remesh_frames(model)
    for row in rows:
        with h5py.File(out/f"surface.save.{row['frame']:06d}.vtkhdf", 'r') as frame:
            top = (frame['bcflag'][()].ravel() & 32) != 0
            np.testing.assert_allclose(frame['coord0'][()][top, -1], 0.0, rtol=0, atol=1e-6)
    # the regular frame at step 10, before its remesh: every frame holds the checkpoint
    row = next(r for r in rows if r['steps'] == 10 and regular_stage(out/f"surface.save.{r['frame']:06d}.vtkhdf"))
    check_sloped_reference(exe, out/'sloped-reference', cfg, model, row)


def check_close_nodes(exe, out):
    # The right wall moves 7e-8 m. The new middle plane lies 3.5e-8 m
    # left of x=0.5. Its distance squared exceeds the coincidence limit
    # in double precision but falls below it after rounding to float.
    cfg = configuration()
    cfg['mesh'].update(meshing_elem_shape='1', smallest_size='.01', largest_size='1',
                       max_boundary_distortion='1e-9')
    cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='-7e-5', vbc_val_z0='0', vbc_val_z1='0')
    run_des(exe, out, 'input', cfg)
    rows = scan_frames(str(out/'reset'))
    before, after = rows[-2:]
    assert before['steps'] == after['steps'] == 1
    model = Dynearthsol(str(out/'reset'))
    x = model.read_field(after['frame'], 'coordinate')[:, 0]
    middle = (x > .25) & (x < .75)
    assert middle.any()
    np.testing.assert_allclose(x[middle], .5-3.5e-8, rtol=0, atol=1e-14)
    # The old left half has zero displacement throughout.
    u = model.read_field(after['frame'], 'displacement')
    np.testing.assert_allclose(u[middle, 0], 0., rtol=0, atol=1e-14)


def check_regular_rows(exe, out):
    # A depth-dependent velocity tilts the right wall. Each horizontal
    # line must interpolate the endpoints at its own elevation.
    cfg = configuration()
    cfg['mesh'].update(meshing_elem_shape='1', resolution='.25', smallest_size='.01',
                       largest_size='1', max_boundary_distortion='1e-9')
    cfg['bc'].update(vbc_val_x0='0', vbc_val_z0='0', vbc_val_z1='0', vbc_x1='3',
                     vbc_val_x1='-.1', vbc_val_division_x1_min='.25', vbc_val_division_x1_max='.75',
                     vbc_val_x1_ratio0='1', vbc_val_x1_ratio1='.75',
                     vbc_val_x1_ratio2='.25', vbc_val_x1_ratio3='0')
    run_des(exe, out, 'input', cfg)
    rows = check_remesh_frames(out/'reset')
    model = Dynearthsol(str(out/'reset'))
    points = model.read_field(rows[-1]['frame'], 'coordinate')
    nz = np.unique(points[:, 1]).size
    x = points[:, 0].reshape(-1, nz)
    assert min(x.shape) > 2
    assert np.ptp(x[-1]) > 0.
    np.testing.assert_allclose(x, np.linspace(x[0], x[-1], len(x)), rtol=0, atol=1e-14)


def check_surface_pinning(exe, out):
    # A small shift of the floor triggers a remesh without freeing the lid
    # and floor nodes through the low-quality element repair rule.
    cfg = configuration()
    cfg['mesh'].update(resolution='.125', remeshing_option='1', min_quality='.35')
    cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='0', vbc_val_z0='.001', vbc_val_z1='0')
    for pin in (True, False):
        if not pin:
            cfg['mesh']['mmg_remesh_pin_surface'] = 'false'
        folder = out/('default' if pin else 'redistribute')
        run_des(exe, folder, 'input', cfg)
        model = Dynearthsol(str(folder/'reset'))
        before, after = check_remesh_frames(folder/'reset')[-2:]
        for side, height in ((16, -1.), (32, 0.)):
            xy = []
            for row in (before, after):
                x = model.read_field(row['frame'], 'coordinate')
                flags = model.read_field(row['frame'], 'bcflag').ravel()
                xy.append(x[flags == side, :-1])
            np.testing.assert_allclose(x[flags & side != 0, -1], height, atol=1e-12, rtol=0)
            # Renumbering and new vertices are allowed even when the old nodes are pinned.
            distance = np.linalg.norm(xy[0][:, None] - xy[1], axis=2).min(axis=1)
            assert bool(np.all(distance < 1e-12)) == pin, (side, pin, distance)


def check_flattened_bottom(exe, out):
    cfg = configuration()
    cfg['sim']['modelname'] = 'floor'
    cfg['mesh'].update(resolution='.2', remeshing_option='1')
    cfg['control']['has_hydraulic_diffusion'] = 'false'
    mantle_density = 3300.
    cfg['mat'].update(rho0=f'[{mantle_density}]', alpha='[0]')
    cfg['bc'].update(vbc_z0='1', vbc_z1='1', vbc_val_x0='0', vbc_val_x1='0',
                     vbc_val_z0='.1', vbc_val_z1='0')
    run_des(exe, out, 'input', cfg)
    model = Dynearthsol(str(out/'floor'))
    rows = check_remesh_frames(out/'floor')
    before_z = model.read_field(rows[-2]['frame'], 'coordinate')[:, -1].min()
    after_z = model.read_field(rows[-1]['frame'], 'coordinate')[:, -1].min()
    assert after_z < before_z, (before_z, after_z)
    area = cfg.getfloat('mesh', 'xlength')
    if model.ndims == 3:
        area *= cfg.getfloat('mesh', 'ylength')
    mass = []
    for row in rows[-2:]:
        x, cells, density = (model.read_field(row['frame'], field) for field in ('coordinate', 'connectivity', 'density'))
        np.testing.assert_array_equal(density, mantle_density)
        mass.append(float(simplex_volumes(x, cells) @ density))
    np.testing.assert_allclose(mass[1] - mass[0], area*(before_z - after_z)*mantle_density, rtol=0, atol=1e-11)


def check_continuation(exe, out, cfg):
    out.mkdir(parents=True, exist_ok=False)
    cfg['sim']['max_steps'] = '3'
    fresh = out/'fresh'
    result = run_des(exe, fresh, 'input', cfg, timeout=90)
    assert 'HDF5-DIAG:' not in result.stdout, fresh/'input.log'
    rows = check_remesh_frames(fresh/'reset')
    def exists(path):
        return checkpoint_file(path) is not None
    checkpoint = next(r['frame'] for r in rows if r['steps']==1)
    cfg['sim'].update(modelname='continued',is_restarting='true',
        restarting_from_modelname=str(fresh/'reset'),restarting_from_frame=str(checkpoint))
    resumed = out/'resumed'
    result = run_des(exe, resumed, 'input', cfg, timeout=90)
    assert 'HDF5-DIAG:' not in result.stdout, resumed/'input.log'
    child = Dynearthsol(str(resumed/'continued')); matched = 0
    for row in scan_frames(child.modelname):
        frame=row['frame']
        assert any(r['frame']==frame and r['time']==row['time'] and r['steps']==row['steps'] for r in rows)
        original=fresh/f'reset.save.{frame:06d}'
        current=resumed/f'continued.save.{frame:06d}'
        assert exists(original)==exists(current),frame
        if not exists(original): continue
        a=fields(original)
        b=fields(current)
        assert a.keys() == b.keys(), (frame, a.keys() ^ b.keys())
        different = physical_differences(a, b)
        assert not different, (frame, different)
        matched += sum(not runtime_key(key) for key in a)
    return matched


def check_gvs_isostasy(exe, out):
    # Isostasy uses the explicit integrator before the first physical step.
    cfg = read_config(ROOT/'tests/functional/displacement_output/displacement_output.cfg')
    cfg['sim']['modelname'] = 'iso'
    cfg['control'].update(use_global_velocity_scaling='yes', damping_option='0',
                          is_quasi_static='yes', inertial_scaling='10')
    del cfg['control']['fixed_dt']
    cfg['bc'].update(vbc_val_z1='-.01', vbc_val_x0='-.01')

    run_des(exe, out/'seed', 'input', cfg)
    filename = checkpoint_file(out/'seed/iso.save.000000')
    with h5py.File(filename, 'r') as checkpoint:
        initial_dt = checkpoint['dt'][()].item()
    cfg['ic']['isostasy_adjustment_time_in_yr'] = str(2.25 * initial_dt / YEAR2SEC)

    for moving_mesh in ('yes', 'no'):
        cfg['control']['has_moving_mesh'] = moving_mesh
        states = []
        for has_pt in ('no', 'yes'):
            cfg['control']['has_PT'] = has_pt
            folder = out/f'moving-{moving_mesh}-pt-{has_pt}'
            result = run_des(exe, folder, 'input', cfg)
            assert 'Adjusted isostasy for 2 steps.' in result.stdout
            filename = checkpoint_file(folder/'iso.save.000000')
            with h5py.File(filename, 'r') as checkpoint:
                motion, following = (checkpoint[key][()].item() for key in ('motion dt', 'dt'))
            assert abs(motion - following) > 1e-6 * motion
            model = Dynearthsol(str(folder/'iso'))
            states.append([model.read_field(0, name) for name in ('coordinate', 'strain', 'stress')])
        for explicit, pt in zip(*states):
            np.testing.assert_array_equal(explicit, pt)


def check_mixed_stress_isostasy(exe, out):
    """Mixed stress in the adjustment averages each trace increment over the nodes.

    One step is enough: the x0 velocity set at initialization strains the box."""
    cfg = read_config(ROOT/'tests/functional/displacement_output/displacement_output.cfg')
    cfg['sim']['modelname'] = 'iso'
    cfg['mesh']['resolution'] = '.15'
    cfg['control'].update(gravity='10', fixed_dt='1e-6')
    cfg['bc'].update(vbc_val_z1='0', vbc_val_x0='-.001')
    cfg['mat']['rho0'] = '[1000]'

    def trace(name, mixed_stress, steps):
        case = copy.deepcopy(cfg)
        case['control']['is_using_mixed_stress'] = mixed_stress
        case['ic']['isostasy_adjustment_time_in_yr'] = repr(steps * 1e-6 / YEAR2SEC)
        result = run_des(exe, out/name, 'input', case)
        assert steps == 0 or 'Adjusted isostasy for 1 steps.' in result.stdout
        model = Dynearthsol(str(out/name/'iso'))
        return model, model.read_field(0, 'stress')[:, :model.ndims].sum(axis=1)

    _, initial = trace('initial', 'no', 0)
    model, unmixed = trace('unmixed', 'no', 1.25)
    _, mixed = trace('mixed', 'yes', 1.25)
    x, conn = model.read_field(0, 'coordinate'), model.read_field(0, 'connectivity')
    volume = simplex_volumes(x, conn)
    increment = unmixed - initial
    nodal = lumped_volumes(x, conn, volume*increment) / lumped_volumes(x, conn, volume)
    expected = nodal[conn].mean(axis=1)
    scale = np.abs(increment).max()
    assert np.abs(expected - increment).max() > 1e-2*scale
    np.testing.assert_allclose(mixed - initial, expected, rtol=0, atol=1e-9*scale)


def check_gvs_fixed_restart(exe, out):
    cfg = read_config(ROOT/'tests/functional/displacement_output/displacement_output.cfg')
    cfg['sim'].update(modelname='motion', has_marker_output='yes')
    cfg['control'].update(is_quasi_static='yes', inertial_scaling='10',
                          use_global_velocity_scaling='yes', damping_option='0')
    del cfg['control']['fixed_dt']
    cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='.01', vbc_val_z0='0', vbc_val_z1='-.005')
    run_des(exe, out/'seed', 'input', cfg)
    model = Dynearthsol(str(out/'seed/motion'))
    filename = checkpoint_file(out/'seed/motion.save.000001')
    with h5py.File(filename, 'r') as checkpoint:
        previous, following = (checkpoint[key][()].item() for key in ('motion dt', 'dt'))

    # The element trace uses the volume-weighted nodal projection of the P1 divergence.
    coordinate = model.read_field(1, 'coordinate')
    conn = model.read_field(1, 'connectivity')
    velocity = model.read_field(1, 'velocity')[conn]
    ndims = coordinate.shape[1]
    vertices = coordinate[conn]
    edges = vertices[:, 1:] - vertices[:, :1]
    gradient = np.linalg.solve(edges, velocity[:, 1:] - velocity[:, :1])
    divergence = np.trace(gradient, axis1=1, axis2=2)
    volume = np.abs(np.linalg.det(edges))
    indices = conn.ravel()
    weight = np.bincount(indices, weights=np.repeat(volume, ndims + 1))
    rate = np.bincount(indices, weights=np.repeat(volume * divergence, ndims + 1))
    projected = (rate / weight)[conn].mean(axis=1)
    assert np.max(np.abs((following - previous) * projected)) > 1e-8

    cfg['sim'].update(modelname='continued', max_steps='2', is_restarting='yes',
                      restarting_from_modelname=model.modelname, restarting_from_frame='1')
    cfg['control']['has_moving_mesh'] = 'no'
    run_des(exe, out/'resumed', 'input', cfg)
    result = Dynearthsol(str(out/'resumed/continued'))
    np.testing.assert_array_equal(result.read_field(2, 'coordinate'), coordinate)
    initial = model.read_field(1, 'strain')[:, :ndims].sum(axis=1)
    final = result.read_field(2, 'strain')[:, :ndims].sum(axis=1)
    np.testing.assert_allclose(final - initial, previous * projected, rtol=0, atol=1e-12)
    filename = checkpoint_file(out/'resumed/continued.save.000002')
    with h5py.File(filename, 'r') as checkpoint:
        assert checkpoint['motion dt'][()].item() == 0


def check_fixed_mesh_heat(exe, out, inertia):
    # On a fixed mesh too, the thermal mass and, with inertia, the mass follow the density at the present
    # temperature, and so does the specific heat of an element that holds two rocks: a restart computes them
    # from the temperature of its frame, and must go on to the same bits.
    cfg = configuration()
    cfg['sim'].update(modelname='heat', max_steps='4', output_step_interval='2',
                      has_output_during_remeshing='no')
    cfg['control'].update(has_moving_mesh='no', use_global_velocity_scaling='no', fixed_dt='1',
                          characteristic_speed='1e-3', has_thermal_diffusion='yes')
    cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='0', vbc_val_z0='0', vbc_val_z1='0',
                     surface_temperature='273', mantle_temperature='1273')
    cfg['ic'].update(temperature_option='0', oceanic_plate_age_in_yr='2e-3',   # a gradient over the unit block
                     mattype_option='1')
    cfg['mat'].update(num_materials='2', alpha='[1e-4, 5e-5]', heat_capacity='[1000, 3000]')
    if inertia:     # an undamped block that sinks: the wave speed limits dt, so the heat must flow fast
        cfg['mesh']['resolution'] = '.12'
        cfg['control'].update(is_quasi_static='no', gravity='10', damping_factor='0', fixed_dt='1e-5')
        cfg['bc']['vbc_z1'] = '0'
        cfg['mat'].update(alpha='[1e-3, 5e-4]', therm_cond='[3e5]')
        cfg['ic']['oceanic_plate_age_in_yr'] = '2e-8'     # the same gradient at this conductivity
    run_des(exe, out/'fresh', 'input', cfg)
    fresh = Dynearthsol(str(out/'fresh/heat'))
    heat = [fresh.read_field(frame, 'temperature') for frame in fresh.frames]
    assert .1 < np.abs(heat[2] - heat[1]).max() < 100, heat
    markers = fresh.read_markers(1, 'markerset')
    elem, mattype = (markers[f'markerset.{name}'].ravel() for name in ('elem', 'mattype'))
    assert max(len(set(mattype[elem == e])) for e in set(elem)) == 2, 'no element holds two rocks'
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname=fresh.modelname, restarting_from_frame='1')
    run_des(exe, out/'resumed', 'input', cfg)
    resumed = Dynearthsol(str(out/'resumed/heat'))
    for name in ('temperature', 'velocity', 'stress'):
        np.testing.assert_array_equal(resumed.read_field(2, name), fresh.read_field(2, name), err_msg=name)


def check_fixed_dt_speed(exe, out):
    # The frame of a slow step, which calls compute_dt(), holds the largest element-mean speed.
    cfg = configuration()
    cfg['sim'].update(modelname='speed', max_steps='10', output_step_interval='10',
                      has_output_during_remeshing='no')
    cfg['mesh']['quality_check_step_interval'] = '100'
    floor = 1e-6
    cfg['control'].update(use_global_velocity_scaling='no', characteristic_speed=str(floor))
    assert float(cfg['control']['fixed_dt']) > 0
    run_des(exe, out, 'input', cfg)
    model = Dynearthsol(str(out/'speed'))
    velocity = model.read_field(1, 'velocity')[model.read_field(1, 'connectivity')].mean(axis=1)
    with h5py.File(out/'speed.save.000001.vtkhdf', 'r') as frame:
        assert frame['steps'][()].item() == 10
        speed = frame['max_global_vel_mag'][()].item()
    expected = np.linalg.norm(velocity, axis=1).max()
    assert expected > 100*floor     # the speed is not that of the floor
    np.testing.assert_allclose(speed, expected, atol=0, rtol=1e-14)


def creeping_remesh(exponent=3., coefficient=6e-20):
    """A viscous run with one remesh, at its last step. The creep law has no activation energy or
    volume, so it needs only the strain rate. No element reaches a viscosity limit."""
    cfg = read_config(ROOT/'tests/functional/2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='creep', max_steps='200', output_step_interval='200',
                      has_output_during_remeshing='yes')
    cfg['mesh'].update(quality_check_step_interval='200', min_quality='.99')
    cfg['control']['surface_process_option'] = '0'
    cfg['mat'].update(rheology_type='elasto-visco-plastic', visc_exponent=f'[{exponent}]',
                      visc_coefficient=f'[{coefficient}]', visc_activation_energy='[0]',
                      visc_activation_volume='[0]', min_viscosity='1e18', max_viscosity='1e24')
    return cfg


def check_remesh_viscosity(exe, out):
    # The frame before the remesh and the one after it follow the law with their own strain rate.
    exponent, coefficient = 3., 6e-20
    run_des(exe, out, 'input', creeping_remesh(exponent, coefficient))
    model = Dynearthsol(str(out/'creep'))
    for row in check_remesh_frames(out/'creep')[1:]:
        rate = model.read_field(row['frame'], 'strain-rate')
        rate = np.sqrt(.25*(rate[:, 0] - rate[:, 1])**2 + rate[:, 2]**2)
        law = .25e6 * (.75*coefficient)**(-1/exponent) * rate**(1/exponent - 1)
        np.testing.assert_allclose(model.read_field(row['frame'], 'viscosity').ravel(), law,
                                   rtol=1e-9, err_msg=f"viscosity of frame {row['frame']}")


def check_monitor_after_remesh(exe, out):
    # The monitor's row after a remesh does not depend on whether the run also writes a frame there.
    rows = {}
    for frames in ('yes', 'no'):
        cfg = creeping_remesh()
        cfg['sim']['has_output_during_remeshing'] = frames
        cfg['monitor'] = dict(enabled='yes', num_points='1', points_x='[30e3]', points_z='[-5e3]',
                              step_interval='200', remesh_output='both', output_force='yes',
                              output_strain_rate='yes', output_viscosity='yes')
        run_des(exe, out/frames, 'input', cfg)
        files = sorted((out/frames).glob('*.csv'))
        assert files, 'No monitor file'
        rows[frames] = [file.read_text() for file in files]
    assert rows['yes'] == rows['no'], 'The monitor row after a remesh needs frames around the remesh'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path); parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), help='Expected solver dimension')
    args = parser.parse_args(); exe = args.exe.resolve(); out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    matched = 0
    for method in ('explicit', 'gvs', 'gvs-dynamic-dt'):
        cfg = configuration()
        cfg['control']['use_global_velocity_scaling'] = str(method != 'explicit')
        if method == 'gvs-dynamic-dt':
            del cfg['control']['fixed_dt']
        matched += check_continuation(exe, out/f'restart-{method}', cfg)
    with h5py.File(out/'restart-explicit/fresh/reset.save.000000.vtkhdf', 'r') as initial:
        ndims = initial['coord0'].shape[1]
    assert args.ndims is None or ndims == args.ndims, (exe, ndims, args.ndims)
    check_close_nodes(exe, out/'close-nodes')
    check_gvs_isostasy(exe, out/'gvs-isostasy')
    check_mixed_stress_isostasy(exe, out/'mixed-stress-isostasy')
    check_gvs_fixed_restart(exe, out/'gvs-fixed-restart')
    check_fixed_dt_speed(exe, out/'fixed-dt-speed')
    check_fixed_mesh_heat(exe, out/'fixed-mesh-heat', inertia=False)
    check_fixed_mesh_heat(exe, out/'fixed-mesh-heat-inertia', inertia=True)
    cases = 'explicit/GVS'
    if ndims == 2:  # The wall velocity profile and the peaked-top .poly file are 2D only.
        check_remesh_viscosity(exe, out/'remesh-viscosity')
        check_monitor_after_remesh(exe, out/'remesh-monitor')
        check_regular_rows(exe, out/'regular-rows')
        check_surface_plastic_strain(exe, out/'surface-strain')
        matched += check_continuation(exe, out/'restart-surface', diffusing_surface(out/'peak.poly'))
        cases += '/surface'
    check_flattened_bottom(exe, out/'flattened-bottom')
    check_surface_pinning(exe, out/'surface-pinning')
    check_curved_surface(exe, out/'curved-surface', ndims)
    (out/'summary.json').write_text(json.dumps(dict(passed=True,
        exact_restart_payloads=matched, surface_displacement_bounds=True),indent=2)+'\n')
    print('PASS remeshed surface displacement and', cases, 'continuation;', matched, 'exact payloads')


if __name__=='__main__': main()
