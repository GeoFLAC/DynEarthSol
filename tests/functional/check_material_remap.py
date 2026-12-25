#!/usr/bin/env python3
"""Check material volumes and solid mass across a closed, added or cut MMG domain, and that
the remap keeps the exact cut fractions of a tilted planar contact."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'tests/functional/hydromechanics'))
sys.path.insert(0, str(ROOT/'benchmarks/poromechanics'))
from Dynearthsol import Dynearthsol, scan_frames
from check_fluid_remap import inventories
from des_case import mean_stress_modulus, reset_boundaries
from des_test_utils import compare_continuation, edit_checkpoint, intersection_simplices, read_config, region_budget, run_des, simplex_volumes
from unsaturated_reference import SaturationLaw

DENSITY = np.array([2600., 3200.])


def snapshot(model, frame, remapped, hydraulic, densities=DENSITY, alphas=None):
    x, cells, rho, elem, kind, temperature = (model.read_field(frame, key) for key in
        ('coordinate', 'connectivity', 'density', 'markerset.elem', 'markerset.mattype', 'temperature'))
    nmat = len(densities)
    assert np.all((kind >= 0) & (kind < nmat))
    counts = np.bincount(elem.astype(int)*nmat + kind.astype(int),
                         minlength=nmat*len(cells)).reshape(len(cells), nmat)
    markers = counts/counts.sum(axis=1)[:, None]
    fractions = (model.read_field(frame, 'material volume fractions').reshape(len(cells), nmat)
                 if remapped else markers)
    assert np.isfinite(fractions).all() and fractions.min() >= 0. and fractions.max() <= 1.
    np.testing.assert_allclose(fractions.sum(axis=1), 1., rtol=0, atol=1e-12)
    # Material densities at the cell's mean temperature (mat.rho0 applies at 273 K).
    expansion = 0. if alphas is None else np.outer(temperature[cells].mean(axis=1) - 273., alphas)
    np.testing.assert_allclose((fractions*densities*(1. - expansion)).sum(axis=1), rho, rtol=1e-12, atol=0.)
    np.testing.assert_array_equal(model.read_field(frame, 'material'), fractions.argmax(axis=1))
    porosity = model.read_field(frame, 'porosity') if hydraulic else np.zeros(len(cells))
    assert np.isfinite(porosity).all() and porosity.min() >= 0. and porosity.max() <= 1.
    return x, cells, simplex_volumes(x, cells), markers, fractions, rho, porosity


def check_case(exe, out, dim, case, hydraulic, nmat=2, *, compact_layers=False, thermal_expansion=False):
    densities = np.linspace(DENSITY[0], DENSITY[-1], nmat)
    porosities = np.linspace(.13, .37, nmat)
    depth = 1. if compact_layers else max(1., nmat/8.)
    floor = -depth
    layer_boundaries = ((np.arange(1, nmat) - .06)/nmat).tolist()
    inlet = nmat - 1
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1', has_marker_output='yes')
    if compact_layers:
        cfg['markers'] = {'markers_per_element': str(4*nmat)}
    cfg['mesh'].update(zlength=str(depth), resolution='.25', smallest_size='.25', largest_size='1',
                       min_quality='.99' if case == 'closed' else '.01')
    cfg['control'].update(gravity='0', fixed_dt='.0001', has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     mattype_option='1', num_mattype_layers=str(nmat),
                     layer_mattypes=json.dumps(list(range(nmat))),
                     mattype_layer_depths=json.dumps(layer_boundaries))
    alphas = np.linspace(2e-4, 4e-4, nmat) if thermal_expansion else None
    cfg['mat'].update(num_materials=str(nmat), rho0=json.dumps(densities.tolist()),
                      alpha=json.dumps(alphas.tolist()) if thermal_expansion else '[0]')
    inlet_porosity = 0.
    if hydraulic:
        inlet_porosity = porosities[inlet]
        cfg['control'].update(has_hydraulic_diffusion='true', has_poroelastic_pressure_feedback='false')
        cfg['ic'].update(porosity_by_mattype=json.dumps(porosities.tolist()),
                         pore_pressure_option='2', pore_pressure_value='40000')
        cfg['mat']['hydraulic_perm'] = '[0]'
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '1', f'vbc_val_{side}': '0',
                          f'hbc_{side}': '0', f'stress_bc_{side}': '0'})
    run_des(exe, out, 'seed', cfg)

    if thermal_expansion:
        # A temperature varying in every direction makes each cell's density differ.
        x = Dynearthsol(str(out/'seed')).read_field(0, 'coordinate')
        temperature = 273. + 80.*(-x[:, -1]/depth)*(1. + .5*x[:, 0])
        edit_checkpoint(out/'seed.save.000000', replace={'temperature': temperature})

    delta = {'add': .0001, 'cut': -.0001}.get(case, 0.)
    if delta:
        def translate(velocity):
            velocity[:, -1] = delta / cfg.getfloat('control', 'fixed_dt')
            return velocity

        edit_checkpoint(out/'seed.save.000000', replace={'velocity': translate})
        cfg['mesh'].update(remeshing_option='1', max_boundary_distortion='1e-9',
                           remesh_bottom_material=str(inlet))
        speed = repr(delta / cfg.getfloat('control', 'fixed_dt'))
        cfg['bc'].update(vbc_val_z0=speed, vbc_val_z1=speed)
    cfg['mesh']['conservative_material_remap'] = 'true'
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['sim'].update(modelname='model', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    log = run_des(exe, out, 'model', cfg).stdout
    assert log.count('New mesh (MMG):') == 1
    model = Dynearthsol(str(out/'model'))
    assert model.ndims == dim
    _, before, after = [r for r in scan_frames(model.modelname) if r['steps'] == 1]
    assert before['time'] == after['time']
    if case == 'closed':
        # The entire old box is inside the new mesh, even after a change of connectivity.
        ids, mapped = (model.read_field(r['frame'], 'markerset.id').ravel() for r in (before, after))
        assert len(ids) and not np.setdiff1d(ids, mapped).size
        assert np.unique(mapped).size == len(mapped)

    x, cells, old_v, _, old_f, _, old_phi = snapshot(model, before['frame'], False, hydraulic, densities, alphas)
    y, _, new_v, markers, new_f, rho, new_phi = snapshot(model, after['frame'], True, hydraulic, densities, alphas)
    np.testing.assert_allclose([old_v.sum(), new_v.sum()], [depth, depth + delta], rtol=0., atol=1e-10)
    original = (old_v*(1.-old_phi)) @ old_f
    assert np.all(original > 0.), 'Every configured material must contribute to the test.'
    expected = original.copy()
    expected_pore = old_v @ old_phi
    if delta > 0.:
        expected[inlet] += delta*(1.-inlet_porosity)
        expected_pore += delta*inlet_porosity
    elif delta < 0.:
        below = (x[cells, -1] < floor).any(axis=1)
        cut_cells = cells[below]
        planes = [(x.shape[1]-1, floor, -1.)]
        zeros = np.zeros_like(x)
        cut = np.array([region_budget((x, cell[None, :], [1.], zeros), planes)[0]
                        for cell in cut_cells])
        expected -= (cut*(1.-old_phi[below])) @ old_f[below]
        expected_pore -= cut @ old_phi[below]
    if delta:
        np.testing.assert_allclose([x[:, -1].min(), y[:, -1].min()],
                                   [floor+delta, floor], rtol=0., atol=1e-10)
    solid = new_v*(1.-new_phi)
    projected = solid @ new_f
    mass_residual = solid @ (rho if alphas is None else new_f @ densities) - expected @ densities
    if delta < 0.:
        # The cut takes each material as the reconstruction places it; their sum is the cut solid.
        np.testing.assert_allclose(projected.sum(), expected.sum(), rtol=0., atol=1e-10)
    else:
        np.testing.assert_allclose(projected, expected, rtol=0., atol=1e-10)
        # Solid mass at the reference densities; thermal expansion changes only the cell density.
        np.testing.assert_allclose(mass_residual, 0., rtol=0., atol=2e-7)
    np.testing.assert_allclose(new_v @ new_phi, expected_pore, rtol=0., atol=1e-10)
    if hydraulic and case == 'closed':
        old_water = inventories(model, before['frame'], cfg)['mobile']
        new_water = inventories(model, after['frame'], cfg)['mobile']
        assert old_water > 0.
        np.testing.assert_allclose(new_water, old_water, rtol=1e-9, atol=0.)
    marker_error = (solid @ markers - expected) @ densities
    return dict(mass_before=float(original @ densities),
                expected_mass_change=float((expected-original) @ densities),
                solid_mass_residual=float(mass_residual),
                material_volume_errors=(projected-expected).tolist(),
                pore_volume_error=float(new_v @ new_phi-expected_pore),
                max_materials_in_new_cell=int(np.count_nonzero(new_f > 1e-12, axis=1).max()),
                marker_mass_residual=float(marker_error))


def positive_fraction(values):
    """Share of a simplex where the linear function with these vertex values is positive. The
    zero on an edge between the extreme values splits the simplex in two, each in proportion
    to its part of that edge."""
    low, high = int(np.argmin(values)), int(np.argmax(values))
    if values[high] <= 0.:
        return 0.
    if values[low] >= 0.:
        return 1.
    share = values[high]/(values[high] - values[low])
    upper, lower = values.copy(), values.copy()
    upper[low] = 0.
    lower[high] = 0.
    return share*positive_fraction(upper) + (1. - share)*positive_fraction(lower)


def check_plane(exe, out, dim):
    """Seed a unit box with the exact cut fractions of a tilted planar contact, restart it for
    one MMG remesh of every cell, and compare the new fractions with the contact's cut fractions
    of the new cells."""
    normal = np.array([.3, .2, 1.][-dim:])
    normal /= np.linalg.norm(normal)
    point = np.array([.5, .5, -.43][-dim:])
    cut = lambda x, cells: np.array([positive_fraction((x[cell] - point) @ normal) for cell in cells])
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1', has_marker_output='yes')
    cfg['mesh'].update(zlength='1', resolution='.05' if dim == 2 else '.0625', smallest_size='1',
                       largest_size='1', min_quality='.99', conservative_material_remap='true')
    cfg['control'].update(gravity='0', fixed_dt='.0001', has_PT='false', is_quasi_static='false',
                          has_hydraulic_diffusion='false', has_thermal_diffusion='false')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false', mattype_option='1',
                     num_mattype_layers='2', layer_mattypes='[0, 1]', mattype_layer_depths='[.5]')
    cfg['mat'].update(num_materials='2', rho0=json.dumps(DENSITY.tolist()), alpha='[0]')
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '1', f'vbc_val_{side}': '0',
                          f'hbc_{side}': '0', f'stress_bc_{side}': '0'})
    run_des(exe, out, 'seed', cfg)
    seed = Dynearthsol(str(out/'seed'))
    first = cut(seed.read_field(0, 'coordinate'), seed.read_field(0, 'connectivity'))
    edit_checkpoint(out/'seed.save.000000',
                    add={'material volume fractions': np.column_stack([first, 1. - first]).ravel()})

    cfg['sim'].update(modelname='model', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    log = run_des(exe, out, 'model', cfg).stdout
    assert log.count('New mesh (MMG):') == 1
    model = Dynearthsol(str(out/'model'))
    _, before, after = [r for r in scan_frames(model.modelname) if r['steps'] == 1]
    _, _, old_v, _, old_f, _, _ = snapshot(model, before['frame'], True, False)
    x, cells, volumes, _, fractions, _, _ = snapshot(model, after['frame'], True, False)
    np.testing.assert_array_equal(old_f[:, 0], first)
    np.testing.assert_allclose(volumes @ fractions, old_v @ old_f, rtol=0., atol=1e-12)
    error = float(volumes @ np.abs(fractions[:, 0] - cut(x, cells)))
    # Fitted normals recover the plane in every old cell it crosses.
    assert error < 1e-8, error
    return dict(volume_error=error)


def check_mixed_hydraulic_strain(exe, out):
    # Dry markers do not resolve the porous material carried by the cell fractions.
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', has_marker_output='yes')
    cfg['mesh'].update(zlength='1', resolution='.22', smallest_size='.22', largest_size='1',
                       min_quality='.01', conservative_material_remap='true')
    cfg['control'].update(gravity='0', fixed_dt='.0001', has_PT='false', is_quasi_static='false',
                          has_moving_mesh='true', has_hydraulic_diffusion='true',
                          has_poroelastic_pressure_feedback='true', has_thermal_diffusion='false',
                          damping_option='0')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     porosity_by_mattype='[0, .3]')
    cfg['mat'].update(num_materials='2', rho0='[2650, 2650]', alpha='[0]',
                      hydraulic_perm='[0]', biot_coeff='[0, 1]')
    for face in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{face}': '1', f'vbc_val_{face}': '0',
                          f'hbc_{face}': '0', f'stress_bc_{face}': '0'})
    run_des(exe, out, 'seed', cfg)
    seed = Dynearthsol(str(out/'seed'))
    x, cells = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    center = x[cells].mean(axis=1)
    fraction = np.broadcast_to([.5, .5], (len(cells), 2)).ravel()
    initial_trace = .003 * np.sin(7 * center[:, 0] + 5 * center[:, -1])

    def varying_trace(strain):
        strain[:, 0] = initial_trace
        return strain

    edit_checkpoint(out/'seed.save.000000', replace={'strain': varying_trace, 'porosity': .15},
                    add={'material volume fractions': fraction})
    cfg['sim'].update(modelname='remap', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    cfg['mesh']['min_quality'] = '.99'
    log = run_des(exe, out, 'remap', cfg).stdout
    assert log.count('New mesh (MMG):') == 1, log
    model = Dynearthsol(str(out/'remap'))
    assert model.ndims == 2
    _, before, after = [row for row in scan_frames(model.modelname) if row['steps'] == 1]
    assert before['time'] == after['time']
    x, donors, strain = (model.read_field(before['frame'], name) for name in
        ('coordinate', 'connectivity', 'strain'))
    y, recipients, remapped, fractions, markers = (model.read_field(after['frame'], name) for name in
        ('coordinate', 'connectivity', 'strain', 'material volume fractions', 'markerset.mattype'))
    np.testing.assert_array_equal(markers, 0)
    np.testing.assert_allclose(fractions.reshape(-1, 2), .5, rtol=0, atol=1e-10)
    old_trace = strain[:, :model.ndims].sum(axis=1)
    actual = remapped[:, :model.ndims].sum(axis=1)
    volumes = simplex_volumes(y, recipients)
    expected = np.zeros(len(recipients))
    covered = np.zeros(len(recipients))
    local_conn = np.arange(model.ndims + 1)[None, :]
    for j, cell in enumerate(recipients):
        for i, donor in enumerate(donors):
            for part in intersection_simplices(x[donor], y[cell]):
                volume = simplex_volumes(part, local_conn)[0]
                expected[j] += volume * old_trace[i]
                covered[j] += volume
    expected /= volumes
    np.testing.assert_allclose(covered, volumes, rtol=1e-10, atol=0)
    assert np.ptp(expected) > .001
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-11)
    return dict(max_strain_error=float(np.abs(actual - expected).max()))


def check_unsaturated_material(exe, out, dim):
    # Both saturation laws contribute to the same element even though every marker is type 0.
    porosities = np.array([.15, .35])
    permeability = np.array([1e-10, 3e-10])
    laws = [SaturationLaw('gardner', 5e-5, 0., .05), SaturationLaw('gardner', 1.5e-4, 0., .25)]
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='0', has_marker_output='yes')
    cfg['mesh'].update(zlength='1', resolution='.25', smallest_size='.25', largest_size='1')
    cfg['control'].update(gravity='0', fixed_dt='.01', has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_poroelastic_pressure_feedback='false',
                          has_thermal_diffusion='false')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     porosity_by_mattype=json.dumps(porosities.tolist()),
                     pore_pressure_option='2', pore_pressure_value='-15000')
    bulk, shear, fluid_bulk = 1e7, 1e7, 2.17e9
    cfg['mat'].update(num_materials='2', rho0='[2650]', bulk_modulus=f'[{bulk}]',
                      shear_modulus=f'[{shear}]', fluid_bulk_modulus=f'[{fluid_bulk}]',
                      biot_coeff='[1]', hydraulic_perm=json.dumps(permeability.tolist()),
                      pore_saturation_option='[3, 3]', pore_saturation_alpha='[5e-5, 1.5e-4]',
                      pore_saturation_residual='[.05, .25]', pore_saturation_storage_option='1')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0', stress_bc='0')
    run_des(exe, out, 'seed', cfg)
    seed = Dynearthsol(str(out/'seed'))
    x, cells = (seed.read_field(0, name) for name in ('coordinate', 'connectivity'))
    f = .5 + .25 * np.sin(5. * x[cells, 0].mean(axis=1))
    fractions = np.column_stack((f, 1. - f))
    initial_pressure = -1e4 * (1. + x[:, 0])
    edit_checkpoint(out/'seed.save.000000',
                    replace={'pore pressure': initial_pressure, 'porosity': fractions @ porosities},
                    add={'material volume fractions': fractions.ravel()})

    cfg['mesh'].update(min_quality='.99', conservative_material_remap='true')
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['sim'].update(modelname='flow', max_steps='2', is_restarting='yes',
                      restarting_from_modelname='seed', restarting_from_frame='0')
    log = run_des(exe, out, 'flow', cfg).stdout
    assert log.count('New mesh (MMG):') == 2, log

    model = Dynearthsol(str(out/'flow'))
    rows = scan_frames(model.modelname)
    before_first_remesh = next(row['frame'] for row in rows if row['steps'] == 1)
    assert not np.array_equal(model.read_field(before_first_remesh, 'pore pressure'), initial_pressure)
    def saturation(weights, p):
        return sum(weights[:, m, None] * law.sat(p) for m, law in enumerate(laws))

    def water_content(state, nodal_pressure):
        cells, volumes, phi, phi0, weights = state
        p = nodal_pressure[cells]
        sat = saturation(weights, p)
        # With alpha=1 and mechanical feedback off, the reduced capacity is
        # the fixed-stress compliance plus fluid compressibility in the water.
        storage = 1. / mean_stress_modulus(dim, bulk, shear) + (phi0/fluid_bulk)[:, None] * sat
        content = storage * p + phi[:, None] * (sat - 1.)
        return volumes @ content.mean(axis=1)

    previous = None
    flow_errors = []
    remap_errors = []
    for row in rows:
        def read(name):
            return model.read_field(row['frame'], name)

        x, cells = read('coordinate'), read('connectivity')
        pressure = read('pore pressure')
        p = pressure[cells]
        assert np.max(p) < 0
        np.testing.assert_array_equal(read('markerset.mattype'), 0)
        f = read('material volume fractions').reshape(-1, 2)
        assert np.all(f >= 0.) and np.any(np.all(f > 0., axis=1))
        np.testing.assert_allclose(f.sum(axis=1), 1., rtol=0., atol=1e-12)
        phi0 = f @ porosities
        weights = f * porosities / phi0[:, None]
        se = sum(weights[:, m, None] * law.se(p) for m, law in enumerate(laws))
        sat = saturation(weights, p)
        wet_resistance = sum(f[:, m, None] / (permeability[m] * law.kr(p)) for m, law in enumerate(laws))
        kr = np.sum(f / permeability, axis=1)[:, None] / wet_resistance
        for key, expected in (('effective pore saturation', se), ('pore saturation', sat),
                              ('relative permeability', kr)):
            np.testing.assert_allclose(read(key), expected.mean(axis=1), rtol=2e-12, atol=0.)

        state = cells, simplex_volumes(x, cells), read('porosity'), phi0, weights
        if previous is not None:
            old_step, old_state, old_pressure = previous
            before = water_content(old_state, old_pressure)
            if row['steps'] > old_step:
                # Explicit pressure advances before the mesh and pore volumes move.
                np.testing.assert_array_equal(cells, old_state[0])
                after = water_content(old_state, pressure)
                flow_errors.append(abs(after/before - 1.))
            else:
                after = water_content(state, pressure)
                remap_errors.append(abs(after/before - 1.))
        previous = row['steps'], state, pressure
    assert max(flow_errors) < 1e-9, flow_errors
    assert max(remap_errors) < 1e-9, remap_errors

    after_first_remesh = [row['frame'] for row in rows if row['steps'] == 1][-1]
    cfg['sim'].update(modelname='resumed', restarting_from_modelname='flow',
                      restarting_from_frame=str(after_first_remesh))
    run_des(exe, out, 'restart', cfg)
    payloads = compare_continuation(out, 'flow', Dynearthsol(str(out/'resumed')))
    assert payloads > 0
    return dict(max_relative_flow_error=float(max(flow_errors)),
                max_relative_remap_error=float(max(remap_errors)), exact_restart_payloads=payloads)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    parser.add_argument('--hydraulic', action='store_true')
    parser.add_argument('--num-materials', type=int, default=2)
    parser.add_argument('--compact-layers', action='store_true',
                        help='Stack thin layers on a fixed mesh with denser marker sampling.')
    parser.add_argument('--thermal-expansion', action='store_true',
                        help='Give each material a thermal expansivity and the domain a varying temperature.')
    args = parser.parse_args()
    if args.num_materials < 2:
        parser.error('--num-materials must be at least 2')
    result = {case: check_case(args.exe, args.out/case, args.ndims, case, args.hydraulic,
                               args.num_materials, compact_layers=args.compact_layers,
                               thermal_expansion=args.thermal_expansion)
              for case in ('closed', 'add', 'cut')}
    assert max(abs(row['marker_mass_residual']) for row in result.values()) > 1.e-6
    result['plane'] = check_plane(args.exe, args.out/'plane', args.ndims)
    if args.hydraulic and args.num_materials == 2 and not args.thermal_expansion:
        if args.ndims == 2:
            result['mixed_hydraulic_strain'] = check_mixed_hydraulic_strain(args.exe, args.out/'mixed-strain')
        result['unsaturated_material'] = check_unsaturated_material(args.exe, args.out/'unsaturated', args.ndims)
    print(json.dumps(result, indent=2, allow_nan=False))
