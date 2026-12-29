#!/usr/bin/env python3
"""Compare plastic strain and radiogenic power across an MMG remesh."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import edit_checkpoint, read_config, run_des, simplex_volumes


def check_case(parent, candidate, folder, dim, case):
    cfg = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1')
    cfg['mesh'].update(zlength='1', resolution='1', smallest_size='.25', largest_size='1',
                       min_quality='.99')
    saturated = case == 'saturated'
    if case == 'discontinuous' or saturated:
        cfg['mesh']['resolution'] = '.33'
    elif case == 'uniform':
        # Some points of the new elements then lie in none of the 4 old elements nearest to them.
        cfg['mesh']['resolution'] = '.1' if dim == 2 else '.5'
    cfg['control'].update(gravity='0', fixed_dt='.001', has_PT='false',
                          has_hydraulic_diffusion='false', has_thermal_diffusion='false')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false')
    if saturated:
        cfg['control'].update(has_hydraulic_diffusion='true', has_thermal_diffusion='true',
                              has_poroelastic_pressure_feedback='false')
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='0')
    thermal_contraction = case == 'thermal-contraction'
    expansivity = 3e-5 if thermal_contraction else 0.
    cfg['mat']['alpha'] = json.dumps([expansivity])
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '3', f'vbc_val_{side}': '0', f'hbc_{side}': '0',
                          f'stress_bc_{side}': '0'})
    volume_change = {'expansion': 1e-4, 'contraction': -1e-4, 'thermal-contraction': -1e-4}.get(case, 0.)
    side_shift = {'side-inflow': .05, 'side-profile-source': 1e-4}.get(case, 0.)
    stored_profile = case == 'side-profile-source'
    heating_inflow = 6e-9 if stored_profile else 2e-9
    if volume_change:
        # Translate the domain and restore the bottom to exercise added or removed volume.
        cfg['mesh'].update(remeshing_option='1', min_quality='.01', max_boundary_distortion='1e-9')
        velocity = repr(volume_change / cfg.getfloat('control', 'fixed_dt'))
        cfg['bc'].update(vbc_z0='1', vbc_z1='1', vbc_val_z0=velocity, vbc_val_z1=velocity)
        for side in ('x0', 'x1', 'y0', 'y1'):
            cfg['bc'][f'vbc_{side}'] = '1'
    if side_shift:
        cfg['mesh'].update(resolution='.25', min_quality='.01', smallest_size='.01')
        cfg['control'].update(is_quasi_static='no', fixed_dt='.0001', has_moving_mesh='false')
        # Preserve the entry source even when the heating in the model has changed.
        if stored_profile:
            cfg['mesh']['remeshing_option'] = '13'
            cfg['bc'].update(vbc_x0='1', vbc_val_x0='1')
    run_des(parent, folder, 'seed', cfg)
    seed = Dynearthsol(str(folder/'seed'))
    assert seed.ndims == dim
    x, cells = (seed.read_field(0, key) for key in ('coordinate', 'connectivity'))
    centers = x[cells].mean(axis=1)
    if case == 'discontinuous' or saturated:
        strain = np.where(centers[:, 0] - .25*centers[:, -1] < .63, .05, .45)
        heating = np.where(centers[:, 0] + .2*centers[:, -1] < .5, 1e-9, 4e-9)
        assert np.ptp(strain) > 0
        assert np.ptp(heating) > 0
    else:
        strain = np.full(len(cells), .25)
        heating = np.full(len(cells), 2e-9)
    seed_fields = {'plastic strain': strain, 'radiogenic source': heating}
    if saturated:
        seed_fields['porosity'] = np.where(heating == heating.max(), 0.6, 0.1)
    if thermal_contraction:
        # The checkpoint's floor temperature is 273 K, so restoring it changes density.
        seed_fields['temperature'] = 274.
    if side_shift:
        # Translate rigidly, then restore both lateral walls at remesh.
        speed = side_shift / cfg.getfloat('control', 'fixed_dt')

        def rigid_velocity(velocity):
            velocity[...] = 0.
            velocity[:, 0] = speed
            return velocity

        seed_fields['velocity'] = rigid_velocity
        cfg['mesh'].update(remeshing_option='13', max_boundary_distortion='1e-9')
        cfg['control']['has_moving_mesh'] = 'true'
        for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
            cfg['bc'][f'vbc_{side}'] = '1'
        cfg['bc'].update(vbc_val_x0=repr(speed), vbc_val_x1=repr(speed))
    edit_checkpoint(folder/'seed.save.000000', replace=seed_fields)
    checkpoint_fields = {'plstrain_remesh': strain}
    if stored_profile:
        checkpoint_fields['side_prof_elem_radiogenic_source.x0'] = heating_inflow
    edit_checkpoint(folder/'seed.save.000000', replace=checkpoint_fields)
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')

    stats = {}
    meshes = []
    for name, exe in (('parent', parent), ('candidate', candidate)):
        cfg['sim']['modelname'] = name
        if name == 'candidate':
            cfg['mesh'].update(conservative_plstrain_remap='true',
                               conservative_radiogenic_remap='true')
        log = run_des(exe, folder, name, cfg).stdout
        assert 'New mesh (MMG):' in log, log
        model = Dynearthsol(str(folder/name))
        assert model.ndims == dim
        _, before, after = [r for r in scan_frames(model.modelname) if r['steps'] == 1]
        assert before['time'] == after['time'] == cfg.getfloat('control', 'fixed_dt')
        totals, powers, masses, measures, counts, snapshots = [], [], [], [], [], []
        for row in (before, after):
            x, cells, values, density, source = (model.read_field(row['frame'], key) for key in
                                                ('coordinate', 'connectivity', 'plastic strain',
                                                 'density', 'radiogenic source'))
            if row is before:
                np.testing.assert_allclose(values, strain, rtol=0, atol=1e-12)
                np.testing.assert_array_equal(source, heating)
            if side_shift:
                offset = side_shift if row is before else 0.
                np.testing.assert_allclose([x[:, 0].min(), x[:, 0].max()], [offset, 1. + offset],
                                           rtol=0, atol=1e-10)
            volumes = simplex_volumes(x, cells)
            assert np.all(np.isfinite(values)) and np.all(volumes > 0)
            totals.append(float(volumes @ values))
            power_density = density * source
            if saturated:
                porosity = model.read_field(row['frame'], 'porosity')
                power_density *= 1. - porosity
            powers.append(float(volumes @ power_density))
            masses.append(float(volumes @ density))
            measures.append(float(volumes.sum()))
            counts.append(len(cells))
            snapshots.extend((x, cells))
        if case == 'uniform':
            np.testing.assert_allclose(values, strain[0], rtol=0, atol=1e-12)
        assert not np.array_equal(snapshots[0], snapshots[2])
        meshes.append(snapshots)
        np.testing.assert_allclose(measures, [1., 1. + volume_change], rtol=0, atol=1e-10)
        mass_change = masses[1] - masses[0]
        rho0 = json.loads(cfg['mat']['rho0'])[0]
        initial_density = rho0 * (1. - expansivity)
        if thermal_contraction:
            temperature = model.read_field(after['frame'], 'temperature')
            assert temperature.min() == 273. and temperature.max() == 274.
        else:
            np.testing.assert_allclose(mass_change, rho0 * volume_change, rtol=0, atol=1e-7)
        lost_volume = max(-volume_change, 0.) + side_shift
        expected = totals[0] - lost_volume * strain[0]
        expected_power = powers[0] + initial_density * heating[0] * volume_change
        if side_shift:
            expected_power += initial_density * (heating_inflow - heating[0]) * side_shift
        stats[name] = dict(relative_integral_change=totals[1]/totals[0] - 1,
                           relative_budget_error=(totals[1] - expected)/totals[0],
                           relative_power_budget_error=(powers[1] - expected_power)/powers[0],
                           mass_change=mass_change,
                           cells_before_after=counts)

    for a, b in zip(*meshes):
        np.testing.assert_array_equal(a, b)
    np.testing.assert_allclose(stats['candidate']['relative_budget_error'], 0, rtol=0, atol=1e-9)
    np.testing.assert_allclose(stats['candidate']['relative_power_budget_error'], 0, rtol=0, atol=1e-9)
    if thermal_contraction:
        np.testing.assert_allclose(density * source, initial_density * heating[0], rtol=1e-9, atol=0)
    else:
        upper = max(heating.max(), heating_inflow) if side_shift else heating.max()
        assert np.all(source >= heating.min() - 1e-15) and np.all(source <= upper + 1e-15)
    lower = 0. if volume_change > 0 or side_shift else strain.min()
    assert np.all(values >= lower - 1e-9) and np.all(values <= strain.max() + 1e-9)
    if volume_change > 0 or side_shift:
        assert values.min() < strain.min() - 1e-6
    if side_shift:
        left, right = x[cells, 0].min(axis=1), x[cells, 0].max(axis=1)
        retained = left >= side_shift - 1e-12
        partial = (left < side_shift - 1e-12) & (right > side_shift + 1e-12)
        assert retained.any() and partial.any()
        np.testing.assert_allclose(values[retained], strain[0], rtol=0, atol=1e-9)
        assert np.all(values[partial] > 0.)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    results = {name: check_case(args.parent, args.candidate, args.output/name, args.ndims, name)
               for name in ('uniform', 'discontinuous', 'expansion', 'contraction', 'thermal-contraction',
                            'side-inflow', 'side-profile-source', 'saturated')}
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
