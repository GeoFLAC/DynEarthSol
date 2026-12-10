#!/usr/bin/env python3
"""Check hydrostatic and excess-pressure initialization, equilibrium and restart.

Usage: check_reference_density.py EXECUTABLE OUTPUT_DIRECTORY
The output directory is new; retain its inputs, logs and physical output.
"""

from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol


from des_case import digest, read_config, reset_boundaries, restart_check, run_model, write_json
from des_test_utils import checkpoint_arrays, compare_continuation


def initial_loading(exe, output, gravity):
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim']['max_steps'] = '1'
    cfg['control'].update(has_PT='false', gravity=str(gravity), fixed_dt='0.01')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0')
    prescribed = 20000
    cfg['bc'].update(stress_bc_z1='0', hbc_x0='1', hbc_z1='2', hbc_val_z1=str(prescribed))
    cfg['ic'].update(undrained_uniaxial_load='1e5', has_body_force_adjustment='false', weakzone_option='0',
                     porosity_by_mattype='[0.3, 0.25]')
    del cfg['mat']['biot_coeff']
    cfg['mat'].update(num_materials='2', mattype_ref='1', bulk_modulus='[1e7, 2e9]',
                      shear_modulus='[1e7, 1.5e9]',
                      fluid_rho0='[1000, 1200]', fluid_bulk_modulus='[2.17e9, 2e9]',
                      bulk_modulus_s='[37e9, 5e9]')
    output.mkdir()
    model = run_model(exe, output, cfg, 'loading')
    coord = model.read_field(0, 'coordinate')
    z = coord[:, -1]
    pressure = model.read_field(0, 'pore pressure')
    storage = 0.25/2e9 + (0.6-0.25)/5e9
    modulus = 2e9 + 4*1.5e9/3
    excess = 0.6*1e5/(modulus*storage + 0.6**2)
    hydrostatic = -1200*gravity*z
    expected = hydrostatic + excess
    top = z == 0
    held = (coord[:, 0] == 0) & ~top
    assert top.any() and held.any() and (~(top | held)).any()
    expected[held] = hydrostatic[held]
    expected[top] = prescribed
    np.testing.assert_allclose(pressure, expected, atol=1e-8, rtol=1e-12)
    return dict(reference_excess_pressure_Pa=excess,
                max_absolute_pressure_error_Pa=float(np.max(np.abs(pressure-expected))))


def viscous_equilibrium(exe, output, dim, gravity):
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['control'].update(has_PT='false', damping_option='0', is_quasi_static='false',
                          gravity=str(gravity), has_thermal_diffusion='false', fixed_dt='1e-4')
    cfg['ic'].update(has_body_force_adjustment='false', weakzone_option='0')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0')
    cfg['bc']['vbc_z1'] = '0'
    if gravity:
        cfg['bc'].update(vbc_z0='0', has_winkler_foundation='true')
    else:
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='12000')
    cfg['mat'].update(rheology_type='viscous', is_plane_strain=str(dim == 2).lower(),
                      biot_coeff='[0.6]', fluid_rho0='[1200]', hydraulic_perm='[1e-14]',
                      alpha='[0]', min_viscosity='1e6', max_viscosity='1e6')
    model = run_model(exe, output, cfg, 'fresh')
    assert model.ndims == dim and model.frames == [0, 1, 2, 3]
    cells = model.read_field(0, 'connectivity')
    z = model.read_field(0, 'coordinate')[:, -1]
    bulk_density = .7*2650 + .3*1200
    total = gravity*bulk_density*z[cells].mean(axis=1)
    water = -1200*gravity*z if gravity else np.full(len(z), 12000.)
    errors, speeds = [], []
    for frame in model.frames:
        velocity = model.read_field(frame, 'velocity')
        normal = model.read_field(frame, 'stress')[:, :dim]
        if dim == 2:
            yy = checkpoint_arrays(output/f'fresh.save.{frame:06d}', ['stressyy'])['stressyy']
            normal = np.column_stack((normal, yy))
        np.testing.assert_allclose(normal, np.broadcast_to(total[:, None], normal.shape), rtol=0, atol=1e-8)
        np.testing.assert_allclose(model.read_field(frame, 'pore pressure'), water, rtol=0, atol=1e-8)
        np.testing.assert_allclose(velocity, 0., rtol=0, atol=1e-13)
        errors.append(float(np.max(np.abs(normal - total[:, None]))))
        speeds.append(float(np.max(np.abs(velocity))))

    cfg['sim'].update(is_restarting='true', restarting_from_modelname='fresh', restarting_from_frame='1')
    resumed = run_model(exe, output, cfg, 'resumed')
    assert resumed.frames == [1, 2, 3]
    count = compare_continuation(output, 'fresh', resumed)
    return dict(ndims=dim, max_absolute_stress_error_Pa=max(errors),
                max_velocity_m_per_s=max(speeds), exact_restart_records=count)


def main():
    exe, output = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    output.mkdir(parents=True, exist_ok=False)
    summary = dict(executable=str(exe), executable_sha256=digest(exe), cases={})
    for density, head in ((800, 0), (1200, 0), (1200, .5)):
        cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
        cfg['mat']['fluid_rho0'] = f'[{density}]'
        cfg['control']['gravity'] = '10'
        name = f'rho-{density}'
        if head:
            cfg['ic']['hydrostatic_head'] = str(head)
            name += f'-head-{head}'
        case = output / name
        restart_check(exe, cfg, case, 3, 1, require_stationary=True, timeout=120)
        model = Dynearthsol(str(case / 'fresh'))
        dim = int(model.ndims)
        coordinate = model.read_field(0, 'coordinate')
        expected = density * 10 * (head - coordinate[:, -1])
        errors = []
        for frame in model.frames:
            pressure = model.read_field(frame, 'pore pressure')
            np.testing.assert_allclose(pressure, expected, atol=1e-6, rtol=1e-9)
            errors.append(float(np.max(np.abs(pressure - expected))))
        summary['cases'][name] = dict(ndims=dim, hydrostatic_head_m=head,
            max_absolute_pressure_error_Pa=max(errors),
            stationary_and_exact_restart=True)
    summary['initial_loading'] = initial_loading(exe, output/'initial-loading', gravity=10)
    summary['initial_loading_zero_gravity'] = initial_loading(exe, output/'initial-loading-zero-gravity',
                                                             gravity=0)
    for gravity in (0, 10):
        name = f'viscous-gravity-{gravity}'
        summary['cases'][name] = viscous_equilibrium(exe, output/name, dim, gravity)
    write_json(output / 'summary.json', summary)
    print('PASS: hydrostatic head, reference-material excess pressure and exact hydrostatic restart')


if __name__ == '__main__':
    main()
