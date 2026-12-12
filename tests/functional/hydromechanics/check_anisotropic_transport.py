#!/usr/bin/env python3
"""Compare two transient Darcy and Fourier modes with analytical decay."""

import argparse
from pathlib import Path
import sys

import numpy as np

from des_case import ROOT, expect_exit, mean_stress_modulus, read_config, run_model, write_json
from des_test_utils import edit_checkpoint

sys.path.insert(0, str(ROOT))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--dimension', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    executable, folder = args.executable.resolve(), args.output.resolve()
    folder.mkdir(parents=True)
    dim = args.dimension
    diffusivity, phi, bulk, shear, fluid_bulk, mu = 0.04, 0.3, 1e7, 1e7, 2.17e9, 1.002e-3
    storage = phi/fluid_bulk + 1/mean_stress_modulus(dim, bulk, shear)
    cfg = read_config(ROOT/'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(max_steps='1')
    cfg['mesh'].update(meshing_elem_shape='1', resolution='.05', largest_size='.05',
                       smallest_size='.05', ylength='.05' if dim == 3 else '1')
    cfg['control'].update(has_PT='false', is_quasi_static='true', fixed_dt='.001',
                          characteristic_speed='1e-5', inertial_scaling='1e5',
                          has_poroelastic_pressure_feedback='false', gravity='0')
    cfg['ic'].update(porosity_by_mattype=f'[{phi}]', pore_pressure_option='2',
                     pore_pressure_value='0', weakzone_option='0', has_body_force_adjustment='false')
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '3', f'vbc_val_{side}': '0', f'hbc_{side}': '0'})
    cfg['bc'].update(hbc_z1='2', hbc_val_z1='0', stress_bc_z1='0',
                     surface_temperature='300', mantle_temperature='300')
    cfg['mat'].update(rho0='[1000]', alpha='[0]', heat_capacity='[1]', therm_cond='[40]',
                      bulk_modulus=f'[{bulk}]', shear_modulus=f'[{shear}]', fluid_bulk_modulus=f'[{fluid_bulk}]',
                      fluid_rho0='[1000]', fluid_heat_capacity='[1]',
                      fluid_visc=f'[{mu}]', hydraulic_perm=f'[{mu*storage*diffusivity}]',
                      ti_permeability_ratios='[1, 3]', ti_conductivity_ratios='[3, 1]')
    cfg['mat']['pore_saturation_option'] = '[1]'
    expect_exit(executable, folder, 'partial-saturation', cfg, 11,
                message='TI rheology and permeability tensors require fully saturated pores.')
    del cfg['mat']['pore_saturation_option']
    seed = run_model(executable, folder, cfg, 'seed')
    assert seed.ndims == dim
    x = seed.read_field(0, 'coordinate')
    vertical = np.cos(np.pi/2*(x[:, -1]+1))
    vertical[np.isclose(x[:, -1], 0)] = 0
    modes = np.column_stack([vertical, 0.35 * np.cos(np.pi*x[:, 0])*vertical])
    initial = modes.sum(axis=1)
    edit_checkpoint(folder/'seed.save.000000',
                    replace={'temperature': 300 + initial, 'pore pressure': 100 * initial})
    cfg['sim'].update(max_steps='500', output_step_interval='125', is_restarting='true',
                      restarting_from_modelname='seed', restarting_from_frame='0')
    model = run_model(executable, folder, cfg, 'fresh')
    final = model.frames[-1]
    time = model.time[-1]
    assert model.steps[-1] == 500 and np.isclose(time, 0.5)
    cfg['sim'].update(restarting_from_modelname='fresh', restarting_from_frame='2')
    resumed = run_model(executable, folder, cfg, 'resumed')
    assert resumed.steps[-1] == model.steps[-1] and resumed.time[-1] == time
    result = {}
    for name, offset, scale, plane, axis in (
            ('pore pressure', 0, 100, 1, 3), ('temperature', 300, 1, 3, 1)):
        field = (model.read_field(final, name)-offset)/scale
        np.testing.assert_array_equal(model.read_field(final, name),
                                      resumed.read_field(resumed.frames[-1], name))
        decay = diffusivity*np.pi**2*(plane*np.array([0, 1]) + axis/4)
        exact = modes @ np.exp(-time*decay)
        error = float(np.max(np.abs(field-exact)))
        assert error < 0.012, (name, error)
        result[name] = error
    write_json(folder/'summary.json', dict(dimension=dim, time=time, max_normalized_error=result))
    print(result)


if __name__ == '__main__':
    main()
