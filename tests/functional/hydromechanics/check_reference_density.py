#!/usr/bin/env python3
"""Check hydrostatic and excess-pressure initialization and exact restart.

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


def initial_loading(exe, output):
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim']['max_steps'] = '1'
    cfg['control'].update(has_PT='false', gravity='10', fixed_dt='0.01')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0')
    cfg['bc']['stress_bc_z1'] = '0'
    cfg['ic'].update(excess_pore_pressure='1e5', has_body_force_adjustment='false', weakzone_option='0')
    cfg['mat'].update(num_materials='2', mattype_ref='1', bulk_modulus='[1e7, 2e9]',
                      shear_modulus='[1e7, 1.5e9]', porosity='[0.3, 0.25]', biot_coeff='[1, 0.6]',
                      fluid_rho0='[1000, 1200]', fluid_bulk_modulus='[2.17e9, 2e9]',
                      bulk_modulus_s='[37e9, 5e9]')
    output.mkdir()
    model = run_model(exe, output, cfg, 'loading')
    z = model.read_field(0, 'coordinate')[:, -1]
    pressure = model.read_field(0, 'pore pressure')
    storage = 0.25/2e9 + (0.6-0.25)/5e9
    modulus = 2e9 + 4*1.5e9/3
    excess = 0.6*1e5/(modulus*storage + 0.6**2)
    expected = -1200*10*z + excess
    np.testing.assert_allclose(pressure, expected, atol=1e-8, rtol=1e-12)
    return dict(reference_excess_pressure_Pa=excess,
                max_absolute_pressure_error_Pa=float(np.max(np.abs(pressure-expected))))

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
        coordinate = model.read_field(0, 'coordinate')
        expected = density * 10 * (head - coordinate[:, -1])
        errors = []
        for frame in model.frames:
            pressure = model.read_field(frame, 'pore pressure')
            np.testing.assert_allclose(pressure, expected, atol=1e-6, rtol=1e-9)
            errors.append(float(np.max(np.abs(pressure - expected))))
        summary['cases'][name] = dict(ndims=int(model.ndims), hydrostatic_head_m=head,
            max_absolute_pressure_error_Pa=max(errors),
            stationary_and_exact_restart=True)
    summary['initial_loading'] = initial_loading(exe, output/'initial-loading')
    write_json(output / 'summary.json', summary)
    print('PASS: hydrostatic head, reference-material excess pressure and exact hydrostatic restart')


if __name__ == '__main__':
    main()
