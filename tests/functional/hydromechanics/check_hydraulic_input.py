#!/usr/bin/env python3
"""Check hydraulic material inputs and the resulting initial undrained pressure."""

from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from des_case import expect_exit, read_config, reset_boundaries, run_model


def check_biot_inputs(exe, folder, base):
    cfg = read_config(base)
    cfg['sim']['max_steps'] = '1'
    cfg['control'].update(has_PT='false', gravity='0', fixed_dt='.01')
    cfg['ic'].update(excess_pore_pressure='1e5', weakzone_option='0',
                     has_body_force_adjustment='false')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0', stress_bc='0')
    phi, kd, g, kf, load = .3, 1e7, 1e7, 2.17e9, 1e5
    pressures = {}
    for name, alpha, beta_s, opts in (
            ('omitted', 1., 0., {}),
            ('alpha', .6, 1/2.5e7, {'biot_coeff': '[0.6]'}),
            ('grain', .6, 1/2.5e7, {'bulk_modulus_s': '[2.5e7]'}),
            ('consistent', .6, 1/2.5e7, {'bulk_modulus_s': '[2.5e7]', 'biot_coeff': '[0.6]'})):
        cfg['mat'].pop('biot_coeff', None)
        cfg['mat'].pop('bulk_modulus_s', None)
        cfg['mat'].update(opts)
        model = run_model(exe, folder, cfg, name, timeout=20)
        storage = phi/kf + (alpha-phi)*beta_s
        pressure = alpha*load / ((kd+4*g/3)*storage + alpha**2)
        np.testing.assert_allclose(model.read_field(0, 'pore pressure'), pressure, rtol=1e-13)
        pressures[name] = pressure
    print(f'PASS: initialization pressure {pressures["omitted"]:.9g} Pa with omitted grain inputs; '
          f'{pressures["alpha"]:.9g} Pa with either finite-grain input or a consistent pair')

    cfg['mat']['biot_coeff'] = '[1]'
    expect_exit(exe, folder, 'inconsistent', cfg, 11, timeout=10,
                message='mat.biot_coeff and mat.bulk_modulus_s must satisfy alpha = 1 - Kd/Ks.')
    del cfg['mat']['biot_coeff']
    cfg['mat'].update(bulk_modulus_s='[1e7]', porosity='[0]')
    cfg['ic']['excess_pore_pressure'] = '0'
    solid = run_model(exe, folder, cfg, 'solid', timeout=20)
    np.testing.assert_array_equal(solid.read_field(1, 'pore pressure'), 0.)
    for key in ('bulk_modulus_s', 'porosity'):
        del cfg['mat'][key]
    default_solid = run_model(exe, folder, cfg, 'omitted-porosity', timeout=20)
    np.testing.assert_array_equal(default_solid.read_field(1, 'pore pressure'), 0.)
    print('PASS: inconsistent pair rejected and zero-porosity solid runs without pressure')


def main():
    exe = Path(sys.argv[1]).resolve()
    cases = [('biot_coeff', 0.2),
             ('biot_coeff', 1.1), ('failure_pressure_coeff', -0.1),
             ('bulk_modulus', 0), ('shear_modulus', -1),
             ('fluid_bulk_modulus', 0),
             ('fluid_visc', 0), ('fluid_rho0', -1), ('hydraulic_perm', -1)]
    base = ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg'
    with tempfile.TemporaryDirectory(prefix='des-hydraulic-input-') as tmp:
        for hydraulic in ('true', 'false'):
            for porosity in (-0.1, 1.1):
                cfg = read_config(base)
                cfg['control']['has_hydraulic_diffusion'] = hydraulic
                cfg['mat']['porosity'] = f'[{porosity}]'
                expect_exit(exe, tmp, 'invalid-porosity', cfg, 11, timeout=10,
                            message='Initial porosity must be between 0 and 1.')
        for key, value in cases:
            cfg = read_config(base)
            cfg['mat'][key] = f'[{value}]'
            expect_exit(exe, tmp, 'invalid', cfg, 11, timeout=10,
                        message='Invalid hydraulic properties for material 0')
        for ks in (0, 9e6):
            cfg = read_config(base)
            cfg['mat']['bulk_modulus_s'] = f'[{ks}]'
            expect_exit(exe, tmp, 'invalid-grain-bulk', cfg, 11, timeout=10,
                        message='Hydraulics requires 0 < bulk_modulus <= bulk_modulus_s')
        cfg = read_config(base)
        cfg['ic']['porosity'] = '[0.2]'
        expect_exit(exe, tmp, 'conflicting', cfg, 11, timeout=10,
                    message='Specify only ic.porosity or mat.porosity.')
        extra = [
            ({'hbc_z1': '4'}, 'Hydraulic boundary types must be 0, 1, 2 or 3'),
            ({'num_hbc_period_z1': '2', 'hbc_period_z1_time_in_yr': '[1,0]',
              'hbc_period_z1_ratio': '[1,1]'}, 'bc.hbc_period_z1_time_in_yr must be non-decreasing'),
        ]
        for updates, message in extra:
            cfg = read_config(base)
            cfg['bc'].update(updates)
            expect_exit(exe, tmp, 'invalid', cfg, 11, timeout=10, message=message)
        print(f'PASS: {len(cases) + len(extra) + 7} invalid hydraulic inputs rejected before initialization')
        check_biot_inputs(exe, Path(tmp), base)


if __name__ == '__main__':
    main()
