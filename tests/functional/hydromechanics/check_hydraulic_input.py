#!/usr/bin/env python3
"""Check hydraulic material inputs and the resulting initial undrained pressure."""

import copy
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
    cfg['ic'].update(porosity_option='0', undrained_uniaxial_load='1e5', weakzone_option='0',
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
        if name == 'omitted':
            legacy = copy.deepcopy(cfg)
            legacy['mat']['porosity'] = legacy['ic'].pop('porosity_by_mattype')
            legacy['ic']['excess_pore_pressure'] = legacy['ic'].pop('undrained_uniaxial_load')
            old = run_model(exe, folder, legacy, 'legacy-aliases', timeout=20)
            for frame in old.frames:
                for field in ('porosity', 'pore pressure', 'stress'):
                    np.testing.assert_array_equal(old.read_field(frame, field), model.read_field(frame, field))
    print(f'PASS: initialization pressure {pressures["omitted"]:.9g} Pa with omitted grain inputs; '
          f'{pressures["alpha"]:.9g} Pa with either finite-grain input or a consistent pair')

    cfg['mat']['biot_coeff'] = '[1]'
    expect_exit(exe, folder, 'inconsistent', cfg, 11, timeout=10,
                message='mat.biot_coeff and mat.bulk_modulus_s must satisfy alpha = 1 - Kd/Ks.')
    del cfg['mat']['biot_coeff']
    cfg['mat']['bulk_modulus_s'] = '[1e7]'
    cfg['ic'].update(undrained_uniaxial_load='0', porosity_by_mattype='[0]')
    solid = run_model(exe, folder, cfg, 'solid', timeout=20)
    np.testing.assert_array_equal(solid.read_field(1, 'pore pressure'), 0.)
    del cfg['mat']['bulk_modulus_s']
    del cfg['ic']['porosity_by_mattype']
    default_solid = run_model(exe, folder, cfg, 'omitted-porosity', timeout=20)
    np.testing.assert_array_equal(default_solid.read_field(1, 'pore pressure'), 0.)
    print('PASS: inconsistent pair rejected and zero-porosity solid runs without pressure')

    cfg['control']['porosity_evolution_option'] = '1'
    cfg['mat']['num_materials'] = '2'
    for porosity in (0, 1):
        cfg['ic']['porosity_by_mattype'] = f'[0.3,{porosity}]'
        expect_exit(exe, folder, f'evolving-endpoint-{porosity}', cfg, 11, timeout=10,
                    message=f'Material 1 has porosity {porosity}.')
    print('PASS: linear evolving porosity rejects both endpoints and identifies the material')


def check_saturation_inputs(exe, folder, base):
    """Hydrostatic initial pressure reaches into suction, and the undrained load applies only
    where every loaded node stays at or above its law's air-entry pressure."""
    cfg = read_config(base)
    cfg['sim']['max_steps'] = '1'
    cfg['control'].update(has_PT='false', gravity='10', fixed_dt='.01')
    # Water table at the base of the 1 m column: up to 10 kPa suction above it.
    cfg['ic'].update(pore_pressure_option='0', hydrostatic_head='-1', weakzone_option='0',
                     has_body_force_adjustment='false')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0', stress_bc='0')
    cfg['mat'].update(pore_saturation_option='[1]', pore_saturation_alpha='[1e-4]', pore_saturation_n='[2]')
    model = run_model(exe, folder, cfg, 'unsaturated-suction', timeout=20)
    z = model.read_field(0, 'coordinate')[:, -1]
    hydrostatic = -1000*10*(z+1)
    assert hydrostatic.min() < -9e3
    np.testing.assert_allclose(model.read_field(0, 'pore pressure'), hydrostatic, rtol=1e-13, atol=1e-9)
    loaded = copy.deepcopy(cfg)
    loaded['ic']['undrained_uniaxial_load'] = '1e5'
    expect_exit(exe, folder, 'unsaturated-suction-load', loaded, 11, timeout=10, message='air entry')
    # Brooks-Corey stays saturated above -1/alpha = -100 kPa.
    loaded['mat'].update(pore_saturation_option='[2]', pore_saturation_alpha='[1e-5]')
    model = run_model(exe, folder, loaded, 'unsaturated-saturated-load', timeout=20)
    phi, kd, g, kf, load = .3, 1e7, 1e7, 2.17e9, 1e5
    excess = load / ((kd+4*g/3)*phi/kf + 1)
    np.testing.assert_allclose(model.read_field(0, 'pore pressure'), hydrostatic+excess, rtol=1e-13)
    print('PASS: partial saturation rejects undrained loading below air entry and keeps it above')


def main():
    exe = Path(sys.argv[1]).resolve()
    cases = [('biot_coeff', 0.2),
             ('biot_coeff', 1.1), ('failure_pressure_coeff', -0.1),
             ('bulk_modulus', 0), ('shear_modulus', -1),
             ('hydraulic_perm', -1)]
    base = ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg'
    with tempfile.TemporaryDirectory(prefix='des-hydraulic-input-') as tmp:
        for hydraulic in ('true', 'false'):
            for porosity in (-0.1, 1.1):
                cfg = read_config(base)
                cfg['control']['has_hydraulic_diffusion'] = hydraulic
                cfg['ic']['porosity_by_mattype'] = f'[{porosity}]'
                expect_exit(exe, tmp, 'invalid-porosity', cfg, 11, timeout=10,
                            message='Initial porosity must be between 0 and 1.')
        for key, value in cases:
            cfg = read_config(base)
            cfg['mat'][key] = f'[{value}]'
            expect_exit(exe, tmp, 'invalid', cfg, 11, timeout=10,
                        message='Invalid hydraulic properties for material 0')
        bad_scalars = dict(fluid_rho0='-1', fluid_alpha='nan', fluid_bulk_modulus='0',
                           fluid_visc='0', fluid_heat_capacity='0')
        lists = ('[1]', '[1,1]', '[1,2]')
        for key, invalid in bad_scalars.items():
            cfg = read_config(base)
            for value in (*lists, invalid):
                cfg['mat'][key] = value
                expect_exit(exe, tmp, 'invalid-fluid', cfg, 11, timeout=10, message=key)
        for ks in (0, 9e6):
            cfg = read_config(base)
            cfg['mat']['bulk_modulus_s'] = f'[{ks}]'
            expect_exit(exe, tmp, 'invalid-grain-bulk', cfg, 11, timeout=10,
                        message='Hydraulics requires 0 < bulk_modulus <= bulk_modulus_s')
        invalid_keys = (
            ('mat', 'porosity', '[0.2]', 'Specify only ic.porosity_by_mattype or mat.porosity.'),
            ('ic', 'porosity_option', '1', 'ic.porosity_option must be 0'),
            ('ic', 'porosity', '[0.2]', "unrecognised option 'ic.porosity'"),
            ('mat', 'derive_biot_coeff_from_bulk_moduli', 'true',
             "unrecognised option 'mat.derive_biot_coeff_from_bulk_moduli'"),
            ('fluid_source', 'point_unit', 'm', "unrecognised option 'fluid_source.point_unit'"),
        )
        for section, key, value, message in invalid_keys:
            cfg = read_config(base)
            if section not in cfg:
                cfg.add_section(section)
            cfg[section][key] = value
            expect_exit(exe, tmp, 'invalid-key', cfg, 11, timeout=10, message=message)
        cfg = read_config(base)
        cfg['ic'].update(undrained_uniaxial_load='1', excess_pore_pressure='1')
        expect_exit(exe, tmp, 'duplicate-load', cfg, 11, timeout=10,
                    message='Specify only ic.undrained_uniaxial_load or ic.excess_pore_pressure.')
        extra = [
            ('mat', {'critical_porosity': '[0]', 'critical_state_porosity': '[0]'},
             'Specify only mat.critical_state_porosity or mat.critical_porosity.'),
            ('mat', {'critical_state_porosity': '[-.1]'}, 'mat.critical_state_porosity'),
            ('mat', {'critical_state_porosity': '[1]'}, 'mat.critical_state_porosity'),
            ('mat', {'critical_state_porosity': '[.4]'}, 'mat.critical_state_porosity'),
            ('mat', {'permeability_evolution_option': '3'}, None),
            ('mat', {'permeability_evolution_option': '1'}, 'Evolving permeability requires control.porosity_evolution_option=1'),
            ('mat', {'permeability_evolution_option': '2'}, 'Evolving permeability requires control.porosity_evolution_option=1'),
            ('mat', {'permeability_exponent': '[0]'}, None),
            ('mat', {'permeability_exponent': '[-1]'}, None),
            ('mat', {'permeability_exponent': '[nan]'}, None),
            ('mat', {'permeability_exponent': '[inf]'}, None),
            ('mat', {'pore_recovery_time': '[-1]'}, None),
            ('mat', {'pore_recovery_time': '[nan]'}, None),
            ('mat', {'pore_recovery_time': '[inf]'}, None),
            ('mat', {'pore_recovery_temperature': '[0]'}, None),
            ('mat', {'pore_recovery_temperature': '[nan]'}, None),
            ('mat', {'pore_recovery_energy': '[-1]'}, None),
            ('mat', {'pore_recovery_energy': '[inf]'}, None),
            ('mat', {'pore_recovery_time': '[1]', 'porosity_evolution_option': '0'}, None),
            ('mat', {'pore_recovery_time': '[1]', 'porosity_evolution_option': '1'}, None),
            ('mat', {'dual_porosity_exchange': '[1]', 'dual_porosity_storage': '[0]'}, None),
            ('mat', {'dual_porosity_exchange': '[-1]'}, None),
            ('bc', {'hbc_z1': '4'}, 'Hydraulic boundary types must be 0, 1, 2 or 3'),
            ('bc', {'hbc_z1': '0', 'hbc_reference_depth_z1': '0'}, 'requires boundary type 2'),
            ('bc', {'hbc_z1': '2', 'hbc_reference_depth_z1': 'inf'}, 'finite depth'),
            ('bc', {'num_hbc_period_z1': '2', 'hbc_period_z1_time_in_yr': '[1,0]',
                    'hbc_period_z1_ratio': '[1,1]'}, 'bc.hbc_period_z1_time_in_yr must be non-decreasing'),
            ('control', {'has_thermal_pressurization': 'true', 'has_thermal_diffusion': 'false'}, None),
            ('ic', {'hydrostatic_head': 'nan'}, None),
            ('ic', {'hydrostatic_head': 'inf'}, None),
            ('ic', {'hydrostatic_head': '-inf'}, None),
            ('mat', {'pore_saturation_option': '[4]'}, None),
            ('mat', {'pore_saturation_option': '[1]', 'pore_saturation_alpha': '[0]'}, None),
            ('mat', {'pore_saturation_option': '[1]', 'pore_saturation_n': '[1]'}, None),
            ('mat', {'pore_saturation_option': '[2]', 'pore_saturation_n': '[0]'}, None),
            ('mat', {'pore_saturation_option': '[3]', 'pore_saturation_residual': '[1]'}, None),
            ('mat', {'pore_saturation_storage_option': '2'}, 'mat.pore_saturation_storage_option must be 0 or 1'),
            # Incompressible grains (biot_coeff 1) and Sr = 0 leave no storage at residual saturation.
            ('mat', {'pore_saturation_option': '[1]', 'pore_saturation_storage_option': '1'},
             'mat.pore_saturation_storage_option = 1 requires'),
            # Valid laws in combinations whose content balance is not implemented.
            ('mat', {'pore_saturation_option': '[1]', 'pore_saturation_n': '[1.6]', 'porosity_evolution_option': '1'}, None),
            ('mat', {'pore_saturation_option': '[3]', 'dual_porosity_storage': '[1e-9]', 'dual_porosity_exchange': '[1e-6]'}, None),
        ]
        for section, updates, message in extra:
            cfg = read_config(base)
            if 'porosity_evolution_option' in updates:
                updates = updates.copy()
                cfg['control']['porosity_evolution_option'] = updates.pop('porosity_evolution_option')
            cfg[section].update(updates)
            expect_exit(exe, tmp, 'invalid', cfg, 11, timeout=10, message=message)
        cfg = read_config(base)
        cfg['mat']['pore_saturation_option'] = '[1]'
        cfg['ic']['porosity_by_mattype'] = '[0]'
        expect_exit(exe, tmp, 'invalid', cfg, 11, timeout=10)
        cfg = read_config(base)
        cfg['control']['has_hydraulic_diffusion'] = 'false'
        cfg['sim'].update(has_derived_fields='yes', derived_fields='[darcy-flux]')
        expect_exit(exe, tmp, 'invalid', cfg, 11, timeout=10,
                    message='sim.derived_fields = darcy-flux requires has_hydraulic_diffusion=true or compaction flow.')
        fluid_cases = len(bad_scalars)*(len(lists)+1)
        count = len(cases) + len(extra) + len(invalid_keys) + 9 + fluid_cases
        print(f'PASS: {count} invalid hydraulic inputs rejected before initialization')
        check_biot_inputs(exe, Path(tmp), base)
        check_saturation_inputs(exe, Path(tmp), base)


if __name__ == '__main__':
    main()
