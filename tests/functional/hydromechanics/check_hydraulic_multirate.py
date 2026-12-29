#!/usr/bin/env python3
"""Check hydraulic subcycling and the automatic timestep with local time stepping."""

import argparse
from copy import deepcopy
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'benchmarks/poromechanics')]
from Dynearthsol import scan_frames
from check_content import analyze as fluid_balance
from check_explicit import saturated_block
from consolidation import make_config, reference_from_config
from des_case import expect_exit, reset_boundaries, run_model, write_json
from des_test_utils import simplex_volumes


def run(exe, folder, cfg, steps, ratio=None, dt=0, output_interval=1,
        local_time_stepping=True):
    cfg = deepcopy(cfg)
    cfg['sim'].update(max_steps=str(steps), output_step_interval=str(output_interval),
                      output_time_interval_in_yr='1')
    cfg['control']['fixed_dt'] = repr(dt)
    cfg['control']['has_local_time_stepping'] = str(local_time_stepping).lower()
    if ratio is not None:
        cfg['control']['hydraulic_dt_multiplier'] = str(ratio)
    cfg['debug'] = {'dt': 'true'}
    model = run_model(exe, folder, cfg, 'case')
    rows = scan_frames(model.modelname)
    assert rows[-1]['steps'] == steps, rows[-1]
    return model, rows


def substeps(folder):
    log = (folder/'case.log').read_text()
    return [int(n) for n in re.findall(r'Hydraulic substeps at step \d+: (\d+)', log)]


def compare(candidate, reference, step_ratio, fields, *, bit_exact=False, parallel_sums=False):
    model, rows = candidate
    parent, other = reference
    assert model.ndims == parent.ndims
    assert len(other) == 1 + (len(rows)-1)*step_ratio
    error = dict.fromkeys(fields, 0.)
    for a, b in zip(rows, other[::step_ratio]):
        np.testing.assert_allclose(a['time'], b['time'], rtol=0 if bit_exact else 2e-13, atol=0)
        for field in fields:
            first = model.read_field(a['frame'], field)
            second = parent.read_field(b['frame'], field)
            assert np.isfinite(first).all() and np.isfinite(second).all()
            if parallel_sums and field == 'fluid balance':
                # OpenMP can add nodal contributions in different orders. Use
                # the same reduction bound as the MPI field comparison.
                nodes = parent.meta(b['frame'])['nnode']
                limit = (nodes-1)*np.finfo(second.dtype).eps*np.max(np.abs(second))
                np.testing.assert_allclose(first, second, rtol=0, atol=limit)
            elif bit_exact:
                assert first.tobytes() == second.tobytes(), (field, a['steps'])
            error[field] = max(error[field], float(np.max(np.abs(first - second))))
    return error


def mass_error(folder):
    result, _ = fluid_balance(folder/'case.cfg')
    assert result['normalized_content_defect'] < 1e-9, result
    return result['normalized_content_defect']


def fast_flow(exe, folder, dim):
    """Check linear-storage pressure substeps on the globally synchronized path."""
    cfg = make_config(dim)
    cfg['control'].update(characteristic_speed='1e-15', has_thermal_diffusion='false')
    cfg['mat']['hydraulic_perm'] = '[1e-10]'
    _, rows = run(exe, folder/'single-step', cfg, 1, local_time_stepping=False)
    fine_dt = rows[1]['time']
    ratio, steps = 2, 48
    # Resolve the instantaneous load and the initial diffusion front at the
    # fine rate. Compare both rates from that same state during consolidation.
    start = 2*ratio*steps
    run(exe, folder/'initial-load', cfg, start, dt=fine_dt/2, local_time_stepping=False)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=str(folder/'initial-load'/'case'),
                      restarting_from_frame=str(start))
    reference = run(exe, folder/'fine', cfg, start+2*ratio*steps, dt=fine_dt/2,
                    local_time_stepping=False)
    candidate = run(exe, folder/'subcycled', cfg, start+steps, ratio, local_time_stepping=False)
    model, rows = candidate
    assert model.ndims == dim
    first_step = rows[1]['time']-rows[0]['time']
    np.testing.assert_allclose(first_step, ratio*fine_dt, rtol=1e-12)
    counts = substeps(folder/'subcycled')
    assert len(counts) == steps and max(counts) > 1, counts
    errors = compare(candidate, reference, 2*ratio, ('pore pressure',))
    exact = reference_from_config(cfg)
    assert errors['pore pressure'] < 0.02*exact.load, errors

    x = model.read_field(rows[0]['frame'], 'coordinate')
    volume = simplex_volumes(x, model.read_field(rows[0]['frame'], 'connectivity'))
    column_area = volume.sum()/exact.height
    settlement_error = 0.
    parent, baseline_rows = reference
    for a, b in zip(rows[1:], baseline_rows[2*ratio::2*ratio]):
        strain = model.read_field(a['frame'], 'strain')[:, dim-1]
        fine_strain = parent.read_field(b['frame'], 'strain')[:, dim-1]
        settlement_error = max(settlement_error, abs(volume @ (strain-fine_strain))/column_area)
    assert settlement_error < 0.01*exact.drained_settlement, settlement_error
    return dict(reference_steps=2*ratio*steps, coupled_steps=steps, hydraulic_substeps=sum(counts),
                start_s=rows[0]['time'], end_s=rows[-1]['time'], step_s=first_step,
                pressure_difference_pa=errors['pore pressure'], settlement_difference_m=settlement_error,
                fluid_budget_relative=mass_error(folder/'subcycled'))


def wave_limited(exe, folder, dim):
    # With local stepping disabled, check the global diffusion limit.
    cfg = saturated_block(dim)
    cfg['control'].update(is_quasi_static='false', has_moving_mesh='false',
                          is_using_mixed_stress='false', damping_option='0')
    cfg['mat'].update(hydraulic_perm='[5e-13]', fluid_visc='1e-3')
    cfg['bc'].update(vbc_z1='3', vbc_val_z1='-0.01', hbc_z1='2', hbc_val_z1='1000')
    steps, output_interval = 1024, 64
    default = run(exe, folder/'default', cfg, steps, output_interval=output_interval,
                  local_time_stepping=False)
    single = run(exe, folder/'explicit-default', cfg, steps, ratio=1, output_interval=output_interval,
                 local_time_stepping=False)
    faster = run(exe, folder/'raised-diffusion-limit', cfg, steps, ratio=32,
                 output_interval=output_interval, local_time_stepping=False)
    assert default[0].ndims == dim
    fields = ('pore pressure', 'fluid balance', 'stress', 'strain', 'velocity')
    log = (folder/'default'/'case.log').read_text()
    threads = re.search(r'OMP_NUM_THREADS=(\d+)', log)
    parallel = threads is not None and int(threads[1]) > 1
    balance_error = 0.
    for case in (single, faster):
        errors = compare(case, default, 1, fields, bit_exact=True, parallel_sums=parallel)
        balance_error = max(balance_error, errors['fluid balance'])
    counts = substeps(folder/'raised-diffusion-limit')
    assert counts == [1]*steps, (len(counts), max(counts, default=0))
    return dict(accepted_steps=steps, compared_frames=len(default[1]),
                bit_exact=balance_error == 0, max_balance_difference=balance_error)


def prescribed_flux(exe, folder, dim):
    """Integrate constant Neumann water flux through an LTS/RKL pressure update."""
    cfg = saturated_block(dim)
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    # Keep the 2D case large enough to exercise the parallel pressure-node
    # update on GPU builds; the 3D mesh already exceeds that size at .06.
    resolution = '.04' if dim == 2 else '.06'
    cfg['mesh'].update(resolution=resolution, smallest_size=resolution, largest_size=resolution)
    cfg['control'].update(fluid_mass_option='1', porosity_evolution_option='1',
                          has_poroelastic_pressure_feedback='true', fixed_dt='.01',
                          has_PT='false', has_local_time_stepping='true')
    cfg['ic'].update(porosity_by_mattype='[.25]', pore_pressure_option='2', pore_pressure_value='0')
    cfg['mat'].update(hydraulic_perm='[1e-7]', fluid_bulk_modulus='1e8',
                      fluid_rho0='1000', fluid_visc='1e-3')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0')
    cfg['bc'].update(hbc_z1='3', hbc_val_z1='-1e-7')
    cfg['debug'] = {'dt': 'true'}

    model = run_model(exe, folder, cfg, 'case')
    assert model.ndims == dim
    assert len(model.read_field(1, 'coordinate')) >= 256, 'prescribed flux must reach the GPU node-update path'
    log = (folder/'case.log').read_text()
    assert re.search(r'Hydraulic (?:RKL2 stages|exponential stages) at step 1:', log), log[-2000:]

    balance = model.read_field(1, 'fluid mass balance')
    expected_inflow = 1000.*1e-7*.01
    np.testing.assert_allclose(balance[3], expected_inflow, rtol=2e-5, atol=1e-15)
    assert abs(balance[-1]) < 1e-13, balance
    assert np.all(model.read_field(1, 'fluid mass') >= 0)
    return dict(dimensions=dim, boundary_mass=balance[3], mass_residual=balance[-1])


def linear_flux(exe, folder, dim):
    """Compare two-clock linear Darcy flow to Euler at the same physical time."""
    cfg = saturated_block(dim)
    cfg['mesh'].update(resolution='.15', smallest_size='.15', largest_size='.15')
    cfg['control'].update(fluid_mass_option='0', has_poroelastic_pressure_feedback='false',
                          hydraulic_dt_multiplier='1')
    cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0, 1]',
                     mattype_layer_depths='[.5]', porosity_by_mattype='[.25, .25]')
    cfg['mat'].update(num_materials='2', hydraulic_perm='[1e-10, 1e-12]', biot_coeff='[1]',
                      fluid_bulk_modulus='1e7', fluid_visc='1e-3')
    cfg['bc'].update(hbc_x0='3', hbc_val_x0='-1e-7')
    duration = .02

    def solve(name, steps, local):
        model, rows = run(exe, folder/name, cfg, steps, dt=duration/steps,
                          output_interval=1, local_time_stepping=local)
        np.testing.assert_allclose(rows[-1]['time'], duration, rtol=1e-12)
        budget = sum(model.read_field(r['frame'], 'fluid balance') for r in rows[1:])
        np.testing.assert_allclose(budget[[0, 3]], duration*1e-7, rtol=1e-10)
        assert abs(budget[-1]) < 1e-18, budget
        return model.read_field(rows[-1]['frame'], 'pore pressure')

    coarse = solve('paired', 1, True)
    log = (folder/'paired'/'case.log').read_text()
    match = re.search(r'Local Darcy pairs at step 1: (\d+), fine elements (\d+)/(\d+)', log)
    assert match, log[-1200:]
    pairs, fine, total = map(int, match.groups())
    # A rank's local partition can place every element in the fine set.
    assert pairs > 0 and 0 < fine <= total, match.groups()
    # At the same physical time the refined solution must approach the
    # global Euler reference, even when there is only one tick per step.
    reference = solve('reference', 64, False)
    refined = solve('refined', 32, True)
    scale = np.linalg.norm(reference)
    error = np.linalg.norm(coarse-reference)/scale
    refined_error = np.linalg.norm(refined-reference)/scale
    assert refined_error < error < .05, (error, refined_error)
    return dict(pairs=pairs, fine=fine, total=total, pressure_error=error, refined_error=refined_error)


def fixed_pressure(exe, folder, dim):
    """Keep the fluid budget conservative while paired steps enforce pressure boundaries."""
    cfg = saturated_block(dim)
    cfg['mesh'].update(resolution='.15', smallest_size='.15', largest_size='.15')
    cfg['control'].update(fluid_mass_option='0', has_poroelastic_pressure_feedback='false',
                          hydraulic_dt_multiplier='1')
    cfg['mat'].update(hydraulic_perm='[1e-10]', fluid_bulk_modulus='1e7', fluid_visc='1e-3')
    cfg['ic'].update(pore_pressure_option='2', pore_pressure_value='0')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0')
    cfg['bc'].update(hbc_x0='2', hbc_val_x0='0', hbc_x1='2', hbc_val_x1='1000')

    model, rows = run(exe, folder, cfg, 1, dt=.02, local_time_stepping=True)
    assert model.ndims == dim
    log = (folder/'case.log').read_text()
    match = re.search(r'Local Darcy pairs at step 1: (\d+), fine elements (\d+)/(\d+)', log)
    assert match, log[-1200:]
    pairs, fine, total = map(int, match.groups())
    # A rank's local partition can place every element in the fine set.
    assert pairs > 0 and 0 < fine <= total, match.groups()
    balance = model.read_field(rows[-1]['frame'], 'fluid balance')
    scale = float(np.max(np.abs(balance[:4])))
    assert scale > 0, balance
    assert abs(balance[-1]) <= 1e-12*scale, (balance, 1e-12*scale)
    return dict(pairs=pairs, fine=fine, total=total, boundary_volume=balance[3],
                balance_residual=balance[-1], relative_balance_error=abs(balance[-1])/scale)


def thermal_flux(exe, folder, dim):
    """A prescribed inflow at the local temperature must carry its sensible heat."""
    from check_mass import configuration
    cfg = configuration()
    cfg['sim'].update(max_steps='1', output_step_interval='1')
    cfg['mesh'].update(resolution='.1', smallest_size='.1', largest_size='.1')
    cfg['control'].update(has_PT='false', gravity='0', fixed_dt='.002',
                          has_thermal_diffusion='true', has_darcy_heat_advection='true',
                          has_thermal_pressurization='true')
    cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0, 1]',
                     mattype_layer_depths='[.5]', porosity_by_mattype='[.25, .25]',
                     pore_pressure_option='2', pore_pressure_value='0')
    cfg['mat'].update(num_materials='2', hydraulic_perm='[3e-11, 1e-13]', fluid_visc='1e-3',
                      fluid_rho0='1000', therm_cond='[4]')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', stress_bc='0', hbc='0', tbc='0')
    cfg['bc'].update(hbc_x0='3', hbc_val_x0='-1e-6')
    cfg['debug'] = {'dt': 'true'}
    model = run_model(exe, folder, cfg, 'case')
    water = model.read_field(1, 'fluid mass balance')
    heat = model.read_field(1, 'sensible energy balance')
    assert 'Hydraulic local intervals' in (folder/'case.log').read_text()
    np.testing.assert_allclose(water[3], 2.e-6, rtol=2.e-5)
    np.testing.assert_allclose(heat[3], 4180*273*water[3], rtol=2.e-7)
    assert abs(water[-1]) < 1.e-12 and abs(heat[-1]) < 1.e-5
    return dict(boundary_mass=water[3], boundary_heat=heat[3],
                mass_residual=water[-1], heat_residual=heat[-1])


def unsupported_local_inputs(exe, folder, dim):
    """Refuse inputs that cannot use hydraulic local clocks in this version."""
    folder.mkdir(parents=True)
    base = make_config(dim)
    base['control'].update(has_local_time_stepping='true', has_PT='false', fluid_mass_option='1',
                           has_thermal_diffusion='false',
                           has_darcy_heat_advection='false', hydraulic_dt_multiplier='1')
    cases = []

    source = deepcopy(base)
    source['fluid_source'] = dict(num_wells='1', well_x='[0.5]', well_screen_top='[-0.25]',
                                  well_screen_bottom='[-0.75]', well_rate='[0]')
    if dim == 3:
        source['fluid_source']['well_y'] = '[0.5]'
    cases.append(('well', source, 'does not support fluid sources'))

    periodic = deepcopy(base)
    periodic['bc'].update(hbc_z0='2', num_hbc_period_z0='2',
                          hbc_period_z0_time_in_yr='[0,1]', hbc_period_z0_ratio='[1,0]')
    cases.append(('periodic-boundary', periodic, 'does not support a time-varying bc.hbc_z0'))

    linear_auto = deepcopy(base)
    linear_auto['control'].update(has_PT='false', fluid_mass_option='0', fixed_dt='0',
                                  hydraulic_dt_multiplier='0')
    cases.append(('linear-automatic', linear_auto,
                  'control.fluid_mass_option=1'))

    for name, cfg, message in cases:
        expect_exit(exe, folder, name, cfg, 11, message=message)
    return dict(rejected_inputs=[name for name, _, _ in cases])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('ndims', type=int, choices=(2, 3))
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True)
    report = {}
    for case in (linear_flux, fixed_pressure, thermal_flux, fast_flow, wave_limited, prescribed_flux):
        report[case.__name__] = case(args.executable.resolve(), output/case.__name__, args.ndims)
        print(case.__name__, report[case.__name__], flush=True)
    report['unsupported_local_inputs'] = unsupported_local_inputs(
        args.executable.resolve(), output/'unsupported-local-inputs', args.ndims)
    write_json(output/'summary.json', report)


if __name__ == '__main__':
    main()
