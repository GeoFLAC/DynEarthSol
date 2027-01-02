#!/usr/bin/env python3
"""Check that a run gives the same bits with any number of threads, and when it is repeated.

Each case holds sums over all nodes or elements: a rounded sum changes with the order in which the threads
add, so runs take 1, 2, 3 and again 3 threads. Every number of every frame and checkpoint must agree.
A restart after a remesh with three threads must continue a run with one thread in the same way.

Usage: check_thread_count.py EXECUTABLE OUTPUT_DIRECTORY
"""
from pathlib import Path
import sys

from check_earthquake_restart import configuration as earthquake
from des_test_utils import compare_continuation, fields, physical_differences, read_config, run_des

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS.parents[1]))
from Dynearthsol import Dynearthsol

THREADS = ('1', '2', '3', '3 again')

WATER = {
    'control': dict(has_hydraulic_diffusion='yes', has_poroelastic_pressure_feedback='yes'),
    'bc': dict(hbc_z1='1', hbc_x0='3', hbc_val_x0='-1e-9', has_water_loading='no'),
    'mat': dict(hydraulic_perm='[1e-14]', porosity='[0.1]'),
}
HEAT = {
    'control': dict(WATER['control'], fluid_mass_option='1', porosity_evolution_option='1',
                    has_thermal_pressurization='yes', has_darcy_heat_advection='yes'),
    'bc': dict(WATER['bc'], surface_temperature='273', mantle_temperature='573'),
    'mat': WATER['mat'],
}
COMPACTION = {   # the walls stretch creeping rock, and the surface moves pores
    'control': dict(porosity_evolution_option='3', surface_process_option='1', surface_diffusivity='1e-6',
                    hydraulic_dt_multiplier='100'),
    'bc': dict(hbc_z1='2', hbc_z0='3', hbc_val_z0='-1e-12', has_water_loading='no'),
    'ic': dict(porosity_option='1', porosity_by_mattype='[0.03]', porosity_blob_amplitude='0.06',
               pore_pressure_option='3'),
    'mat': dict(rheology_type='maxwell', permeability_evolution_option='3', permeability_reference_porosity='[0.05]',
                compaction_viscosity_ratio='[1e3]'),
}
PLATE = {   # much wider than high, so that each thread holds some of the top nodes
    'sim': dict(max_steps='200', output_step_interval='100'),
    'mesh': dict(quality_check_step_interval='100'),
    'bc': dict(vbc_z1='8', has_water_loading='no'),
}
CASES = {
    'adaptive damping': ('pt_remesh_restart.cfg', {'control': dict(PT_option='1', PT_relative_tolerance='1e-4')}),
    'linear water': ('2d-ep-irregular.cfg', WATER),
    'finite-density water and heat': ('2d-ep-irregular.cfg', HEAT),
    'compaction flow': ('2d-ep-irregular.cfg', COMPACTION),
    'rigid top plate': ('2d-ep-irregular.cfg', PLATE),
    'earthquake with its seismic moment': ('2d-ep-irregular.cfg', earthquake()),
}


def check_restart(exe, folder):
    base, changes = CASES['adaptive damping']
    cfg = read_config(TESTS / base, inline_comment_prefixes='#')
    cfg['control'].update(changes['control'])
    cfg['sim'].update(modelname='fresh', has_output_during_remeshing='no')
    run_des(exe, folder, 'fresh', cfg)
    cfg['sim'].update(modelname='resumed', is_restarting='yes', restarting_from_modelname='fresh',
                      restarting_from_frame='2')   # after the first remesh, before the second
    run_des(exe, folder, 'resumed', cfg, threads=3)
    log = (folder / 'fresh.log').read_text()
    assert 'Remeshing finished.' in log[:log.index('Output # 2')]
    payloads = compare_continuation(folder, 'fresh', Dynearthsol(str(folder / 'resumed')))
    assert payloads > 0
    print(f'adaptive damping: a restart with 3 threads continues a run with 1 thread: {payloads} equal records')


def main():
    exe, out = (Path(argument).resolve() for argument in sys.argv[1:3])
    for number, (case, (base, changes)) in enumerate(CASES.items()):
        for run, threads in enumerate(THREADS):
            cfg = read_config(TESTS / base, inline_comment_prefixes='#')
            if base.startswith('2d'):
                cfg['sim'].update(max_steps='40', output_step_interval='20')
            for section, values in changes.items():
                cfg[section].update(values)
            cfg['sim']['modelname'] = 'run'
            run_des(exe, out / f'{number}-{run}', 'run', cfg, threads=int(threads[0]))
        frames = sorted(path.name.split('.')[2] for path in (out / f'{number}-0').glob('run.save.*.vtkhdf'))
        assert len(frames) > 1
        for frame in frames:
            one = fields(out / f'{number}-0' / f'run.save.{frame}')
            for run, threads in enumerate(THREADS[1:], 1):
                differ = physical_differences(one, fields(out / f'{number}-{run}' / f'run.save.{frame}'))
                assert not differ, f'{case}, frame {frame}, threads {threads}: {len(differ)} records differ ' \
                                   f'from those with one thread, such as {differ[0]}'
        print(f'{case}: {len(frames)} frames have the same bits with 1, 2 and 3 threads and in a repeat')
    check_restart(exe, out / 'restart')
    print('PASS')


if __name__ == '__main__':
    main()
