#!/usr/bin/env python3
"""Check GVS mass from the independent velocity-update identity.

Usage: check_gvs_mass.py EXECUTABLE OUTPUT_DIRECTORY
Runs both wave-speed ceilings with a sudden traction and one frame per step.
--fixed-dt exercises the velocity scale at a fixed interval in saturated material.
"""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import digest, fields, lumped_volumes, read_config, roller_free, run_des


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--content-model',type=int,choices=(0,1),default=0)
    parser.add_argument('--moving-mesh',action='store_true')
    parser.add_argument('--fixed-dt',action='store_true')
    parser.add_argument('--ndims',type=int,choices=(2,3))
    args = parser.parse_args()
    executable, output = args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    executable_hash = digest(executable)
    steps, restart_frame = (5, 2) if args.fixed_dt else (64, 16)
    floor, fixed_dt = (1e-6, .003) if args.fixed_dt else (1e-10, 0.)
    summary = {}
    for ceiling in ('shear', 'bulk'):
        folder = output / ceiling
        folder.mkdir()
        cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
        cfg['sim'].update(modelname='fresh', max_steps=str(steps), max_time_in_yr='1e6',
                          output_step_interval='1')
        cfg['sim'].pop('output_time_interval_in_yr', None)
        cfg['control'].update(has_PT='false', has_hydraulic_diffusion='false',
                              has_thermal_diffusion='false', gravity='0',
                              use_global_velocity_scaling='true',
                              mass_scaling_reference_speed=ceiling,
                              inertial_scaling='1e6', characteristic_speed=repr(floor),
                              dt_fraction='.1', fixed_dt=repr(fixed_dt))
        if args.fixed_dt:
            cfg['control'].update(has_hydraulic_diffusion='true',
                                  has_poroelastic_pressure_feedback='false',
                                  damping_option='0', is_using_mixed_stress='false')
            cfg['mat']['hydraulic_perm'] = '[0]'
        cfg['bc'].update(vbc_x1='1', stress_val_z1='-1000')
        cfg['ic']['has_body_force_adjustment'] = 'false'
        cfg['mat'].update(bulk_modulus='[2e7]', shear_modulus='[1e7]', alpha='[0]')
        cfg['control']['has_moving_mesh'] = str(args.moving_mesh)
        if args.content_model:
            cfg['control'].update(has_hydraulic_diffusion='true',has_poroelastic_pressure_feedback='true',
                                  fluid_mass_option='1')
            cfg['control']['porosity_evolution_option'] = '1'
            cfg['mat'].update(hydraulic_perm='[0]',pore_saturation_option='[0]',
                              fluid_bulk_modulus='[1e6]')
            cfg['bc'].update(hbc_x1='0',stress_val_z1='-10000')
        timeout = 900 if args.content_model else 60
        run_des(executable, folder, 'input', cfg, timeout)
        model = Dynearthsol(str(folder / 'fresh'))
        rows = scan_frames(str(folder / 'fresh'))
        times = {r['frame']: r['time'] for r in rows}
        assert [r['steps'] for r in rows] == list(range(steps + 1))
        x = model.read_field(0, 'coordinate')
        conn = model.read_field(0, 'connectivity')
        dim = model.ndims
        assert args.ndims is None or dim == args.ndims
        lumped_volume = lumped_volumes(x, conn)
        free = roller_free(x)
        old_velocity = model.read_field(0, 'velocity')
        scale_min, scale_max, max_error = float('inf'), 0., 0.
        for previous, frame in zip(model.frames, model.frames[1:]):
            if args.moving_mesh:
                lumped_volume = lumped_volumes(model.read_field(previous,'coordinate'), conn)
            scale = max(floor, np.max(np.linalg.norm(old_velocity[conn].mean(axis=1), axis=1)))
            wave_speed = min(scale * 1e6, math.sqrt((1e7 if ceiling == 'shear' else 2e7) / 2650))
            mass = lumped_volume * 2e7 / wave_speed**2
            checkpoint = fields(folder / f'fresh.save.{previous:06d}')
            # Saved dt is the next interval. Subtracting two large accumulated
            # clocks loses precision after GVS shortens the step sharply.
            dt = float(np.frombuffer(checkpoint['dt'], dtype=np.float64)[0])
            if args.fixed_dt:
                assert dt == fixed_dt
            np.testing.assert_allclose(np.frombuffer(checkpoint['max_global_vel_mag'], dtype=np.float64)[0],
                                       scale, atol=0, rtol=2e-14, err_msg='GVS velocity scale')
            assert abs(times[frame] - times[previous] - dt) < 8*np.finfo(float).eps*max(1, abs(times[frame]))
            velocity = model.read_field(frame, 'velocity')
            force = model.read_field(frame, 'force')
            actual = velocity - old_velocity
            expected = dt * force / mass[:, None]
            scale_error = max(np.max(np.abs(actual[free])), np.max(np.abs(expected[free])), 1e-30)
            error = np.max(np.abs((actual - expected)[free])) / scale_error
            max_error = max(max_error, float(error))
            assert error < 2e-12, f'{ceiling} step {frame}: mass/velocity identity error {error}'
            scale_min, scale_max = min(scale_min, scale), max(scale_max, scale)
            old_velocity = velocity
        assert scale_max / scale_min > (1 if args.fixed_dt else 100), 'GVS scale did not change'
        cfg['sim'].update(modelname='resumed', is_restarting='true',
                          restarting_from_modelname='fresh', restarting_from_frame=str(restart_frame))
        run_des(executable, folder, 'restart', cfg, timeout)
        resumed = Dynearthsol(str(folder / 'resumed'))
        fresh_steps = {r['steps']: r for r in rows}
        continuation_fields = ['coordinate', 'velocity', 'stress', 'strain', 'temperature']
        if args.fixed_dt:
            continuation_fields.append('pore pressure')
        if args.content_model:
            continuation_fields.extend(('fluid mass', 'hydraulic split buffer'))
        for row in scan_frames(str(folder / 'resumed')):
            fresh = fresh_steps[row['steps']]
            assert row['time'] == fresh['time']
            for field in continuation_fields:
                np.testing.assert_array_equal(model.read_field(fresh['frame'], field),
                                              resumed.read_field(row['frame'], field))
        summary[ceiling] = dict(dimension=int(dim), frames=len(model.frames),
                                max_relative_velocity_identity_error=max_error,
                                velocity_scale_min=scale_min, velocity_scale_max=scale_max,
                                exact_restart=True)
    assert digest(executable) == executable_hash
    (output / 'summary.json').write_text(json.dumps(dict(executable_sha256=executable_hash,
                                                        content_model=args.content_model,
                                                        moving_mesh=args.moving_mesh,
                                                        fixed_dt_s=fixed_dt,
                                                        cases=summary), indent=2) + '\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
