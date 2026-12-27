#!/usr/bin/env python3
"""Check that a restart continues an earthquake.

Usage: check_earthquake_restart.py EXECUTABLE OUTPUT_DIRECTORY

Weak rock with rate-and-state friction slips from the first steps to the end of the run, so one
earthquake lasts all the time, with a frame every 7 steps. A run restarted from one of these
frames, or from a regular frame between two of them, must write the same frames with the same data,
the seismic moment included. Its first frame repeats the friction coefficient of the frame that it
reads: that of the stress update, which used the velocity of the start of the step.

A frame of such a run holds the two friction fields and the three records of the earthquake tracker.
DES refuses a frame that holds only some of them and names one that it lacks. It also refuses an empty
moment in an earthquake. A frame of a run without this friction has none of the five and restarts.

A frame of restart revision 3 or before lacks the earthquake tracker. DES refuses it and names the
converter. The converted frame restarts, outside an earthquake.

Another interval between the frames of an earthquake changes no field and not the moment.
"""
import argparse
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT/'tests/functional')]
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import (checkpoint_array, compare_continuation, edit_checkpoint, fields, physical_differences,
                            read_config, record_name, run_des)

FRICTION = ('friction state variable', 'dynamic friction coefficient')
RECORDS = ('earthquake in progress', 'earthquake last output step', 'earthquake moment')


def configuration():
    cfg = read_config(ROOT/'tests/functional/2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='fresh', max_steps='40', output_step_interval='13',
                      earthquake_output_step_interval='7', earthquake_start_factor='.5',
                      earthquake_end_factor='.1', seismic_moment_calculate_output='yes')
    cfg['control']['use_global_velocity_scaling'] = 'yes'
    cfg['bc']['vbc_val_x1'] = '1e-5'
    cfg['mat'].update(rheology_type='elasto-plastic-rate-state-friction', direct_a='[.01]',
                      evolution_b='[.015]', characteristic_velocity='[1e-9]',
                      characteristic_distance='[1e-2]', cohesion0='[1e4]', cohesion1='[1e4]',
                      friction_angle0='[2]', friction_angle1='[2]')
    return cfg


def restart_options(cfg, name, model, frame):
    cfg['sim'].update(modelname=name, is_restarting='yes', restarting_from_modelname=str(model),
                      restarting_from_frame=str(frame))


def check_continuation(exe, out):
    run_des(exe, out, 'fresh', configuration())
    rows = scan_frames(str(out/'fresh'))
    steps = [row['steps'] for row in rows]
    moment = [checkpoint_array(out/f'fresh.save.{row["frame"]:06d}', RECORDS[2]).sum() for row in rows]
    assert np.all(np.diff(moment) > 0), moment
    regular = steps.index(13)
    assert steps[regular + 1] - steps[regular - 1] == 7, steps   # between two frames of the earthquake
    payloads = 0
    for frame in (regular - 1, regular):
        folder = out/f'from{frame}'
        folder.mkdir()
        for row in rows:
            (folder/f'fresh.save.{row["frame"]:06d}.vtkhdf').symlink_to(out/f'fresh.save.{row["frame"]:06d}.vtkhdf')
        cfg = configuration()
        restart_options(cfg, 'resumed', out/'fresh', frame)
        run_des(exe, folder, 'resumed', cfg)
        resumed = Dynearthsol(str(folder/'resumed'))
        assert [row['steps'] for row in scan_frames(resumed.modelname)] == steps[frame:]
        payloads += compare_continuation(folder, 'fresh', resumed)
        friction = [checkpoint_array(folder/f'{name}.save.{frame:06d}', 'dynamic friction coefficient')
                    for name in ('fresh', 'resumed')]
        np.testing.assert_array_equal(*friction)
    return payloads


def check_more_materials(exe, out):
    # The moment has one value per material: a new one starts at 0.
    cfg = configuration()
    restart_options(cfg, 'more', out/'fresh', 2)
    cfg['mat']['num_materials'] = '2'
    run_des(exe, out, 'more', cfg)
    first = scan_frames(str(out/'more'))[0]['frame']
    before = checkpoint_array(out/'fresh.save.000002', RECORDS[2])
    np.testing.assert_array_equal(checkpoint_array(out/f'more.save.{first:06d}', RECORDS[2]), [before[0], 0])


def without(out, folder, names):
    """A copy of the frame in the middle of the earthquake that lacks some records."""
    folder.mkdir()
    frame = folder/'fresh.save.000002.vtkhdf'
    frame.write_bytes((out/'fresh.save.000002.vtkhdf').read_bytes())
    assert checkpoint_array(folder/'fresh.save.000002', RECORDS[0])[0] == 1
    edit_checkpoint(folder/'fresh.save.000002', drop=names)
    return frame


def check_refusal(exe, out, folder, *messages):
    """The restart stops with one of the messages."""
    cfg = configuration()
    restart_options(cfg, f'from_{folder.name}', folder/'fresh', 2)
    result = run_des(exe, out, f'from_{folder.name}', cfg, check=False)
    assert result.returncode == 22 and any(message in result.stdout for message in messages), \
        (messages, result.returncode, result.stdout[-300:])


def check_incomplete_frame(exe, out):
    each = [(name,) for name in (*FRICTION, *RECORDS)]
    for i, names in enumerate((*each, FRICTION, RECORDS, (FRICTION[0], *RECORDS))):
        folder = out/f'lacks{i}'
        without(out, folder, names)
        check_refusal(exe, out, folder, *(f"lacks '{name}'" for name in names))


def check_empty_moment(exe, out):
    folder = out/'empty'
    without(out, folder, RECORDS[2:])
    edit_checkpoint(folder/'fresh.save.000002', add={RECORDS[2]: np.zeros(0)})
    check_refusal(exe, out, folder, f"'{RECORDS[2]}' is empty")


def check_start_of_friction(exe, out):
    cfg = configuration()
    cfg['sim'].update(modelname='plain', max_steps='2', output_step_interval='2')
    cfg['mat']['rheology_type'] = 'elasto-plastic'
    run_des(exe, out, 'plain', cfg)
    cfg = configuration()
    restart_options(cfg, 'started', out/'plain', 1)
    cfg['sim']['max_steps'] = '4'
    run_des(exe, out, 'started', cfg)


def check_frame_interval(exe, out):
    cfg = configuration()
    cfg['sim'].update(modelname='sparse', earthquake_output_step_interval='1000')
    run_des(exe, out, 'sparse', cfg)
    dense, sparse = ({row['steps']: out/f'{name}.save.{row["frame"]:06d}' for row in scan_frames(str(out/name))}
                     for name in ('fresh', 'sparse'))
    assert set(sparse) < set(dense) and len(sparse) >= 4, (sorted(dense), sorted(sparse))
    for step, frame in sparse.items():
        different = {record_name(key) for key in physical_differences(fields(dense[step]), fields(frame))}
        assert different <= {'earthquake last output step'}, (step, different)     # it follows the frames


def check_earlier_revision(exe, out):
    old = out/'old'
    with h5py.File(without(out, old, RECORDS), 'r+') as stream:
        stream.attrs.create('restart_revision', 3, dtype='int32')
    cfg = configuration()
    restart_options(cfg, 'refused', old/'fresh', 2)
    result = run_des(exe, out, 'refused', cfg, check=False)
    assert result.returncode == 22, result.returncode
    assert 'rate-and-state friction' in result.stdout and 'convert_checkpoint.py' in result.stdout, result.stdout
    subprocess.run([sys.executable, str(ROOT/'utils/convert_checkpoint.py'), str(old/'fresh'), '2', '-o',
                    str(out/'converted')], check=True, stdout=subprocess.DEVNULL)
    restart_options(cfg, 'again', out/'converted/fresh', 2)
    run_des(exe, out, 'again', cfg)
    first = scan_frames(str(out/'again'))[0]['frame']
    assert checkpoint_array(out/f'again.save.{first:06d}', RECORDS[0])[0] == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, out = args.exe.resolve(), args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    payloads = check_continuation(exe, out)
    check_more_materials(exe, out)
    check_incomplete_frame(exe, out)
    check_empty_moment(exe, out)
    check_start_of_friction(exe, out)
    check_frame_interval(exe, out)
    check_earlier_revision(exe, out)
    print(f'PASS: a restart continues an earthquake; {payloads} equal payloads')


if __name__ == '__main__':
    main()
