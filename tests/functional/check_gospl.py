#!/usr/bin/env python3
"""Check that GoSPL's change of the surface reaches the timestep and the markers, and restarts.

    check_gospl.py EXE OUT

A coarse, short version of the example in gospl_driver/examples, with strong hillslope diffusion
and walls ten times as fast, coupled every 50 steps and with a mesh check every 100. After the first
coupling the surface speed must be the largest change over the coupling interval. The mesh checks
must then remove the markers above the new surface and add sediment markers in the deposits. The run
must not remesh, because a remesh also loses markers, and must be long enough for a deposit to reach
the volume of a marker (the first ones come in step 200). EXE needs a build with usegospl=1 (3D).

A restart from a frame before the first coupling must continue with the same bits, if it finds the run's
gospl_mesh.npz. It must warn only that DES does not restore this file.
One from a frame between two couplings must stop, as GoSPL itself starts again, and so must one from a
frame that does not say whether GoSPL coupled before. With control.gospl_allow_inexact_restart both must
warn and go on. The former must then couple in the same step, over the same interval and with the
velocity over that interval. GoSPL's own surface starts again from DES's, so the surface then stays close
to that of the run, but is not equal. One from a frame that holds only some of the coupling's records must
stop with that setting too.

Ctrl-C while GoSPL loads must stop the run after a step, with exit 70, and after a coupling with 71. A
run that ignores Ctrl-C, as the background job of a shell script does, must go on to its own end.
"""
import argparse
from pathlib import Path
import re
import shutil
import signal

import numpy as np

from check_early_stop import STOPPED, STOPPED_NO_RESTART, signal_run
from des_test_utils import (checkpoint_arrays, edit_checkpoint, fields, physical_differences, read_config, run_des,
                            write_config)

EXAMPLE = Path(__file__).resolve().parents[2]/'gospl_driver/examples'
COUPLING = 50       # steps
FRAME = 25          # steps
RECORDS = ('gospl coupling steps', 'gospl coupling years', 'gospl coupling remeshes', 'gospl coupling surface')
WARNING = re.compile('^Warning: .*GoSPL', re.M)
MESH_WARNING = re.compile('^Warning: .* gospl_mesh.npz', re.M)


def configuration():
    cfg = read_config(EXAMPLE/'gaussian-weakzone-3d-with-gospl.cfg', inline_comment_prefixes='#')
    cfg['sim'].update(modelname='gospl', max_steps='300', output_step_interval=str(FRAME),
                      output_time_interval_in_yr='1e9', info_display_step_interval='100',
                      has_marker_output='yes')
    cfg['mesh'].update(resolution='3e3', quality_check_step_interval='100', min_quality='.01',
                       max_boundary_distortion='10')
    cfg['markers'] = {'markers_per_element': '100'}
    cfg['control'].update(gospl_coupling_frequency=str(COUPLING), gospl_mesh_resolution='2000',
                          inertial_scaling='1e2')
    cfg['bc'].update(vbc_val_x0='-4.756e-9', vbc_val_x1='4.756e-9')
    return cfg


def check(exe, out):
    gospl = (EXAMPLE/'gospl_config_gaussian_weakzone_3D.yml').read_text()
    assert gospl.count('hillslopeKa: 1.0e-2') == 1
    (out/'gospl_config_gaussian_weakzone_3D.yml').write_text(
        gospl.replace('hillslopeKa: 1.0e-2', 'hillslopeKa: 1.0e+4'))
    log = run_des(exe, out, 'gospl', configuration()).stdout
    assert 'New mesh' not in log

    names = ('steps', 'time_sec', 'dhacc', 'max_surf_vel', 'markerset.genesis')
    first, coupled, last = (checkpoint_arrays(out/f'gospl.save.{n:06d}', names) for n in (0, COUPLING//FRAME, 300//FRAME))
    assert coupled['steps'] == 50 and last['steps'] == 300
    change = np.abs(coupled['dhacc']).max()
    assert change > 0, "GoSPL's change does not reach dhacc"
    np.testing.assert_allclose(coupled['max_surf_vel'], change/coupled['time_sec'], rtol=1e-9)

    rock = [int((frame['markerset.genesis'] == 0).sum()) for frame in (first, last)]
    sediment = int((last['markerset.genesis'] == 2).sum())      # 2: deposited
    print(f'change {change:.3g} m, first markers {rock[0]} -> {rock[1]}, sediment markers {sediment}')
    assert rock[1] < rock[0], 'the mesh checks remove no marker above the eroded surface'
    assert sediment > 0, 'the deposits get no sediment marker'


def prepare(out, name):
    """A folder for a restart, with GoSPL's files of the run."""
    folder = out/name
    folder.mkdir()
    for file in ('gospl_mesh.npz', 'gospl_config_gaussian_weakzone_3D.yml'):
        shutil.copyfile(out/file, folder/file)
    return folder


def restart(exe, folder, model, frame, end, allow=False):
    cfg = configuration()
    cfg['sim'].update(modelname='resumed', max_steps=str(end), is_restarting='yes',
                      restarting_from_modelname=str(model), restarting_from_frame=str(frame))
    if allow:
        cfg['control']['gospl_allow_inexact_restart'] = 'yes'
    return run_des(exe, folder, 'resumed', cfg, check=False)


def exact_restart(*args):
    """The output of a restart that needs no setting and warns only of the mesh file."""
    result = restart(*args)
    assert result.returncode == 0 and not WARNING.search(result.stdout), result.stdout[-500:]
    assert MESH_WARNING.search(result.stdout), 'no warning that the mesh file is not restored'
    return result.stdout


def inexact_restart(*args):
    """The output of a restart that stops, unless the setting allows it: it then warns."""
    refused = restart(*args)
    assert refused.returncode == 22 and 'gospl_allow_inexact_restart' in refused.stdout, refused.stdout[-500:]
    result = restart(*args, allow=True)
    assert result.returncode == 0 and WARNING.search(result.stdout), result.stdout[-500:]
    return result.stdout


def check_restart(exe, out, frame):
    """Restart from a frame of check() and run to the next coupling but one."""
    folder = prepare(out, f'from{frame}')
    start = frame*FRAME
    end = (start//COUPLING + 2)*COUPLING
    log = (exact_restart if start < COUPLING else inexact_restart)(exe, folder, out/'gospl', frame, end)

    pairs = [(out/f'gospl.save.{n:06d}', folder/f'resumed.save.{n:06d}') for n in range(frame + 1, end//FRAME + 1)]
    if start < COUPLING:
        for run, resumed in pairs:
            different = physical_differences(fields(run), fields(resumed))
            assert not different, (resumed.name, different)
        print(f'restart from step {start}: {len(pairs)} equal frames')
        return
    assert 'instantaneous' not in log, 'the coupling after the restart lacks the velocity over its interval'
    names = ('steps', 'gospl coupling steps', 'gospl coupling years', 'gospl coupling surface')
    for pair in pairs:
        run, resumed = (checkpoint_arrays(path, names) for path in pair)
        assert run[names[1]] == resumed[names[1]], (run['steps'], run[names[1]], resumed[names[1]])
        np.testing.assert_allclose(run[names[2]], resumed[names[2]], rtol=1e-3)
        # x, y and z of the top nodes after the last coupling
        height, error = (np.sqrt(np.mean(a.reshape(-1, 3)[:, 2]**2))
                         for a in (run[names[3]], resumed[names[3]] - run[names[3]]))
        print(f'restart from step {start}, step {run["steps"][0]}: surface {height:.3g} m, difference {error:.3g} m')
        assert error <= .2*height       # .07 with GoSPL 2026.7.14


def check_no_record(exe, out):
    """Restart from frames without the coupling's records, as of a run without GoSPL or of an earlier
    revision: only at step 0 is it sure that GoSPL has not coupled."""
    folder = prepare(out, 'norecord')
    for frame, kind in ((0, exact_restart), (1, inexact_restart)):
        shutil.copyfile(out/f'gospl.save.{frame:06d}.vtkhdf', folder/f'old.save.{frame:06d}.vtkhdf')
        edit_checkpoint(folder/f'old.save.{frame:06d}', drop=RECORDS)
        kind(exe, folder, folder/'old', frame, frame*FRAME + 1)
    print('restart from a frame without the records: stops, or warns if allowed')


def check_partial_record(exe, out):
    """Restart from a frame between two couplings that lacks one of the coupling's records."""
    folder = prepare(out, 'partial')
    for name in (RECORDS[0], RECORDS[3]):
        shutil.copyfile(out/'gospl.save.000003.vtkhdf', folder/'old.save.000003.vtkhdf')
        edit_checkpoint(folder/'old.save.000003', drop=(name,))
        result = restart(exe, folder, folder/'old', 3, 3*FRAME + 1, allow=True)
        assert result.returncode == 22 and f"lacks '{name}'" in result.stdout, (name, result.stdout[-500:])
    print('restart from a frame with only some of the records: stops')


def check_interrupt(exe, out):
    """Ctrl-C while GoSPL loads, after a coupling, and in a run that ignores it."""
    def loading(folder):
        return 'gospl_extensions initialized' in (folder/'run.log').read_text()

    def coupled(folder):
        return (folder/f'run.save.{COUPLING//FRAME + 1:06d}.vtkhdf').is_file()

    steps = 200     # enough to go on for long after the signal
    before = signal.getsignal(signal.SIGINT)
    for name, action, ready, expected in (
            ('loading', signal.default_int_handler, loading, STOPPED),
            ('coupled', signal.default_int_handler, coupled, STOPPED_NO_RESTART),
            ('ignored', signal.SIG_IGN, coupled, 0)):
        folder = prepare(out, f'interrupt-{name}')
        cfg = configuration()
        cfg['sim'].update(modelname='run', max_steps=str(steps))
        write_config(folder/'run.cfg', cfg)
        # A process inherits the action only if it is to ignore the signal.
        signal.signal(signal.SIGINT, action)
        try:
            code = signal_run(exe, folder, 'run', signal.SIGINT, lambda: ready(folder))
        finally:
            signal.signal(signal.SIGINT, before)
        assert code == expected, (name, code, (folder/'run.log').read_text()[-500:])
        print(f'Ctrl-C, {name}: exit {code}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    exe, out = args.exe.resolve(), args.out.resolve()
    check(exe, out)
    for frame in (1, 3):    # steps 25 and 75: before the first coupling, and between two
        check_restart(exe, out, frame)
    check_no_record(exe, out)
    check_partial_record(exe, out)
    check_interrupt(exe, out)
