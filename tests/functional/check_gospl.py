#!/usr/bin/env python3
"""Check that GoSPL's change of the surface reaches the timestep and the markers, and restarts.

    check_gospl.py EXE OUT

A coarse, short version of the example in gospl_driver/examples, with strong hillslope diffusion
and walls ten times as fast, coupled every 50 steps and with a mesh check every 100. After the first
coupling the surface speed must be the largest change over the coupling interval. The mesh checks
must then remove the markers above the new surface and add sediment markers in the deposits. The run
must not remesh, because a remesh also loses markers, and must be long enough for a deposit to reach
the volume of a marker (the first ones come in step 200). EXE needs a build with usegospl=1 (3D).

A restart from a frame before the first coupling must continue with the same bits. One from a frame
between two couplings must couple in the same step, over the same interval and with the velocity over
that interval. GoSPL's own surface starts again from DES's, so the surface then stays close to that of
the run, but is not equal.
"""
import argparse
from pathlib import Path
import shutil

import numpy as np

from des_test_utils import checkpoint_arrays, fields, physical_differences, read_config, run_des

EXAMPLE = Path(__file__).resolve().parents[2]/'gospl_driver/examples'
COUPLING = 50       # steps
FRAME = 25          # steps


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


def check_restart(exe, out, frame):
    """Restart from a frame of check() and run to the next coupling but one."""
    folder = out/f'from{frame}'
    folder.mkdir()
    for name in ('gospl_mesh.npz', 'gospl_config_gaussian_weakzone_3D.yml'):
        shutil.copyfile(out/name, folder/name)
    start = frame*FRAME
    end = (start//COUPLING + 2)*COUPLING
    cfg = configuration()
    cfg['sim'].update(modelname='resumed', max_steps=str(end), is_restarting='yes',
                      restarting_from_modelname=str(out/'gospl'), restarting_from_frame=str(frame))
    log = run_des(exe, folder, 'resumed', cfg).stdout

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
