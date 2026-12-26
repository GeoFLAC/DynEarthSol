#!/usr/bin/env python3
"""Check that GoSPL's change of the surface reaches the timestep and the markers.

    check_gospl.py EXE OUT

A coarse, short version of the example in gospl_driver/examples, with strong hillslope diffusion
and walls ten times as fast, coupled every 50 steps and with a mesh check every 100. After the first
coupling the surface speed must be the largest change over the coupling interval. The mesh checks
must then remove the markers above the new surface and add sediment markers in the deposits. The run
must not remesh, because a remesh also loses markers, and must be long enough for a deposit to reach
the volume of a marker (the first ones come in step 200). EXE needs a build with usegospl=1 (3D).
"""
import argparse
from pathlib import Path

import numpy as np

from des_test_utils import checkpoint_arrays, read_config, run_des

EXAMPLE = Path(__file__).resolve().parents[2]/'gospl_driver/examples'


def check(exe, out):
    cfg = read_config(EXAMPLE/'gaussian-weakzone-3d-with-gospl.cfg', inline_comment_prefixes='#')
    cfg['sim'].update(modelname='gospl', max_steps='300', output_step_interval='50',
                      output_time_interval_in_yr='1e9', info_display_step_interval='100',
                      has_marker_output='yes')
    cfg['mesh'].update(resolution='3e3', quality_check_step_interval='100', min_quality='.01',
                       max_boundary_distortion='10')
    cfg['markers'] = {'markers_per_element': '100'}
    cfg['control'].update(gospl_coupling_frequency='50', gospl_mesh_resolution='2000',
                          inertial_scaling='1e2')
    cfg['bc'].update(vbc_val_x0='-4.756e-9', vbc_val_x1='4.756e-9')
    gospl = (EXAMPLE/'gospl_config_gaussian_weakzone_3D.yml').read_text()
    assert gospl.count('hillslopeKa: 1.0e-2') == 1
    (out/'gospl_config_gaussian_weakzone_3D.yml').write_text(
        gospl.replace('hillslopeKa: 1.0e-2', 'hillslopeKa: 1.0e+4'))
    log = run_des(exe, out, 'gospl', cfg).stdout
    assert 'New mesh' not in log

    names = ('steps', 'time_sec', 'dhacc', 'max_surf_vel', 'markerset.genesis')
    first, coupled, last = (checkpoint_arrays(out/f'gospl.save.{n:06d}', names) for n in (0, 1, 6))
    assert coupled['steps'] == 50 and last['steps'] == 300
    change = np.abs(coupled['dhacc']).max()
    assert change > 0, "GoSPL's change does not reach dhacc"
    np.testing.assert_allclose(coupled['max_surf_vel'], change/coupled['time_sec'], rtol=1e-9)

    rock = [int((frame['markerset.genesis'] == 0).sum()) for frame in (first, last)]
    sediment = int((last['markerset.genesis'] == 2).sum())      # 2: deposited
    print(f'change {change:.3g} m, first markers {rock[0]} -> {rock[1]}, sediment markers {sediment}')
    assert rock[1] < rock[0], 'the mesh checks remove no marker above the eroded surface'
    assert sediment > 0, 'the deposits get no sediment marker'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    check(args.exe.resolve(), args.out.resolve())
