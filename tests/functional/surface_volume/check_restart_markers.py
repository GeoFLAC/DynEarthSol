#!/usr/bin/env python3
"""Check that a restart with another mesh check interval keeps the markers in the rock.

    check_restart_markers.py EXE OUT

The column of column.cfg gets an even deposit (option 102). The first run ends between two mesh
checks, so its last frame holds 10 m of deposit that the markers have not seen. It is resumed with
the same mesh.quality_check_step_interval, and with one that puts a mesh check on the step of that
frame. The run then remeshes before its first step, and must correct the markers first: else the old
ones are up to 10 m too high. min_quality = 0.99 remeshes at every check.

The same with pore water and a sediment of another porosity: the correction adds sediment markers to
the top elements, which must keep their pore volume, also through the remesh.
"""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from des_test_utils import checkpoint_arrays, read_config, run_des, simplex_volumes  # noqa: E402

STILL = .1      # m; the column's elastic answer to the load is less than half of it


def markers(out, name, frame):
    """{id: height} of the markers that are there from the start, and the largest pending change."""
    names = ('markerset.id', 'markerset.genesis', 'markerset.coord', 'dhacc')
    ids, genesis, coord, dhacc = checkpoint_arrays(out/f'{name}.save.{frame:06d}', names).values()
    return {i: z for i, g, z in zip(ids, genesis, coord[1::2]) if g == 0}, dhacc.max()


def check(exe, out):
    cfg = read_config(HERE/'column.cfg')
    cfg['sim'].update(modelname='first', max_steps='9000', output_step_interval='9000', has_marker_output='yes')
    cfg['mesh'].update(quality_check_step_interval='5000', min_quality='.99')
    cfg['markers'] = {'markers_per_element': '20'}
    cfg['control']['pelagic_sedimentation_rate'] = '1e-2'       # 2.5 mm per step
    run_des(exe, out, 'first', cfg)
    start, _ = markers(out, 'first', 0)
    _, pending = markers(out, 'first', 1)
    assert pending > 9.9, pending

    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='first', restarting_from_frame='1',
                      max_steps='15000', output_step_interval='6000')
    for interval in ('5000', '3000'):
        name = 'resumed' + interval
        cfg['sim']['modelname'] = name
        cfg['mesh']['quality_check_step_interval'] = interval
        log = run_des(exe, out, name, cfg).stdout
        # The restarted step is a mesh check with one of the intervals only, and remeshes then.
        assert ('step 9000,' in log) == (interval == '3000') and 'New mesh' in log
        end, pending = markers(out, name, 2)
        assert pending == 0         # the last step is a mesh check
        moved = [abs(z-start[i]) for i, z in end.items()]
        print(f'a check every {interval} steps: {len(end)} of {len(start)} markers, moved by up to {max(moved):.3f} m')
        assert len(end) == len(start) and max(moved) <= STILL


def pore_volume(path):
    x, conn, porosity = checkpoint_arrays(path, ('coordinate', 'connectivity', 'porosity')).values()
    return (porosity*simplex_volumes(x.reshape(-1, 2), conn.reshape(-1, 3))).sum()


def check_pores(exe, out):
    cfg = read_config(HERE/'column.cfg')
    cfg['sim'].update(modelname='wet', max_steps='9000', output_step_interval='9000', has_marker_output='yes')
    cfg['mesh'].update(quality_check_step_interval='5000', min_quality='.99')
    cfg['markers'] = {'markers_per_element': '20'}
    cfg['control'].update(pelagic_sedimentation_rate='1e-2', has_hydraulic_diffusion='yes', porosity_evolution_option='1')
    cfg['ic'].update(porosity_by_mattype='[0.1, 0.3]', mattype_option='1', num_mattype_layers='1',
                     layer_mattypes='[0]', mattype_layer_depths='[]')
    cfg['mat'].update(num_materials='2', mattype_sediment='1', biot_coeff='[0.8, 0.9]')
    run_des(exe, out, 'wet', cfg)
    cfg['sim'].update(modelname='wet-resumed', is_restarting='yes', restarting_from_modelname='wet',
                      restarting_from_frame='1', has_output_during_remeshing='yes')
    cfg['mesh']['quality_check_step_interval'] = '3000'
    # The remesh at step 9000, and no step: frame 2 is from before the remesh, frame 3 from after it.
    run_des(exe, out, 'wet-resumed', cfg)
    before, after = (pore_volume(out/f'wet-resumed.save.{n:06d}') for n in (2, 3))
    print(f'pore volume before and after the remesh: {before:.6f} {after:.6f} m2')
    assert abs(after/before-1) < 1e-9


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    check(args.exe.resolve(), args.out.resolve())
    check_pores(args.exe.resolve(), args.out.resolve())
