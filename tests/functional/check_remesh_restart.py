#!/usr/bin/env python3
"""Check surface displacement and exact explicit/GVS continuation across remesh."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT/'tests/functional')]
from Dynearthsol import Dynearthsol, scan_frames
from pt_initial_checkpoint import fields
from des_test_utils import checkpoint_file, read_config, run_des


def configuration():
    cfg = read_config(ROOT/'tests/functional/displacement_output/displacement_output.cfg')
    cfg['sim'].update(modelname='reset', max_steps='1', has_output_during_remeshing='true',
                      has_marker_output='true')
    cfg['mesh'].update(meshing_elem_shape='0', resolution='.5', quality_check_step_interval='1',
        min_quality='.99', max_boundary_distortion='2e-7', remeshing_option='0')
    cfg['control']['fixed_dt'] = '.001'
    cfg['bc'].update(vbc_val_x0='.001', vbc_val_x1='.001', vbc_val_z0='-.001', vbc_val_z1='-.001')
    return cfg


def check_surface_displacement(before, after):
    with h5py.File(before, 'r') as old, h5py.File(after, 'r') as new:
        np.testing.assert_array_equal(old['steps'][()], new['steps'][()])
        np.testing.assert_array_equal(old['time_sec'][()], new['time_sec'][()])
        old_reference = old['coord0'][()]
        ndims = old_reference.shape[1]
        original = old['displacement'][()][:, :ndims - 1]
        top = (new['bcflag'][()].ravel() & 32) != 0  # BOUNDZ1 in constants.hpp
        assert top.any(), after
        updated = new['displacement'][()][top, :ndims - 1]
        lower, upper = original.min(axis=0), original.max(axis=0)
        # P1 interpolation and nearest-point extension preserve the old nodal bounds.
        # Allow for cancellation in x - coord0 and the remapper's face tolerance.
        tolerance = (128 * np.finfo(float).eps * np.abs(old_reference).max()
                     + 1e-9 * np.max(upper - lower))
        assert np.all((lower - tolerance <= updated) & (updated <= upper + tolerance)), (
            after, lower, upper, updated.min(axis=0), updated.max(axis=0))
        old_top = (old['bcflag'][()].ravel() & 32) != 0
        old_height = old_reference[old_top, -1]
        new_height = new['coord0'][()][top, -1]
        assert np.all((old_height.min() - tolerance <= new_height)
                      & (new_height <= old_height.max() + tolerance)), (
            after, 'surface reference elevation', old_height.min(), old_height.max(),
            new_height.min(), new_height.max())


def check_remesh_frames(model):
    rows = scan_frames(str(model))
    pairs = [(a, b) for a, b in zip(rows, rows[1:]) if (a['steps'], a['time']) == (b['steps'], b['time'])]
    assert pairs, 'No before/after remesh frames'
    for before, after in pairs:
        check_surface_displacement(Path(f"{model}.save.{before['frame']:06d}.vtkhdf"),
                                   Path(f"{model}.save.{after['frame']:06d}.vtkhdf"))
    return rows


def check_curved_surface(exe, out, ndims):
    # Extension and surface diffusion curve the top of the core-complex model, and
    # remeshing at every quality check resamples it on both sides of the old surface.
    cfg = read_config(ROOT/'examples/core-complex-mmg.cfg')
    cfg['sim'].update(modelname='surface', max_steps='196', max_time_in_yr='1e20',
                      output_step_interval='49', output_time_interval_in_yr='1e20',
                      has_output_during_remeshing='yes', has_marker_output='yes')
    cfg['mesh'].update(resolution='1000', quality_check_step_interval='10', min_quality='.95',
                       max_boundary_distortion='1e-6', mmg_verbose='-1')
    cfg['control']['has_moving_mesh'] = 'yes'
    if ndims == 3:
        cfg['mesh'].update(xlength='10000', ylength='4000', zlength='4000')
    run = run_des(exe, out, 'input', cfg)
    assert 'Remeshing starts' in run.stdout, out
    # The initially flat surface keeps its reference elevation of 0 through every remesh. MMG
    # rescales coordinates, so the initial surface itself can sit a round-off away from 0.
    for row in check_remesh_frames(out/'surface'):
        with h5py.File(out/f"surface.save.{row['frame']:06d}.vtkhdf", 'r') as frame:
            top = (frame['bcflag'][()].ravel() & 32) != 0
            np.testing.assert_allclose(frame['coord0'][()][top, -1], 0.0, rtol=0, atol=1e-6)


def check_continuation(exe, out, cfg):
    out.mkdir(parents=True, exist_ok=False)
    cfg['sim']['max_steps'] = '3'
    fresh = out/'fresh'; run_des(exe, fresh, 'input', cfg, timeout=90)
    rows = check_remesh_frames(fresh/'reset')
    def exists(path):
        return checkpoint_file(path) is not None
    checkpoint = next(r['frame'] for r in rows if r['steps']==1 and
                      exists(fresh/f"reset.chkpt.{r['frame']:06d}"))
    cfg['sim'].update(modelname='continued',is_restarting='true',
        restarting_from_modelname=str(fresh/'reset'),restarting_from_frame=str(checkpoint))
    resumed = out/'resumed'; run_des(exe, resumed, 'input', cfg, timeout=90)
    child = Dynearthsol(str(resumed/'continued')); matched = 0
    for row in scan_frames(child.modelname):
        frame=row['frame']
        assert any(r['frame']==frame and r['time']==row['time'] and r['steps']==row['steps'] for r in rows)
        for kind in ('save','chkpt'):
            original=fresh/f'reset.{kind}.{frame:06d}'
            current=resumed/f'continued.{kind}.{frame:06d}'
            if kind == 'chkpt' and frame == checkpoint:
                continue  # Restart opens the seed but writes no duplicate checkpoint.
            assert exists(original)==exists(current),(kind,frame)
            if not exists(original): continue
            a=fields(original)
            b=fields(current)
            assert a.keys() == b.keys(), (kind, frame, a.keys() ^ b.keys())
            for key in a:
                if key.split('/')[-1] not in ('walltime_sec','provenance'):
                    assert a[key]==b[key],(kind,frame,key);matched+=1
    return matched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path); parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), help='Expected solver dimension')
    args = parser.parse_args(); exe = args.exe.resolve(); out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    matched = 0
    for method in ('explicit', 'gvs'):
        cfg = configuration()
        cfg['control']['use_global_velocity_scaling'] = str(method == 'gvs')
        matched += check_continuation(exe, out/f'restart-{method}', cfg)
    with h5py.File(out/'restart-explicit/fresh/reset.save.000000.vtkhdf', 'r') as initial:
        ndims = initial['coord0'].shape[1]
    assert args.ndims is None or ndims == args.ndims, (exe, ndims, args.ndims)
    check_curved_surface(exe, out/'curved-surface', ndims)
    (out/'summary.json').write_text(json.dumps(dict(passed=True,
        exact_restart_payloads=matched, surface_displacement_bounds=True),indent=2)+'\n')
    print('PASS remeshed surface displacement and explicit/GVS continuation;',matched,'exact payloads')


if __name__=='__main__': main()
