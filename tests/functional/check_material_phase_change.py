#!/usr/bin/env python3
"""Check that a phase change moves conservative material volume fractions with its markers.

A remesh first creates the fractions. phase_change_option 1 reads the reference
pressure at each marker's depth; in the phase-change run,
control.ref_pressure_option 1 takes it from PREM, so the 100 km domain reaches
3.2 GPa with gravity off and nothing loading the mesh. The temperature rises
along x, so oceanic crust (material 2) below 30 km turns into eclogite
(material 3) where T > 773 K and the pressure exceeds the basalt-eclogite
boundary, including part of the markers of the cells that straddle either
limit. Between the two frames around the phase-change step,
each cell must move f_2 * n / c of its crust fraction to eclogite, where c
counts its crust markers before the step and n those that converted; every
other fraction and the mesh stay unchanged.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from des_test_utils import edit_checkpoint, read_config, run_des, simplex_volumes

# phase_change_option 1 numbers eight materials: mantle, serpentinite, oceanic crust,
# eclogite, sediment, schist, upper and lower continental crust.
DENSITY = np.array([3300., 3000., 2900., 3500., 2400., 2700., 2700., 2900.])
CRUST, ECLOGITE = 2, 3
LENGTH = 1e5  # m


def frame_state(model, frame):
    names = ('coordinate', 'connectivity', 'density', 'material volume fractions',
             'markerset.id', 'markerset.elem', 'markerset.mattype')
    x, cells, rho, fractions, ids, elem, kind = (model.read_field(frame, n) for n in names)
    fractions = fractions.reshape(len(cells), len(DENSITY))
    np.testing.assert_allclose(fractions.sum(axis=1), 1., rtol=0, atol=1e-12)
    assert fractions.min() >= 0.
    np.testing.assert_allclose(fractions @ DENSITY, rho, rtol=1e-12, atol=0.)
    order = np.argsort(ids)
    return x, cells, fractions, ids[order], elem[order].astype(int), kind[order].astype(int)


def check(exe, out, dim):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1', has_marker_output='yes')
    cfg['mesh'].update(xlength=repr(LENGTH), ylength=repr(LENGTH), zlength=repr(LENGTH),
                       resolution=repr(.25*LENGTH), smallest_size='.25', largest_size='1',
                       min_quality='.99')
    cfg['control'].update(gravity='0', fixed_dt='.0001', has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     mattype_option='1', num_mattype_layers='2', layer_mattypes=json.dumps([0, CRUST]),
                     mattype_layer_depths='[.3]')
    cfg['mat'].update(num_materials=str(len(DENSITY)), rho0=json.dumps(DENSITY.tolist()), alpha='[0]')
    cfg['markers'] = {'markers_per_element': '12'}
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'vbc_{side}': '1', f'vbc_val_{side}': '0',
                          f'hbc_{side}': '0', f'stress_bc_{side}': '0'})
    run_des(exe, out, 'seed', cfg)
    x = Dynearthsol(str(out/'seed')).read_field(0, 'coordinate')
    # 273 K at x = 0 to 1273 K at x = LENGTH. The eclogite boundary lies at
    # 773 K and 48 km, deepening to 82 km at 1273 K.
    edit_checkpoint(out/'seed.save.000000', replace={'temperature': 273. + 1000.*x[:, 0]/LENGTH})

    # One remesh creates the fractions.
    cfg['mesh']['conservative_material_remap'] = 'true'
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['sim'].update(modelname='remeshed', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    # The second step writes a checkpoint after the remesh, then remeshes again.
    cfg['sim']['max_steps'] = '2'
    log = run_des(exe, out, 'remeshed', cfg).stdout
    assert log.count('New mesh (MMG):') == 2
    frame = max(int(p.name.split('.')[2]) for p in out.glob('remeshed.chkpt.*.vtkhdf'))
    last = next(r for r in scan_frames(str(out/'remeshed')) if r['frame'] == frame)
    assert last['steps'] == 2

    # Steps 3-12 without remeshing; the step after step 10 converts markers.
    cfg['mesh'].update(min_quality='.01', smallest_size='.01')
    cfg['mat']['phase_change_option'] = '1'
    # Only this run, which does not remesh, reads PREM. The stress remap restores the
    # reference pressure, which a model without gravity does not carry.
    cfg['control']['ref_pressure_option'] = '1'
    cfg['sim'].update(modelname='phase', max_steps='12', restarting_from_modelname='remeshed',
                      restarting_from_frame=str(last['frame']))
    log = run_des(exe, out, 'phase', cfg).stdout
    assert 'New mesh' not in log
    model = Dynearthsol(str(out/'phase'))
    assert model.ndims == dim
    rows = sorted(scan_frames(model.modelname), key=lambda r: r['steps'])
    kinds = [model.read_field(r['frame'], 'markerset.mattype') for r in rows]
    changed = [k for k in range(1, len(rows)) if not np.array_equal(kinds[k], kinds[k-1])]
    assert len(changed) == 1, 'Exactly one step must convert markers.'
    before, after = (frame_state(model, rows[k]['frame']) for k in (changed[0]-1, changed[0]))
    np.testing.assert_array_equal(after[0], before[0])
    np.testing.assert_array_equal(after[1], before[1])
    np.testing.assert_array_equal(after[3], before[3])
    np.testing.assert_array_equal(after[4], before[4])
    x, cells, f0, _, elem, kind0 = before
    f1, kind1 = after[2], after[5]
    nelem = len(cells)
    converted = (kind0 == CRUST) & (kind1 == ECLOGITE)
    assert np.all((kind0 == kind1) | converted), 'Only crust may convert, and only to eclogite.'
    crust = np.bincount(elem[kind0 == CRUST], minlength=nelem)
    moved = np.bincount(elem[converted], minlength=nelem)
    expected = np.divide(f0[:, CRUST]*moved, crust, out=np.zeros(nelem), where=crust > 0)
    delta = f1 - f0
    np.testing.assert_allclose(delta[:, CRUST], -expected, rtol=0, atol=1e-14)
    np.testing.assert_allclose(delta[:, ECLOGITE], expected, rtol=0, atol=1e-14)
    others = np.arange(len(DENSITY))[(np.arange(len(DENSITY)) != CRUST) & (np.arange(len(DENSITY)) != ECLOGITE)]
    np.testing.assert_array_equal(delta[:, others], 0.)
    partial = (moved > 0) & (moved < crust)
    assert partial.any(), 'Some cell must convert only part of its crust markers.'

    # A phase conversion can round a pure cell's fraction just above one.
    # Read the checkpoint written after conversion through the normal restart path.
    converted_step = rows[changed[0]]['steps']
    restart = next(row for row in rows if row['steps'] >= converted_step and
                   (out/f"phase.chkpt.{row['frame']:06d}.vtkhdf").is_file())
    cfg['sim'].update(modelname='resumed', max_steps=str(restart['steps'] + 1),
                      restarting_from_modelname='phase', restarting_from_frame=str(restart['frame']))
    run_des(exe, out, 'resumed', cfg)

    volume = simplex_volumes(x, cells)
    crust_without_markers = (f0[:, CRUST] > 0) & (crust == 0)
    return dict(converted_markers=int(converted.sum()),
                cells_converting=int((moved > 0).sum()),
                cells_converting_partly=int(partial.sum()),
                crust_volume_before=float(volume @ f0[:, CRUST]),
                converted_volume=float(volume @ expected),
                material_volume_change=(volume @ delta).tolist(),
                max_fraction_error=float(np.abs(delta[:, CRUST] + expected).max()),
                unconverted_crust_without_markers=float(volume[crust_without_markers] @
                                                        f0[crust_without_markers, CRUST]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    print(json.dumps(check(args.exe, args.out, args.ndims), indent=2, allow_nan=False))
