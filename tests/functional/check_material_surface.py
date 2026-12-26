#!/usr/bin/env python3
"""Check conservative material volume fractions under surface erosion and deposition.

A remesh first creates the fractions on a domain with a cosine top surface.
Surface diffusion (surface_process_option 1) then erodes the crests and fills
the troughs. Near-zero elastic moduli keep every node still except the top
nodes the surface process moves, so each cell's volume changes only by erosion
or deposition. Between consecutive frames a cell that grew by dV to V must
keep each material's volume f_m (V - dV) and add dV of mattype_sediment, and a
cell that shrank keeps its fractions. The check replays these rules from the
frame volumes and compares the final fractions with the solver's.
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

DENSITY = np.array([2600., 3200., 2200.])
SEDIMENT = 2
STEPS = 20


def check(exe, out, dim):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1', has_marker_output='yes')
    cfg['mesh'].update(zlength='1', resolution='.25', smallest_size='.25', largest_size='1',
                       min_quality='.99')
    cfg['control'].update(gravity='0', fixed_dt='.0001', has_PT='false', is_quasi_static='false',
                          has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false', surface_diffusivity='5')
    cfg['ic'].update(weakzone_option='0', has_body_force_adjustment='false',
                     mattype_option='1', num_mattype_layers='2', layer_mattypes='[0, 1]',
                     mattype_layer_depths='[.45]')
    nmat = len(DENSITY)
    # The sediment's own porosity sets the pores it brings; in this dry run the fractions
    # still split the whole cell, so it must not change the sediment they gain.
    cfg['mat'].update(num_materials=str(nmat), rho0=json.dumps(DENSITY.tolist()), alpha='[0]',
                      mattype_sediment=str(SEDIMENT), bulk_modulus='[1e-6]', shear_modulus='[1e-6]')
    cfg['ic']['porosity_by_mattype'] = '[0.3, 0.3, 0.1]'
    for side in ('x0', 'x1', 'y0', 'y1', 'z0'):
        cfg['bc'].update({f'vbc_{side}': '1', f'vbc_val_{side}': '0'})
    for side in ('x0', 'x1', 'y0', 'y1', 'z0', 'z1'):
        cfg['bc'].update({f'hbc_{side}': '0', f'stress_bc_{side}': '0'})
    run_des(exe, out, 'seed', cfg)

    def relief(x):
        z = x.copy()
        top = np.isclose(x[:, -1], 0.)
        shape = np.prod(np.cos(2*np.pi*x[:, :-1]), axis=1)
        z[top, -1] = .05*shape[top]
        return z

    edit_checkpoint(out/'seed.save.000000', replace={'coordinate': relief})

    # One remesh on the relief creates the fractions.
    cfg['mesh']['conservative_material_remap'] = 'true'
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['sim'].update(modelname='remeshed', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    # The second step writes a checkpoint after the remesh, then remeshes again.
    cfg['sim']['max_steps'] = '2'
    log = run_des(exe, out, 'remeshed', cfg).stdout
    assert log.count('New mesh (MMG):') == 2
    frame = max(int(p.name.split('.')[2]) for p in out.glob('remeshed.save.*.vtkhdf'))
    last = next(r for r in scan_frames(str(out/'remeshed')) if r['frame'] == frame)
    assert last['steps'] == 2

    # The replay needs one mesh throughout, but erosion shrinks the cells at the crests, and the
    # smallest cell that MMG makes depends on the platform: keep the tiny-cell trigger far below it.
    cfg['mesh'].update(min_quality='.01', smallest_size='.001')
    cfg['control']['surface_process_option'] = '1'
    cfg['sim'].update(modelname='surface', max_steps=str(last['steps'] + STEPS),
                      restarting_from_modelname='remeshed', restarting_from_frame=str(last['frame']))
    log = run_des(exe, out, 'surface', cfg).stdout
    assert 'New mesh' not in log
    model = Dynearthsol(str(out/'surface'))
    assert model.ndims == dim
    frames = [r['frame'] for r in scan_frames(model.modelname) if r['steps'] >= last['steps']]
    assert len(frames) == STEPS + 1

    def state(frame):
        x, cells, rho, f = (model.read_field(frame, n) for n in
                            ('coordinate', 'connectivity', 'density', 'material volume fractions'))
        f = f.reshape(len(cells), nmat)
        np.testing.assert_allclose(f.sum(axis=1), 1., rtol=0, atol=1e-12)
        assert f.min() >= 0.
        np.testing.assert_allclose(f @ DENSITY, rho, rtol=1e-12, atol=0.)
        return x, cells, simplex_volumes(x, cells), f

    x0, cells, v_prev, f_start = state(frames[0])
    top = (model.read_field(frames[0], 'bcflag').astype(int) & 32) != 0  # BOUNDZ1
    replay = f_start.copy()
    grew = np.zeros(len(cells), dtype=bool)
    shrank = np.zeros(len(cells), dtype=bool)
    for frame in frames[1:]:
        x, cells_now, v, f = state(frame)
        np.testing.assert_array_equal(cells_now, cells)
        moved = np.abs(x - x0).max(axis=1) > 1e-14
        assert np.all(top[moved]), 'Only the surface process may move nodes.'
        added = np.where(v > v_prev, (v - v_prev)/v, 0.)
        replay *= (1. - added)[:, None]
        replay[:, SEDIMENT] += added
        grew |= v > v_prev*(1 + 1e-12)
        shrank |= v < v_prev*(1 - 1e-12)
        v_prev = v
    np.testing.assert_allclose(f, replay, rtol=0, atol=1e-12)
    assert grew.any() and shrank.any(), 'The diffusion must both deposit and erode.'
    v_start = simplex_volumes(x0, cells)
    material_volume_change = v_prev @ f - v_start @ f_start
    # Erosion removes every material in proportion; deposition adds only sediment.
    assert np.all(material_volume_change[np.arange(nmat) != SEDIMENT] <= 1e-15)
    return dict(cells_depositing=int(grew.sum()), cells_eroding=int(shrank.sum()),
                deposited_sediment_volume=float(material_volume_change[SEDIMENT]),
                material_volume_change=material_volume_change.tolist(),
                max_fraction_error=float(np.abs(f - replay).max()),
                max_sediment_fraction=float(f[:, SEDIMENT].max()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    print(json.dumps(check(args.exe, args.out, args.ndims), indent=2, allow_nan=False))
