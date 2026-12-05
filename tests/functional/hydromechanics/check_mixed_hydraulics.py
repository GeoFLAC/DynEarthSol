#!/usr/bin/env python3
"""Check a mixed porous and nonporous mesh through flow, remeshing and restart."""

import argparse
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames

from check_fluid_remap import continuation
from des_case import expect_exit, read_config, reset_boundaries, run_des, write_json
from des_test_utils import simplex_volumes

PHI, ALPHA = .3, .6
BULK = SHEAR = 1e7
WET_FLUID_BULK = 2e9
STORAGE = PHI/WET_FLUID_BULK + (ALPHA-PHI)*(1-ALPHA)/BULK
INFLOW, DT = 1e-5, .01


def configuration(remesh, dim):
    cfg = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='flow', max_steps='3', has_marker_output='true')
    cfg['mesh'].update(xlength='1', ylength='1', zlength='1', resolution='.25',
                       smallest_size='.125', largest_size='.25',
                       min_quality='.99' if remesh else '0')
    cfg['control'].update(has_PT='false', has_moving_mesh=str(remesh).lower(), gravity='0',
                          fixed_dt=str(DT), is_using_mixed_stress='false',
                          has_thermal_diffusion='false')
    cfg['ic'].update(mattype_option='1', layer_mattypes='[1,0]', mattype_layer_depths='[0.5]',
                     weakzone_option='0', has_body_force_adjustment='false',
                     pore_pressure_option='2', pore_pressure_value='0', porosity=f'[0,{PHI}]')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0', stress_bc='0')
    cfg['bc'].update(hbc_z1='3', hbc_val_z1=str(-INFLOW), hbc_z0='3', hbc_val_z0='-1')
    del cfg['mat']['porosity']
    cfg['mat'].update(num_materials='2', mattype_ref='0',
                      biot_coeff=f'[1,{ALPHA}]', bulk_modulus=f'[{BULK}]',
                      shear_modulus=f'[{SHEAR}]', is_plane_strain=str(dim == 2).lower(),
                      hydraulic_perm='[1e-9]', fluid_bulk_modulus=f'[7e8,{WET_FLUID_BULK}]')
    return cfg


def wet_fraction(model, frame, nelem):
    e = model.read_field(frame, 'markerset.elem').astype(int)
    material = model.read_field(frame, 'markerset.mattype').astype(int)
    counts = np.bincount(e, minlength=nelem)
    assert np.all(counts > 0)
    return np.bincount(e, weights=material, minlength=nelem)/counts


def check_case(exe, folder, dim, remesh):
    cfg = configuration(remesh, dim)
    run_des(exe, folder, 'input', cfg)
    model = Dynearthsol(str(folder/'flow'))
    assert model.ndims == dim
    rows = scan_frames(model.modelname)
    assert rows[-1]['steps'] == 3
    has_remesh = any(a['steps'] == b['steps'] for a, b in zip(rows, rows[1:]))
    assert has_remesh == remesh
    volume_error = dry_stress_error = 0.
    mixed_cells = 0
    for row in rows:
        frame, step = row['frame'], row['steps']
        nodes, cells = (model.read_field(frame, field) for field in ('coordinate', 'connectivity'))
        wet = wet_fraction(model, frame, len(cells))
        active = wet > 0
        assert np.any(active) and np.any(~active)
        mixed_cells = max(mixed_cells, int(np.count_nonzero((wet > 0) & (wet < 1))))
        support = np.zeros(len(nodes), dtype=bool)
        support[cells[active]] = True
        pressure = model.read_field(frame, 'pore pressure')
        assert np.all(np.isfinite(pressure))
        np.testing.assert_array_equal(pressure[~support], 0.)
        volume = simplex_volumes(nodes, cells)
        strain = model.read_field(frame, 'strain')
        dilation = strain[:, :dim].sum(axis=1)
        cell_pressure = pressure[cells].mean(axis=1)
        fluid = volume @ (wet*(STORAGE*cell_pressure + ALPHA*dilation))
        delivered = INFLOW*DT*step
        volume_error = max(volume_error, abs(fluid-delivered))
        if step:
            balance = model.read_field(frame, 'fluid balance')
            np.testing.assert_allclose(balance[3], INFLOW*DT, atol=2e-14, rtol=0)
            np.testing.assert_allclose(balance[4], 0, atol=2e-14, rtol=0)
        if not remesh:
            stress = model.read_field(frame, 'stress')[:, :dim]
            elastic = 2*SHEAR*strain[:, :dim] + (BULK-2*SHEAR/3)*dilation[:, None]
            expected = elastic-(ALPHA*wet*cell_pressure)[:, None]
            np.testing.assert_allclose(stress, expected, rtol=0, atol=1e-6)
            dry_stress_error = max(dry_stress_error,
                                   float(np.max(np.abs(stress[~active]-elastic[~active]))))
    assert volume_error < 1e-10*INFLOW*DT*rows[-1]['steps'], volume_error
    payloads = continuation(exe, folder, cfg, rows) if remesh else 0
    return dict(dimension=dim, remesh=remesh, maximum_volume_error=volume_error,
                maximum_dry_stress_error_Pa=dry_stress_error, mixed_cells=mixed_cells,
                exact_restart_payloads=payloads)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    exe, out = args.executable.resolve(), args.output.resolve()
    out.mkdir(parents=True)
    results = [check_case(exe, out/name, args.ndims, remesh)
               for remesh, name in ((False, 'fixed'), (True, 'remeshing'))]
    cfg = configuration(False, args.ndims)
    cfg['fluid_source'] = dict(num_points='1', point_x='[0.31]', point_y='[0.31]',
                               point_z='[-0.84]', point_unit='m', point_rate_model='constant_rate',
                               point_rate='[1e-5]')
    expect_exit(exe, out, 'dry-source', cfg, 51,
                message='could not be mapped into a porous element')
    write_json(out/'summary.json', results)
    print(results, flush=True)


if __name__ == '__main__':
    main()
