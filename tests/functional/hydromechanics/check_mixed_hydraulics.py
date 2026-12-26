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
from mass_reference import spherical_mixture

PHI, ALPHA = .3, .6
BULK = SHEAR = 1e7
WET_FLUID_BULK = 2e9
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
                     pore_pressure_option='2', pore_pressure_value='0', porosity_by_mattype=f'[0,{PHI}]')
    reset_boundaries(cfg['bc'], vbc='3', vbc_val='0', hbc='0', stress_bc='0')
    cfg['bc'].update(hbc_z1='3', hbc_val_z1=str(-INFLOW), hbc_z0='3', hbc_val_z0='-1')
    cfg['mat'].update(num_materials='2', mattype_ref='0',
                      biot_coeff=f'[1,{ALPHA}]', bulk_modulus=f'[{BULK}]',
                      shear_modulus=f'[{SHEAR}]', is_plane_strain=str(dim == 2).lower(),
                      hydraulic_perm='[1e-9]', fluid_bulk_modulus=f'[7e8,{WET_FLUID_BULK}]')
    return cfg


def material_one_fraction(model, frame, nelem):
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
        wet = material_one_fraction(model, frame, len(cells))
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
        # Both materials have the same drained moduli. The common
        # strain gives alpha = wet*ALPHA and phi = wet*PHI. Compute
        # 1/Ks = (1-alpha)/K from this frame before forming 1/M.
        phi = wet*PHI
        alpha = wet*ALPHA
        inverse_biot_modulus = phi/WET_FLUID_BULK + (alpha-phi)*(1-alpha)/BULK
        fluid = volume @ (inverse_biot_modulus*cell_pressure + alpha*dilation)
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


def check_porous_boundary(exe, folder):
    """The porous interior edge joins two top nodes beneath a dry roof."""
    folder.mkdir()
    poly = folder/'roof.poly'
    poly.write_text("""5 2 0 0
0 0 -1
1 2 -1
2 2 0
3 1 1
4 0 0
6 1
0 0 1 16
1 1 2 2
2 2 3 32
3 3 4 32
4 4 0 1
5 2 4 0
0
2
0 1 -.5 0 100
1 1 .5 1 100
""")
    cfg = configuration(False, 2)
    cfg['mesh'].update(meshing_option='90', poly_filename=str(poly), xlength='2',
                       zlength='2', resolution='10', min_angle='0')
    cfg['ic'].update(mattype_option='0', porosity_by_mattype='[0.3,0]')
    cfg['mat'].update(hydraulic_perm='[0]', biot_coeff='[0.6,0]')
    cfg['control']['has_poroelastic_pressure_feedback'] = 'false'
    cfg['bc'].update(hbc_z1='2', hbc_val_z1='80000', hbc_z0='2', hbc_val_z0='10000')
    run_des(exe, folder, 'roof', cfg)
    model = Dynearthsol(str(folder/'flow'))
    assert model.ndims == 2
    phi = model.read_field(0, 'porosity')
    assert np.any(phi == 0) and np.any(phi > 0)
    nodes = model.read_field(0, 'coordinate')
    expected = np.where(nodes[:, 1] == -1, 10000., 0.)
    assert np.count_nonzero(expected) == 2
    for frame in model.frames:
        np.testing.assert_array_equal(model.read_field(frame, 'pore pressure'), expected)


def check_dry_mixture(exe, folder, dim):
    """Recover the dry elastic stress from the marker fractions and measured strain."""
    cfg = configuration(False, dim)
    cfg['control'].update(has_hydraulic_diffusion='false', is_quasi_static='false', fixed_dt='1e-4')
    cfg['ic'].update(porosity_by_mattype='[0,0]', mattype_layer_depths='[.21]')
    # Different Poisson ratios distinguish the coupled solution from geometric means at 50:50.
    k, g = [32e9, 40e9], [24e9, 8e9]
    cfg['mat'].update(bulk_modulus=str(k), shear_modulus=str(g))
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
    cfg['bc']['vbc_val_z1'] = '-.1'
    run_des(exe, folder, 'input', cfg)
    model = Dynearthsol(str(folder/'flow'))
    frame = model.frames[-1]
    strain = model.read_field(frame, 'strain')
    stress = model.read_field(frame, 'stress')
    fraction = material_one_fraction(model, frame, len(stress))
    dilation = strain[:, :dim].sum(axis=1)
    mixed = (fraction > 0) & (fraction < 1)
    assert np.any(mixed & (dilation != 0))
    weights = np.column_stack((1-fraction, fraction))
    bulk, shear, _ = spherical_mixture(weights, k, g, [0])
    expected = 2*shear[:, None]*strain
    expected[:, :dim] += ((bulk-2*shear/3)*dilation)[:, None]
    np.testing.assert_allclose(stress, expected, rtol=0, atol=1e-6)


def check_nonporous_plane_strain(exe, folder):
    """With zero porosity, switching on transport leaves explicit NMD unchanged."""
    cfg = configuration(False, 2)
    cfg['ic'].update(porosity_by_mattype='[0,0]', initial_stress_option='1',
                     initial_stress='[-1e5,-2e5,1e4]')
    cfg['control']['is_using_mixed_stress'] = 'true'
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
    cfg['bc'].update(vbc_x1='0', vbc_z1='0')
    for mode in ('false', 'true'):
        cfg['control']['has_hydraulic_diffusion'] = mode
        run_des(exe, folder/mode, 'input', cfg)
    dry, hydraulic = (Dynearthsol(str(folder/mode/'flow')) for mode in ('false', 'true'))
    assert dry.ndims == hydraulic.ndims == 2
    assert dry.frames == hydraulic.frames
    assert np.any(dry.read_field(dry.frames[-1], 'stress') != dry.read_field(0, 'stress'))
    for frame in dry.frames:
        for field in ('stress', 'velocity', 'pore pressure'):
            np.testing.assert_array_equal(hydraulic.read_field(frame, field),
                                          dry.read_field(frame, field))


# Every element starts as material 0 and turns into material 1.
def phase_transition_configuration():
    cfg = configuration(False, 2)
    cfg['sim']['max_steps'] = '11'
    cfg['ic'].update(num_mattype_layers='1', layer_mattypes='[0]', mattype_layer_depths='[]',
                     porosity_by_mattype='[0.3,0.3]')
    cfg['bc'].update(surface_temperature='1200', mantle_temperature='1200')
    reset_boundaries(cfg['bc'], vbc='1', vbc_val='0', hbc='0', stress_bc='0')
    cfg['mat'].update(phase_change_option='3', has_serpentinization='false',
                      has_eclogitization='false', has_hydrous_mantle_dehydration='true',
                      mattype_hydrous_mantle='0', mattype_mantle='1', biot_coeff='[0.6]')
    return cfg


def check_phase_transition(exe, folder):
    cfg = phase_transition_configuration()
    cfg['ic']['porosity_by_mattype'] = '[0.3,0]'
    expect_exit(exe, folder/'different', 'phase', cfg, 11,
                message='same reference porosity across phase transitions')
    cfg['ic']['porosity_by_mattype'] = '[0.3,0.3]'
    run_des(exe, folder/'same', 'phase', cfg)
    model = Dynearthsol(str(folder/'same'/'flow'))
    np.testing.assert_array_equal(model.read_field(0, 'material'), 0)
    np.testing.assert_array_equal(model.read_field(model.frames[-1], 'material'), 1)


def check_saturation_phase_change(exe, folder):
    # Sealed, without flow or strain coupling, so only the phase change can
    # alter the water. Under suction the Gardner law holds less water than the
    # saturated law at the same pressure; at positive pressure both hold phi.
    cfg = phase_transition_configuration()
    cfg['control']['has_poroelastic_pressure_feedback'] = 'false'
    cfg['mat'].update(hydraulic_perm='[0]', fluid_bulk_modulus='[7e8,7e8]',
                      pore_saturation_option='[3,0]', pore_saturation_alpha='[2e-4,2e-4]')
    cfg['ic']['pore_pressure_value'] = '-5000'
    expect_exit(exe, folder/'suction', 'phase', cfg, 11, message='different saturation')
    cfg['ic']['pore_pressure_value'] = '5000'
    run_des(exe, folder/'saturated', 'phase', cfg)
    model = Dynearthsol(str(folder/'saturated'/'flow'))
    np.testing.assert_array_equal(model.read_field(model.frames[-1], 'material'), 1)
    water = []
    for frame in model.frames:
        cells = model.read_field(frame, 'connectivity')
        volume = simplex_volumes(model.read_field(frame, 'coordinate'), cells)
        np.testing.assert_array_equal(model.read_field(frame, 'pore pressure'), 5000.)
        water.append(float(volume@(model.read_field(frame, 'porosity')*model.read_field(frame, 'pore saturation'))))
    assert water[0] > 0 and np.ptp(water) == 0, water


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
    check_dry_mixture(exe, out/'dry-mixture', args.ndims)
    cfg = configuration(False, args.ndims)
    cfg['fluid_source'] = dict(num_points='1', point_x='[0.31]', point_y='[0.31]',
                               point_z='[-0.84]', point_rate_model='constant_rate',
                               point_rate='[1e-5]')
    expect_exit(exe, out, 'dry-source', cfg, 51,
                message='could not be mapped into a porous element')
    if args.ndims == 2:
        check_porous_boundary(exe, out/'porous-boundary')
        check_nonporous_plane_strain(exe, out/'plane-strain')
        check_phase_transition(exe, out/'phase-transition')
        check_saturation_phase_change(exe, out/'saturation-phase-change')
    write_json(out/'summary.json', results)
    print(results, flush=True)


if __name__ == '__main__':
    main()
