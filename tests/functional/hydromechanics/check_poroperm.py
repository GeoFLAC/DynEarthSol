#!/usr/bin/env python3
"""Verify evolving porosity/permeability and exact hydraulic restart/remeshing.

Usage: check_poroperm.py EXECUTABLE OUTPUT_DIRECTORY
Runs the hydraulic PT fixture pt_remesh_restart.cfg through the restart
comparator pt_initial_checkpoint.py.
"""

import argparse
import copy
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames
from check_fluid_remap import local_pressure_remap, remap_case
from des_case import expect_exit, material_properties, read_config, restart_check, write_json
from des_test_utils import edit_checkpoint, run_des, simplex_volumes


def check_sediment(exe, folder, use_fractions, plastic=False):
    """Deposit new pores and preserve the retained recoverable and solid volumes."""
    sediment_phi = .12
    biot = np.array([.8, .95 if use_fractions else .8])
    cfg = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
    cfg['sim'].update(modelname='seed', max_steps='0', max_time_in_yr='1')
    cfg['mesh'].update(zlength='1', resolution='.25', min_quality='.01', smallest_size='.025',
                       conservative_material_remap=str(use_fractions).lower())
    cfg['control'].update(gravity='0', fixed_dt='.0001', has_PT='false', has_moving_mesh='true',
                          has_thermal_diffusion='false', porosity_evolution_option='1',
                          surface_diffusivity='5')
    cfg['ic'].update(weakzone_option='0', porosity_by_mattype=repr([.3, sediment_phi]), pore_pressure_option='2',
                     pore_pressure_value='0')
    # Keep the constitutive history active without appreciable recovery or yielding in one step.
    cfg['mat'].update(num_materials='2', mattype_sediment='1', hydraulic_perm='[0]',
                      rheology_type='elasto-plastic', cohesion0='[1e14]', cohesion1='[1e14]',
                      biot_coeff=repr(biot.tolist()), failure_pressure_coeff=repr(biot.tolist()),
                      pore_recovery_time='[1e30]')
    cfg['bc'].update(stress_bc_z1='0', hbc_z1='0')
    if plastic:
        cfg['control']['porosity_evolution_option'] = '2'
        del cfg['mat']['pore_recovery_time']
    run_des(exe, folder, 'seed', cfg)

    def relief(coords):
        coords = coords.copy()
        top = np.isclose(coords[:, -1], 0.)
        coords[top, -1] = .05 * np.prod(np.cos(2*np.pi*coords[top, :-1]), axis=1)
        return coords

    fields = {}
    seed = Dynearthsol(str(folder/'seed'))
    cells = seed.read_field(0, 'connectivity')
    if use_fractions:
        fields['material volume fractions'] = np.tile([.7, .3], len(cells))
    # The relief is part of the reference state, so the anti-locking reference volume moves with
    # it; else the edit reads as volumetric drift and its penalty moves the nodes.
    reference = simplex_volumes(relief(seed.read_field(0, 'coordinate')), cells)
    edit_checkpoint(folder/'seed.save.000000',
                    replace={'coordinate': relief, 'vol ref': reference, 'pore strain': -.08,
                             **({'structural porosity': .25} if plastic else {'pore dilation': .05})},
                    add=fields)
    cfg['control']['surface_process_option'] = '1'
    cfg['sim'].update(modelname='deposited', max_steps='1', is_restarting='true',
                      restarting_from_modelname='seed', restarting_from_frame='0')
    run_des(exe, folder, 'deposited', cfg)
    model = Dynearthsol(str(folder/'deposited'))
    before, after = scan_frames(model.modelname)
    i, j = before['frame'], after['frame']
    cells = model.read_field(i, 'connectivity')
    np.testing.assert_array_equal(cells, model.read_field(j, 'connectivity'))
    old_volume = simplex_volumes(model.read_field(i, 'coordinate'), cells)
    new_volume = simplex_volumes(model.read_field(j, 'coordinate'), cells)
    grew = new_volume > old_volume*(1. + 1e-10)
    assert grew.any()
    old_volume, new_volume = old_volume[grew], new_volume[grew]
    added = new_volume - old_volume
    field = 'structural porosity' if plastic else 'porosity'
    old_phi = model.read_field(i, field).ravel()[grew]
    new_phi = model.read_field(j, field).ravel()[grew]
    expected = (old_volume*old_phi + added*sediment_phi)/new_volume
    np.testing.assert_allclose(new_phi, expected, rtol=0., atol=5e-14)

    if plastic:
        # The stored transport history and the elastic pore volume mix separately.
        np.testing.assert_allclose(old_phi, .25, rtol=0, atol=1e-14)
        storage = model.read_field(i, 'porosity').ravel()[grew]
        expected_storage = (old_volume*storage + added*sediment_phi)/new_volume
        np.testing.assert_allclose(model.read_field(j, 'porosity').ravel()[grew],
                                   expected_storage, rtol=0., atol=5e-14)
        return dict(deposited_cells=int(grew.sum()), max_porosity_error=float(np.abs(new_phi-expected).max()))

    old_biot = new_biot = biot[0]
    old_ref = new_ref = .3
    solid_error = None
    if use_fractions:
        old_fractions = model.read_field(i, 'material volume fractions').reshape(-1, 2)[grew]
        new_fractions = model.read_field(j, 'material volume fractions').reshape(-1, 2)[grew]
        assert np.all(new_fractions[:, 1] > old_fractions[:, 1])
        old_biot, new_biot = old_fractions @ biot, new_fractions @ biot
        old_ref = old_fractions @ [.3, sediment_phi]
        new_ref = new_fractions @ [.3, sediment_phi]
        expected_solid = (old_volume*(1. - old_phi))[:, None]*old_fractions
        expected_solid[:, 1] += added*(1. - sediment_phi)
        solid = (new_volume*(1. - new_phi))[:, None]*new_fractions
        np.testing.assert_allclose(solid, expected_solid, rtol=5e-13, atol=0.)
        solid_error = float(np.abs(solid - expected_solid).max())

    # Inverting the Biot law gives the pore volume recovered by removing the stored dilation.
    old_dilation = model.read_field(i, 'pore dilation').ravel()[grew]
    new_dilation = model.read_field(j, 'pore dilation').ravel()[grew]

    def recoverable(ref, alpha, phi, dilation):
        # Measure strain from the tangent point and undo the full dilation.
        rate = alpha/ref
        join = alpha/(1. + rate)
        strain = np.where(phi >= join, np.log((alpha-join)/(alpha-phi)), np.log(phi/join)/rate)
        rest = strain - dilation
        closed = np.where(rest >= 0, alpha-(alpha-join)*np.exp(-rest), join*np.exp(rate*rest))
        return phi - closed

    old_recoverable = old_volume*recoverable(old_ref, old_biot, old_phi, old_dilation)
    new_recoverable = new_volume*recoverable(new_ref, new_biot, new_phi, new_dilation)
    assert np.all(old_recoverable > 0.)
    np.testing.assert_allclose(new_recoverable, old_recoverable, rtol=5e-13, atol=0.)
    return dict(deposited_cells=int(grew.sum()), max_porosity_error=float(np.abs(new_phi - expected).max()),
                max_recoverable_volume_error=float(np.abs(new_recoverable - old_recoverable).max()),
                max_solid_volume_error=solid_error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--permeability-model', type=int, choices=(1, 2), default=1)
    parser.add_argument('--exponent', type=float, default=3)
    args = parser.parse_args()
    exe, output = args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    summary = {}
    for mode in ('fixed', 'remesh', 'plastic-remesh', 'thermal-matrix', 'thermal-only'):
        moving = mode in ('remesh', 'plastic-remesh')
        cfg = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
        cfg['control']['porosity_evolution_option'] = '2' if mode == 'plastic-remesh' else '1'
        cfg['mat'].update(permeability_evolution_option=str(args.permeability_model))
        if args.permeability_model == 2:
            cfg['mat']['permeability_exponent'] = repr([args.exponent])
        cfg['control']['PT_absolute_tolerance'] = '1e-8'
        if not moving:
            cfg['control']['has_moving_mesh'] = 'false'
        if mode == 'thermal-matrix':
            cfg['control']['has_thermal_pressurization'] = 'true'
            cfg['bc']['surface_temperature'] = '283'
            cfg['mat'].update(alpha='[3e-5]', dual_porosity_storage='[1e-9]', dual_porosity_exchange='[1e-12]')
        if mode == 'thermal-only':
            cfg['control'].update(has_thermal_diffusion='true', has_thermal_pressurization='false', fixed_dt='500')
            cfg['ic'].update(temperature_option='4', temperature_background='303',
                             temperature_anomaly_amplitude='0')
            cfg['bc'].update(tbc_z0='1',tbc_z1='1')
            cfg['mat']['alpha'] = '[3e-5]'
        case = output / mode
        restart_check(exe, cfg, case, 4, 1, require_remesh=moving)
        model = Dynearthsol(str(case / 'fresh'))
        material = material_properties(cfg)
        phi0, alpha, grain = (material[key] for key in ('porosity', 'biot', 'grain_bulk'))
        k0 = json.loads(cfg['mat']['hydraulic_perm'])[0]
        cells = model.read_field(0, 'connectivity')
        strain0 = model.read_field(0, 'strain')[:, :model.ndims].sum(axis=1)
        pressure0 = model.read_field(0, 'pore pressure')[cells].mean(axis=1)
        temperature0 = model.read_field(0, 'temperature')[cells].mean(axis=1)
        max_phi_error = 0.0
        max_temperature_change = 0.0
        for frame in model.frames:
            phi = model.read_field(frame, 'porosity')
            phi_k = model.read_field(frame, 'structural porosity') if mode == 'plastic-remesh' else phi
            perm = model.read_field(frame, 'permeability')
            assert np.isfinite(phi).all() and ((phi > 0) & (phi < 1) & (phi <= alpha)).all()
            if args.permeability_model == 2:
                expected_k = k0 * (phi_k / phi0)**args.exponent
            else:
                expected_k = k0 * (phi_k / phi0)**3 * ((1 - phi0) / (1 - phi_k))**2
            np.testing.assert_allclose(perm, expected_k, atol=0, rtol=2e-14)
            if mode in ('fixed', 'thermal-only'):
                strain = model.read_field(frame, 'strain')[:, :model.ndims].sum(axis=1) - strain0
                dp = model.read_field(frame, 'pore pressure')[cells].mean(axis=1) - pressure0
                thermal_strain = 0.
                if mode == 'thermal-only':
                    dT = model.read_field(frame, 'temperature')[cells].mean(axis=1) - temperature0
                    max_temperature_change = max(max_temperature_change, float(np.abs(dT).max()))
                    thermal_strain = json.loads(cfg['mat']['alpha'])[0] * dT
                expected_phi = alpha - (alpha - phi0) * np.exp(-strain - dp / grain + thermal_strain)
                max_phi_error = max(max_phi_error, float(np.max(np.abs(phi - expected_phi))))
                np.testing.assert_allclose(phi, expected_phi, atol=5e-13, rtol=0)
        if mode == 'thermal-matrix':
            assert np.isfinite(model.read_field(model.frames[-1], 'matrix pressure')).all()
            assert np.any(model.read_field(1, 'matrix pressure'))
            without_exchange = copy.deepcopy(cfg)
            without_exchange['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                                           restarting_from_frame='1', max_steps='2')
            without_exchange['mat']['dual_porosity_exchange'] = '[0]'
            expect_exit(exe, case, 'disable-matrix-exchange', without_exchange, 22,
                        message='Cannot disable matrix exchange on restart with saved matrix pressure.')
        if mode == 'thermal-only':
            assert max_temperature_change > 1e-8
        if mode == 'plastic-remesh':
            np.testing.assert_allclose(phi_k, phi0, rtol=0, atol=1e-14)
            assert np.max(np.abs(phi - phi0)) > 1e-8
        else:
            assert np.max(np.abs(phi - phi0)) > 1e-8, 'Loaded porosity did not evolve'
        summary[mode] = dict(ndims=int(model.ndims), frames=len(model.frames),
                             phi_min=float(phi.min()), phi_max=float(phi.max()),
                             max_phi_error=max_phi_error if mode in ('fixed', 'thermal-only') else None,
                             exact_restart=True, changed_mesh=moving)
    mixed = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
    mixed['control'].update(porosity_evolution_option='1', PT_absolute_tolerance='1e-8')
    mixed['mesh']['conservative_material_remap'] = 'true'
    mixed['ic'].update(mattype_option='1', num_mattype_layers='2',
                       layer_mattypes='[0, 1]', mattype_layer_depths='[.5]')
    mixed['mat'].update(num_materials='2', hydraulic_perm='[1.03e-12, 2e-13]',
                        permeability_evolution_option=str(args.permeability_model))
    if args.permeability_model == 2:
        mixed['mat']['permeability_exponent'] = repr([args.exponent])
    restart_check(exe, mixed, output / 'mixed-material-remesh', 4, 1, require_remesh=True)
    fresh = Dynearthsol(str(output / 'mixed-material-remesh' / 'fresh'))
    f = fresh.read_field(fresh.frames[-1], 'material volume fractions').reshape(-1, 2)
    assert (f > 0.).any(axis=0).all()
    summary['mixed-material-remesh'] = dict(exact_restart=True, changed_mesh=True)
    summary['explicit-remesh'], dim = remap_case(exe, output/'explicit-remesh', 'evolving', None, fresh.ndims)
    summary['thermal-remesh'] = local_pressure_remap(exe, output/'thermal-remesh', dim, None, 0,
                                                     thermal=True, evolving=True)
    summary['sediment'] = {
        mode: check_sediment(exe, output / ('sediment-' + mode), mode == 'fractions')
        for mode in ('markers', 'fractions')
    }
    summary['sediment']['plastic'] = check_sediment(exe, output/'sediment-plastic', True, plastic=True)
    write_json(output / 'summary.json', summary)
    print('PASS: Biot porosity, permeability law', args.permeability_model,
          'exact restart and remeshing')


if __name__ == '__main__':
    main()
