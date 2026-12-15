#!/usr/bin/env python3
"""Open an initially nonporous fault beside a pressurized aquifer in DES."""

import argparse
import copy
import json
from math import fsum
from pathlib import Path

import numpy as np
import h5py

import check_plastic_content as fixture
from des_case import expect_exit, run_model, write_json, write_poly
from des_test_utils import (checkpoint_arrays, compare_continuation, fields, lumped_volumes,
                            physical_differences, simplex_volumes)
from Dynearthsol import scan_frames

RHO_WATER = 1000.
FLUID_BULK = 1e6


def permeability_ratio(phi, reference, model=1, exponent=3):
    if model == 2:
        return (phi/reference)**exponent
    return (phi/reference)**3*((1-reference)/(1-phi))**2


def setup(poly, porous_host=False):
    # The first column is the aquifer. The second can open or remain sealed.
    # The two remaining columns are the initially nonporous fault.
    x = (0., .25, .5, .75, 1.)
    z = (-1., -.75, -.5, -.25, 0.)
    points = [(xi, zi) for zi in z for xi in x]
    sides = [(range(0, 5), 16), (range(4, 25, 5), 2),
             (range(20, 25), 32), (range(0, 21, 5), 1),
             (range(1, 22, 5), 0), (range(2, 23, 5), 0)]
    centers = [.125, .375, .625]
    if porous_host:
        sides.append((range(3, 24, 5), 0))
        centers.append(.875)
    edges = [(i, j, tag) for nodes, tag in sides for i, j in zip(nodes, nodes[1:])]
    write_poly(poly, points, edges, [(xi, -.375, m, .04) for m, xi in enumerate(centers)])


def configuration(poly, seal=False, inlet_pressure=8000, mixed_stress=False,
                  finite_density=False, porous_host=False, permeability_model=1):
    cfg = fixture.configuration('explicit', 10)
    cfg['sim'].update(max_steps='480', output_step_interval='1', has_derived_fields='yes',
                      derived_fields='[plastic-dilation]')
    cfg['mesh'].update(meshing_option='90', meshing_elem_shape='0', poly_filename=str(poly),
                       xlength='1', zlength='1', resolution='.25', min_angle='0',
                       quality_check_step_interval='10')
    cfg['control'].update(fixed_dt='.01', porosity_evolution_option='2',
                          is_using_mixed_stress=str(mixed_stress).lower())
    if finite_density:
        cfg['control']['fluid_mass_option'] = '1'
    # Keep the feeding layer's pore volume positive over the full compression.
    porosity = [.2, 0., 0.]
    reference = [.2, .2, .2]
    k_open = (.45**2/180)*(.2**3/(1-.2)**2)
    permeability = [1e-9, 0. if seal else k_open, k_open]
    pressure_coeff = [1., 1., 1.]
    if porous_host:
        porosity.append(.002)
        reference.append(.002)
        permeability.append(1e-10)
        pressure_coeff.append(.002)
        cfg['ic']['water_saturation_by_mattype'] = '[1,1,1,0]'
    cfg['ic'].update(mattype_option='0', porosity_by_mattype=repr(porosity))
    cfg['bc'].update(vbc_val_z1='-.02', hbc_x0='2', hbc_val_x0=str(inlet_pressure))
    cfg['mat'].update(num_materials=str(len(porosity)), hydraulic_perm=repr(permeability),
                      permeability_reference_porosity=repr(reference),
                      permeability_evolution_option=str(permeability_model), biot_coeff=repr(pressure_coeff),
                      failure_pressure_coeff=repr(pressure_coeff))
    return cfg


def analyze(model, finite_density):
    assert model.ndims == 2
    x, cells = (model.read_field(0, name) for name in ('coordinate', 'connectivity'))
    volumes = simplex_volumes(x, cells)
    cell_x = x[cells, 0].mean(axis=1)
    aquifer, fault = cell_x < .25, cell_x > .5
    interior = x[:, 0] > .5
    initially_dry = lumped_volumes(x, cells, volumes*model.read_field(0, 'porosity')) == 0
    assert fault.any() and interior.any() and initially_dry.any()
    initial = fsum(model.read_field(0, 'fluid mass'))
    supplied = []
    history = []
    error = 0.
    for row in scan_frames(model.modelname):
        frame = row['frame']
        mass, pressure, phi, opening, balance = (model.read_field(frame, name) for name in
            ('fluid mass', 'pore pressure', 'porosity', 'pore dilation', 'fluid mass balance'))
        volumetric_strain = model.read_field(frame, 'strain')[:, :model.ndims].sum(axis=1)
        reference_phi = np.where(aquifer, .2, phi)
        capacity = RHO_WATER*lumped_volumes(x, cells, volumes*(reference_phi + aquifer*volumetric_strain))
        np.testing.assert_array_equal(mass[capacity == 0], 0.)
        saturated = mass > capacity
        expected = np.zeros_like(pressure)
        excess = mass[saturated]-capacity[saturated]
        if finite_density:
            expected[saturated] = FLUID_BULK*np.log1p(excess/capacity[saturated])
        else:
            reference = RHO_WATER*lumped_volumes(x, cells, volumes*reference_phi)
            expected[saturated] = FLUID_BULK*excess/reference[saturated]
        np.testing.assert_allclose(pressure, expected, atol=1e-9, rtol=1e-12)
        np.testing.assert_allclose(phi[fault], -np.expm1(-opening[fault]), atol=1e-14)
        assert np.all(mass >= 0)
        if row['steps']:
            supplied.append(balance[3])
        error = max(error, abs(fsum(mass)-initial-fsum(supplied)), abs(balance[4]))
        history.append([row['time'], fsum(mass[interior]), pressure[initially_dry].max(),
                        np.average(opening[fault], weights=volumes[fault])])
    assert error < 1e-10, error
    return np.asarray(history), error


def check_host(executable, out, finite_density):
    poly = out/'host.poly'
    setup(poly, porous_host=True)
    result = {}
    for seal in (False, True):
        name = 'host_sealed' if seal else 'host_connected'
        cfg = configuration(poly, seal=seal, porous_host=True, finite_density=finite_density)
        cfg['mat']['failure_pressure_coeff'] = '[0.75,1,1,1]'
        cfg['sim'].update(max_steps='800', derived_fields='[]')
        model = run_model(executable, out, cfg, name)
        coordinates = model.read_field(0, 'coordinate')
        host = coordinates[:, 0] > .75
        cells = model.read_field(0, 'connectivity')
        aquifer = coordinates[cells, 0].mean(axis=1) < .25
        assert host.any()
        initial = model.read_field(0, 'fluid mass')
        np.testing.assert_array_equal(initial[host], 0.)
        total_boundary = fsum(model.read_field(frame, 'fluid mass balance')[3] for frame in model.frames[1:])
        final = model.read_field(model.frames[-1], 'fluid mass')
        porosity = model.read_field(model.frames[-1], 'porosity')
        plastic = model.read_field(model.frames[-1], 'plastic pore content')
        assert np.any(plastic[aquifer] != 0)
        fields = checkpoint_arrays(f'{model.modelname}.save.{model.frames[-1]:06d}', ('pore dilation',))
        opening = -.8*np.expm1(-fields['pore dilation'][aquifer])
        np.testing.assert_allclose(porosity[aquifer], .2 + plastic[aquifer] + opening, rtol=0, atol=1e-14)
        assert abs(fsum(final)-fsum(initial)-total_boundary) < 1e-10
        result[name] = fsum(final[host])
    assert result['host_connected'] > 0 and result['host_sealed'] == 0, result
    return result


def check_undrained(exe, out, poly, finite_density):
    cfg = configuration(poly, seal=True, finite_density=finite_density)
    cfg['sim']['max_steps'] = '60'
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    cfg['ic']['porosity_by_mattype'] = '[.05,0,0]'
    cfg['mat']['permeability_reference_porosity'] = '[.05,.2,.2]'
    phi = .05
    alpha = .6 if finite_density else 1.
    kd = json.loads(cfg['mat']['bulk_modulus'])[0]
    cfg['mat']['biot_coeff'] = cfg['mat']['failure_pressure_coeff'] = repr([alpha, 1., 1.])
    model = run_model(exe, out, cfg, 'undrained')
    x, conn = (model.read_field(0, name) for name in ('coordinate', 'connectivity'))
    volume = simplex_volumes(x, conn)
    aquifer = x[conn, 0].mean(axis=1) < .25
    weights = lumped_volumes(x, conn, volume*aquifer)
    initial = RHO_WATER*phi*weights
    storage = phi/FLUID_BULK + (alpha-phi)*(1-alpha)/kd
    grain_storage = (alpha-phi)*(1-alpha)/kd
    for frame in model.frames[1:]:
        p = model.read_field(frame, 'pore pressure')
        strain = model.read_field(frame, 'strain')[:, :model.ndims].sum(axis=1)
        deformed = RHO_WATER*lumped_volumes(x, conn, volume*aquifer*alpha*strain)
        saturated = weights > 0
        if finite_density:
            content = np.exp(p/FLUID_BULK)*(initial + deformed + RHO_WATER*weights*grain_storage*p)
        else:
            content = initial + deformed + RHO_WATER*weights*storage*p
        np.testing.assert_allclose(model.read_field(frame, 'fluid mass')[saturated], content[saturated],
                                   atol=1e-10, rtol=0)
        assert abs(fsum(content)-fsum(initial)) < 1e-10
    pressure = np.average(p, weights=weights)
    assert pressure > 1e4, 'sealed aquifer compression must generate positive pressure'
    if not finite_density:
        np.testing.assert_allclose(pressure, -alpha*np.average(strain, weights=volume*aquifer)/storage,
                                   rtol=1e-10)
    return float(pressure)


def check_drained_compression(exe, out, poly):
    cfg = configuration(poly, seal=True)
    cfg['sim'].update(max_steps='48', derived_fields='[]', output_step_interval='4')
    width = .25
    pressure_at_inlet = float(cfg['bc']['hbc_val_x0'])
    permeability = json.loads(cfg['mat']['hydraulic_perm'])[0]
    viscosity = json.loads(cfg['mat']['fluid_visc'])[0]
    results = {}
    for name, bulk in (('drained', FLUID_BULK), ('drained-stiff-water', 2.2e9)):
        cfg['mat']['fluid_bulk_modulus'] = repr([bulk])
        model = run_model(exe, out, cfg, name)
        x, conn = (model.read_field(0, field) for field in ('coordinate', 'connectivity'))
        volume = simplex_volumes(x, conn)
        aquifer = x[conn, 0].mean(axis=1) < width
        far = np.isclose(x[:, 0], width)
        start, end = list(scan_frames(model.modelname))[-2:]
        strain = [model.read_field(r['frame'], 'strain')[aquifer, :model.ndims].sum(axis=1)
                  for r in (start, end)]
        rate = np.average(strain[1] - strain[0], weights=volume[aquifer])/(end['time'] - start['time'])
        # Steady 1D diffusion in a uniformly compressed, saturated strip.
        # Zero pressure increment at x=0 and zero flux at x=width imply
        # p(width)-p(0) = -alpha*strain_rate*width^2*viscosity/(2*permeability).
        expected = -rate*width**2*viscosity/(2*permeability)
        observed = float(model.read_field(end['frame'], 'pore pressure')[far].mean()) - pressure_at_inlet
        assert expected > 400., expected
        # The coupled fixture has a slightly nonuniform strain rate.
        np.testing.assert_allclose(observed, expected, rtol=.15, atol=0)
        results[name] = dict(observed_Pa=observed, reference_Pa=float(expected))
    return results


def check_dry_mixed_stress(exe, out, poly):
    cfg = configuration(poly, mixed_stress=True)
    cfg['sim'].update(max_steps='12', derived_fields='[]')
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    # The elements present are all pore-free and impermeable. An unused fourth
    # material can open and selects vented transport in the second run.
    cfg['ic']['porosity_by_mattype'] = '[0]'
    cfg['mat'].update(num_materials='4', hydraulic_perm='[0,0,0,1e-9]', biot_coeff='[1]',
                      failure_pressure_coeff='[1]', permeability_evolution_option='0',
                      permeability_reference_porosity='[.2]')
    cfg['control']['porosity_evolution_option'] = '0'
    ordinary = run_model(exe, out, cfg, 'dry_mixed_ordinary')
    cfg['control']['porosity_evolution_option'] = '2'
    cfg['mat']['permeability_evolution_option'] = '1'
    impermeable = copy.deepcopy(cfg)
    impermeable['mat']['hydraulic_perm'] = '[0]'
    impermeable['control']['gravity'] = '10'
    model = run_model(exe, out, impermeable, 'impermeable_without_vented_transport')
    np.testing.assert_array_equal(model.read_field(model.frames[-1], 'permeability'), 0.)
    vented = run_model(exe, out, cfg, 'dry_mixed_vented')
    for f in ordinary.frames:
        np.testing.assert_array_equal(vented.read_field(f, 'fluid mass'), 0.)
        for field in ('stress', 'strain', 'plastic strain', 'velocity'):
            np.testing.assert_array_equal(vented.read_field(f, field), ordinary.read_field(f, field),
                                          err_msg=f'{field}, frame {f}')


def check_inputs(exe, out, poly):
    cfg = configuration(poly)
    cfg['sim'].update(max_steps='8', derived_fields='[]')
    cfg['control'].pop('porosity_evolution_option')
    cfg['mat'].pop('permeability_evolution_option')
    cfg['mat'].pop('hydraulic_perm')
    cfg['mat'].pop('permeability_reference_porosity')
    omitted = run_model(exe, out, cfg, 'omitted')
    cfg['mat'].update(hydraulic_perm='[1e-14]', permeability_evolution_option='0')
    explicit = run_model(exe, out, cfg, 'explicit_default')
    for frame in omitted.frames:
        for name in ('stress', 'pore pressure', 'porosity'):
            np.testing.assert_array_equal(omitted.read_field(frame, name), explicit.read_field(frame, name))

    restart = copy.deepcopy(cfg)
    restart['sim'].update(is_restarting='true', restarting_from_modelname=omitted.modelname,
                          restarting_from_frame='4', derived_fields='[plastic-dilation]')
    diagnosed = run_model(exe, out, restart, 'diagnosed')
    assert 'The plastic-dilation diagnostic will accumulate from the restart' in (out/'diagnosed.log').read_text()
    for frame in diagnosed.frames:
        np.testing.assert_array_equal(diagnosed.read_field(frame, 'pore pressure'),
                                      omitted.read_field(frame, 'pore pressure'))

    cfg['mat']['hydraulic_perm'] = '[0,-1,0]'
    expect_exit(exe, out, 'negative_opening', cfg, 11, timeout=10,
                message='nonnegative finite shear_modulus and hydraulic_perm')
    cfg['mat'].update(hydraulic_perm='[1e-12,0,0]', permeability_evolution_option='1')
    expect_exit(exe, out, 'fixed_porosity_opening', cfg, 11, timeout=10,
                message='Evolving permeability requires evolving porosity')
    cfg['mat']['hydraulic_perm'] = '[0,1e-9,0]'
    cfg['control']['porosity_evolution_option'] = '2'
    expect_exit(exe, out, 'missing_reference', cfg, 11, timeout=10,
                message='mat.permeability_reference_porosity must be between zero and one')
    cfg['mat']['permeability_reference_porosity'] = '[.2]'
    cfg['control']['gravity'] = '10'
    expect_exit(exe, out, 'unsupported_gravity', cfg, 11, timeout=10,
                message='Vented wetting of initially pore-free or underfilled material')


def check_closure(exe, out, poly, source, finite_density, dry):
    out = out/('dry_closure' if dry else 'wet_closure')
    out.mkdir()
    cfg = configuration(poly, seal=dry, finite_density=finite_density)
    start = source.frames[80] if dry else source.frames[-1]
    steps, psi = (50, -20) if dry else (19, -5)
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=source.modelname,
                      restarting_from_frame=str(start), max_steps=str(start+steps))
    cfg['mat']['dilation_angle0'] = cfg['mat']['dilation_angle1'] = repr([10, psi, psi])
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    k_ref = json.loads(cfg['mat']['hydraulic_perm'])[2]
    phi_ref = json.loads(cfg['mat']['permeability_reference_porosity'])[2]
    name = 'compacting'
    model = run_model(exe, out, cfg, name)
    x, conn = (model.read_field(start, key) for key in ('coordinate', 'connectivity'))
    fault = x[conn, 0].mean(axis=1) > .5
    interior = x[:, 0] > .5
    initial = model.read_field(start, 'pore dilation')[fault]
    initial_mass = model.read_field(start, 'fluid mass')
    initial_permeability = model.read_field(start, 'permeability')[fault]
    assert initial.max() > 0
    previous = initial
    max_error, pressure = 0., 0.
    for frame in model.frames[1:]:
        opening, increment, phi, perm = (model.read_field(frame, key)[fault] for key in
            ('pore dilation', 'plastic volume increment', 'porosity', 'permeability'))
        np.testing.assert_allclose(opening, np.maximum(0., previous+increment), rtol=1e-13, atol=1e-15)
        expected_phi = -np.expm1(-opening)
        np.testing.assert_allclose(phi, expected_phi, rtol=1e-13, atol=1e-15)
        np.testing.assert_allclose(perm, k_ref*permeability_ratio(expected_phi, phi_ref), rtol=1e-13)
        mass = model.read_field(frame, 'fluid mass')
        assert np.all(mass >= 0)
        max_error = max(max_error, abs(fsum(mass)-fsum(initial_mass)))
        pressure = max(pressure, model.read_field(frame, 'pore pressure')[interior].max())
        previous = opening
    assert max_error < 1e-10, max_error
    assert opening.mean() < initial.mean() and perm.mean() < initial_permeability.mean()
    closed = np.count_nonzero((initial > 0) & (opening == 0))
    if dry:
        assert closed > 0 and pressure == 0
        np.testing.assert_array_equal(mass[interior], 0.)
    else:
        initial_pressure = model.read_field(start, 'pore pressure')[interior].max()
        assert initial_mass[interior].sum() > 0 and pressure > initial_pressure
        frame = model.frames[len(model.frames)//2]
        cfg['sim'].update(restarting_from_modelname=model.modelname, restarting_from_frame=str(frame))
        resumed = run_model(exe, out, cfg, 'resumed')
        assert compare_continuation(out, name, resumed) > 0
        if not finite_density:
            cfg['sim'].update(restarting_from_modelname=source.modelname,
                              restarting_from_frame=str(start), max_steps=str(start+95))
            cfg['mat']['dilation_angle0'] = cfg['mat']['dilation_angle1'] = '[10,-25,-25]'
            expect_exit(exe, out, 'trapped_water', cfg, 50,
                        message='Fault wetting has water remaining after complete pore closure.')
    return dict(initial_opening=float(initial.mean()), final_opening=float(opening.mean()),
                closed_elements=int(closed), peak_pressure_Pa=float(pressure),
                mass_error_kg_per_m=float(max_error))


def check_total_strain(exe, out, poly):
    out = out/'total_strain'
    out.mkdir()
    cfg = configuration(poly, seal=True)
    seconds_per_year = 365.2422*86400
    cfg['sim']['max_steps'] = '140'
    cfg['bc'].update(hbc_x0='0', vbc_val_z1='0', vbc_val_x1='.03',
                     num_vbc_period_x1='4', vbc_period_x1_ratio='[-1,1,1,-1]',
                     vbc_period_x1_time_in_yr=repr([t/seconds_per_year for t in (.2, .2, .65, .65)]))
    cfg['mat'].update(cohesion0='[1e8]', cohesion1='[1e8]')
    plastic = run_model(exe, out, cfg, 'plastic')
    cfg['control']['porosity_evolution_option'] = '1'
    total = run_model(exe, out, cfg, 'total')
    x, conn = (total.read_field(0, key) for key in ('coordinate', 'connectivity'))
    fault = x[conn, 0].mean(axis=1) > .5
    interior = x[:, 0] > .5
    peak, final, min_strain = 0., 0., 0.
    k_ref = json.loads(cfg['mat']['hydraulic_perm'])[2]
    phi_ref = json.loads(cfg['mat']['permeability_reference_porosity'])[2]
    for frame in total.frames:
        strain = total.read_field(frame, 'strain')[fault, :total.ndims].sum(axis=1)
        phi = total.read_field(frame, 'porosity')[fault]
        expected = -np.expm1(-np.maximum(strain, 0.))
        np.testing.assert_allclose(phi, expected, rtol=1e-13, atol=0)
        np.testing.assert_allclose(total.read_field(frame, 'permeability')[fault],
                                   k_ref*permeability_ratio(expected, phi_ref), rtol=1e-13)
        np.testing.assert_array_equal(plastic.read_field(frame, 'porosity')[fault], 0.)
        np.testing.assert_array_equal(total.read_field(frame, 'plastic volume increment'), 0.)
        np.testing.assert_array_equal(total.read_field(frame, 'fluid mass')[interior], 0.)
        peak = max(peak, phi.max())
        final = phi.max()
        min_strain = min(min_strain, strain.min())
    assert min_strain < -1e-3 and peak > 1e-3 and final == 0., (min_strain, peak, final)

    cfg['sim'].update(is_restarting='true', restarting_from_modelname=total.modelname,
                      restarting_from_frame=str(total.frames[len(total.frames)//2]))
    resumed = run_model(exe, out, cfg, 'resumed')
    assert compare_continuation(out, 'total', resumed) > 0
    cfg['control']['porosity_evolution_option'] = '2'
    expect_exit(exe, out, 'wrong_strain_option', cfg, 22,
                message='Porosity evolution option differs from the vented-flow checkpoint.')

    results = dict(peak_elastic_porosity=float(peak), final_elastic_porosity=float(final))
    # Elastic extension opens a connected path with either permeability law.
    for law, label in ((1, 'kozeny_carman'), (2, 'power_law')):
        cfg = configuration(poly, permeability_model=law)
        cfg['control']['porosity_evolution_option'] = '1'
        cfg['sim'].update(max_steps='120', derived_fields='[]')
        cfg['mat'].update(rheology_type='elastic', permeability_exponent='[2.5]',
                          permeability_reference_porosity=repr([.25,.2,.2]))
        cfg['bc'].update(vbc_val_z1='0', vbc_val_x1='.02')
        wet = run_model(exe, out, cfg, 'elastic_'+label)
        wet_x = wet.read_field(0, 'coordinate')
        wet_conn = wet.read_field(0, 'connectivity')
        dry = wet.read_field(0, 'porosity') == 0.
        np.testing.assert_array_equal(wet.read_field(0, 'permeability')[dry], 0.)
        last = wet.frames[-1]
        phi = wet.read_field(last, 'porosity')
        k = wet.read_field(last, 'permeability')
        x_center = wet_x[wet_conn, 0].mean(axis=1)
        material = np.searchsorted([.25,.5], x_center)
        k_ref = np.array(json.loads(cfg['mat']['hydraulic_perm']))[material]
        phi_ref = np.array(json.loads(cfg['mat']['permeability_reference_porosity']))[material]
        np.testing.assert_allclose(wet.read_field(0, 'permeability'),
                                   k_ref*permeability_ratio(wet.read_field(0, 'porosity'), phi_ref, law, 2.5),
                                   rtol=1e-13)
        np.testing.assert_allclose(k, k_ref*permeability_ratio(phi, phi_ref, law, 2.5), rtol=1e-13)
        water = fsum(wet.read_field(last, 'fluid mass')[wet_x[:, 0] > .5])
        assert water > 0.
        initial_mass = fsum(wet.read_field(wet.frames[0], 'fluid mass'))
        supplied = fsum(wet.read_field(frame, 'fluid mass balance')[3] for frame in wet.frames[1:])
        error = abs(fsum(wet.read_field(last, 'fluid mass'))-initial_mass-supplied)
        assert error < 1e-10, error
        results[label] = dict(fault_water_kg_per_m=water, mass_error_kg_per_m=error)
    return results


def check_porous_opening(exe, out, poly, finite_density):
    phi0, alpha, k0 = .2, .8, 1e-9
    results = {}
    for mode, name, velocity in ((2, 'porous_plastic', '-.02'),
                                 (2, 'porous_plastic_distinct_coefficients', '-.02'),
                                 (1, 'porous_total', '.01'),
                                 (1, 'porous_total_compression', '-.01')):
        cfg = configuration(poly, finite_density=finite_density)
        cfg['control']['porosity_evolution_option'] = str(mode)
        cfg['sim']['max_steps'] = '40'
        # An unused pore-free material selects the vented solver for this
        # saturated specimen without altering its mesh or boundary conditions.
        cfg['ic'].update(porosity_by_mattype=repr([phi0,phi0,phi0,0.]),
                         pore_pressure_option='2', pore_pressure_value='8e4')
        cfg['bc'].update(hbc_x0='0', hbc_val_x0='0', vbc_val_z1=velocity)
        failure = 1. if name == 'porous_plastic_distinct_coefficients' else alpha
        cfg['mat'].update(num_materials='4', biot_coeff=repr([alpha]), failure_pressure_coeff=repr([failure]),
                          hydraulic_perm=repr([k0]), permeability_reference_porosity=repr([phi0]))
        if mode == 1:
            cfg['mat'].update(cohesion0='[1e8]', cohesion1='[1e8]')
        model = run_model(exe, out, cfg, name)
        x, conn = (model.read_field(0, key) for key in ('coordinate', 'connectivity'))
        volume = simplex_volumes(x, conn)
        weights = RHO_WATER*lumped_volumes(x, conn, volume)
        np.testing.assert_allclose(model.read_field(0, 'porosity'), phi0, rtol=1e-14)
        np.testing.assert_allclose(model.read_field(0, 'permeability'), k0, rtol=1e-14)
        initial_mass = fsum(model.read_field(0, 'fluid mass'))
        drained_bulk = json.loads(cfg['mat']['bulk_modulus'])[0]
        grain_storage = (alpha-phi0)*(1-alpha)/drained_bulk
        peak_phi, peak_k, min_phi, min_k, max_error = phi0, k0, phi0, k0, 0.
        for frame in model.frames[1:]:
            strain = model.read_field(frame, 'strain')[:, :model.ndims].sum(axis=1)
            plastic = model.read_field(frame, 'pore dilation')
            if mode == 1:
                np.testing.assert_array_equal(plastic, 0.)
            selected = plastic if mode == 2 else strain
            plastic_content = (model.read_field(frame, 'plastic pore content')
                               if failure != alpha else np.zeros_like(selected))
            phi = phi0-(alpha-phi0)*np.expm1(-selected)+plastic_content
            perm = k0*permeability_ratio(phi,phi0)
            np.testing.assert_allclose(model.read_field(frame, 'porosity'), phi, rtol=1e-13)
            np.testing.assert_allclose(model.read_field(frame, 'permeability'), perm, rtol=1e-13)
            peak_phi, peak_k = max(peak_phi, phi.max()), max(peak_k, perm.max())
            min_phi, min_k = min(min_phi, phi.min()), min(min_k, perm.min())

            # The existing pores already gain capacity from Biot strain.
            # The geometric opening used for permeability adds no second source.
            pressure = model.read_field(frame, 'pore pressure')
            mass = model.read_field(frame, 'fluid mass')
            capacity = RHO_WATER*lumped_volumes(x, conn, volume*(phi0+alpha*strain+plastic_content))
            assert pressure.min() > 0.
            if finite_density:
                expected = (capacity + weights*grain_storage*pressure)*np.exp(pressure/FLUID_BULK)
            else:
                expected = capacity + weights*(phi0/FLUID_BULK + grain_storage)*pressure
            np.testing.assert_allclose(mass, expected, rtol=1e-13, atol=1e-12)
            max_error = max(max_error, abs(fsum(mass)-initial_mass))
        assert max_error < 1e-10
        if failure != alpha:
            assert np.max(np.abs(plastic_content)) > 1e-5
        if name == 'porous_total_compression':
            assert min_phi < phi0 and min_k < k0
        else:
            assert peak_phi > phi0 and peak_k > k0
        results[name] = dict(peak_porosity=float(peak_phi), peak_permeability_m2=float(peak_k),
                             min_porosity=float(min_phi), min_permeability_m2=float(min_k),
                             mass_error_kg_per_m=max_error)
    return results


def check_mixed_plastic_content(exe, out, poly):
    phi0, alpha, failure = .2, .6, 1.
    cfg = configuration(poly)
    cfg['sim'].update(max_steps='60', output_step_interval='60')
    # The material interface cuts across the triangles, giving mixed cells.
    cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0,1]',
                     mattype_layer_depths='[.4]', porosity_by_mattype=repr([phi0,0.,0.]))
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    cfg['mat'].update(hydraulic_perm='[1e-9]', permeability_reference_porosity=repr([phi0]),
                      biot_coeff=repr([alpha]), failure_pressure_coeff=repr([failure]))
    model = run_model(exe, out, cfg, 'mixed_plastic_content')
    last = model.frames[-1]
    fraction = model.read_field(0, 'porosity')/phi0
    opening = model.read_field(last, 'pore dilation')
    mixed = (fraction > 0.) & (fraction < 1.) & (opening > 0.)
    assert mixed.any(), 'the fixture must dilate a mixed cell'
    fraction, opening = fraction[mixed], opening[mixed]
    factor = -np.expm1(-opening)
    extra = (failure-alpha)*opening
    phi = (fraction*(phi0+(alpha-phi0)*factor+extra) +
           (1-fraction)*(alpha*factor+extra))
    np.testing.assert_allclose(model.read_field(last, 'plastic pore content')[mixed],
                               fraction*extra, rtol=1e-13, atol=0)
    actual = model.read_field(last, 'porosity')[mixed]
    np.testing.assert_allclose(actual, phi, rtol=1e-13, atol=0)
    np.testing.assert_allclose(fsum(model.read_field(last, 'fluid mass')),
                               fsum(model.read_field(0, 'fluid mass')), rtol=0, atol=1e-10)
    return float((actual-phi0*fraction).max())


def check_biot_plastic_porosity(exe, out, poly, finite_density):
    out = out/'biot_plastic'
    out.mkdir()
    cfg = configuration(poly, finite_density=finite_density)
    cfg['sim']['max_steps'] = '30'
    cfg['ic']['porosity_by_mattype'] = '[.2]'
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    cfg['mat'].update(hydraulic_perm='[1e-9]', permeability_evolution_option='1')
    cfg['mat'].pop('permeability_reference_porosity')
    phi0 = .2
    for name in ('elastic', 'yielding'):
        model_cfg = copy.deepcopy(cfg)
        if name == 'elastic':
            model_cfg['mat'].update(rheology_type='elastic')
            model_cfg['mat']['permeability_reference_porosity'] = '[.25]'
            model_cfg['sim']['derived_fields'] = '[]'
        model = run_model(exe, out, model_cfg, name)
        if name == 'elastic':
            last = model.frames[-1]
            assert model.read_field(last, 'strain')[:, :model.ndims].sum(axis=1).min() < -1e-3
            np.testing.assert_allclose(model.read_field(last, 'porosity'), phi0, rtol=0, atol=1e-14)
            np.testing.assert_allclose(model.read_field(last, 'permeability'),
                                       1e-9*permeability_ratio(phi0,.25), rtol=1e-13)
            continue
        opening = np.zeros_like(model.read_field(model.frames[0], 'porosity'))
        for frame in model.frames[1:]:
            opening += model.read_field(frame, 'plastic volume increment')
            expected = phi0-(1-phi0)*np.expm1(-opening)
            np.testing.assert_allclose(model.read_field(frame, 'porosity'), expected, rtol=1e-13)
        assert np.abs(opening).max() > 1e-5
        model_cfg['mat']['permeability_reference_porosity'] = '[]'
        model_cfg['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                                restarting_from_frame=str(model.frames[len(model.frames)//2]))
        resumed = run_model(exe, out, model_cfg, 'resumed')
        assert compare_continuation(out, name, resumed) > 0


def check_elastic_biot_pressure(exe, out, poly):
    phi0 = .2
    results = {}
    for alpha in (1., .6):
        pressures = {}
        for mode in (1, 2):
            cfg = configuration(poly, finite_density=True)
            cfg['sim'].update(max_steps='60', output_step_interval='30', derived_fields='[]')
            cfg['control']['porosity_evolution_option'] = str(mode)
            cfg['ic']['porosity_by_mattype'] = repr([phi0])
            cfg['bc'].update(hbc_x0='0', hbc_val_x0='0', vbc_val_z1='-.01')
            cfg['mat'].update(rheology_type='elastic', biot_coeff=repr([alpha]), hydraulic_perm='[0]')
            model = run_model(exe, out, cfg, f'elastic_mass_{alpha}_{mode}')
            last = model.frames[-1]
            p = model.read_field(last, 'pore pressure')
            x, conn = (model.read_field(last, field) for field in ('coordinate', 'connectivity'))
            volume = simplex_volumes(x, conn)
            strain = model.read_field(last, 'strain')[:, :model.ndims].sum(axis=1)
            mean_strain = np.average(strain, weights=volume)
            np.testing.assert_allclose(mean_strain, -.006, atol=1e-5, rtol=0)
            bulk = json.loads(cfg['mat']['bulk_modulus'])[0]
            # Linearized sealed reference. The finite-density constitutive
            # response differs at order strain squared.
            storage = phi0/FLUID_BULK + (alpha-phi0)*(1-alpha)/bulk
            mean_pressure = np.average(p[conn].mean(axis=1), weights=volume)
            np.testing.assert_allclose(mean_pressure, -alpha*mean_strain/storage, rtol=.03)
            pressures[mode] = p
            if mode == 2:
                geometry, storage_phi = (model.read_field(last, field)
                                         for field in ('porosity', 'storage porosity'))
                assert np.max(np.abs(geometry-storage_phi)) > .001
        np.testing.assert_array_equal(pressures[1], pressures[2])
        results[str(alpha)] = float(mean_pressure)
    return results


def check_zero_porosity_limit(exe, out, poly):
    alpha = .6
    change = {}
    for phi0 in (0., 1e-6):
        cfg = configuration(poly)
        cfg['sim'].update(max_steps='100', output_step_interval='50', derived_fields='[]')
        cfg['control']['porosity_evolution_option'] = '1'
        cfg['ic'].update(porosity_by_mattype=repr([phi0]), water_saturation_by_mattype='[0]')
        cfg['bc'].update(hbc_x0='0', hbc_val_x0='0', vbc_val_z1='0', vbc_val_x1='.02')
        cfg['mat'].update(rheology_type='elastic', biot_coeff=repr([alpha]), hydraulic_perm='[1e-9]')
        model = run_model(exe, out, cfg, f'porosity_limit_{phi0}')
        last = model.frames[-1]
        strain = model.read_field(last, 'strain')[:, :model.ndims].sum(axis=1)
        phi = model.read_field(last, 'porosity')
        np.testing.assert_allclose(phi, phi0-(alpha-phi0)*np.expm1(-strain), rtol=1e-13)
        change[phi0] = np.mean(phi-phi0)
    assert change[0.] > .01
    np.testing.assert_allclose(change[0.], change[1e-6], rtol=2e-6)
    return dict(zero=float(change[0.]), near_zero=float(change[1e-6]))


def check_moving_wetting_remap(exe, out, poly):
    folder = out/'moving_remap'
    folder.mkdir()
    cfg = configuration(poly, finite_density=True)
    cfg['control']['has_moving_mesh'] = 'true'
    cfg['mat']['fluid_bulk_modulus'] = '[2.2e9]'
    cfg['sim'].update(max_steps='320', output_step_interval='20', has_output_during_remeshing='true')
    cfg['mesh'].update(quality_check_step_interval='20', min_quality='.001',
                       max_boundary_distortion='1', smallest_size='.01', largest_size='1')
    wet = run_model(exe, folder, cfg, 'before_remap')
    last = wet.frames[-1]

    def inventory(model, frame):
        x, conn = (model.read_field(frame, name) for name in ('coordinate', 'connectivity'))
        volume = simplex_volumes(x, conn)
        mass = model.read_field(frame, 'fluid mass')
        phi = model.read_field(frame, 'porosity')
        checkpoint = f'{model.modelname}.save.{frame:06d}'
        host = checkpoint_arrays(checkpoint, ('vented host pore volume',))['vented host pore volume']
        return fsum(mass), fsum(volume*phi), fsum(host), fsum(mass[x[:, 0] > .5])

    old = inventory(wet, last)
    assert old[-1] > .1, 'the moving fault must contain water before remeshing'
    cfg['sim'].update(is_restarting='true', restarting_from_modelname=wet.modelname,
                      restarting_from_frame=str(last), max_steps='322', output_step_interval='1')
    cfg['bc'].update(hbc_x0='0', hbc_val_x0='0')
    cfg['mesh'].update(quality_check_step_interval='1', min_quality='.95')
    mapped = run_model(exe, folder, cfg, 'remapped')
    rows = list(scan_frames(mapped.modelname))
    same_step = [row['frame'] for row in rows if row['steps'] == 320]
    assert len(same_step) >= 2
    new = inventory(mapped, same_step[-1])
    assert new[-1] > .1
    assert any(not np.array_equal(wet.read_field(last, name), mapped.read_field(same_step[-1], name))
               for name in ('coordinate', 'connectivity'))
    np.testing.assert_allclose(new[:3], old[:3], rtol=1e-12, atol=0)
    final = inventory(mapped, mapped.frames[-1])
    np.testing.assert_allclose(final[0], old[0], rtol=1e-12)
    cfg['sim'].update(restarting_from_modelname=mapped.modelname,
                      restarting_from_frame=str(same_step[-1]))
    resumed = run_model(exe, folder, cfg, 'resumed')
    assert compare_continuation(folder, 'remapped', resumed) > 0
    return dict(water_kg_per_m=old[0], final_mass_error_kg_per_m=abs(final[0]-old[0]))


def check_output_selection(exe, out, cfg, model):
    restart = copy.deepcopy(cfg)
    frame = model.frames[len(model.frames)//2]
    restart['sim'].update(is_restarting='true', restarting_from_modelname=model.modelname,
                          restarting_from_frame=str(frame), max_steps=str(frame+1), derived_fields='[]')
    hidden = run_model(exe, out, restart, 'hidden')
    with h5py.File(hidden.get_fn(frame+1), 'r') as handle:
        for field in ('pore dilation', 'plastic volume increment'):
            assert f'Checkpoint/{field}' in handle and f'VTKHDF/grid/CellData/{field}' not in handle
    restart['sim'].update(restarting_from_modelname=hidden.modelname, restarting_from_frame=str(frame+1),
                          max_steps=str(frame+2), derived_fields='[plastic-dilation]')
    visible = run_model(exe, out, restart, 'visible')
    diff = physical_differences(fields(out/f'connected.save.{frame+2:06d}'),
                                fields(out/f'{Path(visible.modelname).name}.save.{frame+2:06d}'))
    assert not diff, diff


def verify(exe, out, cfg, models, finite_density, mixed_stress):
    content, opening = 'hydraulic content model', 'fault opening history version'
    fields = checkpoint_arrays(models[0].modelname+'.save.000000', (content, opening))
    assert fields[content].item() == int(finite_density) and fields[opening].item() == 7
    (wet, wet_error), (sealed, sealed_error), (reduced_inlet, reduced_inlet_error) = (
        analyze(model, finite_density) for model in models)
    assert wet[0, 1:].tolist() == [0., 0., 0.]
    np.testing.assert_array_equal(sealed[:, 1:3], 0.)
    assert np.any((wet[:, 3] > 0) & (wet[:, 1] == 0)), 'dry opening must precede wetting'
    assert wet[-1, 1] > 0 and wet[:, 2].max() > 1, 'the wetting front must carry pressure into the fault'
    if mixed_stress:
        assert wet[-1, 1] > 1., ('the mixed-stress connection must sustain downstream flow', wet[-1, 1])
    assert reduced_inlet[-1, 1] > 0, 'the lower inlet pressure must still drive flow'
    # The pressure difference changes the accepted dilation.
    np.testing.assert_array_equal(wet[0, 3], reduced_inlet[0, 3])
    opening_difference = np.max(np.abs(wet[:, 3]-reduced_inlet[:, 3]))
    assert opening_difference > 1e-7, opening_difference
    for model, history in zip(models, (wet, sealed, reduced_inlet)):
        np.savetxt(f'{model.modelname}.csv', history, delimiter=',',
                   header='time_s,fault_water_kg_per_m,max_pressure_at_initially_dry_nodes_Pa,mean_plastic_opening')

    cfg['sim'].update(is_restarting='true', restarting_from_modelname=models[0].modelname,
                      restarting_from_frame=str(models[0].frames[len(wet)//2]))
    resumed = run_model(exe, out, cfg, 'resumed')
    payloads = compare_continuation(out, 'connected', resumed)
    assert payloads > 0
    check_output_selection(exe, out, cfg, models[0])
    result = dict(fault_water_kg_per_m=wet[-1, 1],
               peak_fault_pressure_Pa=wet[:, 2].max(), max_mean_opening_difference=opening_difference,
               max_water_budget_error_kg_per_m=max(wet_error, sealed_error, reduced_inlet_error),
               matching_restart_payloads=payloads)
    if not mixed_stress:
        # The independent host fixture checks storage and sealing once per fluid law.
        result['host_water_kg_per_m'] = check_host(exe, out, finite_density)
        poly = out/'aquifer.poly'
        result['wet_closure'] = check_closure(exe, out, poly, models[0], finite_density, dry=False)
        if not finite_density:
            result['dry_closure'] = check_closure(exe, out, poly, models[1], False, dry=True)
    write_json(out/'summary.json', result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--mixed-stress', action='store_true')
    parser.add_argument('--finite-density', action='store_true')
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir()
    poly = out/'aquifer.poly'
    setup(poly)
    cfg = configuration(poly, mixed_stress=args.mixed_stress, finite_density=args.finite_density)
    models = [run_model(args.executable, out, configuration(poly, mixed_stress=args.mixed_stress,
                        finite_density=args.finite_density, **opts), name)
              for name, opts in (('connected', {}), ('sealed', {'seal': True}),
                                 ('reduced_inlet', {'inlet_pressure': 4000}))]
    verify(args.executable, out, cfg, models, args.finite_density, args.mixed_stress)
    if not args.mixed_stress:
        pressure = check_undrained(args.executable, out, poly, args.finite_density)
        summary = out/'summary.json'
        result = json.loads(summary.read_text())
        result['undrained_aquifer_mean_pressure_Pa'] = pressure
        result['porous_opening'] = check_porous_opening(args.executable, out, poly, args.finite_density)
        check_biot_plastic_porosity(args.executable, out, poly, args.finite_density)
        write_json(summary, result)
        print(f'PASS: undrained aquifer mean pressure {pressure:.8g} Pa')
        print('PASS: initially porous material opens with plastic or total strain')
    if not (args.finite_density or args.mixed_stress):
        check_inputs(args.executable, out, poly)
        print('PASS: opening defaults, unsupported inputs and diagnostic restart')
        summary = out/'summary.json'
        result = json.loads(summary.read_text())
        result['drained_compression'] = check_drained_compression(args.executable, out, poly)
        result['total_strain'] = check_total_strain(args.executable, out, poly)
        result['elastic_biot_pressure_Pa'] = check_elastic_biot_pressure(args.executable, out, poly)
        result['zero_porosity_limit'] = check_zero_porosity_limit(args.executable, out, poly)
        result['mixed_plastic_porosity_gain'] = check_mixed_plastic_content(args.executable, out, poly)
        result['moving_wetting_remap'] = check_moving_wetting_remap(args.executable, out, poly)
        write_json(summary, result)
        print('PASS: drained compression with both water bulk moduli')
        print('PASS: total-strain opening, reversible elastic closure and restart')
    if args.mixed_stress:
        check_dry_mixed_stress(args.executable, out, poly)
        print('PASS: dry mixed stress matches ordinary mechanics')


if __name__ == '__main__':
    main()
