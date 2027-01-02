#!/usr/bin/env python3
"""Check how the fluid of compaction flow moves (control.porosity_evolution_option = 3).

1. Drainage of a stiff column from the lithostat, through an open top above a closed base, against the
   exact series for the fluid pressure. The error must fall with the resolution.
2. The same column, fed at its base with the flux that the lithostat drives, below loading water: a steady state on
   any mesh. Then with a flux that rises and falls in time, whose volume must enter to round-off, and with a pressure
   prescribed at the top, which must fill the column.
3. A box squeezed or stretched by 1 %: the solid keeps its volume, so the porosity follows from the box. The
   fluid leaves through the top, enters through the base, or stays and changes its pressure. It stays in a
   stretched box with an open top too, as the top gives nothing back. And the box is squeezed at a speed that jumps
   back and forth, with a step that follows the speed (control.use_global_velocity_scaling).
4. A run that does all of this at once, with a blob, a moving surface, in 2D deposits, and remeshes: its liquid
   volume must change by the sum of "liquid balance". With four threads it must give the same bytes. The same for a
   box that thins above a foundation: each remesh moves its base back down and fills the new space.
5. Two rocks of other stiffness and permeability, through remeshes: an element with both conducts as the harmonic
   mean of their laws, the balance and the solid volume of each rock must hold, and a restart must give the same bytes.
6. A box in pure shear whose base goes back to its plane in each step (mesh.is_restoring_bottom_every_step), so
   rock with its fluid enters there, or leaves. The porosity and the pressure of the fluid against that of the
   reference stay uniform, and the balance must count the liquid of this rock. Through remeshes, and with four threads.
7. Rock without pores below rock with them, squeezed: only its own bulk modulus resists, and it gets no pores.
8. A layer with pores above or below one without: where the permeability jumps, the pressure in the pores must stay
   in the range that it starts with. The other layer does not feel its own, which may leave it.
"""
import argparse
from pathlib import Path
import sys

import numpy as np

from check_compaction_flow import (GRAVITY, RHO_FLUID, RHO_SOLID, RHO_WATER, ROOT, SEA_LEVEL, SIZE,
                                   simplex_volumes, with_fluid)
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol
from des_test_utils import fields, physical_differences, run_des

YEAR = 365.2422 * 86400
POROSITY, PERMEABILITY, VISCOSITY, FLUID_BULK = 0.05, 1.25e-13, 10., 2e10
EXCESS = (1 - POROSITY) * (RHO_SOLID - RHO_FLUID) * GRAVITY     # of the lithostat above the hydrostat, Pa/m
DIFFUSIVITY = PERMEABILITY / VISCOSITY * FLUID_BULK / POROSITY
STEADY_FLUX = PERMEABILITY / VISCOSITY * EXCESS


FLUID = ('mat', 'fluid_bulk_modulus', FLUID_BULK)
DARCY_FLUX = (('sim', 'has_derived_fields', 'yes'), ('sim', 'derived_fields', '[darcy-flux]'))


def stiff_column(ndims, name, resolution, end, frames=1, changes=()):
    """An elastic box too stiff to deform, of uniform porosity, with an open top."""
    return with_fluid(ndims, name, [
        ('sim', 'max_steps', 1000000), ('sim', 'max_time_in_yr', end / YEAR),
        ('sim', 'output_step_interval', 1000000), ('sim', 'output_time_interval_in_yr', end / frames / YEAR),
        ('sim', 'is_outputting_averaged_fields', 'no'), *DARCY_FLUX, FLUID,
        ('mesh', 'xlength', 3e3), ('mesh', 'ylength', 3e3), ('mesh', 'resolution', resolution),
        ('mesh', 'min_quality', 0.01), ('bc', 'vbc_val_x1', 0),
        ('mat', 'rheology_type', 'elastic'), ('mat', 'bulk_modulus', '[1e16]'),
        ('mat', 'shear_modulus', '[1e16]'), ('control', 'characteristic_speed', 1e-12),
        ('mat', 'min_viscosity', 1e30), ('mat', 'max_viscosity', 1e30),
        ('ic', 'porosity_option', 0), ('ic', 'porosity_by_mattype', f'[{POROSITY}]'),
        ('control', 'hydraulic_dt_multiplier', 20), ('bc', 'hbc_z1', 2), *changes])


class State:
    def __init__(self, out, name, frame):
        des = Dynearthsol(str(out / name))
        nodes, conn = (des.read_field(frame, field) for field in ('coordinate', 'connectivity'))
        self.volume = simplex_volumes(nodes, conn)
        self.depth = -nodes[conn].mean(axis=1)[:, -1]
        self.pressure, self.porosity, self.flux = (
            des.read_field(frame, field) for field in ('fluid pressure', 'porosity', 'darcy flux'))
        self.balance = des.read_field(frame, 'liquid balance')
        self.time = des.meta(frame)['time']

    def excess(self):
        return self.pressure - RHO_FLUID * GRAVITY * self.depth


def drained(depth, time):
    """Excess pressure in a column of SIZE[2] that starts at EXCESS*depth."""
    total = np.zeros_like(depth)
    for a in (np.arange(200) + 0.5) * np.pi:
        total += 2 * np.sin(a) / a**2 * np.exp(-a**2 * DIFFUSIVITY * time / SIZE[2]**2) * np.sin(
            a * depth / SIZE[2])
    return EXCESS * SIZE[2] * total


def check_drainage(exe, out, ndims):
    end = 0.1 * SIZE[2]**2 / DIFFUSIVITY
    errors = []
    for resolution in ((900., 450., 225.) if ndims == 2 else (1200., 700., 400.)):
        name = f'drain{resolution:.0f}'
        run_des(exe, out, name, stiff_column(ndims, name, resolution, end))
        state = State(out, name, 1)
        exact = drained(state.depth, state.time)
        weight = state.volume / state.volume.sum()
        errors.append(np.sqrt((weight * (state.excess() - exact)**2).sum() / (weight * exact**2).sum()))
        print(f'drainage at {resolution:.0f} m, {len(exact)} elements: error {errors[-1]:.4f}; porosity moves by '
              f'{np.abs(state.porosity / POROSITY - 1).max():.2g}')
    assert errors[2] < (0.006 if ndims == 2 else 0.015) and errors[1] < 0.7 * errors[0] and errors[2] < 0.7 * errors[1]


def check_fed_column(exe, out, ndims):
    end, resolution = 0.1 * SIZE[2]**2 / DIFFUSIVITY, 450. if ndims == 2 else 1000.
    run_des(exe, out, 'fed', stiff_column(ndims, 'fed', resolution, end, changes=[
        ('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -STEADY_FLUX), ('bc', 'has_water_loading', 'yes')]))
    state = State(out, 'fed', 1)
    expected = np.zeros_like(state.flux)
    expected[:, ndims - 1] = STEADY_FLUX
    flux = np.abs(state.flux - expected).max() / STEADY_FLUX
    water = RHO_WATER * GRAVITY * SEA_LEVEL
    pressure = np.abs(state.excess() - water - EXCESS * state.depth).max() / (EXCESS * SIZE[2])
    print(f'fed column: flux off by {flux:.2g}, excess pressure by {pressure:.2g}, porosity by '
          f'{np.abs(state.porosity / POROSITY - 1).max():.2g}')
    assert flux < 1e-4 and pressure < 1e-4

    # The pulse ends before the run does.
    pulse = 0.8 * end
    run_des(exe, out, 'pulse', stiff_column(ndims, 'pulse', resolution, end, changes=[
        ('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -STEADY_FLUX), ('bc', 'num_hbc_period_z0', 3),
        ('bc', 'hbc_period_z0_time_in_yr', f'[0, {pulse / 2 / YEAR:.17g}, {pulse / YEAR:.17g}]'),
        ('bc', 'hbc_period_z0_ratio', '[0, 1, 0]')]))
    state = State(out, 'pulse', 1)
    base = 3e3 if ndims == 2 else 9e6
    inflow = state.balance[4] / (STEADY_FLUX * base * pulse / 2)
    print(f'pulse at the base: {inflow:.12f} of its volume enters')
    assert abs(inflow - 1) < 1e-9

    held = 1e8
    run_des(exe, out, 'held', stiff_column(ndims, 'held', resolution, 60 * end, changes=[
        ('ic', 'pore_pressure_option', 0), ('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -STEADY_FLUX),
        ('bc', 'hbc_val_z1', held)]))
    state = State(out, 'held', 1)
    pressure = np.abs(state.excess() - held - EXCESS * state.depth).max() / held
    print(f'pressure at the top: the column is off by at most {pressure:.2g} of it')
    assert pressure < 2e-3


def liquid_error(before, after):
    """What the liquid balance leaves open of the change of the liquid volume, over that volume."""
    start, end = ((state.porosity * state.volume).sum() for state in (before, after))
    return (end - start - after.balance.sum() + before.balance.sum()) / start


def surface_rounding(states):
    """By how much the remeshes changed the volume of the box, as they round its surface off."""
    return sum(abs(b.volume.sum() / a.volume.sum() - 1) for a, b in zip(states, states[1:]) if a.time == b.time)


def check_budget(exe, out, ndims):
    surface = [('control', 'surface_diffusivity', 1e-6),
               ('control', 'surface_process_option', 102 if ndims == 2 else 1),
               ('control', 'hemipelagic_sedimentation_rate', 0), ('control', 'terrig_sediment_area', 0),
               ('control', 'pelagic_sedimentation_rate', 4e-9), ('bc', 'has_water_loading', 'yes')]
    changes = [FLUID, *DARCY_FLUX, *surface, ('bc', 'hbc_z1', 2), ('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -1e-11),
               ('control', 'hydraulic_dt_multiplier', 1000)]
    for name, threads in (('all', 1), ('all4', 4)):
        run_des(exe, out, name, with_fluid(ndims, name, changes), threads=threads)
    frames = sorted(int(path.name.split('.')[2]) for path in out.glob('all.save.*.vtkhdf'))
    states = [State(out, 'all', frame) for frame in frames]
    elements = {len(state.volume) for state in states}
    assert len(elements) > 1, 'The run did not remesh'
    errors = [liquid_error(states[0], state) for state in states[1:]]
    gains = states[-1].balance / (states[0].porosity * states[0].volume).sum()
    rounding = surface_rounding(states)
    print(f'budget: {len(states)} frames, elements {min(elements)} to {max(elements)}, gains of the liquid: base '
          f'{gains[4]:.2g}, top {gains[5]:.2g}, expansion {gains[6]:.2g}, surface {gains[7]:.2g}, '
          f'remeshes {gains[8]:.2g}; open '
          f'{np.abs(errors).max():.2g}, volume of the box {rounding:.2g}')
    # A remesh rounds the surface off, which adds or removes some rock and its liquid.
    assert np.all(gains[4:9] != 0) and np.abs(errors).max() < 1e-12 and abs(gains[8]) < 3 * rounding
    for frame in frames:
        a, b = (fields(out / f'{name}.save.{frame:06d}') for name in ('all', 'all4'))
        assert not physical_differences(a, b), f'frame {frame} differs with four threads'


def check_refill(exe, out, ndims):
    run_des(exe, out, 'refill', with_fluid(ndims, 'refill', [
        FLUID, *DARCY_FLUX, ('bc', 'vbc_z0', 0), ('bc', 'has_winkler_foundation', 'yes')]))
    states = [State(out, 'refill', int(path.name.split('.')[2])) for path in sorted(out.glob('refill.save.*.vtkhdf'))]
    error = max(abs(liquid_error(states[0], state)) for state in states)
    gain = states[-1].balance[8] / (states[0].porosity * states[0].volume).sum()
    print(f'refill: remeshes add {gain:.3g} of the liquid; open {error:.2g}')
    assert gain > 5e-4 and error < 1e-12


def check_restored_bottom(exe, out, ndims):
    """A thinning or thickening box exchanges rock with the same pores through its base. Where the rock conducts, it
    takes the flux that the lithostat drives, and its fluid stays on the lithostat. In tight rock that rises with a
    soft fluid, the fluid keeps its pressure but for the share that Skempton's coefficient gives it of the fall of the
    load."""
    fed = [('bc', 'hbc_z1', 2), ('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -STEADY_FLUX)]
    cases = {'enters': (1, POROSITY, RHO_FLUID, fed), 'leaves': (-1, POROSITY, RHO_FLUID, fed),
             'tight': (1, 0.4, 100., [('mat', 'hydraulic_perm', '[0]'), ('mat', 'fluid_bulk_modulus', 2e8)])}
    skempton = 1 / (1 + 5e10 * 0.4 / 2e8)
    for name, threads in (*((name, 1) for name in cases), ('enters4', 4)):
        sign, porosity, fluid, changes = cases[name.rstrip('4')]
        run_des(exe, out, name, with_fluid(ndims, name, [
            FLUID, *DARCY_FLUX, ('sim', 'max_steps', 16000), ('sim', 'output_step_interval', 8000),
            ('sim', 'is_outputting_averaged_fields', 'no'), ('mesh', 'quality_check_step_interval', 4000),
            ('mesh', 'is_restoring_bottom_every_step', 'yes'), ('control', 'inertial_scaling', 1e4),
            ('control', 'hydraulic_dt_multiplier', 1000), ('bc', 'vbc_val_x1', sign * 1e-9), ('bc', 'vbc_z0', 0),
            ('bc', 'has_winkler_foundation', 'yes'), ('ic', 'porosity_option', 0),
            ('ic', 'porosity_by_mattype', f'[{porosity}]'), ('mat', 'fluid_rho0', fluid),
            ('mat', 'compaction_viscosity_ratio', '[1e5]'), ('mat', 'min_viscosity', 1e19),
            ('mat', 'max_viscosity', 1e19), *changes]), threads=threads)
    for name, (sign, porosity, fluid, _) in cases.items():
        frames = sorted(int(path.name.split('.')[2]) for path in out.glob(f'{name}.save.*.vtkhdf'))
        first, last = (State(out, name, frame) for frame in (frames[0], frames[-1]))
        grown = last.volume.sum() / first.volume.sum() - 1
        rock = last.balance[8] / (first.porosity * first.volume).sum()
        weight = ((1 - porosity) * RHO_SOLID + porosity * fluid) * GRAVITY
        kept = (1 - skempton) * grown * last.depth if name == 'tight' else 0.
        pressure = (last.pressure / weight - last.depth - kept) / SIZE[2]
        print(f'restored base, {name}: the box grows by {grown:.4f}, the rock at the base brings {rock:.4f} of the '
              f'liquid; porosity off by {np.abs(last.porosity / porosity - 1).max():.2g}, pressure by '
              f'{np.abs(pressure).max():.2g} of the lithostat; open {liquid_error(first, last):.2g}')
        assert len(frames) > 3, 'The run did not remesh'
        assert sign * grown > 0.05 and abs(rock / grown - 1) < 0.005 and abs(liquid_error(first, last)) < 1e-12
        # About twice what these meshes give, where the boxes still bob a little on the foundation. In tight rock a
        # tenth of what the fluid keeps: the elements at the base average it.
        assert np.abs(last.porosity / porosity - 1).max() < 0.006
        assert np.abs(pressure).max() < (0.009 if name == 'tight' else 0.003)
    for path in sorted(out.glob('enters.save.*.vtkhdf')):
        frame = path.name.split('.')[2]
        a, b = (fields(out / f'{name}.save.{frame}') for name in ('enters', 'enters4'))
        assert not physical_differences(a, b), f'frame {frame} differs with four threads'


def check_cells(exe, out, ndims):
    phi0, strain, speed = 0.1, 0.01, 1e-9
    end = strain * 4e3 / speed / YEAR
    # Five intervals. The strain is that of the last mesh move, so the speeds at the start and at the end must agree.
    jumps = {'num_vbc_period_x1': 10,
             'vbc_period_x1_time_in_yr': [(i // 2 + i % 2 * 0.99) * end / 5 for i in range(10)],
             'vbc_period_x1_ratio': [(0.25, 2.125)[i // 2 % 2] for i in range(10)]}
    for name, sign, sides in (
            ('squeezed', -1, {'hbc_z1': 2}),
            ('stretched', 1, {'hbc_z1': 2, 'hbc_z0': 3, 'hbc_val_z0': -2 * speed}),
            ('sealed', -1, {}),
            ('valve', 1, {'hbc_z1': 2}),
            ('jumps', -1, {'hbc_z1': 2, **jumps})):
        cfg = stiff_column(ndims, name, 800. if ndims == 2 else 1300., strain * 4e3 / speed, changes=[
            *(('mesh', key, '4e3') for key in ('xlength', 'ylength', 'zlength')),
            ('control', 'gravity', 0), ('control', 'inertial_scaling', 1e3), ('control', 'characteristic_speed', 0),
            ('ic', 'pore_pressure_option', 0), ('ic', 'porosity_by_mattype', f'[{phi0}]'),
            ('mat', 'bulk_modulus', '[5e10]'), ('mat', 'shear_modulus', '[3e10]'),
            ('bc', 'vbc_val_x1', sign * speed), ('bc', 'vbc_z1', 1), ('bc', 'vbc_val_z1', 0),
            ('bc', 'hbc_z1', 0), *(('bc', key, value) for key, value in sides.items())])
        if name == 'jumps':
            cfg['control']['use_global_velocity_scaling'] = 'yes'
        run_des(exe, out, name, cfg)
        before, after = State(out, name, 0), State(out, name, 1)
        growth = after.volume.sum() / before.volume.sum()
        porosity = 1 - (1 - phi0) / growth
        mean = (after.porosity * after.volume).sum() / after.volume.sum()
        print(f'{name}: volume x {growth:.6f}, porosity {mean:.6f}, expected {porosity:.6f}; elements off by '
              f'{np.abs(after.porosity / porosity - 1).max():.2g}; pressure {after.pressure.min():.4g} to '
              f'{after.pressure.max():.4g}')
        assert abs((growth - 1) / (sign * strain) - 1) < 0.03
        # Where the fluid moves, its pressure differs, and with it how much each part compacts.
        assert abs(mean / porosity - 1) < 1e-4 and np.abs(after.porosity / porosity - 1).max() < 0.02
        if name in ('sealed', 'valve'):
            pressure = -FLUID_BULK * np.log(1 + (growth - 1) / phi0)
            assert abs(np.average(after.pressure, weights=after.volume) / pressure - 1) < 1e-3
            assert np.abs(after.pressure / pressure - 1).max() < 1e-2
        assert abs(liquid_error(before, after)) < 1e-12, liquid_error(before, after)


def layers(porosity):
    """Two layers, the first material above the second."""
    return (('mat', 'num_materials', 2), ('ic', 'mattype_option', 1), ('ic', 'num_mattype_layers', 2),
            ('ic', 'layer_mattypes', '[0, 1]'), ('ic', 'mattype_layer_depths', '[0.5]'),
            ('ic', 'porosity_by_mattype', str(porosity)), ('mat', 'percolation_threshold', '[0.]'))


def check_rock_without_pores(exe, out, ndims):
    run_des(exe, out, 'floor', stiff_column(ndims, 'floor', 800. if ndims == 2 else 1300., 3e10, changes=[
        *layers([0.1, 0.]), ('control', 'gravity', 0), ('control', 'inertial_scaling', 1e3),
        ('control', 'characteristic_speed', 0), ('ic', 'pore_pressure_option', 0),
        ('mat', 'bulk_modulus', '[5e10]'), ('mat', 'shear_modulus', '[3e10]'), ('bc', 'vbc_val_x1', -1e-10)]))
    before, after = State(out, 'floor', 0), State(out, 'floor', 1)
    solid = before.porosity == 0
    shortening = 1 - after.volume[solid].sum() / before.volume[solid].sum()
    stress = Dynearthsol(str(out / 'floor')).read_field(1, 'stress')[solid, :ndims].mean(axis=1)
    bulk = -np.average(stress, weights=after.volume[solid]) / shortening
    exact = 5e10 if ndims == 3 else 5e10 + 3e10 / 3     # in 2D of the stresses in the plane
    print(f'rock without pores: loses {shortening:.3g} of its volume, with {bulk / exact:.4f} of its own bulk modulus; '
          f'liquid open {liquid_error(before, after):.2g}')
    assert np.all(after.porosity[solid] == 0) and shortening > 5e-4 and abs(bulk / exact - 1) < 0.05
    assert abs(liquid_error(before, after)) < 1e-12


def check_two_rocks(exe, out, ndims):
    perm, threshold, exponent, reference = [1.25e-13, 1e-15], [0.02, 0.], [2.5, 3.], 0.05
    changes = [FLUID, *DARCY_FLUX, *layers([0.03]), ('ic', 'mattype_layer_depths', '[0.47]'),
               ('mat', 'hydraulic_perm', perm), ('mat', 'percolation_threshold', threshold),
               ('mat', 'permeability_exponent', exponent),
               ('mat', 'permeability_reference_porosity', f'[{reference}]'), ('mat', 'rho0', f'[{RHO_SOLID}, 2900]'),
               ('mat', 'bulk_modulus', '[5e10, 2e10]'), ('mat', 'shear_modulus', '[3e10, 1e10]'), ('bc', 'hbc_z1', 2),
               ('control', 'hydraulic_dt_multiplier', 1000), ('mesh', 'conservative_material_remap', 'yes')]
    run_des(exe, out, 'rocks', with_fluid(ndims, 'rocks', changes))
    last = len(list(out.glob('rocks.save.*.vtkhdf'))) - 1
    des, fractions = Dynearthsol(str(out / 'rocks')), 'material volume fractions'
    for frame in (0, last):
        porosity, permeability = (des.read_field(frame, field) for field in ('porosity', 'permeability'))
        if frame:
            count = des.read_field(frame, fractions).reshape(-1, 2)
        else:       # the first remesh takes the fractions from the markers
            markers = des.read_markers(frame, 'markerset')
            count = np.zeros((len(porosity), 2))
            element, rock = (np.asarray(markers[f'markerset.{key}']).astype(int).ravel() for key in ('elem', 'mattype'))
            np.add.at(count, (element, rock), 1)
        law = np.array([k * (np.maximum(porosity - c, 0) / (reference - c))**n
                        for k, c, n in zip(perm, threshold, exponent)]).T
        with np.errstate(divide='ignore', invalid='ignore'):
            expected = count.sum(axis=1) / np.where(count > 0, count / law, 0).sum(axis=1)
        mixed = (count > 0).all(axis=1).sum()
        error = np.abs(permeability - expected).max() / expected.max()
        assert mixed > 0 and error < 1e-12, (frame, mixed, error)
    states = [State(out, 'rocks', frame) for frame in range(last + 1)]
    first, end, rounding = states[0], states[-1], surface_rounding(states)
    # The rock below has no share in the surface, which a remesh rounds off.
    below = [((1 - state.porosity) * state.volume) @ des.read_field(frame, fractions).reshape(-1, 2)[:, 1]
             for frame, state in ((last - 1, states[-2]), (last, end))]
    lost = below[1] / below[0] - 1
    print(f'two rocks: {len(first.volume)} to {len(end.volume)} elements, {mixed} mixed at the end, permeability '
          f'off by {error:.2g}, liquid open {liquid_error(first, end):.2g}, volume of the box {rounding:.2g}, solid of '
          f'the rock below {lost:.2g} in the last remesh')
    assert len(first.volume) != len(end.volume) and abs(liquid_error(first, end)) < 3 * rounding + 1e-12
    assert abs(lost) < 1e-12

    again = with_fluid(ndims, 'again', changes)
    again['sim'].update(is_restarting='yes', restarting_from_modelname=str(out / 'rocks'), restarting_from_frame='1')
    run_des(exe, out, 'again', again)
    for frame in range(2, last + 1):
        a, b = (fields(out / f'{name}.save.{frame:06d}') for name in ('rocks', 'again'))
        assert not physical_differences(a, b), f'frame {frame} differs after a restart from frame 1'


def check_contrast(exe, out, ndims):
    for name, porosity in (('wet_above', [0.1, 0.]), ('wet_below', [0., 0.1])):
        run_des(exe, out, name, stiff_column(ndims, name, 450. if ndims == 2 else 900., 0.02 * SIZE[2]**2 / DIFFUSIVITY,
                                             frames=4, changes=[
            *layers(porosity),
            ('mat', 'permeability_exponent', '[3]'), ('control', 'hydraulic_dt_multiplier', 50)]))
        states = [State(out, name, frame) for frame in range(5)]
        wet, dry = ([np.abs(state.excess()[pores]).max() / (EXCESS * SIZE[2]) for state in states]
                    for pores in (states[0].porosity > 0, states[0].porosity == 0))
        print(f'{name}: largest excess pressure', *(f'{value:.3g}' for value in wet), 'of the lithostat at the base; '
              'in the rock without pores', *(f'{value:.3g}' for value in dry))
        # How far the second leaves the range depends on the mesh: 0.93 to 3.3 on those of four compilers.
        assert max(wet) < 1.01 * wet[0] and max(dry) < 5
        assert max(abs(liquid_error(states[0], state)) for state in states) < 1e-12


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    exe, out = args.executable.resolve(), args.output.resolve()
    check_drainage(exe, out, args.ndims)
    check_fed_column(exe, out, args.ndims)
    check_cells(exe, out, args.ndims)
    check_budget(exe, out, args.ndims)
    check_refill(exe, out, args.ndims)
    check_restored_bottom(exe, out, args.ndims)
    check_rock_without_pores(exe, out, args.ndims)
    check_two_rocks(exe, out, args.ndims)
    check_contrast(exe, out, args.ndims)
    print('PASS')


if __name__ == '__main__':
    main()
