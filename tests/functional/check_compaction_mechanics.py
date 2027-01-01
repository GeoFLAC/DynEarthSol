#!/usr/bin/env python3
"""Check how the solid of compaction flow compacts and feels the fluid (control.porosity_evolution_option = 3).

All cases but one have an exact solution. The solid grains are incompressible.

1. A box on a foundation, at rest and under a load.
2. A sealed box squeezed by a wall: the fluid and the mixture share the load (Skempton's coefficient).
3. An elastic column under a sudden load, drained at the top (Terzaghi): fluid pressure, settlement and the fluid that
   has left, on refined meshes.
4. An elastic strip between two rigid plates that carry a constant force, drained at its top face (Mandel): the
   pressure far from that face first rises. The plates move as in the exact solution, and must then feel the force.
   Checked like the column. 2D only.
5. A creeping rock with pores on one with few or none: the pressure of rock and fluid must stay smooth across the
   contact. Three threads must give the same bytes as one.
6. A creeping box on a closed base, whose fluid leaves through the open top: the solid must sink evenly.
7. A solitary wave of porosity in a viscous column, with a compaction viscosity that falls with the porosity. It must
   keep its shape and speed, in 2D on refined meshes, and through remeshes. With too large a scaled mass the run must
   warn.
8. examples/compaction-flow-2d.cfg, for a sixth of its time: the blob must rise. 2D only.

The papers: 2. Skempton (1954), doi:10.1680/geot.1954.4.4.143. 3. Terzaghi (1943), doi:10.1002/9780470172766, with the
storage of Biot (1941), doi:10.1063/1.1712886. 4. Cheng and Detournay (1988), doi:10.1002/nag.1610120508, in
benchmarks/poromechanics/mandel_reference.py. 7. In benchmarks/compaction_flow/compaction_reference.py.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar

from check_compaction_flow import GRAVITY, RHO_FLUID, RHO_MIXTURE, RHO_SOLID, ROOT, SIZE, with_fluid
from check_compaction_transport import DARCY_FLUX, YEAR, State, layers, liquid_error
from des_test_utils import edit_checkpoint, fields, physical_differences, read_config, run_des
sys.path[:0] = [str(ROOT), str(ROOT / 'benchmarks' / 'poromechanics'), str(ROOT / 'benchmarks' / 'compaction_flow')]
from compaction_reference import Rock, Wave
from Dynearthsol import Dynearthsol
from mandel_reference import Mandel

# The elastic cases. The bulk modulus is that of the drained frame; the shear modulus of the solid counts by its share
# of the volume.
BULK, SHEAR, POROSITY, FLUID_BULK, PERMEABILITY, VISCOSITY, LENGTH, LOAD = 1e10, 6e9, 0.1, 2e9, 1e-13, 1e-3, 10., 1e5
FRAME_SHEAR = (1 - POROSITY) * SHEAR
STORAGE = POROSITY / FLUID_BULK
LAGS = 'the solid of compaction flow lags behind the fluid'
# In compaction lengths: the height of the column of a wave, the z of its first peak and how far it rises. There is a
# frame at each length.
WAVE_HEIGHT, WAVE_START, WAVE_RISE = 40, -24, 3


def poroelastic(ndims, name, resolution, end, frames, width, changes):
    """A weightless elastic box, LENGTH high, whose elastic waves cross it 500 times until END. With fewer,
    the inertia delays the settlement."""
    cfg = with_fluid(ndims, name, [
        ('sim', 'max_steps', 10000000), ('sim', 'max_time_in_yr', end / YEAR),
        ('sim', 'output_step_interval', 10000000), ('sim', 'output_time_interval_in_yr', end / frames / YEAR),
        ('sim', 'is_outputting_averaged_fields', 'no'), *DARCY_FLUX, ('mesh', 'xlength', width),
        ('mesh', 'ylength', width), ('mesh', 'zlength', LENGTH),
        ('mesh', 'resolution', resolution), ('mesh', 'min_quality', 0.01), ('control', 'gravity', 0),
        ('control', 'inertial_scaling', 1e3), ('control', 'characteristic_speed', 0.5 * LENGTH / end),
        ('control', 'hydraulic_dt_multiplier', 50), ('mat', 'rheology_type', 'elastic'),
        ('mat', 'bulk_modulus', f'[{BULK}]'), ('mat', 'shear_modulus', f'[{SHEAR}]'), ('mat', 'min_viscosity', 1e30),
        ('mat', 'max_viscosity', 1e30), ('mat', 'fluid_bulk_modulus', FLUID_BULK), ('mat', 'fluid_visc', VISCOSITY),
        ('mat', 'hydraulic_perm', f'[{PERMEABILITY}]'), ('mat', 'permeability_reference_porosity', f'[{POROSITY}]'),
        ('mat', 'percolation_threshold', '[0]'), ('ic', 'porosity_option', 0),
        ('ic', 'porosity_by_mattype', f'[{POROSITY}]'), ('ic', 'pore_pressure_option', 0), ('bc', 'vbc_val_x1', 0),
        *changes])
    if ndims == 2:
        cfg['mat']['is_plane_strain'] = 'yes'
    return cfg


def mixture_stress(out, name, frame):
    """The normal stresses x, y and z of rock and fluid together; in 2D of a run in plane strain."""
    des = Dynearthsol(str(out / name))
    stress, porosity, pressure = (des.read_field(frame, key) for key in ('stress', 'porosity', 'fluid pressure'))
    if stress.shape[1] == 3:
        stress = np.column_stack((stress[:, 0], des.read_field(frame, 'stressyy'), stress[:, 1]))
    return (1 - porosity[:, None]) * stress[:, :3] - (porosity * pressure)[:, None]


def check_sealed_box(exe, out, ndims):
    end, width, strain = 1e6, LENGTH / 4, 1e-4
    run_des(exe, out, 'sealed', poroelastic(ndims, 'sealed', LENGTH / 5, end, 1, width, [
        ('bc', 'vbc_val_x1', -strain * width / end), ('bc', 'vbc_z1', 1), ('bc', 'vbc_val_z1', 0)]))
    before, after = State(out, 'sealed', 0), State(out, 'sealed', 1)
    shortening = 1 - after.volume.sum() / before.volume.sum()
    skempton = after.pressure / -mixture_stress(out, 'sealed', 1).mean(axis=1)
    exact = 1 / (1 + BULK * STORAGE)
    print(f'sealed box: fluid over mixture pressure {skempton.min():.5f} to {skempton.max():.5f}, exact {exact:.5f}; '
          f'fluid pressure {after.pressure.mean() * STORAGE / shortening:.5f} of the exact one')
    assert np.abs(skempton / exact - 1).max() < 2e-3
    assert np.abs(after.pressure * STORAGE / shortening - 1).max() < 2e-3


def check_consolidation(exe, out, ndims):
    modulus = BULK + 4 / 3 * FRAME_SHEAR
    diffusivity = PERMEABILITY / VISCOSITY / (STORAGE + 1 / modulus)
    end, start = LENGTH**2 / diffusivity, LOAD / (1 + STORAGE * modulus)
    roots = (np.arange(400) + 0.5) * np.pi

    def exact(depth, time):
        decay = np.exp(-roots**2 * diffusivity * time / LENGTH**2)
        undrained = (2 / roots**2 * decay).sum()
        sinks = LOAD * LENGTH * ((1 - undrained) / modulus + undrained / (modulus + 1 / STORAGE))
        # The pores lose what the column sinks. Part of that the fluid makes up by its compression.
        return (start * (2 / roots * np.sin(np.outer(depth, roots) / LENGTH) * decay).sum(axis=1), sinks,
                sinks - STORAGE * start * LENGTH * undrained)

    errors = []
    for cells in ((5, 8, 16) if ndims == 2 else (5, 8)):
        name = f'consolidation{cells}'
        run_des(exe, out, name, poroelastic(ndims, name, LENGTH / cells, end, 5, LENGTH / 4, [
            ('bc', 'hbc_z1', 2), ('bc', 'stress_bc_z1', 3), ('bc', 'stress_val_z1', -LOAD)]))
        des = Dynearthsol(str(out / name))
        height = [des.read_field(frame, 'coordinate')[:, -1] for frame in range(6)]
        top = height[0] > -1e-6 * LENGTH
        pressure, settlement, discharge = [], [], []
        for frame in range(1, 6):
            state = State(out, name, frame)
            fluid, sinks, leaves = exact(state.depth, state.time)
            pressure.append(np.sqrt(np.average((state.pressure - fluid)**2, weights=state.volume)) / start)
            settlement.append(abs((height[0] - height[frame])[top].mean() / sinks - 1))
            discharge.append(abs(-state.balance[5] / (LENGTH / 4)**(ndims - 1) - leaves) / exact(state.depth, end)[2])
        errors.append((max(pressure), max(settlement), max(discharge)))
        print(f'consolidation, {len(state.volume)} elements: pressure off by {errors[-1][0]:.4f} of its start, '
              f'settlement by {errors[-1][1]:.4f}, discharge by {errors[-1][2]:.4f} of the last')
    assert all(b < 0.8 * a for coarse, fine in zip(errors, errors[1:]) for a, b in zip(coarse, fine))
    assert errors[-1][0] < (0.012 if ndims == 2 else 0.04) and max(errors[-1][1:]) < 0.015


def check_mandel(exe, out):
    # The strip of the reference lies on its side: its drained face is the top, its middle the base of the box.
    width = LENGTH / 2
    reference = Mandel(BULK, FRAME_SHEAR, 1., POROSITY, FLUID_BULK, np.inf, PERMEABILITY, VISCOSITY, LENGTH,
                       LOAD * LENGTH)
    end = 0.25 * LENGTH**2 / reference.c
    # The force rises over a short time, so the plates start at a finite speed. The solution is linear: the
    # speed is a difference and the pressure a mean of the sudden one.
    rise = 0.01 * end
    ramp = np.linspace(0, 1, 40)**2 * rise
    times = np.concatenate((ramp, rise + ramp, np.geomspace(2 * rise, 1.01 * end, 80)[1:]))
    late = np.arange(len(times)) >= len(ramp)
    closed = reference.settlement(width, times)
    closed[late] -= reference.settlement(width, np.maximum(times[late] - rise, 0))
    speed = closed / rise
    # The integral of Darcy's law at the drained face.
    r, s = reference.roots, np.sin(reference.roots)
    gradient = 2 * reference.F * reference.B * (1 + reference.nu_u) / (3 * LENGTH**2) * r * s**2 / (r - s * np.cos(r))
    rates = r**2 * reference.c / LENGTH**2

    def leaves(time):
        return PERMEABILITY / VISCOSITY * (gradient / rates * (1 - np.exp(-rates * time))).sum()

    errors, delays = [], (np.arange(8) + 0.5) / 8 * rise
    for cells in (8, 16, 32):
        name = f'mandel{cells}'
        run_des(exe, out, name, poroelastic(2, name, LENGTH / cells, end, 5, width, [
            ('bc', 'hbc_z1', 2), ('bc', 'vbc_val_x1', -speed.max()), ('bc', 'num_vbc_period_x1', len(times)),
            ('bc', 'vbc_period_x1_time_in_yr', '[' + ', '.join(f'{t / YEAR:.17g}' for t in times) + ']'),
            ('bc', 'vbc_period_x1_ratio', '[' + ', '.join(f'{v / speed.max():.17g}' for v in speed) + ']')]))
        pressure, force, discharge, middle = [], [], [], []
        for frame in range(1, 6):
            state = State(out, name, frame)
            exact = np.mean([reference.pressure(LENGTH - state.depth, np.full(len(state.depth), state.time - s))
                             for s in delays], axis=0)
            pressure.append(np.sqrt(np.average((state.pressure - exact)**2, weights=state.volume)) / reference.p0)
            force.append(abs(np.average(-mixture_stress(out, name, frame)[:, 0], weights=state.volume) / LOAD - 1))
            discharge.append(abs(-state.balance[5] / width - np.mean([leaves(state.time - s) for s in delays])) /
                             leaves(end))
            deep = state.depth > 0.9 * LENGTH
            middle.append(np.average(state.pressure[deep], weights=state.volume[deep]) / reference.p0)
        errors.append((max(pressure), max(force), max(discharge)))
        print(f'mandel, {len(state.volume)} elements: pressure off by {errors[-1][0]:.4f} of its start, force by '
              f'{errors[-1][1]:.4f}, discharge by {errors[-1][2]:.4f} of the last; middle',
              *(f'{value:.3f}' for value in middle))
    assert errors[1][0] < 0.8 * errors[0][0] and errors[2][0] < 0.8 * errors[1][0]
    assert errors[2][0] < 0.012 and max(errors[2][1:]) < 0.01
    assert max(middle) > 1.01, 'The pressure in the middle did not rise'


def column(rock, name, porosity, height, resolution, end, frames, crossings, changes):
    """The config of a column of a few elements across, whose elastic waves cross it CROSSINGS times until END."""
    width = (3 if rock.ndims == 2 else 2) * resolution
    return with_fluid(rock.ndims, name, [
        ('sim', 'max_steps', 10000000), ('sim', 'output_step_interval', 10000000),
        ('sim', 'max_time_in_yr', end / YEAR), ('sim', 'output_time_interval_in_yr', end / frames / YEAR),
        ('sim', 'is_outputting_averaged_fields', 'no'), *DARCY_FLUX, ('mesh', 'xlength', width),
        ('mesh', 'ylength', width), ('mesh', 'zlength', height), ('mesh', 'resolution', resolution),
        ('mesh', 'min_quality', 0.1), ('control', 'inertial_scaling', 1e3),
        ('control', 'characteristic_speed', 1e-3 * crossings * height / end),
        ('control', 'hydraulic_dt_multiplier', 100), ('mat', 'min_viscosity', rock.viscosity),
        ('mat', 'max_viscosity', rock.viscosity), ('mat', 'fluid_bulk_modulus', 3e8),
        ('mat', 'fluid_visc', rock.fluid_viscosity), ('mat', 'hydraulic_perm', f'[{rock.permeability}]'),
        ('mat', 'permeability_reference_porosity', f'[{rock.reference}]'), ('mat', 'percolation_threshold', '[0]'),
        ('mat', 'permeability_exponent', f'[{rock.permeability_exponent}]'),
        ('mat', 'compaction_viscosity_ratio', f'[{rock.ratio}]'),
        ('mat', 'compaction_viscosity_exponent', f'[{rock.exponent}]'), ('ic', 'porosity_option', 0),
        ('ic', 'porosity_by_mattype', f'[{porosity}]'), ('bc', 'vbc_val_x1', 0), ('bc', 'hbc_z1', 2), *changes])


def sinking_column(rock, name, porosity, lengths, rows, frames, crossings, changes=()):
    """A column on a closed base, LENGTHS compaction lengths high, each ROWS times mesh.resolution. The fluid leaves
    through the open top, and the solid sinks. It ends when the pressures have settled, before the porosity changes.
    """
    # The pores store half as much as the rock. A softer fluid settles more slowly, and in a stiffer one the column
    # rings.
    length, bulk = rock.compaction_length(porosity), 5e10
    settling = rock.resistance(porosity) * 1.5 / bulk
    return column(rock, name, porosity, lengths * length, length / rows, 20 * settling, frames, crossings, [
        ('mat', 'bulk_modulus', f'[{bulk}]'), ('mat', 'fluid_bulk_modulus', 2 * bulk * porosity), *changes])


def run_from_porosity(exe, out, name, config, porosity, timeout=120, threads=1):
    """Run config(name, changes) from the porosity POROSITY(centroids of the elements). Returns the log."""
    seed = f'{name}_seed'
    one_step = [('sim', 'max_steps', 1), ('sim', 'output_step_interval', 1)]
    run_des(exe, out, seed, config(seed, one_step), timeout, threads=threads)
    des = Dynearthsol(str(out / seed))
    centroids = des.read_field(1, 'coordinate')[des.read_field(1, 'connectivity')].mean(axis=1)
    edit_checkpoint(out / f'{seed}.save.000001', replace={'porosity': porosity(centroids)})
    return run_des(exe, out, name, config(name, [
        ('sim', 'is_restarting', 'yes'), ('sim', 'restarting_from_modelname', out / seed),
        ('sim', 'restarting_from_frame', 1)]), timeout, threads=threads).stdout


def run_wave(exe, out, name, wave, rows, changes=(), crossings=90, timeout=120, rise=WAVE_RISE):
    """Run WAVE. It starts from rest, so the first interval does not count. ROWS: compaction length / mesh.resolution.

    Returns the speed over the exact one, by how much the shape is off, over the background, the frames and the log."""
    start, end = WAVE_START * wave.length, rise * wave.length / wave.speed

    def config(name, restart):
        return column(wave, name, wave.background, WAVE_HEIGHT * wave.length, wave.length / rows, end, rise,
                      crossings, [('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -wave.flux), *changes, *restart])

    log = run_from_porosity(exe, out, name, config, lambda x: wave.porosity(x[:, -1] - start), timeout)
    states = [State(out, name, frame) for frame in range(2, 2 + rise)]
    peaks = []
    for state in states:
        misfit = lambda peak: np.average((state.porosity - wave.porosity(-state.depth - peak))**2,
                                         weights=state.volume)
        expected = start + wave.speed * state.time
        peaks.append(minimize_scalar(misfit, bounds=(expected - wave.length, expected + wave.length),
                                     method='bounded').x)
    speed = (peaks[-1] - peaks[0]) / (wave.speed * (state.time - states[0].time))
    shape = np.sqrt(misfit(peaks[-1])) / wave.background
    print(f'wave {name}, {len(state.volume)} elements: speed {speed:.4f} of the exact one, shape off by '
          f'{shape:.4f} of the background', flush=True)
    return speed, shape, states, log


def check_wave(exe, out, ndims):
    wave = Wave(ndims)

    def travel(name, rows, changes=()):
        speed, shape, states, log = run_wave(exe, out, name, wave, rows, changes)
        assert LAGS not in log
        assert abs(speed - 1) < (0.015 if ndims == 2 else 0.03) and shape < (0.01 if ndims == 2 else 0.03)
        assert abs(liquid_error(states[0], states[-1])) < 1e-8
        return shape

    shapes = [travel(f'rows{rows:g}', rows) for rows in ((2, 3, 4) if ndims == 2 else (2,))]
    assert all(b < 0.9 * a for a, b in zip(shapes, shapes[1:]))
    travel('remeshed', 3 if ndims == 2 else 1.5, [
        ('mesh', 'quality_check_step_interval', 5000), ('mesh', 'min_quality', 0.99)])
    meshes = {len(State(out, 'remeshed', frame).volume) for frame in range(1, 2 + WAVE_RISE)}
    assert len(meshes) > 1, 'The run did not remesh'

    # With slower elastic waves the mass is larger: the solid cannot follow, and the run must say so.
    assert LAGS in run_wave(exe, out, 'heavy', wave, 2, crossings=3)[-1]


def check_open_top(exe, out, ndims):
    """The solid below an open top must sink evenly also if its elastic waves are fast, so that its mass is small."""
    rock, porosity = Rock(ndims, 0.05, 5., 2., 0.), 0.05
    width, lengths = (12, 2) if ndims == 2 else (4, 1.5)        # in elements, and in compaction lengths
    run_des(exe, out, 'open_top', sinking_column(rock, 'open_top', porosity, lengths, 3, 1, 18000 / lengths, [
        ('mesh', axis, width / 3 * rock.compaction_length(porosity)) for axis in ('xlength', 'ylength')]))
    velocity = Dynearthsol(str(out / 'open_top')).read_field(1, 'velocity') / rock.free_flux(porosity)
    sideways = np.abs(velocity[:, :ndims - 1]).max()
    print(f'open top: the solid sinks at up to {-velocity[:, ndims - 1].min():.3f} of the speed far from the base, and '
          f'moves sideways at up to {sideways:.3f}')
    assert sideways < 0.2       # 0.03 if it sinks evenly, and more than 1 if not


def check_rest(exe, out, ndims):
    """A box on a foundation, with a fluid that cannot flow, at the pressure of rock and fluid: it must stay where it
    is, however few its pores. Under a load it must sink until the weight that it displaces carries the load."""
    load, loaded = 1e6, [('bc', 'stress_bc_z1', 3), ('bc', 'stress_val_z1', -1e6), ('mat', 'rheology_type', 'elastic'),
                         ('sim', 'max_steps', 30000), ('sim', 'output_step_interval', 30000)]
    for name, porosity, sinks, changes in (('rest', 0.1, 0., []), ('few_pores', 5e-4, 0., []), (
            'loaded', 0.1, load / GRAVITY / (0.9 * RHO_SOLID + 0.1 * RHO_FLUID), loaded)):
        run_des(exe, out, name, with_fluid(ndims, name, [
            ('sim', 'max_steps', 3000), ('sim', 'output_step_interval', 3000),
            ('sim', 'is_outputting_averaged_fields', 'no'), ('mesh', 'min_quality', 0.01),
            ('mat', 'min_viscosity', 1e19), ('mat', 'max_viscosity', 1e19), ('mat', 'fluid_bulk_modulus', 2e9),
            ('mat', 'compaction_viscosity_ratio', '[1]'), ('mat', 'hydraulic_perm', '[0]'),
            ('ic', 'porosity_option', 0), ('ic', 'porosity_by_mattype', f'[{porosity}]'), ('bc', 'vbc_val_x1', 0),
            ('bc', 'vbc_z0', 0), ('bc', 'has_winkler_foundation', 'yes'),
            ('control', 'characteristic_speed', 1e-9), *changes]))
        des = Dynearthsol(str(out / name))
        height = [des.read_field(frame, 'coordinate')[:, -1] for frame in (0, 1)]
        moved = (height[0] - height[1])[height[0] < -SIZE[2] + 1]
        print(f'{name}: the base sinks by {moved.min():.5g} to {moved.max():.5g} m, expected {sinks:.5g}')
        assert np.abs(moved - sinks).max() < (0.005 * sinks if sinks else 0.01)


def check_contact(exe, out, ndims):
    # A stiff fluid in few pores makes the mixture stiff, so the scaled mass must follow, or the run ends at once.
    for name, porosity, fluid_bulk, end in (('contact', 0., 2e9, 8e3), ('few_pores_below', 0.002, 2e10, 2e3)):
        cfg = with_fluid(ndims, name, [
            ('sim', 'max_steps', 10000000), ('sim', 'max_time_in_yr', end), ('sim', 'output_step_interval', 10000000),
            ('sim', 'output_time_interval_in_yr', end), ('sim', 'is_outputting_averaged_fields', 'no'), *DARCY_FLUX,
            *layers([0.1, porosity]), ('mesh', 'resolution', 500 if ndims == 2 else 1000), ('mesh', 'ylength', 2e3),
            ('mesh', 'min_quality', 0.01), ('control', 'characteristic_speed', 1e-8),
            ('control', 'hydraulic_dt_multiplier', 1000), ('mat', 'min_viscosity', 1e19),
            ('mat', 'max_viscosity', 1e19), ('mat', 'fluid_bulk_modulus', fluid_bulk),
            ('mat', 'hydraulic_perm', '[1e-12]'),
            ('mat', 'permeability_reference_porosity', '[0.1]'), ('mat', 'compaction_viscosity_ratio', '[100]'),
            ('ic', 'porosity_option', 0), ('ic', 'pore_pressure_option', 0), ('bc', 'vbc_val_x1', 0),
            ('mat', 'is_plane_strain', 'yes' if ndims == 2 else 'no')])
        run_des(exe, out, name, cfg)
        cfg['sim']['modelname'] = f'{name}3'
        run_des(exe, out, f'{name}3', cfg, threads=3)
        one, three = (fields(out / f'{run}.save.000001') for run in (name, f'{name}3'))
        assert not physical_differences(one, three), 'The result differs with three threads'
        before, after = State(out, name, 0), State(out, name, 1)
        conn = Dynearthsol(str(out / name)).read_field(1, 'connectivity')
        pressure = -mixture_stress(out, name, 1).mean(axis=1) - RHO_MIXTURE * GRAVITY * after.depth
        corner = np.repeat(after.volume, ndims + 1)
        nodal = (np.bincount(conn.ravel(), corner * np.repeat(pressure, ndims + 1)) /
                 np.bincount(conn.ravel(), corner))
        rough = np.abs(pressure - nodal[conn].mean(axis=1)).max()
        drift = np.abs((1 - after.porosity) * after.volume / ((1 - before.porosity) * before.volume) - 1).max()
        print(f'{name}, {len(pressure)} elements: pressure alternates by at most {rough:.3g} Pa, the solid of an '
              f'element changes its volume by {drift:.3g}; porosity {after.porosity.min():.3g} to '
              f'{after.porosity.max():.3g}')
        # The weight of the solid in excess of the fluid, which drives the compaction, reaches 24 MPa at the contact.
        assert rough < 5e6 and drift < 0.02
        assert after.porosity.min() >= 0.5 * porosity, 'The fluid in few pores did not hold them open'


def check_example(exe, out):
    cfg = read_config(ROOT / 'examples' / 'compaction-flow-2d.cfg', inline_comment_prefixes='#')
    cfg['sim'].update(modelname='example', max_time_in_yr='50e3', **{key: value for _, key, value in DARCY_FLUX})
    run_des(exe, out, 'example', cfg)
    before, after = State(out, 'example', 0), State(out, 'example', 1)
    rise = before.depth[before.porosity.argmax()] - after.depth[after.porosity.argmax()]
    print(f'example: {len(after.volume)} elements, the blob rises by {rise:.0f} m')
    assert 200 < rise < 400 and abs(liquid_error(before, after)) < 1e-9


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    parser.add_argument('--only', choices=('rest', 'box', 'consolidation', 'mandel', 'contact', 'open_top', 'wave',
                                           'example'))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    exe, out, nd = args.executable.resolve(), args.output.resolve(), args.ndims
    checks = {'rest': lambda: check_rest(exe, out, nd), 'box': lambda: check_sealed_box(exe, out, nd),
              'consolidation': lambda: check_consolidation(exe, out, nd),
              'mandel': lambda: nd == 2 and check_mandel(exe, out),
              'contact': lambda: check_contact(exe, out, nd), 'open_top': lambda: check_open_top(exe, out, nd),
              'wave': lambda: check_wave(exe, out, nd), 'example': lambda: nd == 2 and check_example(exe, out)}
    for name, check in checks.items():
        if args.only in (None, name):
            check()
    print('PASS')


if __name__ == '__main__':
    main()
