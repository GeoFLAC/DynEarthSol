#!/usr/bin/env python3
"""Check the state of compaction flow (control.porosity_evolution_option = 3).

The fluid is so soft that neither its flow nor the strain of the solid changes its pressure.

1. The start against its formulas, at the element centroids: a uniform porosity with a blob, the
   fluid pressure on the hydrostat, below loading water and on the lithostat, and the stress of
   rock and fluid together, which is the reference pressure.
2. The permeability at a uniform porosity below, at and above mat.percolation_threshold, at the
   reference porosity, and with no threshold, where the law is the power law.
3. A run on a moving mesh that remeshes. A remesh must keep the pore volume of the elements, and the
   fluid pressure no farther from the lithostat than before.
4. A restart with compaction flow from a frame of the run without it, which holds no fluid pressure,
   stops with exit code 22. So does a restart without compaction flow from a frame of the run with
   it, whose stress is that of the solid alone.
5. A deposit on the top elements, dry and below loading water, in 2D: the deposition has no 3D form.
   It settles at the load of the surface, so the fluid pressure is the volume average of the old one
   and that load, and the plastic strain, which the deposit does not have, gives the volume share of
   the old material.
6. The same deposit as a second rock with more pores, after remeshes: the material fractions are shares
   of the solid, so the solid of this rock must grow by what the deposit holds. 2D.

Usage: check_compaction_flow.py EXECUTABLE OUTPUT_DIRECTORY [--ndims 2|3]
"""
import argparse
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from Dynearthsol import Dynearthsol
from des_test_utils import read_config, run_des, simplex_volumes

GRAVITY, RHO_SOLID, RHO_FLUID, RHO_WATER, SEA_LEVEL = 10., 3300., 2700., 1030., 400.
SIZE = np.array([12e3, 6e3, 9e3])
BACKGROUND, AMPLITUDE, RADIUS = 0.03, 0.06, 0.2
CENTER = np.array([0.4, 0.6, 0.3])
K_REF, EXPONENT, PHI_REF, THRESHOLD = 1.25e-13, 2.5, 0.05, 0.02
ROUNDOFF = 1e-12

COMPACTION_FLOW = {
    'control': dict(porosity_evolution_option='3'),
    'ic': dict(porosity_option='1', porosity_by_mattype=f'[{BACKGROUND}]',
               porosity_blob_amplitude=str(AMPLITUDE), porosity_blob_radius=str(RADIUS),
               porosity_blob_x_center=str(CENTER[0]), porosity_blob_y_center=str(CENTER[1]),
               porosity_blob_z_center=str(CENTER[2]), pore_pressure_option='3'),
    'mat': dict(fluid_rho0=str(RHO_FLUID), fluid_visc='10', fluid_bulk_modulus='1e-12',
                permeability_evolution_option='3', hydraulic_perm=f'[{K_REF}]',
                permeability_reference_porosity=f'[{PHI_REF}]', permeability_exponent=f'[{EXPONENT}]',
                percolation_threshold=f'[{THRESHOLD}]'),
}
ELEMENT_FIELDS = ('porosity', 'fluid pressure', 'permeability')
# Of the rock and the fluid in its pores, at the porosity of the reference pressure.
RHO_MIXTURE = (1 - BACKGROUND) * RHO_SOLID + BACKGROUND * RHO_FLUID


def solid(ndims, name):
    """A Maxwell box pulled at x1, without a fluid."""
    cfg = read_config()
    cfg['sim'] = dict(modelname=name, max_steps='600', output_step_interval='300', has_marker_output='yes',
                      is_outputting_averaged_fields='yes', has_output_during_remeshing='yes')
    cfg['mesh'] = dict(meshing_option='1', xlength=str(SIZE[0]), ylength=str(SIZE[1]), zlength=str(SIZE[2]),
                       resolution='1.5e3' if ndims == 2 else '3e3', remeshing_option='1',
                       quality_check_step_interval='300', min_quality='0.99')
    cfg['control'] = dict(gravity=str(GRAVITY), inertial_scaling='1e3', surface_process_option='0',
                          has_thermal_diffusion='no', surf_base_level=str(SEA_LEVEL))
    cfg['bc'] = dict(vbc_x0='1', vbc_val_x0='0', vbc_x1='1', vbc_val_x1='1e-9', vbc_z0='1', vbc_val_z0='0',
                     has_winkler_foundation='no', has_water_loading='no', sea_water_density=str(RHO_WATER),
                     surface_temperature='1500', mantle_temperature='1500')
    if ndims == 3:
        cfg['bc'].update(vbc_y0='1', vbc_val_y0='0', vbc_y1='1', vbc_val_y1='0')
    cfg['ic'] = dict(weakzone_option='0')
    cfg['mat'] = dict(rheology_type='maxwell', rho0=f'[{RHO_SOLID}]', alpha='[0]', bulk_modulus='[5e10]',
                      shear_modulus='[3e10]', visc_exponent='[1]', visc_coefficient='[1]',
                      visc_activation_energy='[0]', min_viscosity='1e21', max_viscosity='1e21')
    return cfg


def with_fluid(ndims, name, changes=()):
    """changes: (section, key, value)."""
    cfg = solid(ndims, name)
    for section, keys in COMPACTION_FLOW.items():
        cfg[section].update(keys)
    for section, key, value in changes:
        cfg[section][key] = str(value)
    return cfg


class Frame:
    def __init__(self, out, name, frame):
        des = Dynearthsol(str(out / name))
        nodes = des.read_field(frame, 'coordinate')
        conn = des.read_field(frame, 'connectivity')
        self.centroid = nodes[conn].mean(axis=1)
        self.volume = simplex_volumes(nodes, conn)
        self.porosity, self.pressure, self.permeability = (
            des.read_field(frame, field) for field in ELEMENT_FIELDS)

    def lithostat_error(self):
        """Pressure against the lithostat below a flat top at z = 0, over that of the base."""
        return np.abs(self.pressure + RHO_MIXTURE * GRAVITY * self.centroid[:, -1]).max() / (
            RHO_MIXTURE * GRAVITY * SIZE[2])


def close(value, expected, what):
    error = np.max(np.abs(value - expected)) / max(np.max(np.abs(expected)), np.finfo(float).tiny)
    assert error <= ROUNDOFF, f'{what}: off by {error:.3g} of its largest value'


def start(exe, out, ndims, name, changes=()):
    changes = [('sim', 'max_steps', 1), ('mesh', 'min_quality', 0.01), *changes]
    run_des(exe, out, name, with_fluid(ndims, name, changes))
    return Frame(out, name, 0)


def check_start(exe, out, ndims):
    axes = [0, 2] if ndims == 2 else [0, 1, 2]
    low = np.array([0., 0., -SIZE[2]])   # the box: its top is at z = 0
    center = (low + CENTER * SIZE)[axes]
    for name, changes, slope, surface in (
            ('lithostat', (), RHO_MIXTURE, 0.),
            ('hydrostat', [('ic', 'pore_pressure_option', 0)], RHO_FLUID, 0.),
            ('water', [('ic', 'pore_pressure_option', 0), ('bc', 'has_water_loading', 'yes')],
             RHO_FLUID, RHO_WATER * GRAVITY * SEA_LEVEL)):
        frame = start(exe, out, ndims, name, changes)
        r2 = ((frame.centroid - center)**2).sum(axis=1)
        porosity = BACKGROUND + AMPLITUDE * np.exp(-r2 / (2 * (RADIUS * SIZE[2])**2))
        close(frame.porosity, porosity, f'{name}: porosity')
        close(frame.pressure, surface - slope * GRAVITY * frame.centroid[:, -1], f'{name}: fluid pressure')
        # The solid carries what the fluid does not of the reference pressure and the loading water.
        stress = Dynearthsol(str(out / name)).read_field(0, 'stress')[:, :ndims]
        mixture = (1 - porosity[:, None]) * stress - (porosity * frame.pressure)[:, None]
        close(mixture, (RHO_MIXTURE * GRAVITY * frame.centroid[:, -1] - surface)[:, None], f'{name}: mixture stress')
        assert np.ptp(porosity) > 0.5 * AMPLITUDE, 'The mesh does not see the blob'


def check_permeability(exe, out, ndims):
    def law(phi, threshold):
        return K_REF * max((phi - threshold) / (PHI_REF - threshold), 0.)**EXPONENT

    for i, (phi, threshold) in enumerate((
            (0.5 * THRESHOLD, THRESHOLD), (THRESHOLD, THRESHOLD), (PHI_REF, THRESHOLD),
            (4 * THRESHOLD, THRESHOLD), (0.5 * THRESHOLD, 0.))):
        frame = start(exe, out, ndims, f'uniform{i}', [
            ('ic', 'porosity_option', 0), ('ic', 'porosity_by_mattype', f'[{phi}]'),
            ('mat', 'percolation_threshold', f'[{threshold}]')])
        close(frame.permeability, np.full(len(frame.volume), law(phi, threshold)), f'permeability at porosity {phi}')


def check_run(exe, out, ndims):
    run_des(exe, out, 'fluid', with_fluid(ndims, 'fluid'))
    frames = sorted(int(path.name.split('.')[2]) for path in out.glob('fluid.save.*.vtkhdf'))
    assert len(frames) >= 5, f'The run wrote only frames {frames}: it did not remesh'

    before, after = Frame(out, 'fluid', 2), Frame(out, 'fluid', 3)   # the frames around the first remesh
    assert before.centroid.shape != after.centroid.shape or np.any(before.centroid != after.centroid)
    # The new mesh rounds the free surface off, so the volume itself changes by about 1e-6.
    old_pores, new_pores = ((f.porosity * f.volume).sum() for f in (before, after))
    volume_change = abs(after.volume.sum() / before.volume.sum() - 1)
    pore_change = abs(new_pores / old_pores - 1)
    print(f'remesh: volume changes by {volume_change:.3g}, pore volume by {pore_change:.3g}; pressure off '
          f'the lithostat by {before.lithostat_error():.4g} before and {after.lithostat_error():.4g} after')
    assert volume_change < 1e-6 and pore_change < 1e-6
    assert after.lithostat_error() <= 1.05 * before.lithostat_error()


def check_restart_rules(exe, out):
    run_des(exe, out, 'solid', solid(2, 'solid'))
    for name, source, cfg, why in (('fluid1', 'solid', with_fluid(2, 'fluid1'), 'holds no fluid pressure'),
                                   ('without', 'fluid', solid(2, 'without'),
                                    'its stress is that of the solid without the fluid')):
        cfg['sim'].update(is_restarting='yes', restarting_from_modelname=str(out / source), restarting_from_frame='1')
        done = run_des(exe, out, name, cfg, check=False)
        assert done.returncode == 22 and why in done.stdout, (name, done.returncode, done.stdout[-500:])


def check_deposit(exe, out):
    for name, load in (('dry', 0.), ('wet', RHO_WATER * GRAVITY * SEA_LEVEL)):
        run_des(exe, out, name, with_fluid(2, name, [
            ('sim', 'max_steps', 100), ('sim', 'output_step_interval', 100),
            ('sim', 'is_outputting_averaged_fields', 'no'), ('mesh', 'min_quality', 0.01),
            ('control', 'surface_process_option', 102), ('control', 'hemipelagic_sedimentation_rate', 0),
            ('control', 'terrig_sediment_area', 0), ('control', 'pelagic_sedimentation_rate', 4e-9),
            ('bc', 'vbc_val_x1', 0), ('bc', 'has_water_loading', 'yes' if load else 'no'),
            ('ic', 'weakzone_option', 1), ('ic', 'weakzone_plstrain', 1), ('ic', 'weakzone_halfwidth', 1e3),
            ('ic', 'weakzone_depth_min', 0), ('ic', 'weakzone_depth_max', 1)]))
        des = Dynearthsol(str(out / name))
        before, after = Frame(out, name, 0), Frame(out, name, 1)
        assert np.all(des.read_field(0, 'plastic strain') == 1), 'The weak zone must cover the box'
        kept = des.read_field(1, 'plastic strain')
        assert kept.min() < 0.9 and np.any(kept == 1), 'The deposit must fill some elements and spare others'
        # The surface rises by the deposit, so the water load on each new share falls.
        rise = des.read_field(1, 'coordinate')[:, -1].max() / SEA_LEVEL
        error = np.abs(after.pressure - before.pressure * kept - load * (1 - kept))
        tolerance = ROUNDOFF * before.pressure.max() + load * rise * (1 - kept)
        moved = np.abs(after.pressure - before.pressure).max()
        print(f'{name} deposit: old material down to {kept.min():.3f} of an element, fluid pressure moves by '
              f'{moved:.3g} Pa and is off by {error.max():.3g} (at most {tolerance.max():.3g})')
        assert np.all(error <= tolerance)


def check_deposited_solid(exe, out):
    pores = 0.4
    run_des(exe, out, 'mixed', with_fluid(2, 'mixed', [
        ('sim', 'max_steps', 1200), ('sim', 'is_outputting_averaged_fields', 'no'),
        ('control', 'surface_process_option', 102), ('control', 'hemipelagic_sedimentation_rate', 0),
        ('control', 'terrig_sediment_area', 0), ('control', 'pelagic_sedimentation_rate', 4e-9),
        ('control', 'surface_diffusivity', 0),      # it would erode the first rock
        ('bc', 'vbc_val_x1', 0), ('mat', 'num_materials', 2), ('mat', 'mattype_sediment', 1),
        ('ic', 'porosity_by_mattype', f'[{BACKGROUND}, {pores}]'), ('mesh', 'conservative_material_remap', 'yes')]))
    des, volumes = Dynearthsol(str(out / 'mixed')), []
    for frame in range(len(list(out.glob('mixed.save.*.vtkhdf')))):
        nodes, conn, porosity, balance = (des.read_field(frame, name) for name in
                                          ('coordinate', 'connectivity', 'porosity', 'liquid balance'))
        try:
            share = des.read_field(frame, 'material volume fractions').reshape(-1, 2)[:, 1]
        except KeyError:        # before the first remesh the markers hold the materials
            continue
        volumes.append(((share * (1 - porosity) * simplex_volumes(nodes, conn)).sum(),
                        balance[7] * (1 - pores) / pores))
    gained, deposited = np.diff(volumes, axis=0).T
    steps = deposited > 0       # the other intervals are remeshes
    error = np.abs(gained[steps] / deposited[steps] - 1)
    print('deposited solid:', *(f'{value:.3g}' for value in deposited[steps]), 'm^2; the second rock gains it to',
          *(f'{value:.2g}' for value in error))
    # Elements of different rocks exchange a little solid, as their strain is an average (doc/time-step.md, 2.6).
    assert steps.sum() > 1 and error.max() < 0.02


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    exe, out = args.executable.resolve(), args.output.resolve()
    check_start(exe, out, args.ndims)
    check_permeability(exe, out, args.ndims)
    check_run(exe, out, args.ndims)
    if args.ndims == 2:
        check_restart_rules(exe, out)
        check_deposit(exe, out)
        check_deposited_solid(exe, out)
    print('PASS')


if __name__ == '__main__':
    main()
