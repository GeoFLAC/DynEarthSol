#!/usr/bin/env python3
"""DES Rudnicki problem: a continuous fluid point source in a poroelastic solid.

The default study reports nodal and element errors. --check-convergence
tests pressure on the same spatial probes and saved times for every mesh.

One octant (x, y >= 0, z <= 0) of a large box: symmetry planes x = 0, y = 0 and
z = 0 (normal displacement zero, sealed); far faces with zero normal
displacement and p = 0. A scheduled point source at the corner node injects
Q/8 at a constant rate from t = 0. The mesh is refined near the source
(mesh.meshing_option = 2) and coarse outside. Gravity is off; pressure
feedback is on and PT keeps mechanical equilibrium. Pressure and the radial
and hoop strains are compared with benchmarks/poromechanics/rudnicki_reference.py
for 2.5 <= r <= 8 m while the diffusion front stays well inside the box.

    check_rudnicki.py EXECUTABLE OUTPUT [--spacings 1 0.7 0.5] [--steps 120]
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'benchmarks'/'poromechanics'))
from Dynearthsol import Dynearthsol, YEAR2SEC, scan_frames
from rudnicki_reference import Rudnicki

L, ZONE, Q, DURATION = 60.0, 10.0, 1e-4, 240.0      # box, refined zone (m), total rate, end time
BAND = (2.5, 8.0)
PROBE_TIMES = np.arange(20., DURATION + 1., 20.)
PRESSURE_ERROR_LIMIT = .08  # fraction of the maximum analytical pressure on the window
MAT = dict(bulk=2e8, shear=1e8, biot=.8, porosity=.25, fluid_bulk=2.2e9, grain_bulk=1e9,
           permeability=1e-13, viscosity=1e-3)
REF = Rudnicki(MAT['bulk'], MAT['shear'], MAT['biot'], MAT['porosity'], MAT['fluid_bulk'],
               MAT['grain_bulk'], MAT['permeability'], MAT['viscosity'], Q)


from des_case import (digest, set_material_options, provenance, read_config,
                      refinement_within_budget, run_des, write_json)


def config(h, steps):
    cfg = read_config(ROOT / 'benchmarks/poromechanics/1d-consolidation-des3d_traction.cfg')
    cfg['sim'].update(modelname='rudnicki', max_steps=str(steps), output_step_interval=str(max(1, steps//12)),
                      output_time_interval_in_yr='1e9', max_time_in_yr=repr(2*DURATION/YEAR2SEC))
    zone = f'[0, {ZONE/L!r}]'
    cfg['mesh'] = dict(meshing_option='2', xlength=repr(L), ylength=repr(L), zlength=repr(L), resolution=repr(h),
                       refined_zonex=zone, refined_zoney=zone, refined_zonez=zone,
                       largest_size='1000', smallest_size='0.01', remeshing_option='0')
    cfg['control'].update(gravity='0', has_PT='true', PT_max_iter='100000', PT_relative_tolerance='1e-9',
                          PT_absolute_tolerance='1e-8', is_quasi_static='true', inertial_scaling='1e11',
                          has_moving_mesh='false', fixed_dt=repr(DURATION/steps), has_thermal_diffusion='false')
    bc = cfg['bc']
    for side in ('x0', 'y0', 'z1'):
        bc[f'vbc_{side}'], bc[f'vbc_val_{side}'], bc[f'hbc_{side}'] = '1', '0', '0'
    for side in ('x1', 'y1', 'z0'):
        bc[f'vbc_{side}'], bc[f'vbc_val_{side}'], bc[f'hbc_{side}'] = '1', '0', '2'
    bc.update(stress_bc_z1='0', stress_val_z1='0')
    cfg['ic'].update(has_body_force_adjustment='false', pore_pressure_option='0')
    cfg['fluid_source'] = dict(num_points='1', point_x='[0]', point_y='[0]', point_z='[0]',
                               point_rate_model='constant_rate', point_rate=f'[{Q/8!r}]',
                               point_start_time_in_yr='[0]', point_end_time_in_yr=f'[{2*DURATION/YEAR2SEC!r}]')
    set_material_options(cfg, MAT)
    return cfg


def polar_strains(coord, conn, strain):
    """Radial and hoop strain at element centroids from the Cartesian strain (xx, yy, zz, xy, xz, yz)."""
    c = coord[conn].mean(axis=1)
    r = np.linalg.norm(c, axis=1); n = c/r[:, None]
    e = np.zeros((len(c), 3, 3))
    e[:, 0, 0], e[:, 1, 1], e[:, 2, 2] = strain[:, 0], strain[:, 1], strain[:, 2]
    e[:, 0, 1] = e[:, 1, 0] = strain[:, 3]; e[:, 0, 2] = e[:, 2, 0] = strain[:, 4]; e[:, 1, 2] = e[:, 2, 1] = strain[:, 5]
    err = np.einsum('ei,eij,ej->e', n, e, n)
    return r, err, (np.trace(e, axis1=1, axis2=2) - err)/2


def pressure_window():
    radii = np.linspace(*BAND, 24)
    # Three symmetry axes and the octant diagonal sample the radial solution.
    directions = np.array([[1, 0, 0], [0, 1, 0], [0, 0, -1], [1, 1, -1]], dtype=float)
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    probes = (directions[:, None, :] * radii[None, :, None]).reshape(-1, 3)
    reference = REF.pressure(np.linalg.norm(probes, axis=1)[None, :], PROBE_TIMES[:, None])
    return probes, reference, float(np.max(np.abs(reference)))


def probe_interpolation(coord, conn, probes):
    """Locate each probe in the actual tetrahedral mesh and return its P1 weights."""
    cells = coord[conn]
    lower, upper = cells.min(axis=1), cells.max(axis=1)
    nodes, weights = [], []
    for point in probes:
        # Allow roundoff at tetrahedron faces on the symmetry planes.
        candidates = np.flatnonzero(np.all((lower - 1e-12 <= point) & (point <= upper + 1e-12), axis=1))
        if not candidates.size:
            raise ValueError(f'No tetrahedron bounds include probe {point}')
        corners = cells[candidates]
        edges = (corners[:, 1:] - corners[:, :1]).transpose(0, 2, 1)
        bary = np.linalg.solve(edges, (point - corners[:, 0])[..., None])[..., 0]
        bary = np.column_stack((1 - bary.sum(axis=1), bary))
        inside = np.flatnonzero(np.min(bary, axis=1) >= -1e-11)
        if not inside.size:
            raise ValueError(f'No tetrahedron contains probe {point}')
        j = inside[0]
        nodes.append(conn[candidates[j]])
        weights.append(bary[j])
    return np.asarray(nodes), np.asarray(weights)


def compare(folder, window=None):
    model = Dynearthsol(str(folder/'rudnicki')); rows = scan_frames(str(folder/'rudnicki'))
    coord = model.read_field(0, 'coordinate'); conn = model.read_field(0, 'connectivity')
    rn = np.linalg.norm(coord, axis=1); node = (rn >= BAND[0]) & (rn <= BAND[1])
    if window is not None:
        probes, reference, reference_scale = window
        # The output times accumulate fixed steps in double precision.
        np.testing.assert_allclose([row['time'] for row in rows[1:]], PROBE_TIMES,
                                   rtol=0, atol=1e-7)
        probe_nodes, probe_weights = probe_interpolation(coord, conn, probes)
    frames = []
    for i, row in enumerate(rows[1:]):
        t = row['time']
        p = model.read_field(row['frame'], 'pore pressure')
        re, err, ett = polar_strains(coord, conn, model.read_field(row['frame'], 'strain'))
        elem = (re >= BAND[0]) & (re <= BAND[1])
        _, rr, tt = REF.strains(re[elem], t)
        pref = REF.pressure(rn[node], t)
        pscale, escale = np.abs(pref).max(), max(np.abs(rr).max(), np.abs(tt).max())
        frame = dict(time=t, pressure_error=float(np.max(np.abs(p[node]-pref))/pscale),
                     pressure_rms=float(np.sqrt(np.mean((p[node]-pref)**2))/pscale),
                     radial_rms=float(np.sqrt(np.mean((err[elem]-rr)**2))/escale),
                     hoop_rms=float(np.sqrt(np.mean((ett[elem]-tt)**2))/escale))
        if window is not None:
            pressure = np.sum(p[probe_nodes] * probe_weights, axis=1)
            frame['probe_pressure_error'] = float(np.max(np.abs(pressure-reference[i]))/reference_scale)
        frames.append(frame)
    return frames, len(coord), len(conn)


def study(exe, out, spacings, steps, *, check_convergence=False):
    out.mkdir(parents=True, exist_ok=False)
    result = dict(provenance(exe, __file__, out),
                  reference=dict(c=REF.c, S=REF.S, A=REF.A, rate=Q, box=L, refined_zone=ZONE, band=BAND),
                  steps=steps, duration_s=DURATION, cases=[])
    window = pressure_window() if check_convergence else None
    for h in spacings:
        folder = out/f'h{h:g}'; folder.mkdir()
        run_des(exe, folder, 'rudnicki', config(h, steps), timeout=20000)
        frames, nodes, elements = compare(folder, window)
        item = dict(spacing_m=h, nodes=nodes, elements=elements, frames=frames,
                    pressure_error=max(f['pressure_error'] for f in frames),
                    pressure_rms=max(f['pressure_rms'] for f in frames),
                    radial_rms=max(f['radial_rms'] for f in frames), hoop_rms=max(f['hoop_rms'] for f in frames),
                    input_sha256=digest(folder/'rudnicki.cfg'))
        if window is not None:
            item['probe_pressure_error'] = float(np.max([f['probe_pressure_error'] for f in frames]))
        result['cases'].append(item)
        write_json(out/'summary.json', result)
        print(json.dumps({k: v for k, v in item.items() if k != 'frames'}), flush=True)
    assert digest(exe) == result['executable_sha256']
    if window is not None:
        errors = [item['probe_pressure_error'] for item in result['cases']]
        passed = refinement_within_budget(errors, PRESSURE_ERROR_LIMIT)
        result['convergence'] = dict(probes_m=window[0].tolist(), times_s=PROBE_TIMES.tolist(),
                                     reference_scale_pa=window[2], pressure_errors=errors,
                                     finest_pressure_error_limit=PRESSURE_ERROR_LIMIT, passed=passed)
        write_json(out/'summary.json', result)
        if not passed:
            raise SystemExit(f'Rudnicki pressure fails fixed-window mesh refinement: {errors}')
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable', type=Path); p.add_argument('output', type=Path)
    p.add_argument('--spacings', type=float, nargs='+', help='reporting spacings (default: 1 0.7 0.5)')
    p.add_argument('--steps', type=int, help='reporting steps per case (default: 120)')
    p.add_argument('--check-convergence', action='store_true', help='run the fixed refinement regression')
    a = p.parse_args()
    if a.check_convergence and (a.spacings is not None or a.steps is not None):
        p.error('--check-convergence uses the standard spacings and timesteps')
    study(a.executable.resolve(), a.output.resolve(),
          a.spacings or [1, .7, .5], 120 if a.steps is None else a.steps,
          check_convergence=a.check_convergence)
