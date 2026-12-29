#!/usr/bin/env python3
"""Check which markers mat.phase_change_option 3 converts above wet crust, in 2D.

    check_serpentinization.py EXE OUT

Layers of sediment, sedimentary rock and oceanic crust lie in mantle under an uneven surface, at rest
and without gravity, so the pressure is zero. A hot lens in the mantle cools into the antigorite
stability field while it dries the sediment below it, call after call: metasediment is not wet
crust. Mantle must turn into serpentinite only within serpentinization_thickness of a grid cell that
still counts as wet crust, and only down to serpentinization_max_depth. Grid is the reference for
the marker grid, and expected_types() for one call. Each call of the run must give the same type for
every marker, with and without serpentinization_wet_crust_margin, also after a rebuild of the grid.
"""
from collections import Counter
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1])]
from Dynearthsol import Dynearthsol, scan_frames  # noqa: E402
from des_test_utils import edit_checkpoint, read_config, run_des, write_surface_poly  # noqa: E402

CRUST, MANTLE, SEDIMENT, SERPENTINITE, ROCK, METASEDIMENT, SCHIST = range(7)
WET = (CRUST, SEDIMENT, ROCK)
LENGTH, DEPTH = 40e3, 12e3                  # m
LAYERS = (MANTLE, SEDIMENT, ROCK, MANTLE, CRUST, MANTLE, SERPENTINITE)
LAYER_DEPTHS = (3.2e3, 3.35e3, 3.5e3, 6e3, 7e3, 9e3)
RESOLUTION, CELL = 500., 250.               # m; mesh.vt_size is their ratio
THICKNESS, MAX_DEPTH, FRACTION = 800., 5.7e3, .5
CALL, REBUILD, STEPS = 10, 50, 200          # steps between calls and between grids


class Grid:
    """The wet-crust cells of a marker grid in x and depth below the surface."""

    def __init__(self, x, depth, kind):
        up = np.maximum(-depth.max(), -(MAX_DEPTH+THICKNESS+CELL))
        shape = [max(1, int(np.ceil(s/CELL))) for s in (np.ptp(x), -depth.min()-up)]
        self.column = np.clip((x-x.min())//CELL, 0, shape[0]-1).astype(int)
        self.level = np.clip((-depth-up)//CELL, 0, shape[1]-1).astype(int)
        self.inside = -depth >= up          # the markers below the grid have no cell
        wet = self.inside & np.isin(kind, WET)
        count, wet_count = np.zeros(shape), np.zeros(shape)
        np.add.at(count, (self.column[self.inside], self.level[self.inside]), 1)
        np.add.at(wet_count, (self.column[wet], self.level[wet]), 1)
        self.dominant = wet_count > FRACTION*count
        self.left, self.right = np.full(shape, np.inf), np.full(shape, -np.inf)
        np.minimum.at(self.left, (self.column[wet], self.level[wet]), x[wet])
        np.maximum.at(self.right, (self.column[wet], self.level[wet]), x[wet])

    def drop(self, markers):
        markers = markers & self.inside
        self.dominant[self.column[markers], self.level[markers]] = False

    def wet_below(self, x, margin):
        found = np.zeros(len(x), dtype=bool)
        for k in range(1, int(THICKNESS//CELL)+1):
            cell = self.column, np.maximum(self.level-k, 0)
            near = (margin < 0) | ((x >= self.left[cell]-margin) & (x <= self.right[cell]+margin))
            found |= self.inside & (self.level >= k) & self.dominant[cell] & near
        return found


def antigorite_stable(celsius):
    """The stability field at zero pressure."""
    low = 2.1e9+(.2e9-2.1e9)*(celsius-730)/(650-730)
    high = 2.1e9+(7.5e9-2.1e9)*(celsius-730)/(500-730)
    return (low < 0) & (high > 0)


def expected_types(kind, x, depth, celsius, grid, margin):
    """The marker types after one call. Drops the cells that lose wet crust from the grid."""
    new = kind.copy()
    new[(kind == SEDIMENT) & (celsius >= 80) & (depth >= 2e3)] = ROCK
    dried = (kind == ROCK) & ((celsius >= 250) | (depth >= 7e3))
    new[dried] = METASEDIMENT
    new[(kind == METASEDIMENT) & (0 >= .88e9-(.88e9-.704e9)*(710.8-celsius)/(710.8-662.3))] = SCHIST
    new[(kind == SERPENTINITE) & (celsius >= 550) & ~antigorite_stable(celsius)] = MANTLE
    grid.drop(dried)
    new[(new == MANTLE) & grid.wet_below(x, margin) & (depth <= MAX_DEPTH) & antigorite_stable(celsius)] = SERPENTINITE
    return new


def config(name, margin):
    cfg = read_config(HERE/'surface_volume/column.cfg')
    cfg['sim'].update(modelname=name, max_steps='1', output_step_interval=str(CALL), has_marker_output='yes')
    cfg['mesh'].update(meshing_option='90', poly_filename='surface.poly', xlength=str(LENGTH), zlength=str(DEPTH),
                       resolution=str(RESOLUTION), vt_size=str(CELL/RESOLUTION),
                       quality_check_step_interval=str(REBUILD), min_quality='0.01')
    cfg['control'].update(gravity='0', fixed_dt='3e9', surface_process_option='0', has_thermal_diffusion='yes')
    cfg['bc'].update(surface_temperature='273', mantle_temperature='1273')
    cfg['ic'].update(mattype_option='1', num_mattype_layers=str(len(LAYERS)), layer_mattypes=str(list(LAYERS)),
                     mattype_layer_depths=str([d/DEPTH for d in LAYER_DEPTHS]))
    cfg['mat'].update(
        num_materials='7', phase_change_option='3', has_eclogitization='no', has_sediment_metamorphism='yes',
        mattype_oceanic_crust=str(CRUST), mattype_mantle=str(MANTLE), mattype_sediment=str(SEDIMENT),
        mattype_serpentinite=str(SERPENTINITE), mattype_sediment_rock=str(ROCK),
        mattype_metasediment=str(METASEDIMENT), mattype_schist=str(SCHIST),
        serpentinization_thickness=str(THICKNESS), serpentinization_max_depth=str(MAX_DEPTH),
        wet_crust_fraction_threshold=str(FRACTION), serpentinization_wet_crust_margin=str(margin),
        heat_capacity='[1000]', therm_cond='[3.3]')
    return cfg


def check(exe, out, margin):
    out.mkdir(parents=True)
    px = np.linspace(0, LENGTH, 17)
    write_surface_poly(out/'surface.poly', px, 300*np.sin(px/3e3), DEPTH, RESOLUTION**2/2)
    cfg = config('seed', margin)
    run_des(exe, out, 'seed', cfg)
    x, z = Dynearthsol(str(out/'seed')).read_field(0, 'coordinate').T
    # In C, above a geotherm of 25 C/km: hot from below, and the lens
    hot = np.clip((-z-4.5e3)/1e3, 0, 1)*(300+600*x/LENGTH) + (400+600*x/LENGTH)*np.exp(-((z+2.8e3)/300)**2)
    edit_checkpoint(out/'seed.save.000000', replace={'temperature': 273+np.maximum(-z, 0)*.025+hot})

    cfg['sim'].update(modelname='heated', max_steps=str(STEPS), is_restarting='yes',
                      restarting_from_modelname='seed', restarting_from_frame='0')
    run_des(exe, out, 'heated', cfg)
    model = Dynearthsol(str(out/'heated'))
    frames = {r['steps']: r['frame'] for r in scan_frames(model.modelname)}
    first = frames[0]
    nodes, cells = (model.read_field(first, name) for name in ('coordinate', 'connectivity'))
    elem = model.read_field(first, 'markerset.elem').astype(int)
    eta = model.read_field(first, 'markerset.eta').reshape(len(elem), 3)
    corners = cells[elem]
    mx, mz = np.einsum('mi,mid->md', eta, nodes[corners]).T
    top = np.flatnonzero(np.abs(nodes[:, 1]-np.interp(nodes[:, 0], px, 300*np.sin(px/3e3))) < 1e-6)
    top = top[np.argsort(nodes[top, 0])]
    depth = np.interp(mx, *nodes[top].T)-mz

    kind = model.read_field(first, 'markerset.mattype').astype(int)
    grid, seen = Grid(mx, depth, kind), Counter()
    for step in range(CALL, STEPS+1, CALL):
        temperature = model.read_field(frames[step], 'temperature')
        celsius = np.einsum('mi,mi->m', eta, temperature[corners])-273
        cells_before = grid.dominant.sum()
        expected = expected_types(kind, mx, np.maximum(depth, 0), celsius, grid, margin)
        found = model.read_field(frames[step], 'markerset.mattype').astype(int)
        wrong = np.flatnonzero(found != expected)
        assert not len(wrong), \
            f'margin {margin}, step {step}: {len(wrong)} markers differ, the first at x = {mx[wrong[0]]:.0f} m, ' \
            f'depth {depth[wrong[0]]:.0f} m: type {found[wrong[0]]}, not {expected[wrong[0]]}'
        seen['mantle to serpentinite'] += ((kind != SERPENTINITE) & (found == SERPENTINITE)).sum()
        seen['serpentinite to mantle'] += ((kind == SERPENTINITE) & (found == MANTLE)).sum()
        seen['wet crust to metasediment'] += ((kind == ROCK) & (found == METASEDIMENT)).sum()
        seen['calls after the first that drop cells'] += step > CALL and grid.dominant.sum() < cells_before
        kind = found
        if step % REBUILD == 0:
            grid = Grid(mx, depth, kind)
    print(f'margin {margin}: {len(kind)} markers, {STEPS//CALL} calls')
    for what, count in seen.items():
        print(f'  {what}: {count}')
    assert min(seen.values()) > 0


if __name__ == '__main__':
    for wet_crust_margin in (-1., 20.):
        check(sys.argv[1], Path(sys.argv[2])/f'margin{wet_crust_margin:g}', wet_crust_margin)
