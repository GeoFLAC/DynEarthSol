#!/usr/bin/env python3
"""Check the sediment that surface option 102 puts into the basins of random surfaces.

    check_basin_filling.py EXE OUT

Each run starts from a random surface (fixed seeds) at rest without gravity, so only the sediment
moves the top. expected_deposit() computes the deposit of each step from the surface before it: the
terrigenous sediment of the two sources, basin after basin, and the marine sediment by water depth.
The cases must reach every branch of that method.

The reference states the method of bc.cxx, not a conservation law: a change of the method changes it.
"""
from collections import Counter
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2])]
from Dynearthsol import Dynearthsol  # noqa: E402
from des_test_utils import read_config, run_des, write_surface_poly  # noqa: E402

LENGTH, DEPTH, RELIEF = 40e3, 5e3, 800.     # m
# The step must be stable: round-off in the forces grows without limit in a longer one. The rates
# are high to match: the deposit depends on rate times step.
STEPS, DT = 3, 1.                           # s
ROUNDS = 10
OVERFILL = 1e-2                             # m, basin_overfill in bc.cxx
DIFFUSIVITY, DECAY = 1e4, 5e-4              # m^2/s, 1/m
HEMIPELAGIC, HEMIPELAGIC_DEPTH, HEMIPELAGIC_WIDTH = .3, 40., 90.        # m/s, m, m
PELAGIC, PELAGIC_WIDTH = 1.5e-2, 30.                                    # m/s, m
SUPPLIES = (3e3, 1e6, 1e7)                  # m^2/s: diffuses; fills some basins; fills most
SURFACES = 12


def find_basin(depth):
    """First and last node of the first stretch of sea with land on both sides, else None."""
    coast = depth[:-1]*depth[1:] <= 0
    for i in np.flatnonzero(coast & (depth[:-1] < 0)):
        after = np.flatnonzero(coast[i+1:])
        if len(after) and depth[i+after[0]+2] < 0:
            return i+1, i+1+after[0]
    return None


def diffuse(x, depth, first, last, supply, dt):
    """Deposit of one round in the basin first..last, with the source on the left."""
    k = np.arange(first, last+1)
    slope = -np.diff(depth[first-1:last+2])/np.diff(x[first-1:last+2])
    slope[0] = -supply/DIFFUSIVITY
    add = dt*DIFFUSIVITY*np.exp(-DECAY*depth[k])*np.diff(slope)/((x[k+1]-x[k-1])/2)
    if last > first:
        add[-1] = 0.
    add = np.maximum(add, 0.)
    return np.where(add > depth[k], depth[k]+OVERFILL, add)


def expected_deposit(x, z, supply, seen):
    """Sediment thickness of one step on the surface z(x) with sea level at 0; seen counts branches."""
    fill = np.zeros_like(z)
    for side in ('left', 'right'):
        # The right source works on the mirrored surface.
        flip = slice(None) if side == 'left' else slice(None, None, -1)
        xs, filled = np.abs(x[flip]-x[flip][0]), fill[flip]     # filled is a view of fill
        done, rest = 0, 0.
        while done < ROUNDS:
            depth = -z[flip]-filled
            basin = find_basin(depth)
            if basin is None:
                seen[f'{side}: no basin left'] += 1
                break
            k = np.arange(basin[0], basin[1]+1)
            dt = rest or DT/ROUNDS
            rest = 0.
            area = np.sum((xs[k+1]-xs[k-1])/2*(depth[k]+OVERFILL))
            if area <= supply*dt:
                filled[k] += depth[k]+OVERFILL
                rest = dt*(1-area/(supply*dt))
                seen[f'{side}: filled to the top'] += 1
            else:
                filled[k] += diffuse(xs, depth, *basin, supply, dt)
                done += 1
                seen[f'{side}: diffusion'] += 1
                seen['basin of one node'] += len(k) == 1
    marine = HEMIPELAGIC*np.exp(-((-z-HEMIPELAGIC_DEPTH)/HEMIPELAGIC_WIDTH)**2) + \
        PELAGIC*(1-np.exp(-(z/PELAGIC_WIDTH)**2))
    return fill+np.where(z < 0, marine*DT, 0.)


def config(name, supply):
    cfg = read_config(HERE/'column.cfg')
    cfg['sim'].update(modelname=name, max_steps=str(STEPS), output_step_interval='1')
    cfg['mesh'].update(meshing_option='90', poly_filename=f'{name}.poly', xlength=str(LENGTH),
                       zlength=str(DEPTH), resolution='1000')
    cfg['control'].update(
        gravity='0', fixed_dt=str(DT), surf_base_level='0', terrig_sediment_area=str(supply),
        terrig_sediment_diffusivity=str(DIFFUSIVITY), terrig_depth_coefficient=str(DECAY),
        hemipelagic_sedimentation_rate=str(HEMIPELAGIC), hemipelagic_max_depth=str(HEMIPELAGIC_DEPTH),
        hemipelagic_width=str(HEMIPELAGIC_WIDTH), pelagic_sedimentation_rate=str(PELAGIC),
        pelagic_increasing_width=str(PELAGIC_WIDTH))
    return cfg


def check_surface(exe, out, seed, supply):
    """Largest difference (m) of the three steps on one surface, and the branches they reach."""
    rng = np.random.default_rng(seed)
    inner = np.sort(rng.uniform(.02, .98, 24))
    px = LENGTH*np.concatenate(([0.], inner[np.diff(inner, prepend=0.) > .005], [1.]))
    pz = rng.uniform(-RELIEF, RELIEF, len(px))
    name = f'surface{seed}-{supply:g}'
    write_surface_poly(out/f'{name}.poly', px, pz, DEPTH, 1e6)
    run_des(exe, out, name, config(name, supply))
    model = Dynearthsol(str(out/name))
    frames = [model.read_field(f, 'coordinate') for f in range(STEPS+1)]
    top = np.flatnonzero(np.abs(frames[0][:, 1]-np.interp(frames[0][:, 0], px, pz)) < 1e-6)
    top = top[np.argsort(frames[0][top, 0])]
    seen, worst = Counter(), 0.
    for before, after in zip(frames, frames[1:]):
        x, z = before[top].T
        worst = max(worst, np.abs(after[top, 1]-z-expected_deposit(x, z, supply, seen)).max())
        assert np.abs(after[top, 0]-x).max() < 1e-8, f'{name}: the top moves sideways'
    # 1e-8 m: far above the round-off of the coordinates
    assert worst < 1e-8, f'{name}: the deposit differs by {worst:g} m'
    return worst, seen


def check(exe, out):
    out.mkdir(parents=True)
    results = [check_surface(exe, out, seed, supply) for seed in range(SURFACES) for supply in SUPPLIES]
    seen = sum((r[1] for r in results), Counter())
    print(f'{len(results)*STEPS} steps, largest difference {max(r[0] for r in results):.1e} m')
    whats = ('diffusion', 'filled to the top', 'no basin left')
    for branch in ('basin of one node', *(f'{side}: {what}' for side in ('left', 'right') for what in whats)):
        print(f'  {branch}: {seen[branch]}')
        assert seen[branch] > 0, f'no case reaches: {branch}'


if __name__ == '__main__':
    check(sys.argv[1], Path(sys.argv[2]))
