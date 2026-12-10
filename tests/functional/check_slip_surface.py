#!/usr/bin/env python3
"""Check the free-surface displacement of a buried 2D thrust against a line dislocation."""

import argparse
from pathlib import Path

import h5py
import numpy as np

from des_test_utils import read_config, run_des


def thrust_surface(x, center, width, dip, slip):
    """Singh and Rani (1993), eqs. 2–4, in DES's x-east, z-up coordinates.

    Their along-dip coordinate starts at the intersection of the extended
    fault plane and the surface. The calculation uses a buried segment.
    """
    sin_dip, cos_dip = np.sin(dip), np.cos(dip)
    s_center = -center[1] / sin_dip
    x = x - (center[0] - s_center * cos_dip)
    s = s_center + np.array([-0.5, 0.5])[:, None] * width
    horizontal = x - s * cos_dip
    depth = s * sin_dip
    angle = np.arctan2(horizontal, depth)
    radial_sq = horizontal**2 + depth**2
    east = cos_dip * angle + depth * (s - x * cos_dip) / radial_sq
    down = sin_dip * angle + x * sin_dip * depth / radial_sq
    return (slip / np.pi) * np.column_stack((east[1] - east[0], down[0] - down[1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()

    repo = Path(__file__).resolve().parents[2]
    cfg = read_config(repo / 'benchmarks/prescribed_slip_okada/okada_base_2d.cfg')
    cfg['mesh'].update(xlength='1000e3', zlength='500e3', resolution='1e3',
                       refined_zonex='[0.47, 0.53]', refined_zonez='[0, 0.06]',
                       largest_size='3000')
    name = 'slip-surface'
    cfg['sim'].update(modelname=name, max_steps='30000', output_step_interval='30000')
    center = (500e3, -10e3)
    width, dip, slip = 10e3, 45, 1.0
    cfg['slip_source'].update(patch_center=str(list(center)), patch_width=str(width),
                              patch_dip=str(dip), patch_slip=str(slip))
    run_des(args.executable.resolve(), args.output, name, cfg)

    with h5py.File(args.output / f'{name}.save.000001.vtkhdf') as frame:
        assert int(frame.attrs['ndims']) == 2 and int(frame['steps'][0]) == 30000
        x, z = frame['coord0'][()].T
        on_surface = (np.abs(z) < 1e-6) & (np.abs(x - center[0]) <= 3 * width)
        actual = frame['displacement'][()][on_surface]
    assert np.count_nonzero(on_surface) >= 20 and np.isfinite(actual).all()
    expected = thrust_surface(x[on_surface], center, width, np.deg2rad(dip), slip)
    relative_l2 = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
    print(f'2D thrust: {len(expected)} surface nodes, relative L2 = {relative_l2:.4%}')
    assert relative_l2 < 0.06, '2D thrust surface displacement must agree within 6%'


if __name__ == '__main__':
    main()
