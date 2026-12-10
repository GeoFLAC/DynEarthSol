#!/usr/bin/env python3
"""Compare 2D DES and PyLith displacement increments after the same Maxwell thrust."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay


def sample_profiles(triangulation, values, x, depths):
    # Interpolate in the undeformed coordinates and away from the split nodes.
    mesh = triangulation.points
    surface = np.abs(mesh[:, 1]) < 1e-6
    order = np.argsort(mesh[surface, 0])
    profiles = [np.column_stack([np.interp(x, mesh[surface, 0][order], v[surface][order])
                                 for v in values.T])]
    interpolator = LinearNDInterpolator(triangulation, values)
    profiles.extend(interpolator(x, np.full_like(x, -depth)) for depth in depths)
    return np.array(profiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('des', type=Path, help='DES output prefix')
    parser.add_argument('pylith', type=Path, help='PyLith domain HDF5 output')
    args = parser.parse_args()
    x = np.linspace(-30e3, 30e3, 241)
    depths = (20e3, 30e3)
    with h5py.File(args.pylith) as data:
        times = data['time'][()].ravel()
        ref_mesh = data['geometry/vertices'][()]
        ref_displacement = data['vertex_fields/displacement'][()]
    ref_tri = Delaunay(ref_mesh)
    output = []
    for path in sorted(args.des.parent.glob(args.des.name + '.save.*.vtkhdf')):
        with h5py.File(path) as data:
            assert int(data.attrs['ndims']) == 2
            step = int(data['steps'][0])
            if step not in (1, 10, 25, 50):
                continue
            time = float(data['time_sec'][0])
            des_mesh = data['coord0'][()] - np.array([1500e3, 0])
            displacements = data['displacement'][()]
        index = int(np.argmin(abs(times - time)))
        assert abs(times[index] - time) < 0.01, (time, times)
        if step == 1:
            des_tri = Delaunay(des_mesh)
        else:
            np.testing.assert_array_equal(des_mesh, des_tri.points)
        des = sample_profiles(des_tri, displacements, x, depths)
        ref = sample_profiles(ref_tri, ref_displacement[index], x, depths)
        assert np.isfinite(des).all() and np.isfinite(ref).all()
        if step == 1:
            des_start, ref_start = des, ref
        else:
            des_change, ref_change = des - des_start, ref - ref_start
            for depth, a, b in zip((0, *depths), des_change, ref_change):
                l2 = np.linalg.norm(a - b) / np.linalg.norm(b)
                offset = np.linalg.norm(b, axis=1).max()
                absolute = np.linalg.norm(a - b, axis=1).max()
                output.append((time, depth, l2, offset, absolute))
    for time, depth, l2, offset, absolute in output:
        print(f't={time:g} s depth={depth:g} m L2={l2:.5%} '
              f'PyLith max={offset:.8g} m max difference={absolute:.8g} m')
    assert len(output) == 9


if __name__ == '__main__':
    main()
