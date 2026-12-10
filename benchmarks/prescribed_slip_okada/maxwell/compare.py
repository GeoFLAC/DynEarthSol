#!/usr/bin/env python3
"""Compare displacement increments after a buried plane-strain Maxwell thrust."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay

PROFILE_TIMES = np.array([2e6, 2e7, 5e7, 1e8])
TIME_TOLERANCE = 0.01  # seconds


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


def read_des_profiles(prefix, x, depths):
    frames = {}
    for path in sorted(prefix.parent.glob(prefix.name + '.save.*.vtkhdf')):
        with h5py.File(path) as data:
            assert int(data.attrs['ndims']) == 2
            time = float(data['time_sec'][0])
            index = int(np.argmin(np.abs(PROFILE_TIMES - time)))
            if abs(PROFILE_TIMES[index] - time) >= TIME_TOLERANCE:
                continue
            mesh = data['coord0'][()]
            # The benchmark fault is halfway between the side walls.
            mesh[:, 0] -= 0.5 * (mesh[:, 0].min() + mesh[:, 0].max())
            if not frames:
                tri = Delaunay(mesh)
            else:
                np.testing.assert_array_equal(mesh, tri.points)
            if index in frames:
                raise ValueError(f'Multiple DES frames at {PROFILE_TIMES[index]:g} s')
            frames[index] = time, sample_profiles(tri, data['displacement'][()], x, depths)
    missing = [f'{time:g}' for i, time in enumerate(PROFILE_TIMES) if i not in frames]
    if missing:
        raise ValueError(f'Missing DES frames at {", ".join(missing)} s for {prefix}')
    times, profiles = zip(*(frames[i] for i in range(len(PROFILE_TIMES))))
    return np.array(times), np.array(profiles)


def read_pylith_profiles(path, times, x, depths):
    with h5py.File(path) as data:
        saved_times = data['time'][()].ravel()
        indices = np.argmin(np.abs(saved_times[:, None] - times), axis=0)
        np.testing.assert_allclose(saved_times[indices], times, rtol=0, atol=TIME_TOLERANCE)
        tri = Delaunay(data['geometry/vertices'][()])
        displacement = data['vertex_fields/displacement']
        return np.array([sample_profiles(tri, displacement[i], x, depths) for i in indices])


def maxwell_halfspace(times, x, depths):
    from okada4py import okada92

    depth = (0, *depths)
    obs_x = np.tile(x, len(depth))
    obs_y = np.zeros_like(obs_x)
    obs_z = -np.repeat(depth, len(x)).astype(float)
    bulk, shear, viscosity = 50e9, 30e9, 3e18
    alpha0 = (3 * bulk + shear) / (3 * bulk + 4 * shear)
    tau = viscosity / shear
    tau_alpha = (3 * bulk + 4 * shear) / (3 * bulk) * tau
    tau_inverse = (3 * bulk + shear) / (3 * bulk) * tau

    def elastic(alpha, length):
        u = okada92(obs_x, obs_y, obs_z, np.array([0.]), np.array([0.]), np.array([10e3]),
                    np.array([length]), np.array([10e3]), np.array([45.]), np.array([0.]),
                    np.array([0.]), np.array([1.]), np.array([0.]), shear, 1 - 0.5 / alpha)[0]
        return u.reshape(-1, 3)[:, (0, 2)].ravel()

    def plane_strain(alpha):
        # The far tails of the along-strike integral contribute O(1/length).
        return 2 * elastic(alpha, 4e7) - elastic(alpha, 2e7)

    # The elastic field is a linear combination of 1, alpha and 1/alpha.
    # Their Maxwell step responses follow eqs. 8–17 of doi:10.1111/j.1365-246X.2007.03283.x.
    alpha = np.array([0.5, alpha0, 0.95])
    basis = np.column_stack((np.ones_like(alpha), alpha, 1 / alpha))
    constant, linear, inverse = np.linalg.solve(basis, np.array([plane_strain(a) for a in alpha]))
    np.testing.assert_allclose(constant + 0.83 * linear + inverse / 0.83, plane_strain(0.83),
                               atol=3e-12, rtol=0)
    step_alpha = 1 + (alpha0 - 1) * np.exp(-times / tau_alpha)
    step_inverse = 1 + (1 / alpha0 - 1) * np.exp(-times / tau_inverse)
    field = constant + step_alpha[:, None] * linear + step_inverse[:, None] * inverse
    field = field.reshape(len(times), len(depth), len(x), 2)
    # The plane-strain surface field is independent of the elastic moduli.
    field[:, 0] = field[0, 0]
    return field


def report(times, depths, profiles, reference, name):
    assert np.isfinite(profiles).all() and np.isfinite(reference).all()
    observed = profiles[1:] - profiles[0]
    expected = reference[1:] - reference[0]
    for time, model, ref in zip(times[1:], observed, expected):
        for depth, a, b in zip((0, *depths), model, ref):
            norm = np.linalg.norm(b)
            error = f'{np.linalg.norm(a - b) / norm:.5%}' if norm else 'n/a'
            absolute = np.linalg.norm(a - b, axis=1).max()
            offset = np.linalg.norm(b, axis=1).max()
            print(f't={time:g} s depth={depth:g} m L2={error} '
                  f'{name} max={offset:.8g} m max difference={absolute:.8g} m')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('des', type=Path, help='DES output prefix')
    parser.add_argument('pylith', type=Path, nargs='?', help='PyLith domain HDF5 output')
    parser.add_argument('--halfspace', action='store_true',
                        help='compare homogeneous Maxwell runs with the half-space solution')
    args = parser.parse_args()
    if not args.halfspace and args.pylith is None:
        parser.error('supply PyLith output or use --halfspace')
    x = np.linspace(-30e3, 30e3, 241)
    depths = (20e3, 30e3)
    times, des = read_des_profiles(args.des, x, depths)
    pylith = read_pylith_profiles(args.pylith, times, x, depths) if args.pylith else None
    if args.halfspace:
        reference = maxwell_halfspace(times, x, depths)
        print('DES')
        report(times, depths, des, reference, 'half-space')
        if pylith is not None:
            print('PyLith')
            report(times, depths, pylith, reference, 'half-space')
    else:
        report(times, depths, des, pylith, 'PyLith')


if __name__ == '__main__':
    main()
