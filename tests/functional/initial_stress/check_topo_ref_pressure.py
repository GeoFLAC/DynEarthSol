#!/usr/bin/env python3
"""Check the reference pressure and the initial stress under a non-flat initial surface.

A box whose top rises above and dips below z = 0 starts from a lithostat (ref_pressure_option
0, rho0 * g * depth). In frame 0 (with the derived field reference-pressure; a frame of the
default holds no "reference pressure"), "reference pressure" is rho0 * g * (h_eff - z_c) at each
centroid, where h_eff is the cosine series of the top profile
a_0/2 + sum_m a_m exp(-k_m d) cos(k_m x), k_m = pi m / L, at the depth d below the local surface:
the elastic half-space kernel, computed here from the profile itself. The initial stress is minus
the reference pressure on the diagonal. The 2D top is a piecewise-linear profile; the 3D top is a
plane sloping in x, so z_surf is exact on the rasterized grid and the attenuated load has only
the x modes.
"""
import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'tests/functional'))
from Dynearthsol import Dynearthsol
from des_test_utils import read_config, run_des

L = H = 1.0e4
RHO_G = 3000.0 * 10.0
# Top profile (x, z): above and below the datum. The 3D top is z = 0.1 (x - L/2).
TOP = {2: [(0.0, 0.0), (3000.0, 1000.0), (6000.0, -300.0), (L, 500.0)],
       3: [(0.0, -500.0), (L, 500.0)]}
# The solver tabulates the series on a grid of 65 points in x (2D) or 33 x 33 (3D), with 65
# depth rows; measured against the exact series here, at most 1.5 m of rock in 2D and 0.8 m in
# 3D, both within 500 m of the surface, where the kernel itself moves the load by 70 to 690 m.
TOL_KERNEL = 3.0 * RHO_G


def write_poly(path, ndims):
    top = TOP[ndims]
    if ndims == 2:
        # Counterclockwise: the bottom, then the top from x = L back to x = 0.
        nodes = [(0.0, -H), (L, -H)] + top[::-1]
        n = len(nodes)
        flags = [16, 2] + [32] * (n - 3) + [1]
        lines = [f'{n} 2 0 0'] + [f'{i} {x:.17g} {z:.17g}' for i, (x, z) in enumerate(nodes)]
        lines += [f'{n} 1'] + [f'{i} {i} {(i + 1) % n} {flags[i]}' for i in range(n)]
        lines += ['0', '1', f'0 {L / 2:.17g} {-H / 2:.17g} 0 4e5']
    else:
        z0, z1 = top[0][1], top[-1][1]
        nodes = [(0, 0, -H), (L, 0, -H), (L, L, -H), (0, L, -H),
                 (L, 0, z1), (L, L, z1), (0, L, z0), (0, 0, z0)]
        facets = [(16, (0, 1, 2, 3)), (2, (1, 2, 5, 4)), (32, (4, 5, 6, 7)),
                  (1, (0, 3, 6, 7)), (4, (0, 1, 4, 7)), (8, (3, 2, 5, 6))]
        lines = ['8 3 0 0'] + [f'{i} {x:.17g} {y:.17g} {z:.17g}' for i, (x, y, z) in enumerate(nodes)]
        lines += ['6 1']
        for flag, f in facets:
            lines += [f'1 0 {flag}', '4 ' + ' '.join(map(str, f))]
        lines += ['0', '1', f'0 {L / 2:.17g} {L / 2:.17g} {-H / 2:.17g} 0 2e9']
    path.write_text('\n'.join(lines) + '\n', encoding='ascii')


def config(ndims):
    cfg = read_config()
    cfg['sim'] = dict(modelname='topo', max_steps='1', output_step_interval='1',
                      has_marker_output='no', is_outputting_averaged_fields='no')
    cfg['mesh'] = dict(meshing_option='90', meshing_elem_shape='0', poly_filename='topo.poly',
                       xlength=f'{L:g}', ylength=f'{L:g}', zlength=f'{H:g}', resolution='1e3',
                       quality_check_step_interval='1000', remeshing_option='0')
    cfg['control'] = dict(gravity='10', fixed_dt='0', inertial_scaling='1e5',
                          surface_process_option='0', has_moving_mesh='no',
                          use_global_velocity_scaling='no', ref_pressure_option='0')
    sides = ('x0', 'x1', 'y0', 'y1') if ndims == 3 else ('x0', 'x1')
    cfg['bc'] = dict(vbc_z0='1', vbc_val_z0='0', vbc_z1='0', has_winkler_foundation='no',
                     has_water_loading='no', surface_temperature='273', mantle_temperature='273')
    for side in sides:
        cfg['bc'].update({'vbc_' + side: '1', 'vbc_val_' + side: '0'})
    cfg['ic'] = dict(weakzone_option='0', temperature_option='0')
    cfg['mat'] = dict(rheology_type='elastic', num_materials='1', rho0='[3000]', alpha='[0]',
                      bulk_modulus='[5e10]', shear_modulus='[3e10]')
    return cfg


def attenuated_surface(xq, d, ndims, modes=2048):
    """h_eff(x, d) of the top profile: its cosine series on [0, L], each mode times exp(-k d).
    The coefficients integrate each linear piece z = c + s x exactly. The last of 2048 modes
    decays by exp(-87) at the shallowest centroid (135 m deep), so the truncation is nil."""
    xs, zs = np.array(TOP[ndims]).T
    k = np.pi * np.arange(1, modes) / L
    a = np.zeros(modes)
    for xa, xb, za, zb in zip(xs[:-1], xs[1:], zs[:-1], zs[1:]):
        s = (zb - za) / (xb - xa)
        c = za - s * xa
        a[0] += (c + 0.5 * s * (xa + xb)) * (xb - xa)
        # int (c + s x) cos(k x) dx = (c + s x) sin(k x) / k + s cos(k x) / k^2
        a[1:] += ((zb * np.sin(k * xb) - za * np.sin(k * xa)) / k
                  + s * (np.cos(k * xb) - np.cos(k * xa)) / k**2)
    a *= 2.0 / L
    a[0] *= 0.5
    k = np.concatenate(([0.0], k))
    return np.sum(a[:, None] * np.exp(-np.outer(k, d)) * np.cos(np.outer(k, xq)), axis=0)


def check(exe, out, ndims, label):
    folder = out/label
    folder.mkdir()
    write_poly(folder/'topo.poly', ndims)
    cfg = config(ndims)
    cfg['sim'].update(has_derived_fields='yes', derived_fields='[reference-pressure]')
    run_des(exe, folder, 'topo', cfg, timeout=600)
    model = Dynearthsol(str(folder/'topo'))
    frame = model.frames[0]
    x = model.read_field(frame, 'coordinate')
    conn = model.read_field(frame, 'connectivity')
    ref = model.read_field(frame, 'reference pressure')
    stress = model.read_field(frame, 'stress')

    centroid = x[conn].mean(axis=1)
    xc, zc = centroid[:, 0], centroid[:, ndims - 1]
    xs, zs = np.array(TOP[ndims]).T
    z_surf = np.interp(xc, xs, zs)
    expected = RHO_G * (attenuated_surface(xc, z_surf - zc, ndims) - zc)
    tol = TOL_KERNEL
    # The fixture must tell the kernel from the full load at every depth (450 to 690 m of rock apart
    # here), and from the depth below z = 0, negative above it.
    for other, name in ((RHO_G * (z_surf - zc), 'the full load'), (-RHO_G * zc, 'the depth below z = 0')):
        if np.max(np.abs(expected - other)) < 20 * tol:
            raise AssertionError(f'{label}: the kernel barely differs from {name}; weak fixture')
    error = np.max(np.abs(ref - expected))
    if error > tol:
        worst = int(np.argmax(np.abs(ref - expected)))
        raise AssertionError(f'{label}: reference pressure off by {error:.6g} Pa (tolerance {tol:.3g}) '
                             f'at centroid {centroid[worst]}: {ref[worst]:.9g} vs {expected[worst]:.9g}')
    for d in range(ndims):
        if not np.array_equal(stress[:, d], -ref):
            raise AssertionError(f'{label}: initial stress[{d}] is not minus the reference pressure')
    print(f'{ndims}D {label}: {len(ref)} elements, reference pressure within {error:.3g} Pa: PASS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='des-topo-ref-') as temp:
        out = Path(temp)
        check(args.exe, out, args.ndims, 'attenuated')


if __name__ == '__main__':
    main()
