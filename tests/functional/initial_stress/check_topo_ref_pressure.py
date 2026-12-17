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

With bc.has_water_loading, the reference adds the water column above the surface, rho_w g w with
w = max(sea level - z_surf, 0), its cosine series attenuated by the same kernel. The 2D sea level
crosses the top on two slopes; the solver takes w at the top nodes and
interpolates it linearly between them, so the check does the same. The 3D sea level lies above
the whole top, so w is a plane too. A second 2D sea level lies below z = 0: only the top below
it carries water, measured from that sea level.

The Winkler support carries a reference column whose rock surface lies at z = 0. With the water
loading and the sea level above z = 0, the column carries that water too, so compensation_pressure
is rho0 g H + rho_w g (sea level); with the sea level below z = 0 the column is dry. A side wall
with a free normal is supported by the reference below the initial surface. A flat box with its
top at z = 0, under water, on the Winkler foundation and with supported side walls must then start
at rest: the water puts rho_w g (sea level) into its initial stress, and may not change its first
step. So must a box on a fixed bottom whose flat top lies 2 km below z = 0, with supported side
walls, as the same box with its top at z = 0 does: their support follows the top, not z = 0. A
restart reads that support from the checkpoint, so its frames match those of the continuous run.

A remesh moves the stress relative to the same reference, the water included. The water box starts
on its reference and remeshes at its first step, a step too short to move the stress; the remeshed
stress is then minus the reference of the new mesh, with the nearest-neighbor remap (elastic) and
with the SPR recovery (Maxwell, below the Deborah number of the blend).

mat.phase_change_pressure_option 1 reads ref_pressure() at the depth below the local surface, d,
and, with the water loading, the full weight of the water above that surface:
rho0 g d + rho_w g w. Metasediment under the water turns into schist where that pressure reaches
the boundary of the schist rule.
"""
import argparse
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'tests/functional'))
from Dynearthsol import Dynearthsol
from des_test_utils import compare_continuation, read_config, run_des

L = H = 1.0e4
RHO_G = 3000.0 * 10.0
# Top profile (x, z): above and below the datum. The 3D top is z = 0.1 (x - L/2).
TOP = {2: [(0.0, 0.0), (3000.0, 1000.0), (6000.0, -300.0), (L, 500.0)],
       3: [(0.0, -500.0), (L, 500.0)]}
# The water in the initial stress of the flat box, compensation_pressure, and the remeshed
# stress against the reference: round-off, 1e-9 of rho0 g H. The remeshed stress of the water box
# is measured within 1e-33 Pa in 2D, 3e-8 Pa (3D elastic) and 1.1e-3 Pa (3D Maxwell); with the dry
# reference in the remesh, off by 1.7 to 1.9 MPa in 2D and 0.7 to 0.8 MPa in 3D.
# The reference pressure against the exact series: the solver tabulates the series on a grid of 65
# points in x (2D) or 33 x 33 (3D), with 65 depth rows; measured against the exact series here, at
# most 1.5 m of rock in 2D and 0.8 m in 3D, both within 500 m of the surface, where the kernel
# itself moves the load by 70 to 690 m.
TOL_EXACT = 1.0e-9 * RHO_G * H
TOL_KERNEL = 3.0 * RHO_G
# The first step of the flat box under water. With the water left out of the initial stress and the
# supports, this water changes it by 3e-14 m/s in 2D and 1e-13 m/s in 3D; counted, by 3e-28 and
# 1e-27 m/s. The tolerance is 1e-6 of the former.
TOL_BALANCE = {2: 3e-20, 3: 1e-19}
# The box whose flat top lies DEEP below z = 0, on supported side walls, and the same box with its
# top at z = 0. Neither starts exactly at rest: their elements hold one stress each against a
# gravity load that varies with depth, so the first step moves them at 7e-14 m/s at most (2D and
# 3D, either box). With the support of a rock surface at z = 0 the deep box moves 7 to 16 times
# faster than the box at z = 0; with the support below the top, 0.66 to 1.0 times. The two boxes
# are meshed apart, so the check compares their speeds, not their fields.
DEEP = 2000.0
TOL_WALL_RATIO = 2.0
# Sea level (control.surf_base_level) of the water-loaded cases, and the water weight per depth.
SEA = {2: 400.0, 3: 1000.0}
RHO_W_G = 1030.0 * 10.0
# A wide 2D box whose rock rises 3 km while the water is 300 m deep: the water table is read at
# the depth below the rock surface, down to 12.8 km, deeper than H plus the deepest water. There
# the solver's water term is within 1.2 kPa of the exact series; a table that stopped at H plus
# the deepest water put those centroids off by 104 kPa. Near the surface the table is off by up
# to 67 kPa (400 m below the corner of the shoreline), within TOL_KERNEL.
WIDE_L = 4.0e4
WIDE_TOP = [(0.0, -300.0), (15000.0, -300.0), (25000.0, 3000.0), (WIDE_L, 3000.0)]
TOL_WIDE_DEEP = 1.0e4
# The metasediment -> schist rule of mat.phase_change_option 3 (Wei et al. 2004) reads pressure and
# temperature, not depth: at 783 K it converts at 0.151 GPa, about 5 km below the surface. The mesh does not move
# (has_moving_mesh = no), so the pressure the check computes at a marker is the solver's to round-off.
T_SCHIST = 783.0
P_SCHIST = 0.88e9 - (0.88e9 - 0.704e9) * (710.8 - (T_SCHIST - 273.0)) / (710.8 - 662.3)
TOL_PHASE = 1.0e-9 * P_SCHIST


def write_poly(path, ndims, top=None, L=L, bottom=-H):
    top = top or TOP[ndims]
    if ndims == 2:
        # Counterclockwise: the bottom, then the top from x = L back to x = 0.
        nodes = [(0.0, bottom), (L, bottom)] + top[::-1]
        n = len(nodes)
        flags = [16, 2] + [32] * (n - 3) + [1]
        lines = [f'{n} 2 0 0'] + [f'{i} {x:.17g} {z:.17g}' for i, (x, z) in enumerate(nodes)]
        lines += [f'{n} 1'] + [f'{i} {i} {(i + 1) % n} {flags[i]}' for i in range(n)]
        lines += ['0', '1', f'0 {L / 2:.17g} {-H / 2:.17g} 0 4e5']
    else:
        z0, z1 = top[0][1], top[-1][1]
        nodes = [(0, 0, bottom), (L, 0, bottom), (L, L, bottom), (0, L, bottom),
                 (L, 0, z1), (L, L, z1), (0, L, z0), (0, 0, z0)]
        facets = [(16, (0, 1, 2, 3)), (2, (1, 2, 5, 4)), (32, (4, 5, 6, 7)),
                  (1, (0, 3, 6, 7)), (4, (0, 1, 4, 7)), (8, (3, 2, 5, 6))]
        lines = ['8 3 0 0'] + [f'{i} {x:.17g} {y:.17g} {z:.17g}' for i, (x, y, z) in enumerate(nodes)]
        lines += ['6 1']
        for flag, f in facets:
            lines += [f'1 0 {flag}', '4 ' + ' '.join(map(str, f))]
        lines += ['0', '1', f'0 {L / 2:.17g} {L / 2:.17g} {-H / 2:.17g} 0 2e9']
    path.write_text('\n'.join(lines) + '\n', encoding='ascii')


def config(ndims, water, sea=None, box=False, L=L):
    cfg = read_config()
    cfg['sim'] = dict(modelname='topo', max_steps='1', output_step_interval='1',
                      has_marker_output='no', is_outputting_averaged_fields='no')
    cfg['mesh'] = dict(meshing_option='90', meshing_elem_shape='0', poly_filename='topo.poly',
                       xlength=f'{L:g}', ylength=f'{L:g}', zlength=f'{H:g}', resolution='1e3',
                       quality_check_step_interval='1000', remeshing_option='0')
    cfg['control'] = dict(gravity='10', fixed_dt='0', inertial_scaling='1e5',
                          surface_process_option='0', has_moving_mesh='no',
                          use_global_velocity_scaling='no', ref_pressure_option='0',
                          surf_base_level=f'{SEA[ndims] if sea is None else sea:g}')
    sides = ('x0', 'x1', 'y0', 'y1') if ndims == 3 else ('x0', 'x1')
    cfg['bc'] = dict(vbc_z0='1', vbc_val_z0='0', vbc_z1='0', has_winkler_foundation='no',
                     has_water_loading='yes' if water else 'no', sea_water_density='1030',
                     surface_temperature='273', mantle_temperature='273')
    for side in sides:
        cfg['bc'].update({'vbc_' + side: '1', 'vbc_val_' + side: '0'})
    if box:
        # A flat top at z = 0, the Winkler foundation below, and side walls with a free normal
        # (code 2), each supported by the reference below the initial surface.
        cfg['mesh'].update(meshing_option='1')
        del cfg['mesh']['poly_filename']
        cfg['bc'].update(vbc_z0='0', has_winkler_foundation='yes')
        for side in sides:
            cfg['bc']['vbc_' + side] = '2'
    cfg['ic'] = dict(weakzone_option='0', temperature_option='0')
    cfg['mat'] = dict(rheology_type='elastic', num_materials='1', rho0='[3000]', alpha='[0]',
                      bulk_modulus='[5e10]', shear_modulus='[3e10]')
    return cfg


def attenuated(xq, d, xs, zs, modes=2048):
    """h_eff(x, d) of the piecewise-linear profile (xs, zs): its cosine series on [0, L], L = xs[-1],
    each mode times exp(-k d). The coefficients integrate each linear piece z = c + s x exactly. The last of
    2048 modes decays by exp(-87) at the shallowest centroid (135 m deep), so the truncation is nil."""
    assert xs[0] == 0.0, 'the profile starts at x = 0'
    L = xs[-1]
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


def water_profile(x, flag, ndims, sea):
    """The water depth w at the points of a piecewise-linear profile in x, as the solver takes it."""
    if ndims == 3:
        xs, zs = np.array(TOP[3]).T
        assert np.all(zs < sea), 'the 3D fixture keeps the whole top under water'
        return xs, sea - zs
    top = np.flatnonzero(flag & 32)
    order = np.argsort(x[top, 0])
    xs, zs = x[top[order], 0], x[top[order], 1]
    return xs, np.maximum(sea - zs, 0.0)


def check(exe, out, ndims, label, water=False, sea=None):
    sea = SEA[ndims] if sea is None else sea
    folder = out/label
    folder.mkdir()
    write_poly(folder/'topo.poly', ndims)
    cfg = config(ndims, water, sea)
    cfg['sim'].update(has_derived_fields='yes', derived_fields='[reference-pressure]')
    run_des(exe, folder, 'topo', cfg, timeout=600)
    model = Dynearthsol(str(folder/'topo'))
    frame = model.frames[0]
    x = model.read_field(frame, 'coordinate')
    conn = model.read_field(frame, 'connectivity')
    ref = model.read_field(frame, 'reference pressure')
    flag = model.read_field(frame, 'bcflag')
    stress = model.read_field(frame, 'stress')

    centroid = x[conn].mean(axis=1)
    xc, zc = centroid[:, 0], centroid[:, ndims - 1]
    xs, zs = np.array(TOP[ndims]).T
    z_surf = np.interp(xc, xs, zs)
    expected = RHO_G * (attenuated(xc, z_surf - zc, xs, zs) - zc)
    tol = TOL_KERNEL
    # The fixture must tell the kernel from the full load at every depth (450 to 690 m of rock apart
    # here), and from the depth below z = 0, negative above it.
    for other, name in ((RHO_G * (z_surf - zc), 'the full load'), (-RHO_G * zc, 'the depth below z = 0')):
        if np.max(np.abs(expected - other)) < 20 * tol:
            raise AssertionError(f'{label}: the kernel barely differs from {name}; weak fixture')
    if water:
        xw, w = water_profile(x, flag, ndims, sea)
        columnar_load = RHO_W_G * np.interp(xc, xw, w)
        # At least 50 m of water somewhere (the fixtures hold 700 m, 200 m below the datum and
        # 1469 m in 3D at a centroid), and in 2D a dry stretch of top too (99 and 343 centroids).
        if np.max(columnar_load) < 50 * RHO_W_G or (ndims == 2 and np.min(columnar_load) > 0):
            raise AssertionError(f'{label}: the fixture lost its water column or its shoreline')
        load = RHO_W_G * attenuated(xc, z_surf - zc, xw, w)
        # The water load too must tell the kernel from columnar (21 tol apart with the sea level
        # below z = 0, 52 to 56 tol with the others).
        if np.max(np.abs(load - columnar_load)) < 10 * tol:
            raise AssertionError(f'{label}: the water kernel barely differs from columnar; weak fixture')
        expected = expected + load
    error = np.max(np.abs(ref - expected))
    if error > tol:
        worst = int(np.argmax(np.abs(ref - expected)))
        raise AssertionError(f'{label}: reference pressure off by {error:.6g} Pa (tolerance {tol:.3g}) '
                             f'at centroid {centroid[worst]}: {ref[worst]:.9g} vs {expected[worst]:.9g}')
    for d in range(ndims):
        if not np.array_equal(stress[:, d], -ref):
            raise AssertionError(f'{label}: initial stress[{d}] is not minus the reference pressure')
    with h5py.File(model.get_fn(frame), 'r') as f:
        compensation = float(np.ravel(f['compensation_pressure'][()])[0])
    expected_compensation = RHO_G * H + (RHO_W_G * max(sea, 0.0) if water else 0.0)
    if abs(compensation - expected_compensation) > TOL_EXACT:
        raise AssertionError(f'{label}: compensation_pressure {compensation:.9g}, '
                             f'expected {expected_compensation:.9g}')
    print(f'{ndims}D {label}: {len(ref)} elements, reference pressure within {error:.3g} Pa: PASS')


def first_step(exe, out, ndims, label, water):
    """The initial stress and the velocity after the first step of the flat box."""
    folder = out/label
    folder.mkdir()
    run_des(exe, folder, 'topo', config(ndims, water, SEA[ndims], box=True), timeout=600)
    model = Dynearthsol(str(folder/'topo'))
    with h5py.File(model.get_fn(model.frames[-1]), 'r') as f:
        if 'VTKHDF/grid/CellData/reference pressure' in f:
            raise AssertionError(f'{label}: a frame of the default holds the reference pressure')
    return model.read_field(model.frames[0], 'stress'), model.read_field(model.frames[-1], 'velocity')


def check_wide_water(exe, out):
    """The 2D water term alone, the reference pressure with water minus that without, against the
    attenuated series of w, in the wide box where the rock relief exceeds the water depth."""
    ref = {}
    for water in (False, True):
        folder = out/('wide-water' if water else 'wide-dry')
        folder.mkdir()
        write_poly(folder/'topo.poly', 2, WIDE_TOP, WIDE_L)
        cfg = config(2, water, 0.0, L=WIDE_L)
        cfg['sim'].update(has_derived_fields='yes', derived_fields='[reference-pressure]')
        run_des(exe, folder, 'topo', cfg, timeout=600)
        model = Dynearthsol(str(folder/'topo'))
        frame = model.frames[0]
        ref[water] = model.read_field(frame, 'reference pressure')
    x = model.read_field(frame, 'coordinate')
    centroid = x[model.read_field(frame, 'connectivity')].mean(axis=1)
    xc, zc = centroid[:, 0], centroid[:, 1]
    xs, zs = np.array(WIDE_TOP).T
    d = np.interp(xc, xs, zs) - zc
    xw, w = water_profile(x, model.read_field(frame, 'bcflag'), 2, 0.0)
    deep = d > H + w.max()
    if not np.any(deep):
        raise AssertionError('wide water: no centroid below H plus the deepest water; weak fixture')
    error = np.abs(ref[True] - ref[False] - RHO_W_G * attenuated(xc, d, xw, w))
    if np.max(error[deep]) > TOL_WIDE_DEEP or np.max(error) > TOL_KERNEL:
        raise AssertionError(f'wide water: the water term is off by {np.max(error[deep]):.6g} Pa below '
                             f'H plus the deepest water (tolerance {TOL_WIDE_DEEP:.3g}), by '
                             f'{np.max(error):.6g} Pa anywhere (tolerance {TOL_KERNEL:.3g})')
    print(f'2D wide water: {len(xc)} elements, water term within {np.max(error[deep]):.3g} Pa at '
          f'the {np.sum(deep)} deepest, {np.max(error):.3g} Pa anywhere: PASS')


def check_phase_change(exe, out, ndims):
    """mat.phase_change_pressure_option 1 under water: metasediment turns into schist where the
    pressure reaches P_SCHIST. The pressure is ref_pressure() at the marker's depth below the local
    surface, d = z_surf - z, and the water above that surface too, in full as the depth is
    columnar: rho0 g d + rho_w g max(sea level - z_surf, 0)."""
    label = 'phase-change'
    folder = out/label
    folder.mkdir()
    write_poly(folder/'topo.poly', ndims)
    cfg = config(ndims, True)
    # phase_changes() runs on every tenth step.
    cfg['sim'].update(max_steps='10', has_marker_output='yes')
    # The markers that only the water carries over the boundary lie in a band about 7e5 m^2 wide in
    # 2D (0.34 m of rock per m of water, times the integral of w over x): about 30 markers at 12 per
    # element, 27 on one host. The placement is random (rand()), so 2D takes 48 per element: about
    # 110 expected (126 on one host), far above the guard of 20 below on any host. 3D: 385 at 12.
    cfg['markers'] = {'markers_per_element': '48' if ndims == 2 else '12'}
    cfg['bc'].update(surface_temperature=f'{T_SCHIST:g}', mantle_temperature=f'{T_SCHIST:g}')
    # Every marker starts as metasediment (material 0). The rest of the sediment chain and the
    # mantle take their own indices, as the rule check asks.
    cfg['mat'].update(num_materials='5', phase_change_option='3', phase_change_pressure_option='1',
                      has_serpentinization='no', has_eclogitization='no',
                      has_sediment_metamorphism='yes', mattype_metasediment='0', mattype_schist='1',
                      mattype_sediment='2', mattype_sediment_rock='3', mattype_mantle='4')
    run_des(exe, folder, 'topo', cfg, timeout=600)
    model = Dynearthsol(str(folder/'topo'))

    def markers(frame, name):
        return model.read_field(frame, name)[np.argsort(model.read_field(frame, 'markerset.id'))]
    kinds = [markers(f, 'markerset.mattype') for f in model.frames]
    changed = [k for k in range(1, len(kinds)) if not np.array_equal(kinds[k], kinds[k - 1])]
    if len(changed) != 1 or np.any(kinds[0] != 0):
        raise AssertionError(f'{label}: the markers must all start as metasediment and convert in one step')
    converted = kinds[changed[0]] == 1
    if np.any(kinds[changed[0]][~converted] != 0):
        raise AssertionError(f'{label}: only metasediment may convert, and only to schist')
    # The markers where the rule ran: phase_changes() comes before the step moves the mesh.
    xm = markers(model.frames[changed[0] - 1], 'markerset.coord')
    xs, zs = np.array(TOP[ndims]).T
    z_surf = np.interp(xm[:, 0], xs, zs)
    rock = RHO_G * np.maximum(z_surf - xm[:, ndims - 1], 0.0)
    water = RHO_W_G * np.maximum(SEA[ndims] - z_surf, 0.0)
    pressure = rock + water
    near = np.abs(pressure - P_SCHIST) < TOL_PHASE
    wrong = (converted != (pressure >= P_SCHIST)) & ~near
    if np.any(wrong):
        worst = np.flatnonzero(wrong)[0]
        raise AssertionError(f'{label}: {np.sum(wrong)} of {len(xm)} markers convert against the pressure '
                             f'with the water, e.g. at {xm[worst]}: '
                             f'{pressure[worst]:.6g} Pa against {P_SCHIST:.6g} Pa')
    # Markers that the water alone carries over the boundary, by more than TOL_PHASE each side.
    decides = (rock < P_SCHIST - TOL_PHASE) & (rock + water >= P_SCHIST + TOL_PHASE)
    if np.sum(decides) < 20:
        raise AssertionError(f'{label}: only {np.sum(decides)} markers where the water decides; weak fixture')
    print(f'{ndims}D {label}: {np.sum(converted)} of {len(xm)} markers convert; the water decides for '
          f'{np.sum(decides)}, which do; {np.sum(near)} within '
          f'{TOL_PHASE:.3g} Pa: PASS')


def check_balance(exe, out, ndims):
    stress_dry, dry = first_step(exe, out, ndims, 'balance-dry', False)
    stress_water, water = first_step(exe, out, ndims, 'balance-water', True)
    # The water is in the initial stress, uniform under the flat top, so the step below tests
    # that the water load on the top and the supports cancel it.
    weight = np.max(np.abs(stress_water[:, :ndims] - stress_dry[:, :ndims] + RHO_W_G * SEA[ndims]))
    if weight > TOL_EXACT:
        raise AssertionError(f'{ndims}D balance: the initial stress is off the water above the top by '
                             f'{weight:.6g} Pa')
    counted = np.max(np.abs(water - dry))
    if counted > TOL_BALANCE[ndims]:
        raise AssertionError(f'{ndims}D balance: the water changes the first step by {counted:.3g} m/s '
                             f'(tolerance {TOL_BALANCE[ndims]:.3g})')
    print(f'{ndims}D balance: the water is in the initial stress and changes the first step by '
          f'{counted:.3g} m/s: PASS')


def free_side_walls(cfg, ndims):
    """Side walls with a free normal (code 2), each carrying its support."""
    for side in ('x0', 'x1', 'y0', 'y1') if ndims == 3 else ('x0', 'x1'):
        cfg['bc']['vbc_' + side] = '2'


def first_step_box(exe, out, ndims, label, top, water):
    """The velocity after the first step of a flat box from top down to top - (H - DEEP), on a fixed
    bottom and supported side walls; under water, the sea level lies DEEP above the top."""
    folder = out/label
    folder.mkdir()
    write_poly(folder/'topo.poly', ndims, [(0.0, top), (L, top)], bottom=top - (H - DEEP))
    cfg = config(ndims, water, top + DEEP)
    free_side_walls(cfg, ndims)
    run_des(exe, folder, 'topo', cfg, timeout=600)
    model = Dynearthsol(str(folder/'topo'))
    return model.read_field(model.frames[-1], 'velocity')


def check_side_walls(exe, out, ndims):
    deep = first_step_box(exe, out, ndims, 'walls-deep', -DEEP, False)
    datum = first_step_box(exe, out, ndims, 'walls-datum', 0.0, False)
    ratio = np.max(np.abs(deep)) / np.max(np.abs(datum))
    if ratio > TOL_WALL_RATIO:
        raise AssertionError(f'{ndims}D side walls: the box {DEEP:g} m deep moves {ratio:.3g} times '
                             f'faster than at z = 0 (tolerance {TOL_WALL_RATIO:g}): its walls are off its top')
    # Water from z = 0 down to the top: on the same mesh, the water in the initial stress and on the
    # top and the walls must cancel, as in check_balance.
    water = first_step_box(exe, out, ndims, 'walls-deep-water', -DEEP, True)
    counted = np.max(np.abs(water - deep))
    if counted > TOL_BALANCE[ndims]:
        raise AssertionError(f'{ndims}D side walls: the water changes the first step of the deep box by '
                             f'{counted:.3g} m/s (tolerance {TOL_BALANCE[ndims]:.3g})')
    print(f'{ndims}D side walls: the deep box moves {ratio:.3g} times as fast as at z = 0; the water '
          f'changes its first step by {counted:.3g} m/s: PASS')


def check_side_wall_restart(exe, out, ndims):
    """A restart from frame 2 of the relief box under water, on supported side walls and a moving
    mesh: its frames 3 and 4 match the continuous run's in every array."""
    folder = out/'side-wall-restart'
    folder.mkdir()
    write_poly(folder/'topo.poly', ndims)
    cfg = config(ndims, True)
    free_side_walls(cfg, ndims)
    cfg['sim'].update(max_steps='4', has_marker_output='yes')
    cfg['control'].update(has_moving_mesh='yes')
    run_des(exe, folder, 'topo', cfg, timeout=600)
    cfg['sim'].update(modelname='resumed', is_restarting='yes', restarting_from_modelname='topo',
                      restarting_from_frame='2')
    run_des(exe, folder, 'resumed', cfg, timeout=600)
    payloads = compare_continuation(folder, 'topo', Dynearthsol(str(folder/'resumed')))
    print(f'{ndims}D side-wall restart: {payloads} payloads of frames 3 and 4 match: PASS')


def check_remesh(exe, out, ndims, rheology):
    label = f'remesh-{rheology}'
    folder = out/label
    folder.mkdir()
    write_poly(folder/'topo.poly', ndims)
    cfg = config(ndims, True)
    cfg['sim'].update(has_derived_fields='yes', derived_fields='[reference-pressure]',
                      has_output_during_remeshing='yes')
    # Every element is below quality 0.99, so the box remeshes at step 1, after a step of 1 s
    # that leaves the stress where it started.
    cfg['mesh'].update(quality_check_step_interval='1', min_quality='0.99')
    cfg['control'].update(has_moving_mesh='yes', fixed_dt='1')
    if rheology == 'maxwell':
        # The SPR recovery alone: a Maxwell time of 0.33 s against the 1 s since the start puts the
        # Deborah number below mesh.remesh_deborah_min (1, set here so the arm keeps it). The stress
        # is isotropic, so the Maxwell relaxation leaves it.
        cfg['mat'].update(rheology_type='maxwell', min_viscosity='1e10', max_viscosity='1e10')
        cfg['mesh'].update(remesh_deborah_min='1', remesh_deborah_max='100')
    run_des(exe, folder, 'topo', cfg, timeout=600)
    model = Dynearthsol(str(folder/'topo'))
    before, after = model.frames[-2], model.frames[-1]
    if (model.read_field(before, 'connectivity').shape == model.read_field(after, 'connectivity').shape
            and np.array_equal(model.read_field(before, 'coordinate'), model.read_field(after, 'coordinate'))):
        raise AssertionError(f'{ndims}D {label}: the box did not remesh')
    off = {}
    for name, frame in (('before', before), ('after', after)):
        stress = model.read_field(frame, 'stress')
        ref = model.read_field(frame, 'reference pressure')
        off[name] = max(np.max(np.abs(stress[:, :ndims] + ref[:, None])), np.max(np.abs(stress[:, ndims:])))
    if off['before'] > TOL_EXACT:
        raise AssertionError(f'{ndims}D {label}: the stress moved off its reference before the remesh, '
                             f'by {off["before"]:.6g} Pa')
    if off['after'] > TOL_EXACT:
        raise AssertionError(f'{ndims}D {label}: the remeshed stress is off the reference of the new mesh '
                             f'by {off["after"]:.6g} Pa')
    print(f'{ndims}D {label}: the remeshed stress is within {off["after"]:.3g} Pa of the reference: PASS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='des-topo-ref-') as temp:
        out = Path(temp)
        check(args.exe, out, args.ndims, 'attenuated')
        check(args.exe, out, args.ndims, 'attenuated-water', water=True)
        if args.ndims == 2:
            check(args.exe, out, args.ndims, 'attenuated-water-below-datum', water=True, sea=-100.0)
            check_wide_water(args.exe, out)
        check_balance(args.exe, out, args.ndims)
        check_side_walls(args.exe, out, args.ndims)
        check_side_wall_restart(args.exe, out, args.ndims)
        for rheology in ('elastic', 'maxwell'):
            check_remesh(args.exe, out, args.ndims, rheology)
        check_phase_change(args.exe, out, args.ndims)


if __name__ == '__main__':
    main()
