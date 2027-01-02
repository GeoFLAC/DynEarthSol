#!/usr/bin/env python3
"""Check the plane of weakness (mat.weak_plane_mattypes) against the strength of Jaeger (1960).

Tension is positive in DES; the formulas here use compression positive. The plane dips at beta
from x; theta = 90 - beta is the angle between its normal and sigma_1 along x.

1. A material point (weak_plane_driver.cxx, with the return of weak_plane.hpp) under unconfined
   plane-strain compression along x reaches 2 c_w / ((1 - tan(phi_w) cot(theta)) sin(2 theta))
   where the plane slips (theta > phi_w), with or without dilation, and opens at
   weak_plane_max_tension when stretched along its normal. Single returns from stresses beyond
   both surfaces, with shear and tension at once, end on the surfaces: at the corner
   (T, c - T tan(phi_w)) where the plane both slips and opens.
2. DES shortens a box without gravity along x, between free-slip walls, with a free top. Where the
   plane cannot slip (beta 0 and 90) the load is the strength of the rock,
   2 c sqrt((1 + sin phi) / (1 - sin phi)). Where it slips, the load falls below 70 % of that. The
   walls keep the box from shearing as the point does, so its stress is not uniform and its mean
   is not the point's strength (0.96 to 1.4 of it here); item 1 checks that strength. The return
   leaves each element on the plane's surface; the pressure of the mixed stress
   (control.is_using_mixed_stress) moves it off by up to 2 % of the load (0.00005 MPa without it).
   The planes turn with the rock, by a few degrees here, where the bands slip. Frames hold the
   plane's share of the plastic strain, 'weak plane plastic strain': zero where the plane cannot
   slip, though the rock yields, and elsewhere above zero and at most the plastic strain. It stays
   at most the plastic strain where rock enters the mesh: at a bottom restored every step, at a
   side that remeshing option 13 rebuilds for inflow, with the overlap remap of plastic strain, and
   where a restart seeds a new weak zone.
3. The planes turn with the rock: without a remesh, each element's normal is F^-T N, normalized,
   with F from the element's start (coord0) and present corners and N from mat.ti_axis. A restart
   from the middle frame gives the same normal and stress, bit for bit, and warns where a restart
   changes mat.ti_axis (the normals stay) or drops the plane; through remeshes the normal
   stays a unit vector. Two materials with planes 45 degrees apart keep their own planes
   through remeshes: a remesh averages the planes of the old elements of the same material only.
   In 2D, a thin layer with a plane at 30 degrees, shortened by about 12 % with 30 remeshes,
   turns its plane by up to 24 degrees; at the edge of the layer a new element that no old one of
   its material overlaps takes the nearest plane of that material, so the median angle between
   the planes of neighbouring layer elements stays below 1.5 degrees (0.9 to 1.0 here; 2.6 to 3.1
   when such an element restarts from mat.ti_axis).
4. A box stretched along the normal of a vertical plane opens at weak_plane_max_tension.
5. A plane in one material of two leaves the other intact.
   With elasto-visco-plastic rock that keeps its viscous stress, the shear heating has the work of
   the slip on the plane. At a steady load, the heat of a frame was 0.85 to 1.2 of the stress
   power, sigma : D summed over the elements, as the slip comes and goes, and the check allows 0.7
   to 1.3; without that work it was 0.16.
6. Pore pressure q (hydraulic diffusion) acts on the plane through its effective normal stress
   sn + q. With a uniform, constant q = 1 MPa, the box is bit for bit the dry box whose strengths
   are shifted by hand: the plane's cohesion by -q tan(phi_w) and its tensile strength by -q, the
   rock's cohesion by -q (N - 1) / (2 sqrt(N)) and its tension cut-off by -q. Stretched undrained,
   the plane opens where sn + q reaches weak_plane_max_tension, and its opening lowers q.
7. Bad input stops with exit 11.
"""
import argparse
from collections import namedtuple
import os
from pathlib import Path
import shlex
import subprocess

import h5py
import numpy as np

COHESION, FRICTION = 20e6, 30            # of the rock
PLANE_COHESION, PLANE_FRICTION = 5e6, 20
PLANE_TENSION = 2e6
LENGTH, HEIGHT, WIDTH = 10e3, 5e3, 4e3
SPEED = 1e-9
CFG = """[sim]
modelname = wp
max_steps = {steps}
output_step_interval = {steps}
has_output_during_remeshing = no
is_outputting_averaged_fields = no
[mesh]
meshing_option = 1
xlength = {length}
ylength = {width}
zlength = {height}
resolution = {resolution}
min_quality = 0.01
quality_check_step_interval = 1000000
[control]
surface_process_option = 0
gravity = 0
inertial_scaling = 1e5
[bc]
vbc_x0 = 1
vbc_val_x0 = {push}
vbc_x1 = 1
vbc_val_x1 = 0
vbc_y0 = 1
vbc_y1 = 1
vbc_z0 = 1
vbc_val_z0 = 0
has_winkler_foundation = no
has_water_loading = no
surface_temperature = 273
mantle_temperature = 273
[ic]
weakzone_option = 0
{layers}
[mat]
rheology_type = elasto-plastic
is_plane_strain = yes
num_materials = {nmat}
rho0 = [2700]
alpha = [0]
bulk_modulus = [50e9]
shear_modulus = [30e9]
pls0 = [0]
pls1 = [0.1]
cohesion0 = [{cohesion}]
cohesion1 = [{cohesion}]
friction_angle0 = [{friction}]
friction_angle1 = [{friction}]
dilation_angle0 = [0]
dilation_angle1 = [0]
max_tension = 1e9
ti_axis = [{nx}, 0, {nz}]
weak_plane_mattypes = [{planes}]
weak_plane_cohesion0 = [{plane_cohesion}]
weak_plane_cohesion1 = [{plane_cohesion}]
weak_plane_friction_angle0 = [{plane_friction}]
weak_plane_friction_angle1 = [{plane_friction}]
weak_plane_max_tension = [{plane_tension}]
{extra}
"""


def is_3d(exe):
    """Whether exe is a 3D DES: its name before a backend suffix such as .gpu or .mpi ends in 3d."""
    return exe.name.split('.')[0].endswith('3d')


def run(exe, folder, beta, push=SPEED, shortening=0.004, planes='0', nmat=1, layers='', extra='', replace=(),
        check=True, restart=False):
    """Run the box with the plane at beta degrees from x; return the exit code, which check requires to be 0."""
    folder.mkdir(parents=True, exist_ok=True)
    resolution = 1e3 if not is_3d(exe) else 1.25e3
    steps = int(shortening * LENGTH / SPEED / (resolution / (2 * 1e5 * SPEED)))
    b = np.radians(beta)
    text = CFG.format(steps=steps, length=LENGTH, width=WIDTH, height=HEIGHT, resolution=resolution, push=push,
                      nmat=nmat, layers=layers, cohesion=COHESION, friction=FRICTION,
                      nx=-np.sin(b), nz=np.cos(b), planes=planes, plane_cohesion=PLANE_COHESION,
                      plane_friction=PLANE_FRICTION, plane_tension=PLANE_TENSION, extra=extra)
    for old, new in replace:
        old, new = old.format(s=steps, h=steps//2), new.format(s=steps, h=steps//2)
        assert old in text, old
        text = text.replace(old, new)
    if restart:
        text = text.replace('[sim]\n', '[sim]\nis_restarting = yes\nrestarting_from_modelname = wp\nrestarting_from_frame = 1\n', 1)
        text = text.replace('modelname = wp\nmax_steps', 'modelname = wpr\nmax_steps', 1)
    (folder/'wp.cfg').write_text(text)
    # One thread: the meshes are small, and the tests of run_tests.py run side by side.
    done = subprocess.run([str(exe), 'wp.cfg'], cwd=folder, capture_output=True, text=True,
                          env=dict(os.environ, OMP_NUM_THREADS='1'))
    (folder/'wp.log').write_text(done.stdout + done.stderr)
    assert not check or done.returncode == 0, folder/'wp.log'
    return done.returncode


# The last frame of a run: the volume means of sigma_xx and sigma_zz, and per element the stress,
# the normal of the plane, sigma_xx, the volume and the centre.
Box = namedtuple('Box', 'sxx szz stress normal element_sxx volume centre')


def box(folder):
    x, conn, s, normal = read_frame(max(folder.glob('wp.save.*.vtkhdf')), 'coordinate', 'connectivity', 'stress',
                                    'weak plane normal')
    corners = x[conn]
    if x.shape[1] == 2:
        a, b = corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0]
        volume = 0.5*np.abs(a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0])
        sxx, szz = s[:, 0], s[:, 1]
    else:
        volume = np.abs(np.einsum('ij,ij->i', corners[:, 1]-corners[:, 0],
                                  np.cross(corners[:, 2]-corners[:, 0], corners[:, 3]-corners[:, 0])))/6
        sxx, szz = s[:, 0], s[:, 2]
    return Box(np.average(sxx, weights=volume), np.average(szz, weights=volume), s, normal, sxx, volume,
               corners.mean(axis=1))


def read_frame(path, *names):
    with h5py.File(path, 'r') as f:
        return [f[name][:] for name in names]


def check_kinematics(folder, beta, three_d):
    """The largest angle (degree) between each element's normal and F^-T N."""
    x, x0, conn, normal = read_frame(max(folder.glob('wp.save.*.vtkhdf')), 'coordinate', 'coord0', 'connectivity',
                                     'weak plane normal')
    start, now = x0[conn], x[conn]
    dX = np.transpose(start[:, 1:] - start[:, :1], (0, 2, 1))     # columns: edges of the element
    dx = np.transpose(now[:, 1:] - now[:, :1], (0, 2, 1))
    F = dx @ np.linalg.inv(dX)
    n0 = initial_normal(beta, three_d)
    expected = np.einsum('kji,j->ki', np.linalg.inv(F), n0)         # F^-T N
    expected /= np.linalg.norm(expected, axis=1)[:, None]
    return np.degrees(np.arccos(np.minimum(1, np.abs(np.einsum('ki,ki->k', expected, normal))))).max()


def jaeger(beta):
    """Unconfined strength (compression positive) with the plane dipping beta degrees from sigma_1.
    Jaeger's angle is that of the plane's normal, theta = 90 - beta; the plane slips where theta > phi_w."""
    rock = 2*COHESION*np.sqrt((1+np.sin(np.radians(FRICTION)))/(1-np.sin(np.radians(FRICTION))))
    theta = 90 - beta
    if theta <= PLANE_FRICTION or theta >= 90:
        return rock
    q, t = np.radians(theta), np.tan(np.radians(PLANE_FRICTION))
    return min(rock, 2*PLANE_COHESION/((1 - t/np.tan(q))*np.sin(2*q)))


def driver(output):
    exe = output/'weak_plane_driver'
    output.mkdir(parents=True, exist_ok=True)
    root = Path(__file__).resolve().parents[2]
    subprocess.run([*shlex.split(os.environ.get('CXX', 'g++')), '-std=c++17', '-O2', '-I'+str(root),
                    str(Path(__file__).with_name('weak_plane_driver.cxx')), '-o', str(exe)], check=True)
    return exe


def point(exe, beta, strain, dilation=0):
    arguments = [beta, PLANE_COHESION, PLANE_FRICTION, dilation, PLANE_TENSION, 50e9, 30e9, strain, 400]
    return float(subprocess.run([str(exe), *map(str, arguments)], capture_output=True, text=True,
                                check=True).stdout)


def returned(exe, sn, tau, dilation):
    """sn and tau after one return from sn and tau (tension positive)."""
    arguments = ['return', PLANE_COHESION, PLANE_FRICTION, dilation, PLANE_TENSION, 50e9, 30e9, sn, tau]
    return np.array(subprocess.run([str(exe), *map(str, arguments)], capture_output=True, text=True,
                                   check=True).stdout.split(), float)


def initial_normal(beta, three_d):
    b = np.radians(beta)
    return np.array([-np.sin(b), 0, np.cos(b)]) if three_d else np.array([-np.sin(b), np.cos(b)])


def plane_excess(s, normal, three_d):
    """Largest f_s and f_t over the elements, in Pa, on each element's plane: its normal turns
    with the rock (update_weak_plane_normal)."""
    n = normal if three_d else np.stack([normal[:, 0], np.zeros(len(normal)), normal[:, 1]], 1)
    if three_d:
        full = np.stack([np.stack([s[:, 0], s[:, 3], s[:, 4]], -1), np.stack([s[:, 3], s[:, 1], s[:, 5]], -1),
                         np.stack([s[:, 4], s[:, 5], s[:, 2]], -1)], 1)
    else:
        zero = np.zeros(len(s))
        full = np.stack([np.stack([s[:, 0], zero, s[:, 2]], -1), np.stack([zero, zero, zero], -1),
                         np.stack([s[:, 2], zero, s[:, 1]], -1)], 1)
    traction = np.einsum('kij,kj->ki', full, n)
    sn = np.einsum('ki,ki->k', traction, n)
    tau = np.linalg.norm(traction - sn[:, None]*n, axis=1)
    return (tau + sn*np.tan(np.radians(PLANE_FRICTION)) - PLANE_COHESION).max(), (sn - PLANE_TENSION).max()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, out = args.exe.resolve(), args.output.resolve()
    three_d = is_3d(exe)

    if not three_d:
        point_exe = driver(out/'point')
        print('material point: beta  strength/exact')
        for beta in (15, 30, 45, 60):
            for dilation in (0, 10):
                strength = -point(point_exe, beta, -0.004, dilation)
                print(f'  {beta:4d} (dilation {dilation:2d})  {strength/jaeger(beta):.9f}')
                assert abs(strength/jaeger(beta) - 1) < 1e-6, (beta, strength)
        assert point(point_exe, 80, -0.004) < -5*jaeger(45)          # theta below phi_w: no slip
        tension = point(point_exe, 90, 0.001)
        print(f'  opening: {tension/PLANE_TENSION:.9f} of weak_plane_max_tension')
        assert abs(tension/PLANE_TENSION - 1) < 1e-9
        corner = PLANE_COHESION - PLANE_TENSION*np.tan(np.radians(PLANE_FRICTION))
        for sn, tau, dilation, expected in ((3e6, 5.5e6, 0, (PLANE_TENSION, corner)),   # opens and slips
                                            (3e6, 5.5e6, 10, (PLANE_TENSION, corner)),
                                            (2.5e6, 4.6e6, 10, (PLANE_TENSION, corner)),
                                            (3e6, 3e6, 0, (PLANE_TENSION, 3e6)),       # opens only
                                            (-5e6, 9e6, 10, None)):                    # slips only
            after = returned(point_exe, sn, tau, dilation)
            fs = after[1] + after[0]*np.tan(np.radians(PLANE_FRICTION)) - PLANE_COHESION
            print(f'  return from ({sn/1e6:g}, {tau/1e6:g}) MPa, dilation {dilation}: '
                  f'({after[0]/1e6:.6f}, {after[1]/1e6:.6f}), f_s {fs:.1e} Pa')
            assert max(fs, after[0] - PLANE_TENSION) < 1e-9*PLANE_COHESION, (sn, tau, after)
            if expected:
                assert np.allclose(after, expected, rtol=0, atol=1e-9*PLANE_COHESION), (sn, tau, after)
            else:
                assert abs(fs) < 1e-9*PLANE_COHESION and after[0] < PLANE_TENSION, (sn, tau, after)

    rock = jaeger(0)
    print('DES: beta  load/rock  load/plane  largest f_s (MPa)  most turned normal (degree)  plane share of plastic strain')
    for beta in (0, 15, 30, 45, 60, 90):
        run(exe, out/f'beta{beta}', beta)
        result = box(out/f'beta{beta}')
        sxx, s_all, normal = result.sxx, result.stress, result.normal
        shear, _ = plane_excess(s_all, normal, three_d)
        turned = np.degrees(np.arccos(np.minimum(1, np.abs(normal @ initial_normal(beta, three_d))))).max()
        plane_pls, pls = read_frame(max((out/f'beta{beta}').glob('wp.save.*.vtkhdf')), 'weak plane plastic strain',
                                    'plastic strain')
        share = plane_pls.sum() / pls.sum()
        print(f'  {beta:4d}  {-sxx/rock:.4f}  {-sxx/jaeger(beta):.4f}  {shear/1e6:.4f}  {turned:.2f}  {share:.3f}', flush=True)
        assert pls.max() > 0 and np.all(plane_pls >= 0) and np.all(plane_pls <= pls), beta
        assert (plane_pls.max() == 0) == (beta in (0, 90)), (beta, plane_pls.max())
        assert turned < 5, (beta, turned)
        assert shear < 2e-2*-sxx, (beta, shear)
        if beta in (0, 90):
            assert abs(-sxx/rock - 1) < 0.01, (beta, -sxx, rock)
        else:
            assert -sxx < 0.7*rock, (beta, -sxx)

    # The normal follows the material plane; a restart continues it; a remesh keeps it a unit vector.
    run(exe, out/'kinematics', 45, shortening=0.02)
    error = check_kinematics(out/'kinematics', 45, three_d)
    print(f'kinematics: largest angle between the normal and F^-T N {error:.4f} degree')
    assert error < 0.05, error
    halves = (('output_step_interval = {s}', 'output_step_interval = {h}'),)
    run(exe, out/'whole', 30, replace=halves)
    run(exe, out/'whole', 30, replace=halves, restart=True)
    whole, resumed = (read_frame(out/'whole'/f'{name}.save.000002.vtkhdf', 'weak plane normal', 'stress',
                                 'weak plane plastic strain')
                      for name in ('wp', 'wpr'))
    assert all(np.array_equal(a, b) for a, b in zip(whole, resumed)), 'restart'
    print('restart from the middle frame: normal, stress and plane plastic strain bit for bit')
    # A restart keeps the normals of the frame: a new ti_axis does not turn them, and a cfg without
    # the plane drops them. Both say so.
    dropped = tuple((line, '') for line in (out/'whole'/'wp.cfg').read_text().splitlines(keepends=True)
                    if line.startswith(('weak_plane_', 'ti_axis')))
    b = np.radians(30)
    run(exe, out/'whole', 30, replace=halves + ((f'ti_axis = [{-np.sin(b)}, 0, {np.cos(b)}]', 'ti_axis = [0, 0, 1]'),),
        restart=True)
    assert 'Warning: mat.ti_axis changed at a restart' in (out/'whole'/'wp.log').read_text()
    assert np.array_equal(read_frame(out/'whole'/'wpr.save.000002.vtkhdf', 'weak plane normal')[0], resumed[0])
    run(exe, out/'whole', 30, replace=halves + dropped, restart=True)
    assert 'Warning: this restart drops the planes of weakness' in (out/'whole'/'wp.log').read_text()
    print('restart with another ti_axis keeps the normals and warns; one without the plane warns that it drops it')
    # A restart that seeds a new weak zone replaces the plastic strain there with the rock's: the
    # plane's share starts again, and stays at most the plastic strain.
    run(exe, out/'whole', 30, replace=halves + (('weakzone_option = 0', 'weakzone_option = 1\nis_restarting_weakzone = yes\n'
                                                 'weakzone_plstrain = 0.001'),), restart=True)
    share, pls = read_frame(out/'whole'/'wpr.save.000002.vtkhdf', 'weak plane plastic strain', 'plastic strain')
    assert share.max() > 0 and np.all(share <= pls), (share - pls).max()
    print('restart with a new weak zone: the plane share stays at most the plastic strain')
    run(exe, out/'remesh', 30, replace=(('min_quality = 0.01', 'min_quality = 0.99'),
                                         ('quality_check_step_interval = 1000000', 'quality_check_step_interval = 500')))
    normal, = read_frame(max((out/'remesh').glob('wp.save.*.vtkhdf')), 'weak plane normal')
    log = (out/'remesh'/'wp.log').read_text()
    print(f"remesh: {log.count('Remeshing starts')} remeshes, |n| - 1 up to {np.abs(np.linalg.norm(normal, axis=1) - 1).max():.1e}")
    assert log.count('Remeshing starts') >= 2 and np.allclose(np.linalg.norm(normal, axis=1), 1, atol=1e-12)

    # Planes 45 degrees apart in two layers, too strong to slip: through remeshes, each element
    # keeps the plane of its own material, turned only by the small strain of the box.
    layers = 'mattype_option = 1\nnum_mattype_layers = 2\nlayer_mattypes = [1, 0]\nmattype_layer_depths = [0.5]'
    axes = {0: initial_normal(0, True), 1: initial_normal(45, True)}
    run(exe, out/'remesh-layers', 0, planes='0, 1', nmat=2, layers=layers, shortening=0.008,
        replace=(('min_quality = 0.01', 'min_quality = 0.99'),
                 ('quality_check_step_interval = 1000000', 'quality_check_step_interval = 250'),
                 ('ti_axis = [-0.0, 0, 1.0]', 'ti_axis = [0, 0, 1, {}, 0, {}]'.format(axes[1][0], axes[1][2])),
                 (f'weak_plane_cohesion0 = [{PLANE_COHESION}]', 'weak_plane_cohesion0 = [1e9]'),
                 (f'weak_plane_cohesion1 = [{PLANE_COHESION}]', 'weak_plane_cohesion1 = [1e9]')))
    frame = max((out/'remesh-layers').glob('wp.save.*.vtkhdf'))
    normal, material = read_frame(frame, 'weak plane normal', 'material')
    log = (out/'remesh-layers'/'wp.log').read_text()
    own = np.stack([axes[int(m)] if three_d else axes[int(m)][[0, 2]] for m in material])
    off = np.degrees(np.arccos(np.minimum(1, np.abs(np.einsum('ki,ki->k', normal, own)))))
    print(f"remesh, two planes 45 degrees apart: {log.count('Remeshing starts')} remeshes, "
          f"largest angle to the plane of the element's material {off.max():.2f} degree")
    assert log.count('Remeshing starts') >= 4 and off.max() < 2, off.max()

    if not three_d:
        remeshes = (('min_quality = 0.01', 'min_quality = 0.99'),)
        for name, shortening, replace in (
                ('bottom', 0.008, (('gravity = 0', 'gravity = 10'), ('has_winkler_foundation = no', 'has_winkler_foundation = yes'),
                                   ('vbc_z0 = 1\n', 'vbc_z0 = 0\n'),
                                   ('[mesh]', '[mesh]\nis_restoring_bottom_every_step = yes\nremeshing_option = 1'))),
                # The wall moves by about half an element between the two remeshes.
                ('side-inflow', 0.12, remeshes + (('quality_check_step_interval = 1000000', 'quality_check_step_interval = 120000'),
                                                  ('[mesh]', '[mesh]\nremeshing_option = 13'))),
                ('overlap-remap', 0.008, remeshes + (('quality_check_step_interval = 1000000', 'quality_check_step_interval = 500'),
                                                     ('[mesh]', '[mesh]\nconservative_plstrain_remap = yes')))):
            run(exe, out/f'share-{name}', 45, shortening=shortening, replace=replace)
            share, pls = read_frame(max((out/f'share-{name}').glob('wp.save.*.vtkhdf')), 'weak plane plastic strain',
                                    'plastic strain')
            assert share.max() > 0 and np.all(share <= pls), (name, (share - pls).max())
            print(f'plane share with {name}: {share.sum()/pls.sum():.3f} of the plastic strain, at most it in every element')

        for thickness in (0.15, 0.3):    # 0.75 and 1.5 km, in elements of 1 km
            folder = out/f'remesh-thin-layer-{thickness}'
            b = np.radians(30)
            run(exe, folder, 30, push=20*SPEED, shortening=0.225, planes='1', nmat=2,
                layers='mattype_option = 1\nnum_mattype_layers = 3\nlayer_mattypes = [0, 1, 0]\n'
                       f'mattype_layer_depths = [0.45, {0.45 + thickness:.2f}]',
                replace=(('min_quality = 0.01', 'min_quality = 0.99'),
                         ('quality_check_step_interval = 1000000', 'quality_check_step_interval = 15000'),
                         (f'ti_axis = [{-np.sin(b)}, 0, {np.cos(b)}]', f'ti_axis = [0, 0, 1, {-np.sin(b)}, 0, {np.cos(b)}]')))
            x, conn, normal, material = read_frame(max(folder.glob('wp.save.*.vtkhdf')), 'coordinate', 'connectivity',
                                                   'weak plane normal', 'material')
            layer = np.flatnonzero(material == 1)
            centre = x[conn[layer]].mean(axis=1)
            distance2 = ((centre[:, None] - centre[None])**2).sum(-1)
            np.fill_diagonal(distance2, np.inf)
            neighbour = layer[distance2.argmin(axis=1)]
            angle = np.degrees(np.arccos(np.minimum(1, np.abs(np.einsum('ki,ki->k', normal[layer], normal[neighbour])))))
            turned = np.degrees(np.arccos(np.minimum(1, np.abs(normal[layer] @ initial_normal(30, False))))).max()
            remeshes = (folder/'wp.log').read_text().count('Remeshing starts')
            print(f'thin layer {thickness*HEIGHT/1e3:g} km: {remeshes} remeshes, plane turned up to {turned:.1f} degree, '
                  f'median angle between neighbours {np.median(angle):.2f} degree')
            assert remeshes >= 20 and turned > 10 and np.median(angle) < 1.5, (remeshes, turned, np.median(angle))

    run(exe, out/'tension', 90, push=-SPEED)     # normal along x, pulled
    sxx = box(out/'tension').sxx
    print(f'tension: {sxx/PLANE_TENSION:.4f} of weak_plane_max_tension')
    assert abs(sxx/PLANE_TENSION - 1) < 0.01, sxx

    # Two layers, the plane only in the upper one: the lower keeps the rock's strength.
    run(exe, out/'layers', 45, planes='1', nmat=2,
        layers='mattype_option = 1\nnum_mattype_layers = 2\nlayer_mattypes = [1, 0]\n'
               'mattype_layer_depths = [0.5]')
    layered = box(out/'layers')
    sxx, volume, centre = layered.element_sxx, layered.volume, layered.centre
    upper, lower = centre[:, -1] > -0.4*HEIGHT, centre[:, -1] < -0.6*HEIGHT
    print(f'layers: upper {-np.average(sxx[upper], weights=volume[upper])/1e6:.1f} MPa, '
          f'lower {-np.average(sxx[lower], weights=volume[lower])/1e6:.1f} MPa')
    assert -np.average(sxx[upper], weights=volume[upper]) < 0.5*rock
    assert -np.average(sxx[lower], weights=volume[lower]) > 0.9*rock
    plane_pls, material = read_frame(max((out/'layers').glob('wp.save.*.vtkhdf')), 'weak plane plastic strain', 'material')
    assert plane_pls[material == 0].max() == 0 and plane_pls[material == 1].max() > 0
    # A restart may not give a plane to a material that had none: the remeshes did not keep its
    # turned normals.
    code = run(exe, out/'layers', 45, planes='0, 1', nmat=2, restart=True, check=False,
               layers='mattype_option = 1\nnum_mattype_layers = 2\nlayer_mattypes = [1, 0]\nmattype_layer_depths = [0.5]')
    assert code == 22 and 'which had no plane of weakness' in (out/'layers'/'wp.log').read_text(), code
    print('a restart that gives material 0 a plane stops with exit 22')

    # Viscous rock, too weak in viscosity to yield, around a plane that slips: the heat is the work.
    viscous = (('rheology_type = elasto-plastic',
                'rheology_type = elasto-visco-plastic\nmax_viscosity = 2.5e20\nmin_viscosity = 2.5e20'),
               ('surface_process_option = 0', 'surface_process_option = 0\nhas_shear_heating = yes'))
    run(exe, out/'heating', 45, shortening=0.008, replace=viscous)
    x, conn, s, heat, velocity = read_frame(max((out/'heating').glob('wp.save.*.vtkhdf')), 'coordinate',
                                            'connectivity', 'stress', 'shear heating', 'velocity')
    edges = np.transpose(x[conn][:, 1:] - x[conn][:, :1], (0, 2, 1))
    L = np.transpose(velocity[conn][:, 1:] - velocity[conn][:, :1], (0, 2, 1)) @ np.linalg.inv(edges)
    volume = np.abs(np.linalg.det(edges))/(6 if three_d else 2)
    full = (np.stack([np.stack([s[:, 0], s[:, 3], s[:, 4]], -1), np.stack([s[:, 3], s[:, 1], s[:, 5]], -1),
                      np.stack([s[:, 4], s[:, 5], s[:, 2]], -1)], 1) if three_d else
            np.stack([np.stack([s[:, 0], s[:, 2]], -1), np.stack([s[:, 2], s[:, 1]], -1)], 1))
    ratio = (heat*volume).sum()/(np.einsum('kij,kij->k', full, L)*volume).sum()
    print(f'shear heating with viscous rock: heat / stress power {ratio:.3f}')
    assert 0.7 < ratio < 1.3, ratio

    # Pore pressure: the plane and the rock take the effective stress.
    q = 1e6
    wet = (('gravity = 0', 'gravity = 0\nhas_hydraulic_diffusion = yes\nhas_poroelastic_pressure_feedback = no'),
           ('weakzone_option = 0', 'weakzone_option = 0\nporosity_by_mattype = [0.1]\n'
                                   f'pore_pressure_option = 2\npore_pressure_value = {q!r}'))
    n = (1 + np.sin(np.radians(FRICTION))) / (1 - np.sin(np.radians(FRICTION)))
    rock_shifted = float(COHESION - q*(n - 1)/(2*np.sqrt(n)))
    plane_shifted = float(PLANE_COHESION - q*np.tan(np.radians(PLANE_FRICTION)))
    shifted = tuple((f'{key} = [{old}]', f'{key} = [{new!r}]') for key, old, new in (
        ('cohesion0', COHESION, rock_shifted), ('cohesion1', COHESION, rock_shifted),
        ('weak_plane_cohesion0', PLANE_COHESION, plane_shifted), ('weak_plane_cohesion1', PLANE_COHESION, plane_shifted),
        ('weak_plane_max_tension', PLANE_TENSION, float(PLANE_TENSION - q)))) + (('max_tension = 1e9', f'max_tension = {1e9 - q!r}'),)
    run(exe, out/'pore-pressure', 45, replace=wet, extra='hydraulic_perm = [0]')
    run(exe, out/'pore-pressure-shifted', 45, replace=shifted)
    wet_box, dry_box = box(out/'pore-pressure'), box(out/'pore-pressure-shifted')
    pressure, = read_frame(max((out/'pore-pressure').glob('wp.save.*.vtkhdf')), 'pore pressure')
    assert np.all(pressure == q), (pressure.min(), pressure.max())
    assert np.array_equal(wet_box.stress, dry_box.stress) and np.array_equal(wet_box.normal, dry_box.normal)
    print(f'pore pressure {q/1e6:g} MPa: load {-wet_box.sxx/1e6:.3f} MPa, bit for bit that of the shifted strengths')
    undrained = ((wet[0][0], wet[0][1].replace('feedback = no', 'feedback = yes')), wet[1])
    run(exe, out/'pore-pressure-opening', 90, push=-SPEED, replace=undrained, extra='hydraulic_perm = [0]')
    opened = box(out/'pore-pressure-opening')
    pressure, = read_frame(max((out/'pore-pressure-opening').glob('wp.save.*.vtkhdf')), 'pore pressure')
    effective = opened.sxx + pressure.mean()     # nodal and nearly uniform
    print(f'undrained opening: sigma_xx {opened.sxx/1e6:.3f} MPa, pore pressure {pressure.mean()/1e6:.3f} MPa, '
          f'effective {effective/PLANE_TENSION:.4f} of weak_plane_max_tension')
    assert pressure.max() < q and abs(effective/PLANE_TENSION - 1) < 0.01, (effective, pressure.max())

    for name, extra, replace in (
            ('rate-and-state rheology', '', (('rheology_type = elasto-plastic', 'rheology_type = elasto-plastic-rsf'),)),
            ('dilation above friction', 'weak_plane_dilation_angle0 = [30]', ()),
            ('tension above the apex', '', ((f'weak_plane_max_tension = [{PLANE_TENSION}]', 'weak_plane_max_tension = [1e8]'),)),
            ('plane in intact opening rock', 'hydraulic_perm = [0]',
             (('gravity = 0', 'gravity = 0\nhas_hydraulic_diffusion = yes\nporosity_evolution_option = 1'),))):
        code = run(exe, out/name.replace(' ', '-'), 45, shortening=0, extra=extra, replace=replace, check=False)
        assert code == 11, (name, code, (out/name.replace(' ', '-')/'wp.log').read_text()[-300:])
    code = run(exe, out/'unknown-material', 45, planes='3', shortening=0, check=False)
    assert code == 11, code
    print('bad input stops with exit 11')


if __name__ == '__main__':
    main()
