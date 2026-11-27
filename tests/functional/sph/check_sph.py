#!/usr/bin/env python3
"""Checks of 2D spherical runs (mesh.geometry_option 1) that the box tests cannot see.

usage: check_sph.py --exe ../../dynearthsol2d [--exe3d ../../dynearthsol3d] [--keep DIR]

Each check edits sector.cfg (a 35-70 degree sector of radius 1,000 km) into its case:
- seam: phase_change_option 3 compacts sediment by its depth below the surface. On one
  full annulus with 35 km of relief, moving angle_min from 0 to -90 degrees must not
  change any marker's material: the surface runs on across angle_min.
- weak zone: a Gaussian weak zone centred on angle_min of a full annulus and wider than it
  must give every element the Gaussian of its nearest periodic image.
- restart: a restart that changes mesh.zlength stops (exit 22); one that keeps it runs.
- elastic: bc.has_elastic_foundation pulls a bottom moved 10 m outward back along the
  radius, and adds nothing when the mesh is only turned by 1 degree (HDF5 output only:
  the case edits a saved frame).
- free slip: code 1 on a moving sector's arcs (0 and 0.1 mm/s out) and, with --exe3d, a
  great-circle chunk's bottom holds every node's radial velocity while n0 pushes the domain
  along it, and keeps n0's push where they meet.
- free slip under pressure: lithostatic and at rest, a full annulus whose free-slip arcs'
  nodes are unevenly spaced (and, with --exe3d, a full shell) has no larger tangential force
  on its bottom nodes than inside: the lithostatic support on the chords takes the pressure's
  push along their mean normal; released, a top takes a free top's step.
- output: every save of a sector (and a chunk) carries each node's elevation; 2vtk.py takes
  the horizon as the initial elevation and the location as the initial angle, or longitude
  and latitude, and -melt the depth along the radius (refused in 3D) (with scipy).
- net rotation: a full annulus with free-slip arcs turns freely; a rigid rotation added to
  its checkpoint's velocity is gone after one step.
- PT: one quasi-static step of an unloaded elastic full annulus held at the bottom (and, with
  --exe3d, of a great-circle chunk with free-slip walls) compacts it as the analytic shell
  does; a sector pushed in on n0, n1 free under its lithostatic support, takes the same step
  when its checkpoint is turned by 52.5 degrees; a full annulus that turns freely is refused.
- option 13: under remeshing_option 13 the sector starts with its top and bottom on their
  arcs; n0 and n1 pushed in are back on their radial lines after each remesh, with their
  bottom corners on the bottom arc, and a restart at step 2 ends where the run does, to
  the rounding of the coordinates; a restart under 13 of a run that option 12 turned n0 in
  brings n0 back to angle_min (needs a usemmg=1 build); a tapered n0 pushed in a micron
  restores its nodes off the bottom, each at the push times the taper at its height.
- bottom temperature: under bc.has_bottom_temperature a full annulus conducts to the
  steady profile T(r) = Ts + dT ln(r/ro) / ln(ri/ro), its inner arc held at
  mantle_temperature (with the inner arc insulated it would cool towards Ts instead); and
  the bottom is at mantle_temperature in the first frame, where the half-space start is
  11 K short of it, and right after each remesh (options 10 and 11).
- external temperature: ic.temperature_option 90 on a full annulus (and, with --exe3d, a
  full shell) gives back a field linear in the coordinates to round-off; a missing file, a
  node without a temperature, a row without its temperature or a node in no triangle stops
  the run (exit 20, 12, 12, 12) before the interpolation.
- surface diffusion: under surface_process_option 1 a Gaussian bump laid over a sector's arc
  diffuses as on a box and keeps the domain's area, and the sediment markers deposited on its
  flanks record their depth below sea level and their slope from up; with an adaptive dt the
  diffusion stays stable, also with the 2D terrigenous and marine ratios at 1000 and on a
  restart that raises the diffusivity 1e5 times.
- chunk (with --exe3d): a mesh.chunk_option 1 chunk has its four walls on planes through
  the centre, its top and bottom on their spheres, and the volume of its great-circle
  rectangle, the same at azimuths 0 and 30 degrees, and a restart that turns it stops
  (exit 22). Remeshed (option 1, MMG), a lithostatic chunk keeps its pressure: right
  after each remesh the rms error is below 1e-3 rho g H (a remap whose surface grid
  ignores the chunk's frame is off by 0.09), and its bottom nodes are on the bottom
  sphere. Under option 13, with n0 and n2 pushed out, each remesh puts the four walls back
  on their planes, the n0-n2 edge on its radial line, and the walls' bottom edges on the
  bottom sphere; with n0 and n2 pushed in, material enters through them with its
  displacement the push along each wall's normal, and none along the wall (0.3 mm and 1 um
  a step too); beside a free n2, every n0 node, edges included, moves in at the held
  speed; a horizontal-normal code (11) on a wall is refused; a restart at step 2 ends as
  the run does. Two n walls in one plane (a .poly splitting a face, horizontal, or
  vertical with both pushed in) run, and two 5e-7 or 5e-9 rad apart hold both their normal
  velocities on their common edge, also where a free-slip top (code 1) meets them and holds
  its radial velocity (the block turned, 1e-4 to 5e-11 rad apart, also under PT); on a
  generated lon/lat chunk's meridian wall n0, code 11 holds what code 1 holds, and on an
  imported mesh's n2 it is refused. Surface diffusion on a chunk holds as on a sector (above).
- shell (with --exe3d): mesh.chunk_option 2 starts with its spheres where they belong, no
  walls and its volume to 1%; lithostatic, forced remeshes keep its pressure and its bottom;
  one read from a .poly keeps its cavity; with free-slip spheres a rigid rotation about a
  tilted axis is gone after one step.
"""
import argparse
import hashlib
import itertools
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2]))
from des_test_utils import read_config, run_des  # noqa: E402
from Dynearthsol import Dynearthsol  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
ap.add_argument('--exe', required=True)
ap.add_argument('--exe3d', help='a 3D build, for the great-circle chunk checks')
ap.add_argument('--keep', help='run in this folder and keep it')
a = ap.parse_args()
exe = Path(a.exe).resolve()
failures = []


def expect(what, ok, detail=''):
    print('%s %s%s' % ('PASS' if ok else 'FAIL', what, (': ' + detail) if detail else ''), flush=True)
    if not ok:
        failures.append(what)


def case(**sections):
    """sector.cfg with the given {section: {key: value}} changes."""
    cfg = read_config(HERE / 'sector.cfg')
    for s, kv in sections.items():
        for k, v in kv.items():
            cfg[s][k] = str(v)
    return cfg


def run(folder, name, cfg, **kw):
    cfg['sim']['modelname'] = name
    return run_des(exe, folder, name, cfg, timeout=600, check=False, **kw)


def ran(what, result):
    expect(what + ' runs', result.returncode == 0, 'exit %d' % result.returncode)
    return result.returncode == 0


def angle_of(xz):
    return np.arctan2(xz[:, 0], xz[:, 1])


def annulus_poly(path, radius, relief=35e3):
    """A full annulus of outer radius radius with relief (35 km) on top."""
    n = 256
    ang = 2 * np.pi * (0.5 + np.arange(n)) / n
    top = radius + relief * np.sin(9 * ang)
    pts = np.concatenate((top[:, None] * np.c_[np.sin(ang), np.cos(ang)],
                          0.9 * radius * np.c_[np.sin(ang), np.cos(ang)]))
    lines = ['%d 2 0 0' % len(pts)]
    lines += ['%d %.17g %.17g' % (i, x, z) for i, (x, z) in enumerate(pts)]
    lines += ['%d 1' % (2 * n)]
    lines += ['%d %d %d 32' % (i, i, (i + 1) % n) for i in range(n)]
    lines += ['%d %d %d 16' % (i + n, i + n, (i + 1) % n + n) for i in range(n)]
    lines += ['0', '1', '0 0 %.17g 0 -1' % (0.95 * radius)]
    path.write_text('\n'.join(lines) + '\n')


def check_seam(tmp):
    poly = tmp / 'annulus.poly'
    annulus_poly(poly, 1e6)
    mt = {}
    for amin, amax in ((0, 360), (-90, 270)):
        cfg = case(sim={'max_steps': 10, 'output_step_interval': 10},
                   mesh={'meshing_option': 90, 'poly_filename': poly, 'zlength': 100e3,
                         'angle_min': amin, 'angle_max': amax, 'quality_check_step_interval': 10},
                   mat={'num_materials': 5, 'phase_change_option': 3, 'phase_change_pressure_option': 1,
                        'mattype_mantle': 4, 'has_sediment_metamorphism': 'yes',
                        'mattype_sediment': 0, 'mattype_sediment_rock': 1,
                        'mattype_metasediment': 2, 'mattype_schist': 3,
                        'has_eclogitization': 'no', 'has_serpentinization': 'no',
                        'has_hydrous_mantle_dehydration': 'no'})
        cfg['markers'] = {'markers_per_element': '32'}
        name = 'seam%d' % amin
        if not ran('seam, angle_min %d' % amin, run(tmp / name, name, cfg)):
            return
        m = Dynearthsol(str(tmp / name / name)).read_markers(1, 'markerset')
        order = np.argsort(m['markerset.id'])
        mt[amin] = m['markerset.mattype'][order]
    same = len(mt[0]) == len(mt[-90])
    diff = np.count_nonzero(mt[0] != mt[-90]) if same else -1
    compacted = np.count_nonzero(mt[0] == 1)
    expect('seam: moving angle_min changes no marker\'s material, some compacted',
           same and diff == 0 and compacted > 0,
           '%d of %d markers differ, %d compacted' % (diff, len(mt[0]), compacted))


def check_weak_zone(tmp):
    radius, thickness, sigma, peak = 1e6, 150e3, 1.4e6, 0.1
    cfg = case(mesh={'angle_min': 0, 'angle_max': 360, 'zlength': thickness, 'resolution': 20e3},
               ic={'weakzone_option': 3, 'weakzone_xcenter': 0, 'weakzone_zcenter': 0.5,
                   'weakzone_plstrain': peak, 'weakzone_standard_deviation': sigma})
    if not ran('weak zone', run(tmp / 'wz', 'wz', cfg)):
        return
    d = Dynearthsol(str(tmp / 'wz' / 'wz'))
    x = d.read_field(0, 'coordinate')
    c = x[d.read_field(0, 'connectivity')].mean(axis=1)
    ps = d.read_field(0, 'plastic strain')
    depth = radius - np.hypot(c[:, 0], c[:, 1])
    gauss = peak * np.exp(-((radius * angle_of(c))**2 + (depth - 0.5 * thickness)**2) / (2 * sigma**2))
    err = np.abs(ps - gauss)
    expect('weak zone: each element has the Gaussian of its nearest periodic image',
           err.max() < 1e-10, '%d of %d off, largest by %.3g' % (np.count_nonzero(err > 1e-10), len(err), err.max()))


def check_restart(tmp):
    cfg = case(sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('restart seed', run(tmp / 'rs', 'seed', cfg)):
        return
    for dz, code in ((0, 0), (20e3, 22)):
        cfg = case(sim={'max_steps': 2, 'is_restarting': 'yes', 'restarting_from_modelname': 'seed',
                        'restarting_from_frame': 0},
                   mesh={'zlength': 150e3 + dz})
        r = run(tmp / 'rs', 're%d' % dz, cfg)
        expect('restart with zlength %+g km exits %d' % (dz / 1e3, code), r.returncode == code,
               'exit %d' % r.returncode)


def check_elastic(tmp):
    try:
        import h5py
    except ImportError:
        print('SKIP elastic: needs h5py')
        return
    k = 1e11
    # gravity on: apply_stress_bcs, which adds the foundation, does nothing without it
    base = dict(mesh={'angle_min': 0, 'angle_max': 360, 'resolution': 20e3},
                control={'gravity': 10}, bc={'vbc_z0': 0},
                sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('elastic seed', run(tmp / 'el', 'seed', case(**base))):
        return
    save = tmp / 'el' / 'seed.save.000000.vtkhdf'
    if not save.is_file():
        print('SKIP elastic: needs HDF5 output (hdf5=1)')
        return
    turn = math.radians(1)
    rot = np.array([[math.cos(turn), -math.sin(turn)], [math.sin(turn), math.cos(turn)]])
    for label in ('radial', 'turned'):
        folder = tmp / ('el-' + label)
        folder.mkdir()
        for f in (tmp / 'el').glob('seed.*'):
            shutil.copy2(f, folder / f.name)
        with h5py.File(folder / save.name, 'r+') as f:
            x = f['coordinate'][:]
            bottom = (f['bcflag'][:].reshape(-1).astype(int) & 16) != 0
            if label == 'radial':
                x[bottom] += 10 * x[bottom] / np.linalg.norm(x[bottom], axis=1)[:, None]
            else:
                x = x @ rot.T
            f['coordinate'][:] = x
            if 'VTKHDF/grid/Points' in f:
                p = f['VTKHDF/grid/Points'][:]
                p[:, :2] = x
                f['VTKHDF/grid/Points'][:] = p
        force = {}
        for on in ('no', 'yes'):
            cfg = case(**dict(base, sim={'is_restarting': 'yes', 'restarting_from_modelname': 'seed',
                                         'restarting_from_frame': 0, 'max_steps': 1}))
            cfg['bc']['has_elastic_foundation'] = on
            cfg['bc']['elastic_foundation_constant'] = str(k)
            name = 'el' + on
            if not ran('elastic, %s, foundation %s' % (label, on), run(folder, name, cfg)):
                return
            force[on] = Dynearthsol(str(folder / name)).read_field(1, 'force')[bottom]
        df = force['yes'] - force['no']
        up = x[bottom] / np.linalg.norm(x[bottom], axis=1)[:, None]
        if label == 'radial':
            err = np.abs(df + k * 10 * up).max()
            expect('elastic: a bottom moved 10 m out is pulled back along the radius',
                   err < 1e-6 * k * 10, 'largest error %.3g N of %.3g N' % (err, k * 10))
        else:
            big = k * 850e3 * (1 - math.cos(turn))
            expect('elastic: a turned mesh adds no foundation force',
                   np.abs(df).max() < 1e-6 * big, 'largest %.3g N (a tangential pull would be %.3g N)'
                   % (np.abs(df).max(), big))


def after_remesh(d):
    """The frames written right after a remesh (sim.has_output_during_remeshing): the last
    frame of each step that has more than one."""
    last = {}
    for fr, st in zip(d.frames, d.steps):
        last.setdefault(st, []).append(fr)
    return [frs[-1] for frs in last.values() if len(frs) > 1]


def bottom_floor(x, c, f, n=40):
    """The radius of the lowest point of the faces whose three nodes are on the bottom sphere
    (bcflag z0), sampled n times along each side: flat, they lie below the sphere, and an element
    centre may be below the sphere but not below them."""
    on = (f & 16) != 0
    w = np.array([(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)], float) / n
    low = np.inf
    for tri in itertools.combinations(range(4), 3):
        m = on[c[:, list(tri)]].all(axis=1)
        if m.any():
            low = min(low, np.linalg.norm(np.einsum('sv,kvd->ksd', w, x[c[m][:, list(tri)]]),
                                          axis=2).min())
    return low


def off_spheres(d, fr, radius, thickness):
    """Largest distance of the top nodes from the outer circle or sphere, and of the bottom
    nodes from the inner one."""
    x = d.read_field(fr, 'coordinate')
    f = d.read_field(fr, 'bcflag').astype(int)
    r = np.linalg.norm(x, axis=1)
    return (np.abs(r[(f & 32) != 0] - radius).max(),
            np.abs(r[(f & 16) != 0] - (radius - thickness)).max())


def lithostatic_rms(d, fr, radius, thickness, rho, g):
    """RMS pressure error normalized by the pressure at full depth."""
    x = d.read_field(fr, 'coordinate')
    s = d.read_field(fr, 'stress')
    depth = radius - np.linalg.norm(x[d.read_field(fr, 'connectivity')].mean(axis=1), axis=1)
    err = (-(s[:, 0] + s[:, 1] + s[:, 2]) / 3 - rho * g * depth) / (rho * g * thickness)
    return np.sqrt((err**2).mean())


def wall_offsets(d, fr):
    """Largest distance of n0 and n1 nodes from their radial lines at 35 and 70 degrees, and of
    the walls' bottom corners from the bottom arc."""
    x = d.read_field(fr, 'coordinate')
    f = d.read_field(fr, 'bcflag').astype(int)
    r = np.hypot(x[:, 0], x[:, 1])
    off = [np.abs(r * np.sin(angle_of(x) - math.radians(a)))[(f & flag) != 0].max()
           for a, flag in ((35, 64), (70, 128))]
    corner = ((f & (64 | 128)) != 0) & ((f & 16) != 0)
    return off, np.abs(r[corner] - 850e3).max()


def check_free_slip(tmp):
    """Code 1 on a sphere, with n0 pushed in 0.3 mm/s: a sector holding its bottom's radial
    velocity at 0 and its top's at 0.1 mm/s on a moving mesh, and a great-circle chunk holding
    its bottom's at 0. On each, every node holds its radial velocity (along the radius of the
    coordinates it had when the step applied it, the frame before) and slides along the
    sphere, and where n0 meets it, n0's normal velocity is the push."""
    push, lift = 3e-4, 1e-4
    cases = [('sector', exe, {}, {'vbc_z1': 1, 'vbc_val_z1': lift}, {'has_moving_mesh': 'yes'},
              ((16, 'bottom', 0.), (32, 'top', lift)))]
    if a.exe3d:
        cases.append(('chunk', Path(a.exe3d),
                      {'outer_radius': 6371e3, 'zlength': 300e3, 'xlength': 1200e3,
                       'ylength': 800e3, 'resolution': 100e3, 'chunk_option': 1,
                       'chunk_center_lon': 127.5, 'chunk_center_lat': 36, 'chunk_azimuth': 30},
                      {'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0}, {},
                      ((16, 'bottom', 0.),)))
    for label, program, mesh, bc, control, sides in cases:
        cfg = case(sim={'max_steps': 4}, mesh=mesh, control=control,
                   bc=dict(bc, vbc_val_n0=-push, vbc_z0=1, vbc_val_z0=0))
        name = 'fs' + label
        cfg['sim']['modelname'] = name
        r = run_des(program, tmp / 'fs', name, cfg, timeout=600, check=False)
        if not ran('free slip, %s' % label, r):
            continue
        d = Dynearthsol(str(tmp / 'fs' / name))
        fr = d.frames[-1]
        x = d.read_field(fr - 1, 'coordinate')
        v = d.read_field(fr, 'velocity')
        f = d.read_field(fr, 'bcflag').astype(int)
        up = x / np.linalg.norm(x, axis=1)[:, None]
        vr = np.einsum('ij,ij->i', v, up)
        vt = np.linalg.norm(v - vr[:, None] * up, axis=1)
        x0 = d.read_field(0, 'coordinate')
        n0 = np.linalg.svd(x0[(d.read_field(0, 'bcflag').astype(int) & 64) != 0],
                           full_matrices=False)[2][-1]   # the starting wall passes the centre
        for bit, side, held in sides:
            on = (f & bit) != 0
            off = np.abs(vr[on] - held).max()
            expect('free slip, %s: the %s holds its radial velocity and slides' % (label, side),
                   off < 1e-12 * push and vt[on].max() > 0.5 * push,
                   'radial off by up to %.3g m/s, along it up to %.3g m/s (push %g)'
                   % (off, vt[on].max(), push))
            edge = on & ((f & 64) != 0)
            off = np.abs(np.abs(v[edge] @ n0) - push)
            expect('free slip, %s: where n0 meets the %s, n0 moves in at the push' % (label, side),
                   edge.any() and off.max() < 1e-9 * push,
                   '%d nodes, off by up to %.3g m/s' % (edge.sum(), off.max() if edge.any() else np.inf))


def slanted_sector_poly(path, radius, thickness, top, bottom, n=8):
    """A sector whose top arc spans the angles top and its bottom arc the angles bottom (degrees
    from z), n points each on their circles: where the spans differ, the straight walls n0 and n1
    miss the centre."""
    at, ab = (np.radians(np.linspace(*span, n)) for span in (top, bottom))
    pts = np.concatenate([radius * np.c_[np.sin(at), np.cos(at)],
                          (radius - thickness) * np.c_[np.sin(ab), np.cos(ab)]])
    segs = [(i, i + 1, 32) for i in range(n - 1)] + [(n + i, n + i + 1, 16) for i in range(n - 1)]
    segs += [(n, 0, 64), (2 * n - 1, n - 1, 128)]
    mid = np.radians((top[0] + top[1] + bottom[0] + bottom[1]) / 4)
    lines = ['%d 2 0 0' % len(pts)] + ['%d %.17g %.17g' % (i, x, z) for i, (x, z) in enumerate(pts)]
    lines += ['%d 1' % len(segs)] + ['%d %d %d %d' % ((k,) + sg) for k, sg in enumerate(segs)]
    lines += ['0', '1', '0 %.17g %.17g 0 -1' % ((radius - thickness / 2) * math.sin(mid),
                                                (radius - thickness / 2) * math.cos(mid))]
    path.write_text('\n'.join(lines) + '\n')


def uneven_annulus_poly(path, outer, inner, n=128):
    """A full annulus whose arcs' nodes alternate 0.6 and 1.4 times their mean spacing."""
    ang = 2 * np.pi * (np.arange(n) + 0.2 * (-1) ** np.arange(n)) / n
    pts = np.concatenate([r * np.c_[np.sin(ang), np.cos(ang)] for r in (outer, inner)])
    lines = ['%d 2 0 0' % len(pts)] + ['%d %.17g %.17g' % (i, x, z) for i, (x, z) in enumerate(pts)]
    lines += ['%d 1' % (2 * n)] + ['%d %d %d 32' % (i, i, (i + 1) % n) for i in range(n)]
    lines += ['%d %d %d 16' % (i + n, i + n, (i + 1) % n + n) for i in range(n)]
    lines += ['0', '1', '0 0 %.17g 0 -1' % (0.5 * (outer + inner))]
    path.write_text('\n'.join(lines) + '\n')


def check_free_slip_support(tmp):
    """A free-slip sphere's facets are chords: where its nodes are unevenly spaced, the pressure
    inside pushes each one along its facets' mean normal, off its radius. Lithostatic, at rest,
    a full annulus whose arcs' nodes alternate 0.6 and 1.4 times their spacing (and, with
    --exe3d, a full shell, its cubed spheres uneven near the cube's corners) has no larger
    tangential force on its bottom nodes than the discretization leaves inside (without the
    support on the chords, 117 and 3.3 times it)."""
    folder = tmp / 'fss'
    folder.mkdir(parents=True, exist_ok=True)
    uneven_annulus_poly(folder / 'uneven.poly', 1e6, 700e3)
    runs = [('annulus', exe, {'angle_min': 0, 'angle_max': 360, 'meshing_option': 90,
                              'poly_filename': 'uneven.poly'})]
    if a.exe3d:
        runs.append(('shell', Path(a.exe3d), {'chunk_option': 2, 'resolution': 100e3}))
    for label, program, mesh in runs:
        cfg = case(mesh=dict(mesh, zlength=300e3), control={'gravity': 10},
                   bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0},
                   mat={'rheology_type': 'elastic'})
        cfg['sim']['modelname'] = label
        if not ran('free slip under pressure, %s' % label,
                   run_des(program, folder, label, cfg, timeout=600, check=False)):
            continue
        d = Dynearthsol(str(folder / label))
        x, F = d.read_field(1, 'coordinate'), d.read_field(1, 'force')
        f = d.read_field(1, 'bcflag').astype(int)
        up = x / np.linalg.norm(x, axis=1)[:, None]
        ft = np.linalg.norm(F - np.einsum('ij,ij->i', F, up)[:, None] * up, axis=1)[(f & 16) != 0]
        inside = np.sqrt((F[f == 0] ** 2).sum(axis=1).mean())
        expect('free slip under pressure, %s: no tangential push on the bottom beyond the '
               'discretization inside' % label, ft.max() < 2 * inside,
               'largest %.3g N, %.3g times the inner nodes\' rms force' % (ft.max(), ft.max() / inside))
    # released before the first step (bc.vbc_val_z1_loading_period 0), a top that held its radial
    # velocity carries no support: its PT step is a free top's
    vel = {}
    for label, bc in (('free', {'vbc_z1': 0}),
                      ('released', {'vbc_z1': 1, 'vbc_val_z1': 0, 'vbc_val_z1_loading_period': 0})):
        cfg = case(control=dict(PT, gravity=10), mat={'rheology_type': 'elastic'}, bc=bc)
        if not ran('free slip under pressure, %s top' % label, run(folder, 'top' + label, cfg)):
            return
        vel[label] = Dynearthsol(str(folder / ('top' + label))).read_field(1, 'velocity')
    diff = np.abs(vel['released'] - vel['free']).max()
    expect('free slip under pressure: a released top takes a free top\'s step', diff == 0,
           'velocities differ by up to %.3g m/s (of %.3g)' % (diff, np.abs(vel['free']).max()))


def check_net_rotation(tmp):
    """A full annulus with free-slip arcs turns freely: a rigid rotation added to the velocity
    of its checkpoint (nothing else moves it) is gone after one step."""
    try:
        import h5py
    except ImportError:
        print('SKIP net rotation: needs h5py')
        return
    cfg = case(mesh={'angle_min': 0, 'angle_max': 360, 'resolution': 50e3},
               bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('net rotation seed', run(tmp / 'nr', 'nrseed', cfg)):
        return
    save = tmp / 'nr' / 'nrseed.save.000000.vtkhdf'
    if not save.is_file():
        print('SKIP net rotation: needs HDF5 output (hdf5=1)')
        return
    omega = 1e-9   # rad/s: 1 mm/s at the outer arc
    with h5py.File(save, 'r+') as f:
        x = f['coordinate'][:]
        v = omega * np.c_[-x[:, 1], x[:, 0]]
        f['velocity'][:] = v
        if 'VTKHDF/grid/PointData/velocity' in f:
            w = f['VTKHDF/grid/PointData/velocity'][:]
            w[:, :2] = v
            f['VTKHDF/grid/PointData/velocity'][:] = w
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='nrseed',
                      restarting_from_frame='0', max_steps='1')
    if not ran('net rotation, turned', run(tmp / 'nr', 'nrturned', cfg)):
        return
    d = Dynearthsol(str(tmp / 'nr' / 'nrturned'))
    left = np.abs(d.read_field(d.frames[-1], 'velocity')).max()
    expect('net rotation: a rigid rotation of a free-slip annulus is gone after one step',
           left < 1e-9 * omega * 1e6, 'largest velocity left %.3g m/s of %.3g' % (left, omega * 1e6))


# PT (control.has_PT): one quasi-static step, the mesh moving with it
PT = {'has_PT': 'yes', 'PT_max_iter': 20000, 'PT_relative_tolerance': 1e-10,
      'PT_absolute_tolerance': 0, 'has_moving_mesh': 'yes', 'fixed_dt': 1e6}
# an elastic material whose reference material is almost massless: the run starts without the
# lithostatic stress, and gravity compacts it
UNLOADED = {'rheology_type': 'elastic', 'num_materials': 2, 'mattype_ref': 1,
            'rho0': '[3300, 3.3e-3]', 'alpha': '[0, 0]', 'bulk_modulus': '[1e11, 1e5]',
            'shear_modulus': '[3e10, 3e4]', 'visc_exponent': '[1, 1]',
            'visc_coefficient': '[1e-20, 1e-20]', 'visc_activation_energy': '[0, 0]',
            'heat_capacity': '[1000, 1000]', 'therm_cond': '[3, 3]'}


def compaction(g, outer, inner, ndims):
    """u(r) of an elastic shell inner < r < outer (UNLOADED's material) under inward gravity g,
    held at inner and free on top, in plane strain (2D) or spherically (3D):
    u = A r^2 + B r + C r^(1-ndims), A = rho g / ((ndims + 1) M)."""
    k, rho, K, mu = ndims - 1, 3300., 1e11, 3e10
    M, lam = K + 4 * mu / 3, K - 2 * mu / 3
    A = rho * g / ((k + 2) * M)
    # u(inner) = 0 and sigma_rr(outer) = M u' + k lam u / r = 0
    B, C = np.linalg.solve([[inner, inner ** -k], [M + k * lam, k * (lam - M) / outer ** (k + 1)]],
                           [-A * inner ** 2, -A * outer * (2 * M + k * lam)])
    return lambda r: A * r ** 2 + B * r + C * r ** -k


def expect_compaction(what, d, g, outer, inner, ndims):
    x0, x = d.read_field(0, 'coordinate'), d.read_field(d.frames[-1], 'coordinate')
    r0 = np.linalg.norm(x0, axis=1)
    ur = np.einsum('ij,ij->i', x - x0, x0 / r0[:, None])
    u = compaction(g, outer, inner, ndims)(r0)
    scale = np.abs(u).max()
    err = (ur - u) / scale
    rms, top = np.sqrt((err ** 2).mean()), np.abs(err).max()
    expect(what, rms < 0.02 * (ndims - 1) and top < 0.05 * (ndims - 1),
           'radial displacement off by rms %.3g, up to %.3g of %.3g m' % (rms, top, scale))


# the vectors a 2D checkpoint turns with its mesh
TURNED = ('coordinate', 'coord0', 'velocity', 'force', 'displacement', 'Points', 'markerset.coord',
          'boundary normals')


def check_pt(tmp):
    """PT on spherical meshes. One step of an unloaded elastic full annulus (2D, at 25 and 12.5
    km), and of a great-circle chunk with free-slip walls (3D), held at the bottom, compacts under
    gravity as the analytic shell does. A sector pushed in on n0, its n1 free and supported by the
    lithostatic pressure at the facets' candidate height, gives the same step when its
    checkpoint is turned by 52.5 degrees. A full annulus whose arcs can both slide turns freely,
    which PT cannot hold: refused."""
    cfg = case(mesh={'angle_min': 0, 'angle_max': 360, 'zlength': 300e3},
               control=dict(PT, gravity=0.1), mat=UNLOADED)
    if ran('PT, annulus', run(tmp / 'pt', 'ptann', cfg)):
        expect_compaction('PT, annulus: one step compacts it as plane strain does',
                          Dynearthsol(str(tmp / 'pt' / 'ptann')), 0.1, 1e6, 700e3, 2)
    # at 12.5 km, 250 elements along half the circle: a damping length of the arc stalls
    resolution, cfg['mesh']['resolution'] = cfg['mesh']['resolution'], '12500'
    if ran('PT, annulus at 12.5 km', run(tmp / 'pt', 'ptann125', cfg)):
        expect_compaction('PT, annulus at 12.5 km: one step compacts it as plane strain does',
                          Dynearthsol(str(tmp / 'pt' / 'ptann125')), 0.1, 1e6, 700e3, 2)
    cfg['mesh']['resolution'] = resolution
    cfg['bc'].update(vbc_z0='1', vbc_val_z0='0')
    r = run(tmp / 'pt', 'ptfree', cfg)
    expect('PT, annulus with free-slip arcs: refused', r.returncode == 11 and
           'spheres can both slide' in r.stdout, 'exit %d' % r.returncode)
    if a.exe3d:
        cfg = case(mesh={'zlength': 300e3, 'xlength': 600e3, 'ylength': 600e3, 'resolution': 50e3,
                         'chunk_option': 1},
                   control=dict(PT, gravity=0.1), mat=UNLOADED,
                   bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
        cfg['sim']['modelname'] = 'ptchunk'
        r = run_des(Path(a.exe3d), tmp / 'pt', 'ptchunk', cfg, timeout=600, check=False)
        if ran('PT, chunk', r):
            expect_compaction('PT, chunk with free-slip walls: one step compacts it as a sphere '
                              'does', Dynearthsol(str(tmp / 'pt' / 'ptchunk')), 0.1, 1e6, 700e3, 3)

    try:
        import h5py
    except ImportError:
        print('SKIP PT, turned sector: needs h5py')
        return
    base = dict(control={'gravity': 10}, mat={'rheology_type': 'elastic'},
                bc={'vbc_val_n0': -1e-3, 'vbc_n1': 'ff', 'vbc_val_n1': '[0, 0]'},
                sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('PT, sector seed', run(tmp / 'pt', 'ptseed', case(**base))):
        return
    save = tmp / 'pt' / 'ptseed.save.000000.vtkhdf'
    if not save.is_file():
        print('SKIP PT, turned sector: needs HDF5 output (hdf5=1)')
        return
    turn = math.radians(-52.5)
    rot = np.array([[math.cos(turn), math.sin(turn)], [-math.sin(turn), math.cos(turn)]])
    steps = {}
    for label, angles in (('same', (35, 70)), ('turned', (-17.5, 17.5))):
        folder = tmp / ('pt-' + label)
        folder.mkdir()
        for f in (tmp / 'pt').glob('ptseed.*'):
            shutil.copy2(f, folder / f.name)
        if label == 'turned':
            # every stored vector, the walls' normals and the markers' positions included
            for path in (folder / save.name, folder / 'ptseed.chkpt.000000.vtkhdf'):
                with h5py.File(path, 'r+') as f:
                    names = []
                    f.visititems(lambda name, obj: names.append(name)
                                 if isinstance(obj, h5py.Dataset) else None)
                    for name in names:
                        leaf = name.split('/')[-1]
                        if leaf in ('angle min', 'angle max'):
                            f[name][...] = angles[leaf == 'angle max']
                        elif leaf in TURNED and not f[name].is_virtual:   # a view of another
                            x = f[name][:]
                            xy = x.reshape(-1, 2) if x.ndim == 1 else x
                            xy[:, :2] = xy[:, :2] @ rot.T
                            f[name][...] = xy.reshape(x.shape)
        cfg = case(**dict(base, mesh={'angle_min': angles[0], 'angle_max': angles[1]},
                          control=dict(PT, gravity=10),
                          sim={'is_restarting': 'yes', 'restarting_from_modelname': 'ptseed',
                               'restarting_from_frame': 0, 'max_steps': 1}))
        if not ran('PT, sector %s' % label, run(folder, 'pt', cfg)):
            return
        d = Dynearthsol(str(folder / 'pt'))
        steps[label] = d.read_field(d.frames[-1], 'coordinate') - d.read_field(0, 'coordinate')
    big = np.abs(steps['same']).max()
    off = np.abs(steps['same'] @ rot.T - steps['turned']).max() / big
    expect('PT, sector: turned by 52.5 degrees, its step turns with it', off < 1e-6,
           'off by up to %.3g of the largest displacement, %.3g m' % (off, big))


def wide_sector_poly(path, radius, thickness, half=175, tilt=0, turn=0, split=False, drop=0):
    """A sector from -half to +half degrees, then turned by turn degrees, 35 km of relief on
    its top and the top's nodes packed between -105 and -75 degrees: the top's mean direction
    is not the sector's middle. The bottom arc turned by tilt degrees slants the straight walls
    n0 and n1; split, the walls' upper halves are n2 and n3; the top's end on n1 drop lower."""
    top = np.radians(np.concatenate([np.linspace(-half, -105, 15), np.linspace(-105, -75, 61)[1:],
                                     np.linspace(-75, half, 50)[1:]]))
    bottom = np.radians(np.linspace(-half, half, 71) + tilt)
    rt = radius + 35e3 * np.sin(5 * top)
    rt[[0, -1]] = radius, radius - drop
    top, bottom = top + np.radians(turn), bottom + np.radians(turn)
    pts = np.concatenate([rt[:, None] * np.c_[np.sin(top), np.cos(top)],
                          (radius - thickness) * np.c_[np.sin(bottom), np.cos(bottom)]])
    nt, nb = len(top), len(bottom)
    segs = [(i, i + 1, 32) for i in range(nt - 1)] + \
        [(nt + i, nt + i + 1, 16) for i in range(nb - 1)]
    if split:
        middle = 0.5 * (pts[[nt, nt + nb - 1]] + pts[[0, nt - 1]])
        pts = np.concatenate([pts, middle])
        n = nt + nb
        segs += [(nt, n, 64), (n, 0, 256), (nt + nb - 1, n + 1, 128), (n + 1, nt - 1, 512)]
    else:
        segs += [(nt, 0, 64), (nt + nb - 1, nt - 1, 128)]
    lines = ['%d 2 0 0' % len(pts)] + ['%d %.17g %.17g' % (i, x, z) for i, (x, z) in enumerate(pts)]
    lines += ['%d 1' % len(segs)] + ['%d %d %d %d' % ((k,) + sg) for k, sg in enumerate(segs)]
    inside = (radius - thickness / 2) * np.array([math.sin(math.radians(turn)),
                                                  math.cos(math.radians(turn))])
    lines += ['0', '1', '0 %.17g %.17g 0 -1' % tuple(inside)]
    path.write_text('\n'.join(lines) + '\n')


def check_output(tmp):
    """Every save of a sector (and, with --exe3d, a chunk) carries each node's elevation,
    |x| - outer_radius; 2vtk.py takes the horizon as the initial elevation and the initial
    location as the sector's angle, or the chunk's longitude and latitude (needs scipy)."""
    runs = [('sector', exe, {}, (35, 70))]
    if a.exe3d:
        runs.append(('chunk', Path(a.exe3d),
                     {'chunk_option': 1, 'xlength': 600e3, 'ylength': 400e3, 'resolution': 100e3,
                      'chunk_center_lon': 127.5, 'chunk_center_lat': 36}, None))
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location('des2vtk', HERE.parents[2] / '2vtk.py')
        des2vtk = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(des2vtk)
    except ImportError as e:
        print('SKIP output, 2vtk.py: %s' % e)
        des2vtk = None
    for label, program, mesh, angles in runs:
        cfg = case(mesh=mesh, bc={'vbc_n2': 1, 'vbc_n3': 1} if program != exe else {})
        name = 'out' + label
        cfg['sim']['modelname'] = name
        if not ran('output, %s' % label,
                   run_des(program, tmp / 'out', name, cfg, timeout=600, check=False)):
            continue
        d = Dynearthsol(str(tmp / 'out' / name))
        x = d.read_field(1, 'coordinate')
        try:
            off = np.abs(d.read_field(1, 'elevation') - (np.linalg.norm(x, axis=1) - 1e6)).max()
        except KeyError:
            off = np.inf   # not written
        expect('output, %s: each node\'s elevation is |x| - outer_radius' % label, off < 1e-9,
               'off by up to %.3g m' % off)
        if not np.isfinite(off):
            continue
        if des2vtk is None:
            continue
        des2vtk.output_melting = angles is not None   # 2D only; a 3D spherical run is refused
        point, cell = des2vtk.calculate_derived_data(d, 1)
        des2vtk.output_melting = False
        horizon = point['horizon'][0] - d.read_field(0, 'elevation')
        if angles:
            loc = point['location_angle'][0]
            where = loc.min() >= angles[0] - 1e-9 and loc.max() <= angles[1] + 1e-9
            detail = 'angles %.6g to %.6g degrees' % (loc.min(), loc.max())
        else:
            lon, lat = point['longitude'][0], point['latitude'][0]
            where = abs(lon.mean() - 127.5) < 1 and abs(lat.mean() - 36) < 1
            detail = 'mean longitude %.4g, latitude %.4g degrees' % (lon.mean(), lat.mean())
        expect('output, %s: 2vtk.py gives the initial elevation as the horizon and the initial '
               'location' % label, np.abs(horizon).max() < 1e-6 and where,
               'horizon off by up to %.3g m; %s' % (np.abs(horizon).max(), detail))
        if angles:
            # -melt: the melting index at each element's depth below the top, R - |x| here
            c = x[d.read_field(1, 'connectivity')].mean(axis=1)
            depth = 1e6 - np.linalg.norm(c, axis=1)
            T = d.read_field(1, 'temperature')[d.read_field(1, 'connectivity')].mean(axis=1)
            melt = (T - 273 + depth * 3e-4) - (1120 + 680 / 7e9 * depth * 9.8 * 2900)
            off = np.abs(cell['melting'][0] - melt).max()
            expect('output, sector: 2vtk.py -melt takes the depth along the radius', off < 1e-6,
                   'melting index off by up to %.3g' % off)
            # and below a top with relief in a sector of 350 degrees whose top nodes crowd on
            # one side, with radial walls, with walls slanted by 20 degrees and the top's ends
            # 10 km apart, and turned by 90 degrees with the walls' upper halves n2 and n3, the
            # depth taken along the arc from the top's end on n0; past the top's end on n1, under
            # the slanted wall, that end's
            for k, (tilt, turn, split) in enumerate(((0, 0, False), (20, 0, False), (0, 90, True))):
                wide = 'outwide%d' % k
                wide_sector_poly(tmp / 'out' / (wide + '.poly'), 1e6, 100e3, tilt=tilt, turn=turn,
                                 split=split, drop=10e3 if tilt else 0)
                cfg = case(mesh={'angle_min': turn - 175, 'angle_max': turn + 175, 'zlength': 100e3,
                                 'meshing_option': 90, 'poly_filename': wide + '.poly'})
                cfg['sim']['modelname'] = wide
                what = 'wide sector, walls slanted %d degrees%s' % (
                    tilt, ', turned 90 degrees, tops of the walls n2 and n3' if split else '')
                if not ran('output, ' + what, run_des(exe, tmp / 'out', wide, cfg, timeout=600,
                                                       check=False)):
                    continue
                w = Dynearthsol(str(tmp / 'out' / wide))
                xw, cw = w.read_field(1, 'coordinate'), w.read_field(1, 'connectivity')
                fw, ew = w.read_field(1, 'bcflag').astype(int), w.read_field(1, 'elevation')
                from_n0 = lambda p: np.remainder(np.arctan2(p[:, 0], p[:, 1]) -
                                                 math.radians(turn - 175), 2 * np.pi)
                top = (fw & 32) != 0
                order = np.argsort(from_n0(xw[top]))
                c = xw[cw].mean(axis=1)
                # an element within 30 degrees past the n0 end's angle but outside the straight
                # wall n0 is past the top's other end
                ray = lambda deg, r: r * np.array([math.sin(math.radians(deg)),
                                                   math.cos(math.radians(deg))])
                p0, q0 = ray(turn - 175, 1e6), ray(turn - 175 + tilt, 0.9e6)
                side = lambda p: np.sign((q0[0] - p0[0]) * (p[..., 1] - p0[1]) -
                                         (q0[1] - p0[1]) * (p[..., 0] - p0[0]))
                s_c = from_n0(c)
                inside = ray(turn - 175 + tilt / 2 + 2, 0.95e6)   # next to n0's middle
                s_c[(s_c < np.pi / 6) & (side(c) != side(inside))] += 2 * np.pi
                depth = np.interp(s_c, from_n0(xw[top])[order], ew[top][order]) - \
                    (np.linalg.norm(c, axis=1) - 1e6)
                T = w.read_field(1, 'temperature')[cw].mean(axis=1)
                melt = (T - 273 + depth * 3e-4) - (1120 + 680 / 7e9 * depth * 9.8 * 2900)
                des2vtk.output_melting = True
                _, cell = des2vtk.calculate_derived_data(w, 1)
                des2vtk.output_melting = False
                off = np.abs(cell['melting'][0] - melt)
                expect('output, %s: 2vtk.py -melt follows its top along the arc' % what,
                       off.max() < 1e-6, '%d of %d elements off by more than 1e-6, up to %.3g'
                       % ((off > 1e-6).sum(), len(off), off.max()))
            # and on a mesh with more nodes than an int32 node pair key holds (46341^2 > 2^31)
            cfg = case(mesh={'resolution': 0.9e3})
            cfg['sim']['modelname'] = 'outbig'
            if ran('output, sector of 0.9 km', run_des(exe, tmp / 'out', 'outbig', cfg,
                                                       timeout=600, check=False)):
                b = Dynearthsol(str(tmp / 'out' / 'outbig'))
                xb, cb = b.read_field(0, 'coordinate'), b.read_field(0, 'connectivity')
                top = (b.read_field(0, 'bcflag').astype(int) & 32) != 0
                edges, ends = des2vtk.top_arc(cb, top)
                expect('output, sector of 0.9 km: 2vtk.py finds each top edge and the two ends',
                       len(xb) > 46341 and len(edges) == top.sum() - 1 and len(ends) == 2,
                       '%d nodes, %d of %d top edges, %d ends'
                       % (len(xb), len(edges), top.sum() - 1, len(ends)))
                c = xb[cb].mean(axis=1)
                depth = 1e6 - np.linalg.norm(c, axis=1)
                T = b.read_field(0, 'temperature')[cb].mean(axis=1)
                melt = (T - 273 + depth * 3e-4) - (1120 + 680 / 7e9 * depth * 9.8 * 2900)
                des2vtk.output_melting = True
                _, cell = des2vtk.calculate_derived_data(b, 0)
                des2vtk.output_melting = False
                off = np.abs(cell['melting'][0] - melt).max()
                expect('output, sector of 0.9 km: 2vtk.py -melt takes the depth along the radius',
                       off < 1e-6, 'melting index off by up to %.3g' % off)
                try:
                    r = subprocess.run([sys.executable, str(HERE.parents[2] / '2vtk.py'), '-melt',
                                        '-ncpu', '1', 'outbig', '0', '0'], cwd=tmp / 'out',
                                       capture_output=True, text=True, timeout=300)
                    code = r.returncode
                except subprocess.TimeoutExpired:
                    code = None
                expect('output, sector of 0.9 km: 2vtk.py -melt converts it', code == 0,
                       'exit %s' % code)
        else:
            # refused before a frame is converted, not in a worker the converter waits for
            try:
                r = subprocess.run([sys.executable, str(HERE.parents[2] / '2vtk.py'), '-melt',
                                    '-ncpu', '1', name, '0', '1'], cwd=tmp / 'out',
                                   capture_output=True, text=True, timeout=120)
                code, said = r.returncode, 'a 3D spherical run has none' in r.stderr
            except subprocess.TimeoutExpired:
                code, said = None, False
            written = sorted(p.name for p in (tmp / 'out').glob(name + '.0*.vt*'))
            expect('output, chunk: 2vtk.py -melt stops at once', code not in (0, None) and said
                   and not written, 'exit %s, %d files written' % (code, len(written)))
            # also where only some selected frames carry the elevation (a copy of the run with
            # it taken out of frame 1): in each mode, before a frame is converted or updated
            try:
                import h5py
            except ImportError:
                h5py = None
            if h5py is None or not (tmp / 'out' / (name + '.save.000001.vtkhdf')).is_file():
                print('SKIP output, 2vtk.py -melt on mixed frames: needs h5py and HDF5 output')
                continue
            for f in (tmp / 'out').glob(name + '.*'):
                shutil.copy2(f, tmp / 'out' / f.name.replace(name, 'mix' + name, 1))
            with h5py.File(tmp / 'out' / ('mix' + name + '.save.000001.vtkhdf'), 'r+') as f:
                for key in ('elevation', 'VTKHDF/grid/PointData/elevation'):
                    if key in f:
                        del f[key]
            frames = [tmp / 'out' / ('mix%s.save.%06d.vtkhdf' % (name, k)) for k in (0, 1)]
            digest = lambda: [hashlib.sha256(f.read_bytes()).hexdigest() for f in frames]
            before = digest()
            for mode in ([], ['-u'], ['-hdf']):
                try:
                    r = subprocess.run([sys.executable, str(HERE.parents[2] / '2vtk.py')] + mode +
                                       ['-melt', '-ncpu', '1', 'mix' + name, '0', '1'],
                                       cwd=tmp / 'out', capture_output=True, text=True, timeout=120)
                    code, said = r.returncode, 'a 3D spherical run has none' in r.stderr
                except subprocess.TimeoutExpired:
                    code, said = None, False
                written = sorted((tmp / 'out').glob('mix' + name + '.0*.vt*')) + \
                    sorted((tmp / 'out').glob('mix' + name + '*.series'))
                same = digest() == before
                expect('output, chunk: 2vtk.py %s-melt on frames with and without the elevation '
                       'stops first' % ''.join(m + ' ' for m in mode),
                       code not in (0, None) and said and not written and same,
                       'exit %s, %s, %d files written, frames %s'
                       % (code, 'refused' if said else 'no refusal', len(written),
                          'unchanged' if same else 'changed'))


def check_option13(tmp):
    # both walls pushed in, 0.3 m a step, enough to put a corner projected onto its wall
    # (0.3 m)^2 / (2 x 850 km) = 5e-8 m inside the bottom arc; every step remeshes
    cfg = case(sim={'max_steps': 4, 'has_output_during_remeshing': 'yes'},
               mesh={'remeshing_option': 13, 'min_quality': 0.99},
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_val_n0': -3e-4, 'vbc_val_n1': -3e-4, 'vbc_z0': 0,
                   'has_winkler_foundation': 'yes'})
    if not ran('option 13 with n0 and n1 pushed in', run(tmp / 'o13', 'o13', cfg)):
        return
    d = Dynearthsol(str(tmp / 'o13' / 'o13'))
    top, bottom = off_spheres(d, 0, 1e6, 150e3)
    expect('option 13: the sector starts with its top and bottom on their arcs',
           max(top, bottom) < 1e-6, 'top %.3g m, bottom %.3g m off' % (top, bottom))
    frames = after_remesh(d)
    worst = np.max([sum(wall_offsets(d, fr)[0]) for fr in frames]) if frames else np.inf
    corner = np.max([wall_offsets(d, fr)[1] for fr in frames]) if frames else np.inf
    expect('option 13: both pushed walls are back on their radial lines after each remesh',
           worst < 1e-6, 'largest offset %.3g m after %d remeshes (a step pushes 0.3 m)'
           % (worst, len(frames)))
    expect('option 13: the walls\' bottom corners are on the bottom arc after each remesh',
           corner < 1e-8, 'largest %.3g m off' % corner)

    # the same, restarted at step 2 (the walls' radial normals and side profiles read back): it
    # ends where the run does at step 4, to the rounding of the coordinates (bit for bit on a CPU;
    # a GPU build rounds a few positions differently after a restart)
    cfg['sim'].update({'has_output_during_remeshing': 'no', 'checkpoint_frame_interval': '1'})
    if not ran('option 13, checkpointed', run(tmp / 'o13', 'o13s', cfg)):
        return
    cfg['sim'].update({'is_restarting': 'yes', 'restarting_from_modelname': 'o13s',
                       'restarting_from_frame': '2'})
    if not ran('option 13 restarted at step 2', run(tmp / 'o13', 'o13r', cfg)):
        return
    full, again = (Dynearthsol(str(tmp / 'o13' / n)) for n in ('o13s', 'o13r'))
    diff = {f: np.abs(full.read_field(full.frames[-1], f) - again.read_field(again.frames[-1], f)).max()
            for f in ('coordinate', 'displacement', 'stress', 'temperature')}
    ulp = 4 * np.spacing(1e6)   # the sector's outer radius
    within = {f: 4 * np.spacing(np.abs(full.read_field(full.frames[-1], f)).max())
              for f in ('stress', 'temperature')}
    expect('option 13: a restart at step 2 ends where the run does at step 4, to 4 ulp of the radius '
           '(stress and temperature of their largest values)',
           full.steps[-1] == again.steps[-1] and max(diff['coordinate'], diff['displacement']) <= ulp
           and all(diff[f] <= within[f] for f in within),
           'step %d / %d; coordinate %.3g m, displacement %.3g m, stress %.3g Pa, temperature '
           '%.3g K apart' % (full.steps[-1], again.steps[-1], diff['coordinate'],
                             diff['displacement'], diff['stress'], diff['temperature']))

    # option 12 turns n0 through its top corner; a restart under 13 brings it back to 35 degrees
    cfg = case(sim={'max_steps': 2, 'checkpoint_frame_interval': 1},
               mesh={'remeshing_option': 12, 'min_quality': 0.99},
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_n0': 3, 'vbc_val_n0': -1e-3, 'vbc_z0': 0})
    if not ran('option 12 with n0 pushed in', run(tmp / 'o12', 'o12', cfg)):
        return
    cfg = case(sim={'max_steps': 3, 'has_output_during_remeshing': 'yes', 'is_restarting': 'yes',
                    'restarting_from_modelname': 'o12', 'restarting_from_frame': 2},
               mesh={'remeshing_option': 13, 'min_quality': 0.99},
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_n0': 3, 'vbc_val_n0': 0, 'vbc_z0': 0})
    if not ran('option 13 restarted from option 12', run(tmp / 'o12', 'o12to13', cfg)):
        return
    d = Dynearthsol(str(tmp / 'o12' / 'o12to13'))
    frames = after_remesh(d)
    worst = np.max([wall_offsets(d, fr)[0][0] for fr in frames]) if frames else np.inf
    expect('option 13 after option 12: n0 is back on its radial line at angle_min',
           worst < 1e-6, 'largest offset %.3g m after %d remeshes' % (worst, len(frames)))


def check_chunk(tmp):
    radius, thickness, xl, yl = 6371e3, 300e3, 1200e3, 800e3
    vol = {}
    for az in (0, 30):
        cfg = case(sim={'max_steps': 1, 'checkpoint_frame_interval': 1},
                   mesh={'outer_radius': radius, 'zlength': thickness, 'xlength': xl, 'ylength': yl,
                         'resolution': 100e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
                         'chunk_center_lat': 36, 'chunk_azimuth': az},
                   bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
        name = 'gc%d' % az
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), tmp / 'gc', name, cfg, timeout=600, check=False)
        if not ran('chunk, azimuth %d' % az, r):
            return
        d = Dynearthsol(str(tmp / 'gc' / name))
        x = d.read_field(0, 'coordinate')
        c = d.read_field(0, 'connectivity')
        f = d.read_field(0, 'bcflag').astype(int)
        p, q, s, w = (x[c[:, i]] for i in range(4))
        vol[az] = np.abs(np.einsum('ij,ij->i', q - p, np.cross(s - p, w - p))).sum() / 6
        off = max(np.abs(x[(f & bit) != 0] @ np.linalg.svd(x[(f & bit) != 0], full_matrices=False)[2][-1]).max()
                  for bit in (64, 128, 256, 512))
        expect('chunk, azimuth %d: its four walls are on planes through the centre' % az,
               off < 1e-6 and not (f & 12).any(), 'largest offset %.3g m' % off)
        top, bottom = off_spheres(d, 0, radius, thickness)
        expect('chunk, azimuth %d: it starts with its top and bottom on their spheres' % az,
               max(top, bottom) < 1e-6, 'top %.3g m, bottom %.3g m off' % (top, bottom))
    ta, tb = math.tan(0.5 * xl / radius), math.tan(0.5 * yl / radius)
    exact = 4 * math.atan(ta * tb / math.sqrt(1 + ta**2 + tb**2)) * (radius**3 - (radius - thickness)**3) / 3
    expect('chunk: its volume is the great-circle rectangle\'s, at any azimuth',
           abs(vol[30] / exact - 1) < 1e-3 and abs(vol[0] / vol[30] - 1) < 1e-12,
           'volume / exact - 1 = %.3g; azimuths 0 and 30 differ by %.3g'
           % (vol[30] / exact - 1, vol[0] / vol[30] - 1))
    cfg = case(sim={'max_steps': 2, 'is_restarting': 'yes', 'restarting_from_modelname': 'gc30',
                    'restarting_from_frame': 1},
               mesh={'outer_radius': radius, 'zlength': thickness, 'xlength': xl, 'ylength': yl,
                     'resolution': 100e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
                     'chunk_center_lat': 36, 'chunk_azimuth': 40},
               bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
    cfg['sim']['modelname'] = 'gcturned'
    r = run_des(Path(a.exe3d), tmp / 'gc', 'gcturned', cfg, timeout=600, check=False)
    expect('chunk: a restart that turns the chunk exits 22', r.returncode == 22,
           'exit %d' % r.returncode)

    # lithostatic from the start; every 5th step remeshes (min_quality 0.99) and puts the bottom
    # back on its sphere
    cfg = case(sim={'max_steps': 15, 'output_step_interval': 5, 'has_output_during_remeshing': 'yes'},
               mesh={'outer_radius': radius, 'zlength': thickness, 'xlength': xl, 'ylength': yl,
                     'resolution': 100e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
                     'chunk_center_lat': 36, 'chunk_azimuth': 30, 'remeshing_option': 1,
                     'quality_check_step_interval': 5, 'min_quality': 0.99},
               control={'gravity': 10, 'has_moving_mesh': 'yes'},
               bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
    cfg['sim']['modelname'] = 'gcremesh'
    r = run_des(Path(a.exe3d), tmp / 'gc', 'gcremesh', cfg, timeout=600, check=False)
    if not ran('chunk remeshed every 5 steps', r):
        return
    d = Dynearthsol(str(tmp / 'gc' / 'gcremesh'))
    rho, g = 3300, 10
    frames = after_remesh(d)
    after = [lithostatic_rms(d, fr, radius, thickness, rho, g) for fr in frames]
    worst = max(after) if after else np.inf
    expect('chunk: a remesh keeps the lithostatic pressure (rms error below 1e-3 rho g H)',
           len(after) > 0 and worst < 1e-3, '%d remeshes, rms error after them up to %.3g'
           % (len(after), worst))
    off = [off_spheres(d, fr, radius, thickness)[1] for fr in frames]
    expect('chunk: option 1 keeps the bottom on its sphere',
           len(off) > 0 and max(off) < 1e-6, 'largest offset %.3g m' % (max(off) if off else np.inf))


def octahedra_poly(path, outer, inner):
    """A full shell between two octahedra centred at the origin: z1 (32) outside, z0 (16) inside."""
    dirs = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    faces = ((0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4), (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5))
    lines = ['12 3 0 0']
    for k, r in enumerate((outer, inner)):
        lines += ['%d %.17g %.17g %.17g' % (6 * k + i, r * u, r * v, r * w)
                  for i, (u, v, w) in enumerate(dirs)]
    lines.append('16 1')
    for k, flag in ((0, 32), (1, 16)):
        for f in faces:
            lines += ['1 0 %d' % flag, '3 %d %d %d' % tuple(6 * k + v for v in f)]
    t = (outer + inner) / 6   # t (1, 1, 1) lies between the two
    lines += ['0', '1', '0 %.17g %.17g %.17g 0 %.17g' % (t, t, t, 1e-3 * outer**3)]
    path.write_text('\n'.join(lines) + '\n')


def check_shell(tmp):
    """mesh.chunk_option 2, the full shell: it starts with its spheres where they belong and no
    walls; lithostatic, it keeps its pressure through forced remeshes; with free-slip spheres a
    rigid rotation added to its checkpoint's velocity is gone after one step."""
    radius, thickness = 6371e3, 2890e3
    mesh = {'outer_radius': radius, 'zlength': thickness, 'resolution': 500e3, 'chunk_option': 2}
    cfg = case(sim={'max_steps': 15, 'output_step_interval': 5, 'has_output_during_remeshing': 'yes'},
               mesh=dict(mesh, remeshing_option=1, quality_check_step_interval=5, min_quality=0.99),
               control={'gravity': 10, 'has_moving_mesh': 'yes'})
    cfg['sim']['modelname'] = 'shell'
    r = run_des(Path(a.exe3d), tmp / 'shell', 'shell', cfg, timeout=600, check=False)
    if not ran('shell remeshed every 5 steps', r):
        return
    d = Dynearthsol(str(tmp / 'shell' / 'shell'))
    x = d.read_field(0, 'coordinate')
    c = d.read_field(0, 'connectivity')
    f = d.read_field(0, 'bcflag').astype(int)
    p, q, u, w = (x[c[:, i]] for i in range(4))
    vol = np.abs(np.einsum('ij,ij->i', q - p, np.cross(u - p, w - p))).sum() / 6
    exact = 4 * math.pi * (radius**3 - (radius - thickness)**3) / 3
    top, bottom = off_spheres(d, 0, radius, thickness)
    expect('shell: it starts with its spheres where they belong and no walls',
           max(top, bottom) < 1e-6 and not (f & ~(16 | 32)).any() and (f & 16).any() and (f & 32).any(),
           'top %.3g m, bottom %.3g m off; other boundary flags %s'
           % (top, bottom, sorted(set(np.unique(f & ~(16 | 32))) - {0})))
    expect('shell: its volume is the shell\'s, to its flat facets (below 1%)',
           abs(vol / exact - 1) < 1e-2, 'volume / exact - 1 = %.3g' % (vol / exact - 1))
    rho, g = 3300, 10
    frames = after_remesh(d)
    after = [lithostatic_rms(d, fr, radius, thickness, rho, g) for fr in frames]
    off = [off_spheres(d, fr, radius, thickness)[1] for fr in frames]

    # read from a .poly, the shell keeps its cavity
    poly = tmp / 'shell' / 'octahedra.poly'
    octahedra_poly(poly, 1e6, 5e5)
    pcfg = case(mesh={'outer_radius': 1e6, 'zlength': 5e5, 'resolution': 100e3, 'chunk_option': 2,
                      'meshing_option': 90, 'poly_filename': poly})
    pcfg['sim']['modelname'] = 'shellpoly'
    if ran('shell from a .poly', run_des(Path(a.exe3d), tmp / 'shell', 'shellpoly', pcfg,
                                          timeout=600, check=False)):
        dp = Dynearthsol(str(tmp / 'shell' / 'shellpoly'))
        xp = dp.read_field(0, 'coordinate')
        p, q, u, w = (xp[dp.read_field(0, 'connectivity')[:, i]] for i in range(4))
        vp = np.abs(np.einsum('ij,ij->i', q - p, np.cross(u - p, w - p))).sum() / 6
        expect('shell: one read from a .poly keeps its cavity (two octahedra, 4/3 (R^3 - r^3))',
               abs(vp / (4 * (1e18 - 1.25e17) / 3) - 1) < 1e-9,
               'volume %.6g m^3 (filled: %.6g)' % (vp, 4e18 / 3))
    # MMG's refinement of the initial mesh would move that boundary, which has nothing to be
    # checked against: refused
    pcfg['mesh']['use_mmg_init'] = 'yes'
    pcfg['sim']['modelname'] = 'shellpolymmg'
    r = run_des(Path(a.exe3d), tmp / 'shell', 'shellpolymmg', pcfg, timeout=600, check=False)
    expect('shell: a .poly with mesh.use_mmg_init is refused',
           r.returncode == 11 and 'use mesh.use_mmg_init = no' in r.stdout, 'exit %d' % r.returncode)
    expect('shell: a remesh keeps the lithostatic pressure (rms error below 1e-3 rho g H) and the '
           'bottom on its sphere', len(after) > 0 and max(after) < 1e-3 and max(off) < 1e-6,
           '%d remeshes, rms error after them up to %.3g, bottom up to %.3g m off'
           % (len(after), max(after) if after else np.inf, max(off) if off else np.inf))

    try:
        import h5py
    except ImportError:
        print('SKIP shell rotation: needs h5py')
        return
    cfg = case(mesh=mesh, bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    cfg['sim']['modelname'] = 'shellseed'
    if not ran('shell rotation seed', run_des(Path(a.exe3d), tmp / 'shell', 'shellseed', cfg,
                                              timeout=600, check=False)):
        return
    save = tmp / 'shell' / 'shellseed.save.000000.vtkhdf'
    if not save.is_file():
        print('SKIP shell rotation: needs HDF5 output (hdf5=1)')
        return
    omega = 1e-9 * np.array([0.3, 0.5, 0.8])   # rad/s, a tilted axis
    with h5py.File(save, 'r+') as fh:
        x = fh['coordinate'][:]
        fh['velocity'][:] = np.cross(omega, x)
        if 'VTKHDF/grid/PointData/velocity' in fh:
            fh['VTKHDF/grid/PointData/velocity'][:] = np.cross(omega, x)
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='shellseed',
                      restarting_from_frame='0', max_steps='1', modelname='shellturned')
    if not ran('shell rotation, turned', run_des(Path(a.exe3d), tmp / 'shell', 'shellturned', cfg,
                                                 timeout=600, check=False)):
        return
    d = Dynearthsol(str(tmp / 'shell' / 'shellturned'))
    left = np.abs(d.read_field(d.frames[-1], 'velocity')).max()
    speed = np.linalg.norm(omega) * radius
    expect('shell: a rigid rotation of a free-slip shell is gone after one step',
           left < 1e-9 * speed, 'largest velocity left %.3g m/s of %.3g' % (left, speed))


def check_held_spheres(tmp):
    """Free-slip spheres held at their radii stay on them through forced remeshes, with the top
    and bottom nodes pinned (the default) and unpinned (mesh.mmg_remesh_pin_surface = no): a
    remesh that moves their nodes puts them back."""
    runs = [('annulus', exe, 1e6, 150e3, {'angle_min': 0, 'angle_max': 360, 'resolution': 25e3})]
    if a.exe3d:
        runs.append(('shell', Path(a.exe3d), 6371e3, 2890e3,
                     {'outer_radius': 6371e3, 'zlength': 2890e3, 'resolution': 500e3,
                      'chunk_option': 2}))
    for what, program, radius, thickness, mesh, pinned in [r + (p,) for r in runs
                                                         for p in (True, False)]:
        cfg = case(sim={'max_steps': 15, 'output_step_interval': 5,
                        'has_output_during_remeshing': 'yes'},
                   mesh=dict(mesh, remeshing_option=1, quality_check_step_interval=5,
                             min_quality=0.99, **({} if pinned else
                                                  {'mmg_remesh_pin_surface': 'no'})),
                   control={'gravity': 10, 'has_moving_mesh': 'yes'},
                   bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0})
        name = 'held%s%s' % (what, '' if pinned else 'free')
        cfg['sim']['modelname'] = name
        label = 'held spheres, %s%s' % (what, '' if pinned else ', top and bottom unpinned')
        if not ran(label, run_des(program, tmp / 'held', name, cfg, timeout=600, check=False)):
            continue
        d = Dynearthsol(str(tmp / 'held' / name))
        frames = after_remesh(d)
        off = [off_spheres(d, fr, radius, thickness) for fr in frames]
        top = max(o[0] for o in off) if off else np.inf
        bottom = max(o[1] for o in off) if off else np.inf
        expect('%s: top and bottom on their spheres after each remesh' % label,
               len(frames) > 0 and max(top, bottom) < 1e-6 * radius / 1e6,
               '%d remeshes, top up to %.3g m, bottom up to %.3g m off'
               % (len(frames), top, bottom))
    # a top moved out by 1 m, then held from a restart, stays at its new radius through a remesh
    mesh = {'angle_min': 0, 'angle_max': 360, 'zlength': 100e3}
    cfg = case(sim={'max_steps': 1, 'checkpoint_frame_interval': 1},
               mesh=mesh, control={'has_moving_mesh': 'yes'},
               bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 1e-3})
    cfg['sim']['modelname'] = 'heldseed'
    if ran('held spheres, top moved out by 1 m',
           run_des(exe, tmp / 'held', 'heldseed', cfg, timeout=600, check=False)):
        cfg = case(sim={'max_steps': 2, 'has_output_during_remeshing': 'yes',
                        'is_restarting': 'yes', 'restarting_from_modelname': 'heldseed',
                        'restarting_from_frame': 1},
                   mesh=dict(mesh, remeshing_option=0, min_quality=0.99),
                   control={'has_moving_mesh': 'yes'},
                   bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0})
        cfg['sim']['modelname'] = 'heldmoved'
        if ran('held spheres, then held from a restart',
               run_des(exe, tmp / 'held', 'heldmoved', cfg, timeout=600, check=False)):
            d = Dynearthsol(str(tmp / 'held' / 'heldmoved'))
            top = lambda fr: d.read_field(fr, 'elevation')[
                (d.read_field(fr, 'bcflag').astype(int) & 32) != 0]
            frames = after_remesh(d)
            e = top(frames[-1]) if frames else np.zeros(1)
            expect('held spheres, a top held from a restart stays at its radius through a remesh',
                   len(frames) > 0 and np.abs(e - 1).max() < 1e-6,
                   '%d remeshes, top elevation %.6g to %.6g m (1 m before)'
                   % (len(frames), e.min(), e.max()))
    # an imported top held at rest keeps its relief (35 km, and 25 cm) through a remesh
    for height in (35e3, 0.25):
        name = 'heldrelief%g' % height
        poly = tmp / 'held' / (name + '.poly')
        annulus_poly(poly, 1e6, height)
        cfg = case(sim={'max_steps': 1, 'has_output_during_remeshing': 'yes'},
                   mesh={'meshing_option': 90, 'poly_filename': poly, 'zlength': 100e3,
                         'angle_min': 0, 'angle_max': 360, 'remeshing_option': 0,
                         'min_quality': 0.99},
                   control={'has_moving_mesh': 'yes'},
                   bc={'vbc_z0': 3, 'vbc_val_z0': 0, 'vbc_z1': 3, 'vbc_val_z1': 0})
        cfg['sim']['modelname'] = name
        label = 'held spheres, imported top with %g m of relief' % height
        if not ran(label, run_des(exe, tmp / 'held', name, cfg, timeout=600, check=False)):
            continue
        d = Dynearthsol(str(tmp / 'held' / name))
        relief = lambda fr: np.abs(d.read_field(fr, 'elevation')[
            (d.read_field(fr, 'bcflag').astype(int) & 32) != 0]).max()
        frames = after_remesh(d)
        kept = relief(frames[-1]) / relief(0) if frames else 0
        expect('%s: a remesh keeps it' % label, kept > 0.9,
               '%d remeshes, largest |elevation| %.4g m of %.4g m'
               % (len(frames), relief(frames[-1]) if frames else 0, relief(0)))
    # a sector pushed in through n0 slides its held top and bottom along them, by up to 70 m a
    # step (inertial_scaling 100): each node keeps its radius, and a remesh keeps the sphere's.
    # Where n0 meets them, n0 holding its normal (code 1) moves the node in with the rest of n0
    # and the sphere keeps its radius; n0 holding every component (3, with MMG free to move the
    # top and bottom nodes) takes the node as it takes the rest of n0, off the sphere, and the
    # rest of the sphere stays one.
    for code, pin in ((1, 'yes'), (3, 'no')):
        name = 'heldslide%d' % code
        cfg = case(sim={'max_steps': 20, 'output_step_interval': 10,
                        'has_output_during_remeshing': 'yes'},
                   mesh={'remeshing_option': 0, 'quality_check_step_interval': 10,
                         'min_quality': 0.99, 'mmg_remesh_pin_surface': pin},
                   control={'has_moving_mesh': 'yes', 'fixed_dt': 0, 'inertial_scaling': 100},
                   bc={'vbc_n0': code, 'vbc_val_n0': 1e-9, 'vbc_z0': 1, 'vbc_val_z0': 0,
                       'vbc_z1': 1, 'vbc_val_z1': 0})
        cfg['sim']['modelname'] = name
        label = 'held spheres, a sector pushed in through n0 (code %d)' % code
        if not ran(label, run_des(exe, tmp / 'held', name, cfg, timeout=600, check=False)):
            continue
        d = Dynearthsol(str(tmp / 'held' / name))
        # the nodes of sphere bit checked: with code 3, those off n0
        held = lambda f, bit: ((f & bit) != 0) & (((f & 64) == 0) if code == 3 else True)
        off = 0
        for fr in d.frames:
            r = np.linalg.norm(d.read_field(fr, 'coordinate'), axis=1)
            f = d.read_field(fr, 'bcflag').astype(int)
            off = max(off, np.abs(r[held(f, 32)] - 1e6).max(), np.abs(r[held(f, 16)] - 850e3).max())
        slid = np.linalg.norm(d.read_field(1, 'displacement')[
            held(d.read_field(1, 'bcflag').astype(int), 32)], axis=1).max()
        expect('%s: top and bottom%s keep their radii as the top slides'
               % (label, ' off n0' if code == 3 else ''),
               len(after_remesh(d)) > 0 and off < 1e-6 and slid > 100,
               'top nodes slid up to %.3g m in 10 steps, %d remeshes, up to %.3g m off'
               % (slid, len(after_remesh(d)), off))
        corner_steps(d, label, code)
    # n0 slanted (top 35-70, bottom 55-90 degrees, the top's nodes only at the corners of the
    # .poly, on its circle) and holding every component: a node it shares with the held top
    # moves as the rest of n0, though that takes it off the top's radius, and a remesh (MMG free
    # to move the top and bottom nodes) leaves it where n0 took it
    poly = tmp / 'held' / 'slanted.poly'
    slanted_sector_poly(poly, 1e6, 100e3, (35, 70), (55, 90))
    cfg = case(sim={'max_steps': 10, 'output_step_interval': 5,
                    'has_output_during_remeshing': 'yes'},
               mesh={'meshing_option': 90, 'poly_filename': poly, 'zlength': 100e3,
                     'resolution': 100e3, 'min_angle': 0, 'remeshing_option': 0,
                     'quality_check_step_interval': 5, 'min_quality': 0.99,
                     'mmg_remesh_pin_surface': 'no'},
               control={'has_moving_mesh': 'yes', 'fixed_dt': 1},
               bc={'vbc_n0': 3, 'vbc_val_n0': 1e-4, 'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1,
                   'vbc_val_z1': 0})
    cfg['sim']['modelname'] = 'heldslant'
    label = 'held spheres, n0 slanted holding every component'
    if ran(label, run_des(exe, tmp / 'held', 'heldslant', cfg, timeout=600, check=False)):
        d = Dynearthsol(str(tmp / 'held' / 'heldslant'))
        corner_steps(d, label, 3)
        moved = 0
        for after in after_remesh(d):
            before = d.frames[d.steps.index(d.steps[d.frames.index(after)])]
            corners = []
            for fr in (before, after):
                f = d.read_field(fr, 'bcflag').astype(int)
                corners.append(d.read_field(fr, 'coordinate')[((f & 64) != 0) & ((f & 48) != 0)])
            moved = max(moved, np.linalg.norm(corners[1][:, None] - corners[0][None],
                                              axis=2).min(axis=1).max())
        expect('%s: a remesh leaves the nodes n0 shares with the top and bottom' % label,
               len(after_remesh(d)) > 0 and moved < 1e-8,
               '%d remeshes, moved up to %.3g m' % (len(after_remesh(d)), moved))
    # a wall holding every component at rest keeps its nodes on the held spheres: they, and the
    # nodes the mesher adds between them, go back on the spheres with the rest. A great-circle
    # chunk's n0, and a lon/lat chunk's parallels y0 and y1. Moving, slowly (50 nm before the
    # first remesh), n0 carries its nodes on a sphere onto another: they, and the nodes the
    # mesher adds between them, go to the radius they share, the rest back on the spheres.
    great = {'xlength': 1200e3, 'ylength': 800e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
             'chunk_center_lat': 36, 'chunk_azimuth': 30}
    chunks = [('a great-circle chunk with n0', 64, great, 0,
               {'vbc_n0': 3, 'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0}),
              ('a lon/lat chunk with y0 and y1', 12,
               {'chunk_option': 0, 'lon_min': 120, 'lon_max': 135, 'lat_min': 30, 'lat_max': 42},
               0, {'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0}),
              ('a great-circle chunk with n0', 64, great, 1e-8,
               {'vbc_n0': 3, 'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})]
    for k, (what, walls, mesh, push, bc) in enumerate(chunks if a.exe3d else []):
        cfg = case(sim={'max_steps': 15, 'output_step_interval': 5,
                        'has_output_during_remeshing': 'yes'},
                   mesh=dict(mesh, outer_radius=6371e3, zlength=300e3, resolution=100e3,
                             remeshing_option=0, quality_check_step_interval=5,
                             min_quality=0.99, mmg_remesh_pin_surface='no'),
                   control={'has_moving_mesh': 'yes', 'fixed_dt': 1, 'inertial_scaling': 100},
                   bc=dict(bc, vbc_val_n0=push, vbc_z0=1, vbc_val_z0=0, vbc_z1=1, vbc_val_z1=0))
        name = 'heldrest%d' % k
        cfg['sim']['modelname'] = name
        label = 'held spheres, %s holding every component %s' % (
            what, 'moving in at %g m/s' % push if push else 'at rest')
        if not ran(label, run_des(Path(a.exe3d), tmp / 'held', name, cfg, timeout=600,
                                  check=False)):
            continue
        d = Dynearthsol(str(tmp / 'held' / name))
        off = spread = kept = 0
        shared = {}   # by frame and side: the radius of n0's nodes on that sphere
        for fr in d.frames:
            r = np.linalg.norm(d.read_field(fr, 'coordinate'), axis=1)
            f = d.read_field(fr, 'bcflag').astype(int)
            on = (f & walls) != 0
            if push:
                for side in (16, 32):
                    rw = r[((f & side) != 0) & on]
                    spread = max(spread, rw.max() - rw.min())
                    shared[fr, side] = rw
            keep = ((f & 48) != 0) & (~on if push else True)
            off = max(off, np.abs(r - np.where((f & 32) != 0, 6371e3, 6071e3))[keep].max())
        # a remesh keeps the radius they shared just before it, at the same time
        for after in after_remesh(d) if push else []:
            before = d.frames[d.steps.index(d.steps[d.frames.index(after)])]
            for side in (16, 32):
                kept = max(kept, np.abs(shared[after, side] -
                                        np.median(shared[before, side])).max())
        expect('%s: top and bottom%s on their spheres%s' % (
                   label, ' off n0' if push else ', the walls\' nodes included,',
                   ', the nodes n0 shares with each on the radius they shared before each remesh'
                   if push else ''),
               len(after_remesh(d)) > 0 and off < 1e-6 and spread < 1e-6 and kept < 1e-6,
               '%d remeshes, up to %.3g m off%s' % (
                   len(after_remesh(d)), off,
                   ', n0\'s nodes on each %.3g m apart, %.3g m from that radius'
                   % (spread, kept) if push else ''))
    # n0 moving has carried its top line 12 km down (its first frame edited so): a restart that
    # remeshes at once keeps the line there, the check after the remesh leaving out the nodes
    # a moving wall put at its own radius.
    seed = tmp / 'held' / 'heldrest2'
    h5py = None
    if a.exe3d and not Path(str(seed) + '.save.000000.vtkhdf').is_file():
        print('SKIP held spheres, n0 restarted 12 km down: needs HDF5 output (edits a saved frame)')
    elif a.exe3d:
        try:
            import h5py
        except ImportError:
            print('SKIP held spheres, n0 restarted 12 km down: needs h5py')
        if h5py:
            for ext in ('info', 'save.000000.vtkhdf', 'chkpt.000000.vtkhdf', 'manifest'):
                shutil.copyfile('%s.%s' % (seed, ext), tmp / 'held' / ('heldlow.' + ext))
            with h5py.File(tmp / 'held' / 'heldlow.save.000000.vtkhdf', 'r+') as f:
                x = f['coordinate'][:]
                b = f['bcflag'][:].reshape(-1).astype(int)
                x[((b & 32) != 0) & ((b & 64) != 0)] *= 1 - 12e3 / 6371e3
                f['coordinate'][:] = x
                if 'VTKHDF/grid/Points' in f:
                    f['VTKHDF/grid/Points'][:] = x
            cfg['sim'].update(modelname='heldlowrun', max_steps='1', output_step_interval='1',
                              is_restarting='yes', restarting_from_modelname='heldlow',
                              restarting_from_frame='0')
            cfg['mesh']['quality_check_step_interval'] = '1'
            r = run_des(Path(a.exe3d), tmp / 'held', 'heldlowrun', cfg, timeout=600, check=False)
            expect('held spheres, n0 restarted with its top line 12 km down: a remesh, and no '
                   'stop by the sphere check', r.returncode == 0 and 'Remeshing finished'
                   in r.stdout, 'exit %d' % r.returncode)


def corner_steps(d, label, code):
    """Where n0 meets the top or bottom, the step to frame 1 against the rest of n0's (or, with
    no other node on n0, n0's velocity times the time): along n0's normal for code 1, whole for
    code 3."""
    x0 = d.read_field(0, 'coordinate')
    f = d.read_field(0, 'bcflag').astype(int)
    n0 = np.linalg.svd(x0[(f & 64) != 0] - x0[(f & 64) != 0].mean(axis=0),
                       full_matrices=False)[2][-1]
    step = d.read_field(1, 'coordinate') - x0
    wall = d.read_field(1, 'velocity')[(f & 64) != 0].mean(axis=0) * d.time[1]
    if code == 1:
        step, wall = (step @ n0)[:, None], np.array([wall @ n0])
    edge = ((f & 64) != 0) & ((f & 48) != 0)
    rest = ((f & 64) != 0) & ((f & 48) == 0)
    rest = np.median(step[rest], axis=0) if rest.any() else wall
    gap = np.linalg.norm(step[edge] - rest, axis=1) if edge.any() else np.array([np.inf])
    expect('%s: where n0 meets the top and bottom, the node %s the rest of n0' % (
               label, 'moves in with' if code == 1 else 'steps as'),
           gap.max() < 1e-8, '%d nodes, %.3g m from the rest of n0 (its step %.6g m)'
           % (edge.sum(), gap.max(), np.linalg.norm(rest)))

def check_option13_taper(tmp):
    # n0 held moving in at 1e-9 m/s, tapered to 0 at the bottom over 150 km (code 3): in one step
    # every n0 node off the bottom moved in, by up to a micron, and must be restored as inflow
    cfg = case(sim={'max_steps': 1, 'has_output_during_remeshing': 'yes'},
               mesh={'remeshing_option': 13, 'min_quality': 0.99, 'meshing_verbosity': 0},
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_n0': 3, 'vbc_val_n0': -1e-9, 'vbc_val_n1': 0, 'vbc_z0': 0,
                   'has_winkler_foundation': 'yes', 'bottom_shear_zone_thickness': 150e3})
    if not ran('option 13, n0 tapered, pushed in a micron', run(tmp / 'o13t', 'o13t', cfg)):
        return
    d = Dynearthsol(str(tmp / 'o13t' / 'o13t'))
    f = d.read_field(d.frames[-1], 'bcflag').astype(int)
    on = ((f & 64) != 0) & ((f & 16) == 0)
    rep = [l for l in (tmp / 'o13t' / 'o13t.log').read_text().splitlines()
           if '[restore]' in l and 'in through n0' in l]
    nodes = int(rep[0].split('[restore]')[1].split()[0]) if rep else 0
    expect('option 13: a tapered n0 pushed in a micron restores its nodes off the bottom',
           nodes >= on.sum(), '%d of %d n0 nodes off the bottom restored' % (nodes, on.sum()))
    # each came in by the push times the taper at its height above the bottom (all 150 km here)
    x0 = d.read_field(0, 'coordinate')
    wall = x0[(d.read_field(0, 'bcflag').astype(int) & 64) != 0]
    line = wall[np.argmax(np.hypot(wall[:, 0], wall[:, 1]))]
    inward = np.array([line[1], -line[0]]) / np.hypot(line[0], line[1])
    if inward @ x0.mean(axis=0) < 0:
        inward = -inward
    x = d.read_field(d.frames[-1], 'coordinate')[on]
    u = d.read_field(d.frames[-1], 'displacement')[on] @ inward
    due = 1e-6 * np.clip((np.hypot(x[:, 0], x[:, 1]) - (1e6 - 150e3)) / 150e3, 0, 1)
    expect('option 13: a tapered n0 restores each node at the push times the taper at its height',
           on.any() and np.abs(u - due).max() < 0.05e-6,
           'off by up to %.3g um (push 1 um)' % (np.abs(u - due).max() * 1e6 if on.any() else np.inf))


def check_bottom_temperature(tmp):
    ro, h, ts, tb = 1e6, 300e3, 400.0, 1400.0
    ri = ro - h
    # 4000 steps of 2.5e13 s (half DES's own diffusion limit): one diffusion time h^2/kappa,
    # the slowest mode down to 5e-5; gravity 0 and no thermal stress, so nothing moves
    cfg = case(sim={'max_steps': 4000, 'output_step_interval': 4000},
               mesh={'angle_min': 0, 'angle_max': 360, 'zlength': h,
                     'quality_check_step_interval': 4000},
               control={'fixed_dt': 2.5e13},
               bc={'surface_temperature': ts, 'mantle_temperature': tb,
                   'has_bottom_temperature': 'yes'})
    if not ran('bottom temperature', run(tmp / 'bt', 'bt', cfg)):
        return
    d = Dynearthsol(str(tmp / 'bt' / 'bt'))
    fr = d.frames[-1]
    x = d.read_field(fr, 'coordinate')
    t = d.read_field(fr, 'temperature')
    bottom = (d.read_field(fr, 'bcflag').astype(int) & 16) != 0
    r = np.hypot(x[:, 0], x[:, 1])
    steady = ts + (tb - ts) * np.log(r / ro) / np.log(ri / ro)
    err = np.abs(t - steady).max()
    expect('bottom temperature: the inner arc stays at mantle_temperature',
           bottom.any() and np.all(t[bottom] == tb), '%d nodes, off by up to %.3g K'
           % (np.count_nonzero(bottom), np.abs(t[bottom] - tb).max() if bottom.any() else np.inf))
    # P1 on a 25 km mesh: h^2 T'' / 8 is about 0.5 K
    expect('bottom temperature: the annulus reaches the steady log(r) profile (within 2 K)',
           err < 2.0, 'largest difference %.3g K' % err)

    for option in (0, 1):
        cfg = case(sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'},
                   mesh={'remeshing_option': option, 'min_quality': 0.99},
                   control={'has_moving_mesh': 'yes'},
                   bc={'surface_temperature': ts, 'mantle_temperature': tb,
                       'has_bottom_temperature': 'yes'})
        name = 'btr%d' % option
        if not ran('bottom temperature, remeshing option %d' % option, run(tmp / name, name, cfg)):
            continue
        d = Dynearthsol(str(tmp / name / name))
        off = []
        for fr in d.frames:
            bottom = (d.read_field(fr, 'bcflag').astype(int) & 16) != 0
            off.append(np.abs(d.read_field(fr, 'temperature')[bottom] - tb).max())
        expect('bottom temperature: the bottom is at mantle_temperature in every frame, '
               'with %d remeshes under option %d' % (len(after_remesh(d)), option),
               len(after_remesh(d)) > 0 and max(off) == 0,
               'off by up to %.3g K (frame 0 %.3g K)' % (max(off), off[0]))


def check_external_temperature(tmp):
    ro, h = 1e6, 300e3
    field = lambda x, z: 1000 + 1e-4 * x + 2e-4 * z
    # a ring triangulation 1 km past both arcs (its chords sag 0.3 km), counter-clockwise
    nr, nphi = 13, 128
    r = np.linspace(ro - h - 1e3, ro + 1e3, nr)[:, None]
    ang = 2 * np.pi * np.arange(nphi) / nphi
    x, z = (r * np.sin(ang)).ravel(), (r * np.cos(ang)).ravel()
    tri = []
    for i in range(nr - 1):
        for j in range(nphi):
            n0, n1 = i * nphi + j, i * nphi + (j + 1) % nphi
            tri += [(n0, n1, n1 + nphi), (n0, n1 + nphi, n0 + nphi)]
    tri = np.array(tri)
    cw = ((x[tri[:, 1]] - x[tri[:, 0]]) * (z[tri[:, 2]] - z[tri[:, 0]]) -
          (z[tri[:, 1]] - z[tri[:, 0]]) * (x[tri[:, 2]] - x[tri[:, 0]])) < 0
    tri[cw] = tri[cw][:, ::-1]
    folder = tmp / 'ext'
    folder.mkdir(parents=True, exist_ok=True)
    xyz = ['%.6f %.6f' % p for p in zip(x, z)]
    (folder / 'ext.T').write_text(''.join('%s %.12g\n' % (p, field(u, v)) for p, u, v in zip(xyz, x, z)))
    (folder / 'ext.nodes').write_text('\n'.join(xyz) + '\n')
    (folder / 'ext.conn').write_text(''.join('%d %d %d\n' % tuple(t) for t in tri))
    cfg = case(mesh={'angle_min': 0, 'angle_max': 360, 'zlength': h},
               ic={'temperature_option': 90, 'Temp_filename': 'ext.T',
                   'Nodes_filename': 'ext.nodes', 'Connectivity_filename': 'ext.conn'})
    if not ran('external temperature', run(folder, 'ext', cfg)):
        return
    d = Dynearthsol(str(folder / 'ext'))
    xz = d.read_field(0, 'coordinate')
    err = np.abs(d.read_field(0, 'temperature') - field(xz[:, 0], xz[:, 1])).max()
    expect('external temperature: option 90 gives back a field linear in x and z on an annulus',
           err < 1e-6, 'largest difference %.3g K' % err)

    # a missing temperature file, one without the last node, one whose first row lacks its
    # temperature, and one more node in no triangle, 1 m from a node of the run (the nearest
    # input node to it)
    rows = (folder / 'ext.T').read_text().splitlines(True)
    (folder / 'short.T').write_text(''.join(rows[:-1]))
    (folder / 'col.T').write_text(rows[0].rsplit(' ', 1)[0] + '\n' + ''.join(rows[1:]))
    lone = xz[np.argmin(np.abs(np.linalg.norm(xz, axis=1) - (ro - h / 2)))] + 1
    (folder / 'lone.T').write_text(''.join(rows) + '%.6f %.6f 1000\n' % tuple(lone))
    (folder / 'lone.nodes').write_text((folder / 'ext.nodes').read_text() + '%.6f %.6f\n' % tuple(lone))
    for what, tfile, nfile, code in (('a missing temperature file', 'none.T', 'ext.nodes', 20),
                                     ('a node without a temperature', 'short.T', 'ext.nodes', 12),
                                     ('a row without its temperature', 'col.T', 'ext.nodes', 12),
                                     ('a node in no triangle', 'lone.T', 'lone.nodes', 12)):
        cfg['ic']['Temp_filename'] = tfile
        cfg['ic']['Nodes_filename'] = nfile
        r = run(folder, 'bad', cfg)
        expect('external temperature: %s exits %d' % (what, code), r.returncode == code,
               'exit %d' % r.returncode)
    # one more triangle, on three nodes along a radius, has no area
    (folder / 'flat.conn').write_text((folder / 'ext.conn').read_text() +
                                      '%d %d %d\n' % (0, nphi, 2 * nphi))
    cfg['ic'].update(Temp_filename='ext.T', Nodes_filename='ext.nodes',
                     Connectivity_filename='flat.conn')
    r = run(folder, 'bad', cfg)
    expect('external temperature: a triangle on a line exits 12 naming it',
           r.returncode == 12 and 'element %d ' % len(tri) in (r.stdout or ''),
           'exit %d' % r.returncode)

    def own_temperature(exe, name, pts, mesh, node):
        # pts[0] is node `node` of the run: 1000 K there and 1400 K at the others; the orders of
        # the element's nodes that do not give that node its own 1000 K
        rows = [' '.join('%.17g' % v for v in q) for q in pts]
        (folder / (name + '.nodes')).write_text(''.join(q + '\n' for q in rows))
        (folder / (name + '.T')).write_text(''.join('%s %d\n' % (q, 1400 if i else 1000)
                                                    for i, q in enumerate(rows)))
        wrong = []
        for order in itertools.permutations(range(len(pts))):
            order = ' '.join(map(str, order))
            (folder / (name + '.conn')).write_text(order + '\n')
            cfg = case(mesh=mesh, ic={'temperature_option': 90, 'Temp_filename': name + '.T',
                                      'Nodes_filename': name + '.nodes',
                                      'Connectivity_filename': name + '.conn'})
            cfg['sim']['modelname'] = name
            r = run_des(Path(exe), folder, name, cfg, timeout=600, check=False)
            t = (Dynearthsol(str(folder / name)).read_field(0, 'temperature')[node]
                 if r.returncode == 0 else None)
            if not (t is not None and np.isfinite(t) and abs(t - 1000) <= 1e-6):
                wrong.append('%s: %s' % (order, '%.6g K' % t if t is not None
                                         else 'exit %d' % r.returncode))
        return wrong

    # a triangle on a node of the run, its nodes in every order, either way round; and a thin
    # one, whose area from its far node rounds away and is taken again from the node on the run's
    i = len(xz) // 2
    for what, pts in (('a triangle', [[0, 0], [2**22, 0], [0, 2**22]]),
                      ('a thin triangle', [[0, 0], [2**22, 2**22], [2**-29, -2**-29]])):
        wrong = own_temperature(exe, 'tri2', xz[i] + np.array(pts),
                                {'angle_min': 0, 'angle_max': 360, 'zlength': h}, i)
        expect('external temperature: %s on a node of the run gives it its own 1000 K in all 6 '
               'orders of its nodes' % what, not wrong, '; '.join(wrong) or 'all 1000 K')

    if not a.exe3d:
        return
    # one tetrahedron around a great-circle chunk carries a linear field in either orientation,
    # and so do the four it splits into at a point 0.1 mm or 10 um off its base, one of them
    # thin; with its nodes on a plane it has no volume and is refused before any interpolation
    field1 = lambda x: 1000 + 1e-5 * (x[:, 0] - 2 * x[:, 1] + 3 * x[:, 2])
    corners = np.array([[-2e7, -2e7, -2e7], [6e7, -2e7, -2e7], [-2e7, 6e7, -2e7],
                        [-2e7, -2e7, 6e7]])
    flat = corners.copy()
    flat[3] = [2e7, 2e7, -2e7]
    four = '0 1 2 4\n0 1 3 4\n0 2 3 4\n1 2 3 4'
    far = lambda s: np.array([[0, 0, 0], [-2**26, -2**29, -2**29], [-2**26, 2**31, -2**29],
                              [-2**26, -2**29, 2**31], [-1e-10 * s, -8e-10 * s, -8e-10 * s]])
    p, q = np.radians(30), np.radians(40)   # the plane off the axes: coplanar to rounding only
    turned = np.array([[np.cos(p), -np.sin(p), 0], [np.sin(p), np.cos(p), 0], [0, 0, 1]]) @ \
        np.array([[1, 0, 0], [0, np.cos(q), -np.sin(q)], [0, np.sin(q), np.cos(q)]])
    seed = None
    chunk = {'outer_radius': 6371e3, 'zlength': 300e3, 'xlength': 1200e3, 'ylength': 800e3,
             'resolution': 100e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
             'chunk_center_lat': 36, 'chunk_azimuth': 30}
    for k, (what, pts, order) in enumerate((
            ('in order 0 1 2 3', corners, '0 1 2 3'), ('in order 1 0 2 3', corners, '1 0 2 3'),
            ('split in four, one 0.1 mm thin', np.vstack([corners, [0, 0, -19999999.9999]]), four),
            ('split in four, one 10 um thin', np.vstack([corners, [0, 0, -19999999.99999]]), four),
            ('with its nodes on a plane', flat, '0 1 2 3'),
            ('with its nodes on a turned plane', flat @ turned.T, '0 1 2 3'),
            # two tetrahedra out to 2^31 m, one node 1e-10 or 1e-7 m from another: one order of
            # the nodes takes their volumes over long edges that round them away
            ('and another, 2^31 m out, in order 0 2 4 3', far(1), '0 2 4 3\n4 1 2 3'),
            ('and another, 2^31 m out, in order 0 4 2 3', far(1), '0 4 2 3\n4 1 2 3'),
            ('and another, 2^31 m out, a node 1e-7 m off, in order 0 2 4 3', far(1e3),
             '0 2 4 3\n4 1 2 3'),
            ('and another, 2^31 m out, a node 1e-7 m off, in order 0 4 2 3', far(1e3),
             '0 4 2 3\n4 1 2 3'))):
        name = 'tet%d' % k
        (folder / (name + '.nodes')).write_text(''.join('%.17g %.17g %.17g\n' % tuple(p)
                                                        for p in pts))
        (folder / (name + '.T')).write_text(''.join('%.17g %.17g %.17g %.17g\n'
                                                    % (tuple(p) + (t,))
                                                    for p, t in zip(pts, field1(pts))))
        (folder / (name + '.conn')).write_text(order + '\n')
        cfg = case(mesh=chunk,
                   ic={'temperature_option': 90, 'Temp_filename': name + '.T',
                       'Nodes_filename': name + '.nodes', 'Connectivity_filename': name + '.conn'})
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), folder, name, cfg, timeout=600, check=False)
        if 'plane' in what:
            expect('external temperature: one tetrahedron %s exits 12 naming it' % what,
                   r.returncode == 12 and 'element 0 ' in (r.stdout or ''),
                   'exit %d' % r.returncode)
        elif ran('external temperature, one tetrahedron %s' % what, r):
            d = Dynearthsol(str(folder / name))
            if k == 0:
                seed = d.read_field(0, 'coordinate')
            err = np.abs(d.read_field(0, 'temperature') - field1(d.read_field(0, 'coordinate')))
            expect('external temperature: one tetrahedron %s gives back a linear field' % what,
                   np.isfinite(err).all() and err.max() < 1e-6, 'largest difference %.3g K'
                   % err.max())
    # a thin tetrahedron on a node of the run, its nodes in every order: the orders whose volume
    # over long edges rounds away take it again from the node on the run's
    if seed is not None:
        i = len(seed) // 2
        wrong = own_temperature(a.exe3d, 'thin3', seed[i] + np.array(
            [[0, 0, 0], [2**30, 2**30, 0], [2**30, 0, 2**30], [0, 2**-24, 0]]), chunk, i)
        expect('external temperature: a thin tetrahedron on a node of the run gives it its own '
               '1000 K in all 24 orders of its nodes', not wrong, '; '.join(wrong) or 'all 1000 K')
    # a full shell's own tetrahedra, from a run without option 90, carry the input field
    field3 = lambda x: 1000 + 1e-4 * x[:, 0] - 2e-4 * x[:, 1] + 3e-4 * x[:, 2]
    cfg = case(mesh={'chunk_option': 2, 'zlength': h, 'resolution': 100e3})
    cfg['sim']['modelname'] = 'ext3seed'
    if not ran('external temperature, shell seed',
               run_des(Path(a.exe3d), folder, 'ext3seed', cfg, timeout=600, check=False)):
        return
    d = Dynearthsol(str(folder / 'ext3seed'))
    x = d.read_field(0, 'coordinate')
    xyz = ['%.17g %.17g %.17g' % tuple(p) for p in x]
    (folder / 'ext3.T').write_text(''.join('%s %.17g\n' % (p, t) for p, t in zip(xyz, field3(x))))
    (folder / 'ext3.nodes').write_text('\n'.join(xyz) + '\n')
    (folder / 'ext3.conn').write_text(''.join('%d %d %d %d\n' % tuple(t)
                                              for t in d.read_field(0, 'connectivity')))
    cfg['ic'].update(temperature_option='90', Temp_filename='ext3.T', Nodes_filename='ext3.nodes',
                     Connectivity_filename='ext3.conn')
    cfg['sim']['modelname'] = 'ext3'
    if not ran('external temperature, shell',
               run_des(Path(a.exe3d), folder, 'ext3', cfg, timeout=600, check=False)):
        return
    d = Dynearthsol(str(folder / 'ext3'))
    err = np.abs(d.read_field(0, 'temperature') - field3(d.read_field(0, 'coordinate'))).max()
    expect('external temperature: option 90 gives back a field linear in x, y and z on a full '
           'shell', err < 1e-6, 'largest difference %.3g K' % err)


def check_chunk13(tmp):
    radius, thickness, xl, yl = 6371e3, 300e3, 1200e3, 800e3
    # n0 and n2 pushed out 0.3 m a step; every step remeshes
    cfg = case(sim={'max_steps': 4, 'has_output_during_remeshing': 'yes'},
               mesh={'outer_radius': radius, 'zlength': thickness, 'xlength': xl, 'ylength': yl,
                     'resolution': 100e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
                     'chunk_center_lat': 36, 'chunk_azimuth': 30, 'remeshing_option': 13,
                     'min_quality': 0.99},
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_val_n0': 3e-4, 'vbc_n2': 1, 'vbc_val_n2': 3e-4, 'vbc_n3': 1,
                   'vbc_val_n3': 0, 'vbc_z0': 0, 'has_winkler_foundation': 'yes'})
    cfg['sim']['modelname'] = 'gc13'
    r = run_des(Path(a.exe3d), tmp / 'gc13', 'gc13', cfg, timeout=600, check=False)
    if not ran('chunk, option 13 with n0 and n2 pushed out', r):
        return
    d = Dynearthsol(str(tmp / 'gc13' / 'gc13'))
    x = d.read_field(0, 'coordinate')
    f = d.read_field(0, 'bcflag').astype(int)
    normal = {bit: np.linalg.svd(x[(f & bit) != 0], full_matrices=False)[2][-1]
              for bit in (64, 128, 256, 512)}
    edge = np.cross(normal[64], normal[256])
    edge /= np.linalg.norm(edge)

    def offsets(fr):
        x = d.read_field(fr, 'coordinate')
        f = d.read_field(fr, 'bcflag').astype(int)
        wall = max(np.abs(x[(f & bit) != 0] @ n).max() for bit, n in normal.items())
        e = x[((f & 64) != 0) & ((f & 256) != 0)]
        line = np.linalg.norm(e - np.outer(e @ edge, edge), axis=1).max()
        b = x[((f & 16) != 0) & ((f & 960) != 0)]
        bottom = np.abs(np.linalg.norm(b, axis=1) - (radius - thickness)).max()
        return wall, line, bottom, (f & 15).any()
    frames = after_remesh(d)
    res = [offsets(fr) for fr in frames]
    drift = offsets(frames[-1] - 1)[0] if frames else 0
    expect('chunk, option 13: the walls are back on their planes after each remesh',
           len(res) > 0 and max(r[0] for r in res) < 1e-6 and not any(r[3] for r in res),
           'largest offset %.3g m after %d remeshes (%.3g m just before the last)'
           % (max(r[0] for r in res) if res else np.inf, len(res), drift))
    expect('chunk, option 13: the n0-n2 edge is back on its radial line',
           len(res) > 0 and max(r[1] for r in res) < 1e-6,
           'largest %.3g m off' % (max(r[1] for r in res) if res else np.inf))
    expect('chunk, option 13: the walls\' bottom edges are on the bottom sphere',
           len(res) > 0 and max(r[2] for r in res) < 1e-6,
           'largest %.3g m off' % (max(r[2] for r in res) if res else np.inf))

    # pushed in 0.3 m a step: after 4 steps the material on a wall came in 1.2 m along its normal
    # and moved < 5% of that along it (n0 alone), and on the edge of two such walls along both
    # normals (n0 and n2)
    push = 4 * 0.3
    m0, m2 = (n if n @ x.mean(axis=0) < 0 else -n for n in (normal[64], normal[256]))
    for walls in ((64,), (64, 256)):
        names = '+'.join('n%d' % {64: 0, 256: 2}[w] for w in walls)
        cfg['bc']['vbc_val_n0'] = '-3e-4'
        cfg['bc']['vbc_val_n2'] = '-3e-4' if 256 in walls else '0'
        name = 'gc13in%d' % len(walls)
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), tmp / 'gc13', name, cfg, timeout=600, check=False)
        if not ran('chunk, option 13 with %s pushed in' % names, r):
            continue
        d = Dynearthsol(str(tmp / 'gc13' / name))
        fr = d.frames[-1]
        f = d.read_field(fr, 'bcflag').astype(int)
        u = d.read_field(fr, 'displacement')
        if len(walls) == 1:
            on = (f & 64) != 0
            a0 = u[on] @ m0
            along = np.linalg.norm(u[on] - np.outer(a0, m0), axis=1)
            expect('chunk, option 13: material entering through n0 came in %.1f m along its normal '
                   'and < 5%% of that along it, its edges too' % push,
                   np.abs(a0 + push).max() < 0.05 * push and along.max() < 0.05 * push,
                   '%d n0 nodes %.4g..%.4g m in, up to %.3g m along'
                   % (on.sum(), -a0.max(), -a0.min(), along.max()))
        else:
            both = ((f & 64) != 0) & ((f & 256) != 0)
            e0, e2 = u[both] @ m0, u[both] @ m2
            worst = max(np.abs(e0 + push).max(), np.abs(e2 + push).max())
            expect('chunk, option 13: the n0-n2 edge, both pushed in, came in %.1f m along each '
                   'normal' % push, both.any() and worst < 0.05 * push,
                   '%d edge nodes, %.4g..%.4g m along n0, %.4g..%.4g m along n2'
                   % (both.sum(), -e0.max(), -e0.min(), -e2.max(), -e2.min()))

    # n0 pushed in beside a free n2: before the first remesh every n0 node, its edges with n2 and
    # n3 too, moves in at the held speed (a remesh would hide it: it rebuilds the edge's coord0)
    cfg['bc'].update({'vbc_val_n0': '-3e-4', 'vbc_n2': 'fff', 'vbc_val_n2': '[0,0,0]'})
    cfg['sim'].update({'max_steps': '1', 'modelname': 'gc13free'})
    r = run_des(Path(a.exe3d), tmp / 'gc13', 'gc13free', cfg, timeout=600, check=False)
    if ran('chunk, option 13 with n0 pushed in beside a free n2', r):
        d = Dynearthsol(str(tmp / 'gc13' / 'gc13free'))
        f0 = d.read_field(d.frames[0], 'bcflag').astype(int)
        on = (f0 & 64) != 0   # n0 as generated, and its edges with n2 and n3
        edges = [on & ((f0 & w) != 0) for w in (256, 512)]
        fr = [f for f, st in zip(d.frames, d.steps) if st == 1][0]   # before the remesh
        f = d.read_field(fr, 'bcflag').astype(int)
        vn = d.read_field(fr, 'velocity')[on] @ m0
        expect('chunk, option 13: every n0 node, both edges included, keeps its walls and moves in '
               'at the held 3e-4 m/s before the remesh',
               all(e.any() for e in edges) and np.array_equal(f[on], f0[on]) and
               np.abs(vn + 3e-4).max() < 1e-9 * 3e-4 + 1e-15,
               '%d nodes (%d and %d on the n2 and n3 edges), %d with other walls than at the start, '
               'normal velocity %.6g..%.6g m/s'
               % (on.sum(), edges[0].sum(), edges[1].sum(), (f[on] != f0[on]).sum(), vn.min(),
                  vn.max()))
    cfg['bc'].update({'vbc_n2': '11', 'vbc_val_n2': '0'})
    cfg['sim']['modelname'] = 'gc13code11'
    r = run_des(Path(a.exe3d), tmp / 'gc13', 'gc13code11', cfg, timeout=600, check=False)
    expect('chunk: a wall\'s horizontal-normal code (11) is refused', r.returncode == 11,
           'exit %d' % r.returncode)
    cfg['bc'].update({'vbc_n2': '1', 'vbc_val_n2': '0'})
    cfg['sim']['max_steps'] = '4'

    # n0 pushed in 0.3 mm, or 1 um, in one step: its new nodes are outside the old mesh by about
    # round-off (barycentric -1e-9, -1e-11 on 100 km elements), and must still be restored as
    # inflow, each coming in by the push (the restore reports them; the displacement alone would
    # not tell at 0.3 mm, the old coord0 extrapolating to it under a uniform push)
    for speed, name in ((3e-7, 'gc13slow'), (1e-9, 'gc13slow9')):
        push = speed * 1000
        cfg['bc'].update({'vbc_val_n0': '%g' % -speed, 'vbc_n2': '1', 'vbc_val_n2': '0'})
        cfg['sim'].update({'max_steps': '1', 'modelname': name})
        cfg['mesh']['meshing_verbosity'] = '0'
        r = run_des(Path(a.exe3d), tmp / 'gc13', name, cfg, timeout=600, check=False)
        del cfg['mesh']['meshing_verbosity']
        if not ran('chunk, option 13 with n0 pushed in %g m' % push, r):
            continue
        d = Dynearthsol(str(tmp / 'gc13' / name))
        f = d.read_field(d.frames[-1], 'bcflag').astype(int)
        on = (f & 64) != 0   # its bottom corners too: the bottom is free
        a0 = d.read_field(d.frames[-1], 'displacement')[on] @ m0
        rep = [l for l in (tmp / 'gc13' / (name + '.log')).read_text().splitlines()
               if '[restore]' in l and 'in through n0' in l]
        nodes = int(rep[0].split('[restore]')[1].split()[0]) if rep else 0
        elems = int(rep[0].split('node(s),')[1].split()[0]) if rep else -1
        expect('chunk, option 13: material entering through n0 %g m a step is restored as '
               'inflow' % push, nodes >= on.sum() and np.abs(a0 + push).max() < 0.05 * push,
               '%d of %d n0 nodes restored, %.4g..%.4g um in after the remesh'
               % (nodes, on.sum(), -a0.max() * 1e6, -a0.min() * 1e6))
        # far less than an element of inflow brings no new element: none of the wall's elements
        # (100 km) is restored (zeroed strain and plastic strain, the profile's radiogenic source)
        expect('chunk, option 13: %g m of inflow restores no element' % push, elems == 0,
               '%d element(s) restored' % elems)
    cfg['sim']['max_steps'] = '4'

    # no remesh of the runs above whose walls are all held left a node outside the old mesh
    # beyond any inflow band: on a held wall that is not axis-aligned such a node is only off the
    # old facets by round-off, and would copy the nearest old node's fields and coord0 (a free
    # wall, as gc13free's n2, can drift outside its restored plane: its nodes are outside)
    stray = sum(open(p).read().count('beyond any inflow band')
                for p in (tmp / 'gc13').glob('gc13*.log') if p.name != 'gc13free.log')
    expect('chunk, option 13: no remesh leaves a held wall node outside the old mesh',
           stray == 0, '%d warnings of nodes outside the old mesh beyond any inflow band' % stray)

    # n0 pushed in, restarted at step 2 (its side profile and wall shift read back): it ends
    # where the run does at step 4
    cfg['bc']['vbc_val_n0'], cfg['bc']['vbc_val_n2'] = '-3e-4', '0'
    cfg['sim'].update({'has_output_during_remeshing': 'no', 'checkpoint_frame_interval': '1'})
    cfg['sim']['modelname'] = 'gc13s'
    r = run_des(Path(a.exe3d), tmp / 'gc13', 'gc13s', cfg, timeout=600, check=False)
    if not ran('chunk, option 13 with n0 pushed in, checkpointed', r):
        return
    cfg['sim'].update({'is_restarting': 'yes', 'restarting_from_modelname': 'gc13s',
                       'restarting_from_frame': '2', 'modelname': 'gc13r'})
    r = run_des(Path(a.exe3d), tmp / 'gc13', 'gc13r', cfg, timeout=600, check=False)
    if not ran('chunk, option 13 restarted at step 2', r):
        return
    full, again = (Dynearthsol(str(tmp / 'gc13' / n)) for n in ('gc13s', 'gc13r'))
    diff = {f: np.abs(full.read_field(full.frames[-1], f) - again.read_field(again.frames[-1], f)).max()
            for f in ('coordinate', 'displacement', 'temperature')}
    expect('chunk, option 13: a restart at step 2 ends where the run does at step 4',
           full.steps[-1] == again.steps[-1] and max(diff.values()) < 1e-6,
           'step %d / %d; coordinate %.3g m, displacement %.3g m, temperature %.3g K apart'
           % (full.steps[-1], again.steps[-1], diff['coordinate'], diff['displacement'],
              diff['temperature']))

def split_poly(path, turn):
    """A block whose face z = 0 is split at y = 0 into n2 and n3 (parallel normals), its points
    mapped by turn."""
    idx = lambda i, j, k: i * 6 + j * 2 + k
    pts = [turn(x, y, z) for x in (850e3, 1000e3) for y in (-100e3, 0, 100e3) for z in (0, 100e3)]
    six = lambda f: [f(0), f(1), f(2), f(5), f(4), f(3)]
    facets = [(six(lambda q: idx(0, q % 3, q // 3)), 16), (six(lambda q: idx(1, q % 3, q // 3)), 32),
              ([idx(0, 0, 0), idx(1, 0, 0), idx(1, 0, 1), idx(0, 0, 1)], 64),
              ([idx(0, 2, 0), idx(1, 2, 0), idx(1, 2, 1), idx(0, 2, 1)], 128),
              (six(lambda q: idx(q // 3, q % 3, 1)), 4),
              ([idx(0, 0, 0), idx(1, 0, 0), idx(1, 1, 0), idx(0, 1, 0)], 256),
              ([idx(0, 1, 0), idx(1, 1, 0), idx(1, 2, 0), idx(0, 2, 0)], 512)]
    lines = ['%d 3 0 0' % len(pts)] + ['%d %.17g %.17g %.17g' % ((i,) + p) for i, p in enumerate(pts)]
    lines += ['%d 1' % len(facets)]
    for poly, flag in facets:
        lines += ['1 0 %d' % flag, '%d %s' % (len(poly), ' '.join(map(str, poly)))]
    lines += ['0', '1', '0 %.17g %.17g %.17g 0 1e14' % turn(925e3, 0, 50e3)]
    path.write_text('\n'.join(lines) + '\n')


def check_chunk_walls(tmp):
    folder = tmp / 'split'
    folder.mkdir(parents=True, exist_ok=True)
    split_poly(folder / 'split.poly', lambda x, y, z: (x, y, z))
    # and turned so that the split face is vertical (normals (-1, 0, 0)), both halves pushed in
    split_poly(folder / 'vsplit.poly', lambda x, y, z: (925e3 + z, y, 925e3 - x))
    for name, extra in (('split', {}), ('vsplit', {'vbc_val_n2': -3e-4, 'vbc_val_n3': -3e-4})):
        cfg = case(mesh={'chunk_option': 1, 'meshing_option': 90, 'poly_filename': name + '.poly',
                         'resolution': 50e3},
                   bc=dict({'vbc_z0': 0, 'vbc_n0': 'fff', 'vbc_val_n0': '[0,0,0]', 'vbc_n1': 'fff',
                            'vbc_val_n1': '[0,0,0]'}, **extra))
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), folder, name, cfg, timeout=600, check=False)
        expect('chunk: two n walls in one %s plane%s run (no 0/0 at their common edge)'
               % ('vertical' if name == 'vsplit' else 'horizontal',
                  ', both pushed in,' if extra else ''), r.returncode == 0,
               'exit %d' % r.returncode)
    # n3 turned off n2's plane: 5e-7 rad, holding -3e-7 m/s against n2's 0 (about 0.6 m/s along
    # the edge does it), and 5e-9 rad (their normals' dot product rounds to 1), both -3e-7 m/s:
    # at their common edge both normal velocities hold, outward positive
    for tilt, v2, v3 in ((5e-7, 0, -3e-7), (5e-9, -3e-7, -3e-7)):
        name = 'tsplit%d' % round(-np.log10(tilt))
        split_poly(folder / (name + '.poly'),
                   lambda x, y, z: (925e3 + z + (tilt * y if z == 0 and y > 0 else 0), y, 925e3 - x))
        cfg = case(mesh={'chunk_option': 1, 'meshing_option': 90, 'poly_filename': name + '.poly',
                         'resolution': 50e3},
                   bc={'vbc_z0': 0, 'vbc_n0': 'fff', 'vbc_val_n0': '[0,0,0]', 'vbc_n1': 'fff',
                       'vbc_val_n1': '[0,0,0]', 'vbc_val_n2': v2, 'vbc_val_n3': v3})
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), folder, name, cfg, timeout=600, check=False)
        if not ran('chunk: two n walls %g rad apart' % tilt, r):
            continue
        d = Dynearthsol(str(folder / name))
        x0 = d.read_field(0, 'coordinate')
        f = d.read_field(0, 'bcflag').astype(int)
        out = {}
        for bit in (256, 512):
            w = x0[(f & bit) != 0]
            m = np.linalg.svd(w - w.mean(axis=0), full_matrices=False)[2][-1]
            out[bit] = m if m @ (w.mean(axis=0) - x0.mean(axis=0)) > 0 else -m
        edge = ((f & 256) != 0) & ((f & 512) != 0) & ((f & (4 | 16 | 32 | 64 | 128)) == 0)
        v = d.read_field(1, 'velocity')[edge]
        a2, a3 = v @ out[256], v @ out[512]
        ok = edge.any() and np.abs(a2 - v2).max() < 3e-10 and np.abs(a3 - v3).max() < 3e-10
        expect('chunk: on the edge of two n walls %g rad apart both normal velocities hold '
               '(%g, %g m/s)' % (tilt, v2, v3), ok,
               '%d edge nodes, v.n2 %s, v.n3 %s m/s'
               % (edge.sum(), ' '.join('%.6g' % q for q in a2), ' '.join('%.6g' % q for q in a3)))
    # the same split moved off the axes (its corner at (1000, 200, 250) km) and turned 0.71 rad
    # about (1, 2, 3), n3 turned off n2's plane, and the top holding 0.01 m/s out along each
    # node's radius (code 1): where the top meets both walls, the three hold together, outward
    # positive (n3 1e-4 and 5e-7 rad off with -3e-7 m/s against n2's 0, up to 0.6 m/s along
    # their edge; 5e-9 and 5e-11 rad off, both -3e-7 m/s), in a step and in a PT step
    lift = 0.01
    axis = np.array([1, 2, 3]) / math.sqrt(14)
    cross = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    turn = np.eye(3) + math.sin(0.71) * cross + (1 - math.cos(0.71)) * cross @ cross
    for (tilt, v2, v3), method in [(c, m) for c in ((1e-4, 0, -3e-7), (5e-7, 0, -3e-7),
                                                    (5e-9, -3e-7, -3e-7), (5e-11, -3e-7, -3e-7))
                                   for m in ('DR', 'PT')]:
        name = 'rsplit%s%d' % (method, round(-np.log10(tilt)))
        split_poly(folder / (name + '.poly'), lambda x, y, z: tuple(turn @ (
            x, y + 200e3, z + 250e3 + (tilt * y if z == 0 and y > 0 else 0))))
        cfg = case(mesh={'chunk_option': 1, 'meshing_option': 90, 'poly_filename': name + '.poly',
                         'resolution': 50e3},
                   bc={'vbc_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': lift, 'vbc_n0': 'fff',
                       'vbc_val_n0': '[0,0,0]', 'vbc_n1': 'fff', 'vbc_val_n1': '[0,0,0]',
                       'vbc_val_n2': v2, 'vbc_val_n3': v3})
        if method == 'PT':
            cfg['control'].update(has_PT='yes', PT_max_iter='20000', PT_relative_tolerance='1e-10',
                                  PT_absolute_tolerance='0')
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), folder, name, cfg, timeout=600, check=False)
        tilt_name = '%g rad apart under a free-slip top, %s' % (tilt, method)
        if not ran('chunk: two n walls ' + tilt_name, r):
            continue
        d = Dynearthsol(str(folder / name))
        x0 = d.read_field(0, 'coordinate')
        f = d.read_field(0, 'bcflag').astype(int)
        out = {}
        for bit in (256, 512):
            w = x0[(f & bit) != 0]
            m = np.linalg.svd(w - w.mean(axis=0), full_matrices=False)[2][-1]
            out[bit] = m if m @ (w.mean(axis=0) - x0.mean(axis=0)) > 0 else -m
        corner = (f & (32 | 256 | 512)) == (32 | 256 | 512)
        v = d.read_field(1, 'velocity')[corner]
        up = x0[corner] / np.linalg.norm(x0[corner], axis=1)[:, None]
        held = np.c_[v @ out[256], v @ out[512], np.einsum('ij,ij->i', v, up)]
        off = np.abs(held - [v2, v3, lift]).max() if corner.any() else np.inf
        expect('chunk: where a free-slip top meets two n walls %s, all three hold '
               '(%g, %g, %g m/s)' % (tilt_name, v2, v3, lift), off < 1e-9 * lift,
               '%d nodes, (v.n2, v.n3, v.r) %s m/s'
               % (corner.sum(), '; '.join(' '.join('%.6g' % q for q in h) for h in held)))
    # code 11 on an imported mesh's n2 (horizontal here: no horizontal part) is refused
    cfg = case(mesh={'chunk_option': 0, 'lon_min': 0, 'lon_max': 10, 'lat_min': -10, 'lat_max': 10,
                     'meshing_option': 90, 'poly_filename': 'split.poly', 'resolution': 50e3},
               bc={'vbc_z0': 0, 'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0,
                   'vbc_n2': 11, 'vbc_val_n2': -3e-4, 'vbc_n3': 'fff', 'vbc_val_n3': '[0,0,0]'})
    cfg['sim']['modelname'] = 'split11'
    r = run_des(Path(a.exe3d), folder, 'split11', cfg, timeout=600, check=False)
    expect('lon/lat chunk from a .poly: code 11 on n2 is refused', r.returncode == 11,
           'exit %d' % r.returncode)

    # a lon/lat chunk's n0 is a meridian plane: code 11 holds what code 1 holds
    vel = {}
    for code in (1, 11):
        cfg = case(mesh={'chunk_option': 0, 'lon_min': 0, 'lon_max': 10, 'lat_min': -10,
                         'lat_max': 10},
                   bc={'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0, 'vbc_z0': 0,
                       'vbc_n0': code, 'vbc_val_n0': -3e-4})
        name = 'll%d' % code
        cfg['sim']['modelname'] = name
        r = run_des(Path(a.exe3d), tmp / 'll', name, cfg, timeout=600, check=False)
        if not ran('lon/lat chunk, n0 code %d' % code, r):
            return
        vel[code] = Dynearthsol(str(tmp / 'll' / name)).read_field(1, 'velocity')
    diff = np.abs(vel[11] - vel[1]).max()
    expect('lon/lat chunk: code 11 on n0 holds what code 1 holds', diff < 1e-12 * 3e-4,
           'velocities differ by up to %.3g m/s' % diff)


def bump_poly(path, chunk, radius, half=0.15, depth=50e3, n=24, sigma=40e3, height=2e3):
    """A block 2 half radians wide at radius and depth deep, its top an n x n grid carrying a
    Gaussian bump: a great-circle chunk centred on +x (walls -y/+y n0/n1, -z/+z n2/n3), or a
    box (x0 to y1)."""
    ang = np.linspace(-half, half, n + 1)

    def point(u, v, top):
        if chunk:
            d = np.array([1, np.tan(u), np.tan(v)]) / math.sqrt(1 + np.tan(u)**2 + np.tan(v)**2)
            s = radius * math.acos(min(d[0], 1.0))
            return tuple(d * (radius + (height * math.exp(-s * s / (2 * sigma**2)) if top
                                        else -depth)))
        x, y = radius * u, radius * v
        return (x, y, height * math.exp(-(x * x + y * y) / (2 * sigma**2)) if top else -depth)

    idx = lambda i, j, k: k * (n + 1)**2 + i * (n + 1) + j
    pts = [point(ang[i], ang[j], k) for k in (0, 1) for i in range(n + 1) for j in range(n + 1)]
    flags = (16, 32, 64, 128, 256, 512) if chunk else (16, 32, 1, 2, 4, 8)
    facets = []
    for k in (0, 1):
        for i in range(n):
            for j in range(n):
                q = (idx(i, j, k), idx(i + 1, j, k), idx(i + 1, j + 1, k), idx(i, j + 1, k))
                facets += [([q[0], q[1], q[2]], flags[k]), ([q[0], q[2], q[3]], flags[k])]
    for side, flag in enumerate(flags[2:]):
        at = (0, n)[side % 2]
        edge = [(at, m) if side < 2 else (m, at) for m in range(n + 1)]
        facets.append(([idx(i, j, 1) for i, j in edge] + [idx(i, j, 0) for i, j in edge[::-1]],
                       flag))
    lines = ['%d 3 0 0' % len(pts)] + ['%d %.17g %.17g %.17g' % ((i,) + p) for i, p in enumerate(pts)]
    lines += ['%d 1' % len(facets)]
    for poly, flag in facets:
        lines += ['1 0 %d' % flag, '%d %s' % (len(poly), ' '.join(map(str, poly)))]
    inside = (radius - depth / 2, 0, 0) if chunk else (0, 0, -depth / 2)
    lines += ['0', '1', '0 %.17g %.17g %.17g 0 4e12' % inside]
    path.write_text('\n'.join(lines) + '\n')


def bump_run(d, curved, radius):
    """Of a run on a bump: the share of its peak left, the change of the domain's volume, and
    the sediment markers deposited (count, depth below sea level, slope)."""
    c = d.read_field(0, 'connectivity')
    top = (d.read_field(0, 'bcflag').astype(int) & 32) != 0
    peak, vol = [], []
    for fr in (0, d.frames[-1]):
        x = d.read_field(fr, 'coordinate')
        z = np.linalg.norm(x, axis=1) - radius if curved else x[:, -1]
        peak.append(z[top].max())
        e = x[c[:, 1:]] - x[c[:, :1]]
        if x.shape[1] == 3:
            vol.append(np.abs(np.einsum('ij,ij->i', e[:, 0], np.cross(e[:, 1], e[:, 2]))).sum() / 6)
        else:
            vol.append(np.abs(e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0]).sum() / 2)
    m = d.read_markers(d.frames[-1], 'markerset')
    dep = m['markerset.genesis'] == 2
    return peak[1] / peak[0], vol[1] - vol[0], (dep.sum(), m['markerset.z'][dep],
                                                m['markerset.slope'][dep])


def expect_bump(what, curved, box, bump, unit):
    """curved and box: bump_run() of the same bump on a sector or chunk and on a box."""
    expect('%s: surface diffusion takes a bump down as in a box' % what,
           box[0] < 0.9 and abs(curved[0] - box[0]) < 0.01,
           'peak left %.4f, %.4f in the box' % (curved[0], box[0]))
    expect('%s: surface diffusion keeps the volume' % what,
           max(abs(curved[1]), abs(box[1])) < 1e-3 * bump,
           'volume change %.3g %s, %.3g in the box (the bump: %.3g)'
           % (curved[1], unit, box[1], bump))
    seen = [(n, z.min(), z.max(), np.abs(sl).max()) if n else (0, 0, 0, 0)
            for n, z, sl in (curved[2], box[2])]
    n, z, sl = curved[2]
    expect('%s: sediment markers record their depth below sea level and their slope from up'
           % what, n > 0 and np.abs(z).max() < 2.5e3 and np.abs(sl).max() < 0.1,
           '%d deposited, depth %.4g..%.4g m, slope up to %.3g' % seen[0]
           + ' (box: %d, %.4g..%.4g m, %.3g)' % seen[1])


def expect_stable(what, d, curved, radius):
    """d: a run on the 2 km bump with an adaptive dt (control.fixed_dt 0); stable, its top
    neither rises above the bump nor digs below the facets' sag."""
    x = d.read_field(d.frames[-1], 'coordinate')
    z = (np.linalg.norm(x, axis=1) - radius if curved else x[:, -1])[
        (d.read_field(d.frames[-1], 'bcflag').astype(int) & 32) != 0]
    expect('%s: with an adaptive dt the surface diffusion is stable' % what,
           z.max() <= 2e3 * (1 + 1e-9) and z.min() > -50, 'top %.4g..%.4g m' % (z.min(), z.max()))


def diffusion_case(name, mesh, bc, kappa, steps, dt=1e6):
    cfg = case(sim={'max_steps': steps, 'output_step_interval': steps}, mesh=mesh, bc=bc,
               control={'surface_process_option': 1, 'surface_diffusivity': kappa,
                        'fixed_dt': dt, 'has_moving_mesh': 'yes'})
    cfg['markers'] = {'markers_per_element': '60'}
    cfg['sim']['modelname'] = name
    return cfg


def check_chunk_diffusion(tmp):
    # surface_process_option 1 on the same 2 km bump (sigma 40 km, top grid 12.5 km) on a
    # great-circle chunk and on a box, 50 steps of 1e6 s at 40 m^2/s
    folder = tmp / 'diff'
    folder.mkdir(parents=True, exist_ok=True)
    radius = 1e6
    res = {}
    for name, chunk in (('dchunk', True), ('dbox', False)):
        bump_poly(folder / (name + '.poly'), chunk, radius)
        mesh = {'meshing_option': 90, 'poly_filename': name + '.poly', 'resolution': 12.5e3,
                'xlength': 300e3, 'ylength': 300e3, 'zlength': 50e3}
        if chunk:
            mesh.update(chunk_option=1, chunk_center_lon=0, chunk_center_lat=0, chunk_azimuth=0)
            bc = {'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0}
        else:
            mesh['geometry_option'] = 0
            bc = {k: v for s in ('x0', 'x1', 'y0', 'y1')
                  for k, v in (('vbc_' + s, 1), ('vbc_val_' + s, 0))}
        r = run_des(Path(a.exe3d), folder, name, diffusion_case(name, mesh, bc, 40, 50), timeout=600,
                    check=False)
        if not ran('%s, surface_process_option 1' % ('chunk' if chunk else '3D box'), r):
            return
        res[name] = bump_run(Dynearthsol(str(folder / name)), chunk, radius)
        if chunk:
            r = run_des(Path(a.exe3d), folder, 'dchunkadapt',
                        diffusion_case('dchunkadapt', mesh, bc, 40, 20, dt=0), timeout=600,
                        check=False)
            if ran('chunk, surface_process_option 1, adaptive dt', r):
                expect_stable('chunk', Dynearthsol(str(folder / 'dchunkadapt')), True, radius)
    expect_bump('chunk', res['dchunk'], res['dbox'], 2 * math.pi * 40e3**2 * 2e3, 'm^3')


def check_coarse_arcs(tmp):
    """A coarse resolution still cuts a wide arc into pieces of at most 120 degrees: one piece
    of 180 degrees or more closes the mesh the other way round, or through the centre."""
    runs = [('sector, %d degrees' % span, exe, {'angle_min': 0, 'angle_max': span}, {})
            for span in (240, 180)]
    if a.exe3d:
        runs.append(('lon/lat chunk, 240 degrees of longitude', Path(a.exe3d),
                     {'chunk_option': 0, 'lon_min': 0, 'lon_max': 240, 'lat_min': -10,
                      'lat_max': 10},
                     {'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0}))
    for k, (what, program, mesh, bc) in enumerate(runs):
        cfg = case(mesh=dict(mesh, resolution=5e6), bc=bc)
        name = 'coarse%d' % k
        cfg['sim']['modelname'] = name
        try:
            r = run_des(program, tmp / 'coarse', name, cfg, timeout=150, check=False)
        except subprocess.TimeoutExpired:
            expect('coarse arcs, %s runs' % what, False, 'no mesh in 150 s')
            continue
        if not ran('coarse arcs, %s' % what, r):
            continue
        d = Dynearthsol(str(tmp / 'coarse' / name))
        c = d.read_field(0, 'coordinate')[d.read_field(0, 'connectivity')].mean(axis=1)
        if program == exe:
            ang, hi = np.degrees(np.arctan2(c[:, 0], c[:, 1])) % 360, mesh['angle_max']
        else:
            ang, hi = np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360, mesh['lon_max']
        out = np.count_nonzero(ang > hi)
        expect('coarse arcs, %s at 5000 km: every element inside it' % what, out == 0,
               '%d of %d element centres outside, at %.4g to %.4g degrees'
               % (out, len(ang), ang.min(), ang.max()))
    # A thin 2D shell on a 1000 km circle at 300 km: the chords of its arcs would sag 11 km
    # (annulus) or 5 km (35 degree sector), through a shell 5 km thick, and past half of one
    # 15 or 7 km thick, where a triangle with two nodes on the inner arc has its centre below it.
    # The arcs are split until no chord sags more than a tenth of the element height, and with
    # Triangle's angle bound off (mesh.min_angle 0) every element centre stays between the
    # circles.
    for what, hi, thick in (('annulus', 360, 5e3), ('sector, 35 degrees', 35, 5e3),
                            ('annulus', 360, 15e3), ('sector, 35 degrees', 35, 7e3)):
        what = '2D %s %g km thick at 300 km, mesh.min_angle 0' % (what, thick / 1e3)
        cfg = case(mesh={'outer_radius': 1e6, 'zlength': thick, 'resolution': 300e3,
                         'min_angle': 0, 'angle_min': 0, 'angle_max': hi})
        name = 'coarsethin2d%d_%d' % (hi, thick / 1e3)
        cfg['sim']['modelname'] = name
        r = run_des(exe, tmp / 'coarse', name, cfg, timeout=150, check=False)
        if not ran('coarse arcs, %s' % what, r):
            continue
        d = Dynearthsol(str(tmp / 'coarse' / name))
        cr = np.linalg.norm(d.read_field(0, 'coordinate')[d.read_field(0, 'connectivity')]
                            .mean(axis=1), axis=1)
        out = np.count_nonzero((cr < 1e6 - thick) | (cr > 1e6))
        expect('coarse arcs, %s: every element centre between the circles' % what, out == 0,
               '%d of %d element centres outside, at r %.7g to %.7g km'
               % (out, len(cr), cr.min() / 1e3, cr.max() / 1e3))
    # Remeshing option 1 takes a domain for necked through, and stops the run, at a remesh that
    # finds a top node less than smallest_size^(1/2) * resolution above the bottom. A sector
    # 115 km thick at 1700 km (170 km) is warned of at the start and stops at its first remesh;
    # one 20 km thick at 250 km (25 km), 5 degrees wide, is warned of and runs, never remeshing;
    # at smallest_size 0.004 (107.5 km) the first runs with no warning, as does the 20 km one at
    # 80 km with smallest_size 0.0625, its thickness that distance exactly.
    for what, hi, thick, res, smallest, code, warned in (
            ('sector 115 km thick at 1700 km', 35, 115e3, 1700e3, 0.01, 42, True),
            ('sector 5 degrees, 20 km thick at 250 km', 5, 20e3, 250e3, 0.01, 0, True),
            ('sector 115 km thick at 1700 km', 35, 115e3, 1700e3, 0.004, 0, False),
            ('sector 5 degrees, 20 km thick at 80 km', 5, 20e3, 80e3, 0.0625, 0, False)):
        what = '2D %s on a moving mesh, remeshing option 1, smallest_size %g' % (what, smallest)
        cfg = case(mesh={'outer_radius': 1e6, 'zlength': thick, 'resolution': res,
                         'min_angle': 0, 'angle_min': 0, 'angle_max': hi, 'remeshing_option': 1,
                         'smallest_size': smallest},
                   control={'has_moving_mesh': 'yes'}, sim={'max_steps': 4})
        name = 'coarseneck%d_%d' % (hi, smallest * 1000)
        cfg['sim']['modelname'] = name
        r = run_des(exe, tmp / 'coarse', name, cfg, timeout=150, check=False)
        stopped = 'The model domain has necked through' in r.stdout
        expect('coarse arcs, %s: %s, %s' % (what, 'warned' if warned else 'no warning',
                                            'stops at its remesh' if code else 'runs'),
               r.returncode == code and ('Warning: the shell' in r.stdout) == warned and
               stopped == bool(code), 'exit %d' % r.returncode)
    if not a.exe3d:
        return
    # A narrow parallel: 70 degrees of longitude between 78 and 80 N on a 1000 km sphere, nodes
    # 300 km apart. The latitude walls bow toward the pole between longitude nodes, each by at
    # most a tenth of a latitude spacing: every element stays between them and the volume
    # within 10% of the chunk's.
    lat0, lat1, ro, ri = 78, 80, 1e6, 600e3
    mesh = {'chunk_option': 0, 'outer_radius': ro, 'zlength': ro - ri, 'lon_min': 0, 'lon_max': 70,
            'lat_min': lat0, 'lat_max': lat1, 'resolution': 300e3}
    cfg = case(mesh=mesh, bc={'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0})
    cfg['sim']['modelname'] = 'coarsenorth'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsenorth', cfg, timeout=150, check=False)
    if ran('coarse arcs, lon/lat chunk at 78-80 N, 300 km', r):
        d = Dynearthsol(str(tmp / 'coarse' / 'coarsenorth'))
        p = d.read_field(0, 'coordinate')[d.read_field(0, 'connectivity')]
        c = p.mean(axis=1)
        lat = np.degrees(np.arcsin(c[:, 2] / np.linalg.norm(c, axis=1)))
        out = np.count_nonzero((lat < lat0) | (lat > lat1))
        volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6
        exact = (ro**3 - ri**3) / 3 * math.radians(70) * (math.sin(math.radians(lat1)) -
                                                          math.sin(math.radians(lat0)))
        expect('coarse arcs, lon/lat chunk at 78-80 N, 300 km: every element between its latitude '
               'walls, the volume within 10%', out == 0 and abs(volume / exact - 1) < 0.1,
               '%d of %d element centres outside, at %.4g to %.4g N; volume %+.2f%%'
               % (out, len(lat), lat.min(), lat.max(), 100 * (volume / exact - 1)))
    # A thin shell: 5 km thick, 120 degrees of longitude between 20 and 22 N on a 1000 km sphere,
    # nodes 300 km apart. The spheres' chords sag toward the centre between nodes, each by at
    # most a tenth of the element height across the shell: the mesh does not fold, every element
    # stays between the spheres and the walls, and the volume within 10% of the chunk's.
    lat0, lat1, ri = 20, 22, ro - 5e3
    mesh = dict(mesh, zlength=ro - ri, lon_max=120, lat_min=lat0, lat_max=lat1)
    cfg = case(mesh=mesh, bc={'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0})
    cfg['sim']['modelname'] = 'coarsethin'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsethin', cfg, timeout=600, check=False)
    if ran('coarse arcs, lon/lat chunk 5 km thick, 300 km', r):
        d = Dynearthsol(str(tmp / 'coarse' / 'coarsethin'))
        p = d.read_field(0, 'coordinate')[d.read_field(0, 'connectivity')]
        c = p.mean(axis=1)
        r = np.linalg.norm(c, axis=1)
        lat = np.degrees(np.arcsin(c[:, 2] / r))
        out = np.count_nonzero((lat < lat0) | (lat > lat1) | (r < ri) | (r > ro))
        volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6
        exact = (ro**3 - ri**3) / 3 * math.radians(120) * (math.sin(math.radians(lat1)) -
                                                           math.sin(math.radians(lat0)))
        expect('coarse arcs, lon/lat chunk 5 km thick, 300 km: every element between its spheres '
               'and walls, the volume within 10%', out == 0 and abs(volume / exact - 1) < 0.1,
               '%d of %d element centres outside, at r %.4g to %.4g km; volume %+.2f%%'
               % (out, len(lat), r.min() / 1e3, r.max() / 1e3, 100 * (volume / exact - 1)))
    # A remesh (in 3D always by MMG) sizes elements from mesh.resolution: where the chord of an
    # edge that long, or of the domain's diagonal if shorter, sags past a tenth of an element's
    # height across the shell, a moving mesh is refused, also from a checkpoint made without one.
    great = {'chunk_option': 1, 'xlength': 610865, 'ylength': 610865}
    thin15 = dict(great, outer_radius=ro, zlength=15e3, resolution=300e3)
    walls = {'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0}
    moving, mmg = {'has_moving_mesh': 'yes'}, {'use_mmg_init': 'yes'}
    restart = {'is_restarting': 'yes', 'restarting_from_modelname': 'coarsethin',
               'restarting_from_frame': 0}
    for what, more, bc, sim in (
            ('lon/lat chunk 5 km thick, 300 km, on a moving mesh', mesh, walls, {}),
            ('the same restarted from its run without one', mesh, walls, restart),
            ('great-circle chunk 15 km thick, 300 km, on a moving mesh', thin15, {}, {}),
            ('great-circle chunk 35 km wide, 1.6 km thick, 200 km, on a moving mesh (its '
             'diagonal sags by 306 m)', dict(thin15, xlength=35e3, ylength=35e3, zlength=1.6e3,
                                             resolution=200e3), {}, {})):
        cfg = case(mesh=more, control=moving, bc=bc, sim=sim)
        cfg['sim']['modelname'] = 'coarserefused'
        r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarserefused', cfg, timeout=600, check=False)
        expect('coarse arcs, %s: refused' % what,
               r.returncode == 11 and 'is too coarse to remesh' in r.stdout, 'exit %d' % r.returncode)
    # MMG's sizes can run past mesh.resolution: at 30 km (and smallest_size 0.3) a remesh of the
    # chunk 35 km wide and 1.6 km thick would make edges about 40 km long on its spheres, sagging
    # past 160 m. The metric on the spheres is held to the chord that sags 160 m (over sqrt 2):
    # the remeshes run, and after each every element centre stays between the spheres and no
    # edge on one sags past 160 m, with n0 and n1 still, moving in, and restarted with their
    # lines a metre or two off the spheres (the first frame edited so).
    sphere_bc = {'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0}
    thin = dict(thin15, xlength=35e3, ylength=35e3, zlength=1.6e3, resolution=30e3,
                smallest_size=0.3, remeshing_option=0, quality_check_step_interval=1,
                min_quality=0.99, mmg_remesh_pin_surface='no')

    def held_to_spheres(what, name, r, thickness=1.6e3, limit=160):
        if not ran('coarse arcs, %s' % what, r):
            return
        d = Dynearthsol(str(tmp / 'coarse' / name))
        frames, out, below, sag, inner = after_remesh(d), 0, -np.inf, 0.0, ro - thickness
        for fr in frames:
            x, c = d.read_field(fr, 'coordinate'), d.read_field(fr, 'connectivity')
            f = d.read_field(fr, 'bcflag').astype(int)
            cr = np.linalg.norm(x[c].mean(axis=1), axis=1)
            out += np.count_nonzero((cr < min(inner, bottom_floor(x, c, f))) | (cr > ro))
            below = max(below, (inner - cr).max())
            for flag, radius in ((32, ro), (16, inner)):   # z1, z0
                on = (f & flag) != 0
                for i, j in itertools.combinations(range(4), 2):
                    m = on[c[:, i]] & on[c[:, j]]
                    p, q = x[c[m, i]], x[c[m, j]]
                    angle = np.arctan2(np.linalg.norm(np.cross(p, q), axis=1), (p * q).sum(axis=1))
                    sag = max(sag, (radius * (1 - np.cos(0.5 * angle))).max(initial=0))
        expect('coarse arcs, %s: after each remesh every element centre inside the shell, no edge '
               'on a sphere sagging past %g m' % (what, limit), len(frames) > 0 and out == 0 and
               sag <= limit, '%d remeshes, %d element centres outside, the lowest %.1f m from the '
               'inner sphere, largest sag %.1f m' % (len(frames), out, below, sag))

    for moved, bc, dt in (('', sphere_bc, 0),
                          (', n0 and n1 moving', dict(sphere_bc, vbc_n0=3, vbc_val_n0=1e-8,
                                                      vbc_n1=3, vbc_val_n1=1e-8), 1)):
        cfg = case(mesh=thin, control=dict(moving, gravity=0, fixed_dt=dt),
                   sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'}, bc=bc)
        cfg['sim']['modelname'] = 'coarseremesh'
        r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarseremesh', cfg, timeout=600, check=False)
        held_to_spheres('great-circle chunk 35 km wide, 1.6 km thick, 30 km%s, remeshed' % moved,
                        'coarseremesh', r)
    seed = tmp / 'coarse' / 'coarseremesh'
    h5py = None
    if not Path(str(seed) + '.save.000000.vtkhdf').is_file():
        print('SKIP coarse arcs, walls\' lines off the spheres: needs HDF5 output (edits a saved '
              'frame)')
    else:
        try:
            import h5py
        except ImportError:
            print('SKIP coarse arcs, walls\' lines off the spheres: needs h5py')
    if h5py:
        for ext in ('info', 'save.000000.vtkhdf', 'chkpt.000000.vtkhdf', 'manifest'):
            shutil.copyfile('%s.%s' % (seed, ext), tmp / 'coarse' / ('coarseoff.' + ext))
        with h5py.File(tmp / 'coarse' / 'coarseoff.save.000000.vtkhdf', 'r+') as f:
            x = f['coordinate'][:]
            b = f['bcflag'][:].reshape(-1).astype(int)
            for side, dr in ((32, 1.0), (16, 2.0)):
                m = ((b & side) != 0) & ((b & (64 | 128)) != 0)
                x[m] *= (1 + dr / np.linalg.norm(x[m], axis=1))[:, None]
            f['coordinate'][:] = x
            if 'VTKHDF/grid/Points' in f:
                f['VTKHDF/grid/Points'][:] = x
        cfg['sim'].update(modelname='coarseoffrun', is_restarting='yes',
                          restarting_from_modelname='coarseoff', restarting_from_frame='0')
        r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarseoffrun', cfg, timeout=600, check=False)
        held_to_spheres('the same with the walls\' lines 1 and 2 m off the spheres, restarted',
                        'coarseoffrun', r)
    # MMG raises every target to its smallest size and draws edges up to about sqrt(2) times it:
    # with smallest_size 0.45 (26.3 km) the 35 km chunk's inner sphere would sag 173 m, and the
    # run is refused before it starts; a chunk 5 km wide has no room for such an edge, and runs.
    walls_in = dict(sphere_bc, vbc_n0=3, vbc_val_n0=1e-8, vbc_n1=3, vbc_val_n1=1e-8)
    cfg = case(mesh=dict(thin, smallest_size=0.45), control=dict(moving, gravity=0, fixed_dt=1),
               sim={'max_steps': 2}, bc=walls_in)
    cfg['sim']['modelname'] = 'coarsefloor'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsefloor', cfg, timeout=600, check=False)
    expect('coarse arcs, the 35 km chunk with smallest_size 0.45, MMG\'s smallest size too long '
           'for its inner sphere: refused', r.returncode == 11 and
           "MMG's smallest element size" in r.stdout, 'exit %d' % r.returncode)
    # At one angle the outer sphere sags more: a chunk 90 km wide and 20 km thick at 125 km with
    # smallest_size 0.5 would sag 1984 m on the inner sphere but 2024 m on the top, past 2000 m,
    # and is refused; 89.48 km wide, its diagonal between the generator's corners sags 1998 m on
    # the top, and it remeshes.
    for wide in (90e3, 89480):
        cfg = case(mesh=dict(thin, xlength=wide, ylength=wide, zlength=20e3, resolution=125e3,
                             smallest_size=0.5), control=dict(moving, gravity=0),
                   sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'})
        cfg['sim']['modelname'] = name = 'coarsefloortop%d' % wide
        r = run_des(Path(a.exe3d), tmp / 'coarse', name, cfg, timeout=600, check=False)
        what = ('a chunk %g km wide, 20 km thick, 125 km, smallest_size 0.5' % (wide / 1e3))
        if wide == 90e3:
            expect('coarse arcs, %s, its top sagging past the tenth: refused' % what,
                   r.returncode == 11 and "MMG's smallest element size" in r.stdout,
                   'exit %d' % r.returncode)
        else:
            held_to_spheres(what + ', remeshed', name, r, thickness=20e3, limit=2000)
    # A thick chunk keeps its inner sphere's edges to that sphere's cap when remeshed, though an
    # edge as long as mesh.resolution would sag past the limit there: 900 km thick, 850 km wide
    # at 150 km on a 1000 km sphere remeshes.
    cfg = case(mesh=dict(thin, xlength=850e3, ylength=850e3, zlength=900e3, resolution=150e3,
                         smallest_size=0.01), control=dict(moving, gravity=0),
               sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'})
    cfg['sim']['modelname'] = 'coarsethick'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsethick', cfg, timeout=600, check=False)
    held_to_spheres('a chunk 900 km thick, 850 km wide, 150 km, remeshed', 'coarsethick', r,
                    thickness=900e3, limit=15e3)
    # Reaching to 15 km from the centre, a 350 km wide chunk at 150 km has a bottom about 5 km
    # across, two flat facets up to 450 m below its sphere: an element standing low on one has
    # its centre below the sphere (112 m) but above the facets, and the chunk remeshes.
    cfg = case(mesh=dict(thin, xlength=350e3, ylength=350e3, zlength=985e3, resolution=150e3,
                         smallest_size=0.01), control=dict(moving, gravity=0, fixed_dt=1),
               sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'}, bc=walls_in)
    cfg['sim']['modelname'] = 'coarsedeep'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsedeep', cfg, timeout=600, check=False)
    held_to_spheres('a chunk 985 km thick, 350 km wide, 150 km, walls moving in, remeshed',
                    'coarsedeep', r, thickness=985e3, limit=985e3 / 7 / 10)
    # A lon/lat chunk wide in longitude is widest between two points half a turn apart at one
    # latitude, not at its corners: 359 by 3 degrees at 60 N, 4 km thick, its 125 km edges would
    # sag 1955 m on the top, past 400 m, and it is refused. A ring 1 degree wide, 20 km thick,
    # has no room across it for edges as long as MMG's smallest size (113.6 km) at
    # smallest_size 0.5, and remeshes, 350 or 359 degrees long.
    ring = dict(thin, chunk_option=0, lon_min=0, lat_min=60, resolution=125e3)
    for lon, lat, thick, smallest in ((359, 63, 4e3, 0.5), (350, 61, 20e3, 0.5),
                                      (359, 61, 20e3, 0.5)):
        cfg = case(mesh=dict(ring, lon_max=lon, lat_max=lat, zlength=thick, smallest_size=smallest),
                   control=dict(moving, gravity=0, fixed_dt=1),
                   sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'},
                   bc=dict(walls_in, **walls))
        cfg['sim']['modelname'] = name = 'coarsering%d_%dkm' % (lon, thick / 1e3)
        r = run_des(Path(a.exe3d), tmp / 'coarse', name, cfg, timeout=600, check=False)
        what = ('a lon/lat chunk %d by %d degrees at 60 N, %g km thick, 125 km, smallest_size %g'
                % (lon, lat - 60, thick / 1e3, smallest))
        if thick < 20e3:
            expect('coarse arcs, %s, its edges sagging past the tenth: refused' % what,
                   r.returncode == 11 and 'is too coarse to remesh' in r.stdout,
                   'exit %d' % r.returncode)
        else:
            held_to_spheres(what + ', remeshed', name, r, thickness=thick, limit=2000)
    cfg = case(mesh=dict(thin, smallest_size=0.45, xlength=5e3, ylength=5e3),
               control=dict(moving, gravity=0, fixed_dt=1),
               sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'}, bc=walls_in)
    cfg['sim']['modelname'] = 'coarsefloor5'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsefloor5', cfg, timeout=600, check=False)
    held_to_spheres('a chunk 5 km wide with smallest_size 0.45, remeshed', 'coarsefloor5', r)
    # Without a moving mesh the restart runs, with mesh.use_mmg_init too: that builds a first mesh
    # only, and the restart reads its mesh.
    cfg = case(mesh=dict(mesh, **mmg), bc=walls, sim=restart)
    cfg['sim']['modelname'] = 'coarserestart'
    r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarserestart', cfg, timeout=600, check=False)
    expect('coarse arcs, the 5 km chunk restarted with mesh.use_mmg_init and no moving mesh runs',
           r.returncode == 0, 'exit %d' % r.returncode)
    # MMG's refinement of the initial mesh places the boundary itself. Where it leaves a boundary
    # edge sagging past a tenth of an element's height across the shell, or an element centre
    # outside the shell, the run stops once the nodes are on the spheres (exit 42); elsewhere the
    # mesh holds both, centres standing low on a bottom facet below the sphere but above the facet
    # (a build without MMG turns use_mmg_init off and runs).
    for what, more, bad in (
            ('great-circle chunk 15 km thick, 300 km', thin15, True),
            ('great-circle chunk 300 km wide, 15 km thick, 200 km',
             dict(thin15, xlength=300e3, ylength=300e3, resolution=200e3), False),
            ('great-circle chunk 25 km thick, 300 km', dict(thin15, zlength=25e3), False),
            ('great-circle chunk 30 km thick, 100 km', dict(thin15, zlength=30e3, resolution=100e3),
             False),
            ('great-circle chunk 300 km wide, 24 km thick, 100 km',
             dict(thin15, xlength=300e3, ylength=300e3, zlength=24e3, resolution=100e3), False),
            ('great-circle chunk 35 km wide, 15 km thick, 200 km',
             dict(thin15, xlength=35e3, ylength=35e3, resolution=200e3), False)):
        cfg = case(mesh=dict(more, **mmg))
        cfg['sim']['modelname'] = 'coarsemmg'
        r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarsemmg', cfg, timeout=600, check=False)
        what += ', mesh.use_mmg_init'
        if bad:
            expect('coarse arcs, %s: stopped' % what,
                   r.returncode == 42 and 'mesh.use_mmg_init left' in r.stdout,
                   'exit %d' % r.returncode)
            continue
        if not ran('coarse arcs, %s' % what, r):
            continue
        ri, height = ro - more['zlength'], more['zlength'] / math.ceil(more['zlength'] /
                                                                         more['resolution'])
        d = Dynearthsol(str(tmp / 'coarse' / 'coarsemmg'))
        x, c = d.read_field(0, 'coordinate'), d.read_field(0, 'connectivity')
        f = d.read_field(0, 'bcflag').astype(int)
        cr = np.linalg.norm(x[c].mean(axis=1), axis=1)
        out = np.count_nonzero((cr < min(ri, bottom_floor(x, c, f))) | (cr > ro))
        sag = 0.0
        for flag, radius in ((32, ro), (16, ri)):   # z1, z0
            on = (f & flag) != 0
            for i, j in itertools.combinations(range(4), 2):
                m = on[c[:, i]] & on[c[:, j]]
                if m.any():
                    mid = 0.5 * (x[c[m, i]] + x[c[m, j]])
                    sag = max(sag, (radius - np.linalg.norm(mid, axis=1)).max())
        expect('coarse arcs, %s: every element centre inside the shell, no edge on a sphere '
               'sagging past %g km' % (what, 0.1 * height / 1e3), out == 0 and sag <= 0.1 * height,
               '%d of %d element centres outside (%d below the inner sphere); largest sag %.3g km'
               % (out, len(cr), np.count_nonzero(cr < ri), sag / 1e3))
    # Full shells, and a thin great-circle chunk, meshed far more coarsely than they are thick.
    # TetGen can leave a point on a facet that the projection onto the spheres pushes through
    # its elements, or a flat element between two radial lines, which collapses the automatic
    # time step: the mesh is checked and, if need be, made again on a finer grid, the last one
    # too. Every element between the spheres, none flat (|6V| under 1e-6 of its longest edge
    # cubed), the first automatic step not collapsed.
    for thick, res, extra in ((800e3, 1700e3, {}), (250e3, 800e3, {'max_ratio': 0}),
                              (750e3, 800e3, {}), (125e3, 800e3, {}),
                              (275e3, 550e3, {'max_ratio': 0}), (15e3, 300e3, great)):
        what = '%s %g km thick at %d km%s' % ('great-circle chunk' if extra is great else
                                              'full shell', thick / 1e3, res / 1e3,
                                              ', max_ratio 0' if 'max_ratio' in extra else '')
        cfg = case(mesh=dict({'chunk_option': 2, 'outer_radius': ro, 'zlength': thick,
                              'resolution': res}, **extra),
                   bc={'vbc_z0': 3, 'vbc_val_z0': 0}, control={'fixed_dt': 0})
        cfg['sim']['modelname'] = 'coarseshell'
        r = run_des(Path(a.exe3d), tmp / 'coarse', 'coarseshell', cfg, timeout=600, check=False)
        if ran('coarse arcs, %s' % what, r):
            d = Dynearthsol(str(tmp / 'coarse' / 'coarseshell'))
            p = d.read_field(0, 'coordinate')[d.read_field(0, 'connectivity')]
            r = np.linalg.norm(p.mean(axis=1), axis=1)
            out = np.count_nonzero((r < ro - thick) | (r > ro))
            e = p[:, 1:] - p[:, :1]
            longest = np.max([np.linalg.norm(p[:, i] - p[:, j], axis=1)
                              for i in range(4) for j in range(i)], axis=0)
            flat = np.abs(np.linalg.det(e)) / longest ** 3
            dt = np.loadtxt(tmp / 'coarse' / 'coarseshell.info', ndmin=2)[-1, 3]
            expect('coarse arcs, %s: every element between its spheres, none flat, the step not '
                   'collapsed' % what, out == 0 and flat.min() >= 1e-6 and dt > 1,
                   '%d of %d element centres outside; smallest |6V| / L^3 %.3g; first dt %.3g s'
                   % (out, len(r), flat.min(), dt))


def check_sector_diffusion(tmp):
    # the same in 2D: a box .poly 300 km wide and 50 km deep with the bump on top every 5 km, and
    # laid over the arc of a sector from 40 degrees (utils/poly_over_arc.py); 200 steps at 5 m^2/s
    folder = tmp / 'sdiff'
    folder.mkdir(parents=True, exist_ok=True)
    radius, width, depth = 1e6, 300e3, 50e3
    xs = np.linspace(0, width, 61)
    top = 2e3 * np.exp(-(xs - width / 2)**2 / (2 * 40e3**2))
    pts = list(zip(xs, top)) + [(width, -depth), (0, -depth)]
    n = len(pts)
    flags = [32] * 60 + [2, 16, 1]
    lines = ['%d 2 0 0' % n] + ['%d %.17g %.17g' % (i, x, z) for i, (x, z) in enumerate(pts)]
    lines += ['%d 1' % n] + ['%d %d %d %d' % (i, i, (i + 1) % n, flags[i]) for i in range(n)]
    lines += ['0', '1', '0 %.17g %.17g 0 -1' % (width / 2, -depth / 2)]
    (folder / 'sbox.poly').write_text('\n'.join(lines) + '\n')
    out = subprocess.run([sys.executable, str(HERE.parents[2] / 'utils' / 'poly_over_arc.py'),
                          str(folder / 'sbox.poly'), str(folder / 'ssector.poly'),
                          '--outer-radius', str(radius), '--angle-min', '40', '--max-length', '6e3'],
                         capture_output=True, text=True)
    amax = [float(l.split('=')[1]) for l in out.stdout.splitlines() if l.startswith('angle_max')]
    if out.returncode or not amax:
        expect('sector: poly_over_arc.py lays the bump over the arc', False, out.stderr.strip())
        return
    res = {}
    for name in ('ssector', 'sbox'):
        mesh = {'meshing_option': 90, 'poly_filename': name + '.poly', 'resolution': 5e3,
                'xlength': width, 'zlength': depth}
        if name == 'ssector':
            mesh.update(angle_min=40, angle_max=amax[0])
            bc = {}
        else:
            mesh['geometry_option'] = 0
            bc = {'vbc_x0': 1, 'vbc_val_x0': 0, 'vbc_x1': 1, 'vbc_val_x1': 0}
        r = run(folder, name, diffusion_case(name, mesh, bc, 5, 200))
        if not ran('%s, surface_process_option 1' % ('sector' if bc == {} else '2D box'), r):
            return
        res[name] = bump_run(Dynearthsol(str(folder / name)), name == 'ssector', radius)
        if name == 'ssector':
            sector_mesh, sector_bc = mesh, bc
    expect_bump('sector', res['ssector'], res['sbox'], math.sqrt(2 * math.pi) * 40e3 * 2e3, 'm^2')
    # adaptive dt: at 5 m^2/s; with the terrigenous and marine ratios at 1000, which scale the 2D
    # update; and restarted at 500 m^2/s from a checkpoint written at 0.005 m^2/s
    cfg = diffusion_case('ssectoradapt', sector_mesh, sector_bc, 5, 20, dt=0)
    if ran('sector, surface_process_option 1, adaptive dt', run(folder, 'ssectoradapt', cfg)):
        expect_stable('sector', Dynearthsol(str(folder / 'ssectoradapt')), True, radius)
    cfg['control'].update(surf_diff_ratio_terrig='1000', surf_diff_ratio_marine='1000')
    if ran('sector, ratios 1000, adaptive dt', run(folder, 'ssectorratio', cfg)):
        expect_stable('sector, ratios 1000', Dynearthsol(str(folder / 'ssectorratio')), True, radius)
    cfg = diffusion_case('ssectorseed', sector_mesh, sector_bc, 0.005, 1, dt=0)
    cfg['sim']['checkpoint_frame_interval'] = '1'
    if ran('sector, checkpoint at 0.005 m^2/s', run(folder, 'ssectorseed', cfg)):
        cfg = diffusion_case('ssectorhot', sector_mesh, sector_bc, 500, 2, dt=0)
        cfg['sim'].update(is_restarting='yes', restarting_from_modelname='ssectorseed',
                          restarting_from_frame='0')
        if ran('sector, restarted at 500 m^2/s', run(folder, 'ssectorhot', cfg)):
            expect_stable('sector, restarted at 500 m^2/s', Dynearthsol(str(folder / 'ssectorhot')),
                          True, radius)

tmp = Path(a.keep).resolve() if a.keep else Path(tempfile.mkdtemp(prefix='sph-check-'))
tmp.mkdir(parents=True, exist_ok=True)
try:
    check_seam(tmp)
    check_weak_zone(tmp)
    check_restart(tmp)
    check_elastic(tmp)
    check_free_slip(tmp)
    check_free_slip_support(tmp)
    check_output(tmp)
    check_net_rotation(tmp)
    check_pt(tmp)
    check_option13(tmp)
    check_option13_taper(tmp)
    check_bottom_temperature(tmp)
    check_external_temperature(tmp)
    check_sector_diffusion(tmp)
    check_coarse_arcs(tmp)
    check_held_spheres(tmp)
    if a.exe3d:
        check_chunk(tmp)
        check_chunk13(tmp)
        check_chunk_walls(tmp)
        check_chunk_diffusion(tmp)
        check_shell(tmp)
finally:
    if not a.keep:
        shutil.rmtree(tmp)

if failures:
    sys.exit('%d check(s) failed' % len(failures))
