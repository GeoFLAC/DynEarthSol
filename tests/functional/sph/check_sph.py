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
- option 13: under remeshing_option 13, n0 and n1 pushed in are back on their radial lines
  after each remesh, with their bottom corners on the bottom arc; and a restart under 13 of
  a run that option 12 turned n0 in brings n0 back to angle_min (needs a usemmg=1 build).
- bottom temperature: under bc.has_bottom_temperature a full annulus conducts to the
  steady profile T(r) = Ts + dT ln(r/ro) / ln(ri/ro), its inner arc held at
  mantle_temperature (with the inner arc insulated it would cool towards Ts instead); and
  the bottom is at mantle_temperature in the first frame, where the half-space start is
  11 K short of it, and right after each remesh (options 10 and 11).
- external temperature: ic.temperature_option 90 on a full annulus gives back a field
  linear in x and z to round-off; a missing file, a node without a temperature or a row
  without its temperature stops the run (exit 20, 12, 12) before the interpolation.
- chunk (with --exe3d): a mesh.chunk_option 1 chunk has its four walls on planes through the
  centre and the volume of its great-circle rectangle, the same at azimuths 0 and 30
  degrees, and a restart that turns it stops (exit 22). Remeshed (option 11, MMG), a
  lithostatic chunk keeps its pressure: right after each remesh the rms error is below
  1e-3 rho g H (a remap whose surface grid ignores the chunk's frame is off by 0.09), and
  its bottom nodes are on the bottom sphere or within a facet's sag of it.
"""
import argparse
import math
import shutil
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


def annulus_poly(path, radius):
    """A full annulus of outer radius radius with 35 km of relief on top."""
    n = 256
    ang = 2 * np.pi * (0.5 + np.arange(n)) / n
    top = radius + 35e3 * np.sin(9 * ang)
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
    expect('seam: moving angle_min changes no marker\'s material', same and diff == 0,
           '%d of %d markers differ, %d compacted' % (diff, len(mt[0]), np.count_nonzero(mt[0] == 1)))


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
    frames = after_remesh(d)
    worst = np.max([sum(wall_offsets(d, fr)[0]) for fr in frames]) if frames else np.inf
    corner = np.max([wall_offsets(d, fr)[1] for fr in frames]) if frames else np.inf
    expect('option 13: both pushed walls are back on their radial lines after each remesh',
           worst < 1e-6, 'largest offset %.3g m after %d remeshes (a step pushes 0.3 m)'
           % (worst, len(frames)))
    expect('option 13: the walls\' bottom corners are on the bottom arc after each remesh',
           corner < 1e-8, 'largest %.3g m off' % corner)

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
                     'chunk_center_lat': 36, 'chunk_azimuth': 30, 'remeshing_option': 11,
                     'quality_check_step_interval': 5, 'min_quality': 0.99},
               control={'gravity': 10, 'has_moving_mesh': 'yes'},
               bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
    cfg['sim']['modelname'] = 'gcremesh'
    r = run_des(Path(a.exe3d), tmp / 'gc', 'gcremesh', cfg, timeout=600, check=False)
    if not ran('chunk remeshed every 5 steps', r):
        return
    d = Dynearthsol(str(tmp / 'gc' / 'gcremesh'))
    rho, g = 3300, 10

    def rms(fr):
        x = d.read_field(fr, 'coordinate')
        s = d.read_field(fr, 'stress')
        depth = radius - np.linalg.norm(x[d.read_field(fr, 'connectivity')].mean(axis=1), axis=1)
        err = (-(s[:, 0] + s[:, 1] + s[:, 2]) / 3 - rho * g * depth) / (rho * g * thickness)
        return np.sqrt((err**2).mean())
    frames = after_remesh(d)
    after = [rms(fr) for fr in frames]
    worst = max(after) if after else np.inf
    expect('chunk: a remesh keeps the lithostatic pressure (rms error below 1e-3 rho g H)',
           len(after) > 0 and worst < 1e-3, '%d remeshes, rms error after them up to %.3g'
           % (len(after), worst))
    sag = 100e3**2 / (8 * (radius - thickness))   # a 100 km facet's below its sphere
    off = []
    for fr in frames:
        x = d.read_field(fr, 'coordinate')
        bottom = (d.read_field(fr, 'bcflag').astype(int) & 16) != 0
        off.append(np.abs(np.linalg.norm(x[bottom], axis=1) - (radius - thickness)).max())
    expect('chunk: option 11 keeps the bottom on its sphere, to a facet\'s sag (%.0f m)' % sag,
           len(off) > 0 and max(off) < sag, 'largest offset %.3g m' % (max(off) if off else np.inf))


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
            a, b = i * nphi + j, i * nphi + (j + 1) % nphi
            tri += [(a, b, b + nphi), (a, b + nphi, a + nphi)]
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
    # temperature
    rows = (folder / 'ext.T').read_text().splitlines(True)
    (folder / 'short.T').write_text(''.join(rows[:-1]))
    (folder / 'col.T').write_text(rows[0].rsplit(' ', 1)[0] + '\n' + ''.join(rows[1:]))
    for what, tfile, code in (('a missing temperature file', 'none.T', 20),
                              ('a node without a temperature', 'short.T', 12),
                              ('a row without its temperature', 'col.T', 12)):
        cfg['ic']['Temp_filename'] = tfile
        r = run(folder, 'bad', cfg)
        expect('external temperature: %s exits %d' % (what, code), r.returncode == code,
               'exit %d' % r.returncode)


tmp = Path(a.keep).resolve() if a.keep else Path(tempfile.mkdtemp(prefix='sph-check-'))
tmp.mkdir(parents=True, exist_ok=True)
try:
    check_seam(tmp)
    check_weak_zone(tmp)
    check_restart(tmp)
    check_elastic(tmp)
    check_option13(tmp)
    check_bottom_temperature(tmp)
    check_external_temperature(tmp)
    if a.exe3d:
        check_chunk(tmp)
finally:
    if not a.keep:
        shutil.rmtree(tmp)

if failures:
    sys.exit('%d check(s) failed' % len(failures))
