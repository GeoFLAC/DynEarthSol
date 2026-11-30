#!/usr/bin/env python3
"""Checks of spherical runs (mesh.geometry_option 1) that the box tests cannot see.

usage: check_sph.py --exe ../../dynearthsol2d [--exe3d ../../dynearthsol3d] [--keep DIR]

Each check_* function edits sector.cfg (a 35-70 degree sector of radius 1,000 km) into its
cases and prints PASS or FAIL for each property it holds, with what it measured. --exe3d adds
the 3D chunk and shell checks. A check that needs h5py, an HDF5 save or scipy prints SKIP
without them.
"""
import argparse
import hashlib
import itertools
import math
import shutil
import subprocess
import sys
import tempfile
from copy import deepcopy
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2]))
from des_test_utils import build_ndims, read_config, run_des  # noqa: E402
from Dynearthsol import Dynearthsol, scan_frames  # noqa: E402
from pt_initial_checkpoint import fields  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
ap.add_argument('--exe', required=True)
ap.add_argument('--exe3d', help='a 3D build, for the great-circle chunk checks')
ap.add_argument('--keep', help='run in this folder and keep it')
a = ap.parse_args()
exe = Path(a.exe).resolve()
exe3d = Path(a.exe3d).resolve() if a.exe3d else None
failures = []

# the great-circle chunk (mesh.chunk_option 1) of the 3D checks
CHUNK = {'outer_radius': 6371e3, 'zlength': 300e3, 'xlength': 1200e3, 'ylength': 800e3,
         'resolution': 100e3, 'chunk_option': 1, 'chunk_center_lon': 127.5,
         'chunk_center_lat': 36, 'chunk_azimuth': 30}


def expect(what, ok, detail=''):
    print('%s %s%s' % ('PASS' if ok else 'FAIL', what, (': ' + detail) if detail else ''), flush=True)
    if not ok:
        failures.append(what)


def case(**sections):
    """sector.cfg with the given {section: {key: value}} changes."""
    cfg = read_config(HERE / 'sector.cfg', inline_comment_prefixes=('#', ';'))
    for s, kv in sections.items():
        for k, v in kv.items():
            cfg[s][k] = str(v)
    return cfg


def run(folder, name, cfg, program=None, timeout=600):
    """Runs cfg as model name in folder with program (the 2D build by default)."""
    cfg['sim']['modelname'] = name
    return run_des(program or exe, folder, name, cfg, timeout=timeout, check=False)


def ran(what, result):
    expect(what + ' runs', result.returncode == 0, 'exit %d' % result.returncode)
    return result.returncode == 0


def h5py_or_skip(what):
    """h5py, or None once a SKIP line for what is printed."""
    try:
        import h5py
    except ImportError:
        print('SKIP %s: needs h5py' % what)
        return None
    return h5py


def hdf5_frame0(stem, what):
    """The HDF5 save of frame 0 of the model at path stem, or None once a SKIP line for what is
    printed."""
    save = Path('%s.save.000000.vtkhdf' % stem)
    if save.is_file():
        return save
    print('SKIP %s: no HDF5 save of frame 0' % what)
    return None


def copy_frame0(stem, folder, name):
    """Frame 0 of the model at path stem (info, save, checkpoint, manifest) copied as model name."""
    for ext in ('info', 'save.000000.vtkhdf', 'chkpt.000000.vtkhdf', 'manifest'):
        shutil.copyfile('%s.%s' % (stem, ext), folder / ('%s.%s' % (name, ext)))


def set_nodal(f, name, value):
    """Writes the nodal field name ('coordinate' or a point field) of an open HDF5 save, and its
    VTKHDF copy where the save has one (3 columns in 2D)."""
    f[name][:] = value
    vtk = 'VTKHDF/grid/Points' if name == 'coordinate' else 'VTKHDF/grid/PointData/' + name
    if vtk in f:
        v = f[vtk][:]
        v[:, :value.shape[1]] = value
        f[vtk][:] = v


def plane_normal(p):
    """The unit normal of the plane through the origin that best fits the points p (rows)."""
    return np.linalg.svd(p, full_matrices=False)[2][-1]


def outward_normals(x, f, bits):
    """The outward unit normals of the walls bits, each a plane fitted to its nodes."""
    out = {}
    for bit in bits:
        w = x[(f & bit) != 0]
        m = plane_normal(w - w.mean(axis=0))
        out[bit] = m if m @ (w.mean(axis=0) - x.mean(axis=0)) > 0 else -m
    return out


def angle_of(xz):
    return np.arctan2(xz[:, 0], xz[:, 1])


def mesh_volume(x, conn):
    """The total volume (2D: area) of the elements conn on the nodes x."""
    e = x[conn[:, 1:]] - x[conn[:, :1]]
    if x.shape[1] == 3:
        return np.abs(np.einsum('ij,ij->i', e[:, 0], np.cross(e[:, 1], e[:, 2]))).sum() / 6
    return np.abs(e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0]).sum() / 2


def write_poly(path, pts, bounds, seed, size=-1):
    """A .poly of the nodes pts (2 or 3 coordinates each) and the boundaries bounds, (nodes, flag)
    pairs (a segment's two nodes in 2D, a facet's polygon in 3D), without holes; one region,
    seeded at seed, its elements up to size (-1: no limit)."""
    nd = len(pts[0])
    lines = ['%d %d 0 0' % (len(pts), nd)]
    lines += ['%d' % i + ''.join(' %.17g' % v for v in q) for i, q in enumerate(pts)]
    lines.append('%d 1' % len(bounds))
    for k, (nodes, flag) in enumerate(bounds):
        if nd == 2:
            lines.append('%d %d %d %d' % (k, nodes[0], nodes[1], flag))
        else:
            lines += ['1 0 %d' % flag, '%d %s' % (len(nodes), ' '.join(map(str, nodes)))]
    lines += ['0', '1', '0' + ''.join(' %.17g' % v for v in seed) + ' 0 %.17g' % size]
    path.write_text('\n'.join(lines) + '\n')


def ring_bounds(n):
    """A full annulus's top (32) and bottom (16) segments, each ring of n nodes, the top first."""
    return [((i, (i + 1) % n), 32) for i in range(n)] + \
        [((n + i, n + (i + 1) % n), 16) for i in range(n)]


def annulus_poly(path, radius, relief=35e3):
    """A full annulus of outer radius radius with relief (35 km) on top."""
    n = 256
    ang = 2 * np.pi * (0.5 + np.arange(n)) / n
    top = radius + relief * np.sin(9 * ang)
    pts = np.concatenate((top[:, None] * np.c_[np.sin(ang), np.cos(ang)],
                          0.9 * radius * np.c_[np.sin(ang), np.cos(ang)]))
    write_poly(path, pts, ring_bounds(n), (0, 0.95 * radius))


def check_seam(tmp):
    """phase_change_option 3 compacts sediment by its depth below the surface: on a full annulus
    with relief, moving angle_min changes no marker's material."""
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


def check_serpentinization_grid_cut(tmp):
    """A rotated mesh and its saved wet-crust grid give the same marker conversions."""
    what = 'serpentinization across the sector angle cut'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    radius, turn = 1e6, np.deg2rad(8)
    cfg = case(sim={'has_initial_checkpoint': 'yes', 'checkpoint_frame_interval': 1,
                    'output_step_interval': 10, 'is_outputting_averaged_fields': 'no'},
               mesh={'outer_radius': radius, 'angle_min': -175, 'angle_max': 175,
                     'resolution': 40e3, 'vt_size': 0.75, 'quality_check_step_interval': 11},
               control={'gravity': 10},
               bc={'vbc_n0': 'ff', 'vbc_val_n0': '[0, 0]', 'vbc_n1': 'ff', 'vbc_val_n1': '[0, 0]'},
               ic={'mattype_option': 1, 'num_mattype_layers': 3, 'layer_mattypes': '[0, 1, 0]',
                   'mattype_layer_depths': '[0.36, 0.76]'},
               mat={'num_materials': 3, 'phase_change_option': 3, 'phase_change_pressure_option': 1,
                    'mattype_mantle': 0, 'mattype_oceanic_crust': 1, 'mattype_sediment': 1,
                    'mattype_serpentinite': 2, 'has_eclogitization': 'no', 'has_serpentinization': 'yes',
                    'serpentinization_thickness': 60e3, 'serpentinization_wet_crust_margin': 4e3})
    if not ran(what + ' seed', run(tmp, 'seed', cfg)):
        return
    if hdf5_frame0(tmp / 'seed', what) is None:
        return
    copy_frame0(tmp / 'seed', tmp, 'turned')
    c, s = np.cos(turn), np.sin(turn)
    with h5py.File(tmp / 'turned.save.000000.vtkhdf', 'r+') as f:
        for name in ('coordinate', 'coord0'):
            set_nodal(f, name, f[name][:] @ [[c, -s], [s, c]])
    with h5py.File(tmp / 'turned.chkpt.000000.vtkhdf', 'r+') as f:
        grid = f['vtopo_dbl']
        # Rotate the cached x origin and all wet-crust x extents together
        # with the mesh. The layout is (x origin, z origin, cell size, extents).
        grid[0] += radius * turn
        grid[3:] += radius * turn

    cfg['sim'].update(max_steps='10', is_restarting='yes', restarting_from_frame='0')
    materials = {}
    for name in ('seed', 'turned'):
        cfg['sim']['restarting_from_modelname'] = name
        if not ran(what + ' ' + name + ' restart', run(tmp, name + '-restart', cfg)):
            return
        d = Dynearthsol(str(tmp / (name + '-restart')))
        if d.steps[-1] != 10:
            expect(what + ' reaches the phase change step', False)
            return
        m = d.read_markers(d.frames[-1], 'markerset')
        order = np.argsort(m['markerset.id'])
        materials[name] = (m['markerset.id'][order], m['markerset.mattype'][order])
    ids, original = materials['seed']
    ids_turned, turned = materials['turned']
    converted = np.count_nonzero(original == 2)
    diff = np.count_nonzero(original != turned) if np.array_equal(ids, ids_turned) else -1
    expect(what + ' preserves the converted markers', converted > 0 and diff == 0,
           '%d converted, %d markers differ' % (converted, diff))


def check_weak_zone(tmp):
    """A Gaussian weak zone centred on angle_min of a full annulus, and wider than it, gives each
    element the Gaussian of its nearest periodic image."""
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
    """A restart that changes mesh.zlength stops (exit 22); one that keeps it runs. A restart
    that holds the free top's radial velocity (vbc_z1 1) starts with it 0."""
    # both walls pushed in on a moving mesh, which gives the free top a radial velocity
    pushed = {'control': {'has_moving_mesh': 'yes', 'fixed_dt': 1},
              'bc': {'vbc_val_n0': -1e-3, 'vbc_val_n1': -1e-3}}
    cfg = case(sim={'max_steps': 2, 'checkpoint_frame_interval': 1,
                    'has_initial_checkpoint': 'yes'}, **pushed)
    if not ran('restart seed', run(tmp / 'rs', 'seed', cfg)):
        return
    for dz, code in ((0, 0), (20e3, 22)):
        cfg = case(sim={'max_steps': 2, 'is_restarting': 'yes', 'restarting_from_modelname': 'seed',
                        'restarting_from_frame': 0},
                   mesh={'zlength': 150e3 + dz}, **pushed)
        r = run(tmp / 'rs', 're%d' % dz, cfg)
        expect('restart with zlength %+g km exits %d' % (dz / 1e3, code), r.returncode == code,
               'exit %d' % r.returncode)

    cfg = case(sim={'max_steps': 3, 'is_restarting': 'yes', 'restarting_from_modelname': 'seed',
                    'restarting_from_frame': 2}, **pushed)
    cfg['bc'].update({'vbc_z1': '1', 'vbc_val_z1': '0'})
    if not ran('restart holding the top radially', run(tmp / 'rs', 'radial', cfg)):
        return

    def top_radial(name):
        """The largest radial velocity of the top nodes off the walls at frame 2 of model name,
        and the largest speed there."""
        d = Dynearthsol(str(tmp / 'rs' / name))
        x, v = d.read_field(2, 'coordinate'), d.read_field(2, 'velocity')
        top = d.read_field(2, 'bcflag').astype(int).ravel() == 32   # z1 alone
        vr = np.abs((v * x).sum(axis=1) / np.linalg.norm(x, axis=1))[top]
        return vr.max(), np.linalg.norm(v[top], axis=1).max()

    before = top_radial('seed')[0]
    after, speed = top_radial('radial')
    expect('a restart that holds the free top radially (vbc_z1 1) starts with its radial '
           'velocity 0, to 4 ulp of its largest speed',
           after <= 4 * np.spacing(speed) < before,
           '%.3g m/s, %.3g m/s in the checkpoint' % (after, before))


def check_round_spans(tmp):
    """Angles 180 or 360 degrees apart to their rounding (76.1 to 256.1) are read as that."""
    folder = tmp / 'spans'
    cfg = case(mesh={'angle_min': 76.1, 'angle_max': 256.1, 'remeshing_option': 13})
    ran('a 76.1 to 256.1 degree sector (180 to its rounding) under option 13',
        run(folder, 'half', cfg))
    cfg = case(mesh={'angle_min': 152.2, 'angle_max': 512.2})
    if ran('a 152.2 to 512.2 degree annulus (360 to its rounding)', run(folder, 'ring', cfg)):
        f = Dynearthsol(str(folder / 'ring')).read_field(0, 'bcflag').astype(int)
        walls = np.count_nonzero(f & (64 | 128))   # n0, n1
        expect('152.2 to 512.2 degrees: a full annulus, no node on a wall', walls == 0,
               '%d wall nodes' % walls)


def check_shape_limits(tmp):
    """A domain the generators cannot mesh stops before them (exit 11 within a minute), saying
    what is wrong; lon/lat chunks 0.0002 degrees short of a pole (its facets there 1e-4 as wide
    as long), 0.0005 degrees short of a full turn, and 2 degrees square down to 4 km from the
    centre (139 m wide there) run."""
    folder = tmp / 'limits'
    lonlat = {'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0}
    great = {'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0}
    small = {'outer_radius': 1e6, 'zlength': 150e3, 'resolution': 125e3}
    pole = dict(outer_radius=1e6, zlength=20e3, resolution=10e3, chunk_option=0, lon_min=0,
                lon_max=70, lat_max=-88, max_ratio=0)
    if exe3d:
        ran('a lon/lat chunk 0.0002 degrees short of the pole',
            run(folder, 'pole', case(mesh=dict(pole, lat_min=-89.9998), bc=lonlat), exe3d))
        turn = dict(small, chunk_option=0, lon_min=0, lon_max=359.9995, lat_min=0, lat_max=2,
                    max_ratio=0)
        ran('a lon/lat chunk 0.0005 degrees short of a full turn',
            run(folder, 'turn', case(mesh=turn, bc=lonlat), exe3d))
        deep = dict(outer_radius=1e6, zlength=996e3, resolution=30e3, chunk_option=0, lon_min=0,
                    lon_max=2, lat_min=0, lat_max=2, max_ratio=0)
        ran('a lon/lat chunk 2 degrees square down to 4 km from the centre',
            run(folder, 'deep', case(mesh=deep, bc=lonlat), exe3d))

    turns = 360 * 2**40
    refused = [
        (exe, 'angles 2^40 turns out', {'angle_min': 36 + turns, 'angle_max': 72 + turns}, {},
         'within two turns of 0'),
        (exe, 'an infinite outer radius', {'outer_radius': 'inf'}, {}, 'outer_radius finite'),
        (exe, 'resolution 0', {'resolution': 0}, {}, 'mesh.resolution > 0'),
        (exe, 'a sector 1e-14 degrees wide', {'angle_min': 45, 'angle_max': 45.00000000000001},
         {}, 'too narrow to mesh'),
        (exe, 'a shell 2e-10 m thick', {'zlength': 2e-10}, {}, 'too narrow to mesh'),
        (exe, 'a 20 m thick annulus at 0.1 mm resolution',
         {'angle_min': 0, 'angle_max': 360, 'zlength': 20, 'resolution': 1e-4}, {}, 'pieces'),
    ]
    if exe3d:
        refused += [
            (exe3d, 'a great-circle chunk at azimuth nan', dict(CHUNK, chunk_azimuth='nan'),
             great, 'chunk_azimuth within two turns'),
            (exe3d, 'a lon/lat chunk 1e-14 degrees short of the pole',
             dict(small, chunk_option=0, lon_min=0, lon_max=70, lat_min=88,
                  lat_max=89.99999999999999), lonlat, 'narrows to a point'),
            (exe3d, 'a lon/lat chunk 1e-6 degrees short of the pole, its facets slivers there',
             dict(pole, lat_min=-89.999999, max_ratio=2), lonlat, 'a sliver TetGen'),
            (exe3d, 'a lon/lat chunk 1e-5 degrees wide at 10 km resolution',
             dict(pole, lon_max=1e-5, lat_min=0, lat_max=2), lonlat,
             'elements, more than an int numbers'),
            (exe3d, 'a lon/lat chunk 0.00185 degrees wide narrowing toward the pole',
             dict(pole, lon_max=0.00185, lat_min=88, lat_max=89.95), lonlat,
             'elements, more than an int numbers'),
            (exe3d, 'a great-circle chunk 10 m wide at 125 km resolution',
             dict(CHUNK, xlength=10, ylength=200e3, **small), great,
             'elements, more than an int numbers'),
            (exe3d, 'a great-circle chunk pi * outer_radius wide to its rounding',
             dict(CHUNK, xlength=3141592.6535897925, ylength=200e3, **small), great,
             'narrows to a point'),
            (exe3d, 'a great-circle chunk of 12900 grid cells each way',
             dict(CHUNK, xlength=1290e3, ylength=1290e3, zlength=1290e3, resolution=100), great,
             'nodes, more than an int numbers'),
            (exe3d, 'a full shell at 100 m resolution',
             dict(CHUNK, chunk_option=2, zlength=1290e3, resolution=100), {},
             'nodes, more than an int numbers'),
        ]
    for program, what, mesh, bc, says in refused:
        try:
            r = run(folder, 'refused', case(mesh=mesh, bc=bc), program, timeout=60)
            code, said = r.returncode, says in r.stdout
        except subprocess.TimeoutExpired:
            code, said = None, False
        expect('%s is refused' % what, code == 11 and said, 'exit %s' % code)


def check_elastic(tmp):
    """bc.has_elastic_foundation pulls a bottom moved outward back along the radius, and adds
    nothing to a mesh that is only turned (HDF5 output: the case edits a saved frame)."""
    h5py = h5py_or_skip('elastic')
    if not h5py:
        return
    k = 1e11
    # gravity on: apply_stress_bcs, which adds the foundation, does nothing without it
    base = dict(mesh={'angle_min': 0, 'angle_max': 360, 'resolution': 20e3},
                control={'gravity': 10}, bc={'vbc_z0': 0},
                sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('elastic seed', run(tmp / 'el', 'seed', case(**base))):
        return
    save = hdf5_frame0(tmp / 'el' / 'seed', 'elastic')
    if not save:
        return
    turn = math.radians(1)
    rot = np.array([[math.cos(turn), -math.sin(turn)], [math.sin(turn), math.cos(turn)]])
    for label in ('radial', 'turned'):
        folder = tmp / ('el-' + label)
        folder.mkdir()
        copy_frame0(tmp / 'el' / 'seed', folder, 'seed')
        with h5py.File(folder / save.name, 'r+') as f:
            x = f['coordinate'][:]
            bottom = (f['bcflag'][:].reshape(-1).astype(int) & 16) != 0
            if label == 'radial':
                x[bottom] += 10 * x[bottom] / np.linalg.norm(x[bottom], axis=1)[:, None]
            else:
                x = x @ rot.T
            set_nodal(f, 'coordinate', x)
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


def shell_misfit(x, c, f, ro, ri):
    """Of a 3D shell's mesh between radii ro and ri: its element centres' radii, the number of
    them outside the shell (below the bottom's facets too), and the largest sag of an edge on
    the top or bottom sphere, from the angle between its ends."""
    cr = np.linalg.norm(x[c].mean(axis=1), axis=1)
    out = np.count_nonzero((cr < min(ri, bottom_floor(x, c, f))) | (cr > ro))
    sag = 0.0
    for flag, radius in ((32, ro), (16, ri)):   # z1, z0
        on = (f & flag) != 0
        for i, j in itertools.combinations(range(4), 2):
            m = on[c[:, i]] & on[c[:, j]]
            p, q = x[c[m, i]], x[c[m, j]]
            angle = np.arctan2(np.linalg.norm(np.cross(p, q), axis=1), (p * q).sum(axis=1))
            sag = max(sag, (radius * (1 - np.cos(0.5 * angle))).max(initial=0))
    return cr, out, sag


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
    if exe3d:
        cases.append(('chunk', exe3d, CHUNK,
                      {'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0}, {},
                      ((16, 'bottom', 0.),)))
    for label, program, mesh, bc, control, sides in cases:
        cfg = case(sim={'max_steps': 4}, mesh=mesh, control=control,
                   bc=dict(bc, vbc_val_n0=-push, vbc_z0=1, vbc_val_z0=0))
        name = 'fs' + label
        r = run(tmp / 'fs', name, cfg, program)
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
        # the starting wall passes the centre
        n0 = plane_normal(x0[(d.read_field(0, 'bcflag').astype(int) & 64) != 0])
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
    segs = [((i, i + 1), 32) for i in range(n - 1)] + [((n + i, n + i + 1), 16) for i in range(n - 1)]
    segs += [((n, 0), 64), ((2 * n - 1, n - 1), 128)]
    mid = np.radians((top[0] + top[1] + bottom[0] + bottom[1]) / 4)
    write_poly(path, pts, segs, ((radius - thickness / 2) * math.sin(mid),
                                 (radius - thickness / 2) * math.cos(mid)))


def uneven_annulus_poly(path, outer, inner, n=128):
    """A full annulus whose arcs' nodes alternate 0.6 and 1.4 times their mean spacing."""
    ang = 2 * np.pi * (np.arange(n) + 0.2 * (-1) ** np.arange(n)) / n
    pts = np.concatenate([r * np.c_[np.sin(ang), np.cos(ang)] for r in (outer, inner)])
    write_poly(path, pts, ring_bounds(n), (0, 0.5 * (outer + inner)))


def check_free_slip_support(tmp):
    """A free-slip sphere's facets are chords: where its nodes are unevenly spaced, the pressure
    inside pushes each one along its facets' mean normal, off its radius. Lithostatic, at rest,
    a full annulus whose arcs' nodes alternate 0.6 and 1.4 times their spacing (and, with
    --exe3d, a full shell, its cubed spheres uneven near the cube's corners) has no larger
    tangential force on its bottom nodes than the discretization leaves inside."""
    folder = tmp / 'fss'
    folder.mkdir(parents=True, exist_ok=True)
    uneven_annulus_poly(folder / 'uneven.poly', 1e6, 700e3)
    runs = [('annulus', exe, {'angle_min': 0, 'angle_max': 360, 'meshing_option': 90,
                              'poly_filename': 'uneven.poly'})]
    if exe3d:
        runs.append(('shell', exe3d, {'chunk_option': 2, 'resolution': 100e3}))
    for label, program, mesh in runs:
        cfg = case(mesh=dict(mesh, zlength=300e3), control={'gravity': 10},
                   bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0},
                   mat={'rheology_type': 'elastic'})
        if not ran('free slip under pressure, %s' % label,
                   run(folder, label, cfg, program)):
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
    h5py = h5py_or_skip('net rotation')
    if not h5py:
        return
    cfg = case(mesh={'angle_min': 0, 'angle_max': 360, 'resolution': 50e3},
               bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('net rotation seed', run(tmp / 'nr', 'nrseed', cfg)):
        return
    save = hdf5_frame0(tmp / 'nr' / 'nrseed', 'net rotation')
    if not save:
        return
    omega = 1e-9   # rad/s: 1 mm/s at the outer arc
    with h5py.File(save, 'r+') as f:
        x = f['coordinate'][:]
        set_nodal(f, 'velocity', omega * np.c_[-x[:, 1], x[:, 0]])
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
    if exe3d:
        cfg = case(mesh={'zlength': 300e3, 'xlength': 600e3, 'ylength': 600e3, 'resolution': 50e3,
                         'chunk_option': 1},
                   control=dict(PT, gravity=0.1), mat=UNLOADED,
                   bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
        r = run(tmp / 'pt', 'ptchunk', cfg, exe3d)
        if ran('PT, chunk', r):
            expect_compaction('PT, chunk with free-slip walls: one step compacts it as a sphere '
                              'does', Dynearthsol(str(tmp / 'pt' / 'ptchunk')), 0.1, 1e6, 700e3, 3)

    h5py = h5py_or_skip('PT, turned sector')
    if not h5py:
        return
    base = dict(control={'gravity': 10}, mat={'rheology_type': 'elastic'},
                bc={'vbc_val_n0': -1e-3, 'vbc_n1': 'ff', 'vbc_val_n1': '[0, 0]'},
                sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('PT, sector seed', run(tmp / 'pt', 'ptseed', case(**base))):
        return
    save = hdf5_frame0(tmp / 'pt' / 'ptseed', 'PT, turned sector')
    if not save:
        return
    turn = math.radians(-52.5)
    rot = np.array([[math.cos(turn), math.sin(turn)], [-math.sin(turn), math.cos(turn)]])
    steps = {}
    for label, angles in (('same', (35, 70)), ('turned', (-17.5, 17.5))):
        folder = tmp / ('pt-' + label)
        folder.mkdir()
        copy_frame0(tmp / 'pt' / 'ptseed', folder, 'ptseed')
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
    segs = [((i, i + 1), 32) for i in range(nt - 1)] + \
        [((nt + i, nt + i + 1), 16) for i in range(nb - 1)]
    if split:
        middle = 0.5 * (pts[[nt, nt + nb - 1]] + pts[[0, nt - 1]])
        pts = np.concatenate([pts, middle])
        n = nt + nb
        segs += [((nt, n), 64), ((n, 0), 256), ((nt + nb - 1, n + 1), 128), ((n + 1, nt - 1), 512)]
    else:
        segs += [((nt, 0), 64), ((nt + nb - 1, nt - 1), 128)]
    inside = (radius - thickness / 2) * np.array([math.sin(math.radians(turn)),
                                                  math.cos(math.radians(turn))])
    write_poly(path, pts, segs, inside)


def melt_off(des2vtk, d, frame, depth):
    """How far 2vtk.py -melt's melting index of each element in frame of the run d is from the
    index of the element's mean temperature at depth (m below the top, one per element)."""
    T = d.read_field(frame, 'temperature')[d.read_field(frame, 'connectivity')].mean(axis=1)
    melt = (T - 273 + depth * 3e-4) - (1120 + 680 / 7e9 * depth * 9.8 * 2900)
    des2vtk.output_melting = True
    try:
        _, cell = des2vtk.calculate_derived_data(d, frame)
    finally:
        des2vtk.output_melting = False
    return np.abs(cell['melting'][0] - melt)


def convert(folder, args, timeout=120):
    """Runs 2vtk.py with args in folder: its exit code (None past timeout seconds) and its
    stderr."""
    try:
        r = subprocess.run([sys.executable, str(HERE.parents[2] / '2vtk.py')] + args, cwd=folder,
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, ''
    return r.returncode, r.stderr


def check_output(tmp):
    """Every save of a sector (and, with --exe3d, a chunk) carries each node's elevation,
    |x| - outer_radius; 2vtk.py takes the horizon as the initial elevation and the initial
    location as the sector's angle, or the chunk's longitude and latitude (needs scipy)."""
    runs = [('sector', exe, {})]
    if exe3d:
        runs.append(('chunk', exe3d,
                     {'chunk_option': 1, 'xlength': 600e3, 'ylength': 400e3, 'resolution': 100e3,
                      'chunk_center_lon': 127.5, 'chunk_center_lat': 36}))
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location('des2vtk', HERE.parents[2] / '2vtk.py')
        des2vtk = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(des2vtk)
    except ImportError as e:
        print('SKIP output, 2vtk.py: %s' % e)
        des2vtk = None
    for label, program, mesh in runs:
        cfg = case(mesh=mesh, bc={'vbc_n2': 1, 'vbc_n3': 1} if program != exe else {})
        name = 'out' + label
        if not ran('output, %s' % label,
                   run(tmp / 'out', name, cfg, program)):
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
        point, _ = des2vtk.calculate_derived_data(d, 1)
        horizon = point['horizon'][0] - d.read_field(0, 'elevation')
        # each node's initial location, from its coordinates in frame 0: its angle from +z toward
        # +x (2D), or its longitude and latitude (3D), in degrees
        x0 = d.read_field(0, 'coordinate')
        if program == exe:
            loc = {'location_angle': np.degrees(angle_of(x0))}
        else:
            loc = {'longitude': np.degrees(np.arctan2(x0[:, 1], x0[:, 0])),
                   'latitude': np.degrees(np.arcsin(x0[:, 2] / np.linalg.norm(x0, axis=1)))}
        where = max(np.abs((point[k][0] - v + 180) % 360 - 180).max() for k, v in loc.items())
        expect('output, %s: 2vtk.py gives the initial elevation as the horizon and the initial '
               'location' % label, np.abs(horizon).max() < 1e-6 and where < 1e-9,
               'horizon off by up to %.3g m; %s off by up to %.3g degrees'
               % (np.abs(horizon).max(), ' and '.join(loc), where))
        if program == exe:
            # -melt: the melting index at each element's depth below the top, R - |x| here
            c = x[d.read_field(1, 'connectivity')].mean(axis=1)
            off = melt_off(des2vtk, d, 1, 1e6 - np.linalg.norm(c, axis=1)).max()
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
                what = 'wide sector, walls slanted %d degrees%s' % (
                    tilt, ', turned 90 degrees, tops of the walls n2 and n3' if split else '')
                if not ran('output, ' + what, run(tmp / 'out', wide, cfg)):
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
                off = melt_off(des2vtk, w, 1, depth)
                expect('output, %s: 2vtk.py -melt follows its top along the arc' % what,
                       off.max() < 1e-6, '%d of %d elements off by more than 1e-6, up to %.3g'
                       % ((off > 1e-6).sum(), len(off), off.max()))
            # and on a mesh with more nodes than an int32 node pair key holds (46341^2 > 2^31)
            cfg = case(mesh={'resolution': 0.9e3})
            if ran('output, sector of 0.9 km', run(tmp / 'out', 'outbig', cfg)):
                b = Dynearthsol(str(tmp / 'out' / 'outbig'))
                xb, cb = b.read_field(0, 'coordinate'), b.read_field(0, 'connectivity')
                top = (b.read_field(0, 'bcflag').astype(int) & 32) != 0
                edges, ends = des2vtk.top_arc(cb, top)
                expect('output, sector of 0.9 km: 2vtk.py finds each top edge and the two ends',
                       len(xb) > 46341 and len(edges) == top.sum() - 1 and len(ends) == 2,
                       '%d nodes, %d of %d top edges, %d ends'
                       % (len(xb), len(edges), top.sum() - 1, len(ends)))
                c = xb[cb].mean(axis=1)
                off = melt_off(des2vtk, b, 0, 1e6 - np.linalg.norm(c, axis=1)).max()
                expect('output, sector of 0.9 km: 2vtk.py -melt takes the depth along the radius',
                       off < 1e-6, 'melting index off by up to %.3g' % off)
                code, _ = convert(tmp / 'out', ['-melt', '-ncpu', '1', 'outbig', '0', '0'],
                                  timeout=300)
                expect('output, sector of 0.9 km: 2vtk.py -melt converts it', code == 0,
                       'exit %s' % code)
        else:
            # refused before a frame is converted, not in a worker the converter waits for
            code, err = convert(tmp / 'out', ['-melt', '-ncpu', '1', name, '0', '1'])
            said = 'a 3D spherical run has none' in err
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
                code, err = convert(tmp / 'out',
                                    mode + ['-melt', '-ncpu', '1', 'mix' + name, '0', '1'])
                said = 'a 3D spherical run has none' in err
                written = sorted((tmp / 'out').glob('mix' + name + '.0*.vt*')) + \
                    sorted((tmp / 'out').glob('mix' + name + '*.series'))
                same = digest() == before
                expect('output, chunk: 2vtk.py %s-melt on frames with and without the elevation '
                       'stops first' % ''.join(m + ' ' for m in mode),
                       code not in (0, None) and said and not written and same,
                       'exit %s, %s, %d files written, frames %s'
                       % (code, 'refused' if said else 'no refusal', len(written),
                          'unchanged' if same else 'changed'))


def expect_restart_at_2(what, folder, name, cfg, program, how, fields, limit, within=''):
    """Runs cfg (4 steps, output each step) checkpointed as model name in folder, labelled what
    and how, and restarted from its frame 2 as name + 'r': the restart ends at the run's last
    step, each of fields there at most limit(field, its largest value in the run) from the
    run's."""
    units = {'coordinate': 'm', 'displacement': 'm', 'stress': 'Pa', 'temperature': 'K'}
    cfg['sim'].update({'has_output_during_remeshing': 'no', 'checkpoint_frame_interval': '1'})
    if not ran('%s%s, checkpointed' % (what, how), run(folder, name, cfg, program)):
        return
    cfg['sim'].update({'is_restarting': 'yes', 'restarting_from_modelname': name,
                       'restarting_from_frame': '2'})
    if not ran('%s restarted at step 2' % what, run(folder, name + 'r', cfg, program)):
        return
    full, again = (Dynearthsol(str(folder / n)) for n in (name, name + 'r'))
    last = {f: full.read_field(full.frames[-1], f) for f in fields}
    diff = {f: np.abs(last[f] - again.read_field(again.frames[-1], f)).max() for f in fields}
    expect('%s: a restart at step 2 ends where the run does at step 4%s' % (what, within),
           full.steps[-1] == again.steps[-1] and
           all(diff[f] <= limit(f, np.abs(last[f]).max()) for f in fields),
           'step %d / %d; %s apart' % (full.steps[-1], again.steps[-1], ', '.join(
               '%s %.3g %s' % (f, diff[f], units[f]) for f in fields)))


def check_option13(tmp):
    """remeshing_option 13 on a sector: its pushed walls are back on their radial lines after each
    remesh, a restart ends where the run does, and after option 12 it brings n0 back."""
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
    # ends where the run does at step 4, to the rounding of the coordinates, 4 ulp of the
    # sector's outer radius
    expect_restart_at_2('option 13', tmp / 'o13', 'o13s', cfg, exe, '',
                        ('coordinate', 'displacement', 'stress', 'temperature'),
                        lambda f, top: 4 * np.spacing(1e6 if f in ('coordinate', 'displacement')
                                                      else top),
                        ', to 4 ulp of the radius (stress and temperature of their largest values)')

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
    """A great-circle chunk: its walls, spheres and volume as generated, a restart that turns it
    refused, and its pressure and bottom kept through remeshes under option 1."""
    radius, thickness, xl, yl = (CHUNK[k] for k in ('outer_radius', 'zlength', 'xlength',
                                                    'ylength'))
    vol = {}
    for az in (0, 30):
        cfg = case(sim={'max_steps': 1, 'checkpoint_frame_interval': 1},
                   mesh=dict(CHUNK, chunk_azimuth=az),
                   bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
        name = 'gc%d' % az
        r = run(tmp / 'gc', name, cfg, exe3d)
        if not ran('chunk, azimuth %d' % az, r):
            return
        d = Dynearthsol(str(tmp / 'gc' / name))
        x = d.read_field(0, 'coordinate')
        c = d.read_field(0, 'connectivity')
        f = d.read_field(0, 'bcflag').astype(int)
        vol[az] = mesh_volume(x, c)
        off = max(np.abs(x[(f & bit) != 0] @ plane_normal(x[(f & bit) != 0])).max()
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
               mesh=dict(CHUNK, chunk_azimuth=40),
               bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
    r = run(tmp / 'gc', 'gcturned', cfg, exe3d)
    expect('chunk: a restart that turns the chunk exits 22', r.returncode == 22,
           'exit %d' % r.returncode)

    # lithostatic from the start; every 5th step remeshes (min_quality 0.99) and puts the bottom
    # back on its sphere
    cfg = case(sim={'max_steps': 15, 'output_step_interval': 5, 'has_output_during_remeshing': 'yes'},
               mesh=dict(CHUNK, remeshing_option=1, quality_check_step_interval=5,
                         min_quality=0.99),
               control={'gravity': 10, 'has_moving_mesh': 'yes'},
               bc={'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})
    r = run(tmp / 'gc', 'gcremesh', cfg, exe3d)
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
    pts = [(r * u, r * v, r * w) for r in (outer, inner) for u, v, w in dirs]
    facets = [([6 * k + v for v in f], flag) for k, flag in ((0, 32), (1, 16)) for f in faces]
    t = (outer + inner) / 6   # t (1, 1, 1) lies between the two
    write_poly(path, pts, facets, (t, t, t), 1e-3 * outer**3)


def check_shell(tmp):
    """mesh.chunk_option 2, the full shell: it starts with its spheres where they belong and no
    walls; lithostatic, it keeps its pressure through forced remeshes; with free-slip spheres a
    rigid rotation added to its checkpoint's velocity is gone after one step."""
    radius, thickness = 6371e3, 2890e3
    mesh = {'outer_radius': radius, 'zlength': thickness, 'resolution': 500e3, 'chunk_option': 2}
    cfg = case(sim={'max_steps': 15, 'output_step_interval': 5, 'has_output_during_remeshing': 'yes'},
               mesh=dict(mesh, remeshing_option=1, quality_check_step_interval=5, min_quality=0.99),
               control={'gravity': 10, 'has_moving_mesh': 'yes'})
    r = run(tmp / 'shell', 'shell', cfg, exe3d)
    if not ran('shell remeshed every 5 steps', r):
        return
    d = Dynearthsol(str(tmp / 'shell' / 'shell'))
    x = d.read_field(0, 'coordinate')
    c = d.read_field(0, 'connectivity')
    f = d.read_field(0, 'bcflag').astype(int)
    vol = mesh_volume(x, c)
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
    if ran('shell from a .poly', run(tmp / 'shell', 'shellpoly', pcfg, exe3d)):
        dp = Dynearthsol(str(tmp / 'shell' / 'shellpoly'))
        vp = mesh_volume(dp.read_field(0, 'coordinate'), dp.read_field(0, 'connectivity'))
        expect('shell: one read from a .poly keeps its cavity (two octahedra, 4/3 (R^3 - r^3))',
               abs(vp / (4 * (1e18 - 1.25e17) / 3) - 1) < 1e-9,
               'volume %.6g m^3 (filled: %.6g)' % (vp, 4e18 / 3))
    # MMG's refinement of the initial mesh would move that boundary, which has nothing to be
    # checked against: refused
    pcfg['mesh']['use_mmg_init'] = 'yes'
    r = run(tmp / 'shell', 'shellpolymmg', pcfg, exe3d)
    expect('shell: a .poly with mesh.use_mmg_init is refused',
           r.returncode == 11 and 'use mesh.use_mmg_init = no' in r.stdout, 'exit %d' % r.returncode)
    expect('shell: a remesh keeps the lithostatic pressure (rms error below 1e-3 rho g H) and the '
           'bottom on its sphere', len(after) > 0 and max(after) < 1e-3 and max(off) < 1e-6,
           '%d remeshes, rms error after them up to %.3g, bottom up to %.3g m off'
           % (len(after), max(after) if after else np.inf, max(off) if off else np.inf))

    h5py = h5py_or_skip('shell rotation')
    if not h5py:
        return
    cfg = case(mesh=mesh, bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes'})
    if not ran('shell rotation seed', run(tmp / 'shell', 'shellseed', cfg, exe3d)):
        return
    save = hdf5_frame0(tmp / 'shell' / 'shellseed', 'shell rotation')
    if not save:
        return
    omega = 1e-9 * np.array([0.3, 0.5, 0.8])   # rad/s, a tilted axis
    with h5py.File(save, 'r+') as fh:
        x = fh['coordinate'][:]
        set_nodal(fh, 'velocity', np.cross(omega, x))
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='shellseed',
                      restarting_from_frame='0', max_steps='1')
    if not ran('shell rotation, turned', run(tmp / 'shell', 'shellturned', cfg, exe3d)):
        return
    d = Dynearthsol(str(tmp / 'shell' / 'shellturned'))
    left = np.abs(d.read_field(d.frames[-1], 'velocity')).max()
    speed = np.linalg.norm(omega) * radius
    expect('shell: a rigid rotation of a free-slip shell is gone after one step',
           left < 1e-9 * speed, 'largest velocity left %.3g m/s of %.3g' % (left, speed))


def check_prem_depth(tmp):
    """PREM looks up radial depth in a spherical domain."""
    ro = 6371e3
    south = dict(CHUNK, outer_radius=ro, zlength=150e3, xlength=400e3, ylength=300e3,
                 resolution=50e3, chunk_center_lat=-65)
    for program, name, mesh in ((exe, 'south-sector', {'angle_min': 145, 'angle_max': 180}),
                                (exe3d, 'south-chunk', south)):
        if program is None:
            continue
        cfg = case(mesh=dict(mesh, outer_radius=ro, resolution=50e3),
                   control={'gravity': 9.81, 'ref_pressure_option': 1},
                   ic={'mattype_option': 1},
                   mat={'num_materials': 2, 'rho0': '[3200, 3300]'})
        r = run(tmp / name, name, cfg, program)
        expect('PREM: %s is 150 km deep' % name,
               r.returncode == 0 and 'using simplest control.ref_pressure_option' not in r.stdout,
               'exit %d' % r.returncode)

    # The imported inner boundary reaches 3000 km, below the nominal 2800 km bottom.
    folder = tmp / 'deep-sector'
    folder.mkdir(parents=True, exist_ok=True)
    angles = np.radians([35, 70])
    pts = [(r * math.sin(a), r * math.cos(a))
           for r, arc in ((ro, angles), (ro - 3000e3, angles[::-1])) for a in arc]
    seed = (ro - 1500e3) * np.array([math.sin(angles.mean()), math.cos(angles.mean())])
    bounds = [((0, 1), 32), ((1, 2), 128), ((2, 3), 16), ((3, 0), 64)]
    write_poly(folder / 'deep.poly', pts, bounds, seed)
    cfg = case(mesh={'outer_radius': ro, 'zlength': 2800e3, 'resolution': 500e3,
                     'meshing_option': 91, 'poly_filename': 'deep.poly'},
               control={'gravity': 9.81, 'ref_pressure_option': 1},
               ic={'mattype_option': 1}, mat={'num_materials': 2, 'rho0': '[3200, 3300]'})
    r = run(folder, 'deep', cfg)
    expect('PREM: an imported inner boundary below the table is refused',
           r.returncode == 11 and 'but the mesh reaches ' in r.stdout,
           'exit %d' % r.returncode)


def check_held_spheres(tmp):
    """Free-slip spheres held at their radii stay on them through forced remeshes, with the top
    and bottom nodes pinned (the default) and unpinned (mesh.mmg_remesh_pin_surface = no): a
    remesh that moves their nodes puts them back."""
    runs = [('annulus', exe, 1e6, 150e3, {'angle_min': 0, 'angle_max': 360, 'resolution': 25e3})]
    if exe3d:
        runs.append(('shell', exe3d, 6371e3, 2890e3,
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
        label = 'held spheres, %s%s' % (what, '' if pinned else ', top and bottom unpinned')
        if not ran(label, run(tmp / 'held', name, cfg, program)):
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
    if ran('held spheres, top moved out by 1 m',
           run(tmp / 'held', 'heldseed', cfg)):
        cfg = case(sim={'max_steps': 2, 'has_output_during_remeshing': 'yes',
                        'is_restarting': 'yes', 'restarting_from_modelname': 'heldseed',
                        'restarting_from_frame': 1},
                   mesh=dict(mesh, remeshing_option=0, min_quality=0.99),
                   control={'has_moving_mesh': 'yes'},
                   bc={'vbc_z0': 1, 'vbc_val_z0': 0, 'vbc_z1': 1, 'vbc_val_z1': 0})
        if ran('held spheres, then held from a restart',
               run(tmp / 'held', 'heldmoved', cfg)):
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
        label = 'held spheres, imported top with %g m of relief' % height
        if not ran(label, run(tmp / 'held', name, cfg)):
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
        label = 'held spheres, a sector pushed in through n0 (code %d)' % code
        if not ran(label, run(tmp / 'held', name, cfg)):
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
    label = 'held spheres, n0 slanted holding every component'
    if ran(label, run(tmp / 'held', 'heldslant', cfg)):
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
    outer, inner = CHUNK['outer_radius'], CHUNK['outer_radius'] - CHUNK['zlength']
    lonlat = {k: CHUNK[k] for k in ('outer_radius', 'zlength', 'resolution')}
    chunks = [('a great-circle chunk with n0', 64, CHUNK, 0,
               {'vbc_n0': 3, 'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0}),
              ('a lon/lat chunk with y0 and y1', 12,
               dict(lonlat, chunk_option=0, lon_min=120, lon_max=135, lat_min=30, lat_max=42),
               0, {'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0}),
              ('a great-circle chunk with n0', 64, CHUNK, 1e-8,
               {'vbc_n0': 3, 'vbc_n2': 1, 'vbc_val_n2': 0, 'vbc_n3': 1, 'vbc_val_n3': 0})]
    for k, (what, walls, mesh, push, bc) in enumerate(chunks if exe3d else []):
        cfg = case(sim={'max_steps': 15, 'output_step_interval': 5,
                        'has_output_during_remeshing': 'yes'},
                   mesh=dict(mesh, remeshing_option=0, quality_check_step_interval=5,
                             min_quality=0.99, mmg_remesh_pin_surface='no'),
                   control={'has_moving_mesh': 'yes', 'fixed_dt': 1, 'inertial_scaling': 100},
                   bc=dict(bc, vbc_val_n0=push, vbc_z0=1, vbc_val_z0=0, vbc_z1=1, vbc_val_z1=0))
        name = 'heldrest%d' % k
        label = 'held spheres, %s holding every component %s' % (
            what, 'moving in at %g m/s' % push if push else 'at rest')
        if not ran(label, run(tmp / 'held', name, cfg, exe3d)):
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
            off = max(off, np.abs(r - np.where((f & 32) != 0, outer, inner))[keep].max())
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
    what = 'held spheres, n0 restarted 12 km down'
    if exe3d and hdf5_frame0(seed, what):
        h5py = h5py_or_skip(what)
        if h5py:
            copy_frame0(seed, tmp / 'held', 'heldlow')
            with h5py.File(tmp / 'held' / 'heldlow.save.000000.vtkhdf', 'r+') as f:
                x = f['coordinate'][:]
                b = f['bcflag'][:].reshape(-1).astype(int)
                x[((b & 32) != 0) & ((b & 64) != 0)] *= 1 - 12e3 / outer
                set_nodal(f, 'coordinate', x)
            cfg['sim'].update(max_steps='1', output_step_interval='1',
                              is_restarting='yes', restarting_from_modelname='heldlow',
                              restarting_from_frame='0')
            cfg['mesh']['quality_check_step_interval'] = '1'
            r = run(tmp / 'held', 'heldlowrun', cfg, exe3d)
            expect('held spheres, n0 restarted with its top line 12 km down: a remesh, and no '
                   'stop by the sphere check', r.returncode == 0 and 'Remeshing finished'
                   in r.stdout, 'exit %d' % r.returncode)


def corner_steps(d, label, code):
    """Where n0 meets the top or bottom, the step to frame 1 against the rest of n0's (or, with
    no other node on n0, n0's velocity times the time): along n0's normal for code 1, whole for
    code 3."""
    x0 = d.read_field(0, 'coordinate')
    f = d.read_field(0, 'bcflag').astype(int)
    n0 = plane_normal(x0[(f & 64) != 0] - x0[(f & 64) != 0].mean(axis=0))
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


def restored(log):
    """The nodes and elements that the first '[restore] ... in through n0' line of the run's log
    reports, 0 and -1 without one."""
    rep = [l for l in Path(log).read_text().splitlines()
           if '[restore]' in l and 'in through n0' in l]
    if not rep:
        return 0, -1
    return int(rep[0].split('[restore]')[1].split()[0]), int(rep[0].split('node(s),')[1].split()[0])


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
    nodes, _ = restored(tmp / 'o13t' / 'o13t.log')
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
    """bc.has_bottom_temperature on a full annulus: the inner arc stays at mantle_temperature, also
    after each remesh, and the annulus conducts to the steady log(r) profile."""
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


def explicit_heat_step(x, conn, t, dt):
    """P1 diffusion with the uniform material of the heat capacity fixtures."""
    edges = x[conn[:, 1:]] - x[conn[:, :1]]
    size = np.abs(np.linalg.det(edges)) / math.factorial(x.shape[1])
    grad = np.linalg.inv(edges).transpose(0, 2, 1)
    grad = np.concatenate((-grad.sum(axis=1, keepdims=True), grad), axis=1)
    grad_t = np.einsum('eni,en->ei', grad, t[conn])
    density = 3300 * (1 - 3e-5 * (t[conn].mean(axis=1) - 273))
    flux, capacity = np.zeros(len(x)), np.zeros(len(x))
    np.add.at(flux, conn, 3 * size[:, None] * np.einsum('eni,ei->en', grad, grad_t))
    np.add.at(capacity, conn, (1000 * density * size / conn.shape[1])[:, None])
    return t - dt * flux / capacity


def check_restarted_bottom_temperature(tmp):
    """Enabling a held bottom on restart takes effect before the first diffusion step."""
    if not h5py_or_skip('restart bottom temperature'):
        return
    dt, tb = 2e11, 1400
    chunk = dict(CHUNK, outer_radius=1e6, zlength=150e3, xlength=300e3, ylength=200e3,
                 resolution=50e3)
    for name, program, mesh in (('sector', exe, {}), ('chunk', exe3d, chunk)):
        if program is None:
            continue
        folder = tmp / name
        cfg = case(sim={'has_initial_checkpoint': 'yes', 'checkpoint_frame_interval': 1,
                        'is_outputting_averaged_fields': 'no'},
                   mesh=mesh, control={'fixed_dt': dt, 'has_thermal_diffusion': 'yes'},
                   bc={'mantle_temperature': tb, 'has_bottom_temperature': 'no'},
                   ic={'oceanic_plate_age_in_yr': 3e8}, mat={'alpha': '[3e-5]'})
        if not ran('%s bottom temperature seed' % name, run(folder, 'seed', cfg, program)):
            continue
        if hdf5_frame0(folder / 'seed', '%s bottom temperature restart' % name) is None:
            continue
        seed = Dynearthsol(str(folder / 'seed'))
        x, conn, t, bc = (seed.read_field(0, key) for key in
                          ('coordinate', 'connectivity', 'temperature', 'bcflag'))
        flags = bc.astype(int)
        bottom, free = (flags & 16) != 0, (flags & (16 | 32)) == 0
        changes = bottom.any() and free.any() and np.abs(t[bottom] - tb).max() > 100
        t[bottom] = tb
        cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed',
                          restarting_from_frame='0', has_initial_checkpoint='no')
        cfg['bc']['has_bottom_temperature'] = 'yes'
        for mode in ('yes', 'no'):
            cfg['control']['has_thermal_diffusion'] = mode
            model = 'restart-' + mode
            what = '%s bottom temperature restart (diffusion %s)' % (name, mode)
            if not ran(what, run(folder, model, cfg, program)):
                continue
            result = Dynearthsol(str(folder / model))
            expected = explicit_heat_step(x, conn, t, dt) if mode == 'yes' else t
            expected[bottom] = tb
            compare = bottom | free
            difference = np.abs(result.read_field(1, 'temperature')[compare] - expected[compare])
            err = difference.max() if changes else np.inf
            expect(what + ' starts with the prescribed bottom', err < 5e-12,
                   'maximum difference %.6g K' % err)


def check_remesh_heat_capacity(tmp):
    """After restoring the bottom arc, the first diffusion step uses the prescribed temperature."""
    tmp.mkdir(parents=True, exist_ok=True)
    ro, h, ts, tb = 1e6, 150e3, 400, 1400
    angles = np.radians(np.linspace(35, 70, 26))
    # The lower arc starts 20 km below the radius that remeshing option 1 restores.
    pts = [(r * math.sin(a), r * math.cos(a))
           for r, arc in ((ro, angles), (ro-h-20e3, angles[::-1])) for a in arc]
    seed = 925e3 * np.array([math.sin(angles.mean()), math.cos(angles.mean())])
    flags = [32] * 25 + [128] + [16] * 25 + [64]
    write_poly(tmp / 'deep-bottom.poly', pts,
               [((i, (i+1) % len(pts)), flag) for i, flag in enumerate(flags)], seed)
    dt = 1e7
    cfg = case(sim={'max_steps': 2, 'has_output_during_remeshing': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               mesh={'meshing_option': 90, 'poly_filename': 'deep-bottom.poly', 'zlength': h,
                     'remeshing_option': 1, 'min_quality': 0.99, 'mmg_remesh_pin_surface': 'no'},
               control={'fixed_dt': dt, 'has_moving_mesh': 'yes', 'is_quasi_static': 'no',
                        'has_thermal_diffusion': 'yes'},
               bc={'vbc_z0': 0, 'surface_temperature': ts, 'mantle_temperature': tb,
                   'has_bottom_temperature': 'yes'},
               ic={'oceanic_plate_age_in_yr': 3e8},
               mat={'alpha': '[3e-5]', 'rheology_type': 'elastic'})
    if not ran('remesh heat capacity', run(tmp, 'heat', cfg)):
        return
    d = Dynearthsol(str(tmp / 'heat'))
    frames = after_remesh(d)
    if not frames or frames[0]+1 not in d.frames:
        expect('remesh heat capacity: a step follows the remesh', False)
        return
    fr = frames[0]
    x, conn, t, bc = (d.read_field(fr, name) for name in
                      ('coordinate', 'connectivity', 'temperature', 'bcflag'))
    u = d.read_field(fr+1, 'temperature')
    same_mesh = (np.array_equal(conn, d.read_field(fr+1, 'connectivity')) and
                 np.abs(x - d.read_field(fr+1, 'coordinate')).max() < 1e-8)
    free = (bc.astype(int) & (16 | 32)) == 0
    expected = explicit_heat_step(x, conn, t, dt)
    error = np.abs(u[free] - expected[free]).max() if same_mesh and free.any() else np.inf
    expect('remesh heat capacity: the first diffusion step uses the prescribed bottom temperature',
           error < 5e-12, 'maximum difference %.3g K' % error)


def check_external_temperature(tmp):
    """ic.temperature_option 90 gives back a field linear in the coordinates on a full annulus (and
    a full shell), and stops on a missing or malformed input."""
    ro, h = 1e6, 300e3
    field = lambda x, z: 1000 + 1e-4 * x + 2e-4 * z
    # a ring triangulation 1 km past both arcs (its chords sag 0.3 km)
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

    # A rounded row still gives the original field when it is the only match.
    rows = (folder / 'ext.T').read_text().splitlines(True)
    u, v, temp = (float(s) for s in rows[0].split())
    near = ['%.17g %.17g %.17g\n' % (u + shift, v, temp) for shift in (-0.0004, 0.0004)]
    (folder / 'rounded.T').write_text(' \t% COMSOL export\n\n' + near[0] + ''.join(rows[1:]))
    cfg['ic']['Temp_filename'] = 'rounded.T'
    if ran('external temperature with one match within 1 mm', run(folder, 'rounded', cfg)):
        rounded = Dynearthsol(str(folder / 'rounded')).read_field(0, 'temperature')
        expect('external temperature: one rounded row gives the same field',
               np.array_equal(rounded, d.read_field(0, 'temperature')))
    (folder / 'short.T').write_text(''.join(rows[:-1]))
    (folder / 'col.T').write_text(rows[0].rsplit(' ', 1)[0] + '\n' + ''.join(rows[1:]))
    (folder / 'same.T').write_text(rows[0] + ''.join(rows))
    (folder / 'ambiguous.T').write_text(''.join(near + rows[1:]))
    lone = xz[np.argmin(np.abs(np.linalg.norm(xz, axis=1) - (ro - h / 2)))] + 1
    (folder / 'lone.T').write_text(''.join(rows) + '%.6f %.6f 1000\n' % tuple(lone))
    (folder / 'lone.nodes').write_text((folder / 'ext.nodes').read_text() + '%.6f %.6f\n' % tuple(lone))
    for what, tfile, nfile, code in (('a missing temperature file', 'none.T', 'ext.nodes', 20),
                                     ('a node without a temperature', 'short.T', 'ext.nodes', 12),
                                     ('a row without its temperature', 'col.T', 'ext.nodes', 12),
                                     ('two rows at the same coordinates', 'same.T', 'ext.nodes', 12),
                                     ('two rounded rows without an exact match', 'ambiguous.T', 'ext.nodes', 12),
                                     ('a node in no triangle', 'lone.T', 'lone.nodes', 12)):
        cfg['ic']['Temp_filename'] = tfile
        cfg['ic']['Nodes_filename'] = nfile
        r = run(folder, 'bad', cfg)
        expect('external temperature: %s exits %d' % (what, code), r.returncode == code,
               'exit %d' % r.returncode)

    (folder / 'near.nodes').write_text('0 699000\n0.0004 699000\n0 710000\n')
    (folder / 'near.T').write_text('0 699000 1000\n0 710000 1200\n')
    (folder / 'near.conn').write_text('0 1 2\n')
    cfg['ic'].update(Temp_filename='near.T', Nodes_filename='near.nodes',
                     Connectivity_filename='near.conn')
    r = run(folder, 'near', cfg)
    expect('external temperature: nearby nodes cannot reuse one temperature row',
           r.returncode == 12 and 'already assigned to another node' in r.stdout,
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

    def own_temperature(program, name, pts, mesh, node):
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
            r = run(folder, name, cfg, program)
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

    if not exe3d:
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
        cfg = case(mesh=CHUNK,
                   ic={'temperature_option': 90, 'Temp_filename': name + '.T',
                       'Nodes_filename': name + '.nodes', 'Connectivity_filename': name + '.conn'})
        r = run(folder, name, cfg, exe3d)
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
        wrong = own_temperature(exe3d, 'thin3', seed[i] + np.array(
            [[0, 0, 0], [2**30, 2**30, 0], [2**30, 0, 2**30], [0, 2**-24, 0]]), CHUNK, i)
        expect('external temperature: a thin tetrahedron on a node of the run gives it its own '
               '1000 K in all 24 orders of its nodes', not wrong, '; '.join(wrong) or 'all 1000 K')
    # a full shell's own tetrahedra, from a run without option 90, carry the input field
    field3 = lambda x: 1000 + 1e-4 * x[:, 0] - 2e-4 * x[:, 1] + 3e-4 * x[:, 2]
    cfg = case(mesh={'chunk_option': 2, 'zlength': h, 'resolution': 100e3})
    if not ran('external temperature, shell seed',
               run(folder, 'ext3seed', cfg, exe3d)):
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
    if not ran('external temperature, shell',
               run(folder, 'ext3', cfg, exe3d)):
        return
    d = Dynearthsol(str(folder / 'ext3'))
    err = np.abs(d.read_field(0, 'temperature') - field3(d.read_field(0, 'coordinate'))).max()
    expect('external temperature: option 90 gives back a field linear in x, y and z on a full '
           'shell', err < 1e-6, 'largest difference %.3g K' % err)


def check_chunk13(tmp):
    """remeshing_option 13 on a great-circle chunk: its walls, edges and bottom edges restored after
    each remesh, material entering along pushed walls' normals, and a restart."""
    radius, thickness = CHUNK['outer_radius'], CHUNK['zlength']
    # n0 and n2 pushed out 0.3 m a step; every step remeshes
    cfg = case(sim={'max_steps': 4, 'has_output_during_remeshing': 'yes'},
               mesh=dict(CHUNK, remeshing_option=13, min_quality=0.99),
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_val_n0': 3e-4, 'vbc_n2': 1, 'vbc_val_n2': 3e-4, 'vbc_n3': 1,
                   'vbc_val_n3': 0, 'vbc_z0': 0, 'has_winkler_foundation': 'yes'})
    r = run(tmp / 'gc13', 'gc13', cfg, exe3d)
    if not ran('chunk, option 13 with n0 and n2 pushed out', r):
        return
    d = Dynearthsol(str(tmp / 'gc13' / 'gc13'))
    x = d.read_field(0, 'coordinate')
    f = d.read_field(0, 'bcflag').astype(int)
    normal = {bit: plane_normal(x[(f & bit) != 0]) for bit in (64, 128, 256, 512)}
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

    # Push in 0.3 m a step. The normal displacement is prescribed on both walls; the
    # tangential displacement of a free-slip wall responds to the mechanics.
    push = 4 * 0.3
    m0, m2 = (n if n @ x.mean(axis=0) < 0 else -n for n in (normal[64], normal[256]))
    for walls in ((64,), (64, 256)):
        names = '+'.join('n%d' % {64: 0, 256: 2}[w] for w in walls)
        cfg['bc']['vbc_val_n0'] = '-3e-4'
        cfg['bc']['vbc_val_n2'] = '-3e-4' if 256 in walls else '0'
        name = 'gc13in%d' % len(walls)
        r = run(tmp / 'gc13', name, cfg, exe3d)
        if not ran('chunk, option 13 with %s pushed in' % names, r):
            continue
        d = Dynearthsol(str(tmp / 'gc13' / name))
        fr = d.frames[-1]
        f = d.read_field(fr, 'bcflag').astype(int)
        u = d.read_field(fr, 'displacement')
        if len(walls) == 1:
            on = (f & 64) != 0
            a0 = u[on] @ m0
            expect('chunk, option 13: material entering through n0 came in %.1f m along its normal'
                   % push, on.any() and np.abs(a0 + push).max() < 0.05 * push,
                   '%d n0 nodes %.4g..%.4g m in' % (on.sum(), -a0.max(), -a0.min()))

            def rim_radii(frame):
                flags = d.read_field(frame, 'bcflag').astype(int)
                rim = (flags & (32 | 64)) == (32 | 64)
                x = d.read_field(frame, 'coordinate')[rim]
                strike = m2 - (m2 @ m0) * m0
                return np.linalg.norm(x, axis=1)[np.argsort(x @ strike)]

            error = []
            for after in after_remesh(d):
                before, after_radii = rim_radii(after - 1), rim_radii(after)
                error.append(np.abs(before - after_radii).max()
                             if len(before) and len(before) == len(after_radii) else np.inf)
            expect('chunk, option 13: a remesh keeps the radial positions of the pinned top-n0 edge',
                   bool(error) and max(error) < 1e-6,
                   '%d remeshes, maximum radial change %.3g m'
                   % (len(error), max(error, default=np.inf)))
        else:
            both = ((f & 64) != 0) & ((f & 256) != 0)
            e0, e2 = u[both] @ m0, u[both] @ m2
            worst = max(np.abs(e0 + push).max(), np.abs(e2 + push).max())
            expect('chunk, option 13: the n0-n2 edge, both pushed in, came in %.1f m along each '
                   'normal' % push, both.any() and worst < 0.05 * push,
                   '%d edge nodes, %.4g..%.4g m along n0, %.4g..%.4g m along n2'
                   % (both.sum(), -e0.max(), -e0.min(), -e2.max(), -e2.min()))

    # Slow the pseudo wave speed so the prescribed normal motion dominates this
    # test of restoring the reference position, including at the ends of n0.
    kinematic = deepcopy(cfg)
    kinematic['control']['inertial_scaling'] = '1e3'
    kinematic['bc']['vbc_val_n2'] = '0'
    r = run(tmp / 'gc13', 'gc13kinematic', kinematic, exe3d)
    if ran('chunk, option 13 with kinematic n0 inflow', r):
        d = Dynearthsol(str(tmp / 'gc13' / 'gc13kinematic'))
        f = d.read_field(d.frames[-1], 'bcflag').astype(int)
        u = d.read_field(d.frames[-1], 'displacement')[(f & 64) != 0]
        a0 = u @ m0
        along = np.linalg.norm(u - np.outer(a0, m0), axis=1)
        expect('chunk, option 13: kinematic n0 inflow restores the wall and edge displacements',
               len(u) > 0 and np.abs(a0 + push).max() < 0.05 * push
               and along.max() < 0.05 * push, 'up to %.3g m along the wall' % along.max())

    # n0 pushed in beside a free n2: before the first remesh every n0 node, its edges with n2 and
    # n3 too, moves in at the held speed (a remesh would hide it: it rebuilds the edge's coord0)
    cfg['bc'].update({'vbc_val_n0': '-3e-4', 'vbc_n2': 'fff', 'vbc_val_n2': '[0,0,0]'})
    cfg['sim']['max_steps'] = '1'
    r = run(tmp / 'gc13', 'gc13free', cfg, exe3d)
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
    r = run(tmp / 'gc13', 'gc13code11', cfg, exe3d)
    expect('chunk: a wall\'s horizontal-normal code (11) is refused', r.returncode == 11,
           'exit %d' % r.returncode)
    cfg['bc'].update({'vbc_n2': '1', 'vbc_val_n2': '0'})
    cfg['sim']['max_steps'] = '4'

    # n0 pushed in 0.3 mm, or 1 um, in one step: its new nodes are outside the old mesh by about
    # round-off, and must still be restored as inflow, each coming in by the push (the restore
    # reports them; the displacement alone would not tell at 0.3 mm, the old coord0 extrapolating
    # to it under a uniform push)
    for speed, name in ((3e-7, 'gc13slow'), (1e-9, 'gc13slow9')):
        push = speed * 1000
        cfg['bc'].update({'vbc_val_n0': '%g' % -speed, 'vbc_n2': '1', 'vbc_val_n2': '0'})
        cfg['sim']['max_steps'] = '1'
        cfg['mesh']['meshing_verbosity'] = '0'
        r = run(tmp / 'gc13', name, cfg, exe3d)
        del cfg['mesh']['meshing_verbosity']
        if not ran('chunk, option 13 with n0 pushed in %g m' % push, r):
            continue
        d = Dynearthsol(str(tmp / 'gc13' / name))
        f = d.read_field(d.frames[-1], 'bcflag').astype(int)
        on = (f & 64) != 0   # its bottom corners too: the bottom is free
        a0 = d.read_field(d.frames[-1], 'displacement')[on] @ m0
        nodes, elems = restored(tmp / 'gc13' / (name + '.log'))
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
    expect_restart_at_2('chunk, option 13', tmp / 'gc13', 'gc13s', cfg, exe3d, ' with n0 pushed in',
                        ('coordinate', 'displacement', 'temperature'), lambda f, top: 1e-6)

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
    write_poly(path, pts, facets, turn(925e3, 0, 50e3), 1e14)


def check_chunk_walls(tmp):
    """Two n walls in one plane, nearly coplanar walls holding both normal velocities on their edge,
    and code 11 on a lon/lat chunk's meridian wall but not on an imported mesh's."""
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
        r = run(folder, name, cfg, exe3d)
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
        r = run(folder, name, cfg, exe3d)
        if not ran('chunk: two n walls %g rad apart' % tilt, r):
            continue
        d = Dynearthsol(str(folder / name))
        x0 = d.read_field(0, 'coordinate')
        f = d.read_field(0, 'bcflag').astype(int)
        out = outward_normals(x0, f, (256, 512))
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
        r = run(folder, name, cfg, exe3d)
        tilt_name = '%g rad apart under a free-slip top, %s' % (tilt, method)
        if not ran('chunk: two n walls ' + tilt_name, r):
            continue
        d = Dynearthsol(str(folder / name))
        x0 = d.read_field(0, 'coordinate')
        f = d.read_field(0, 'bcflag').astype(int)
        out = outward_normals(x0, f, (256, 512))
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
    r = run(folder, 'split11', cfg, exe3d)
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
        r = run(tmp / 'll', name, cfg, exe3d)
        if not ran('lon/lat chunk, n0 code %d' % code, r):
            return
        vel[code] = Dynearthsol(str(tmp / 'll' / name)).read_field(1, 'velocity')
    diff = np.abs(vel[11] - vel[1]).max()
    expect('lon/lat chunk: code 11 on n0 holds what code 1 holds', diff < 1e-12 * 3e-4,
           'velocities differ by up to %.3g m/s' % diff)


def check_meridian_damping(tmp):
    """A pure meridian-wall reaction leaves tangential motion free with code 1 or 11."""
    what = 'meridian damping'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    longitude = 35
    angle = math.radians(longitude)
    a, b = math.cos(angle), math.sin(angle)
    tangent = np.array([a, b, 0.0])
    cfg = case(mesh={'chunk_option': 0, 'lon_min': longitude, 'lon_max': 60,
                     'lat_min': -8, 'lat_max': 12, 'resolution': 55e3, 'min_quality': 0},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 1e-3, 'inertial_scaling': 1, 'is_quasi_static': 'no',
                        'damping_factor': 0.5, 'has_thermal_diffusion': 'no'},
               bc={'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0, 'vbc_z0': 0},
               mat={'rheology_type': 'elastic'})
    if not ran(what + ' seed', run(tmp, 'seed', cfg, exe3d)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    with h5py.File(save, 'r+') as f:
        set_nodal(f, 'velocity', np.tile(1e-6 * tangent, (len(f['velocity']), 1)))
        # Stress sigma = 1 MPa * n n^T, with the outward normal n = (b, -a, 0).
        stress = 1e6 * np.array([b*b, a*a, 0, -a*b, 0, 0])
        f['stress'][:] = np.tile(stress, (len(f['stress']), 1))

    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')
    for code, damping in ((1, 0), (1, 1), (11, 1)):
        name = f'wall{code}damp{damping}'
        cfg['bc']['vbc_n0'] = str(code)
        cfg['control']['damping_option'] = str(damping)
        if not ran(what + ' ' + name, run(tmp, name, cfg, exe3d)):
            return
        d = Dynearthsol(str(tmp / name))
        wall = d.read_field(1, 'bcflag').ravel() == 64
        u = d.read_field(1, 'velocity')[wall] @ tangent
        if damping == 0:
            reference = u
            continue
        error = np.abs(u - reference).max() if u.size else np.inf
        expect(f'meridian code {code}: damping a wall reaction leaves tangential velocity unchanged',
               error < 1e-12, 'maximum difference %.3g m/s' % error)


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
    inside = (radius - depth / 2, 0, 0) if chunk else (0, 0, -depth / 2)
    write_poly(path, pts, facets, inside, 4e12)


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
        vol.append(mesh_volume(x, c))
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


def diffusion_case(mesh, bc, kappa, steps, dt=1e6):
    cfg = case(sim={'max_steps': steps, 'output_step_interval': steps}, mesh=mesh, bc=bc,
               control={'surface_process_option': 1, 'surface_diffusivity': kappa,
                        'fixed_dt': dt, 'has_moving_mesh': 'yes'})
    cfg['markers'] = {'markers_per_element': '60'}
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
        r = run(folder, name, diffusion_case(mesh, bc, 40, 50), exe3d)
        if not ran('%s, surface_process_option 1' % ('chunk' if chunk else '3D box'), r):
            return
        res[name] = bump_run(Dynearthsol(str(folder / name)), chunk, radius)
        if chunk:
            r = run(folder, 'dchunkadapt', diffusion_case(mesh, bc, 40, 20, dt=0), exe3d)
            if ran('chunk, surface_process_option 1, adaptive dt', r):
                expect_stable('chunk', Dynearthsol(str(folder / 'dchunkadapt')), True, radius)
    expect_bump('chunk', res['dchunk'], res['dbox'], 2 * math.pi * 40e3**2 * 2e3, 'm^3')


def check_coarse_arcs(tmp):
    """A coarse resolution still cuts a wide arc into pieces of at most 120 degrees: one piece
    of 180 degrees or more closes the mesh the other way round, or through the centre."""
    runs = [('sector, %d degrees' % span, exe, {'angle_min': 0, 'angle_max': span}, {})
            for span in (240, 180)]
    if exe3d:
        runs.append(('lon/lat chunk, 240 degrees of longitude', exe3d,
                     {'chunk_option': 0, 'lon_min': 0, 'lon_max': 240, 'lat_min': -10,
                      'lat_max': 10},
                     {'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0}))
    for k, (what, program, mesh, bc) in enumerate(runs):
        cfg = case(mesh=dict(mesh, resolution=5e6), bc=bc)
        name = 'coarse%d' % k
        try:
            r = run(tmp / 'coarse', name, cfg, program, timeout=150)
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
        r = run(tmp / 'coarse', name, cfg, timeout=150)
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
        r = run(tmp / 'coarse', name, cfg, timeout=150)
        stopped = 'The model domain has necked through' in r.stdout
        expect('coarse arcs, %s: %s, %s' % (what, 'warned' if warned else 'no warning',
                                            'stops at its remesh' if code else 'runs'),
               r.returncode == code and ('Warning: the shell' in r.stdout) == warned and
               stopped == bool(code), 'exit %d' % r.returncode)
    if not exe3d:
        return
    # A narrow parallel: 70 degrees of longitude between 78 and 80 N on a 1000 km sphere, nodes
    # 300 km apart. The latitude walls bow toward the pole between longitude nodes, each by at
    # most a tenth of a latitude spacing: every element stays between them and the volume
    # within 10% of the chunk's.
    lat0, lat1, ro, ri = 78, 80, 1e6, 600e3
    mesh = {'chunk_option': 0, 'outer_radius': ro, 'zlength': ro - ri, 'lon_min': 0, 'lon_max': 70,
            'lat_min': lat0, 'lat_max': lat1, 'resolution': 300e3}
    cfg = case(mesh=mesh, bc={'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0})
    r = run(tmp / 'coarse', 'coarsenorth', cfg, exe3d, timeout=150)
    if ran('coarse arcs, lon/lat chunk at 78-80 N, 300 km', r):
        d = Dynearthsol(str(tmp / 'coarse' / 'coarsenorth'))
        x, conn = d.read_field(0, 'coordinate'), d.read_field(0, 'connectivity')
        c = x[conn].mean(axis=1)
        lat = np.degrees(np.arcsin(c[:, 2] / np.linalg.norm(c, axis=1)))
        out = np.count_nonzero((lat < lat0) | (lat > lat1))
        volume = mesh_volume(x, conn)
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
    r = run(tmp / 'coarse', 'coarsethin', cfg, exe3d)
    if ran('coarse arcs, lon/lat chunk 5 km thick, 300 km', r):
        d = Dynearthsol(str(tmp / 'coarse' / 'coarsethin'))
        x, conn = d.read_field(0, 'coordinate'), d.read_field(0, 'connectivity')
        c = x[conn].mean(axis=1)
        r = np.linalg.norm(c, axis=1)
        lat = np.degrees(np.arcsin(c[:, 2] / r))
        out = np.count_nonzero((lat < lat0) | (lat > lat1) | (r < ri) | (r > ro))
        volume = mesh_volume(x, conn)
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
        r = run(tmp / 'coarse', 'coarserefused', cfg, exe3d)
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
            cr, n, s = shell_misfit(d.read_field(fr, 'coordinate'), d.read_field(fr, 'connectivity'),
                                    d.read_field(fr, 'bcflag').astype(int), ro, inner)
            out, below, sag = out + n, max(below, (inner - cr).max()), max(sag, s)
        expect('coarse arcs, %s: after each remesh every element centre inside the shell, no edge '
               'on a sphere sagging past %g m' % (what, limit), len(frames) > 0 and out == 0 and
               sag <= limit, '%d remeshes, %d element centres outside, the lowest %.1f m from the '
               'inner sphere, largest sag %.1f m' % (len(frames), out, below, sag))

    for moved, bc, dt in (('', sphere_bc, 0),
                          (', n0 and n1 moving', dict(sphere_bc, vbc_n0=3, vbc_val_n0=1e-8,
                                                      vbc_n1=3, vbc_val_n1=1e-8), 1)):
        cfg = case(mesh=thin, control=dict(moving, gravity=0, fixed_dt=dt),
                   sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'}, bc=bc)
        r = run(tmp / 'coarse', 'coarseremesh', cfg, exe3d)
        held_to_spheres('great-circle chunk 35 km wide, 1.6 km thick, 30 km%s, remeshed' % moved,
                        'coarseremesh', r)
    seed = tmp / 'coarse' / 'coarseremesh'
    what = 'coarse arcs, walls\' lines off the spheres'
    h5py = hdf5_frame0(seed, what) and h5py_or_skip(what)
    if h5py:
        copy_frame0(seed, tmp / 'coarse', 'coarseoff')
        with h5py.File(tmp / 'coarse' / 'coarseoff.save.000000.vtkhdf', 'r+') as f:
            x = f['coordinate'][:]
            b = f['bcflag'][:].reshape(-1).astype(int)
            for side, dr in ((32, 1.0), (16, 2.0)):
                m = ((b & side) != 0) & ((b & (64 | 128)) != 0)
                x[m] *= (1 + dr / np.linalg.norm(x[m], axis=1))[:, None]
            set_nodal(f, 'coordinate', x)
        cfg['sim'].update(is_restarting='yes', restarting_from_modelname='coarseoff',
                          restarting_from_frame='0')
        r = run(tmp / 'coarse', 'coarseoffrun', cfg, exe3d)
        held_to_spheres('the same with the walls\' lines 1 and 2 m off the spheres, restarted',
                        'coarseoffrun', r)
    # MMG raises every target to its smallest size and draws edges up to about sqrt(2) times it:
    # with smallest_size 0.45 (26.3 km) the 35 km chunk's inner sphere would sag 173 m, and the
    # run is refused before it starts; a chunk 5 km wide has no room for such an edge, and runs.
    walls_in = dict(sphere_bc, vbc_n0=3, vbc_val_n0=1e-8, vbc_n1=3, vbc_val_n1=1e-8)
    cfg = case(mesh=dict(thin, smallest_size=0.45), control=dict(moving, gravity=0, fixed_dt=1),
               sim={'max_steps': 2}, bc=walls_in)
    r = run(tmp / 'coarse', 'coarsefloor', cfg, exe3d)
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
        name = 'coarsefloortop%d' % wide
        r = run(tmp / 'coarse', name, cfg, exe3d)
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
    r = run(tmp / 'coarse', 'coarsethick', cfg, exe3d)
    held_to_spheres('a chunk 900 km thick, 850 km wide, 150 km, remeshed', 'coarsethick', r,
                    thickness=900e3, limit=15e3)
    # Reaching to 15 km from the centre, a 350 km wide chunk at 150 km has a bottom about 5 km
    # across, two flat facets up to 450 m below its sphere: an element standing low on one has
    # its centre below the sphere (112 m) but above the facets, and the chunk remeshes.
    cfg = case(mesh=dict(thin, xlength=350e3, ylength=350e3, zlength=985e3, resolution=150e3,
                         smallest_size=0.01), control=dict(moving, gravity=0, fixed_dt=1),
               sim={'max_steps': 2, 'has_output_during_remeshing': 'yes'}, bc=walls_in)
    r = run(tmp / 'coarse', 'coarsedeep', cfg, exe3d)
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
        name = 'coarsering%d_%dkm' % (lon, thick / 1e3)
        r = run(tmp / 'coarse', name, cfg, exe3d)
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
    r = run(tmp / 'coarse', 'coarsefloor5', cfg, exe3d)
    held_to_spheres('a chunk 5 km wide with smallest_size 0.45, remeshed', 'coarsefloor5', r)
    # Without a moving mesh the restart runs, with mesh.use_mmg_init too: that builds a first mesh
    # only, and the restart reads its mesh.
    cfg = case(mesh=dict(mesh, **mmg), bc=walls, sim=restart)
    r = run(tmp / 'coarse', 'coarserestart', cfg, exe3d)
    expect('coarse arcs, the 5 km chunk restarted with mesh.use_mmg_init and no moving mesh runs',
           r.returncode == 0, 'exit %d' % r.returncode)
    # MMG adapts the seed under the shell's geometric size and boundary limits. The centres may
    # lie below the inner sphere where they still lie above its flat boundary facets.
    for what, more in (
            ('great-circle chunk 15 km thick, 300 km', thin15),
            ('great-circle chunk 300 km wide, 15 km thick, 200 km',
             dict(thin15, xlength=300e3, ylength=300e3, resolution=200e3)),
            ('great-circle chunk 25 km thick, 300 km', dict(thin15, zlength=25e3)),
            ('great-circle chunk 30 km thick, 100 km', dict(thin15, zlength=30e3, resolution=100e3)),
            ('great-circle chunk 300 km wide, 24 km thick, 100 km',
             dict(thin15, xlength=300e3, ylength=300e3, zlength=24e3, resolution=100e3)),
            ('great-circle chunk 35 km wide, 15 km thick, 200 km',
             dict(thin15, xlength=35e3, ylength=35e3, resolution=200e3))):
        cfg = case(mesh=dict(more, **mmg))
        r = run(tmp / 'coarse', 'coarsemmg', cfg, exe3d)
        what += ', mesh.use_mmg_init'
        if not ran('coarse arcs, %s' % what, r):
            continue
        ri, height = ro - more['zlength'], more['zlength'] / math.ceil(more['zlength'] /
                                                                         more['resolution'])
        d = Dynearthsol(str(tmp / 'coarse' / 'coarsemmg'))
        cr, out, sag = shell_misfit(d.read_field(0, 'coordinate'), d.read_field(0, 'connectivity'),
                                    d.read_field(0, 'bcflag').astype(int), ro, ri)
        top, bottom = off_spheres(d, 0, ro, more['zlength'])
        expect('coarse arcs, %s: its top and bottom nodes on their spheres, every element centre '
               'inside the shell, no edge on a sphere sagging past %g km'
               % (what, 0.1 * height / 1e3),
               max(top, bottom) < 1e-6 and out == 0 and sag <= 0.1 * height,
               'top %.3g m, bottom %.3g m off; %d of %d element centres outside (%d below the '
               'inner sphere); largest sag %.3g km'
               % (top, bottom, out, len(cr), np.count_nonzero(cr < ri), sag / 1e3))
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
        r = run(tmp / 'coarse', 'coarseshell', cfg, exe3d)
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


def check_wide_chunk(tmp):
    ro, thickness = 1e6, 150e3
    half = math.radians(89.5)
    c, s = math.cos(half), math.sin(half)
    # Centre (1, 0, 0), local east (0, 1, 0), and north (0, 0, 1).
    planes = np.array([[-s, -c, 0], [-s, c, 0], [-s, 0, -c], [-s, 0, c]])
    mesh = dict(CHUNK, outer_radius=ro, zlength=thickness, xlength=2*ro*half,
                ylength=2*ro*half, chunk_center_lat=0, chunk_center_lon=0, chunk_azimuth=0,
                resolution=125e3, min_quality=0.99, remeshing_option=13)
    bc = {'vbc_z1': 1, 'vbc_val_z1': 0, 'vbc_z0': 1, 'vbc_val_z0': 0}
    for init in ('no', 'yes'):
        name = 'wide-' + init
        what = '179 by 179 degree chunk, use_mmg_init = ' + init
        cfg = case(mesh=dict(mesh, use_mmg_init=init), bc=bc,
                   control={'has_moving_mesh': 'yes', 'fixed_dt': 1},
                   sim={'has_output_during_remeshing': 'yes'})
        r = run(tmp / name, name, cfg, exe3d)
        if not ran(what, r):
            continue
        d = Dynearthsol(str(tmp / name / name))
        frames = after_remesh(d)
        folded, outside, wall, sphere = 0, 0, 0.0, 0.0
        for fr in (0, *frames):
            x = d.read_field(fr, 'coordinate')
            conn = d.read_field(fr, 'connectivity')
            p = x[conn]
            folded += np.count_nonzero(np.linalg.det(p[:, 1:] - p[:, :1]) <= 0)
            flags = d.read_field(fr, 'bcflag').astype(int)
            _, out, _ = shell_misfit(x, conn, flags, ro, ro - thickness)
            outside += out
            wall = max(wall, (x @ planes.T).max())
            sphere = max(sphere, *off_spheres(d, fr, ro, thickness))
        expect(what + ': the mesh stays inside its walls and spheres through remeshing',
               bool(frames) and folded == outside == 0 and wall < 1e-6 and sphere < 1e-6,
               '%d remeshes, %d folded, %d centres outside the shell, excess wall %.3g m, '
               'sphere error %.3g m' % (len(frames), folded, outside, wall, sphere))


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
    write_poly(folder / 'sbox.poly', pts, [((i, (i + 1) % n), flags[i]) for i in range(n)],
               (width / 2, -depth / 2))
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
        r = run(folder, name, diffusion_case(mesh, bc, 5, 200))
        if not ran('%s, surface_process_option 1' % ('sector' if bc == {} else '2D box'), r):
            return
        res[name] = bump_run(Dynearthsol(str(folder / name)), name == 'ssector', radius)
        if name == 'ssector':
            sector_mesh, sector_bc = mesh, bc
    expect_bump('sector', res['ssector'], res['sbox'], math.sqrt(2 * math.pi) * 40e3 * 2e3, 'm^2')
    # adaptive dt: at 5 m^2/s; with the terrigenous and marine ratios at 1000, which scale the 2D
    # update; and restarted at 500 m^2/s from a checkpoint written at 0.005 m^2/s
    cfg = diffusion_case(sector_mesh, sector_bc, 5, 20, dt=0)
    if ran('sector, surface_process_option 1, adaptive dt', run(folder, 'ssectoradapt', cfg)):
        expect_stable('sector', Dynearthsol(str(folder / 'ssectoradapt')), True, radius)
    cfg['control'].update(surf_diff_ratio_terrig='1000', surf_diff_ratio_marine='1000')
    if ran('sector, ratios 1000, adaptive dt', run(folder, 'ssectorratio', cfg)):
        expect_stable('sector, ratios 1000', Dynearthsol(str(folder / 'ssectorratio')), True, radius)
    cfg = diffusion_case(sector_mesh, sector_bc, 0.005, 1, dt=0)
    cfg['sim']['checkpoint_frame_interval'] = '1'
    if ran('sector, checkpoint at 0.005 m^2/s', run(folder, 'ssectorseed', cfg)):
        cfg = diffusion_case(sector_mesh, sector_bc, 500, 2, dt=0)
        cfg['sim'].update(is_restarting='yes', restarting_from_modelname='ssectorseed',
                          restarting_from_frame='0')
        if ran('sector, restarted at 500 m^2/s', run(folder, 'ssectorhot', cfg)):
            expect_stable('sector, restarted at 500 m^2/s', Dynearthsol(str(folder / 'ssectorhot')),
                          True, radius)

def check_remesh_pressure(tmp):
    """Remesh relief with an attenuated pressure mode and a prescribed surface temperature."""
    h5py = h5py_or_skip('remesh reference pressure')
    if h5py is None:
        return
    radius, thickness, amplitude, rho_g = 1e6, 150e3, 2e3, 33000
    ts, tb = 400, 1400
    for start, span, turn in ((-20, 40, 0), (55, 40, 0), (0, 360, 0), (47, 360, 0),
                              (-175, 350, 8)):
        what = 'remesh pressure, %d-degree span from %d' % (span, start)
        folder = tmp / ('pressure-%d-%d' % (span, start))
        full = span == 360
        angle_min, width = np.deg2rad([start + turn, span])
        k = (2 if full else 1) * np.pi / (radius * width)

        def relief(x):
            angle = angle_of(x)
            mid = angle_min + 0.5 * width
            offset = np.remainder(angle - mid + np.pi, 2*np.pi) - np.pi
            phase = angle if full else np.pi * (offset + 0.5 * width) / width
            return amplitude * np.cos(phase)

        def pressure(centres):
            z = np.linalg.norm(centres, axis=1) - radius
            h = relief(centres)
            return rho_g * (h * np.exp(-k * np.maximum(h - z, 0)) - z)

        cfg = case(mesh={'angle_min': start, 'angle_max': start + span,
                         'resolution': 30e3 if full else 25e3, 'min_quality': 0.99,
                         'mmg_remesh_pin_surface': 'no'},
                   sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                        'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
                   control={'gravity': 10, 'fixed_dt': 1e-3, 'has_thermal_diffusion': 'yes'},
                   bc={'surface_temperature': ts, 'mantle_temperature': tb},
                   mat={'rheology_type': 'elastic'})
        if turn:
            # Free side walls let the mesh turn through the original chart's cut.
            cfg['bc'].update(vbc_n0='ff', vbc_val_n0='[0, 0]', vbc_n1='ff', vbc_val_n1='[0, 0]')
        if not ran(what + ' seed', run(folder, 'seed', cfg)):
            continue
        save = hdf5_frame0(folder / 'seed', what)
        if save is None:
            return
        with h5py.File(save, 'r+') as f:
            x = f['coordinate'][:]
            if turn:
                c, s = np.cos(np.deg2rad(turn)), np.sin(np.deg2rad(turn))
                x = x @ [[c, -s], [s, c]]
            r = np.linalg.norm(x, axis=1)
            x *= (1 + (r - (radius - thickness)) / thickness * relief(x) / r)[:, None]
            for name in ('coordinate', 'coord0'):
                set_nodal(f, name, x)
            t = ts + (tb - ts) * (radius - r) / thickness
            f['temperature'][:] = t.reshape(f['temperature'].shape)
            stress = np.zeros_like(f['stress'][:])
            stress[:, :2] = -pressure(x[f['connectivity'][:]].mean(axis=1))[:, None]
            f['stress'][:] = stress
        cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed',
                          restarting_from_frame='0')
        cfg['control']['has_moving_mesh'] = 'yes'
        if not ran(what, run(folder, 'restart', cfg)):
            continue
        d = Dynearthsol(str(folder / 'restart'))
        frames = after_remesh(d)
        expect(what + ' exercises a remesh', bool(frames))
        if not frames:
            continue
        off = []
        for frame in frames:
            top = (d.read_field(frame, 'bcflag').astype(int).ravel() & 32) != 0
            t = d.read_field(frame, 'temperature').ravel()
            off.append(np.abs(t[top] - ts).max() if top.any() else np.inf)
        expect(what + ' keeps the prescribed surface temperature', max(off) == 0,
               'largest deviation %.3g K' % max(off))
        fr = frames[-1]
        x = d.read_field(fr, 'coordinate')
        centres = x[d.read_field(fr, 'connectivity')].mean(axis=1)
        error = -d.read_field(fr, 'stress')[:, :2].mean(axis=1) - pressure(centres)
        if full:
            angle = np.remainder(angle_of(centres) - angle_min + np.pi, 2 * np.pi) - np.pi
            error = error[np.abs(angle) < 0.1]
        if turn:
            # The load near the original cut tests the actual arc rather than
            # averaging the error into the interior of a nearly full annulus.
            error = error[np.cos(angle_of(centres)) < -np.cos(2 * cfg.getfloat('mesh', 'resolution') / radius)]
        rms = np.sqrt(np.mean(error**2)) if len(error) else np.inf
        expect(what + ' matches the attenuated mode to 0.3% of the relief load',
               rms < 0.003 * rho_g * amplitude, 'RMS %.3g Pa, %d centres' % (rms, len(error)))


def radial_diffusion_stencil(x, edges):
    """Independent edge fluxes, strip widths and row sums for a radial profile."""
    r = np.linalg.norm(x, axis=1)
    a, b = edges.T
    angle = np.diff(np.unwrap(angle_of(x)[edges], axis=1), axis=1).ravel()
    inverse = 1 / (0.5 * (r[a] + r[b]) * np.abs(angle))
    flux = (r[b] - r[a]) * inverse
    net, width, rates = np.zeros((3, len(r)))
    for nodes, adj, rate in ((a, b, flux), (b, a, -flux)):
        np.add.at(net, nodes, rate)
        np.add.at(width, nodes, r[adj] * np.abs(np.sin(angle)))
        np.add.at(rates, nodes, inverse)
    return r, net, width, rates


def check_sector_diffusion_restart(tmp):
    """A rotating open sector diffuses over its mesh edges on either side of a restart."""
    what = 'rotating sector diffusion'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    radius, dt, kappa = 1e6, 1e10, 0.025
    cfg = case(mesh={'angle_min': -175, 'angle_max': 175, 'resolution': 50e3,
                     'quality_check_step_interval': 50, 'min_quality': 0},
               sim={'max_steps': 0, 'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': dt, 'has_moving_mesh': 'yes', 'surface_process_option': 1,
                        'surface_diffusivity': kappa, 'has_thermal_diffusion': 'no'},
               bc={'vbc_n0': 'ff', 'vbc_val_n0': '[0, 0]', 'vbc_n1': 'ff',
                   'vbc_val_n1': '[0, 0]', 'vbc_z0': 0, 'vbc_z1': 0})
    if not ran(what + ' seed', run(tmp, 'seed', cfg)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    with h5py.File(save, 'r+') as f:
        top = (f['bcflag'][:].astype(int).ravel() & 32) != 0
        x = f['coordinate'][:]
        theta0 = angle_of(x[top])
        h = 800 * np.exp(-((theta0 - np.deg2rad(170)) / 0.16)**2)
        x[top] *= (1 + h / radius)[:, None]
        set_nodal(f, 'coordinate', x)
        set_nodal(f, 'velocity', np.tan(np.deg2rad(8)) / dt * x[:, [1, 0]] * [1, -1])
    cfg['sim'].update(max_steps='2', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    if not ran(what + ' continuous', run(tmp, 'continuous', cfg)):
        return
    with h5py.File(tmp / 'continuous.save.000001.vtkhdf') as f:
        jumped = np.abs(angle_of(f['coordinate'][:][top]) - theta0) > np.pi
        expect(what + ' crosses the original angle cut', jumped.any())
    cfg['sim'].update(restarting_from_modelname='continuous', restarting_from_frame='1')
    if not ran(what + ' restarted', run(tmp, 'restart', cfg)):
        return
    cfg['control']['surface_process_option'] = '0'
    if not ran(what + ' extracts the pre-diffusion coordinates', run(tmp, 'advection', cfg)):
        return
    with h5py.File(tmp / 'continuous.chkpt.000001.vtkhdf') as f:
        edges = f['segment'][:][(f['segflag'][:].ravel().astype(int) & 32) != 0]
    with h5py.File(tmp / 'advection.save.000002.vtkhdf') as f:
        x = f['coordinate'][:]
        conn = f['connectivity'][:]
        at = f['time_sec'][()]
    r, net, width, _ = radial_diffusion_stencil(x, edges)
    expected = r[top] + kappa * dt * net[top] / width[top]
    positions = []
    for name in ('continuous', 'restart'):
        with h5py.File(tmp / ('%s.save.000002.vtkhdf' % name)) as f:
            valid = np.array_equal(f['connectivity'][:], conn) and np.array_equal(f['time_sec'][()], at)
            actual = f['coordinate'][:]
        err = np.max(np.abs(np.linalg.norm(actual[top], axis=1) - expected))
        expect(what + ' ' + name + ' agrees with the boundary edge fluxes',
               valid and err < 5e-9, 'maximum radial error %.3g m' % err)
        positions.append(actual)
    expect(what + ' preserves the restarted trajectory', np.array_equal(positions[0], positions[1]))


def check_steep_sector_diffusion(tmp):
    """The projected surface stencil limits the adaptive step of a steep slope."""
    what = 'steep sector diffusion'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    radius, thickness, kappa = 1e6, 70e3, 40
    theta = np.array([-.2, -.15, -.1, -.05, 0, 250 / radius, .05, .1, .15, .2])
    rays = np.c_[np.sin(theta), np.cos(theta)]
    rtop = radius + 20e3 * (theta > 0)
    points = np.vstack((rtop[:, None] * rays, (radius - thickness) * rays[[-1, 0]]))
    flags = [32] * (len(rays) - 1) + [128, 16, 64]
    tmp.mkdir(parents=True)
    poly = tmp / 'slope.poly'
    bounds = [((i, (i + 1) % len(points)), flag) for i, flag in enumerate(flags)]
    write_poly(poly, points, bounds, (0, radius - thickness / 2))
    cfg = case(mesh={'meshing_option': 90, 'poly_filename': poly, 'zlength': thickness,
                     'angle_min': np.degrees(theta[0]), 'angle_max': np.degrees(theta[-1]),
                     'resolution': 10e3, 'quality_check_step_interval': 50, 'min_quality': 0},
               sim={'max_steps': 2, 'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 0, 'has_moving_mesh': 'yes', 'surface_process_option': 1,
                        'surface_diffusivity': kappa, 'has_thermal_diffusion': 'no'})
    if not ran(what + ' starts from a poly', run(tmp, 'slope', cfg)):
        return
    save = hdf5_frame0(tmp / 'slope', what)
    if save is None:
        return
    checkpoint = tmp / 'slope.chkpt.000000.vtkhdf'
    with h5py.File(checkpoint) as f:
        edges = f['segment'][:][(f['segflag'][:].ravel().astype(int) & 32) != 0]
    with h5py.File(save) as f:
        x = f['coordinate'][:]
        top = (f['bcflag'][:].astype(int).ravel() & 32) != 0
    r, net, width, rates = radial_diffusion_stencil(x, edges)
    with h5py.File(tmp / 'slope.save.000001.vtkhdf') as f:
        end = f['coordinate'][:]
        dt = np.asarray(f['time_sec']).item()
    expected = r[top] + (kappa * dt) * net[top] / width[top]
    lam = np.max(dt * kappa * rates[top] / width[top])
    last = np.linalg.norm(end[top], axis=1)
    within = last.min() >= r[top].min() - 5e-9 and last.max() <= r[top].max() + 5e-9
    expect(what + ' stays within the initial relief', within and 0 < lam <= 1 + 1e-12,
           'largest weight %.9g; elevation %.3g..%.3g m' % (lam, last.min()-radius, last.max()-radius))
    expect(what + ' agrees with the boundary edge fluxes', np.max(np.abs(last - expected)) < 5e-9)

    _, _, width, rates = radial_diffusion_stencil(end, edges)
    dt_next = np.min(width[top] / (kappa * rates[top]))
    with h5py.File(tmp / 'slope.save.000002.vtkhdf') as f:
        final_time = np.asarray(f['time_sec']).item()
        final_coord = f['coordinate'][:]
    expect(what + ' refreshes the bound between regular timestep updates',
           dt_next < dt and np.isclose(final_time - dt, dt_next, rtol=1e-12, atol=0),
           'next interval %.9g s, edge limit %.9g s' % (final_time - dt, dt_next))
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='slope', restarting_from_frame='1')
    if ran(what + ' resumes from the changed slope', run(tmp, 'continued', cfg)):
        with h5py.File(tmp / 'continued.save.000002.vtkhdf') as f:
            expect(what + ' preserves the interval and mesh on continuation',
                   np.asarray(f['time_sec']).item() == final_time and
                   np.array_equal(f['coordinate'][:], final_coord))

    with h5py.File(checkpoint, 'r+') as f:
        f['dt'][...] = 5 * dt
    cfg['sim'].update(max_steps='1', restarting_from_frame='0')
    if ran(what + ' restarts with a saved oversized step', run(tmp, 'restart', cfg)):
        with h5py.File(tmp / 'restart.save.000001.vtkhdf') as f:
            expect(what + ' caps the saved step at the same physical time',
                   np.asarray(f['time_sec']).item() == dt and np.array_equal(f['coordinate'][:], end))


def check_held_surface_diffusion(tmp, ndims):
    what = f'{ndims}D held surface with zero diffusivity'
    if h5py_or_skip(what) is None:
        return
    program = exe if ndims == 2 else exe3d
    radius = 1e6
    mesh = {} if ndims == 2 else dict(CHUNK, xlength=350e3, ylength=300e3, resolution=50e3)
    thickness = 150e3 if ndims == 2 else 90e3
    cfg = case(mesh=dict(mesh, outer_radius=radius, zlength=thickness, min_quality=0.99,
                         quality_check_step_interval=20),
               sim={'max_steps': 20, 'output_step_interval': 20,
                    'has_output_during_remeshing': 'yes'},
               control={'has_moving_mesh': 'yes', 'fixed_dt': 0, 'inertial_scaling': 100,
                        'surface_diffusivity': 0},
               bc={'vbc_val_n0': 1e-9, 'vbc_z0': 1, 'vbc_z1': 1, 'vbc_val_z1': 0})
    for option in (0, 1):
        cfg['control']['surface_process_option'] = str(option)
        if not ran(f'{what}, option {option}', run(tmp, f'option{option}', cfg, program)):
            return
    off, zero = (Dynearthsol(str(tmp / f'option{s}')) for s in (0, 1))
    error = max(off_spheres(zero, fr, radius, thickness)[0] for fr in zero.frames)
    top = (zero.read_field(1, 'bcflag').astype(int) & 32) != 0
    slide = np.linalg.norm(zero.read_field(1, 'displacement')[top], axis=1).max()
    expect(what + ' keeps its radius as it slides and remeshes',
           slide > 1 and bool(after_remesh(zero)) and error < 1e-6,
           f'{slide:.6g} m displacement, {error:.6g} m radial error')
    expect(what + ' matches disabled diffusion',
           off.steps == zero.steps and off.frames == zero.frames and
           all(np.array_equal(off.read_field(fr, field), zero.read_field(fr, field))
               for fr in off.frames for field in ('time_sec', 'dt_sec', 'coordinate', 'connectivity')))

    # Tangential motion on a flat sphere changes neither its radius nor the
    # diffusion term. A time-limited radial condition also holds until release.
    cfg['control']['has_thermal_diffusion'] = 'no'
    for name, diffusivity, steps, bc in (
            ('diffusing', 1e-4, 200, {}),
            ('timed', 0, 20, {'vbc_val_z1_loading_period': '1.5e12'})):
        cfg['sim'].update(max_steps=str(steps), output_step_interval=str(steps))
        cfg['mesh']['quality_check_step_interval'] = str(steps)
        cfg['control']['surface_diffusivity'] = str(diffusivity)
        cfg['bc'].update(bc)
        label = f'{ndims}D {name} free-slip top'
        if not ran(label, run(tmp, name, cfg, program)):
            continue
        d = Dynearthsol(str(tmp / name))
        error = max(off_spheres(d, fr, radius, thickness)[0] for fr in d.frames)
        release = float(bc.get('vbc_val_z1_loading_period', 'inf'))
        expect(label + ' keeps a flat radius through remeshing',
               bool(after_remesh(d)) and d.steps[-1] == steps and d.time[-1] < release and error < 1e-6,
               f'{error:.6g} m radial error')


def check_surface_relief_remesh(tmp, ndims, lonlat=False, top_bc=1, diffuse=True):
    what = 'diffusing relief on a longitude-latitude chunk' if lonlat else (
        f'{ndims}D diffusing relief with a restored side wall')
    if not diffuse:
        what = what.replace('diffusing relief', 'relief without diffusion')
    if top_bc == 0:
        what += ' with a free top'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    program = exe if ndims == 2 else exe3d
    radius = 1e6
    mesh = {} if ndims == 2 else dict(CHUNK, xlength=350e3, ylength=300e3, resolution=50e3)
    thickness = 150e3 if ndims == 2 else 90e3
    steps, dt = 250, 6e8
    option = 13
    bc = {'vbc_z0': 1, 'vbc_z1': top_bc, 'vbc_val_z1': 0, 'vbc_val_n0': -1e-9}
    if lonlat:
        mesh = dict(chunk_option=0, lon_min=-40, lon_max=-15, lat_min=20, lat_max=37, resolution=35e3)
        steps, dt, thickness, option = 5, 1e7, 150e3, 0
        bc.update(vbc_y0=3, vbc_y1=3, vbc_val_n0=0)
    cfg = case(mesh=dict(mesh, outer_radius=radius, zlength=thickness, remeshing_option=option,
                         min_quality=0.99, quality_check_step_interval=steps,
                         mmg_remesh_pin_surface='no'),
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': dt, 'has_thermal_diffusion': 'no'}, bc=bc)
    if not ran(what + ' seed', run(tmp, 'seed', cfg, program)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    with h5py.File(save, 'r+') as f:
        x = f['coordinate'][:]
        mask = (f['bcflag'][:].astype(int) & 32) != 0
        p = x[mask]
        relief = (2e-3 * p[:, 0] * p[:, -1] / radius**2 if lonlat else
                  2e-4 * (p[:, 0] - p[:, 0].min()) / np.ptp(p[:, 0]))
        if not diffuse:
            relief *= 500
        x[mask] = (1 + relief / np.linalg.norm(p, axis=1))[:, None] * p
        set_nodal(f, 'coordinate', x)
    cfg['sim'].update(max_steps=str(steps), output_step_interval=str(steps), is_restarting='yes',
                      restarting_from_modelname='seed', restarting_from_frame='0')
    cfg['control'].update(has_moving_mesh='yes', surface_process_option=str(int(diffuse)),
                          surface_diffusivity='1e-4', inertial_scaling='100')
    if not ran(what, run(tmp, 'moved', cfg, program)):
        return
    d = Dynearthsol(str(tmp / 'moved'))
    frames = after_remesh(d)
    expect(what + ' remeshes', len(frames) == 1)
    if len(frames) != 1:
        return
    frame = frames[0]
    radii = []
    for fr in (frame - 1, frame):
        on = (d.read_field(fr, 'bcflag').astype(int) & 32) != 0
        radii.append(np.linalg.norm(d.read_field(fr, 'coordinate')[on], axis=1))
    old, new = radii
    expect(what + ' retains resolved height without new extrema',
           np.ptp(old) > 1e-4 and np.ptp(new) > 0.5 * np.ptp(old) and
           new.min() >= old.min() - 1e-6 and new.max() <= old.max() + 1e-6,
           'radius range %.6g m before and %.6g m after' % (np.ptp(old), np.ptp(new)))


def check_unused_surface_diffusivity(tmp, ndims):
    what = f'{ndims}D restart with unused surface diffusivity controls'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    program = exe if ndims == 2 else exe3d
    cfg = case(mesh={} if ndims == 2 else CHUNK,
               sim={'max_steps': 1, 'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 0, 'has_moving_mesh': 'yes', 'has_thermal_diffusion': 'no',
                        'surface_process_option': 0 if ndims == 2 else 1,
                        'surface_diffusivity': 'nan' if ndims == 2 else 40,
                        'surf_diff_ratio_terrig': 'inf', 'surf_diff_ratio_marine': 'nan'})
    if not ran(what + ' seed', run(tmp, 'seed', cfg, program)):
        return
    checkpoint = tmp / 'seed.chkpt.000000.vtkhdf'
    with h5py.File(checkpoint, 'r+') as f:
        controls = f['dt controls']
        values = controls[:].ravel()
        unused = 3 if ndims == 2 else 2
        expect(what + ' stores zero for unused coefficients',
               np.all(values[-unused:] == 0) and (ndims == 2 or values[-3] == 40))
        # Older version 2 checkpoints stored the raw values.
        values[-unused:] = (np.nan, np.inf, np.nan)[-unused:]
        controls[:] = values.reshape(controls.shape)
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')
    if ran(what + ' reads the older checkpoint', run(tmp, 'restart', cfg, program)):
        with (h5py.File(tmp / 'seed.save.000001.vtkhdf') as seed,
              h5py.File(tmp / 'restart.save.000001.vtkhdf') as restart):
            expect(what + ' preserves time and coordinates',
                   all(np.array_equal(seed[key][()], restart[key][()]) for key in ('time_sec', 'coordinate')))


def check_advected_sector_diffusion(tmp):
    """Mesh motion narrows one edge after the mechanical step has been selected."""
    what = 'surface diffusion on an advected sector'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    kappa = 40.0
    cfg = case(mesh={'quality_check_step_interval': 50, 'min_quality': 0},
               sim={'max_steps': 0, 'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 0, 'has_moving_mesh': 'yes', 'surface_process_option': 1,
                        'surface_diffusivity': kappa, 'has_thermal_diffusion': 'no'})
    if not ran(what + ' seed', run(tmp, 'seed', cfg)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    checkpoint = tmp / 'seed.chkpt.000000.vtkhdf'
    with h5py.File(checkpoint) as f:
        dt = np.asarray(f['dt']).item()
        edges = f['segment'][:][(f['segflag'][:].ravel().astype(int) & 32) != 0]
    with h5py.File(save, 'r+') as f:
        x, conn = f['coordinate'][:], f['connectivity'][:]
        flags = f['bcflag'][:].ravel().astype(int)
        top = (flags & 32) != 0
        theta = angle_of(x)
        interior = edges[(flags[edges] == 32).all(axis=1)]
        edge = interior[np.argmin(np.abs(np.diff(theta[interior], axis=1)).ravel())]
        lo, hi = sorted(edge, key=lambda n: theta[n])
        x[hi] *= 1 + 1000 / np.linalg.norm(x[hi])
        _, _, width, inv = radial_diffusion_stencil(x, edges)
        dt = 0.99 * min(dt, np.min(width[top] / (kappa * inv[top])))
        # Bring the two nodes toward each other along their tangents.
        turn = 0.475 * (theta[hi] - theta[lo])
        vel = np.zeros_like(x)
        for n, mult in ((lo, 1), (hi, -1)):
            vel[n] = mult * np.tan(turn) / dt * x[n, [1, 0]] * [1, -1]
        set_nodal(f, 'coordinate', x)
        set_nodal(f, 'velocity', vel)
    with h5py.File(checkpoint, 'r+') as f:
        f['dt'][...] = dt

    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0',
                      max_steps='1')
    if not ran(what, run(tmp, 'diffusion', cfg)):
        return
    advection = deepcopy(cfg)
    advection['sim']['max_steps'] = '1'
    advection['control'].update(fixed_dt=str(dt), surface_process_option='0')
    if not ran(what + ' advection alone', run(tmp, 'advection', advection)):
        return
    with h5py.File(tmp / 'advection.save.000001.vtkhdf') as f:
        adv = f['coordinate'][:]
        at = np.asarray(f['time_sec']).item()
    with h5py.File(tmp / 'diffusion.save.000001.vtkhdf') as f:
        actual = f['coordinate'][:]
        same = np.array_equal(f['connectivity'][:], conn) and np.asarray(f['time_sec']).item() == at == dt
    expect(what + ' compares at the same time and connectivity', same)

    ref, net = adv.copy(), np.zeros(len(adv))
    facet_acc = 0.0
    remaining = dt
    r, _, width, inv = radial_diffusion_stencil(ref, edges)
    initial = r[top]
    weight = np.max(dt * kappa * inv[top] / width[top])
    while remaining > 0:
        r, slope, width, inv = radial_diffusion_stencil(ref, edges)
        step = min(remaining, np.min(width[top] / (kappa * inv[top])))
        if not 0 < step <= remaining or remaining - step == remaining:
            expect(what + ' advances in the reference calculation', False)
            return
        delta = np.zeros(len(ref))
        delta[top] = step * kappa * slope[top] / width[top]
        ref[top] *= (1 + delta[top] / r[top])[:, None]
        net += delta
        p = ref[edges]
        mid = p.mean(axis=1)
        edge = p[:, 1] - p[:, 0]
        projected = np.abs(edge[:, 0] * mid[:, 1] - edge[:, 1] * mid[:, 0]) / np.linalg.norm(mid, axis=1)
        facet_acc += np.sum(delta[edges].mean(axis=1) * projected)
        remaining -= step

    final = np.linalg.norm(actual[top], axis=1)
    err = np.max(np.abs(final - np.linalg.norm(ref[top], axis=1)))
    expect(what + ' integrates the full interval with stable edge updates', weight > 1 and err < 2e-8,
           'unsplit weight %.6g, largest radius error %.3g m' % (weight, err))
    expect(what + ' stays within the advected relief',
           final.min() >= initial.min() - 5e-9 and final.max() <= initial.max() + 5e-9)

    def signed_areas(points):
        ab, ac = (points[conn[:, 1:]] - points[conn[:, :1]]).transpose(1, 0, 2)
        return ab[:, 0] * ac[:, 1] - ab[:, 1] * ac[:, 0]

    expect(what + ' keeps the volume mesh orientation',
           all(np.all(signed_areas(y) * signed_areas(x) > 0) for y in (adv, actual)))
    with h5py.File(tmp / 'diffusion.chkpt.000001.vtkhdf') as f:
        dh_err = max(np.max(np.abs(f[k][:].ravel() - net)) for k in ('surface dh', 'dhacc'))
        amount = f['dv surface acc'][:].sum()
    expect(what + ' checkpoints the net displacement and face accumulation',
           dh_err < 2e-8 and np.isclose(amount, facet_acc, atol=1e-4, rtol=2e-11),
           'largest node error %.3g m, total face error %.3g m²' % (dh_err, abs(amount - facet_acc)))

    # On a mesh-check step MPI runs surface processes on the management mesh.
    cfg['mesh']['quality_check_step_interval'] = '1'
    if ran(what + ' at a mesh check', run(tmp, 'meshcheck', cfg)):
        with h5py.File(tmp / 'meshcheck.save.000001.vtkhdf') as f:
            same = np.array_equal(f['connectivity'][:], conn) and np.asarray(f['time_sec']).item() == at
            error = np.max(np.abs(f['coordinate'][:] - actual)) if same else np.inf
            expect(what + ' agrees across the two surface update paths to round-off',
                   error < 2e-9, 'largest coordinate difference %.3g m' % error)


def check_advected_chunk_diffusion(tmp):
    """A 3D diffusion step uses the stiffness of the top after advection."""
    what = 'surface diffusion on an advected chunk'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    radius, kappa = 1e6, 40
    cfg = case(mesh=dict(CHUNK, outer_radius=radius, zlength=90e3, xlength=350e3, ylength=300e3,
                         resolution=45e3, chunk_center_lon=0, chunk_center_lat=0, chunk_azimuth=0,
                         quality_check_step_interval=50),
               sim={'max_steps': 0, 'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 0, 'has_moving_mesh': 'yes', 'surface_process_option': 1,
                        'surface_diffusivity': kappa, 'has_thermal_diffusion': 'no'})
    if not ran(what + ' seed', run(tmp, 'seed', cfg, exe3d)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    checkpoint = tmp / 'seed.chkpt.000000.vtkhdf'
    with h5py.File(checkpoint) as f:
        dt = np.asarray(f['dt']).item()
        facets = f['segment'][:][(f['segflag'][:].ravel().astype(int) & 32) != 0]
    top, indices = np.unique(facets, return_inverse=True)
    indices = indices.reshape(facets.shape)

    def matrix(points):
        p = points[facets]
        up = p.mean(axis=1)
        up /= np.linalg.norm(up, axis=1)[:, None]
        twice = np.abs(np.sum(up * np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1))
        grad = np.cross(up[:, None], p[:, [2, 0, 1]] - p[:, [1, 2, 0]]) / twice[:, None, None]
        stiffness = np.zeros((len(top), len(top)))
        mass = np.zeros(len(top))
        np.add.at(stiffness, (indices[:, :, None], indices[:, None, :]),
                  twice[:, None, None] / 2 * (grad @ grad.transpose(0, 2, 1)))
        np.add.at(mass, indices.ravel(), np.repeat(twice / 2, 3))
        return stiffness, mass

    with h5py.File(save, 'r+') as f:
        x, conn = f['coordinate'][:], f['connectivity'][:]
        flags = f['bcflag'][:].ravel().astype(int)
        edges = np.unique(np.sort(facets[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
        edges = edges[(flags[edges] == 32).all(axis=1)]
        length = np.linalg.norm(x[edges[:, 0]] - x[edges[:, 1]], axis=1)

        def signed_volumes(points):
            return np.linalg.det(points[conn[:, 1:]] - points[conn[:, :1]])

        volume0 = signed_volumes(x)
        strongest = 0
        # Squeeze an interior edge while keeping all tetrahedra oriented after advection.
        for pair in edges[np.argsort(length)[:8]]:
            pos = x.copy()
            pos[pair[1]] *= 1 + 1000 / np.linalg.norm(pos[pair[1]])
            r = np.linalg.norm(pos[pair], axis=1)
            unit = pos[pair] / r[:, None]
            dot = np.clip(unit[0] @ unit[1], -1, 1)
            theta = np.arccos(dot)
            tangent = (unit[::-1] - dot * unit) / np.sin(theta)
            move = np.zeros_like(x)
            for fraction in (0.90, 0.95, 0.97, 0.99):
                move[pair] = (r * np.tan(fraction * theta / 2))[:, None] * tangent
                adv = pos + move
                if np.min(signed_volumes(adv) / volume0) <= 0.02:
                    continue
                K, M = matrix(adv)
                strength = np.max(K.diagonal() / M)
                if strength > strongest:
                    strongest = strength
                    source, displacement = pos, move.copy()
        expect(what + ' finds a compressed valid mesh', strongest > 0)
        if strongest == 0:
            return
        K, M = matrix(source)
        dt = min(dt, 2 / (3 * kappa * np.max(K.diagonal() / M)))
        set_nodal(f, 'coordinate', source)
        set_nodal(f, 'velocity', displacement / dt)
    with h5py.File(checkpoint, 'r+') as f:
        f['dt'][...] = dt
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0',
                      max_steps='1')
    if not ran(what, run(tmp, 'diffusion', cfg, exe3d)):
        return
    cfg['control'].update(fixed_dt=str(dt), surface_process_option='0')
    if not ran(what + ' advection alone', run(tmp, 'advection', cfg, exe3d)):
        return
    with (h5py.File(tmp / 'advection.save.000001.vtkhdf') as adv,
          h5py.File(tmp / 'diffusion.save.000001.vtkhdf') as got):
        y, actual = adv['coordinate'][:], got['coordinate'][:]
        expect(what + ' compares at the same time and connectivity',
               np.asarray(adv['time_sec']).item() == np.asarray(got['time_sec']).item() == dt
               and np.array_equal(got['connectivity'][:], conn))
    K, M = matrix(y)
    scaled_step = kappa * dt * np.linalg.eigvalsh(K / np.sqrt(M[:, None] * M[None, :]))[-1]
    expect(what + ' exercises an unstable unsplit interval', scaled_step > 2,
           'kappa dt lambda %.6g' % scaled_step)
    remaining = dt
    while remaining > 0:
        K, M = matrix(y)
        step = min(remaining, 2 / (3 * kappa * np.max(K.diagonal() / M)))
        if not 0 < step <= remaining or remaining - step == remaining:
            expect(what + ' advances in the reference calculation', False)
            return
        r = np.linalg.norm(y[top], axis=1)
        dh = -kappa * step * (K @ (r - radius)) / M
        y[top] *= (1 + dh / r)[:, None]
        remaining -= step
    error = np.max(np.abs(np.linalg.norm(y[top], axis=1) - np.linalg.norm(actual[top], axis=1)))
    expect(what + ' agrees with independently integrated facet diffusion', error < 2e-8,
           'largest radius error %.3g m' % error)
    expect(what + ' keeps the tetrahedra oriented', np.all(signed_volumes(actual) / volume0 > 0))


def check_remesh_traction(tmp):
    """A tilted free surface retains tangential stress and removes normal traction."""
    what = 'SPR on a tilted sector surface'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    folder = tmp / 'surface-traction'
    folder.mkdir(parents=True)
    theta = np.deg2rad(80)
    normal = np.array([np.sin(theta), np.cos(theta)])
    tangent = np.array([normal[1], -normal[0]])
    centre = np.array([1e6, 0])
    width, thickness = 100e3, 80e3
    top = centre + np.linspace(-width / 2, width / 2, 11)[:, None] * tangent
    points = np.vstack((top, top[-1] - thickness * normal, top[0] - thickness * normal))
    flags = [32] * 10 + [128, 16, 64]
    poly = folder / 'tilted.poly'
    write_poly(poly, points, [((i, (i + 1) % len(points)), flag) for i, flag in enumerate(flags)],
               centre - 0.5 * thickness * normal)

    # Use the SPR stress in rebuilt elements while the small dt keeps the imposed
    # stress from relaxing appreciably before the remesh.
    cfg = case(mesh={'meshing_option': 90, 'poly_filename': poly, 'angle_min': 75, 'angle_max': 105,
                     'xlength': width, 'zlength': thickness, 'resolution': 12e3, 'min_quality': 0.99,
                     'mmg_remesh_pin_surface': 'no', 'remesh_deborah_min': 1e21,
                     'remesh_deborah_max': 1e22},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 1e-6})
    if not ran(what + ' seed', run(folder, 'seed', cfg)):
        return
    save = hdf5_frame0(folder / 'seed', what)
    if save is None:
        return
    st, sn = 1e6, 0.5e6
    stress = st * np.outer(tangent, tangent) + sn * np.outer(normal, normal)
    with h5py.File(save, 'r+') as f:
        f['stress'][:] = np.tile([stress[0, 0], stress[1, 1], stress[0, 1]], (len(f['stress']), 1))
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    cfg['control']['has_moving_mesh'] = 'yes'
    if not ran(what, run(folder, 'restart', cfg)):
        return
    d = Dynearthsol(str(folder / 'restart'))
    frames = after_remesh(d)
    expect(what + ' exercises a remesh', bool(frames))
    if not frames:
        return
    fr = frames[-1]
    conn = d.read_field(fr, 'connectivity')
    is_top = (d.read_field(fr, 'bcflag').astype(int).ravel() & 32) != 0
    surface = np.count_nonzero(is_top[conn], axis=1) >= 2
    s = d.read_field(fr, 'stress')[surface]
    tt = s[:, :2] @ tangent**2 + 2 * s[:, 2] * tangent.prod()
    nn = s[:, :2] @ normal**2 + 2 * s[:, 2] * normal.prod()
    err_t = np.abs(tt - st).max() if len(tt) else np.inf
    # The node away from the facet retains its share in the element average.
    rebuilt = np.abs(nn - sn) > 0.01 * sn
    err_n = np.abs(nn[rebuilt] - sn / 3).max() if rebuilt.any() else np.inf
    expect(what + ' keeps tangential stress and removes the surface nodes\' normal stress',
           err_t < 1e-2 and err_n < 1e-2,
           'errors %.3g Pa tangential, %.3g Pa normal on %d rebuilt surface elements'
           % (err_t, err_n, rebuilt.sum()))


def check_wall_remesh(tmp, ndims, shear=0.002, bump=False, held=False, cross_shear=0,
                      release_time=None):
    """Check the wall intersections and surface relief of a restored mesh."""
    surface = 'a held sphere' if held else 'a top with relief' if bump else 'a planar top'
    what = f'{ndims}D wall restoration under {surface}, shear {shear:g}'
    if cross_shear:
        what += f', transverse shear {cross_shear:g}'
    if release_time is not None:
        what += f', top released at {release_time:g} s'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    program = exe if ndims == 2 else exe3d
    radius, inner = 1e6, 975e3 if held and not cross_shear else 850e3
    mesh = {} if ndims == 2 else dict(CHUNK, outer_radius=radius, zlength=radius-inner,
        xlength=350e3, ylength=300e3, resolution=50e3, chunk_center_lon=0,
        chunk_center_lat=0, chunk_azimuth=0)
    if held and not cross_shear:
        mesh.update(xlength=260e3, ylength=180e3, resolution=20e3)
    cfg = case(mesh=dict(mesh, min_quality=0.05 if bump or held else 0.99,
                         mmg_remesh_pin_surface='yes' if cross_shear and release_time is None else 'no'),
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               bc={'vbc_z0': 1, 'vbc_z1': int(held)})
    if not ran(what + ' seed', run(tmp, 'seed', cfg, program)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    if ndims == 2:
        angle = np.deg2rad(50)
        normal = np.array([np.sin(angle), np.cos(angle)])
        tangent = np.array([normal[1], -normal[0]])
    else:
        normal, tangent = np.array([1., 0.12, 0.09]), np.array([-0.12, 1., 0.])
    def relief(ray):
        y, z = ray[:, 1] / ray[:, 0], ray[:, 2] / ray[:, 0]
        return 1200 * np.maximum(0, 1 - ((y - 0.04) / 0.08)**2 - (z / 0.10)**2)**2

    with h5py.File(save, 'r+') as f:
        x = f['coordinate'][:]
        flags = f['bcflag'][:].astype(int)
        walls = [64, 128] if ndims == 2 else [64, 128, 256, 512]
        wall_normals = [np.linalg.svd(x[(flags & w) != 0], full_matrices=False)[2][-1]
                        for w in walls]
        r = np.linalg.norm(x, axis=1)
        ray = x / r[:, None]
        if held:
            # Compress toward the selected walls while preserving each node's radius.
            half_x, half_y = np.array([mesh['xlength'], mesh['ylength']]) / (2*radius)
            east = np.array([-np.sin(half_x), np.cos(half_x), 0.])
            moved = ray.copy()
            moved[:, 1] -= shear * (ray @ east)
            if cross_shear:
                north = np.array([-np.sin(half_y), 0., np.cos(half_y)])
                moved[:, 2] -= cross_shear * (ray @ north)
            x = moved * (r / np.linalg.norm(moved, axis=1))[:, None]
        else:
            layer = (r - inner) / (radius - inner)
            layer[(flags & 16) != 0] = 0
            layer[(flags & 32) != 0] = 1
            # Move n0 while keeping the opposite wall and the top plane.
            inward = wall_normals[1] * np.sign(ray.mean(axis=0) @ wall_normals[1])
            ray += shear * (ray @ inward)[:, None] * tangent
            ray /= np.linalg.norm(ray, axis=1)[:, None]
            top_r = radius / (ray @ normal)
            if bump:
                top_r += relief(ray)
            x = (inner + layer * (top_r - inner))[:, None] * ray
        set_nodal(f, 'coordinate', x)
        if release_time is not None:
            r = np.linalg.norm(x, axis=1)
            direction = x / r[:, None]
            y, z = direction[:, 1] / direction[:, 0], direction[:, 2] / direction[:, 0]
            speed = 0.06 * np.exp(-((y + 0.08) / 0.13)**2 - ((z + 0.07) / 0.10)**2)
            speed *= (r - inner) / (radius - inner)
            set_nodal(f, 'velocity', direction * speed[:, None])
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    cfg['control']['has_moving_mesh'] = 'yes'
    cfg['mesh']['remeshing_option'] = '13'
    if release_time is not None:
        cfg['bc']['vbc_val_z1_loading_period'] = str(release_time)
        cfg['control'].update(surface_process_option='1', surface_diffusivity='1e-4',
                              has_thermal_diffusion='no')
    if cross_shear:
        cfg['sim']['max_steps'] = '3'
    if not ran(what, run(tmp, 'restored', cfg, program)):
        return
    d = Dynearthsol(str(tmp / 'restored'))
    remeshed = after_remesh(d)
    expect(what + ' remeshes', len(remeshed) > 0 if cross_shear else len(remeshed) == 1)
    if not remeshed:
        return
    fr = d.frames[-1] if release_time is not None else remeshed[-1]
    flags = d.read_field(fr, 'bcflag').astype(int)
    coords = d.read_field(fr, 'coordinate')
    top = coords[(flags & 32) != 0]
    wall_error = max(np.abs(coords[(flags & w) != 0] @ m).max()
                     for w, m in zip(walls, wall_normals))
    if held:
        bottom = coords[(flags & 16) != 0]
        bottom_error = np.abs(np.linalg.norm(bottom, axis=1) - inner).max()
        if release_time is None:
            top_error = np.abs(np.linalg.norm(top, axis=1) - radius).max()
            expect(what + ' keeps both radii and restores the walls',
                   max(bottom_error, top_error, wall_error) < 1e-6,
                   'radius error %.6g m, wall error %.6g m' % (max(bottom_error, top_error), wall_error))
        else:
            first = remeshed[0]
            before = d.read_field(first, 'coordinate')[(d.read_field(first, 'bcflag').astype(int) & 32) != 0]
            before_error = np.abs(np.linalg.norm(before, axis=1) - radius).max()
            expect(what + ' preserves the held top before release and keeps the bottom and walls',
                   first < fr and d.steps[-1] == 3 and max(before_error, bottom_error, wall_error) < 1e-6,
                   'held top error %.6g m, bottom error %.6g m, wall error %.6g m'
                   % (before_error, bottom_error, wall_error))
    elif bump:
        r = np.linalg.norm(top, axis=1)
        ray = top / r[:, None]
        height = r - radius / (ray @ normal)
        error = np.abs(height - relief(ray)).max()
        # The smooth bump is sampled on the original mesh, then remeshed
        # with a 500 m surface tolerance. Allow for both approximations.
        expect(what + ' retains the bump and restores the walls',
               error < 1e3 and height.max() > 600 and wall_error < 1e-6,
               'height error %.6g m, peak %.6g m, wall error %.6g m'
               % (error, height.max(), wall_error))
    else:
        surface_error = np.abs(top @ normal - radius).max()
        expect(what + ' preserves the plane and restores the walls',
               max(surface_error, wall_error) < 1e-6,
               'top plane error %.6g m, wall error %.6g m' % (surface_error, wall_error))
    if ndims == 3:
        tetra = coords[d.read_field(fr, 'connectivity')]
        volume6 = np.linalg.det(tetra[:, 1:] - tetra[:, :1])
        outward = coords @ np.array(wall_normals).T
        outward *= -np.sign(outward.mean(axis=0))
        expect(what + ' keeps all tetrahedra oriented inside the walls',
               np.all(volume6 > 0) and outward.max() < 1e-6,
               'wall excess %.6g m' % outward.max())


def check_lonlat_bottom_restore(tmp):
    """A bottom collapse preserves the latitude walls it intersects."""
    what = 'lon/lat chunk with a depressed bottom and a free top'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    ro, depth = 1e6, 100e3
    lo0, lo1, la0, la1 = 120, 135, 30, 42
    cfg = case(mesh={'chunk_option': 0, 'outer_radius': ro, 'zlength': depth,
                     'lon_min': lo0, 'lon_max': lo1, 'lat_min': la0, 'lat_max': la1,
                     'resolution': 40e3, 'smallest_size': .05, 'min_quality': .99,
                     'quality_check_step_interval': 1, 'mmg_remesh_pin_surface': 'no'},
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               control={'has_thermal_diffusion': 'no'},
               bc={'vbc_y0': 3, 'vbc_val_y0': 0, 'vbc_y1': 3, 'vbc_val_y1': 0,
                   'vbc_z0': 1, 'vbc_z1': 0})
    if not ran(what + ' seed', run(tmp, 'seed', cfg, exe3d)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    with h5py.File(save, 'r+') as f:
        x = f['coordinate'][:]
        r = np.linalg.norm(x, axis=1)
        ray = x / r[:, None]
        lon = np.degrees(np.arctan2(x[:, 1], x[:, 0]))
        lat = np.degrees(np.arcsin(ray[:, 2]))
        u, v = (lon-lo0)/(lo1-lo0), (lat-la0)/(la1-la0)
        bump = np.exp(-((u-.32)/.28)**2 - ((v-.46)/.42)**2)
        layer = (r - (ro - depth)) / depth
        p = ray * (r + .02*depth*bump*layer - .88*depth*bump*(1-layer))[:, None]
        set_nodal(f, 'coordinate', p)
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed', restarting_from_frame='0')
    cfg['mesh']['remeshing_option'] = '1'
    cfg['control'].update(has_moving_mesh='yes', surface_process_option='1', surface_diffusivity='1e-4')
    if not ran(what, run(tmp, 'restored', cfg, exe3d)):
        return
    d = Dynearthsol(str(tmp / 'restored'))
    frames = after_remesh(d)
    expect(what + ' remeshes', len(frames) == 1)
    if not frames:
        return
    x = d.read_field(frames[-1], 'coordinate')
    tags = d.read_field(frames[-1], 'bcflag').astype(int)
    r = np.linalg.norm(x, axis=1)
    lat = np.degrees(np.arcsin(x[:, 2] / r))
    error = max(abs(lat[(tags & 4) != 0]-la0).max(), abs(lat[(tags & 8) != 0]-la1).max())
    bottom = abs(r[(tags & 16) != 0]-(ro-depth)).max()
    expect(what + ' keeps both latitude walls and restores the bottom', error < .1 and bottom < 1e-6,
           'latitude error %.6g degrees, bottom error %.6g m' % (error, bottom))


def check_planar_chunk(tmp):
    """Redistributing a tilted planar top keeps its plane over successive remeshes."""
    what = '3D tilted planar top'
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    folder = tmp / 'planar-chunk'
    folder.mkdir(parents=True)
    radius = 1e6
    angles = [-17.5, -10, -4, 2, 7, 10, 14, 17.5]
    normal = np.array([1.0, 0.12, 0.09])

    def ray(a, b, r=1):
        x = np.array([1.0, np.tan(np.deg2rad(a)), np.tan(np.deg2rad(b))])
        return x * (r / np.linalg.norm(x))

    top = [ray(a, b) for b in (-4, 4) for a in angles]
    points = [radius * u / np.dot(u, normal) for u in top]
    points += [ray(a, b, 850e3) for b in (-4, 4) for a in (angles[0], angles[-1])]
    n = len(angles)
    bounds = []
    for j in range(n - 1):
        bounds.extend([((j, j + 1, n + j + 1), 32), ((j, n + j + 1, n + j), 32)])
    bounds.extend([(tuple(range(n)) + (2*n+1, 2*n), 256),
                   (tuple(range(n, 2*n)) + (2*n+3, 2*n+2), 512),
                   ((0, n, 2*n+2), 64), ((0, 2*n+2, 2*n), 64),
                   ((n-1, 2*n-1, 2*n+3), 128), ((n-1, 2*n+3, 2*n+1), 128),
                   ((2*n, 2*n+1, 2*n+3), 16), ((2*n, 2*n+3, 2*n+2), 16)])
    poly = folder / 'tilted.poly'
    write_poly(poly, points, bounds, ray(0, 0, 920e3), 1e13)
    cfg = case(mesh=dict(CHUNK, meshing_option=90, poly_filename=poly, outer_radius=radius,
                         xlength=np.deg2rad(35)*radius, ylength=np.deg2rad(8)*radius,
                         zlength=150e3, chunk_center_lon=0, chunk_center_lat=0, chunk_azimuth=0,
                         resolution=35e3, min_quality=0.99, mmg_remesh_pin_surface='no'),
               sim={'max_steps': 1, 'checkpoint_frame_interval': 1,
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               control={'has_moving_mesh': 'yes'},
               bc={'vbc_z0': 1, 'vbc_z1': 0, 'vbc_n2': 1, 'vbc_n3': 1})
    if not ran(what + ' seed', run(folder, 'tilted', cfg, exe3d)):
        return
    with (h5py.File(folder / 'tilted.save.000001.vtkhdf') as save,
          h5py.File(folder / 'tilted.chkpt.000001.vtkhdf', 'r+') as checkpoint):
        coord = save['coordinate'][:]
        segments, flags = checkpoint['segment'][:], checkpoint['segflag'][:]
        ids = np.flatnonzero((flags.ravel().astype(int) & 32) != 0)
        tri = coord[segments[ids]]
        base = tri[:, 0]
        normals = np.cross(tri[:, 1] - base, tri[:, 2] - base)
        normals /= np.linalg.norm(normals, axis=1)[:, None]
        vertices = coord[np.unique(segments[ids])]
        residual = np.abs(np.einsum('fij,fj->fi', vertices[None] - base[:, None], normals))
        # Change the order without changing the surface.
        order = np.arange(len(segments))
        worst = ids[np.argmax(residual.max(axis=1))]
        order[ids[0]], order[worst] = order[worst], order[ids[0]]
        checkpoint['segment'][:] = segments[order]
        checkpoint['segflag'][:] = flags[order]
    cfg['sim'].update(max_steps='2', is_restarting='yes', restarting_from_modelname='tilted',
                      restarting_from_frame='1')
    if not ran(what, run(folder, 'resumed', cfg, exe3d)):
        return
    d = Dynearthsol(str(folder / 'resumed'))
    remeshed = after_remesh(d)
    expect(what + ' remeshes twice', len(remeshed) == 2)
    if len(remeshed) != 2:
        return
    error = 0.0
    for frame in remeshed:
        at_top = (d.read_field(frame, 'bcflag').astype(int) & 32) != 0
        error = max(error, np.abs(d.read_field(frame, 'coordinate')[at_top] @ normal - radius).max())
    expect(what + ' stays on the original plane', error < 1e-6, 'maximum error %.6g m' % error)


def check_surface_budget(tmp, ndims):
    """A remesh must keep deposited thickness on the same side of a curved top."""
    what = '%dD spherical surface budget' % ndims
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    folder = tmp / ('budget-%dd' % ndims)
    if ndims == 2:
        mesh = dict(angle_min=30, angle_max=150, resolution=45e3)
        sides = [[1, 2], [2, 0], [0, 1]]
        distance = 250e3
    else:
        mesh = dict(CHUNK, outer_radius=1e6, zlength=200e3, xlength=900e3, ylength=900e3,
                    chunk_center_lon=0, chunk_center_lat=0, chunk_azimuth=0, resolution=60e3)
        sides = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]
        distance = 100e3
    local_nodes = np.array(sides)
    program = exe if ndims == 2 else exe3d
    cfg = case(mesh=dict(mesh, min_quality=0.99, mmg_remesh_pin_surface='no',
                         quality_check_step_interval=2),
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               control={'surface_process_option': 1, 'surface_diffusivity': 0})
    if not ran(what + ' seed', run(folder, 'seed', cfg, program)):
        return
    if hdf5_frame0(folder / 'seed', what) is None:
        return

    def budget(name, frame, seed=False):
        with (h5py.File(folder / ('%s.save.%06d.vtkhdf' % (name, frame))) as save,
              h5py.File(folder / ('%s.chkpt.%06d.vtkhdf' % (name, frame)),
                        'r+' if seed else 'r') as checkpoint):
            ids = checkpoint['dv surface acc facets'][:].ravel()
            nodes = save['connectivity'][:][ids // (ndims + 1)]
            p = save['coordinate'][:][nodes[np.arange(len(ids))[:, None],
                                            local_nodes[ids % (ndims + 1)]]]
            middle = p.mean(axis=1)
            normal = middle / np.linalg.norm(middle, axis=1)[:, None]
            u = p[:, 1] - p[:, 0]
            if ndims == 2:
                area = np.abs(u[:, 0] * normal[:, 1] - u[:, 1] * normal[:, 0])
            else:
                area = 0.5 * np.abs((np.cross(u, p[:, 2] - p[:, 0]) * normal).sum(axis=1))
            expected = np.where(middle[:, -1] >= 0, 0.01, 0.10)
            values = checkpoint['dv surface acc']
            if seed:
                values[:] = (expected * area).reshape(values.shape)
            totals = values[:].ravel()
            far = np.abs(middle[:, -1]) > distance
            return totals.sum(), np.abs(totals[far] / area[far] - expected[far])

    total, _ = budget('seed', 0, seed=True)
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0', max_steps='3')
    cfg['control']['has_moving_mesh'] = 'yes'
    if not ran(what, run(folder, 'restart', cfg, program)):
        return
    d = Dynearthsol(str(folder / 'restart'))
    frames = after_remesh(d)
    expect(what + ' exercises a remesh', bool(frames))
    if frames:
        # The extra remesh frames are saves only. The next regular checkpoint
        # contains the remapped budget.
        after, err = budget('restart', d.frames[-1])
        largest = err.max() if len(err) else np.inf
        expect(what + ' preserves thickness away from the jump',
               largest < 1e-10, 'max error %.3g m over %d facets' % (largest, len(err)))
        expect(what + ' preserves total to within 3%', abs(after / total - 1) < 0.03,
               'relative change %+.3g' % (after / total - 1))


def check_diffusion_remesh_restart(tmp, ndims):
    """The next step after remeshing uses the surface speed in the checkpoint."""
    what = '%dD diffusing surface restart before remeshing' % ndims
    h5py = h5py_or_skip(what)
    if h5py is None:
        return
    program = exe if ndims == 2 else exe3d
    mesh = {} if ndims == 2 else dict(CHUNK, outer_radius=1e6, zlength=90e3, xlength=350e3,
                                      ylength=300e3, resolution=45e3, chunk_center_lon=0,
                                      chunk_center_lat=0, chunk_azimuth=0)
    cfg = case(mesh=dict(mesh, min_quality=0.99, quality_check_step_interval=2,
                         mmg_remesh_pin_surface='no'),
               sim={'checkpoint_frame_interval': 1, 'has_initial_checkpoint': 'yes',
                    'has_output_during_remeshing': 'yes', 'is_outputting_averaged_fields': 'no'},
               control={'fixed_dt': 1, 'has_thermal_diffusion': 'no'})
    if not ran(what + ' seed', run(tmp, 'seed', cfg, program)):
        return
    save = hdf5_frame0(tmp / 'seed', what)
    if save is None:
        return
    with h5py.File(tmp / 'seed.chkpt.000000.vtkhdf') as f:
        top = np.unique(f['segment'][:][(f['segflag'][:].ravel().astype(int) & 32) != 0])
    with h5py.File(save, 'r+') as f:
        x = f['coordinate'][:]
        radius = np.linalg.norm(x[top], axis=1)
        if ndims == 2:
            angle = angle_of(x[top]) - np.radians(52.5)
        else:
            angle = np.linalg.norm(x[top, 1:], axis=1) / radius
        relief = 2000 * np.exp(-0.5 * (angle / 0.05) ** 2)
        x[top] *= (1 + relief / radius)[:, None]
        set_nodal(f, 'coordinate', x)

    # With a small imposed boundary speed, the diffusion-induced speed sets the
    # quasi-static timestep on the new mesh.
    cfg['control'].update(fixed_dt='0', has_moving_mesh='yes', surface_process_option='1',
                          surface_diffusivity='5', dt_fraction='0.5', inertial_scaling='1e4')
    cfg['sim'].update(max_steps='3', is_restarting='yes', restarting_from_modelname='seed',
                      restarting_from_frame='0')
    if not ran(what + ' continuous', run(tmp, 'full', cfg, program)):
        return
    rows = scan_frames(str(tmp / 'full'))
    middle = next(r['frame'] for r in rows if r['steps'] == 2)
    remeshed = any(r['frame'] > middle and r['steps'] == 2 for r in rows)
    expect(what + ' exercises a remesh', remeshed)
    if not remeshed:
        return
    cfg['sim'].update(restarting_from_modelname='full', restarting_from_frame=str(middle))
    if not ran(what, run(tmp, 'resumed', cfg, program)):
        return

    frame = next(r['frame'] for r in rows if r['steps'] == 3)
    for kind in ('save', 'chkpt'):
        before, after = (fields(tmp / f'{name}.{kind}.{frame:06d}') for name in ('full', 'resumed'))
        different = sorted(k for k in before.keys() | after.keys()
                           if k.split('/')[-1] != 'walltime_sec' and before.get(k) != after.get(k))
        expect(what + ' matches the next ' + kind + ' bit for bit', not different,
               'first differing dataset ' + different[0] if different else '')


for program, option, want in ((exe, '--exe', 2), (exe3d, '--exe3d', 3)):
    if program:
        built = build_ndims(program)
        expect('%s is a %dD build' % (option, want), built == want, 'it is %dD' % built)
if failures:
    sys.exit('%d check(s) failed' % len(failures))

tmp = Path(a.keep).resolve() if a.keep else Path(tempfile.mkdtemp(prefix='sph-check-'))
tmp.mkdir(parents=True, exist_ok=True)
try:
    check_seam(tmp)
    check_serpentinization_grid_cut(tmp / 'serp-grid-cut')
    check_weak_zone(tmp)
    check_restart(tmp)
    check_round_spans(tmp)
    check_shape_limits(tmp)
    check_elastic(tmp)
    check_free_slip(tmp)
    check_free_slip_support(tmp)
    check_output(tmp)
    check_net_rotation(tmp)
    check_pt(tmp)
    check_option13(tmp)
    check_option13_taper(tmp)
    check_bottom_temperature(tmp)
    check_restarted_bottom_temperature(tmp / 'bottom-restart')
    check_remesh_heat_capacity(tmp / 'capacity')
    check_external_temperature(tmp)
    check_remesh_pressure(tmp)
    check_remesh_traction(tmp)
    check_surface_budget(tmp, 2)
    check_wall_remesh(tmp / 'planar-wall-2d', 2)
    check_diffusion_remesh_restart(tmp / 'diffusion-remesh-restart-2d', 2)
    check_sector_diffusion(tmp)
    check_sector_diffusion_restart(tmp / 'sector-diffusion-restart')
    check_steep_sector_diffusion(tmp / 'sector-diffusion-steep')
    check_advected_sector_diffusion(tmp / 'sector-diffusion-advected')
    check_held_surface_diffusion(tmp / 'held-surface-2d', 2)
    check_surface_relief_remesh(tmp / 'held-relief-2d', 2)
    check_surface_relief_remesh(tmp / 'dry-relief-2d', 2, diffuse=False)
    check_unused_surface_diffusivity(tmp / 'unused-diffusivity-2d', 2)
    check_coarse_arcs(tmp)
    check_prem_depth(tmp / 'prem')
    check_held_spheres(tmp)
    if exe3d:
        check_held_surface_diffusion(tmp / 'held-surface-3d', 3)
        check_surface_relief_remesh(tmp / 'held-relief-3d', 3)
        check_surface_relief_remesh(tmp / 'held-relief-lonlat', 3, lonlat=True)
        check_surface_relief_remesh(tmp / 'free-relief-lonlat', 3, lonlat=True, top_bc=0)
        check_surface_relief_remesh(tmp / 'dry-free-relief-lonlat', 3, lonlat=True,
                                    top_bc=0, diffuse=False)
        check_unused_surface_diffusivity(tmp / 'unused-diffusivity-3d', 3)
        check_surface_budget(tmp, 3)
        check_planar_chunk(tmp)
        check_wall_remesh(tmp / 'planar-wall-3d', 3)
        check_wall_remesh(tmp / 'planar-wall-cut-3d', 3, shear=-0.08)
        check_wall_remesh(tmp / 'relief-wall-cut-3d', 3, shear=-0.08, bump=True)
        check_wall_remesh(tmp / 'held-wall-cut-3d', 3, shear=-0.24, held=True)
        check_wall_remesh(tmp / 'held-corner-cut-3d', 3, shear=-0.36, held=True, cross_shear=-0.36)
        check_wall_remesh(tmp / 'released-corner-cut-3d', 3, shear=-0.36, held=True,
                          cross_shear=-0.36, release_time=1500)
        check_lonlat_bottom_restore(tmp / 'latlon-bottom-restore')
        check_diffusion_remesh_restart(tmp / 'diffusion-remesh-restart-3d', 3)
        check_chunk(tmp)
        check_chunk13(tmp)
        check_chunk_walls(tmp)
        check_meridian_damping(tmp / 'meridian')
        check_chunk_diffusion(tmp)
        check_advected_chunk_diffusion(tmp / 'chunk-diffusion-advected')
        check_wide_chunk(tmp)
        check_shell(tmp)
finally:
    if not a.keep:
        shutil.rmtree(tmp)

if failures:
    sys.exit('%d check(s) failed' % len(failures))
