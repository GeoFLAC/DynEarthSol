#!/usr/bin/env python3
"""Check DES initial conditions from a Geodynamic World Builder world against GWB itself.

    check_gwb.py --exe ../../dynearthsol2d --ndims 2 --gwb-dat GWB_DAT [--world WB] gwb/gwb-2d.cfg
    check_gwb.py --exe ../../dynearthsol2d --ndims 2 --unsupported gwb/gwb-2d.cfg

--world takes a world beside the cfg in place of its gwb_filename.

The first form runs the cfg for 0 steps (temperature_option, mattype_option and
weakzone_option 936) and compares its frame 0 with gwb-dat, GWB's point-query
application, at the same points:
  - every node temperature, to gwb-dat's 6 printed digits;
  - every marker's mattype with the composition gwb-dat gives it (composition i
    is mattype i; each marker must have one of at least 0.5);
  - plastic strain: weakzone_plstrain exactly in the elements whose centroid
    gwb-dat tags as a "fault" feature, 0 elsewhere.
It runs again with ic.gwb_fault_is_gaussian and weakzone_standard_deviation a
quarter of the first fault's thickness: the same elements are weak, with values in (0,
weakzone_plstrain] that vary across the fault.
GWB's tag numbering: gwb.cxx finds the faults by copying GWB's rule (a
feature's tag is its "tag" or, if empty, its model name; the distinct tags are
numbered in order of first appearance), and so does fault_tags() here, so the
checks above cannot see a change to that rule. A small world of boxes and
vertical faults checks the numbers gwb-dat gives against values written below,
and that DES makes weak the elements of every feature whose tag is a fault's;
with ic.gwb_fault_is_gaussian, each such element must hold weakzone_plstrain *
exp(-d^2 / (2 sigma^2)), d the Euclidean distance from its centroid to the
nearest fault surface, computed here from the faults' geometry.
It then checks that a world without a fault (exit 12), a world leaving a marker
without a material (exit 12), a missing world (exit 20) and a restart with
is_restarting_weakzone (exit 11) stop the run, as do two faults of one name with
ic.gwb_fault_is_gaussian (exit 12) and, in a 2D sector, a spherical world in a sector
wider than 180 degrees (exit 11); and that a spherical world along an oblique cross
section gives every node of a sector of exactly 180 degrees its temperature.
--unsupported checks that a build without usegwb=1 refuses option 936 (exit 31).

gwb-dat is queried in 3D, at (x, 0, z) for a 2D model, whose world must then
have the cross section [[0,0],[L,0]]: before GWB PR #949 its 2D output prints
the compositions one column off.

In a 2D sector (mesh.geometry_option 1) the points are placed as gwb.cxx places
them: a cartesian world is laid over the arc, x being the distance along the top
surface from angle_min and z the elevation; in a spherical world a point is at
its angle from angle_min along the cross section, at its radius, and gwb-dat
takes its Cartesian coordinates.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', '..', '..'))
from des_test_utils import build_ndims, run_des
from Dynearthsol import Dynearthsol

ap = argparse.ArgumentParser()
ap.add_argument('cfg')
ap.add_argument('--exe', required=True)
ap.add_argument('--ndims', type=int, choices=(2, 3), required=True,
                help="the dimension of --exe, checked against its build and its output")
ap.add_argument('--gwb-dat')
ap.add_argument('--unsupported', action='store_true')
ap.add_argument('--world', help="a world beside the cfg in place of its gwb_filename")
a = ap.parse_args()
exe = os.path.abspath(a.exe)
with open(a.cfg) as f:
    cfg_text = f.read()


def key(name):
    m = re.search(r'^\s*%s\s*=\s*(\S+)' % re.escape(name), cfg_text, re.M)
    return m.group(1) if m else None


ndims = a.ndims
world = os.path.join(os.path.dirname(os.path.abspath(a.cfg)), a.world or key('gwb_filename'))
zlength = float(key('zlength'))
sector = key('geometry_option') == '1'   # a 2D sector or a 3D chunk
if sector:
    radius = float(key('outer_radius'))
    if ndims == 2:
        angle_min, angle_max = np.radians(float(key('angle_min'))), np.radians(float(key('angle_max')))
nmat = int(key('num_materials'))
plstrain = float(key('weakzone_plstrain'))
failures = []


def run(tmp, world_path, weakzone_option=None, extra='', settings=None):
    """Run the cfg for 0 steps in tmp with gwb_filename = world_path, the values of settings
    for its keys (each of which the cfg must set), and extra appended; return the exit code."""
    text = re.sub(r'^(\s*gwb_filename\s*=).*$', r'\1 ' + world_path, cfg_text, flags=re.M)
    for k, v in (settings or {}).items():
        text, found = re.subn(r'^(\s*%s\s*=).*$' % re.escape(k), r'\g<1> %s' % v, text, flags=re.M)
        if not found:
            raise KeyError('%s sets no %s' % (a.cfg, k))
    text = re.sub(r'^\s*max_time_in_yr\s*=.*$', 'max_steps = 0', text, flags=re.M)
    if weakzone_option is not None:
        text = re.sub(r'^(\s*weakzone_option\s*=).*$', r'\g<1> %d' % weakzone_option, text, flags=re.M)
    return run_des(exe, tmp, 'run', text + extra, timeout=600, check=False).returncode


def expect(what, ok, detail=''):
    print('%s %s%s' % ('PASS' if ok else 'FAIL', what, (': ' + detail) if detail else ''))
    if not ok:
        failures.append(what)


def flat(points, angles=None):
    """(x, z) of DES points (n x 2) as a box has them: in a sector, the angle from angle_min (in
    radians) and the elevation. angles: the sector's (angle_min, angle_max) if not the cfg's."""
    if not sector:
        return points[:, 0], points[:, 1]
    a0, a1 = angles or (angle_min, angle_max)
    mid = 0.5 * (a0 + a1)
    ang = np.arctan2(points[:, 0], points[:, 1]) - mid
    ang = ang - 2 * np.pi * np.round(ang / (2 * np.pi)) + 0.5 * (a1 - a0)
    z = np.hypot(points[:, 0], points[:, 1]) - radius
    z[np.abs(z) < 1e-12 * radius] = 0   # on the top arc, as gwb.cxx takes it
    return ang, z


def gwb_query(points, ncomp, world_path=None, angles=None):
    """gwb-dat temperature, compositions 0..ncomp-1 and tag at DES points (n x ndims), in the
    test's world or world_path; angles as for flat()."""
    wj = read_json(world_path or world)
    with tempfile.NamedTemporaryFile('w', suffix='.dat', delete=False) as f:
        f.write('# dim = 3\n# compositions = %d\n' % ncomp)
        if not sector:
            y = points[:, 1] if ndims == 3 else np.zeros(len(points))
            z = points[:, ndims - 1]
            q = np.column_stack([points[:, 0], y, zlength + z, -z])
        elif ndims == 3:   # a 3D chunk's points as they are, in a spherical world
            z = np.linalg.norm(points, axis=1) - radius
            z[np.abs(z) < 1e-12 * radius] = 0   # on the top surface, as gwb.cxx takes it
            q = np.column_stack([points, -z])
        elif wj['coordinate system']['model'] == 'spherical':
            ang, z = flat(points, angles)
            r = radius + z
            cs = np.radians(np.array(wj['cross section'], float))
            d = (cs[1] - cs[0]) / np.linalg.norm(cs[1] - cs[0])
            lon, lat = cs[0][0] + ang * d[0], cs[0][1] + ang * d[1]
            q = np.column_stack([r * np.cos(lat) * np.cos(lon), r * np.cos(lat) * np.sin(lon),
                                 r * np.sin(lat), -z])
        else:
            ang, z = flat(points)
            q = np.column_stack([radius * ang, np.zeros(len(points)), zlength + z, -z])
        np.savetxt(f, q, fmt='%.17g')
        name = f.name
    out = subprocess.run([a.gwb_dat, world_path or world, name], capture_output=True, text=True,
                         check=True).stdout
    os.unlink(name)
    v = np.array([l.split() for l in out.splitlines() if l and not l.startswith('#')], float)
    # columns: x y z d T vx vy vz c0 .. c(ncomp-1) tag
    return v[:, 4], v[:, 8:8 + ncomp], v[:, 8 + ncomp].astype(int)


def read_json(path):
    with open(path) as f:
        return json.load(f)


def write_json(obj, path):
    with open(path, 'w') as f:
        json.dump(obj, f)


def fault_tags(world_json):
    """GWB tag indices of the fault features, as gwb.cxx derives them."""
    tags, faults = [], set()
    for feat in world_json['features']:
        tag = feat.get('tag') or feat['model']
        if tag not in tags:
            tags.append(tag)
        if feat['model'] == 'fault':
            faults.add(tags.index(tag))
    return faults


def tag_canary_world():
    """Features at fixed places in the test's domain, with the tag index GWB must give each, the
    canary of GWB's tag numbering. Returns the world, a DES point inside each feature, the
    features' names and tag indices, and the faults' surfaces as (x, depth of the bottom edge):
    vertical planes x = const. from the surface down, along all y."""
    L = radius * (angle_max - angle_min) if sector else float(key('xlength'))
    H = zlength
    Y = 1e7   # far past the domain along y
    box = lambda x0, x1: [[x0, -Y], [x0, Y], [x1, Y], [x1, -Y]]
    filled = {'temperature models': [{'model': 'uniform', 'temperature': 1573}],
              'composition models': [{'model': 'uniform', 'compositions': [nmat - 1]}]}
    vertical_fault = lambda name, x: {
        'model': 'fault', 'name': name, 'min depth': 0, 'max depth': H / 2,
        'coordinates': [[x, -Y], [x, Y]], 'dip point': [0, 0],
        'segments': [{'length': H / 2, 'thickness': [20e3], 'angle': [90]}]}
    features = [
        (dict(model='mantle layer', name='mantle', **{'max depth': 2 * H}, coordinates=box(-L, 2 * L),
              **filled), (L / 2, 0.9 * H), 0),          # no tag: its model name, first
        (dict(model='continental plate', name='plate', tag='crust', **{'max depth': H / 2},
              coordinates=box(-L, L / 4), **filled), (L / 8, H / 4), 1),
        (vertical_fault('fault', L / 2), (L / 2, H / 4), 2),
        (dict(model='oceanic plate', name='ocean', **{'max depth': H / 2}, coordinates=box(3 * L / 4, 2 * L),
              **filled), (7 * L / 8, H / 4), 3),
        (dict(vertical_fault('fault 2', 3 * L / 8), tag='crust'), (3 * L / 8, H / 4), 1),   # shares 'crust'
    ]
    world = {'version': '1.2', 'coordinate system': {'model': 'cartesian'},
             'surface temperature': 273, 'potential mantle temperature': 1573,
             'features': [f for f, _, _ in features]}
    if ndims == 2:
        world['cross section'] = [[0, 0], [L, 0]]
    points = []
    for _, (x, depth), _ in features:
        if sector:   # the DES point at distance x along the top surface, at that depth
            ang = angle_min + x / radius
            points.append([(radius - depth) * np.sin(ang), (radius - depth) * np.cos(ang)])
        else:
            points.append([x, float(key('ylength')) / 2, -depth] if ndims == 3 else [x, -depth])
    faults = [(f['coordinates'][0][0], f['max depth']) for f, _, _ in features if f['model'] == 'fault']
    return (world, np.array(points), [f['name'] for f, _, _ in features], [t for _, _, t in features],
            faults)


built = build_ndims(exe)
expect('--exe is a %dD build, as --ndims says' % ndims, built == ndims, 'it is %dD' % built)
if built != ndims:
    sys.exit('%d check(s) failed' % len(failures))

tmp = tempfile.mkdtemp(prefix='gwb-check-')
try:
    if a.unsupported:
        code = run(tmp, world)
        expect('a build without usegwb=1 refuses option 936 (exit 31)', code == 31, 'exit %d' % code)
    else:
        wj = read_json(world)
        if ndims == 2:
            expect('2D world cross section is [[0,0],[L,0]]',
                   wj['cross section'][0] == [0, 0] and wj['cross section'][1][1] == 0)
        code = run(tmp, world)
        expect('DES runs with option 936', code == 0, 'exit %d' % code)
        if code == 0:
            d = Dynearthsol(os.path.join(tmp, key('modelname')))
            expect('the run is %dD, as --ndims says' % ndims, d.ndims == ndims,
                   'its output is %dD' % d.ndims)
            if d.ndims != ndims:
                sys.exit('%d check(s) failed' % len(failures))
            xyz = d.read_field(0, 'coordinate')
            T = d.read_field(0, 'temperature')
            Tg, _, _ = gwb_query(xyz, nmat)
            err = np.abs(T - Tg) / np.abs(Tg)
            expect('node temperatures match gwb-dat (%d nodes)' % len(T), err.max() < 1e-5,
                   'max relative difference %.2g' % err.max())

            mk = d.read_markers(0, 'markerset')
            mt = mk['markerset.mattype']
            _, comp, _ = gwb_query(mk['markerset.coord'], nmat)
            expect('every marker has a GWB composition of at least 0.5 (%d markers)' % len(mt),
                   (comp.max(axis=1) >= 0.5).all())
            bad = (mt != comp.argmax(axis=1)).sum()
            expect('marker mattypes match gwb-dat', bad == 0,
                   '%d of %d differ; counts %s' % (bad, len(mt), np.bincount(mt).tolist()))

            conn = d.read_field(0, 'connectivity')
            pls = d.read_field(0, 'plastic strain')
            _, _, tag = gwb_query(xyz[conn].mean(axis=1), nmat)
            want = np.where(np.isin(tag, list(fault_tags(wj))), plstrain, 0.0)
            nweak = int((want > 0).sum())
            bad = int((pls != want).sum())
            expect('weak zone = elements in GWB faults (%d of %d)' % (nweak, len(pls)),
                   nweak > 0 and bad == 0, '%d elements differ' % bad)

        fault = [f for f in wj['features'] if f['model'] == 'fault'][0]
        sigma = fault['segments'][0]['thickness'][0] / 4
        gauss = '\n[ic]\ngwb_fault_is_gaussian = yes\nweakzone_standard_deviation = %g\n' % sigma
        code = run(tmp, world, extra=gauss)
        expect('DES runs with gwb_fault_is_gaussian, weakzone_standard_deviation = %g' % sigma, code == 0, 'exit %d' % code)
        if code == 0:
            d = Dynearthsol(os.path.join(tmp, key('modelname')))
            xyz = d.read_field(0, 'coordinate')
            conn = d.read_field(0, 'connectivity')
            pls = d.read_field(0, 'plastic strain')
            _, _, tag = gwb_query(xyz[conn].mean(axis=1), nmat)
            infault = np.isin(tag, list(fault_tags(wj)))
            w = pls[infault]
            expect('Gaussian weak zone: the elements in GWB faults, values in (0, %g] (%d elements)'
                   % (plstrain, infault.sum()),
                   infault.any() and (pls[~infault] == 0).all() and (w > 0).all() and (w <= plstrain).all()
                   and w.min() < 0.5 * w.max(),
                   'values %.3g..%.3g' % (w.min(), w.max()) if infault.any() else 'none')

        # GWB's tag numbering, against values written in tag_canary_world(): a cartesian
        # world, which a 3D chunk does not take
        canary = None
        if sector and ndims == 3:
            print('SKIP the tag canary: a 3D chunk takes a spherical world only')
        else:
            canary, points, names, want_tags, canary_faults = tag_canary_world()
        if canary is not None:
            write_json(canary, os.path.join(tmp, 'canary.wb'))
            _, _, got = gwb_query(points, nmat, os.path.join(tmp, 'canary.wb'))
            expect("GWB numbers the tags as gwb.cxx assumes (a tag is its model name if empty; distinct "
                   "tags in order of first appearance)", list(got) == want_tags,
                   ', '.join("%s: %d (want %d)" % (n, g, w) for n, g, w in zip(names, got, want_tags) if g != w))
            code = run(tmp, os.path.join(tmp, 'canary.wb'))
            expect('DES runs on the tag canary world', code == 0, 'exit %d' % code)
            if code == 0:
                d = Dynearthsol(os.path.join(tmp, key('modelname')))
                xyz = d.read_field(0, 'coordinate')
                conn = d.read_field(0, 'connectivity')
                pls = d.read_field(0, 'plastic strain')
                _, _, tag = gwb_query(xyz[conn].mean(axis=1), nmat, os.path.join(tmp, 'canary.wb'))
                # the fault tags, written out: 2 ('fault') and 1 ('crust', shared by 'fault 2' and 'plate')
                want = np.where(np.isin(tag, [1, 2]), plstrain, 0.0)
                count = [int((tag == t).sum()) for t in range(4)]
                bad = int((pls != want).sum())
                expect('weak zone of the canary: the elements of tags 1 (plate, fault 2) and 2 (fault); '
                       'elements by tag %s' % count,
                       bad == 0 and count[1] > 0 and count[2] > 0, '%d elements differ' % bad)

            sigma = 5e3   # a quarter of the canary faults' 20 km thickness
            code = run(tmp, os.path.join(tmp, 'canary.wb'),
                       extra='\n[ic]\ngwb_fault_is_gaussian = yes\nweakzone_standard_deviation = %g\n' % sigma)
            expect('DES runs on the canary with gwb_fault_is_gaussian', code == 0, 'exit %d' % code)
            if code == 0:
                d = Dynearthsol(os.path.join(tmp, key('modelname')))
                xyz = d.read_field(0, 'coordinate')
                cen = xyz[d.read_field(0, 'connectivity')].mean(axis=1)
                pls = d.read_field(0, 'plastic strain')
                _, _, tag = gwb_query(cen, nmat, os.path.join(tmp, 'canary.wb'))
                if sector:   # the world's map laid over the arc
                    ang, z = flat(cen)
                    xc, depth = radius * ang, -z
                else:
                    xc, depth = cen[:, 0], -cen[:, ndims - 1]
                # Euclidean distance from each centroid to the nearest point of each fault surface
                weight = np.zeros(len(cen))
                for xf, bottom in canary_faults:
                    dist = np.hypot(xc - xf, np.maximum(depth - bottom, 0))
                    weight = np.maximum(weight, np.exp(-dist**2 / (2 * sigma**2)))
                want = np.where(np.isin(tag, [1, 2]), plstrain * weight, 0.0)
                err = np.abs(pls - want)
                infault = np.isin(tag, [2])
                expect('Gaussian weak zone of the canary: weakzone_plstrain * exp(-d^2 / 2 sigma^2), d the '
                       'distance to the nearest fault surface (fault elements: %.3g..%.3g)'
                       % (pls[infault].min(), pls[infault].max()),
                       err.max() < 1e-6 * plstrain and pls[infault].min() < 0.5 * pls[infault].max(),
                       'max difference %.3g' % err.max())

        # error cases, each a world written next to the run
        nofault = dict(wj, features=[f for f in wj['features'] if f['model'] != 'fault'])
        write_json(nofault, os.path.join(tmp, 'nofault.wb'))
        code = run(tmp, os.path.join(tmp, 'nofault.wb'))
        expect('a world without a fault stops with weakzone_option 936 (exit 12)', code == 12, 'exit %d' % code)

        nomat = dict(nofault, features=[dict(f, **{'composition models': []}) for f in nofault['features']])
        write_json(nomat, os.path.join(tmp, 'nomat.wb'))
        code = run(tmp, os.path.join(tmp, 'nomat.wb'), weakzone_option=0)
        expect('a world leaving markers without a material stops (exit 12)', code == 12, 'exit %d' % code)

        twice = dict(wj, features=wj['features'] + [fault])
        write_json(twice, os.path.join(tmp, 'twice.wb'))
        code = run(tmp, os.path.join(tmp, 'twice.wb'), extra=gauss)
        expect('two faults of one name stop a Gaussian weak zone (exit 12)', code == 12, 'exit %d' % code)

        code = run(tmp, os.path.join(tmp, 'missing.wb'))
        expect('a missing world stops (exit 20)', code == 20, 'exit %d' % code)

        if sector and ndims == 2 and wj.get('coordinate system', {}).get('model') == 'spherical':
            # coarse, so that a build which does not stop it meshes the wide sector quickly
            code = run(tmp, world, settings={'angle_min': 0, 'angle_max': 230, 'resolution': 100e3})
            expect('a spherical world stops in a sector wider than 180 degrees (exit 11)',
                   code == 11, 'exit %d' % code)

            # Exactly 180 degrees along an oblique cross section: the far wall's angle, rounded
            # past 180, must not fold back behind the start. One 900 K plate covers the section,
            # which runs to latitude +18; folded, the far wall would sit at -18, outside it.
            oblique = dict(wj, **{'cross section': [[-160, 0], [-60, 10]], 'features': [{
                'model': 'continental plate', 'name': 'plate', 'max depth': 1e6,
                'coordinates': [[-170, -10], [30, -10], [30, 25], [-170, 25]],
                'temperature models': [{'model': 'uniform', 'temperature': 900}],
                'composition models': [{'model': 'uniform', 'compositions': [0]}]}]})
            oblique_path = os.path.join(tmp, 'oblique.wb')
            write_json(oblique, oblique_path)
            code = run(tmp, oblique_path, weakzone_option=0,
                       settings={'angle_min': -60, 'angle_max': 120, 'resolution': 250e3})
            expect('DES runs on an oblique spherical world over exactly 180 degrees', code == 0,
                   'exit %d' % code)
            if code == 0:
                d = Dynearthsol(os.path.join(tmp, key('modelname')))
                xyz = d.read_field(0, 'coordinate')
                T = d.read_field(0, 'temperature')
                Tg, _, _ = gwb_query(xyz, 0, oblique_path, (np.radians(-60), np.radians(120)))
                err = np.abs(T - Tg) / np.abs(Tg)
                expect('every node of the 180 degree oblique section has the world\'s temperature',
                       err.max() < 1e-6, 'max rel. error %.3g' % err.max())

        code = run(tmp, world, extra='\n[sim]\nis_restarting = yes\nrestarting_from_modelname = %s\n'
                   'restarting_from_frame = 0\n[ic]\nis_restarting_weakzone = yes\n' % key('modelname'))
        expect('a restart re-seeding the weak zone with weakzone_option 936 stops (exit 11)',
               code == 11, 'exit %d' % code)
finally:
    shutil.rmtree(tmp)

if failures:
    sys.exit('%d check(s) failed' % len(failures))
