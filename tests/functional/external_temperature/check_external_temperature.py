#!/usr/bin/env python3
"""Check ic.temperature_option 91, which interpolates a temperature given on another mesh.

A field linear in the coordinates comes back at every node of a box, whatever the order of the
nodes of an input element, and a missing, malformed or mismatched input stops the run with its
exit code. Use --exe for 2D, --exe3d for 3D, or both.

Usage: check_external_temperature.py [--exe ../../dynearthsol2d] [--exe3d ../../dynearthsol3d]
"""
import argparse
import itertools
import re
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

EXIT_CONFIG_DATA = 12
EXIT_IO_OPEN = 20
LENGTH, DEPTH = 100e3, 50e3   # the box is LENGTH wide (and long) and DEPTH deep
BOX = f"""
[sim]
max_steps = 1
output_step_interval = 1
has_marker_output = no
[mesh]
meshing_option = 1
xlength = {LENGTH}
ylength = {LENGTH}
zlength = {DEPTH}
resolution = 20e3
quality_check_step_interval = 1
min_quality = 0.05
remeshing_option = 0
[control]
gravity = 0
fixed_dt = 1000
damping_option = 0
has_moving_mesh = no
surface_process_option = 0
[bc]
vbc_x0 = 1
vbc_val_x0 = 0
vbc_x1 = 1
vbc_val_x1 = 0
vbc_z0 = 3
vbc_val_z0 = 0
has_winkler_foundation = no
has_water_loading = no
surface_temperature = 400
mantle_temperature = 400
[ic]
weakzone_option = 0
[mat]
rheology_type = elastic
"""
failures = []


def expect(what, ok, detail=''):
    print('%s %s%s' % ('PASS' if ok else 'FAIL', what, (': ' + detail) if detail else ''), flush=True)
    if not ok:
        failures.append(what)


def run(folder, name, program, ic, sim=None, *, mesh=None, control=None):
    """Runs the box as model name with the given [ic] keys and [sim] keys."""
    cfg = read_config()
    cfg.read_string(BOX)
    cfg['sim']['modelname'] = name
    cfg['sim'].update(sim or {})
    cfg['mesh'].update(mesh or {})
    cfg['control'].update(control or {})
    cfg['ic'].update(ic)
    return run_des(program, folder, name, cfg, check=False)


def external(folder, name, points, temperatures, elements):
    """Writes an input mesh and its temperatures in node order; the [ic] keys that read them."""
    (folder / (name + '.nodes')).write_text(
        ''.join(' '.join('%.17g' % v for v in p) + '\n' for p in points))
    (folder / (name + '.T')).write_text(''.join('%.17g\n' % t for t in temperatures))
    (folder / (name + '.conn')).write_text(''.join(' '.join(map(str, e)) + '\n' for e in elements))
    return {'temperature_option': '91', 'Temp_filename': name + '.T',
            'Nodes_filename': name + '.nodes', 'Connectivity_filename': name + '.conn'}


def expect_field(what, folder, name, result, field):
    """Frame 0 of a run carries field at its nodes; its coordinates, or None if the run failed."""
    if result.returncode != 0:
        expect(what, False, 'exit %d' % result.returncode)
        return None
    d = Dynearthsol(str(folder / name))
    x = d.read_field(0, 'coordinate')
    error = np.abs(d.read_field(0, 'temperature') - field(x)).max()
    expect(what, error < 1e-6, 'largest difference %.3g K' % error)
    return x


def expect_own_temperature(what, folder, name, program, points, node):
    """points[0] is the run's node number node: it gets its own 1000 K, not the 1400 K of the other
    points, in every order of the element's nodes."""
    wrong = []
    for order in itertools.permutations(range(len(points))):
        ic = external(folder, name, points, [1000] + [1400] * (len(points) - 1), [order])
        r = run(folder, name, program, ic)
        t = (Dynearthsol(str(folder / name)).read_field(0, 'temperature')[node]
             if r.returncode == 0 else None)
        if t is None or not abs(t - 1000) <= 1e-6:
            wrong.append('%s: %s' % (order, 'exit %d' % r.returncode if t is None else '%.6g K' % t))
    expect(what, not wrong, '; '.join(wrong) or 'all 1000 K')


def inner_node(x):
    """The number of the node nearest the middle of the box."""
    middle = [LENGTH / 2] * (x.shape[1] - 1) + [-DEPTH / 2]
    return int(np.argmin(np.linalg.norm(x - middle, axis=1)))


def check_2d(folder, exe):
    field = lambda x: 1000 + 1e-4 * x[:, 0] + 2e-4 * x[:, 1]
    # a grid of triangles 1 km past the box on every side
    nx, nz = 12, 7
    z, x = np.meshgrid(np.linspace(-DEPTH - 1e3, 1e3, nz), np.linspace(-1e3, LENGTH + 1e3, nx),
                       indexing='ij')
    points = np.column_stack([x.ravel(), z.ravel()])
    triangles = []
    for i in range(nz - 1):
        for j in range(nx - 1):
            n = i * nx + j
            triangles += [(n, n + 1, n + 1 + nx), (n, n + 1 + nx, n + nx)]
    ic = external(folder, 'grid', points, field(points), triangles)
    xz = expect_field('a field linear in x and z comes back', folder, 'grid',
                      run(folder, 'grid', exe, ic), field)
    if xz is None:
        return

    # One component covers the whole box, but all its nodes are farther away
    # than those of a separate component above the box.
    covering = np.array([[-1e6, 1e3], [1e6, 1e3], [0, -1e6],
                         [48e3, 1200], [52e3, 1200], [50e3, 1500]])
    separated = external(folder, 'separated', covering, field(covering), [(0, 1, 2), (3, 4, 5)])
    expect_field('a nearer disconnected component does not hide the containing element',
                 folder, 'separated', run(folder, 'separated', exe, separated), field)

    # A source mesh over part of the box: a node past its right side takes the
    # temperature of its nearest source node, and the warning counts those nodes
    # and gives the largest distance to that node.
    right = .53 * LENGTH
    part = np.array([[-1e3, 1e3], [right, 1e3], [right, -DEPTH - 1e3], [-1e3, -DEPTH - 1e3]])
    r = run(folder, 'part', exe, external(folder, 'part', part, field(part), [(0, 1, 2), (0, 2, 3)]))
    if r.returncode != 0:
        expect('nodes outside a partial source mesh take their nearest node', False,
               'exit %d' % r.returncode)
    else:
        x = Dynearthsol(str(folder / 'part')).read_field(0, 'coordinate')
        t = Dynearthsol(str(folder / 'part')).read_field(0, 'temperature')
        out = x[:, 0] > right
        distance = np.linalg.norm(x[:, None, :] - part[None, :, :], axis=2)
        expected = np.where(out, field(part)[np.argmin(distance, axis=1)], field(x))
        error = np.abs(t - expected).max()
        expect('nodes outside a partial source mesh take their nearest node', error < 1e-6,
               'largest difference %.3g K' % error)
        found = re.search(r'at (\d+) node\(s\) outside the source mesh, at most (\S+) m from it',
                          r.stdout)
        farthest = distance.min(axis=1)[out].max()
        expect('the warning gives the number of outside nodes and their largest distance',
               found is not None and int(found.group(1)) == out.sum()
               and abs(float(found.group(2)) - farthest) <= 1e-5 * farthest,
               found.group(0) if found else 'no warning')

    length = 4e-8
    square = length * np.array([[0, -1], [1, -1], [1, 0], [0, 0]])
    tiny_field = lambda x: 1000 + (100 * x[:, 0] + 30 * x[:, 1]) / length
    tiny = external(folder, 'tiny', square, tiny_field(square), [(0, 1, 2), (0, 2, 3)])
    r = run(folder, 'tiny', exe, tiny,
            mesh=dict(meshing_elem_shape='1', xlength=str(length), zlength=str(length),
                      resolution=str(length / 4)),
            control=dict(fixed_dt='1e-16', has_thermal_diffusion='false'))
    expect_field('distinct points on a small mesh are still interpolated', folder, 'tiny', r, tiny_field)

    # comments, blank lines and CRLF line ends are skipped
    rows = (folder / 'grid.T').read_text().splitlines()
    (folder / 'crlf.T').write_bytes(
        '\r\n'.join(['# temperatures in node order', ' \t', ''] + rows + ['']).encode())
    expect_field('comments, blank lines and CRLF line ends give the same field', folder, 'crlf',
                 run(folder, 'crlf', exe, {**ic, 'Temp_filename': 'crlf.T'}), field)

    coordinates = (folder / 'grid.nodes').read_text().splitlines()
    elements = (folder / 'grid.conn').read_text().splitlines()
    lone = '%.17g %.17g' % tuple(xz[inner_node(xz)] + 1)
    for name, text in (('short.T', rows[:-1]), ('long.T', rows + ['1000']),
                       ('pairs.T', ['%s %s' % r for r in zip(coordinates, rows)]),
                       ('word.T', ['T'] + rows[1:]), ('lone.T', rows + ['1000']),
                       ('lone.nodes', coordinates + [lone]),
                       ('xyz.nodes', [coordinates[0] + ' 0'] + coordinates[1:]),
                       ('empty.nodes', ['# no nodes']), ('empty.conn', ['# no elements']),
                       ('one-based.conn', [' '.join(str(int(n) + 1) for n in e.split())
                                           for e in elements])):
        (folder / name).write_text(''.join(t + '\n' for t in text))
    for what, files, code, message in (
            ('a missing temperature file', {'Temp_filename': 'none.T'}, EXIT_IO_OPEN,
             'cannot open ic.Temp_filename'),
            ('a missing node file', {'Nodes_filename': 'none.nodes'}, EXIT_IO_OPEN,
             'cannot open ic.Nodes_filename'),
            ('a missing connectivity file', {'Connectivity_filename': 'none.conn'}, EXIT_IO_OPEN,
             'cannot open ic.Connectivity_filename'),
            ('one temperature fewer than nodes', {'Temp_filename': 'short.T'}, EXIT_CONFIG_DATA,
             'temperatures for the'),
            ('one temperature more than nodes', {'Temp_filename': 'long.T'}, EXIT_CONFIG_DATA,
             'temperatures for the'),
            ('coordinates before each temperature', {'Temp_filename': 'pairs.T'}, EXIT_CONFIG_DATA,
             'is not one temperature'),
            ('a line that is not a number', {'Temp_filename': 'word.T'}, EXIT_CONFIG_DATA,
             'is not one temperature'),
            ('a node line with 3 coordinates', {'Nodes_filename': 'xyz.nodes'}, EXIT_CONFIG_DATA,
             'is not 2 coordinates'),
            ('a node file without nodes', {'Nodes_filename': 'empty.nodes'}, EXIT_CONFIG_DATA,
             'has no nodes'),
            ('a connectivity file without elements', {'Connectivity_filename': 'empty.conn'},
             EXIT_CONFIG_DATA, 'has no elements'),
            ('node numbers counted from 1', {'Connectivity_filename': 'one-based.conn'},
             EXIT_CONFIG_DATA, 'node numbers in [0, '),
            ('a node in no triangle', {'Temp_filename': 'lone.T', 'Nodes_filename': 'lone.nodes'},
             EXIT_CONFIG_DATA, 'is in no element')):
        r = run(folder, 'bad', exe, {**ic, **files})
        expect('%s exits %d naming it' % (what, code), r.returncode == code and message in r.stdout,
               'exit %d' % r.returncode)

    # a restart takes its temperatures from the checkpoint and reads no option 90 file; a restart
    # needs the markers in the checkpoint
    markers = {'has_marker_output': 'yes'}
    seed = run(folder, 'seed2d', exe, {'temperature_option': '0'}, markers)
    r = run(folder, 'restart90', exe, {'temperature_option': '90'},
            {**markers, 'is_restarting': 'yes', 'restarting_from_modelname': 'seed2d',
             'restarting_from_frame': '0'})
    expect('a restart with option 90 in its cfg runs', seed.returncode == 0 and r.returncode == 0,
           'exit %d, %d' % (seed.returncode, r.returncode))

    # one more triangle, on three nodes of a column, has no area
    flat = external(folder, 'flat', points, field(points), triangles + [(0, nx, 2 * nx)])
    r = run(folder, 'flat', exe, flat)
    expect('a triangle on a line exits %d naming it' % EXIT_CONFIG_DATA,
           r.returncode == EXIT_CONFIG_DATA and
           'element %d of ic.Connectivity_filename has no area' % len(triangles) in r.stdout,
           'exit %d' % r.returncode)

    # a triangle on a node of the run; and a thin one, whose area taken from its far node rounds
    # away
    i = inner_node(xz)
    # The quarter point of a small element at a large coordinate must interpolate,
    # even when the absolute products in the shape functions lose the element area.
    h = 2**-13
    points = xz[i] + h * np.array([[-.25, .25], [.75, .25], [-.25, -.75]])
    ic = external(folder, 'offset', points, [1000, 1400, 1400], [(0, 1, 2)])
    r = run(folder, 'offset', exe, ic)
    t = (Dynearthsol(str(folder / 'offset')).read_field(0, 'temperature')[i]
         if r.returncode == 0 else None)
    expect('a translated triangle interpolates its interior quarter point',
           t is not None and abs(t - 1200) <= 1e-6, f'{t} K')

    for what, offsets in (('a triangle', [[0, 0], [2**22, 0], [0, 2**22]]),
                          ('a thin triangle', [[0, 0], [2**22, 2**22], [2**-29, -2**-29]])):
        expect_own_temperature('%s gives a node its own temperature in all 6 orders' % what, folder,
                               'triangle', exe, xz[i] + np.array(offsets), i)


def check_3d(folder, exe):
    field = lambda x: 1000 + 1e-5 * (x[:, 0] - 2 * x[:, 1] + 3 * x[:, 2])
    corners = np.array([[-2e7, -2e7, -2e7], [6e7, -2e7, -2e7], [-2e7, 6e7, -2e7], [-2e7, -2e7, 6e7]])
    flat = corners.copy()
    flat[3] = [2e7, 2e7, -2e7]
    p, q = np.radians(30), np.radians(40)   # a plane off the axes: coplanar to rounding only
    turn = np.array([[np.cos(p), -np.sin(p), 0], [np.sin(p), np.cos(p), 0], [0, 0, 1]]) @ \
        np.array([[1, 0, 0], [0, np.cos(q), -np.sin(q)], [0, np.sin(q), np.cos(q)]])
    four = [(0, 1, 2, 4), (0, 1, 3, 4), (0, 2, 3, 4), (1, 2, 3, 4)]

    def far(s):
        # two tetrahedra out to 2^31 m around the box; node 4 is on the edge from node 0 to 1, s
        # from node 0 in x
        return np.array([2**17, 0, 0]) + np.array(
            [[0, 0, 0], [-2**26, -2**29, -2**29], [-2**26, 2**31, -2**29], [-2**26, -2**29, 2**31],
             [-s, -8 * s, -8 * s]])

    for k, (what, points, elements) in enumerate((
            ('one tetrahedron in order 0 1 2 3', corners, [(0, 1, 2, 3)]),
            ('one tetrahedron in order 1 0 2 3', corners, [(1, 0, 2, 3)]),
            ('four tetrahedra, one 0.1 mm thin', np.vstack([corners, [0, 0, -19999999.9999]]), four),
            ('four tetrahedra, one 10 um thin', np.vstack([corners, [0, 0, -19999999.99999]]), four),
            ('tetrahedra out to 2^31 m, nodes 1e-9 m apart, in order 0 2 4 3', far(2**-33),
             [(0, 2, 4, 3), (4, 1, 2, 3)]),
            ('tetrahedra out to 2^31 m, nodes 1e-9 m apart, in order 0 4 2 3', far(2**-33),
             [(0, 4, 2, 3), (4, 1, 2, 3)]),
            ('tetrahedra out to 2^31 m, nodes 1e-6 m apart, in order 0 2 4 3', far(2**-23),
             [(0, 2, 4, 3), (4, 1, 2, 3)]),
            ('tetrahedra out to 2^31 m, nodes 1e-6 m apart, in order 0 4 2 3', far(2**-23),
             [(0, 4, 2, 3), (4, 1, 2, 3)]))):
        name = 'tetrahedra%d' % k
        ic = external(folder, name, points, field(points), elements)
        expect_field('a linear field comes back from ' + what, folder, name,
                     run(folder, name, exe, ic), field)
    for what, points in (('a plane', flat), ('a turned plane', flat @ turn.T)):
        r = run(folder, 'plane', exe, external(folder, 'plane', points, field(points), [(0, 1, 2, 3)]))
        expect('a tetrahedron with its nodes on %s exits %d naming it' % (what, EXIT_CONFIG_DATA),
               r.returncode == EXIT_CONFIG_DATA and
               'element 0 of ic.Connectivity_filename has no volume' in r.stdout,
               'exit %d' % r.returncode)

    # the box's own tetrahedra, from a run without option 91
    if run(folder, 'seed', exe, {'temperature_option': '0'}).returncode != 0:
        expect('a run without option 91', False)
        return
    d = Dynearthsol(str(folder / 'seed'))
    x = d.read_field(0, 'coordinate')
    ic = external(folder, 'own', x, field(x), d.read_field(0, 'connectivity'))
    expect_field("a linear field comes back from the box's own tetrahedra", folder, 'own',
                 run(folder, 'own', exe, ic), field)

    # a thin tetrahedron, whose volume taken over long edges rounds away in some of the orders
    i = inner_node(x)
    expect_own_temperature('a thin tetrahedron gives a node its own temperature in all 24 orders',
                           folder, 'thin', exe, x[i] + np.array(
                               [[0, 0, 0], [2**30, 2**30, 0], [2**30, 0, 2**30], [0, 2**-24, 0]]), i)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--exe', help='a 2D build')
    ap.add_argument('--exe3d', help='a 3D build')
    a = ap.parse_args()
    if not (a.exe or a.exe3d):
        ap.error('supply --exe, --exe3d, or both')
    with tempfile.TemporaryDirectory() as tmp:
        if a.exe:
            check_2d(Path(tmp), Path(a.exe).resolve())
        if a.exe3d:
            check_3d(Path(tmp), Path(a.exe3d).resolve())
    print('%d failed' % len(failures))
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
