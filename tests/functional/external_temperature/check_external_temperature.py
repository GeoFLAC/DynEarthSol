#!/usr/bin/env python3
"""Check ic.temperature_option 91, which interpolates a temperature given at the nodes of another mesh.

A field linear in the coordinates comes back at every node of a box, whatever the order of the
nodes of an input element, and a missing, malformed or mismatched input stops the run with its
exit code. --exe3d adds the tetrahedra of a 3D box.

Usage: check_external_temperature.py --exe ../../dynearthsol2d [--exe3d ../../dynearthsol3d]
"""
import argparse
import itertools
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


def run(folder, name, program, ic):
    """Runs the box as model name with the given [ic] keys."""
    cfg = read_config()
    cfg.read_string(BOX)
    cfg['sim']['modelname'] = name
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

    # comments, blank lines and CRLF line ends are skipped
    rows = (folder / 'grid.T').read_text().splitlines()
    (folder / 'crlf.T').write_bytes(
        ('# temperatures in node order\n \t\n\n' + '\r\n'.join(rows) + '\r\n').encode())
    expect_field('comments, blank lines and CRLF line ends give the same field', folder, 'crlf',
                 run(folder, 'crlf', exe, {**ic, 'Temp_filename': 'crlf.T'}), field)

    nodes = (folder / 'grid.nodes').read_text()
    lone = '%.17g %.17g' % tuple(xz[inner_node(xz)] + 1)
    (folder / 'lone.nodes').write_text(nodes + lone + '\n')
    coordinates = nodes.splitlines()
    for name, text in (('short', rows[:-1]), ('long', rows + ['1000']),
                       ('pairs', ['%s %s' % r for r in zip(coordinates, rows)]),
                       ('word', ['T'] + rows[1:]), ('lone', rows + ['1000'])):
        (folder / (name + '.T')).write_text(''.join(t + '\n' for t in text))
    for what, tfile, nfile, code in (
            ('a missing temperature file', 'none.T', 'grid.nodes', EXIT_IO_OPEN),
            ('one temperature fewer than nodes', 'short.T', 'grid.nodes', EXIT_CONFIG_DATA),
            ('one temperature more than nodes', 'long.T', 'grid.nodes', EXIT_CONFIG_DATA),
            ('coordinates before each temperature', 'pairs.T', 'grid.nodes', EXIT_CONFIG_DATA),
            ('a line that is not a number', 'word.T', 'grid.nodes', EXIT_CONFIG_DATA),
            ('a node in no triangle', 'lone.T', 'lone.nodes', EXIT_CONFIG_DATA)):
        r = run(folder, 'bad', exe, {**ic, 'Temp_filename': tfile, 'Nodes_filename': nfile})
        expect('%s exits %d' % (what, code), r.returncode == code, 'exit %d' % r.returncode)

    # one more triangle, on three nodes of a column, has no area
    flat = external(folder, 'flat', points, field(points), triangles + [(0, nx, 2 * nx)])
    r = run(folder, 'flat', exe, flat)
    expect('a triangle on a line exits %d naming it' % EXIT_CONFIG_DATA,
           r.returncode == EXIT_CONFIG_DATA and 'element %d ' % len(triangles) in r.stdout,
           'exit %d' % r.returncode)

    # a triangle on a node of the run; and a thin one, whose area taken from its far node rounds
    # away
    i = inner_node(xz)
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
               r.returncode == EXIT_CONFIG_DATA and 'element 0 ' in r.stdout, 'exit %d' % r.returncode)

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
    ap.add_argument('--exe', required=True, help='a 2D build')
    ap.add_argument('--exe3d', help='a 3D build')
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check_2d(Path(tmp), Path(a.exe).resolve())
        if a.exe3d:
            check_3d(Path(tmp), Path(a.exe3d).resolve())
    print('%d failed' % len(failures))
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
