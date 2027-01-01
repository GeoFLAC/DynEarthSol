#!/usr/bin/env python3
"""Check production simplex moments against Qhull, symmetry and exact limits."""
import argparse
import math
import os
from pathlib import Path
import platform
import shlex
import subprocess

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection

ROOT = Path(__file__).resolve().parents[3]


from des_case import digest, run_solver, write_json

def overlap_output(exe, pairs, *options):
    data = ''.join(' '.join(format(v, '.17g') for a in pair for v in a.ravel())+'\n'
                   for pair in pairs)
    run = subprocess.run([str(exe), *options], input=data, capture_output=True, text=True,
                         check=True, timeout=30)
    return np.array([[float(v) for v in line.split()] for line in run.stdout.splitlines()])


def calculate(exe, pairs):
    values = overlap_output(exe, pairs)
    n = pairs[0][0].shape[0]
    return values[:, 0], values[:, 1:].reshape(-1, n, n)


def reference_volume(a, b):
    dimension = a.shape[1]
    planes = np.r_[ConvexHull(a).equations, ConvexHull(b).equations]
    interior = linprog([*([0.]*dimension), -1.],
        A_ub=np.c_[planes[:, :dimension], np.ones(len(planes))], b_ub=-planes[:, -1],
        bounds=[(None, None)]*dimension+[(0, None)], method='highs')
    if not interior.success or interior.x[-1] < 1e-10:
        return 0.
    vertices = HalfspaceIntersection(planes, interior.x[:dimension]).intersections
    return ConvexHull(vertices).volume


def build_driver(output, dimension, driver="overlap", binary64=False):
    exe = output/f'{driver}{dimension}d'
    # -pthread: nanoflann starts threads, and glibc before 2.34 keeps them in a library of its own.
    command = [*shlex.split(os.environ.get('CXX', 'g++')), '-std=c++17', '-O2', '-pthread',
               '-ffunction-sections', '-fdata-sections', '-Wno-unknown-pragmas',
               '-DGPP1X', '-DSOA', '-I'+str(ROOT), '-I'+str(ROOT/'nanoflann/include')]
    if dimension == 3:
        command.append('-DTHREED')
    if binary64:
        command.append('-DOVERLAP_REAL=double')
    if driver == 'remap':
        # MarkerSet reads HDF5 checkpoints. Use the solver's header location.
        config = subprocess.check_output(['make', '-s', 'config'], cwd=ROOT, text=True)
        include = next(line.split(None, 2)[2] for line in config.splitlines()
                       if line.startswith('hdf5 include'))
        command.extend(['-I'+include, str(ROOT/'knn.cxx'), str(ROOT/'nn-interpolation.cxx')])
    command.extend([str(Path(__file__).with_name(driver+'_driver.cxx')),
                    str(ROOT/'barycentric-fn.cxx'), str(ROOT/'geometry.cxx'), str(ROOT/'utils.cxx'),
                    # Unused sections, which refer to the rest of DES, are dropped.
                    '-Wl,-dead_strip' if platform.system() == 'Darwin' else '-Wl,--gc-sections',
                    '-o', str(exe)])
    run_solver(command, log=output / f'build-{driver}-{dimension}d.log', check=True, timeout=120)
    return exe


def check_containing_cells(exe, unit):
    # Long, thin simplices, a shared face, a vertex, and a real outflow.
    for scale in (1., 1.e6):
        cell = unit*scale
        cell[:, -1] *= 1.e-4
        points = .25*cell
        points[0] = .5*cell[1]
        points[1] = .75*cell[1]
        points[2] = -cell[2]
        expected = np.zeros(len(cell), dtype=int)
        expected[1:3] = [1, -1]
        # In parent barycentric coordinates the bisector is w0 = w1.
        # This oracle is independent of both the search tree and the C++ transform.
        n, dim = cell.shape
        weights = np.random.default_rng(42).dirichlet(np.ones(n), (32, n))
        queries = np.concatenate(([points, cell], weights @ cell))
        owners = np.concatenate(([expected, np.arange(n) == 1], weights[:, :, 1] > weights[:, :, 0]))
        result = overlap_output(exe, [(cell, q) for q in queries], '--owners').reshape(-1, n, dim+2)
        np.testing.assert_array_equal(result[:, :, 0], owners)
        np.testing.assert_array_equal(result[:, :, 1], owners)
        inside = owners >= 0
        np.testing.assert_allclose(result[:, :, 2:][inside], queries[inside], atol=2.e-15*scale, rtol=0.)


def check_corner_volumes(dimension, exe, unit):
    # A nearly unchanged cell can put successive median-dual cuts
    # on the same face. Every donor corner must still be used once.
    # The smaller simplex is contained in the receiving one.
    donor = []
    for shrink in (0., 2.**-40, 2.**-24, 2.**-16, .03):
        for i in range(1, dimension+1):
            small = unit.copy()
            small[i] *= 1-shrink
            donor.append((small, unit))
    if dimension == 3:
        # A shifted, compressed boundary tetrahedron from the PT
        # opening test. Its top face moves only in the x direction.
        top = -0.024199999999999965
        cell = np.array([[0., .5, top], [0., 1., top], [.5, .5, top], [0., .5, -.5121]])
        small = cell.copy()
        small[2, 0] = .49999996530564833
        donor.append((small, cell))
    n = dimension+1
    pieces = overlap_output(exe, donor, '--corners').reshape(-1, n, n)
    opposite = overlap_output(exe, [(y, x) for x, y in donor], '--corners').reshape(-1, n, n)
    share = np.array([abs(np.linalg.det(x[1:]-x[0]))/math.factorial(n) for x, _ in donor])
    np.testing.assert_allclose(pieces.sum(axis=1), np.repeat(share[:, None], n, axis=1), rtol=3e-11)
    np.testing.assert_allclose(pieces, opposite.swapaxes(1, 2), atol=2e-12, rtol=3e-11)
    if dimension == 2:
        # A stationary endpoint may move by one ULP in global coordinates.
        # The median duals touch at the base midpoint. Moving the right
        # endpoint by d in local units opens a wedge of area d²/(2+4d).
        triangle = unit + [8., 0.]
        delta = 2.**-20
        for scale in (2.**-10, 1., 2.**10):
            contact = []
            for shift in (0., np.spacing(triangle[1, 0]), delta):
                moved = triangle.copy()
                moved[1, 0] += shift
                moved[2, 0] -= .25
                contact.append((triangle*scale, moved*scale))
            wedge = overlap_output(exe, contact, '--corners').reshape(-1, n, n)[:, 0, 1]
            np.testing.assert_array_equal(wedge[:2], 0.)
            np.testing.assert_allclose(wedge[2], scale**2 * delta**2 / (2+4*delta), rtol=2e-9)


def check_overlap_moments(dimension, exe, unit, pairs, expected):
    volume, product = calculate(exe, pairs)
    reverse, transpose = calculate(exe, [(b, a) for a, b in pairs])
    np.testing.assert_allclose(volume, expected, rtol=2e-10, atol=2e-12)
    np.testing.assert_allclose(volume, reverse, rtol=2e-10, atol=2e-12)
    np.testing.assert_allclose(product.sum(axis=(1, 2)), volume, rtol=1e-12, atol=1e-14)
    np.testing.assert_allclose(product, transpose.swapaxes(1, 2), rtol=1e-9, atol=2e-12)
    first = overlap_output(exe, pairs, '--first-moments')
    both = overlap_output(exe, pairs, '--both')
    # Discarding separated candidate pairs must preserve the integrated moments.
    visited = overlap_output(exe, pairs, '--visit')
    np.testing.assert_allclose(visited, both, rtol=2e-10, atol=2e-12)
    # The same hint can be an unchanged cell, a partial donor or disjoint.
    hinted = overlap_output(exe, pairs, '--hint')
    np.testing.assert_allclose(hinted, first, rtol=2e-10, atol=2e-12)
    n = dimension+1
    np.testing.assert_array_equal(first[:, 0], volume)
    np.testing.assert_array_equal(both[:, :1+n*n], np.column_stack((volume, product.reshape(-1, n*n))))
    np.testing.assert_array_equal(both[:, 1+n*n:], first[:, 1:])
    np.testing.assert_allclose(first[:, 1:1+n], product.sum(axis=1), rtol=1e-11, atol=1e-14)
    np.testing.assert_allclose(first[:, 1+n:], product.sum(axis=2), rtol=1e-11, atol=1e-14)
    assert product.min() > -1e-12
    n = dimension+1
    np.testing.assert_allclose(product[0], (np.ones((n, n))+np.eye(n))/
                               (n*(n+1)*math.factorial(dimension)), rtol=1e-12, atol=1e-14)
    for shift in (np.zeros(dimension), np.full(dimension, 1e6)):
        for scale in (1e-3, 1., 1e3):
            v, _ = calculate(exe, [(unit*scale+shift, unit*.5*scale+shift)])
            np.testing.assert_allclose(v, scale**dimension/2**dimension/math.factorial(dimension),
                                      rtol=2e-6 if shift.any() else 1e-12)
    # The cap x >= 1/2 is a simplex scaled by 1/2 toward the x vertex.
    clipped = overlap_output(exe, [(unit, unit), (unit, unit+[2.]*dimension)],
                             '--clipped-donor-moments')
    cap = .5**dimension/math.factorial(dimension)
    moments = np.full(n, cap/(2*n))
    x_vertex = np.argmax(unit[:, 0])
    moments[x_vertex] += .5*cap
    np.testing.assert_allclose(clipped[0], np.r_[cap, moments], rtol=1e-12, atol=1e-14)
    np.testing.assert_array_equal(clipped[1], np.zeros(n+1))
    return volume


def check_shared_edge(dimension, exe):
    if dimension == 2:
        # Two adjacent triangles whose shared endpoint differs by four ULPs.
        # Exact rational clipping of the binary coordinates gives the area below.
        a = np.array([float.fromhex(v) for v in (
            '0x1.c1c6f6d91db99p+18', '-0x1.2a32870af1dc4p+14',
            '0x1.c680f2cf4b161p+18', '-0x1.78639ae0fa36cp+14',
            '0x1.c6fd39a94c1acp+18', '-0x1.2d35ce698955cp+14')]).reshape(3, 2)
        b = np.array([float.fromhex(v) for v in (
            '0x1.c1c6f6d91db99p+18', '-0x1.2a32870af1dc8p+14',
            '0x1.c6fd39a94c1acp+18', '-0x1.2d35ce698955cp+14',
            '0x1.c52f2293547c4p+18', '-0x1.c589063bbf28p+13')]).reshape(3, 2)
        v, m = calculate(exe, [(a, b), (b, a)])
        tol = 4*np.finfo(float).eps*np.ptp(a, axis=0).max()**2
        np.testing.assert_allclose(v, 3.8832105611583745e-8, rtol=0, atol=tol)
        np.testing.assert_allclose(m.sum(axis=(1, 2)), v, rtol=1e-12, atol=0)


def check_touching_cells(dimension, exe, unit):
    # Cells on both sides of a face whose vertices a remesh returned up to three ulp off, also cells
    # up to 1e4 times thinner than long. The remap must not see the strip between them.
    rng = np.random.default_rng(7)
    touching = []
    for size, origin in ((1., 0.), (100., 4e5), (1e3, 4e5), (6e3, -6e5)):
        for k in range(200):
            turn = np.linalg.qr(rng.normal(size=(dimension, dimension)))[0]
            cell = unit.copy()
            if k % 2:
                cell[:, k//2 % dimension] *= 10.**-rng.uniform(1, 4)
            mirrored = cell*np.r_[-1., np.ones(dimension-1)]
            a, b = (x @ turn.T*size+origin for x in (cell, mirrored))
            touching.append((a, b + rng.integers(-3, 4, size=b.shape)*np.spacing(np.abs(b))))
    raw = overlap_output(exe, touching)[:, 0]
    assert (raw > 0).sum() > 200     # the strips are there
    np.testing.assert_array_equal(overlap_output(exe, touching, '--visit'), 0.)

    # MMG scales the mesh to a unit box and back, which moves a vertex by rounding of the extent of
    # the domain, also where a coordinate is near zero.
    extent, size = 4e5, 200.
    for x, left in ((2e5, 0.), (0., -2e5)):
        origin, corner = (np.r_[[v]*(dimension-1), z] for v, z in ((x, -300.), (left, -1.5e5)))
        touching = []
        for _ in range(200):
            cell = unit*size + origin + rng.uniform(-size, size, size=dimension)
            a, b = cell, cell.copy()
            b[-1, -1] = 2*cell[0, -1]-cell[-1, -1]     # mirrored at a horizontal face
            touching.append((a, 1/extent*(b-corner)*extent+corner))
        assert (overlap_output(exe, touching)[:, 0] > 0).sum() > 20
        np.testing.assert_array_equal(overlap_output(exe, touching, '--visit', str(np.abs(corner).max())), 0.)


def check_kept_overlaps(dimension, exe, unit, binary64):
    # The visitor must keep a real overlap, however thin the cell and far the origin.
    rng = np.random.default_rng(8)
    slivers = []
    for _ in range(300):
        turn = np.linalg.qr(rng.normal(size=(dimension, dimension)))[0]
        cell = unit*np.r_[10.**-rng.uniform(1, 9), np.ones(dimension-1)] @ turn.T
        cell[:, -1] -= 10.**rng.uniform(0, 6)
        slivers.append((cell, cell))
        cell = unit*np.r_[1e-9, np.ones(dimension-1)] @ turn.T
        cell[:, -1] -= 1e6
        slivers.append((cell, cell))
    assert (overlap_output(exe, slivers, '--visit')[:, 0] > 0).all()
    if binary64:
        slivers += [(a, b[[0, 2, 3, 1]]) for a, b in slivers]
        padded, volume, total, _ = overlap_output(exe, slivers, '--partition').T
        assert padded.all()
        np.testing.assert_allclose(total, volume, rtol=2e-11, atol=0.)

    thin = unit*np.r_[1e-9, np.ones(dimension-1)]
    pairs = [(thin+shift, thin+shift) for shift in (0., np.r_[np.zeros(dimension-1), -1e6])]
    for size, origin in ((1., 0.), (100., 4e5), (1e3, 4e5), (6e3, -6e5)):
        turn = np.linalg.qr(rng.normal(size=(dimension, dimension)))[0]
        a, b = (x @ turn.T*size+origin for x in (unit, unit*np.r_[-1., np.ones(dimension-1)]))
        pairs.append((a, b+1e-9*size*turn[:, 0]))     # 1e-9 of the cell
    both = overlap_output(exe, pairs, '--both')
    volume = 1e-9/math.factorial(dimension)
    np.testing.assert_allclose(both[:2, 0], volume, rtol=1e-12, atol=0)
    np.testing.assert_allclose(overlap_output(exe, pairs, '--visit'), both, rtol=2e-10, atol=0)


def overlap_cases(rng, dimension):
    unit = np.r_[np.zeros((1, dimension)), np.eye(dimension)]
    pairs = [(unit, unit), (unit, unit+2), (unit, unit*.5),
             (unit, unit+np.eye(dimension)[0])]
    expected = [1/math.factorial(dimension), 0,
                1/math.factorial(dimension)/2**dimension, 0]
    for _ in range(120):
        a, b = rng.normal(size=(2, dimension+1, dimension))
        b += .2
        if min(abs(np.linalg.det(x[1:]-x[0])) for x in (a, b)) < .01:
            continue
        pairs.append((a, b))
        expected.append(reference_volume(a, b))
    if dimension == 3:
        # Shared edges and nearly coincident faces from an actual TetGen remesh.
        a = np.array([[.5000000000022637, 1., -10.],
                      [.4999999999998543, 1., -9.489696420935509],
                      [0., .5000000000007558, -10.],
                      [.4999999999998609, 0., -9.489696420894388]])
        b = np.array([[.5000000000022637, 1., -10.],
                      [0., .5000000000007558, -10.],
                      [.5000000000001494, 0., -10.],
                      [.4999999999999998, .499999999999999, -9.489723737369077]])
        pairs.append((a, b))
        expected.append(reference_volume(a, b))
        a = np.array([[0., .5000000252446245, -7.815959578308086],
                      [0., .49999998222831776, -7.191948591508043],
                      [.5000000534656855, 1., -7.191948802780597],
                      [0., 1., -7.503954127483875]])
        b = np.array([[0., .49999998222831776, -7.191948591508043],
                      [.50000000966533, 1., -7.815959615957586],
                      [0., .5000000252446245, -7.815959578308086],
                      [0., 1., -7.503954127483875]])
        pairs.append((a, b))
        expected.append(reference_volume(a, b))
        # A tetrahedron that an MMG remesh kept, against its copy in the new mesh,
        # whose coordinates differ in the last place.
        a = np.array([[.74999998381665256, .7500000118555008, -10.],
                      [.50000001072470324, 1., -10.],
                      [.50000000223933372, .50000003478627963, -10.],
                      [.48439412002364574, .7498564414702279, -9.8441598611665153]])
        b = np.array([[.74999998381665267, .7500000118555008, -10.],
                      [.50000001072470324, 1., -10.],
                      [.50000000223933383, .50000003478627975, -10.],
                      [.48439412002364579, .74985644147022801, -9.8441598611665153]])
        pairs.append((a, b))
        expected.append(abs(np.linalg.det(a[1:]-a[0]))/6)
        # A central mid-edge child and its parent at a large coordinate
        # offset. The child occupies one eighth of the parent.
        child = np.array([[1999.7593987985317, -999.81903938273945, -199.95953675301132],
                          [2000.3303128945452, -999.77435369599243, -200.0272204664073],
                          [2000.1234576705351, -999.68059688444134, -200.42272172842314],
                          [1999.92305903944, -999.76920272397729, -199.97951914350364]])
        parent = np.array([[1999.5590001674364, -999.90764522227539, -199.51633416809182],
                           [1999.9597974296271, -999.73043354320339, -200.4027393379308],
                           [2000.3735078776469, -999.91794716630545, -199.61173681389909],
                           [2000.2871179114434, -999.6307602256793, -200.44270411891549]])
        pairs.append((child, parent))
        expected.append(abs(np.linalg.det(parent[1:]-parent[0]))/48)
        # Repeat the perturbation far from the origin, where a coordinate ulp
        # can move a vertex across the clipping tolerance of its local face.
        for origin, ulps in (([0., 0., -10.], 4), ([600., -300., -60.], 2)):
            for _ in range(40):
                a = rng.normal(size=(4, 3))*.3+origin
                det = abs(np.linalg.det(a[1:]-a[0]))
                if det < 1e-3:
                    continue
                b = a.copy()
                for index, steps in np.ndenumerate(rng.integers(-ulps, ulps+1, size=a.shape)):
                    for _ in range(abs(steps)):
                        b[index] = np.nextafter(b[index], np.sign(steps)*np.inf)
                pairs.append((a, b))
                expected.append(det/6)
        # A sliver 1e-9 thick in x against itself, and unit tetrahedra 1e-6 apart
        # in x: neither overlap may change with the depth z.
        sliver = np.array([[0., 0., 0.], [1e-9, 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        for depth in (0., -1e6, -6.4e6):
            shift = np.array([0., 0., depth])
            pairs.append((sliver+shift, sliver+shift))
            expected.append(1e-9/6)
            pairs.append((unit+shift, unit+shift+[1e-6, 0., 0.]))
            expected.append((1-1e-6)**3/6)
        # A dyadic width stays exactly representable after translating
        # along the same axis as the thin or separated region.
        width = 2.**-29
        sliver[1, 0] = width
        for origin in (0., 2.**20):
            shift = np.array([origin, 0., 0.])
            thin = sliver + shift
            a = unit + shift
            b = a + [width, 0., 0.]
            assert thin[1, 0] - thin[0, 0] == width and np.all(b[:, 0] - a[:, 0] == width)
            pairs.extend(((thin, thin), (a, b)))
            expected.extend((width/6, (1-width)**3/6))
    return unit, pairs, expected


def check_small_receivers(exe, unit):
    rng = np.random.default_rng(246)
    targets = [rng.uniform(.05, .25, 3) + unit*width
               for width in (1.e-4, 1.e-5, 1.e-6) for _ in range(100)]
    _, volume, total, empty = overlap_output(exe, [(unit, t) for t in targets], '--partition').T
    assert np.all(empty == 0)
    np.testing.assert_allclose(total, volume, rtol=2e-9, atol=0.)
    # Every receiver is strictly inside the unit donor. Barycentric values
    # at its vertices give all P1 products by the tetrahedral mass matrix.
    for scale in (2.**-12, 1., 2.**16):
        for lengths in ([2.**-18]*3, [.25, .25, 2.**-18]):
            target = .125 + unit*lengths
            pair = [(unit*scale, target*scale)]
            row = overlap_output(exe, pair, '--visit')[0]
            volume = np.prod(lengths)*scale**3/6
            weights = np.c_[1-target.sum(axis=1), target]
            products = (1+np.eye(4)) @ weights / 20
            expected = np.r_[1., products.ravel(), weights.mean(axis=0), np.full(4, .25)]
            np.testing.assert_allclose(row[0]/volume, expected[0], rtol=2e-11, atol=0.)
            # Barycentric gradients amplify coordinate roundoff by the inverse
            # receiver width. On some platforms long double has only 53 bits.
            moment_rtol = max(2e-11, np.finfo(np.longdouble).eps / min(lengths))
            np.testing.assert_allclose(row[1:]/volume, expected[1:], rtol=moment_rtol, atol=0.)
            # Move the centroid onto the shared face 2x+y+z=1 of a bisected donor.
            across = target - target.mean(axis=0) + [.375, .125, .125]
            split = overlap_output(exe, [(unit*scale, across*scale)], '--split')[0]
            np.testing.assert_allclose(split, [2., volume], rtol=2e-11, atol=0.)
            # Two coincident donors must still reach the consumer as an excess.
            duplicate = overlap_output(exe, pair, '--duplicate')[0]
            np.testing.assert_allclose(duplicate, [2., 2*volume], rtol=2e-11, atol=0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    remap = build_driver(output, 2, 'remap')
    run_solver([str(remap)], log=output/'remap.log', check=True, timeout=30)
    rng = np.random.default_rng(20261109)
    records = []
    for dimension, binary64 in ((2, False), (3, False), (3, True)):
        folder = output/'binary64' if binary64 else output
        folder.mkdir(exist_ok=True)
        exe = build_driver(folder, dimension, binary64=binary64)
        check_shared_edge(dimension, exe)
        unit, pairs, expected = overlap_cases(rng, dimension)
        if dimension == 3:
            check_small_receivers(exe, unit)
        check_containing_cells(exe, unit)
        check_corner_volumes(dimension, exe, unit)
        check_touching_cells(dimension, exe, unit)
        check_kept_overlaps(dimension, exe, unit, binary64)
        volume = check_overlap_moments(dimension, exe, unit, pairs, expected)
        records.append(dict(dimension=dimension, binary64=binary64, pairs=len(pairs),
                            max_volume_error=float(np.max(np.abs(volume-expected))),
                            executable_sha256=digest(exe)))
        print('PASS production overlap', dimension, flush=True)
    write_json(output/'summary.json', dict(passed=True, cases=records))


if __name__ == '__main__':
    main()
