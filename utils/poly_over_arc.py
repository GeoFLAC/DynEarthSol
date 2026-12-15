#!/usr/bin/env python3
"""Lay a 2D box .poly file (mesh.meshing_option 90) over the arc of a sector
(mesh.geometry_option 1).

A box point (x, z), x from the x0 wall and z the elevation, goes to the angle
angle_min + x / outer_radius (from +z toward +x) at the radius outer_radius + z, as
DES lays weak zones and cartesian GWB worlds over the arc. Each segment is first cut
into pieces no longer than --max-length, so that straight top, bottom and layer lines
follow their arcs; shorter still where a region point lies near a segment, so
that no piece, a chord of its arc, passes over the point: a piece of length L sags
L^2 / (8 r) at radius r, kept below half the point's distance from the nearest segment.
The x0 and x1 wall flags (1 and 2) become n0 and n1 (64 and 128). Region points
move with the points, and region attributes and areas are kept. DES requires a
mesh with material regions and zero holes. The output is numbered from 0 as DES
reads it. The angle_max that the cfg needs is printed.

usage: poly_over_arc.py box.poly sector.poly --outer-radius 6371e3 --angle-min -1.8 \\
                        --max-length 6e3
"""
import argparse
import math

FLAGS = {1: 64, 2: 128}   # BOUNDX0 -> BOUNDN0, BOUNDX1 -> BOUNDN1 (constants.hpp)


def numbers(path):
    """The poly file's lines as lists of numbers, without comments and blank lines."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.split('#', 1)[0].split()
            if line:
                rows.append([float(v) for v in line])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('box_poly')
    ap.add_argument('sector_poly')
    ap.add_argument('--outer-radius', type=float, required=True, help='mesh.outer_radius (m)')
    ap.add_argument('--angle-min', type=float, required=True, help='mesh.angle_min (degrees)')
    ap.add_argument('--max-length', type=float, required=True,
                    help='longest segment piece in the box (m), about mesh.resolution')
    a = ap.parse_args()

    rows = numbers(a.box_poly)
    k = 0
    npoints, ndims = int(rows[k][0]), int(rows[k][1])
    if ndims != 2:
        raise SystemExit('%s: not a 2D poly file' % a.box_poly)
    base = int(rows[k + 1][0])   # first index, 0 or 1
    points = [r[1:3] for r in rows[k + 1:k + 1 + npoints]]
    xmin = min(x for x, _ in points)
    if xmin != 0:
        raise SystemExit('%s: the x0 wall must be at x = 0, where angle_min goes; its smallest x '
                         'is %.17g' % (a.box_poly, xmin))
    k += 1 + npoints
    nseg = int(rows[k][0])
    segments = [(int(r[1]) - base, int(r[2]) - base, int(r[3]) if len(r) > 3 else 0)
                for r in rows[k + 1:k + 1 + nseg]]
    k += 1 + nseg
    nholes = int(rows[k][0])
    if nholes != 0:
        ap.error(f'{a.box_poly}: DES .poly inputs must have zero holes')
    k += 1
    if k >= len(rows) or int(rows[k][0]) <= 0:
        ap.error(f'{a.box_poly}: DES .poly inputs need at least one material region')
    nregions = int(rows[k][0])
    regions = [r[1:] for r in rows[k + 1:k + 1 + nregions]]
    if len(regions) != nregions or any(len(r) < 4 for r in regions):
        ap.error(f'{a.box_poly}: each material region needs a point, material number and area')

    R, a0 = a.outer_radius, math.radians(a.angle_min)

    # A piece of a segment is a chord of its arc: keep its sag below half the distance from
    # any region point to the nearest segment, at the smallest radius of the points.
    def distance(px, pz, p, q):
        (x0, z0), (x1, z1) = points[p], points[q]
        dx, dz = x1 - x0, z1 - z0
        s = max(0.0, min(1.0, ((px - x0) * dx + (pz - z0) * dz) / (dx * dx + dz * dz or 1.0)))
        return math.hypot(px - x0 - s * dx, pz - z0 - s * dz)
    max_length = a.max_length
    d = min(distance(r[0], r[1], p, q) for r in regions for p, q, _ in segments)
    rmin = R + min(z for _, z in points)
    if d > 0 and 8 * rmin * 0.5 * d < max_length**2:
        max_length = math.sqrt(4 * rmin * d)
        print('# pieces cut to %.6g m: a region point lies %.6g m from a segment' % (max_length, d))

    # cut the segments in the box
    pieces = []
    for p, q, flag in segments:
        (x0, z0), (x1, z1) = points[p], points[q]
        n = max(1, math.ceil(math.hypot(x1 - x0, z1 - z0) / max_length))
        prev = p
        for i in range(1, n):
            points.append([x0 + (x1 - x0) * i / n, z0 + (z1 - z0) * i / n])
            pieces.append((prev, len(points) - 1, flag))
            prev = len(points) - 1
        pieces.append((prev, q, flag))

    def arc(x, z):
        ang, r = a0 + x / R, R + z
        return r * math.sin(ang), r * math.cos(ang)

    xmax = max(x for x, _ in points[:npoints])
    with open(a.sector_poly, 'w') as f:
        f.write('# %s laid over the arc by poly_over_arc.py: outer_radius %.17g, angle_min %.17g\n'
                % (a.box_poly, R, a.angle_min))
        f.write('%d 2 0 0\n' % len(points))
        for i, (x, z) in enumerate(points):
            f.write('%d %.17g %.17g\n' % (i, *arc(x, z)))
        f.write('%d 1\n' % len(pieces))
        for j, (p, q, flag) in enumerate(pieces):
            f.write('%d %d %d %d\n' % (j, p, q, FLAGS.get(flag, flag)))
        f.write('0\n%d\n' % nregions)
        for i, r in enumerate(regions):
            f.write('%d %.17g %.17g %s\n' % (i, *arc(r[0], r[1]),
                                             ' '.join('%.17g' % v for v in r[2:])))
    print('angle_max = %.17g' % (a.angle_min + math.degrees(xmax / R)))


if __name__ == '__main__':
    main()
