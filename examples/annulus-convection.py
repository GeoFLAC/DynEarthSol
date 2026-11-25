#!/usr/bin/env python3
"""Start field of annulus-convection.cfg (ic.temperature_option 90).

Writes annulus-convection.T, .nodes and .conn: a ring triangulation reaching 1 km past both
circles, so that every node of the run lies inside it, carrying the conductive temperature
between the circles plus 50 K of a degree-4 pattern,
    T = Ts + dT ln(r / r_o) / ln(r_i / r_o) + 50 sin(pi (r - r_i) / (r_o - r_i)) cos(4 phi),
phi = atan2(z, x). Run it in the folder of the cfg, then dynearthsol2d annulus-convection.cfg.
"""
import math

ri, ro = 3481e3, 6371e3
Ts, dT = 273.0, 1000.0
nr, nphi, pad = 97, 768, 1e3

rows = []
for i in range(nr):
    r = ri - pad + i * (ro - ri + 2 * pad) / (nr - 1)
    rc = min(max(r, ri), ro)
    for j in range(nphi):
        phi = 2 * math.pi * j / nphi
        T = (Ts + dT * math.log(rc / ro) / math.log(ri / ro)
             + 50 * math.sin(math.pi * (rc - ri) / (ro - ri)) * math.cos(4 * phi))
        rows.append((r * math.cos(phi), r * math.sin(phi), T))
with open('annulus-convection.T', 'w') as t, open('annulus-convection.nodes', 'w') as n:
    for x, z, T in rows:
        t.write('%.6f %.6f %.10g\n' % (x, z, T))
        n.write('%.6f %.6f\n' % (x, z))
with open('annulus-convection.conn', 'w') as f:
    for i in range(nr - 1):
        for j in range(nphi):
            a, b = i * nphi + j, i * nphi + (j + 1) % nphi
            # counter-clockwise, as the reader expects
            f.write('%d %d %d\n%d %d %d\n' % (a, b + nphi, b, a, a + nphi, b + nphi))
