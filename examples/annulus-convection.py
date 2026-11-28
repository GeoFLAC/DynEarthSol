#!/usr/bin/env python3
"""Start field of annulus-convection.cfg (ic.temperature_option 90).

Writes the files that the cfg's Temp_filename, Nodes_filename and Connectivity_filename name,
next to this script and the cfg: a ring triangulation reaching 1 km past both circles (inside
the inner one by at most half its radius, which keeps its innermost ring off the centre), so
that every node of the run lies inside it, carrying the conductive temperature between the
circles plus 50 K of a degree-4 pattern,
    T = Ts + dT ln(r / r_o) / ln(r_i / r_o) + 50 sin(pi (r - r_i) / (r_o - r_i)) cos(4 phi),
phi = atan2(z, x), with r_o the cfg's outer_radius, r_i = r_o - zlength, Ts its
surface_temperature and Ts + dT its mantle_temperature. Then run dynearthsol2d
annulus-convection.cfg in that folder.
"""
import configparser
import math
from pathlib import Path

here = Path(__file__).resolve().parent
cfg = configparser.ConfigParser(inline_comment_prefixes=('#', ';'))
cfg.optionxform = str
with open(here / 'annulus-convection.cfg') as f:
    cfg.read_file(f)
ro = float(cfg['mesh']['outer_radius'])
ri = ro - float(cfg['mesh']['zlength'])
Ts = float(cfg['bc']['surface_temperature'])
dT = float(cfg['bc']['mantle_temperature']) - Ts
nr, nphi, pad = 97, 768, 1e3
inner = min(pad, ri / 2)

rows = []
for i in range(nr):
    r = ri - inner + i * (ro - ri + inner + pad) / (nr - 1)
    rc = min(max(r, ri), ro)
    for j in range(nphi):
        phi = 2 * math.pi * j / nphi
        T = (Ts + dT * math.log(rc / ro) / math.log(ri / ro)
             + 50 * math.sin(math.pi * (rc - ri) / (ro - ri)) * math.cos(4 * phi))
        rows.append((r * math.cos(phi), r * math.sin(phi), T))
ic = cfg['ic']
with open(here / ic['Temp_filename'], 'w') as t, open(here / ic['Nodes_filename'], 'w') as n:
    for x, z, T in rows:
        t.write('%.6f %.6f %.10g\n' % (x, z, T))
        n.write('%.6f %.6f\n' % (x, z))
with open(here / ic['Connectivity_filename'], 'w') as f:
    for i in range(nr - 1):
        for j in range(nphi):
            a, b = i * nphi + j, i * nphi + (j + 1) % nphi
            f.write('%d %d %d\n%d %d %d\n' % (a, b + nphi, b, a, a + nphi, b + nphi))
