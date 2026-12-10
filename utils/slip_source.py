#!/usr/bin/env python3
"""Write the subfault table of slip_source.slip_option = 3 from a finite-fault model.

    python3 slip_source.py model.fsp --origin 150e3 150e3 -o subfaults.txt

Reads a USGS or SRCMOD .fsp finite-source file: each subfault's position, slip
and rake, with the strike, dip and size (Dx along strike, Dz down dip) of its
segment. Writes one line per subfault, 'x y z strike dip rake slip length
width' in meters and degrees, x east, y north, z up, (x, y, z) the subfault
center, as DES reads it:

- x, y: the file's own X==EW and Y==NS (km from the epicenter), shifted so that
  the epicenter lands at --origin in the model. These are the inversion's
  local coordinates, so the strikes apply to them unchanged.
- z: minus the depth Z.

SRCMOD files whose header says 'top-center of each subfault' locate that
point, moved here half a width down dip to the center; USGS files locate the
center. --position overrides the guess.
"""
import argparse
from contextlib import ExitStack
import math
import re
import sys

import numpy as np


def read_fsp(path, position=None):
    """Subfaults of a .fsp file as rows (x_km, y_km, depth_km, strike, dip, rake, slip_m,
    dx_km, dz_km), at their centers; and the file's header facts."""
    with open(path) as f:
        lines = f.read().splitlines()
    header = '\n'.join(l for l in lines if l.lstrip().startswith('%'))
    if position is None:
        # SRCMOD: 'Coordinates are given for top-center of each subfault'; USGS files
        # mention only their segments' top-center
        position = ('top-center' if re.search(r'top[- ]center of each subfault', header, re.I)
                    else 'center')

    num = r'([-+\d.eE]+)'
    dx = dz = strike = dip = None
    m = re.search(r'Invs\s*:\s*Dx\s*=\s*' + num + r'\s*km\s+Dz\s*=\s*' + num + r'\s*km', header)
    if m:
        dx, dz = float(m[1]), float(m[2])
    m = re.search(r'Mech\s*:\s*STRK\s*=\s*' + num + r'\s+DIP\s*=\s*' + num, header)
    if m:
        strike, dip = float(m[1]), float(m[2])
    moment = re.search(r'Mo\s*=\s*' + num + r'\s*Nm', header)
    facts = {'position': position, 'header_moment': float(moment[1]) if moment else None}

    rows, columns = [], None
    for line in lines:
        text = line.strip()
        if not text:
            continue
        if text.startswith('%'):
            body = text.lstrip('%').strip()
            m = re.match(r'SEGMENT\s*#\s*\d+\s*:\s*STRIKE\s*=\s*' + num + r'\s*deg\s+DIP\s*=\s*' + num,
                         body)
            if m:
                strike, dip = float(m[1]), float(m[2])
            m = re.match(r'Dx\s*=\s*' + num + r'\s*km\s+Dz\s*=\s*' + num + r'\s*km', body)
            if m:
                dx, dz = float(m[1]), float(m[2])
            tokens = [t for t in body.split() if t != '...']
            if 'LAT' in tokens and 'LON' in tokens and 'SLIP' in tokens:
                columns = tokens
            continue
        if columns is None or None in (dx, dz, strike, dip):
            raise ValueError(f'{path}: subfault line before the column names, segment strike '
                             f'and dip, or Dx and Dz: {text}')
        values = [float(v) for v in text.split()]
        if len(values) < len(columns):
            raise ValueError(f'{path}: short subfault line: {text}')
        v = dict(zip(columns, values))
        x, y, depth = v['X==EW'], v['Y==NS'], v['Z']
        if position == 'top-center':
            half = 0.5 * dz
            d, s = math.radians(dip), math.radians(strike)
            x += half * math.cos(d) * math.cos(s)    # dip direction: strike + 90
            y += -half * math.cos(d) * math.sin(s)
            depth += half * math.sin(d)
        rows.append((x, y, depth, strike, dip, v['RAKE'], v['SLIP'], dx, dz))
    if not rows:
        raise ValueError(f'{path}: no subfault')
    return np.array(rows), facts


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('fsp', help='USGS or SRCMOD .fsp finite-source file')
    ap.add_argument('--origin', nargs=2, type=float, metavar=('X', 'Y'), default=(0.0, 0.0),
                    help='model coordinates (m) of the epicenter (default: 0 0)')
    ap.add_argument('--position', choices=('center', 'top-center'),
                    help="what the file's coordinates locate (default: from its header)")
    ap.add_argument('--mu', type=float, default=3e10,
                    help='shear modulus (Pa) for the moment the summary reports (default: 3e10)')
    ap.add_argument('-o', '--output', default='-', help='table to write (default: stdout)')
    args = ap.parse_args()

    rows, facts = read_fsp(args.fsp, args.position)
    x = args.origin[0] + 1e3 * rows[:, 0]
    y = args.origin[1] + 1e3 * rows[:, 1]
    z = -1e3 * rows[:, 2]
    length, width = 1e3 * rows[:, 7], 1e3 * rows[:, 8]
    slip = rows[:, 6]

    potency = float(np.sum(slip * length * width))
    moment = args.mu * potency
    summary = (f'{len(rows)} subfaults ({np.count_nonzero(slip)} with slip), '
               f'potency {potency:.4e} m^3, M0 {moment:.4e} N m (Mw {2/3*(math.log10(moment)-9.1):.2f}) '
               f'at mu {args.mu:g} Pa')
    if facts['header_moment']:
        summary += f'; header Mo {facts["header_moment"]:.4e} N m'

    with ExitStack() as resources:
        out = sys.stdout if args.output == '-' else resources.enter_context(open(args.output, 'w'))
        out.write(f'# DES slip_source.subfault_filename, written by utils/slip_source.py from {args.fsp}\n')
        out.write(f'# x east, y north (the file\'s X==EW, Y==NS), z up, in m; epicenter at '
                  f'({args.origin[0]:g}, {args.origin[1]:g}); file coordinates taken as '
                  f'{facts["position"]}, written as centers\n')
        out.write(f'# {summary}\n')
        out.write('#        x            y            z    strike     dip     rake      slip'
                  '     length      width\n')
        for i in range(len(rows)):
            out.write(f'{x[i]:12.1f} {y[i]:12.1f} {z[i]:12.1f} {rows[i, 3]:8.2f} {rows[i, 4]:7.2f} '
                      f'{rows[i, 5]:8.2f} {slip[i]:9.4f} {length[i]:10.1f} {width[i]:10.1f}\n')
    print(summary, file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
