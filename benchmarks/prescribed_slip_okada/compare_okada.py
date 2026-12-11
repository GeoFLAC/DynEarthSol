#!/usr/bin/env python3
"""Compare a prescribed-slip DES run with Okada's (1992) half-space solution.

The DES displacement (coordinate - coord0) of the last frame is compared with
okada4py's DC3D at each node's undeformed position. Nodes near the slip band,
whose displacement the eigenstrain smears over the band's width, are left out:
those closer to the patch rectangle than --exclude times the band half-width.

Okada needs a homogeneous elastic half-space: run DES with gravity = 0, one
elastic material and a box large enough that its fixed walls do not matter.

    python3 compare_okada.py modelname [--frame -1] [--radius 30e3]
    python3 compare_okada.py modelname --extract model.npz   # where DES ran
    python3 compare_okada.py modelname --npz model.npz       # where okada4py is

Prints relative L2 and max errors for the surface and the interior, and the
best-fit scale factor a (a ~ -1 with a small residual means a sign convention
differs, not the solution). Exit 0 when the surface L2 error is below --tol.

Needs numpy and okada4py (https://github.com/jolivetr/okada4py).
"""
import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import Dynearthsol  # noqa: E402


def read_cfg(path):
    """Flat {section.key: value} of a DES cfg file."""
    cfg, section = {}, ''
    with open(path) as f:
        for line in f:
            line = line.split('#', 1)[0].strip()
            if not line:
                continue
            m = re.match(r'\[(\w+)\]', line)
            if m:
                section = m.group(1)
                continue
            k, v = (s.strip() for s in line.split('=', 1))
            cfg[f'{section}.{k}' if section else k] = v
    return cfg


def numbers(s):
    return [float(t) for t in s.strip('[] ').split(',') if t.strip()]


def frame(strike, dip):
    """Unit vectors (east, north, up) along strike, down dip and normal, as DES."""
    p, d = np.radians(strike), np.radians(dip)
    a_s = np.array([np.sin(p), np.cos(p), 0.0])
    a_d = np.array([np.cos(d)*np.cos(p), -np.cos(d)*np.sin(p), -np.sin(d)])
    n = np.array([np.sin(d)*np.cos(p), -np.sin(d)*np.sin(p), np.cos(d)])
    return a_s, a_d, n


def errors(u, ref):
    diff = u - ref
    l2 = np.linalg.norm(diff) / np.linalg.norm(ref)
    mx = np.abs(diff).max() / np.abs(ref).max()
    a = float(np.sum(u * ref) / np.sum(ref * ref))
    resid = np.linalg.norm(u - a * ref) / np.linalg.norm(ref)
    return l2, mx, a, resid


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('modelname')
    ap.add_argument('--cfg', help='cfg of the run (default: <modelname>.cfg)')
    ap.add_argument('--frame', type=int, default=-1, help='frame to compare (default: last)')
    ap.add_argument('--radius', type=float, default=None,
                    help='compare nodes within this horizontal distance (m) of the patch center '
                         '(default: 1.5 x the patch length; 2D: 3 x the width)')
    ap.add_argument('--max-depth', type=float, default=None,
                    help='interior nodes down to this depth (m) (default: 2 x patch center depth)')
    ap.add_argument('--exclude', type=float, default=2.0,
                    help='leave out nodes closer to the patch than this many band half-widths')
    ap.add_argument('--tol', type=float, default=0.05, help='pass if the surface L2 error is below')
    ap.add_argument('--csv', help='append one row of metrics to this CSV file')
    ap.add_argument('--extract', metavar='NPZ',
                    help='only save the coordinates and displacements of the compared frame and '
                         'the one before it to NPZ (needs numpy, not okada4py), to compare elsewhere')
    ap.add_argument('--npz', help='compare the frames saved by --extract instead of reading DES output')
    args = ap.parse_args()

    if args.extract:
        des = Dynearthsol(args.modelname)
        fr = des.frames[args.frame]
        i = des.frames.index(fr)
        data = {'frame': fr,
                'coordinate': des.read_field(fr, 'coordinate'),
                'displacement': des.read_field(fr, 'displacement')}
        if i > 0:
            data['frame_prev'] = des.frames[i - 1]
            data['displacement_prev'] = des.read_field(des.frames[i - 1], 'displacement')
        np.savez_compressed(args.extract, **data)
        print(f'saved frame {fr} of {args.modelname} to {args.extract}')
        return 0

    import okada4py

    cfg = read_cfg(args.cfg or args.modelname + '.cfg')
    source = {key.split('.', 1)[1]: value for key, value in cfg.items()
              if key.startswith(('slip_source.', 'source.'))}
    center = np.array(numbers(source['patch_center']))
    ndims = len(center)
    strike = float(source.get('patch_strike', 0))
    dip = float(source.get('patch_dip', 90))
    rake = float(source.get('patch_rake', 0))
    width = float(source['patch_width'])
    if ndims == 3:
        length = float(source['patch_length'])
    else:
        # plane strain: Okada's patch, very long along strike, seen at its middle
        length = 1000 * width
        center = np.array([center[0], 0.0, center[1]])
    slip = float(source['patch_slip'])
    resolution = float(cfg['mesh.resolution'])
    halfwidth = float(source.get('band_halfwidth', 1.0)) * resolution
    K = numbers(cfg['mat.bulk_modulus'])[0]
    mu = numbers(cfg['mat.shear_modulus'])[0]
    nu = (3*K - 2*mu) / (2*(3*K + mu))

    if args.npz:
        data = np.load(args.npz)
        fr = int(data['frame'])
        x, u = data['coordinate'], data['displacement']
        u_prev = data['displacement_prev'] if 'displacement_prev' in data else None
        fr_prev = int(data['frame_prev']) if 'frame_prev' in data else None
    else:
        des = Dynearthsol(args.modelname)
        fr = des.frames[args.frame]
        x = des.read_field(fr, 'coordinate')
        u = des.read_field(fr, 'displacement')
        i = des.frames.index(fr)
        fr_prev = des.frames[i - 1] if i > 0 else None
        u_prev = des.read_field(fr_prev, 'displacement') if fr_prev is not None else None
    if ndims == 2:
        # (x, z) -> (east, north = 0, up)
        x = np.column_stack([x[:, 0], np.zeros(len(x)), x[:, 1]])
        u = np.column_stack([u[:, 0], np.zeros(len(u)), u[:, 1]])
        if u_prev is not None:
            u_prev = np.column_stack([u_prev[:, 0], np.zeros(len(u_prev)), u_prev[:, 1]])
    x0 = x - u

    # distance to the patch rectangle
    a_s, a_d, n = frame(strike, dip)
    r = x0 - center
    xs, xd, xn = r @ a_s, r @ a_d, r @ n
    ds = xs - np.clip(xs, -length/2, length/2)
    dd = xd - np.clip(xd, -width/2, width/2)
    dist = np.sqrt(ds**2 + dd**2 + xn**2)

    radius = args.radius if args.radius else (1.5 * length if ndims == 3 else 3 * width)
    max_depth = args.max_depth if args.max_depth else -2 * center[2]
    near = np.hypot(r[:, 0], r[:, 1]) <= radius
    keep = near & (dist > args.exclude * halfwidth) & (x0[:, 2] >= -max_depth)
    surface = keep & (x0[:, 2] > -1e-3 * resolution)
    interior = keep & ~surface

    ref = okada4py.okada92(
        np.ascontiguousarray(x0[keep, 0]), np.ascontiguousarray(x0[keep, 1]),
        np.ascontiguousarray(x0[keep, 2]),
        np.array([center[0]]), np.array([center[1]]), np.array([-center[2]]),
        np.array([length]), np.array([width]), np.array([dip]), np.array([strike]),
        np.array([slip*np.cos(np.radians(rake))]), np.array([slip*np.sin(np.radians(rake))]),
        np.array([0.0]), mu, nu)[0].reshape(-1, 3)
    uref = np.zeros_like(u)
    uref[keep] = ref

    print(f'model {args.modelname}, frame {fr}: {keep.sum()} nodes within {radius/1e3:g} km '
          f'and {max_depth/1e3:g} km depth, {np.sum(near & ~keep & (x0[:,2] >= -max_depth))} '
          f'left out within {args.exclude:g} x {halfwidth:g} m of the patch')
    print(f'  Okada max |u| on the surface: {np.abs(uref[surface]).max():.4e} m')
    if u_prev is not None and fr_prev > 0:
        # equilibrium check: what the last output interval still changed
        change = np.linalg.norm(u[keep] - u_prev[keep]) / np.linalg.norm(u[keep])
        print(f'  change since frame {fr_prev}: {change:.2e} (relative L2)')
    rows = {}
    for name, sel in (('surface', surface), ('interior', interior)):
        if sel.sum() == 0:
            continue
        l2, mx, a, resid = errors(u[sel], uref[sel])
        rows[name] = (sel.sum(), l2, mx, a, resid)
        print(f'  {name:9s} {sel.sum():7d} nodes  L2 {l2:.4f}  max {mx:.4f}  '
              f'best-fit a {a:.4f}  resid {resid:.4f}')

    if args.csv:
        new = not os.path.exists(args.csv)
        with open(args.csv, 'a') as f:
            if new:
                f.write('model,resolution,band_halfwidth_m,nodes_surface,l2_surface,max_surface,'
                        'a_surface,nodes_interior,l2_interior,max_interior,a_interior\n')
            s = rows.get('surface', (0, np.nan, np.nan, np.nan, np.nan))
            i = rows.get('interior', (0, np.nan, np.nan, np.nan, np.nan))
            f.write(f'{args.modelname},{resolution:g},{halfwidth:g},{s[0]},{s[1]:.6g},{s[2]:.6g},'
                    f'{s[3]:.6g},{i[0]},{i[1]:.6g},{i[2]:.6g},{i[3]:.6g}\n')

    return 0 if rows.get('surface', (0, np.inf))[1] < args.tol else 1


if __name__ == '__main__':
    sys.exit(main())
