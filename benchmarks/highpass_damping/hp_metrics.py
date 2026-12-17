"""Metrics for the high-pass damping comparison (PR #137), from DES frames.

Per frame t (frames every 1.5 kyr, output averaging off, so rates are those of the
frame's own step):

  V      main-fault slip rate (m/s): 2 * integral of the plastic strain rate along a
         horizontal line across the main fault, over x_f +- 2 km, averaged over
         z = 3, 5, 7 km. 2 * eps_p is the engineering plastic shear rate, whose
         integral across the band is the slip rate (horizontal measure).
  Wf     main-fault width (km): integral of eps_p over x_f +- 2 km / its peak.
  Sf     fault-integrated strain rate (m/s): integral of the second invariant of the
         total strain rate over the same corridor, averaged over the three depths.
  P      domain plastic strain-rate integral (m^2/s in 2D): sum of eps_p * area.
  Poff   the same over elements more than 3 km (horizontally) from the main fault line;
  Aoff   area (km^2) of those elements that are yielding (off-fault yielding area).
  bg     background strain rate: 10th percentile of log10(eps_II) over elements with
         no plastic strain rate (the rigid blocks), the noise floor.
  kmax   maximum plastic strain; vmax maximum |v| (m/s).

x_f is tracked at each depth: at the first frame from 5 kyr it is the eps_p peak in
x = 40-60 km, later the peak within 3 km of the previous x_f.

Per time window, "jump" is the standard deviation of ln(Q_{k+1}/Q_k) over consecutive
frames: 0 for a quantity that evolves smoothly between frames, ~1 when it changes
by a factor e from one frame to the next.
"""
import glob, json, sys
import numpy as np
import h5py

DEPTHS = (3e3, 5e3, 7e3)
HALF, JUMP, SEED = 2e3, 3e3, (40e3, 60e3)
YEAR = 365.2422 * 86400
WINDOWS = [(5, 15), (15, 30), (30, 50)]


def second_invariant(t):
    # 2D [xx, zz, xz]
    return np.sqrt(0.25 * (t[:, 0] - t[:, 1]) ** 2 + t[:, 2] ** 2)


def crossings(x, z, conn, z0):
    zz = z[conn] - z0
    xx = x[conn]
    hit = np.where((zz.min(axis=1) < 0) & (zz.max(axis=1) > 0))[0]
    out = []
    for e in hit:
        pts = []
        for i, j in ((0, 1), (1, 2), (2, 0)):
            a, b = zz[e, i], zz[e, j]
            if (a < 0) != (b < 0):
                pts.append(xx[e, i] + a / (a - b) * (xx[e, j] - xx[e, i]))
        if len(pts) == 2:
            out.append((min(pts), max(pts), e))
    out.sort()
    return np.array(out)


def frame_metrics(fn, xf):
    with h5py.File(fn, 'r') as f:
        t = float(np.ravel(f['time_sec'][()])[0])
        c = f['coordinate'][()]
        conn = f['connectivity'][()].astype(int)
        ep = np.ravel(f['plastic strain-rate'][()])
        sr = second_invariant(f['strain-rate'][()])
        kmax = float(np.max(f['plastic strain'][()]))
        vmax = float(np.max(np.linalg.norm(f['velocity'][()], axis=1)))
    x, z = c[:, 0], c[:, 1]
    p = c[conn]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    V, W, S = [], [], []
    for d in DEPTHS:
        seg = crossings(x, z, conn, -d)
        e = seg[:, 2].astype(int)
        mid = 0.5 * (seg[:, 0] + seg[:, 1])
        if d not in xf:
            inside = (mid >= SEED[0]) & (mid <= SEED[1])
            xf[d] = mid[inside][np.argmax(ep[e][inside])]
        near = np.abs(mid - xf[d]) <= JUMP
        k = np.where(near)[0][np.argmax(ep[e][near])]
        xf[d] = mid[k]
        lap = np.clip(np.minimum(seg[:, 1], xf[d] + HALF) - np.maximum(seg[:, 0], xf[d] - HALF), 0, None)
        integral = np.sum(lap * ep[e])
        V.append(2 * integral)
        W.append(integral / ep[e][k] / 1e3 if ep[e][k] > 0 else np.nan)
        S.append(np.sum(lap * sr[e]))
    # off-fault activity: elements whose centroid is > 3 km (horizontally) from the main fault,
    # the line through the tracked x_f at 3, 5 and 7 km, extended linearly
    cx, cz = p[:, :, 0].mean(axis=1), p[:, :, 1].mean(axis=1)
    slope, icpt = np.polyfit([-d for d in DEPTHS], [xf[d] for d in DEPTHS], 1)
    far = np.abs(cx - (slope * cz + icpt)) > 3e3
    Poff = float(np.sum((ep * area)[far]))
    Aoff = float(np.sum(area[far & (ep > 0)]) / 1e6)
    quiet = ep <= 0
    bg = float(np.percentile(np.log10(np.maximum(sr[quiet], 1e-30)), 10)) if quiet.any() else np.nan
    return dict(t=t / YEAR / 1e3, V=float(np.mean(V)), Wf=float(np.mean(W)), Sf=float(np.mean(S)),
                P=float(np.sum(ep * area)), Poff=Poff, Aoff=Aoff, bg=bg, kmax=kmax, vmax=vmax,
                xf=[float(xf[d]) for d in DEPTHS], nelem=len(conn))


def run(model):
    rows, xf = [], {}
    for fn in sorted(glob.glob(model + '.save.*.vtkhdf')):
        with h5py.File(fn, 'r') as f:
            if float(np.ravel(f['time_sec'][()])[0]) / YEAR < 4.9e3:
                continue
        rows.append(frame_metrics(fn, xf))
    out = dict(model=model, frames=rows, windows={})
    for a, b in WINDOWS:
        sel = [r for r in rows if a <= r['t'] <= b + 1e-6]
        if len(sel) < 3:
            continue
        w = {}
        for q in ('V', 'Sf', 'P'):
            v = np.array([r[q] for r in sel])
            ok = v > 0
            w[q + '_jump'] = float(np.std(np.diff(np.log(v[ok])))) if ok.sum() > 2 else np.nan
            w[q + '_mean'] = float(np.mean(v))
        for q in ('Wf', 'bg', 'kmax', 'vmax', 'Poff', 'Aoff'):
            w[q] = float(np.nanmean([r[q] for r in sel]))
        out['windows'][f'{a}-{b}'] = w
    return out


if __name__ == '__main__':
    res = [run(m) for m in sys.argv[1:]]
    with open('hp_metrics.json', 'w') as f:
        json.dump(res, f, indent=1)
    for r in res:
        last = r['frames'][-1] if r['frames'] else {}
        print(r['model'], 't_end %.1f kyr' % last.get('t', 0), 'kmax %.3f' % last.get('kmax', 0))
        for k, w in r['windows'].items():
            print('  %-6s V %.2e jump %.3f | Sf jump %.3f | P jump %.3f | Wf %.2f km | bg %.2f | Poff/P %.2f | Aoff %.0f km2 | vmax %.2e'
                  % (k, w['V_mean'], w['V_jump'], w['Sf_jump'], w['P_jump'], w['Wf'], w['bg'], w['Poff'] / w['P_mean'], w['Aoff'], w['vmax']))
