"""Is off-fault yielding organized (persistent bands) or random (scattered, frame to frame)?
Bin yielding (eps_p > 1e-15) off-fault area onto a 250 m grid; per frame pair, Jaccard overlap
of the yielding cells; also the main fault's share of total P (localization)."""
import glob, json, sys
from pathlib import Path
import numpy as np, h5py
YEAR = 365.2422 * 86400
res = {r['model'].split('/')[-1]: r for r in json.loads(Path('hp_metrics.json').read_text())}
G = 250.0
def grid(fn, fr):
    with h5py.File(fn, 'r') as f:
        c = f['coordinate'][()]; conn = f['connectivity'][()].astype(int)
        ep = np.ravel(f['plastic strain-rate'][()])
    p = c[conn]; cx, cz = p[:, :, 0].mean(1), p[:, :, 1].mean(1)
    xf = fr['xf']; s, b = np.polyfit([-3e3, -5e3, -7e3], xf, 1)
    far = np.abs(cx - (s * cz + b)) > 3e3
    sel = far & (ep > 1e-15)
    return set(zip((cx[sel] // G).astype(int), (cz[sel] // G).astype(int))), sel.sum(), (ep > 1e-15).sum()
for run in sys.argv[1:]:
    fr = {round(f['t'], 1): f for f in res[run]['frames']}
    cells, J, n = [], [], []
    for fn in sorted(glob.glob(run + '.save.*.vtkhdf')):
        with h5py.File(fn, 'r') as f:
            t = round(float(np.ravel(f['time_sec'][()])[0]) / YEAR / 1e3, 1)
        if t not in fr or t < 9: continue
        g, k, _ = grid(fn, fr[t]); cells.append(g); n.append(len(g))
    for a, b in zip(cells, cells[1:]):
        J.append(len(a & b) / max(1, len(a | b)))
    loc = [1 - fr[t]['Poff'] / fr[t]['P'] for t in sorted(fr) if t >= 9]
    print('%-9s off-fault cells %4.0f±%3.0f  frame-to-frame overlap %.2f±%.2f  main-fault share %.2f±%.2f'
          % (run, np.mean(n), np.std(n), np.mean(J), np.std(J), np.mean(loc), np.std(loc)))
