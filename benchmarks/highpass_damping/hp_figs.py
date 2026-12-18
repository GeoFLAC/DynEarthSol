"""Figures for PR #137 from hp_metrics.json, the run logs and the last frames.

fig_hp_timeseries.png: V, P and the background floor against time, off (grey) and on (blue),
    one line per quality-check interval, remeshes marked on the q500 runs.
fig_hp_strain.png: plastic strain at the last common frame, off_q500 against on_q500.
fig_hp_alpha.png, fig_hp_alpha_strain.png: with the two damping-rate runs, V, P and the off-fault share
    of P against time, and the plastic strain rate at the last common frame.
"""
import glob, json, re
from pathlib import Path
import numpy as np
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

YEAR = 365.2422 * 86400
RUNS = ['off_q400', 'off_q500', 'off_q600', 'on_q400', 'on_q500', 'on_q600']
STYLE = {'400': '-', '500': '--', '600': ':'}
COLOR = {'off': '#7a7a7a', 'on': '#1f5fa8'}

res = {r['model'].split('/')[-1]: r for r in json.loads(Path('hp_metrics.json').read_text())}


def remesh_times(run):
    times = []
    lines = [l for fn in (run + '.log', run + '_rs.log') if Path(fn).exists()
             for l in Path(fn).read_text().splitlines()]
    for line in lines:
        m = re.search(r'Remeshing starts \(#\d+, step \d+, t = ([0-9.eE+-]+) yr', line)
        if m:
            times.append(float(m.group(1)) / 1e3)
    return sorted(set(times))


fig, axes = plt.subplots(3, 1, figsize=(8, 8.5), sharex=True)
for run in RUNS:
    if run not in res:
        continue
    kind, q = run.split('_q')
    fr = res[run]['frames']
    t = [f['t'] for f in fr]
    kw = dict(color=COLOR[kind], ls=STYLE[q], lw=1.4, label=f'{kind}, check every {q} steps')
    axes[0].plot(t, [f['V'] * 1e9 for f in fr], **kw)
    axes[1].plot(t, [f['P'] * 1e5 for f in fr], **kw)
    axes[2].plot(t, [f['bg'] for f in fr], **kw)
tx = axes[0].get_xaxis_transform()
for run, y in (('off_q500', 0.96), ('on_q500', 0.90)):
    for tr in remesh_times(run):
        if tr >= 5:
            axes[0].plot([tr, tr], [y - 0.025, y + 0.025], color=COLOR[run[:run.index('_')]], lw=0.8, transform=tx)
axes[0].set_ylabel('main-fault slip rate V\n(1e-9 m/s)')
axes[1].set_ylabel('domain plastic strain-rate\nintegral P (1e-5 m²/s)')
axes[2].set_ylabel('background floor\nlog10 ε̇II (1/s)')
axes[2].set_xlabel('time (kyr)')
axes[0].set_ylim(0, 1.25 * max(f['V'] for r in res.values() for f in r['frames']) * 1e9)
axes[1].set_ylim(bottom=0)
axes[0].legend(fontsize=8, ncol=2, loc='lower left')
axes[0].set_title('core-complex.cfg, 167 m: high-pass damping off and on\n(ticks: remesh times of the q500 runs)', fontsize=10)
for ax in axes:
    ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig('fig_hp_timeseries.png', dpi=150)

# last frame common to off_q500 and on_q500
def frames(run):
    out = {}
    for fn in sorted(glob.glob(run + '.save.*.vtkhdf')):
        with h5py.File(fn, 'r') as f:
            out[round(float(np.ravel(f['time_sec'][()])[0]) / YEAR / 1e3, 1)] = fn
    return out

fo, fn_ = frames('off_q500'), frames('on_q500')
tc = max(set(fo) & set(fn_))
fig, axes = plt.subplots(2, 2, figsize=(13, 4.6), sharex=True, sharey=True, layout='constrained')
for col, (name, fl) in enumerate((('off', fo), ('on', fn_))):
    with h5py.File(fl[tc], 'r') as f:
        c = f['coordinate'][()] / 1e3
        conn = f['connectivity'][()].astype(int)
        k = np.ravel(f['plastic strain'][()])
        ep = np.ravel(f['plastic strain-rate'][()])
    tri = Triangulation(c[:, 0], c[:, 1], conn)
    a = axes[0, col].tripcolor(tri, facecolors=k, cmap='magma', vmin=0, vmax=3)
    b = axes[1, col].tripcolor(tri, facecolors=np.log10(np.maximum(ep, 1e-18)), cmap='viridis', vmin=-16, vmax=-12)
    axes[0, col].set_title(f'damping {name}, check every 500 steps, {tc:.1f} kyr', fontsize=10)
for ax in axes.ravel():
    ax.set_aspect('equal')
    ax.set_xlim(25, 75)
for ax in axes[:, 0]:
    ax.set_ylabel('z (km)')
for ax in axes[1]:
    ax.set_xlabel('x (km)')
fig.colorbar(a, ax=axes[0], label='plastic strain', shrink=0.8)
fig.colorbar(b, ax=axes[1], label='log10 ε̇p (1/s)', shrink=0.8)
fig.savefig('fig_hp_strain.png', dpi=150)
print('common frame', tc, 'kyr')

# fig_hp_alpha.png: the q500 damped run at 0.5, 1 and 2 times the default rate, with off_q500
ALPHA = [('off_q500', 'off', '#7a7a7a', '-'), ('on_q500_a05', '0.5 α', '#7fb2e5', '-'),
         ('on_q500', 'α (default)', '#1f5fa8', '-'), ('on_q500_a2', '2 α', '#0b2e5c', '--')]
if all(run in res for run, *_ in ALPHA):
    fig, axes = plt.subplots(3, 1, figsize=(8, 8.5), sharex=True)
    for run, label, color, ls in ALPHA:
        fr = res[run]['frames']
        t = [f['t'] for f in fr]
        kw = dict(color=color, ls=ls, lw=1.4, label=label)
        axes[0].plot(t, [f['V'] * 1e9 for f in fr], **kw)
        axes[1].plot(t, [f['P'] * 1e5 for f in fr], **kw)
        axes[2].plot(t, [f['Poff'] / f['P'] for f in fr], **kw)
    axes[0].set_ylabel('main-fault slip rate V\n(1e-9 m/s)')
    axes[1].set_ylabel('domain plastic strain-rate\nintegral P (1e-5 m²/s)')
    axes[2].set_ylabel('off-fault share of P')
    axes[2].set_xlabel('time (kyr)')
    axes[0].set_ylim(bottom=0)
    axes[1].set_ylim(bottom=0)
    axes[0].legend(fontsize=8, ncol=4, loc='lower left')
    axes[0].set_title('core-complex.cfg, 167 m, check every 500 steps: damping rate', fontsize=10)
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig('fig_hp_alpha.png', dpi=150)

    runs = [r for r, *_ in ALPHA]
    fl = {r: frames(r) for r in runs}
    tc = max(set.intersection(*(set(f) for f in fl.values())))
    fig, axes = plt.subplots(2, 2, figsize=(13, 4.6), sharex=True, sharey=True, layout='constrained')
    for ax, (run, label, *_) in zip(axes.ravel(), ALPHA):
        with h5py.File(fl[run][tc], 'r') as f:
            c = f['coordinate'][()] / 1e3
            conn = f['connectivity'][()].astype(int)
            ep = np.ravel(f['plastic strain-rate'][()])
        tri = Triangulation(c[:, 0], c[:, 1], conn)
        b = ax.tripcolor(tri, facecolors=np.log10(np.maximum(ep, 1e-18)), cmap='viridis', vmin=-16, vmax=-12)
        ax.set_title(f'{label}, {tc:.1f} kyr', fontsize=10)
        ax.set_aspect('equal')
        ax.set_xlim(25, 75)
    for ax in axes[:, 0]:
        ax.set_ylabel('z (km)')
    for ax in axes[1]:
        ax.set_xlabel('x (km)')
    fig.colorbar(b, ax=axes, label='log10 ε̇p (1/s)', shrink=0.8)
    fig.savefig('fig_hp_alpha_strain.png', dpi=150)
    print('damping-rate frame', tc, 'kyr')
