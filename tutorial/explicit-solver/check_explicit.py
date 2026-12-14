#!/usr/bin/env python3
"""Compare explicit runs of the shortened block with the elastic solution.

Usage:  python3 check_explicit.py MODEL [MODEL ...] [--source DIR]
For each model it prints the steps taken and how far the final sxx is from the
solution, and plots sxx across the block (explicit-sxx.png) and the velocity
at the monitor point, when the model wrote one (explicit-monitor.png).
"""
import argparse, csv, os, sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("models", nargs="+")
parser.add_argument("--source", default="..", help="directory with Dynearthsol.py")
args = parser.parse_args()
sys.path.insert(0, args.source)
from Dynearthsol import Dynearthsol

K, G, V, L = 50e9, 30e9, 1e-9, 10e3
YEAR = 365.2422 * 86400
modulus = 4 * G * (K + G / 3) / (K + 4 * G / 3)

results = {}
for name in args.models:
    des = Dynearthsol(name)
    frame, t = des.frames[-1], des.time[-1]
    stress = des.read_field(frame, "stress")[:, 0]
    expected = modulus * np.log(1 - V * t / L)      # the strain the moving mesh accumulates
    steps = int(open(name + ".info").read().split("\n")[-2].split()[1])
    print(f"{name:12s} {steps:7d} steps  mean sxx {stress.mean()/1e6:8.1f} MPa "
          f"(solution {expected/1e6:6.1f}), range {stress.min()/1e6:8.1f} .. {stress.max()/1e6:8.1f}")
    xy = des.read_field(frame, "coordinate")
    conn = des.read_field(frame, "connectivity")
    results[name] = (xy[conn, 0].mean(axis=1) / 1e3, stress / 1e6, expected / 1e6)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit(0)

fig, ax = plt.subplots(figsize=(6, 3.4), constrained_layout=True)
for name, (x, s, expected) in results.items():
    order = np.argsort(x)
    ax.plot(x[order], s[order], ".", ms=4, label=name)
ax.axhline(expected, color="k", lw=1, label="elastic solution")
ax.set_xlabel("x of element centre (km)")
ax.set_ylabel(r"final $\sigma_{xx}$ (MPa)")
ax.legend(frameon=False, fontsize=8)
fig.savefig("explicit-sxx.png", dpi=150)

monitors = [(n, n + "-monitor_point_0.csv") for n in args.models if os.path.exists(n + "-monitor_point_0.csv")]
if monitors:
    fig, ax = plt.subplots(figsize=(6, 3.2), constrained_layout=True)
    for name, path in monitors:
        rows = list(csv.DictReader(open(path)))
        t = np.array([float(r["time_s"]) for r in rows]) / YEAR
        vx = np.array([float(r["velocity_x"]) for r in rows]) / V
        ax.plot(t, vx, lw=1, label=name)
    ax.axhline(0.5, color="k", ls="--", lw=1, label="quasi-static: V/2")
    ax.set_xlim(0, 200)
    ax.set_xlabel("time (yr)")
    ax.set_ylabel("$v_x / V$ at the monitor point")
    ax.legend(frameon=False, fontsize=8)
    fig.savefig("explicit-monitor.png", dpi=150)
