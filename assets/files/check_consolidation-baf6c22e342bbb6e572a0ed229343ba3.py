#!/usr/bin/env python3
"""Compare a consolidation run with Terzaghi's solution.

Usage:  python3 check_consolidation.py MODEL.cfg [MODEL.cfg ...] [--source DIR]
Reads the material and the drainage of each configuration, prints the
consolidation coefficient, the undrained pressure and, for every frame, the
largest pressure difference from the solution. Plots the pressure profiles
(consolidation-pressure.png) and the degree of consolidation at the top
(consolidation-settlement.png).
"""
import argparse, configparser, sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("configs", nargs="+")
parser.add_argument("--source", default="..", help="directory with Dynearthsol.py")
args = parser.parse_args()
sys.path.insert(0, args.source)
from Dynearthsol import Dynearthsol


def first(text):
    """The first number of a key that may be a list '[x]'."""
    return float(text.strip().strip("[]").split(",")[0])


def terzaghi(zeta, tv, terms=200):
    """Pressure / p0 at zeta = distance from the drained face / drainage length."""
    m = np.arange(terms)[:, None]
    n = (2 * m + 1) * np.pi / 2
    return np.sum(2 / n * np.sin(n * zeta) * np.exp(-n**2 * tv), axis=0)


def degree(tv, terms=200):
    """Average degree of consolidation, 0 just after loading, 1 when drained."""
    m = np.arange(terms)[:, None]
    n = (2 * m + 1) * np.pi / 2
    return 1 - np.sum(2 / n**2 * np.exp(-n**2 * tv), axis=0)


runs = []
for path in args.configs:
    cfg = configparser.ConfigParser(inline_comment_prefixes=("#",))
    cfg.optionxform = str
    cfg.read(path)
    mat, bc, ic = cfg["mat"], cfg["bc"], cfg["ic"]
    K, G = first(mat["bulk_modulus"]), first(mat["shear_modulus"])
    Ks, Kf = first(mat["bulk_modulus_s"]), first(mat["fluid_bulk_modulus"])
    phi = first(ic["porosity_by_mattype"])
    k, mu = first(mat["hydraulic_perm"]), first(mat["fluid_visc"])
    load = -first(bc["stress_val_z1"])
    H = first(cfg["mesh"]["zlength"])
    both = bc.get("hbc_z0", "0").strip().split()[0] == "1"

    alpha = 1 - K / Ks                       # Biot coefficient
    S = phi / Kf + (alpha - phi) / Ks        # storage at constant strain
    M = K + 4 * G / 3                        # constrained (oedometric) modulus
    cv = (k / mu) / (S + alpha**2 / M)       # consolidation coefficient
    p0 = load * (alpha / M) / (S + alpha**2 / M)   # pressure just after loading
    length = H / 2 if both else H            # longest drainage path
    print(f"{path}: alpha = {alpha:.5f}, c_v = {cv:.4g} m2/s, "
          f"p0 = {p0/1e3:.2f} kPa (B = {p0/load:.4f}), drainage length {length:g} m, "
          f"time scale length^2/c_v = {length**2/cv:.0f} s")

    des = Dynearthsol(cfg["sim"]["modelname"].split()[0])
    profiles, history = [], []
    for frame, t in zip(des.frames, des.time):
        z = des.read_field(frame, "coordinate")[:, 1]
        p = des.read_field(frame, "pore pressure")
        strain = des.read_field(frame, "strain")[:, 1]
        depth = -z
        zeta = np.minimum(depth, H - depth) / length if both else depth / length
        tv = cv * t / length**2
        if t > 0:
            expected = p0 * terzaghi(zeta, tv)
            print(f"  t = {t:6.0f} s  T = {tv:5.3f}  max |p - Terzaghi| = {np.abs(p-expected).max()/load:.3%} of the load")
            profiles.append((t, depth, p, zeta, tv))
        history.append((t, -np.mean(strain) * H))           # settlement from the mean vertical strain
    runs.append((path, H, load, M, alpha, S, p0, cv, length, both, profiles, history))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit(0)

fig, axs = plt.subplots(1, len(runs), figsize=(3.3 * len(runs) + 0.4, 3.8), sharey=True,
                        constrained_layout=True, squeeze=False)
for ax, (path, H, load, M, alpha, S, p0, cv, length, both, profiles, history) in zip(axs[0], runs):
    dd = np.linspace(0, H, 101)
    for t, depth, p, zeta, tv in profiles[::2]:
        zz = np.minimum(dd, H - dd) / length if both else dd / length
        line, = ax.plot(p0 * terzaghi(zz, tv) / 1e3, -dd, lw=1)
        ax.plot(p / 1e3, -depth, ".", ms=3, color=line.get_color(), label=f"{t:.0f} s")
    ax.set_title(path, fontsize=9)
    ax.set_xlabel("pore pressure (kPa)")
    ax.legend(frameon=False, fontsize=7, title="dots: DES, lines: Terzaghi", title_fontsize=7)
axs[0][0].set_ylabel("z (m)")
fig.savefig("consolidation-pressure.png", dpi=150)

fig, ax = plt.subplots(figsize=(5, 3.3), constrained_layout=True)
for path, H, load, M, alpha, S, p0, cv, length, both, profiles, history in runs:
    t = np.array([h[0] for h in history]); s = np.array([h[1] for h in history])
    undrained = load * H / (M + alpha**2 / S)
    drained = load * H / M
    tt = np.linspace(1e-6, t.max(), 300)
    line, = ax.plot(tt, degree(cv * tt / length**2), lw=1)
    ax.plot(t[1:], (s[1:] - undrained) / (drained - undrained), "o", ms=3, color=line.get_color(), label=path)
ax.set_xlabel("time (s)")
ax.set_ylabel("degree of consolidation")
ax.legend(frameon=False, fontsize=8)
fig.savefig("consolidation-settlement.png", dpi=150)
