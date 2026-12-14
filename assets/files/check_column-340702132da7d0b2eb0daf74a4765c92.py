#!/usr/bin/env python3
"""Compare the stress in the gravity columns with the expected profiles.

Usage:  python3 check_column.py MODEL [MODEL ...] [--source DIR]
MODEL is column, layered or settle (or a copy whose name starts with one of
those). For the last frame of each it prints how far szz is from the weight
of the column, and the ratio sxx/szz fitted below 1 km depth. It plots both
against depth in column-stress.png.
"""
import argparse, sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("models", nargs="+")
parser.add_argument("--source", default="..", help="directory with Dynearthsol.py")
args = parser.parse_args()
sys.path.insert(0, args.source)
from Dynearthsol import Dynearthsol

g, nu = 10.0, 0.25                      # gravity and Poisson's ratio (K = 50, G = 30 GPa)


def weight(z, layered):
    """szz of the column at elevation z (< 0): minus the weight above."""
    depth = -z
    if not layered:
        return -2700 * g * depth
    return -g * (2200 * np.minimum(depth, 3e3) + 2700 * np.maximum(depth - 3e3, 0))


profiles = []
for name in args.models:
    des = Dynearthsol(name)
    frame = des.frames[-1]
    xy = des.read_field(frame, "coordinate")
    conn = des.read_field(frame, "connectivity")
    stress = des.read_field(frame, "stress")
    z = xy[conn, 1].mean(axis=1)
    expected = weight(z, name.startswith("layered"))
    rms = np.sqrt(np.mean((stress[:, 1] - expected) ** 2))
    deep = z < -1e3
    ratio = np.polyfit(stress[deep, 1], stress[deep, 0], 1)[0]
    print(f"{name:10s} szz - weight: rms {rms/1e6:5.2f} MPa, max {np.abs(stress[:,1]-expected).max()/1e6:5.2f} MPa;"
          f"  sxx/szz = {ratio:.3f};  top of the column at z = {xy[:,1].max():+.2f} m")
    profiles.append((name, z / 1e3, stress / 1e6))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit(0)
fig, axs = plt.subplots(1, 2, figsize=(7, 3.8), sharey=True, constrained_layout=True)
for name, z, s in profiles:
    axs[0].plot(s[:, 1], z, ".", ms=3, label=name)
    axs[1].plot(s[:, 0], z, ".", ms=3, label=name)
zz = np.linspace(-10e3, 0, 50)
axs[0].plot(weight(zz, False) / 1e6, zz / 1e3, "k-", lw=1, label=r"$-\rho g\,$depth")
axs[1].plot(weight(zz, False) / 1e6, zz / 1e3, "k-", lw=1, label=r"$-\rho g\,$depth")
axs[1].plot(nu / (1 - nu) * weight(zz, False) / 1e6, zz / 1e3, "k--", lw=1, label=r"$\nu/(1-\nu)$ of it")
if any(n.startswith("layered") for n, _, _ in profiles):
    axs[0].plot(weight(zz, True) / 1e6, zz / 1e3, "k:", lw=1, label="weight, layered")
axs[0].set_xlabel(r"$\sigma_{zz}$ (MPa)")
axs[1].set_xlabel(r"$\sigma_{xx}$ (MPa)")
axs[0].set_ylabel("z (km)")
for ax in axs:
    ax.legend(frameon=False, fontsize=7)
fig.savefig("column-stress.png", dpi=150)
