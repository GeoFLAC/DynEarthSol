#!/usr/bin/env python3
"""Compare the stress in the shortened block with the plane-strain elastic solution.

Usage:  python3 check_block.py [--source DIR]   (DIR holds DynEarthSol's Dynearthsol.py)
Writes block-stress.png and prints one line per frame.
"""
import argparse, sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("--source", default="..", help="directory with Dynearthsol.py")
args = parser.parse_args()
sys.path.insert(0, args.source)
from Dynearthsol import Dynearthsol

K, G = 50e9, 30e9        # bulk and shear modulus of first-model.cfg
V, L = 1e-9, 10e3        # wall speed (m/s) and initial block width (m)
YEAR = 365.2422 * 86400
# Plane strain (no strain along y) with sigma_zz = 0 at the free top:
modulus = 4 * G * (K + G / 3) / (K + 4 * G / 3)

des = Dynearthsol("block")
times, measured, expected = [], [], []
for frame, t in zip(des.frames, des.time):
    stress = des.read_field(frame, "stress")          # per element: sxx, szz, sxz
    strain_xx = -V * t / L                            # engineering strain of the block
    times.append(t / YEAR)
    measured.append(stress[:, 0].mean())
    expected.append(modulus * strain_xx)
    spread = stress[:, 0].max() - stress[:, 0].min()
    print(f"t = {t/YEAR:6.0f} yr  sxx = {stress[:,0].mean()/1e6:8.2f} MPa "
          f"(expected {modulus*strain_xx/1e6:8.2f}), szz max |{np.abs(stress[:,1]).max()/1e6:.3f}| MPa, "
          f"sxx spread {spread/1e6:.3f} MPa")

err = max(abs(m - e) for m, e in zip(measured[1:], expected[1:])) / abs(expected[-1])
print(f"largest difference from the solution: {err:.2%} of the final stress")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit(0)
fig, ax = plt.subplots(figsize=(5, 3.4))
ax.plot(times, np.array(expected) / 1e6, "k-", label="elastic solution")
ax.plot(times, np.array(measured) / 1e6, "o", color="tab:red", label="DES, mean over elements")
ax.set_xlabel("time (yr)")
ax.set_ylabel(r"$\sigma_{xx}$ (MPa)")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("block-stress.png", dpi=150)
