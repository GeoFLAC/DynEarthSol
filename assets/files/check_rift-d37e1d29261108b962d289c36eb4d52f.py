#!/usr/bin/env python3
"""Thermal structure and rifting: compare lithospheric rift runs.

Usage:  python3 check_rift.py MODEL [MODEL ...] [--frame N] [--source DIR]
MODEL is rift-cold or rift-warm (its .cfg must be next to it). For each model
it prints, at frame 0, the temperature at the rift centre against the
half-space cooling profile and the depths of two isotherms; after 10 frames,
how deep the viscosity stays at its cap; and at frame N (default: the last),
how deep the faults reach and the topography. Plots the profiles
(rift-profiles.png) and plastic strain with topography (rift-faults.png).
"""
import argparse, configparser, math, sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("models", nargs="+")
parser.add_argument("--frame", type=int, default=None)
parser.add_argument("--source", default="..", help="directory with Dynearthsol.py")
args = parser.parse_args()
sys.path.insert(0, args.source)
from Dynearthsol import Dynearthsol

YEAR = 365.2422 * 86400
TOP = 32                        # bcflag bit of the top surface


def numbers(text):
    return [float(v) for v in text.split("#")[0].strip(" []").split(",")]


def column(des, frame, x0, half=4e3):
    """Elements whose centres lie within half of x = x0, and their depths, shallow first."""
    xy = des.read_field(frame, "coordinate")
    conn = des.read_field(frame, "connectivity")
    xc, zc = xy[conn, 0].mean(axis=1), xy[conn, 1].mean(axis=1)
    pick = np.flatnonzero(np.abs(xc - x0) < half)
    order = np.argsort(-zc[pick])
    return pick[order], -zc[pick][order]


def surface(des, frame):
    """Top-surface nodes sorted by x, and the elevation of the far field (x < 100 km or > 400 km)."""
    xy = des.read_field(frame, "coordinate")
    top = xy[(des.read_field(frame, "bcflag").astype(int) & TOP) > 0]
    top = top[np.argsort(top[:, 0])]
    far = (top[:, 0] < 100e3) | (top[:, 0] > 400e3)
    return top, np.median(top[far, 1])


results = []
for name in args.models:
    cfg = configparser.ConfigParser(inline_comment_prefixes=("#",))
    cfg.optionxform = str
    cfg.read(name + ".cfg")
    age = numbers(cfg["ic"]["oceanic_plate_age_in_yr"])[0] * YEAR
    xmid = numbers(cfg["mesh"]["xlength"])[0] / 2
    rho, k, cp = numbers(cfg["mat"]["rho0"]), numbers(cfg["mat"]["therm_cond"])[0], numbers(cfg["mat"]["heat_capacity"])[0]
    des = Dynearthsol(name)

    # Frame 0: the geotherm DES starts from (half-space cooling with the
    # diffusivity of element 0's material), and two isotherms at the centre.
    kappa = k / (rho[int(des.read_field(0, "material")[0])] * cp)
    elems, d = column(des, 0, xmid)
    T = des.read_field(0, "temperature")[des.read_field(0, "connectivity")[elems]].mean(axis=1)
    top0, ref0 = surface(des, 0)
    d = d + ref0                                    # depth below the surface
    half_space = 273 + 1327 * np.array([math.erf(z / math.sqrt(4 * kappa * age)) for z in d])
    iso = {K: d[np.argmax(T >= K)] / 1e3 for K in (1000, 1300)}
    print(f"{name}: plate age {age/YEAR/1e6:g} Myr; kappa = {kappa:.3g} m2/s; centre temperature within "
          f"{np.abs(T-half_space).max():.0f} K of half-space cooling; 1000 K at {iso[1000]:.0f} km, "
          f"1300 K at {iso[1300]:.0f} km depth")

    # Viscosity after 10 frames, once strain rates exist: how deep is the plate at its cap?
    early = des.frames[min(10, len(des.frames) - 1)]
    e10, d10 = column(des, early, xmid)
    visc = des.read_field(early, "viscosity")[e10]
    _, ref10 = surface(des, early)
    d10 = d10 + ref10
    capped = d10[visc >= 0.99 * visc.max()]
    print(f"  at frame {early}: viscosity at its cap ({visc.max():.0e} Pa s) down to {capped.max()/1e3:.0f} km")

    # Frame N: faults and topography.
    frame = des.frames[-1] if args.frame is None else args.frame
    t = des.time[des.frames.index(frame)] / YEAR
    xy = des.read_field(frame, "coordinate")
    conn = des.read_field(frame, "connectivity")
    pls = des.read_field(frame, "plastic strain")
    top, ref = surface(des, frame)
    zc = xy[conn, 1].mean(axis=1) - ref
    flank = (top[:, 0] > 140e3) & (top[:, 0] < 360e3)
    print(f"  at {t/1e6:.1f} Myr: faults (plastic strain > 0.5) reach {-zc[pls>0.5].min()/1e3:.0f} km; "
          f"rift floor {np.min(top[:,1]-ref)/1e3:+.1f} km, highest flank {np.max(top[flank,1]-ref)/1e3:+.1f} km")
    results.append((name, age, d, T, d10, visc, xy, conn, pls, top, ref, t))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation
except ImportError:
    sys.exit(0)

fig, axs = plt.subplots(1, 2, figsize=(7, 4), sharey=True, constrained_layout=True)
for name, age, d, T, d10, visc, *_ in results:
    axs[0].plot(T, -d / 1e3, label=f"{name} ({age/YEAR/1e6:g} Myr)")
    axs[1].semilogx(visc, -d10 / 1e3, label=name)
axs[0].set_xlabel("temperature at frame 0 (K)")
axs[1].set_xlabel("viscosity at frame 10 (Pa s)")
axs[0].set_ylabel("depth below the surface (km)")
axs[0].legend(frameon=False, fontsize=8)
fig.savefig("rift-profiles.png", dpi=150)

fig = plt.figure(figsize=(6.4, 2.2 + 2.6 * len(results)), constrained_layout=True)
grid = fig.add_gridspec(1 + len(results), 1, height_ratios=[0.8] + [1] * len(results))
ax0 = fig.add_subplot(grid[0])
for i, (name, age, d, T, d10, visc, xy, conn, pls, top, ref, t) in enumerate(results):
    ax0.plot(top[:, 0] / 1e3, (top[:, 1] - ref) / 1e3, label=name)
    ax = fig.add_subplot(grid[1 + i], sharex=ax0)
    pc = ax.tripcolor(Triangulation(xy[:, 0] / 1e3, (xy[:, 1] - ref) / 1e3, conn), facecolors=pls,
                      vmin=0, vmax=1, cmap="viridis")
    ax.set_ylim(-80, 8)
    ax.set_ylabel("z (km)")
    ax.set_title(f"{name}: plastic strain after {t/1e6:.1f} Myr", fontsize=9)
    fig.colorbar(pc, ax=ax, label="plastic strain", shrink=0.9)
ax0.set_xlim(150, 350)
ax0.set_ylabel("surface (km)")
ax0.set_title("topography, relative to the far field", fontsize=9)
ax0.legend(frameon=False, fontsize=8)
ax.set_xlabel("x (km)")
fig.savefig("rift-faults.png", dpi=150)
