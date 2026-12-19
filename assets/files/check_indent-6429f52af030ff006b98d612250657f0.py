#!/usr/bin/env python3
"""Check and plot the India-Asia indentation runs.

    python3 check_indent.py escape rotate [--frames 5 15 30] [-o indentation.png]

For each run and frame it prints how far India has advanced, how fast and in
which direction the block east of the indenter moves, and how far the centres
of the Sunda (n0) and western Pacific (n1) margins have moved. With -o it plots, for each
run, the plastic strain rate (the active faults) and the velocity at the
chosen frames.
"""
import argparse, math
import numpy as np, h5py

YR = 365.2422 * 86400
N0, N1 = 64, 128


def read(model, n):
    g = h5py.File(f"{model}.save.{n:06d}.vtkhdf", "r")["VTKHDF/grid"]
    x = g["Points"][()][:, :2]
    return dict(
        x=x, conn=g["Connectivity"][()].reshape(-1, 3),
        v=g["PointData/velocity averaged"][()][:, :2],
        rate=g["CellData/plastic strain-rate averaged"][()],
        flag=g["PointData/bcflag"][()],
        t=float(g["time_sec"][()].ravel()[0]) / YR / 1e6)


def report(model, frames, x_init):
    for n in frames:
        d = read(model, n)
        x, v, f = d["x"], d["v"], d["flag"]
        front = x[(f & 16) != 0, 1].mean()
        corner = x[(f & 16) != 0, 0].max()
        # the block east of the indenter: nodes 500-1000 km east of its eastern
        # corner, within 500 km north or south of the front
        blk = (x[:, 0] > corner + 500e3) & (x[:, 0] < corner + 1000e3) & (np.abs(x[:, 1] - front) < 500e3)
        vb = v[blk].mean(axis=0) * YR * 100
        az = math.degrees(math.atan2(vb[0], vb[1])) % 360
        moved = {}
        for name, b in (("Sunda", N0), ("Pacific", N1)):
            on = (f & b) != 0
            dx = (x[on].mean(axis=0) - x_init[name]) / 1e3
            moved[name] = f"{np.hypot(*dx):5.0f} km toward {math.degrees(math.atan2(dx[0], dx[1])) % 360:3.0f} deg"
        print(f"{model} {d['t']:4.0f} Myr: India advanced {front/1e3:5.0f} km; "
              f"block east of it {np.hypot(*vb):4.1f} cm/yr toward {az:3.0f} deg; "
              f"centre of the Sunda margin moved {moved['Sunda']}, of the Pacific margin {moved['Pacific']}")


def plot(models, frames, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation
    fig, axes = plt.subplots(2 * len(models), len(frames), figsize=(3.3 * len(frames) + 1.5, 6.4 * len(models)),
                             squeeze=False, layout="constrained")
    for i, model in enumerate(models):
        for k, n in enumerate(frames):
            d = read(model, n)
            x = d["x"] / 1e3
            tri = Triangulation(x[:, 0], x[:, 1], d["conn"])
            a = axes[2*i, k].tripcolor(tri, facecolors=np.log10(np.maximum(d["rate"], 1e-18)),
                                       cmap="magma", vmin=-16.5, vmax=-14)
            s = np.hypot(*d["v"].T) * YR * 100
            b = axes[2*i+1, k].tripcolor(tri, s, cmap="cividis", vmin=0, vmax=10, shading="gouraud")
            keep = np.arange(0, len(x), 25)
            axes[2*i+1, k].quiver(x[keep, 0], x[keep, 1], d["v"][keep, 0], d["v"][keep, 1], color="w",
                                  angles="xy", scale_units="xy", scale=1e-11, width=0.006)
            axes[2*i, k].set_title(f"{model}, {d['t']:.0f} Myr")
            for ax in axes[2*i:2*i+2, k]:
                ax.set_aspect("equal"); ax.set_xlim(-100, 6000); ax.set_ylim(-3600, 4100)
                ax.set_xticks([0, 2000, 4000]); ax.set_yticks([-2000, 0, 2000, 4000])
        axes[2*i, 0].set_ylabel("north (km)"); axes[2*i+1, 0].set_ylabel("north (km)")
    for ax in axes[-1]: ax.set_xlabel("east (km)")
    for i in range(len(models)):
        fig.colorbar(a, ax=axes[2*i, :].tolist(), label="log10 plastic strain rate (1/s)", shrink=0.9)
        fig.colorbar(b, ax=axes[2*i+1, :].tolist(), label="speed (cm/yr)", shrink=0.9)
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print("wrote", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("models", nargs="+")
    ap.add_argument("--frames", type=int, nargs="+", default=[5, 15, 30])
    ap.add_argument("-o", "--output")
    a = ap.parse_args()
    for m in a.models:
        d = read(m, 0)
        x_init = {name: d["x"][(d["flag"] & b) != 0].mean(axis=0) for name, b in (("Sunda", N0), ("Pacific", N1))}
        report(m, a.frames, x_init)
    if a.output:
        plot(a.models, a.frames, a.output)


if __name__ == "__main__":
    main()
