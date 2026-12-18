#!/usr/bin/env python3
"""Check the restarts of the DES3D restart tutorial.

    python3 check_restart.py compare result3 result3-r 20 34
        compares the frames 20 to 34 of two runs, dataset by dataset;
        "frame id" and the wall time differ between any two runs.
    python3 check_restart.py plot result3 result3-inv 20 34 [-o inversion.png]
        plots the plastic strain at frame 20, at frame 34 of the first run and
        at frame 34 of the second, and the surface of each.
"""
import argparse

import h5py
import numpy as np

SKIP = ("frame id", "walltime")


def frame(model, n):
    return h5py.File(f"{model}.save.{n:06d}.vtkhdf", "r")


def compare(a, b, first, last):
    same = True
    for n in range(first, last + 1):
        with frame(a, n) as fa, frame(b, n) as fb:
            names, differ = [], []
            fa.visititems(lambda k, o: names.append(k) if isinstance(o, h5py.Dataset) else None)
            for k in names:
                if any(s in k for s in SKIP):
                    continue
                if k not in fb or not np.array_equal(fa[k][()], fb[k][()]):
                    differ.append(k)
            print(f"frame {n}: {len(names)} datasets, "
                  + ("identical" if not differ else f"{len(differ)} differ, e.g. {differ[0]}"))
            same &= not differ
    print("the two runs are identical" if same else "the two runs differ")
    return same


def mesh(model, n):
    with frame(model, n) as f:
        g = f["VTKHDF/grid"]
        x = g["Points"][()][:, :2] / 1e3
        conn = g["Connectivity"][()].reshape(-1, 3)
        pls = g["CellData/plastic strain"][()]
        top = np.flatnonzero(g["PointData/bcflag"][()] & 32)
        time = float(g["time_sec"][()].ravel()[0]) / (365.2422 * 86400 * 1e3)
    surface = x[top][np.argsort(x[top, 0])]
    return x, conn, pls, surface, time


def plot(a, b, first, last, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cases = [(a, first, "end of stage 1"), (a, last, "extension continued"),
             (b, last, "stage 2: shortening")]
    fig, axes = plt.subplots(4, 1, figsize=(8, 8.4), sharex=True,
                             gridspec_kw={"height_ratios": [1, 1, 1, 1.1]})
    for ax, (model, n, label) in zip(axes, cases):
        x, conn, pls, surface, time = mesh(model, n)
        im = ax.tripcolor(x[:, 0], x[:, 1], conn, facecolors=pls, vmin=0, vmax=2, cmap="viridis")
        ax.set_aspect("equal")
        ax.set_xlim(25, 75)
        ax.set_ylabel("z (km)")
        ax.set_title(f"{model}, frame {n}, {time:.0f} kyr: {label}", fontsize=10)
        axes[3].plot(surface[:, 0], surface[:, 1] * 1e3, label=f"{label} ({time:.0f} kyr)")
    fig.colorbar(im, ax=axes[:3], label="plastic strain", shrink=0.8)
    axes[3].set_ylabel("surface (m)")
    axes[3].set_xlabel("x (km)")
    axes[3].legend(fontsize=8)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=("compare", "plot"))
    p.add_argument("first_model")
    p.add_argument("second_model")
    p.add_argument("first_frame", type=int)
    p.add_argument("last_frame", type=int)
    p.add_argument("-o", "--output", default="inversion.png")
    args = p.parse_args()
    if args.mode == "compare":
        raise SystemExit(0 if compare(args.first_model, args.second_model, args.first_frame, args.last_frame) else 1)
    plot(args.first_model, args.second_model, args.first_frame, args.last_frame, args.output)


if __name__ == "__main__":
    main()
