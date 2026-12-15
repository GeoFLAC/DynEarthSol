#!/usr/bin/env python3
"""Collect DES's time summaries from runs/*/run.log and plot the speedup.

Usage:  python3 timing.py [DIR]          (default DIR: runs)
Each run directory is named for its setup: ompN (N threads), mpiN (N ranks),
hRxT (R ranks of T threads), with an optional prefix (r- for restarted runs,
b- for the remeshing runs). Prints one line per run and writes speedup.png.
"""
import re, sys
from pathlib import Path

root = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")


def seconds(text):
    h, m, s = text.split(":")
    return int(h) * 3600 + int(m) * 60 + float(s)


def cores(name):
    """(ranks, threads) from a run directory name."""
    base = name.split("-")[-1]
    if m := re.fullmatch(r"omp(\d+)", base):
        return 1, int(m[1])
    if m := re.fullmatch(r"mpi(\d+)", base):
        return int(m[1]), 1
    if m := re.fullmatch(r"h(\d+)x(\d+)", base):
        return int(m[1]), int(m[2])
    return None


rows = []
for log in sorted(root.glob("*/run.log")):
    text = log.read_text(errors="replace")
    found = {k: re.search(rf"{k}\s*:\s*([\d:.]+)", text) for k in ("Execute", "Initiate", "Compute", "Remesh")}
    per_step = re.search(r"Compute\s*:.*= ([\d.]+) s/step", text)
    shape = cores(log.parent.name)
    if not (found["Execute"] and per_step and shape):
        print(f"{log.parent.name}: no time summary (did the run finish?)")
        continue
    ranks, threads = shape
    rows.append(dict(name=log.parent.name, ranks=ranks, threads=threads,
                     total=seconds(found["Execute"][1]),
                     setup=seconds(found["Initiate"][1]) if found["Initiate"] else 0.0,
                     remesh=seconds(found["Remesh"][1]) if found["Remesh"] else 0.0,
                     step=float(per_step[1])))

print(f"{'run':10s} {'ranks':>5s} {'threads':>7s} {'total s':>8s} {'setup s':>8s} {'remesh s':>8s} {'s/step':>9s}")
for r in rows:
    print(f"{r['name']:10s} {r['ranks']:5d} {r['threads']:7d} {r['total']:8.1f} {r['setup']:8.1f} "
          f"{r['remesh']:8.1f} {r['step']:9.6f}")

serial = [r for r in rows if r["name"] in ("omp1", "mpi1")]
if not serial:
    sys.exit(0)
base = serial[0]["step"]
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit(0)
fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
for label, pick, style in (("OpenMP threads", lambda r: r["name"].startswith("omp"), "o-"),
                           ("MPI ranks", lambda r: r["name"].startswith("mpi"), "s-"),
                           ("ranks x threads", lambda r: r["name"].startswith("h"), "D")):
    sel = sorted((r for r in rows if pick(r)), key=lambda r: r["ranks"] * r["threads"])
    if sel:
        ax.plot([r["ranks"] * r["threads"] for r in sel], [base / r["step"] for r in sel], style, label=label)
        if label == "ranks x threads":
            for r in sel:
                ax.annotate(f"{r['ranks']}x{r['threads']}", (r["ranks"] * r["threads"], base / r["step"]),
                            textcoords="offset points", xytext=(4, -10), fontsize=7)
ax.plot([1, 8], [1, 8], "k:", lw=1, label="ideal")
ax.axvline(8, color="gray", lw=0.8, ls="--")
ax.text(8.2, 0.6, "8 physical cores", fontsize=7, color="gray", rotation=90, va="bottom")
ax.set_xscale("log", base=2)
ax.set_xticks([1, 2, 4, 8, 16], ["1", "2", "4", "8", "16"])
ax.set_xlabel("CPU cores used (ranks x threads)")
ax.set_ylabel("speedup of a time step")
ax.legend(frameon=False, fontsize=8)
fig.savefig("speedup.png", dpi=150)
