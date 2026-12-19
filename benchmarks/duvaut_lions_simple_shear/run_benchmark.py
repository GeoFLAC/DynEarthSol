#!/usr/bin/env python3
"""Duvaut-Lions simple shear against the Laghost recursion.

Runs simple_shear_dl.cfg for the six relaxation times of the Laghost simple-shear
benchmark (dt/tau = 10, 1e-2, 2e-3, 1e-3, 5e-4 and 1e-6 with dt = 1 s) and compares
the cell's shear stress with the recursion derived there for a constant-strength,
non-dilatant Mohr-Coulomb material:

    sigma_trial = sigma_n + mu v dt / H
    sigma_bar   = rate-independent return of sigma_trial
    sigma_n+1   = (sigma_trial + (dt/tau) sigma_bar) / (1 + dt/tau)

which is the stress update of the *-duvautlions rheologies, sigma = (1-w) sigma_trial
+ w sigma_bar with w = dt/(tau+dt). Laghost's 'viscosity' is this tau in seconds.
Reference: GeoFLAC/Laghost, tests/benchmarks/viscoplastic_simple_shear_test (E. Choi and
S. Lee), commit d92ec93415ebd4cbae60f0202673008ec187d262.

Also checks the strain convention after yield, for all six relaxation times: the overstress
equals 2 mu tau times the rate of the stored plastic strain kappa, whose engineering plastic
shear strain is 2 kappa. The overstress is the in-plane Mohr-circle radius less the
Mohr-Coulomb strength at the cell's mean stress, c cos(phi) - sigma_m sin(phi): unlike the
shear component alone, it does not depend on how far the cell has rotated.

Usage: run_benchmark.py --exe ../../dynearthsol2d [--workdir DIR] [--plot FILE]
"""
import argparse
import glob
import json
import os
from pathlib import Path
import subprocess
import tempfile

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
MU, COHESION, PHI, VELOCITY, HEIGHT, DT = 200e6, 1e6, 30.0, 1e-5, 1.0, 1.0
STEPS, OUTPUT_INTERVAL = 3000, 30
RATIOS = (10.0, 1e-2, 2e-3, 1e-3, 5e-4, 1e-6)  # dt/tau, as in the Laghost notebook
TOLERANCE = 1e-3       # relative L2 error of the shear stress history
CONVENTION_TOLERANCE = 5e-3


def first_yield_step():
    """The first step at which the trial stress reaches the Mohr-Coulomb surface (any tau)."""
    sin_phi = np.sin(np.radians(PHI))
    nphi = (1 + sin_phi) / (1 - sin_phi)
    for i in range(1, STEPS + 1):
        trial = i * MU * VELOCITY * DT / HEIGHT
        if -trial - trial * nphi + 2 * COHESION * np.sqrt(nphi) <= 0:
            return i
    raise AssertionError("the benchmark never yields")


def recursion(tau, nstep=STEPS):
    """Laghost's simple-shear recursion with psi = 0 (N_psi = 1)."""
    sin_phi = np.sin(np.radians(PHI))
    nphi = (1 + sin_phi) / (1 - sin_phi)
    stress = np.zeros(nstep + 1)
    ratio = DT / tau
    for i in range(1, nstep + 1):
        trial = stress[i - 1] + MU * VELOCITY * DT / HEIGHT
        fs = -trial - trial * nphi + 2 * COHESION * np.sqrt(nphi)
        if fs > 0:
            stress[i] = trial
            continue
        dbeta = fs / (2 * MU * (1 + nphi))
        returned = trial + 2 * MU * dbeta
        stress[i] = (trial + ratio * returned) / (1 + ratio)
    return stress


def run_case(exe, workdir, tau, name):
    cfg = (HERE / "simple_shear_dl.cfg").read_text()
    for key, value in {"__MODELNAME__": name, "__MAX_STEPS__": str(STEPS),
                       "__OUTPUT_STEP_INTERVAL__": str(OUTPUT_INTERVAL), "__TAU__": repr(tau)}.items():
        cfg = cfg.replace(key, value)
    (workdir / f"{name}.cfg").write_text(cfg)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    with open(workdir / f"{name}.log", "w") as log:
        subprocess.run([str(exe), f"{name}.cfg"], cwd=workdir, stdout=log, stderr=subprocess.STDOUT,
                       env=env, check=True, timeout=600)
    times, stress, over, kappa = [], [], [], []
    sin_phi, cos_phi = np.sin(np.radians(PHI)), np.cos(np.radians(PHI))
    for frame in sorted(glob.glob(str(workdir / f"{name}.save.*.vtkhdf"))):
        with h5py.File(frame, "r") as f:
            s = f["stress"][()]   # 2D: [xx, zz, xz]
            times.append(float(np.ravel(f["time_sec"][()])[0]))
            stress.append(np.mean(np.abs(s[:, 2])))
            radius = np.hypot(0.5 * (s[:, 0] - s[:, 1]), s[:, 2])
            mean = 0.5 * (s[:, 0] + s[:, 1])
            over.append(np.mean(radius - (COHESION * cos_phi - mean * sin_phi)))
            kappa.append(np.mean(f["plastic strain"][()]))
    return np.array(times), np.array(stress), np.array(over), np.array(kappa)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--plot", type=Path, help="Write a stress-history figure (needs matplotlib)")
    args = parser.parse_args()
    workdir = args.workdir or Path(tempfile.mkdtemp(prefix="dl-simple-shear-"))
    workdir.mkdir(parents=True, exist_ok=True)
    exe = args.exe.resolve()
    yield_stress = COHESION * np.cos(np.radians(PHI))

    results, curves, failures = [], [], []
    for ratio in RATIOS:
        tau = DT / ratio
        name = f"dl_ratio_{ratio:.0e}".replace("+", "")
        times, stress, overstress, kappa = run_case(exe, workdir, tau, name)
        # The run must reach the end and flow plastically after yield, or comparing the
        # frames it wrote says nothing about the Duvaut-Lions update.
        expected = np.arange(0, STEPS + 1, OUTPUT_INTERVAL) * DT
        if len(times) != len(expected) or not np.allclose(times, expected, rtol=0, atol=1e-6 * DT):
            failures.append(f"dt/tau = {ratio}: frames at {len(times)} times, expected the "
                            f"{len(expected)} outputs from 0 to {STEPS * DT:g} s")
            print(f"dt/tau = {ratio:7.0e}  incomplete run: {len(times)} of {len(expected)} frames", flush=True)
            continue
        yielded = times >= first_yield_step() * DT
        if not (np.any(yielded) and kappa[-1] > kappa[np.argmax(yielded)] and kappa[-1] > 0):
            failures.append(f"dt/tau = {ratio}: no plastic strain accumulates after yield "
                            f"(kappa {kappa[np.argmax(yielded)]:.3e} -> {kappa[-1]:.3e})")
        reference = recursion(tau)[np.rint(times / DT).astype(int)]
        error = np.linalg.norm(stress[1:] - reference[1:]) / np.linalg.norm(reference[1:])
        # Overstress against 2 mu tau d(kappa)/dt, in the last third where the band flows.
        late = slice(2 * len(times) // 3, len(times) - 1)
        rate = np.gradient(kappa, times)[late]
        over = overstress[late]
        flowing = rate > 0
        convention = (float(np.max(np.abs(over[flowing] - 2 * MU * tau * rate[flowing]) / np.abs(over[flowing])))
                      if np.any(flowing) and np.min(np.abs(over[flowing])) > 1e-9 * yield_stress
                      else None)
        if convention is None:
            failures.append(f"dt/tau = {ratio}: no overstress to check the convention with")
        results.append(dict(dt_over_tau=ratio, tau_s=tau, relative_l2_error=float(error),
                            final_stress_MPa=float(stress[-1] / 1e6),
                            convention_relative_error=convention))
        curves.append((ratio, times, stress, recursion(tau)))
        line = f"dt/tau = {ratio:7.0e}  tau = {tau:9.3g} s  rel. L2 error {error:.2e}"
        if convention is not None: line += f"  overstress vs 2 mu tau dkappa/dt {convention:.2e}"
        print(line, flush=True)
        if not error <= TOLERANCE:
            failures.append(f"dt/tau = {ratio}: error {error:.3e} > {TOLERANCE}")
        if convention is not None and not convention <= CONVENTION_TOLERANCE:
            failures.append(f"dt/tau = {ratio}: overstress convention off by {convention:.3e}")
    (workdir / "results.json").write_text(json.dumps(results, indent=1))

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 5))
        for ratio, times, stress, reference in curves:
            line, = ax.plot(np.arange(len(reference)) * DT * VELOCITY * 100, reference / 1e6, lw=1.5,
                            label=f"recursion, dt/tau = {ratio:.0e}")
            ax.plot(times * VELOCITY * 100, stress / 1e6, "o", ms=3, color=line.get_color())
        ax.set_xlabel("top displacement (cm)")
        ax.set_ylabel("shear stress (MPa)")
        ax.set_title("Duvaut-Lions simple shear: DES (dots) and Laghost recursion (lines)")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)

    if failures:
        raise SystemExit("FAIL: " + "; ".join(failures))
    print(f"PASS: {len(RATIOS)} relaxation times within {TOLERANCE:g} of the Laghost recursion "
          f"({workdir})")


if __name__ == "__main__":
    main()
