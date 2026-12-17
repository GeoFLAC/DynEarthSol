#!/usr/bin/env python3

"""Check the out-of-plane stress of the viscous rheologies in 2-D plane strain.

The out-of-plane deviator d = syy - (sxx + syy + szz)/3 sees zero out-of-plane
strain. The Maxwell update of each element gives

    d_new = (d_old * f1 - 2 G tr(de) / 3) * f2,

with f1 = 1 - G dt / (2 eta), f2 = 1 / (1 + G dt / (2 eta)) and tr(de) the in-plane
strain increment; the viscous law gives d = -2 eta tr(de) / (3 dt). The volume
change moves only the mean, the in-plane stress rotation keeps the trace and syy,
and the mixed-stress smoothing moves the three normal stresses together, so none
of them changes d. The two EVP materials, with and without rate-and-state
friction, are too strong to yield; each stores whichever of the Maxwell and elastic
stresses has the smaller J2, and in this loading that is the Maxwell stress (the
check fails otherwise). A last Maxwell run holds finite-density pore water
(control.fluid_mass_option = 1): its pore-pressure correction and the mixed-stress
smoothing after it also move the three normal stresses together. The drained
shear modulus evolves with porosity. Maxwell relaxation uses G_old; updating the
frame at fixed elastic strain then multiplies the deviator by G_new / G_old.
"""

import configparser
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np


HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
EXE = Path(sys.argv[1] if len(sys.argv) > 1 else REPO_ROOT / "dynearthsol2d").resolve()
CFG = HERE / "plane_strain_elastic.cfg"
MODEL = "plane-strain-viscous"
STEPS = 6           # more than one, so that the stored deviator enters the checked updates
SHEAR = 2.0e8
VISCOSITY = 4.0e8   # G dt / eta = 0.5 at dt = 1 s: the relaxation is visible each step
DT = 1.0
# Round-off relative to the largest stress: the update is exact, and the measured
# error is about 2e-16, so this leaves room only for the order of the operations.
RTOL = 1.0e-12


def read(path: Path, dataset: str):
    with h5py.File(path, "r") as output:
        return output[dataset][...]


# Finite-density pore water: one porous material, Ks = K / (1 - biot) as the input requires.
PORE_WATER = {
    "control": dict(has_hydraulic_diffusion="yes", fluid_mass_option="1",
                    has_poroelastic_pressure_feedback="yes", is_quasi_static="yes",
                    porosity_evolution_option="1", has_darcy_heat_advection="no"),
    "ic": dict(porosity_by_mattype="[0.3]", pore_pressure_option="2", pore_pressure_value="0"),
    "mat": dict(biot_coeff="[0.6]", bulk_modulus_s="[5e8]", hydraulic_perm="[1e-12]",
                fluid_bulk_modulus="[2e9]", rho0="[2650]", alpha="[0]", fluid_alpha="[2e-4]",
                heat_capacity="[1000]", fluid_heat_capacity="[4180]"),
}


def run(rheology: str, mixed_stress: bool, run_dir: Path, pore_water: bool = False):
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read(CFG)
    cfg["sim"].update(modelname=MODEL, max_steps=str(STEPS), output_step_interval="1")
    cfg["control"].update(fixed_dt=str(DT), has_moving_mesh="yes",
                          is_using_mixed_stress="yes" if mixed_stress else "no")
    # min = max viscosity fixes eta. The cohesion keeps the EVP materials from yielding:
    # 1e12 Pa is about six orders above the ~1 MPa stresses of this loading.
    cfg["mat"].update(rheology_type=rheology, min_viscosity=str(VISCOSITY),
                      max_viscosity=str(VISCOSITY), cohesion0="[1e12]", cohesion1="[1e12]")
    if pore_water:
        for section, values in PORE_WATER.items():
            cfg[section].update(values)
    cfg_path = run_dir / "input.cfg"
    with cfg_path.open("w") as stream:
        cfg.write(stream)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    subprocess.run([str(EXE), str(cfg_path)], cwd=run_dir, env=env, check=True)


def check(rheology: str, mixed_stress: bool, run_dir: Path, pore_water: bool = False):
    def deviator(path):
        stress, syy = read(path, "stress"), read(path, "stressyy")
        return syy - (stress[:, 0] + stress[:, 1] + syy) / 3

    worst, largest, largest_trace = 0.0, 0.0, 0.0
    shear = SHEAR
    if pore_water:
        shear = read(run_dir / f"{MODEL}.save.000000.vtkhdf", "drained shear modulus")
        np.testing.assert_allclose(shear, SHEAR, rtol=RTOL, atol=0)
    for frame in range(1, STEPS + 1):
        old = run_dir / f"{MODEL}.save.{frame-1:06d}.vtkhdf"
        new = run_dir / f"{MODEL}.save.{frame:06d}.vtkhdf"
        strain_change = read(new, "strain") - read(old, "strain")
        trace = strain_change[:, 0] + strain_change[:, 1]
        if rheology == "viscous":
            expected = -2 * VISCOSITY * trace / (3 * DT)
        else:
            half_step = 0.5 * shear * DT / VISCOSITY
            f1, f2 = 1 - half_step, 1 / (1 + half_step)
            expected = (deviator(old) * f1 - 2 * shear * trace / 3) * f2
            if pore_water:
                new_shear = read(new, "drained shear modulus")
                expected *= new_shear / shear
                shear = new_shear
        largest = max(largest, float(np.abs(read(new, "stress")).max()))
        largest_trace = max(largest_trace, float(np.abs(trace).max()))
        worst = max(worst, float(np.abs(deviator(new) - expected).max()))
    label = f"{rheology}{', pore water' if pore_water else ''}, mixed stress {'on' if mixed_stress else 'off'}"
    if largest_trace == 0.0:
        raise AssertionError(f"{label}: no in-plane volume change")
    if pore_water and not np.abs(read(new, "pore pressure")).max() > 0:
        raise AssertionError(f"{label}: no pore pressure")
    if pore_water and np.allclose(shear, SHEAR, rtol=RTOL, atol=0):
        raise AssertionError(f"{label}: no change in shear modulus")
    if worst > RTOL * largest:
        raise AssertionError(f"{label}: the out-of-plane deviator is {worst:.3e} Pa from "
                             f"the update, largest stress {largest:.3e} Pa")
    print(f"{label}: out-of-plane deviator within {worst / largest:.1e} of the largest stress")


if not EXE.is_file():
    raise FileNotFoundError(f"executable not found: {EXE}")

for rheology in ("maxwell", "viscous", "elasto-visco-plastic",
                 "elasto-visco-plastic-rate-state-friction"):
    for mixed_stress in (False, True):
        with tempfile.TemporaryDirectory(prefix="des-plane-strain-viscous-") as tmp:
            run(rheology, mixed_stress, Path(tmp))
            check(rheology, mixed_stress, Path(tmp))

# Finite density takes the mixed-stress smoothing after the pore-pressure correction.
with tempfile.TemporaryDirectory(prefix="des-plane-strain-viscous-") as tmp:
    run("maxwell", True, Path(tmp), pore_water=True)
    check("maxwell", True, Path(tmp), pore_water=True)

print("viscous plane-strain stress update: PASS")
