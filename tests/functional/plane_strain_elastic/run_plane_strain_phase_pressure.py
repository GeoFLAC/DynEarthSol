#!/usr/bin/env python3

"""Check the pressure that the plane-strain phase-change rules read.

With mat.phase_change_pressure_option = 0 a marker reads the mean stress of its
element. In plane strain that is the mean of the three normal stresses,
P = -(sxx + syy + szz) / 3, not the in-plane mean -(sxx + szz) / 2. The box is
elastic metasediment at one temperature, shortened in z between fixed walls; at
step 10, the first phase-change step, the stress falls from the moving top to the
fixed base. The check: an element is schist exactly where its three-stress mean is
at or above the metasediment -> schist line, and some elements have the line
between their two means (else the case cannot tell the two apart).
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
MODEL = "plane-strain-phase-pressure"
METASEDIMENT, SCHIST = 0, 1
# Phase changes run on every tenth step (slow_updates_interval in dynearthsol.cxx).
STEPS = 10
# At step 10 two elements have a three-stress mean of 2.0 MPa and an in-plane mean
# of 2.7 MPa; at 741.95 K the line (metasediment_to_schist in phasechanges.cxx) is
# 2.35 MPa, midway between them.
TEMPERATURE = 741.95


def read(path: Path, dataset: str):
    with h5py.File(path, "r") as output:
        return output[dataset][...]


def schist_line(temperature: float) -> float:
    """The pressure of the metasediment -> schist line, as phasechanges.cxx gives it."""
    celsius = temperature - 273.0
    return 0.88e9 - (0.88e9 - 0.704e9) * (710.8 - celsius) / (710.8 - 662.3)


def run(run_dir: Path):
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read(CFG)
    cfg["sim"].update(modelname=MODEL, max_steps=str(STEPS), output_step_interval=str(STEPS))
    cfg["control"]["has_moving_mesh"] = "yes"
    cfg["bc"].update(surface_temperature=str(TEMPERATURE), mantle_temperature=str(TEMPERATURE))
    # Five materials with the same properties: the sediment-metamorphism switch
    # needs its four types distinct, option 3 needs a mantle that no rule starts
    # from, and only metasediment -> schist can act here.
    nmat = 5
    cfg["mat"].update(num_materials=str(nmat), phase_change_option="3",
                      phase_change_pressure_option="0", has_eclogitization="no",
                      has_serpentinization="no", has_sediment_metamorphism="yes",
                      mattype_metasediment=str(METASEDIMENT), mattype_schist=str(SCHIST),
                      mattype_sediment="2", mattype_sediment_rock="3", mattype_mantle="4")
    for key in ("rho0", "alpha", "bulk_modulus", "shear_modulus"):
        cfg["mat"][key] = "[" + ", ".join([cfg["mat"][key].strip("[]")] * nmat) + "]"
    cfg_path = run_dir / "input.cfg"
    with cfg_path.open("w") as stream:
        cfg.write(stream)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    subprocess.run([str(EXE), str(cfg_path)], cwd=run_dir, env=env, check=True)


def check(run_dir: Path):
    line = schist_line(TEMPERATURE)
    frame = run_dir / f"{MODEL}.save.000001.vtkhdf"
    stress, syy = read(frame, "stress"), read(frame, "stressyy")
    three = -(stress[:, 0] + stress[:, 1] + syy) / 3
    in_plane = -(stress[:, 0] + stress[:, 1]) / 2
    between = np.count_nonzero((three < line) & (in_plane >= line))
    if between == 0:
        raise AssertionError(f"no element has the line {line:.4e} Pa between its means")
    if not np.any(three >= line):
        raise AssertionError(f"no element reaches the line {line:.4e} Pa: nothing can convert")
    schist = read(frame, "material") == SCHIST
    wrong = np.count_nonzero(schist != (three >= line))
    if wrong:
        raise AssertionError(f"{wrong} of {schist.size} elements disagree with the "
                             f"three-stress mean and the line {line:.4e} Pa")
    print(f"{np.count_nonzero(schist)} of {schist.size} elements schist, "
          f"{between} with the line between their means")


if not EXE.is_file():
    raise FileNotFoundError(f"executable not found: {EXE}")

with tempfile.TemporaryDirectory(prefix="des-plane-strain-phase-") as tmp:
    run(Path(tmp))
    check(Path(tmp))

print("plane-strain phase-change pressure: PASS")
