#!/usr/bin/env python3

"""Check that a surface element's mean stress follows its mechanical volume change alone.

The Maxwell update adds K * (V/V_old - 1) to the in-plane mean stress of an element in each
step, with the volumes of the two preceding mesh updates. surface_volume.cfg runs twice.

Pulled at the top: the stress of the last frame must be K times the sum of the volume changes
before it, in every element. The surface elements grow by deformation alone, which must not
take stress from them.

At rest, with a ridge on top that surface diffusion reshapes: the surface elements change
volume with no deformation, so the stress must stay zero.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np


HERE = Path(__file__).resolve().parent
EXE = Path(sys.argv[1] if len(sys.argv) > 1 else HERE.parents[2] / "dynearthsol2d").resolve()
# Relative to the stress that a volume change gives. Round-off is near 1e-16 of it per step;
# one step's volume change, taken or dropped in error, is 1e-3 of it or more.
TOLERANCE = 1.0e-9
AT_REST = {
    "vbc_z1 = 1": "vbc_z1 = 0",
    "remeshing_option = 0": "remeshing_option = 0\nmeshing_option = 90\npoly_filename = ridge.poly",
    "surface_process_option = 0": "surface_process_option = 1\nsurface_diffusivity = 1e-3",
}


def require(ok, message: str):
    """An assert that python -O keeps."""
    if not ok:
        raise AssertionError(message)


def cfg_number(text: str, key: str) -> float:
    """The number that the line 'KEY = value' or 'KEY = [value]' of TEXT sets."""
    found = re.findall(rf"^{key}\s*=\s*\[?\s*([^\]\s]+)\s*\]?\s*$", text, re.M)
    require(len(found) == 1, f"surface_volume.cfg has no single '{key}'")
    return float(found[0])


def read(path: Path, dataset: str):
    with h5py.File(path, "r") as output:
        return output[dataset][...]


def run(cfg_text: str):
    """Run the case; return its surface elements, element volumes per frame and last stress."""
    with tempfile.TemporaryDirectory(prefix="des-surface-volume-") as tmp:
        shutil.copy(HERE / "ridge.poly", tmp)
        Path(tmp, "case.cfg").write_text(cfg_text)
        subprocess.run([str(EXE), "case.cfg"], cwd=tmp, check=True, stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
        frames = [Path(tmp, f"surface-volume.save.{n:06d}.vtkhdf") for n in range(LAST + 1)]
        conn, coord = read(frames[0], "connectivity"), read(frames[0], "coordinate")
        p = [read(f, "coordinate")[conn] for f in frames]
        stress = read(frames[LAST], "stress")
    volume = [0.5 * ((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1])
                     - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1])) for q in p]
    return (coord[conn][:, :, 1] == coord[:, 1].max()).any(axis=1), volume, stress


require(EXE.is_file(), f"executable not found: {EXE}")
pulled = (HERE / "surface_volume.cfg").read_text()
BULK_MODULUS = cfg_number(pulled, "bulk_modulus")
LAST = int(cfg_number(pulled, "max_steps"))   # the last frame, as output_step_interval = 1

on_surface, volume, stress = run(pulled)
expected = BULK_MODULUS * sum(volume[n] / volume[n - 1] - 1 for n in range(1, LAST))
require(on_surface.any() and not on_surface.all(), "no surface elements, or no others")
require(np.abs(expected[on_surface]).max() > 0, "the surface elements did not change volume")
error = np.abs(0.5 * (stress[:, 0] + stress[:, 1]) - expected)
worst = int(error.argmax())
require(error[worst] <= TOLERANCE * np.abs(expected).max(),
        f"pulled box: {'a surface' if on_surface[worst] else 'an interior'} element ({worst}) "
        f"is {error[worst]:.3e} Pa from the mean stress of its volume change, "
        f"{expected[worst]:.9e} Pa")

at_rest = pulled
for old, new in AT_REST.items():
    require(at_rest.count(old) == 1, f"surface_volume.cfg has no single '{old}'")
    at_rest = at_rest.replace(old, new)
on_surface, volume, stress = run(at_rest)
change = volume[LAST] / volume[0] - 1
# The ridge run changes the volume of its surface elements by about 1e-2 either way.
require(change.max() > 1e-3 and change.min() < -1e-3, "the surface did not both fill and erode")
require(np.abs(stress).max() <= TOLERANCE * BULK_MODULUS * np.abs(change).max(),
        f"box at rest: a stress of {np.abs(stress).max():.3e} Pa after its surface elements "
        f"changed volume by {change.min():.3e} to {change.max():.3e}")

print("mean stress of the surface elements follows their mechanical volume change: PASS")
