#!/usr/bin/env python3

"""Check that a surface element's stress follows its mechanical volume change and its growth.

The Maxwell update adds K * (V/V_old - 1) to the in-plane mean stress of an element in each
step, with the volumes of the two preceding mesh updates. surface_volume.cfg runs four times.

Pulled at the top: the stress of the last frame must be K times the sum of the volume changes
before it, in every element. The surface elements grow by deformation alone, which must not
take stress from them.

At rest, with a ridge on top that surface diffusion reshapes: the surface elements change
volume with no deformation, so the stress must stay zero.

Pulled under the ridge: each step adds K times the mechanical volume change, and the surface
move then divides the stress of an element that it makes larger by that growth.

Pulled under the ridge with the elastic law in plane strain: that law gives the out-of-plane
stress lambda times the in-plane volumetric strain. The surface move divides the strain of an
element that it makes larger, so it must divide the out-of-plane stress as well.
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
RIDGE = {
    "remeshing_option = 0": "remeshing_option = 0\nmeshing_option = 90\npoly_filename = ridge.poly",
    "surface_process_option = 0": "surface_process_option = 1\nsurface_diffusivity = 1e-3",
}
AT_REST = dict(RIDGE, **{"vbc_z1 = 1": "vbc_z1 = 0"})
ELASTIC_PLANE_STRAIN = dict(RIDGE, **{"rheology_type = maxwell": "rheology_type = elastic",
                                      "is_plane_strain = no": "is_plane_strain = yes"})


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


def edited(cfg_text: str, changes: dict) -> str:
    for old, new in changes.items():
        require(cfg_text.count(old) == 1, f"surface_volume.cfg has no single '{old}'")
        cfg_text = cfg_text.replace(old, new)
    return cfg_text


def area(q):
    """The areas of the triangles with the corner coordinates Q."""
    return 0.5 * ((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1])
                  - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1]))


def run(cfg_text: str):
    """Run the case; return its surface elements, the element volumes of each frame, those of
    each step before its surface move (None for frame 0), and of the last frame the stress,
    with the out-of-plane stress as a last column (zero without plane strain), and the strain."""
    with tempfile.TemporaryDirectory(prefix="des-surface-volume-") as tmp:
        shutil.copy(HERE / "ridge.poly", tmp)
        Path(tmp, "case.cfg").write_text(cfg_text)
        subprocess.run([str(EXE), "case.cfg"], cwd=tmp, check=True, stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
        frames = [Path(tmp, f"surface-volume.save.{n:06d}.vtkhdf") for n in range(LAST + 1)]
        conn, coord = read(frames[0], "connectivity"), read(frames[0], "coordinate")
        p = [read(f, "coordinate")[conn] for f in frames]
        # A step moves the nodes by its velocity, then by the surface process.
        moved = [None] + [p[n - 1] + DT * read(frames[n], "velocity")[conn]
                          for n in range(1, LAST + 1)]
        stress, strain = read(frames[LAST], "stress"), read(frames[LAST], "strain")
        with h5py.File(frames[LAST], "r") as last:
            syy = last["stressyy"][...] if "stressyy" in last else np.zeros(len(conn))
    on_surface = (coord[conn][:, :, 1] == coord[:, 1].max()).any(axis=1)
    return (on_surface, [area(q) for q in p], [q if q is None else area(q) for q in moved],
            np.column_stack([stress, syy]), strain)


require(EXE.is_file(), f"executable not found: {EXE}")
pulled = (HERE / "surface_volume.cfg").read_text()
BULK_MODULUS = cfg_number(pulled, "bulk_modulus")
LAMBDA = BULK_MODULUS - 2 * cfg_number(pulled, "shear_modulus") / 3
LAST = int(cfg_number(pulled, "max_steps"))   # the last frame, as output_step_interval = 1
DT = cfg_number(pulled, "fixed_dt")

on_surface, volume, _, stress, _ = run(pulled)
expected = BULK_MODULUS * sum(volume[n] / volume[n - 1] - 1 for n in range(1, LAST))
require(on_surface.any() and not on_surface.all(), "no surface elements, or no others")
require(np.abs(expected[on_surface]).max() > 0, "the surface elements did not change volume")
error = np.abs(0.5 * (stress[:, 0] + stress[:, 1]) - expected)
worst = int(error.argmax())
require(error[worst] <= TOLERANCE * np.abs(expected).max(),
        f"pulled box: {'a surface' if on_surface[worst] else 'an interior'} element ({worst}) "
        f"is {error[worst]:.3e} Pa from the mean stress of its volume change, "
        f"{expected[worst]:.9e} Pa")

_, volume, _, stress, _ = run(edited(pulled, AT_REST))
change = volume[LAST] / volume[0] - 1
# The ridge run changes the volume of its surface elements by about 1e-2 either way.
require(change.max() > 1e-3 and change.min() < -1e-3, "the surface did not both fill and erode")
require(np.abs(stress).max() <= TOLERANCE * BULK_MODULUS * np.abs(change).max(),
        f"box at rest: a stress of {np.abs(stress).max():.3e} Pa after its surface elements "
        f"changed volume by {change.min():.3e} to {change.max():.3e}")

_, volume, before_surface, stress, _ = run(edited(pulled, RIDGE))
expected = np.zeros(len(stress))
undivided = np.zeros(len(stress))
for n in range(1, LAST + 1):
    if n > 1:   # the stress update of step n reads the volume change of step n - 1
        change = BULK_MODULUS * (before_surface[n - 1] / volume[n - 2] - 1)
        expected += change
        undivided += change
    expected /= np.maximum(volume[n] / before_surface[n], 1)
# In this run the growth takes up to 4e-3 of the stress of an element at the surface.
require(np.abs(expected - undivided).max() > 1e-3 * np.abs(expected).max(),
        "pulled under the ridge: no element with stress grew by the surface move")
error = np.abs(0.5 * (stress[:, 0] + stress[:, 1]) - expected)
worst = int(error.argmax())
require(error[worst] <= TOLERANCE * np.abs(expected).max(),
        f"pulled under the ridge: element {worst} is {error[worst]:.3e} Pa from the mean "
        f"stress that its volume change and its growth give, {expected[worst]:.9e} Pa")

_, volume, before_surface, stress, strain = run(edited(pulled, ELASTIC_PLANE_STRAIN))
expected = LAMBDA * (strain[:, 0] + strain[:, 1])
# A growth of more than 1e-3 makes a missing division of the stress 1e6 times TOLERANCE.
growth = np.max([volume[n] / before_surface[n] for n in range(1, LAST + 1)], axis=0)
require(np.abs(expected[growth > 1 + 1e-3]).max(initial=0) > 0,
        "elastic plane strain: no strained element grew by the surface move")
error = np.abs(stress[:, 3] - expected)
worst = int(error.argmax())
require(error[worst] <= TOLERANCE * np.abs(expected).max(),
        f"elastic plane strain: the out-of-plane stress of element {worst} is "
        f"{error[worst]:.3e} Pa from lambda times its volumetric strain, {expected[worst]:.9e} Pa")

print("stress of the surface elements follows their mechanical volume change and growth: PASS")
