#!/usr/bin/env python3

"""Check that a surface element's stress follows its mechanical volume change and its growth.

The Maxwell update adds K times the volumetric strain increment, trace(de), to the in-plane
mean stress of an element, as the elastic law does. With an infinite viscosity the mean stress
is then K * trace(strain). surface_volume.cfg runs five times.

Pulled at the top: the mean stress of the last frame must be K * trace(strain) in every
element, including the elements whose own volume does not change.

Pulled with a fixed mesh: the element volumes do not change, but the strain does, so the
mean stress must still be K * trace(strain).

At rest, with a ridge on top that surface diffusion reshapes: the surface elements change
volume with no deformation, so the stress must stay zero.

Pulled under the ridge: the surface move divides the stress and the strain of an element that
it makes larger by that growth, so the mean stress must stay K * trace(strain).

Pulled under the ridge with the elastic law in plane strain: that law gives the out-of-plane
stress lambda times the in-plane volumetric strain. The surface move divides the strain of an
element that it makes larger, so it must divide the out-of-plane stress as well.

column.cfg: an elastic column under gravity gets a uniform layer of sediment. A grown top
element holds its old material and new sediment, which is born at the load of the surface
where it settles: zero in air, the water pressure p under water loading. Its stress must be
the volume average, s = -p + (s_old + p) / growth on the normal stresses. Then the column
subsides as the 1-D uniaxial-strain solution says, with the modulus M = K + 4G/3: in air by
rho g D (H + D/2) / M for a layer D on a height H; under water, beyond the subsidence by the
water load alone, by (rho - rho_w) g D (H + D/2) / M. The same column in plane strain checks
the out-of-plane stress: the elastic law leaves syy - nu' (sxx + szz), nu' = lambda / (2
(lambda + G)), unchanged, so only the growth changes it, to the volume average with the
sediment's -p (1 - 2 nu').

With TI Maxwell rheology, depositing a material with a smaller viscosity ratio
must shorten the next step even when deposition precedes the usual dt update.

The same column with a surface process of the user's own (surface_process_option 101), which
moves the whole top up or down: the markers must stay in the rock. An erosion removes those
above the new surface, and a deposition adds as many sediment markers as option 102 does. That
process is source code, so this check builds and runs an executable of its own.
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
FIXED_MESH = {"[control]": "[control]\nhas_moving_mesh = no"}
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



def check_bulk(name: str, stress, strain, on_surface=None):
    """The in-plane mean stress of each element must be K * trace(strain)."""
    expected = BULK_MODULUS * (strain[:, 0] + strain[:, 1])
    require(np.abs(expected).max() > 0, f"{name}: no element has a volumetric strain")
    error = np.abs(0.5 * (stress[:, 0] + stress[:, 1]) - expected)
    worst = int(error.argmax())
    where = "" if on_surface is None else ("a surface " if on_surface[worst] else "an interior ")
    require(error[worst] <= TOLERANCE * np.abs(expected).max(),
            f"{name}: {where}element {worst} is {error[worst]:.3e} Pa from K times its "
            f"volumetric strain, {expected[worst]:.9e} Pa")


on_surface, volume, _, stress, strain = run(pulled)
require(on_surface.any() and not on_surface.all(), "no surface elements, or no others")
require(np.abs(volume[LAST] / volume[0] - 1)[on_surface].max() > 0,
        "the surface elements did not change volume")
check_bulk("pulled box", stress, strain, on_surface)

_, volume, _, stress, strain = run(edited(pulled, FIXED_MESH))
require(np.array_equal(volume[LAST], volume[0]), "fixed mesh: the element volumes changed")
check_bulk("pulled box on a fixed mesh", stress, strain)

_, volume, _, stress, _ = run(edited(pulled, AT_REST))
change = volume[LAST] / volume[0] - 1
# The ridge run changes the volume of its surface elements by about 1e-2 either way.
require(change.max() > 1e-3 and change.min() < -1e-3, "the surface did not both fill and erode")
require(np.abs(stress).max() <= TOLERANCE * BULK_MODULUS * np.abs(change).max(),
        f"box at rest: a stress of {np.abs(stress).max():.3e} Pa after its surface elements "
        f"changed volume by {change.min():.3e} to {change.max():.3e}")

_, volume, before_surface, stress, strain = run(edited(pulled, RIDGE))
# A missing division of the stress would put a grown element (growth - 1) * K trace(strain)
# off; require that to be far above TOLERANCE, as it is in this run (about 2e6 times).
growth = np.max([volume[n] / before_surface[n] for n in range(1, LAST + 1)], axis=0)
bulk = np.abs(BULK_MODULUS * (strain[:, 0] + strain[:, 1]))
require(((growth - 1) * bulk).max() > 1e3 * TOLERANCE * bulk.max(),
        "pulled under the ridge: no strained element grew enough by the surface move")
check_bulk("pulled under the ridge", stress, strain)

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

def run_column(cfg_text: str):
    """Run the column; return each frame's coordinates, velocity, stress (with syy as a last
    column), step and the connectivity and top flags."""
    with tempfile.TemporaryDirectory(prefix="des-surface-column-") as tmp:
        Path(tmp, "case.cfg").write_text(cfg_text)
        subprocess.run([str(EXE), "case.cfg"], cwd=tmp, check=True, stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
        frames = []
        for path in sorted(Path(tmp).glob("column.save.*.vtkhdf")):
            with h5py.File(path, "r") as f:
                stress = f["stress"][...]
                syy = f["stressyy"][...] if "stressyy" in f else np.zeros(len(stress))
                frames.append(dict(coord=f["coordinate"][...], vel=f["velocity"][...],
                                   stress=np.column_stack([stress, syy]),
                                   steps=int(np.ravel(f["steps"][...])[0])))
            with h5py.File(path, "r") as f:
                conn, flags = f["connectivity"][...], f["bcflag"][...]
    return frames, conn, (flags & 32) != 0     # 32: BOUNDZ1, the top


def deposition(run, column_text: str):
    """The sediment thickness of a column RUN's last frame and the subsidence of its top."""
    frames, _, top = run
    thickness = (cfg_number(column_text, "pelagic_sedimentation_rate")
                 * cfg_number(column_text, "fixed_dt") * frames[-1]["steps"])
    return thickness, thickness - frames[-1]["coord"][top, 1].mean()


column = (HERE / "column.cfg").read_text()
RHO, GRAVITY = cfg_number(column, "rho0"), cfg_number(column, "gravity")
HEIGHT, RHO_W = cfg_number(column, "zlength"), cfg_number(column, "sea_water_density")
SEA_LEVEL = 4000.0      # m above the top: a 4 km water column under water loading
C_BULK, C_SHEAR = cfg_number(column, "bulk_modulus"), cfg_number(column, "shear_modulus")
UNIAXIAL = C_BULK + 4 * C_SHEAR / 3
# The quasi-static lag and the column's 7 rows put the subsidence 0.2 % from the solution;
# a top element that keeps its mean stress puts it 8 % off, one born stress-free under water
# 400 %.
COLUMN_TOLERANCE = 0.01
UNDER_WATER = {"surf_base_level = 1e7": f"surf_base_level = {SEA_LEVEL:g}",
               "has_water_loading = no": "has_water_loading = yes"}
NO_SEDIMENT = {"pelagic_sedimentation_rate = 2e-3": "pelagic_sedimentation_rate = 0"}

thickness, sinking = deposition(run_column(column), column)
expected = RHO * GRAVITY * thickness * (HEIGHT + thickness / 2) / UNIAXIAL
require(abs(sinking / expected - 1) <= COLUMN_TOLERANCE,
        f"column in air: {thickness:g} m of sediment sinks the top {sinking:.6e} m; "
        f"the 1-D solution is {expected:.6e} m")

thickness, sinking = deposition(run_column(edited(column, UNDER_WATER)), column)
_, water_alone = deposition(run_column(edited(column, dict(UNDER_WATER, **NO_SEDIMENT))),
                            edited(column, NO_SEDIMENT))
expected = (RHO - RHO_W) * GRAVITY * thickness * (HEIGHT + thickness / 2) / UNIAXIAL
require(abs((sinking - water_alone) / expected - 1) <= COLUMN_TOLERANCE,
        f"column under water: {thickness:g} m of sediment sinks the top "
        f"{sinking - water_alone:.6e} m beyond the water load; the 1-D solution is "
        f"{expected:.6e} m")

# 40 steps of 0.5 m each, every step a frame.
PLANE = dict(UNDER_WATER, **{"is_plane_strain = no": "is_plane_strain = yes",
                             "max_steps = 20000": "max_steps = 40",
                             "output_step_interval = 20000": "output_step_interval = 1",
                             "pelagic_sedimentation_rate = 2e-3":
                             "pelagic_sedimentation_rate = 2"})
frames, conn, top = run_column(edited(column, PLANE))
step_dt = cfg_number(column, "fixed_dt")
lam = C_BULK - 2 * C_SHEAR / 3
nu = lam / (2 * (lam + C_SHEAR))


def invariant(s):
    return s[:, 3] - nu * (s[:, 0] + s[:, 1])


expected = invariant(frames[0]["stress"])
grown = np.zeros(len(conn), dtype=bool)
for n in range(1, len(frames)):
    after = area(frames[n]["coord"][conn])
    growth = after / area((frames[n - 1]["coord"] + step_dt * frames[n]["vel"])[conn])
    z = frames[n]["coord"][:, 1]
    surface = (z[conn] * top[conn]).sum(axis=1) / np.maximum(top[conn].sum(axis=1), 1)
    load = np.where(surface < SEA_LEVEL, RHO_W * GRAVITY * (SEA_LEVEL - surface), 0)
    birth = -load * (1 - 2 * nu)
    expected = np.where(growth > 1, birth + (expected - birth) / growth, expected)
    grown |= growth > 1 + 1e-6
require(grown.any(), "column in plane strain: no element grew")
error = np.abs(invariant(frames[-1]["stress"]) - expected)
worst = int(error.argmax())
require(error[worst] <= TOLERANCE * np.abs(expected).max(),
        f"column in plane strain: element {worst} has syy - nu'(sxx + szz) "
        f"{error[worst]:.3e} Pa from the volume average with the sediment, "
        f"{expected[worst]:.9e} Pa")

def check_ti_deposition_dt(column_text):
    sediment_ratio = 0.01
    viscosity = 1e9
    cfg = edited(column_text, {
        "max_steps = 20000": "max_steps = 4",
        "output_step_interval = 20000": "output_step_interval = 1",
        "has_marker_output = no": "has_marker_output = yes",
        "quality_check_step_interval = 100000":
            "quality_check_step_interval = 3\nmeshing_elem_shape = 1",
        "gravity = 10": "gravity = 0",
        "fixed_dt = 0.25": "fixed_dt = 0",
        "pelagic_sedimentation_rate = 2e-3": "pelagic_sedimentation_rate = 100",
        "rheology_type = elastic": "rheology_type = maxwell",
        "is_plane_strain = no": "is_plane_strain = yes",
        "num_materials = 1": "num_materials = 2\nmattype_sediment = 1",
        "min_viscosity = 1e30": f"min_viscosity = {viscosity:g}",
        "max_viscosity = 1e30":
            f"max_viscosity = {viscosity:g}\nti_viscosity_ratios = [1, 1, 1, {sediment_ratio}, 1, 1]",
    }) + "\n[markers]\nmarkers_per_element = 16\n"
    with tempfile.TemporaryDirectory(prefix="des-ti-deposition-") as tmp:
        folder = Path(tmp)
        (folder / "case.cfg").write_text(cfg)
        subprocess.run([str(EXE), "case.cfg"], cwd=folder, check=True, stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
        for step, deposited in ((2, False), (3, True)):
            materials = read(folder / f"column.save.{step:06d}.vtkhdf", "markerset.mattype")
            require(bool(np.any(materials == 1)) == deposited, f"unexpected sediment markers at step {step}")
        times = [read(folder / f"column.save.{step:06d}.vtkhdf", "time_sec").item() for step in (2, 3, 4)]
    # For the isotropic stiffness of this case, the Kelvin row-sum bound is 3K.
    expected_dt = viscosity / (3 * C_BULK)
    require(np.allclose(np.diff(times), [expected_dt, sediment_ratio * expected_dt],
                        rtol=TOLERANCE, atol=0), f"unexpected steps across TI deposition: {np.diff(times)}")


def build_own_process(folder: Path) -> Path:
    """Build this source tree in FOLDER with the template of option 101 filled in: a uniform
    change, at the rate that the cfg gives as surface_diffusivity. Return the executable."""
    root = HERE.parents[2]
    for path in root.iterdir():
        if path.name in ("3x3-C", "tetgen", "triangle"):
            shutil.copytree(path, folder / path.name)   # make writes their objects
        elif path.is_dir() and path.name != ".git":
            (folder / path.name).symlink_to(path)
        elif path.suffix in (".cxx", ".hpp", ".o") or path.name == "Makefile" or (
                path.name.startswith((".build-flags", ".feature-deps", ".link-flags"))):
            shutil.copy2(path, folder)
    template = "double dh = 0;\n            {\n                // dh == ....\n"
    source = (root / "bc.cxx").read_text()
    require(source.count(template) == 1, "bc.cxx has no single template of option 101")
    (folder / "bc.cxx").write_text(source.replace(
        template, template.replace("= 0;", "= var.steps ? var.surfinfo.surf_diff * var.dt : 0;")))
    make = subprocess.run(["make", "ndims=2"], cwd=folder, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    require(make.returncode == 0, f"make with option 101 filled in stops:\n{make.stdout[-3000:]}")
    return folder / "dynearthsol2d"


def check_markers_of_own_process(column_text: str):
    rate = 1e-2                     # m/s: 50 m in all
    change = rate * cfg_number(column_text, "fixed_dt") * cfg_number(column_text, "max_steps")
    still = 0.1                     # m: the column's elastic answer to the load is half of it

    def markers(exe: Path, option: int, diffusivity: float, pelagic_rate: float):
        """The first and the last frame's markers: id, genesis and height."""
        cfg = edited(column_text, {
            "has_marker_output = no": "has_marker_output = yes",
            "quality_check_step_interval = 100000": "quality_check_step_interval = 500",
            "surface_process_option = 102": f"surface_process_option = {option}",
            "surface_diffusivity = 0": f"surface_diffusivity = {diffusivity}",
            "pelagic_sedimentation_rate = 2e-3": f"pelagic_sedimentation_rate = {pelagic_rate}",
        }) + "\n[markers]\nmarkers_per_element = 20\n"
        with tempfile.TemporaryDirectory(prefix="des-own-process-") as tmp:
            Path(tmp, "case.cfg").write_text(cfg)
            subprocess.run([str(exe), "case.cfg"], cwd=tmp, check=True, stdout=subprocess.DEVNULL,
                           env=dict(os.environ, OMP_NUM_THREADS="1"))
            return [[read(path, f"markerset.{name}") for name in ("id", "genesis", "coord")]
                    for path in sorted(Path(tmp).glob("column.save.*.vtkhdf"))]

    with tempfile.TemporaryDirectory(prefix="des-own-build-") as tmp:
        exe = build_own_process(Path(tmp))
        runs = {"deposition": markers(exe, 101, rate, 0), "erosion": markers(exe, 101, -rate, 0)}
        _, genesis, _ = markers(exe, 102, 0, rate)[-1]
    expected = {"deposition": int((genesis == 2).sum()), "erosion": 0}      # 2: deposited
    require(expected["deposition"] > 0, "option 102: no sediment markers")

    for name, ((id0, _, coord0), (id1, genesis, coord1)) in runs.items():
        start = dict(zip(id0, coord0[:, 1]))
        rock = genesis == 0         # 0: there from the start
        moved = max(abs(z - start[i]) for i, z in zip(id1[rock], coord1[rock, 1]))
        require(moved <= still, f"own process, {name}: a marker moves {moved:g} m in the rock")
        top = change if name == "deposition" else -change
        kept = set(id1[rock])
        require(all((i in kept) == (z < top) for i, z in start.items() if abs(z - top) > still),
                f"own process, {name}: the markers that stay are not those below the new surface")
        deposited = coord1[genesis == 2, 1]
        require(len(deposited) == expected[name] and np.all((deposited > -still) & (deposited < change)),
                f"own process, {name}: {len(deposited)} sediment markers in the new layer, "
                f"not {expected[name]}")


check_ti_deposition_dt(column)
check_markers_of_own_process(column)
print("surface stress, the TI deposition timestep and the markers of a user's own process: PASS")
