#!/usr/bin/env python3
"""Compare CPU MPI timestep kernels with a serial executable.

Pass an executable built on the parent commit as --serial for regression testing.
All generated configs, logs, snapshots and results.json stay under --workdir (a new
temporary directory by default). No existing run or reference is overwritten.
Both executables must use HDF5 output; full physical datasets are checked exactly,
except the sums over nodes in NODE_SUMS, which the ranks add in another order.
"""
import argparse
import copy
import json
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests/functional"))
from des_test_utils import read_config, reset_boundaries
# Output fields the current executables write that a reference from an earlier commit may lack.
ADDED_FIELDS = {"dv surface acc facets", "max_vbc_val", "max_surf_vel", "side wall support reference"}
# Sums over the nodes of a frame, which MPI adds in another order. Each order of n
# terms is within (n - 1) eps/2 of their summed sizes from the exact sum (Higham,
# Accuracy and Stability of Numerical Algorithms, 2nd ed., sec. 4.2), so two orders
# differ by at most (n - 1) eps times that size. A frame does not store the terms, so
# the larger of the reference's largest entry and the absolute exchange over
# a step (source_rate times dt) stands in for it. Opposing flows can cancel
# in every entry. Every other dataset, the fields included, must still match exactly.
NODE_SUMS = {"fluid balance", "fluid mass balance", "sensible energy balance"}
SLIP_CASES = {
    "step": (40, 10),
    "ramp": (40, 10),
    "magnitude": (1, 1),
    "subfaults": (5, 1),
    "pulse-boundary": (3, 1),
    "wide-scale": (1, 1),
}
SLIP_BAND_FRAMES = {
    "step": (False,) * 5,
    "ramp": (False, True, True, False, False),
    "subfaults": (False, True, True, True, True, False),
    "pulse-boundary": (False, False, True, False),
}
SLIP_RIGIDITY = 30e9


def command_text(command):
    # Offline CentOS compute hosts may provide Python 3.6 (before shlex.join).
    return ' '.join(shlex.quote(str(word)) for word in command)


def configure(ndims, moving, resolution, steps=196, output_interval=49):
    cfg = read_config(ROOT / "examples/core-complex-mmg.cfg", inline_comment_prefixes=("#", ";"))
    cfg["sim"].update(modelname="result", max_steps=str(steps), max_time_in_yr="1e20",
                      output_step_interval=str(output_interval),
                      output_time_interval_in_yr="1e20")
    cfg["mesh"].update(resolution=str(resolution), quality_check_step_interval="10",
                       max_boundary_distortion="1e-6" if moving else "0.2", mmg_verbose="-1")
    cfg["control"]["has_moving_mesh"] = "yes" if moving else "no"
    if ndims != 2:
        cfg["mesh"].update(xlength="10000", ylength="4000", zlength="4000")
    return cfg


def configure_local_linear_pressure(ndims):
    """Build the small layered Darcy case used to exercise rank-local fine lists."""
    cfg = read_config(ROOT / "tests/functional/pt_hydrostatic_equilibrium.cfg")
    cfg["sim"].update(modelname="result", max_steps="1", max_time_in_yr="1e20",
                      output_step_interval="1", output_time_interval_in_yr="1e20")
    cfg["mesh"].update(resolution="0.15", smallest_size="0.15", largest_size="0.15",
                       remeshing_option="0")
    cfg["control"].update(has_PT="false", gravity="0", fixed_dt="0.02",
                          has_thermal_diffusion="false", has_darcy_heat_advection="false",
                          has_thermal_pressurization="false", has_moving_mesh="false",
                          fluid_mass_option="0", has_poroelastic_pressure_feedback="false",
                          has_local_time_stepping="true", hydraulic_dt_multiplier="1")
    cfg["ic"].update(has_body_force_adjustment="false", weakzone_option="0",
                     pore_pressure_option="2", pore_pressure_value="0", mattype_option="1",
                     num_mattype_layers="2", layer_mattypes="[0, 1]",
                     mattype_layer_depths="[0.5]", porosity_by_mattype="[0.25, 0.25]")
    cfg["mat"].update(is_plane_strain=str(ndims == 2).lower(), num_materials="2",
                      biot_coeff="[1]", hydraulic_perm="[1e-10, 1e-12]",
                      fluid_bulk_modulus="1e7", fluid_visc="1e-3")
    reset_boundaries(cfg["bc"], vbc="1", vbc_val="0", stress_bc="0", hbc="0")
    cfg["bc"].update(hbc_x0="3", hbc_val_x0="-1e-7")
    cfg["debug"] = {"dt": "true"}
    return cfg


def configure_duvaut_lions(ndims, steps, output_interval):
    """Lower cohesion so the remeshed example yields during a short run."""
    cfg = configure(ndims, True, 1000, steps=steps, output_interval=output_interval)
    cfg["mat"].update(rheology_type="elasto-duvautlions", duvaut_lions_time="[1e10]",
                      cohesion0="[1e6]", cohesion1="[1e6]")
    return cfg


def check_duvaut_lions(label, reference, control):
    """Check that relaxation slows active plastic flow relative to tau = 0."""
    relaxed, unrelaxed = plastic_flow(reference), plastic_flow(control)
    if not (relaxed > 0 and relaxed < 0.5 * unrelaxed):
        raise RuntimeError(f"{label}: the case must yield and tau must slow the plastic flow; "
                           f"integrated plastic strain rate {relaxed:.3e} with tau = 1e10 s "
                           f"and {unrelaxed:.3e} with tau = 0")
    print(f"{label}: integrated plastic strain rate {relaxed:.3e} (tau = 1e10 s), "
          f"{unrelaxed:.3e} (tau = 0)", flush=True)


def plastic_flow(directory):
    """The volume-integrated plastic strain rate, summed over the frames after the first:
    positive when the run flows plastically. Unlike the plastic strain, remeshing does not
    erase it (in 3D the remeshes here lose more of the weak-zone seed than the run gains)."""
    import h5py
    import numpy as np
    total = 0.
    for path in sorted(directory.glob("result.save.*.vtkhdf"))[1:]:
        with h5py.File(path, "r") as f:
            corners = f["coordinate"][()][f["connectivity"][()].astype(int)]
            edges = corners[:, 1:, :] - corners[:, :1, :]
            size = np.abs(np.linalg.det(edges)) / (2 if edges.shape[1] == 2 else 6)
            total += float(np.sum(np.ravel(f["plastic strain-rate"][()]) * size))
    return total

def configure_slip(ndims, kind, work):
    year_seconds = 365.2422 * 86400
    steps, interval = SLIP_CASES[kind]
    cfg = configure(ndims, kind == "ramp", 1000, steps=steps, output_interval=interval)
    if kind == "wide-scale":
        cfg["mesh"].update(meshing_option="1", xlength="0.25", ylength="0.25", zlength="0.25",
                           resolution="0.25")
    length, width, depth = (float(cfg["mesh"][k]) for k in ("xlength", "ylength", "zlength"))
    center = [length / 2, width / 2, -depth / 2] if ndims == 3 else [length / 2, -depth / 2]
    cfg["slip_source"] = dict(slip_option="1", slip_start_time_in_yr="0",
                         slip_duration_in_yr="0",
                         band_halfwidth="1.0", patch_center=str(center),
                         patch_strike="0", patch_dip="45", patch_rake="90",
                         patch_length=str(width / 2), patch_width=str(depth / 2),
                         patch_slip="1.0")
    expected_moment = None
    if kind != "step":
        cfg["control"]["fixed_dt"] = "6e6"
    if kind == "ramp":
        cfg["slip_source"].update(slip_start_time_in_yr="0.1", slip_duration_in_yr="4.5")
    if kind in ("magnitude", "subfaults", "pulse-boundary", "wide-scale"):
        # In the limit dt << h / c, particle motion and objective rotation are
        # negligible while the prescribed ramp still applies its full increment.
        cfg["control"].update(gravity="0", surface_process_option="0",
                              is_quasi_static="no", inertial_scaling="1", fixed_dt="1e-6")
        cfg["bc"].update(vbc_val_x0="0", vbc_val_x1="0")
        cfg["ic"]["weakzone_option"] = "0"
        cfg["mat"].update(rheology_type="elastic", shear_modulus=f"[{SLIP_RIGIDITY}]")
    if kind in ("magnitude", "pulse-boundary"):
        magnitude = 4.5
        cfg["slip_source"].update(slip_option="2", magnitude=str(magnitude), hypocenter=str(center))
        for key in ("patch_center", "patch_length", "patch_width", "patch_slip"):
            del cfg["slip_source"][key]
        expected_moment = 10**(1.5 * magnitude + 9.1)
        if ndims == 2:
            # Plane strain reports moment per unit strike length. Use the Wells and
            # Coppersmith reverse-fault rupture length in metres (table 2A).
            expected_moment /= 1e3 * 10**(-2.42 + 0.58 * magnitude)
    if kind == "pulse-boundary":
        dt = 0.01
        # Reconstructing the start of step 3 gives a time one ULP below step 2's end.
        cfg['control']['fixed_dt'] = repr(dt)
        cfg['slip_source']['slip_start_time_in_yr'] = repr((dt + dt + dt - dt) / year_seconds)
    if kind == "wide-scale":
        cfg["control"]["fixed_dt"] = "1e-12"
        length, width = ("1e154", "1e154") if ndims == 3 else ("1", "1e308")
        cfg["slip_source"].update(patch_length=length, patch_width=width, patch_slip="1e-310")
        expected_moment = SLIP_RIGIDITY * 0.01
    if kind == "subfaults":
        table = work / f"slip-{kind}-{ndims}d.txt"
        patch_length, patch_width = width / 2, depth / 2
        table.write_text(f"{center[0]} {width / 2} {-depth / 2} 0 45 90 1 {patch_length} {patch_width}\n"
                         f"{center[0] + 500} {width / 2} {-depth / 2} 0 45 90 0.5 {patch_length} {patch_width}\n")
        cfg["slip_source"] = dict(slip_option="3", subfault_filename=str(table),
                             slip_start_time_in_yr=str(0.5e-6 / year_seconds),
                             slip_duration_in_yr=str(3e-6 / year_seconds))
        expected_moment = SLIP_RIGIDITY * patch_width * 1.5 * (patch_length if ndims == 3 else 1)
    return cfg, expected_moment


def execute(command, directory, env, logname="run.log", expected_failure=False, timeout=180):
    start = time.perf_counter()
    with (directory / logname).open("w") as log:
        process = subprocess.Popen(command, cwd=directory, env=env, stdout=log,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        try:
            returncode = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGTERM)
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
            raise RuntimeError(f"Timed out: {command_text(command)}; log: {directory / logname}")
    elapsed = time.perf_counter() - start
    log = (directory / logname).read_text()
    if bool(returncode) != expected_failure:
        raise RuntimeError(f"Command returned {returncode}: {command_text(command)}\n"
                           f"{log[-5000:]}")
    return log, elapsed


def stop_early(command, directory, cfg, env, signum=None, delay=0.0):
    """Run cfg in directory until signum, sent to rank zero delay seconds after the first regular
    frame, or until its wall time ends it: exit 70. Returns the last value of each manifest field."""
    directory.mkdir()
    with (directory / "model.cfg").open("w") as f:
        cfg.write(f)

    def fields():
        # A run that failed early can have no manifest.
        manifest = directory / "result.manifest"
        lines = manifest.read_text().splitlines() if manifest.is_file() else []
        return dict(line.split(" = ", 1) for line in lines if " = " in line)

    def failure(what):
        return RuntimeError(f"{directory.name}: {what}; last step {fields().get('last_step', 'unknown')}, log:\n"
                            f"{(directory / 'run.log').read_text(errors='replace')[-3000:]}")

    with (directory / "run.log").open("w") as stream:
        process = subprocess.Popen(command + ["model.cfg"], cwd=directory, env=env, stdout=stream,
                                   stderr=subprocess.STDOUT)
        try:
            if signum:
                while process.poll() is None and not (directory / "result.save.000001.vtkhdf").is_file():
                    time.sleep(0.05)
                time.sleep(delay)
                if process.poll() is not None:
                    raise failure(f"the run ended with {process.returncode} before the signal")
                os.kill(int(fields()["pid"]), signum)
            returncode = process.wait(timeout=60)
        except subprocess.TimeoutExpired:
            raise failure("the run did not end within 60 s")
        finally:
            process.kill()
    reason = f"signal {signum.name}" if signum else "walltime"
    end = fields()
    if returncode != 70 or end.get("stopped_by") != reason or end.get("time_loop") != "passed":
        raise failure(f"the early stop by {reason} returned {returncode}")
    return end


def compare_physical_hdf5(reference, current, frame, prefix="result", finite=True,
                          groups=("VTKHDF", "Checkpoint"), source_rate=0.0):
    # source_rate: the sum of absolute nodal rates in the units of the balance
    # per second (mass for finite density, otherwise volume).
    import h5py
    import numpy as np

    name = f"{prefix}.save.{frame:06d}.vtkhdf"
    with h5py.File(reference / name) as old, h5py.File(current / name) as new:
        def datasets(file):
            found = {}
            def visit(path, obj):
                # /provenance names the run, its cfg and its build, which differ between the two.
                if (isinstance(obj, h5py.Dataset) and path.split("/")[-1] not in ("walltime_sec", "frame id")
                        and not obj.name.startswith("/provenance/")):
                    found[obj.name] = obj
            for group in groups:
                if group in file:
                    file[group].visititems(visit)
            return found
        left, right = datasets(old), datasets(new)
        # A reference from an older executable lacks the fields added since; compare the rest.
        right = {path: data for path, data in right.items()
                 if path in left or path.split("/")[-1] not in ADDED_FIELDS}
        if not left or left.keys() != right.keys():
            raise RuntimeError(f"Physical HDF5 dataset sets differ in frame {frame}")
        rounded = {}
        for path in left:
            a, b = left[path][()], right[path][()]
            if a.shape != b.shape or a.dtype != b.dtype:
                raise RuntimeError(f"Shape or dtype differs: frame {frame}, {path}")
            if finite and a.dtype.kind in "fc" and (not np.isfinite(a).all() or not np.isfinite(b).all()):
                raise RuntimeError(f"Non-finite physical data: frame {frame}, {path}")
            if a.tobytes() == b.tobytes():
                continue
            if path.split("/")[-1] not in NODE_SUMS:
                raise RuntimeError(f"Physical data differ: frame {frame}, {path}")
            nodes = int(old["nnode"][0])
            difference = float(np.max(np.abs(a - b)))
            size = max(float(np.max(np.abs(a))), source_rate * float(old["last step dt"][0]))
            tolerance = (nodes - 1) * float(np.finfo(a.dtype).eps) * size
            if not difference <= tolerance:
                raise RuntimeError(f"Node sum differs by {difference:.3g} > {tolerance:.3g}: "
                                   f"frame {frame}, {path}")
            rounded[path] = dict(difference=difference, tolerance=tolerance)
        report = dict(frame=frame, bit_exact=not rounded, datasets=sorted(left), rounded=rounded)
        (current / f"full-compare-{frame}.json").write_text(json.dumps(report, indent=2) + "\n")
        return not rounded


def compare_local_pressure_state(reference, current, frame):
    """Compare checkpoint state and nodal pressure without mesh-quality diagnostics."""
    import h5py
    import numpy as np

    # A tolerated node-sum rounding difference is recorded and returns False;
    # an out-of-tolerance difference raises and fails this check.
    compare_physical_hdf5(reference, current, frame, groups=("Checkpoint",), source_rate=1e-7)
    name = f"result.save.{frame:06d}.vtkhdf"
    with h5py.File(reference / name) as old, h5py.File(current / name) as new:
        pressure = "VTKHDF/grid/PointData/pore pressure"
        return np.array_equal(old[pressure][()], new[pressure][()])


def compare(reference, current, frame, env, source_rate=0.0):
    # The standard comparator checks invariants and selected coordinates; also check
    # complete vectors/tensors, connectivity, material fields, force and marker records.
    exact = compare_physical_hdf5(reference, current, frame, source_rate=source_rate)
    log, _ = execute([sys.executable, str(ROOT / "benchmarks-cores/compare.py"),
                      str(reference / "result"), str(current / "result"), str(frame)],
                     current, env, f"compare-{frame}.log")
    return exact and "Status: BIT-EXACT" in log


def check_slip_source(directory, ndims, frames, source, rigidity, expected_moment, *, kind=None):
    """Check integrated moment and applied elastic strain on a fixed, homogeneous mesh."""
    import h5py
    import numpy as np

    band_frame = next((i for i, active in enumerate(SLIP_BAND_FRAMES.get(kind, ())) if active), 1)
    with h5py.File(directory / f"result.save.{band_frame:06d}.vtkhdf", "r") as output:
        band = output["Checkpoint/prescribed slip eigenstrain"][()]
        volume = output["Checkpoint/volume_old"][()]
    tensor_norm = np.sqrt(np.sum(band[:, :ndims]**2, axis=1)
                          + 2 * np.sum(band[:, ndims:]**2, axis=1))
    moment = np.sqrt(2) * rigidity * (volume @ tensor_norm)
    np.testing.assert_allclose(moment, expected_moment, rtol=1e-12, atol=0)

    with h5py.File(directory / "result.save.000000.vtkhdf", "r") as initial:
        initial_elastic = initial["strain"][()] - initial["stress"][()] / (2 * rigidity)
    start = float(source["slip_start_time_in_yr"])
    duration = float(source["slip_duration_in_yr"])
    for frame in frames:
        with h5py.File(directory / f"result.save.{frame:06d}.vtkhdf", "r") as output:
            time = output["time_yr"][0]
            applied = output["strain"][()] - output["stress"][()] / (2 * rigidity) - initial_elastic
        # Remove the isotropic stress term, which is unrelated to shear eigenstrain.
        applied[:, :ndims] -= applied[:, :ndims].mean(axis=1, keepdims=True)
        fraction = np.clip((time - start) / duration, 0, 1) if duration else float(time > start)
        if kind == "pulse-boundary":
            # With finite dt, stress rotation perturbs the tensor components. The
            # projection onto the band measures the cumulative pulse amplitude.
            amplitude = np.vdot(applied, band) / np.vdot(band, band)
            np.testing.assert_allclose(amplitude, fraction, rtol=2e-6, atol=1e-12)
        else:
            np.testing.assert_allclose(applied, fraction * band, rtol=1e-10,
                                       atol=1e-12 * np.max(np.abs(band)))
    return moment


def check_slip_band_frames(directory, expected):
    import h5py

    for frame, present in enumerate(expected):
        with h5py.File(directory / f"result.save.{frame:06d}.vtkhdf", "r") as output:
            if ("prescribed slip eigenstrain" in output["Checkpoint"]) != present:
                raise RuntimeError(f"Unexpected slip band state in {directory.name}, frame {frame}")


def check_slip_ramp_clock(ndims, work, run, executable, ranks=None, *, method="explicit"):
    from shutil import copyfile

    import h5py
    import numpy as np

    year = 365.2422 * 86400
    time = 1e14
    dt = float(np.spacing(time))
    name = f"slip-ramp-clock-{ndims}d-{method}-" + ("serial" if ranks is None else f"mpi{ranks}")
    cfg, _ = configure_slip(ndims, "pulse-boundary", work)
    cfg["control"].update(has_PT="yes" if method == "pt" else "no", PT_option="1",
                          has_thermal_diffusion="no", has_hydraulic_diffusion="no", fixed_dt=repr(time))
    cfg["sim"]["max_steps"] = "1"
    cfg["slip_source"].update(slip_start_time_in_yr=repr(time / year), slip_duration_in_yr=repr(1.25 * dt / year))
    seed, _ = run(name + "-seed", cfg, executable, ranks)
    with h5py.File(seed / "result.save.000001.vtkhdf") as saved:
        assert saved["time_sec"][0] == time
        initial = saved["strain"][()] - saved["stress"][()] / (2 * SLIP_RIGIDITY)
    cfg["control"]["fixed_dt"] = repr(dt)
    cfg["sim"].update(max_steps="3", is_restarting="yes", restarting_from_frame="1",
                      restarting_from_modelname=str(seed / "result"))
    reference, _ = run(name, cfg, executable, ranks)
    with h5py.File(reference / "result.save.000002.vtkhdf") as saved:
        assert int(saved["Checkpoint/prescribed slip source size"][0]) > 0
        band = saved["Checkpoint/prescribed slip eigenstrain"][()]
    for step, fraction in ((2, 0.8), (3, 1)):
        with h5py.File(reference / f"result.save.{step:06d}.vtkhdf") as saved:
            assert saved["time_sec"][0] == time + (step - 1) * dt
            applied = saved["strain"][()] - saved["stress"][()] / (2 * SLIP_RIGIDITY) - initial
        applied[:, :ndims] -= applied[:, :ndims].mean(axis=1, keepdims=True)
        np.testing.assert_allclose(np.vdot(applied, band) / np.vdot(band, band), fraction,
                                   rtol=2e-6, atol=1e-12)
    cfg["sim"].update(restarting_from_frame="2", restarting_from_modelname=str(reference / "result"))
    resumed, _ = run(name + "-resumed", cfg, executable, ranks)
    compare_physical_hdf5(reference, resumed, 3)
    if method == "explicit":
        invalid = work / (name + "-invalid-band")
        invalid.mkdir()
        filename = "result.save.000002.vtkhdf"
        copyfile(reference / filename, invalid / filename)
        with h5py.File(invalid / filename, "r+") as saved:
            saved["Checkpoint/prescribed slip eigenstrain"][0, 0] = np.inf
        cfg["sim"].update(max_steps="2", restarting_from_modelname=str(invalid / "result"))
        rejected, _ = run(name + "-invalid-restart", cfg, executable, ranks, expected_failure=True)
        log = (rejected / "run.log").read_text()
        assert "[DES exit 22]" in log and "nonfinite prescribed slip eigenstrain" in log
        assert not list(rejected.glob("*.vtkhdf"))
    return reference


def metrics(log, elapsed):
    data = {"wall_with_launcher_s": elapsed}
    # The simulation timer excludes MPI initialization and launcher startup.
    match = re.search(r"Execute\s*:\s*(\d+):(\d+):([\d.]+)", log)
    if match:
        data["simulation_s"] = 3600*int(match[1]) + 60*int(match[2]) + float(match[3])
    data["kernels"] = {name: dict(calls=int(calls), seconds=float(seconds))
                       for name, calls, seconds in re.findall(
                           r"\[mpi\]\[kernel\] name=(\w+) calls=(\d+) seconds=([\d.eE+-]+)", log)}
    data["ownership_reports"] = log.count("[mpi][partition]")
    match = re.search(r"\[mpi\]\[communication\] (.*)", log)
    if match:
        data["communication"] = {k: float(v) for k,v in re.findall(r"(\w+)=([\d.eE+-]+)",match[1])}
    data["remeshes"] = log.count("Remeshing starts")
    data["rank_profile"] = []
    for line in re.findall(r"\[mpi\]\[rank-profile\] (.*)",log):
        row=dict(re.findall(r"(\w+)=(\S+)",line))
        data["rank_profile"].append({k:(v if k=="operation" else float(v)) for k,v in row.items()})
    return data


def check_pore_histories(args, executables, work, env, results, run):
    sys.path.insert(0, str(ROOT / "tests/functional/hydromechanics"))
    import h5py
    import check_mass
    import check_plastic_content
    import check_recovery

    for ndims in ((2, 3) if args.serial3d else (2,)):
        suffix = "" if ndims == 2 else "3d"
        for case in ("recovery", "opening", "pt-opening-heat", "pt-frame"):
            if case == "recovery":
                cfg = check_recovery.configuration("explicit", 10, sealed=True)
                cfg["control"].update(has_thermal_diffusion="true", has_shear_heating="true",
                                      has_darcy_heat_advection="true", has_thermal_pressurization="true")
                cfg["bc"].update(surface_temperature="293", mantle_temperature="293", vbc_val_z1="-.01")
                cfg["mat"]["fluid_alpha"] = "0.0002"
                required = {"PoreStart", "Porosity", "ShearHeat", "Temperature"}
            elif case == "pt-frame":
                # A three-way partition of this unit cell can leave the
                # checkpoint writer empty. Pressure must still be consumed.
                cfg = check_mass.configuration()
                cfg["sim"]["has_marker_output"] = "true"
                cfg["bc"]["vbc_val_z1"] = "-.001"
                required = {"PoreStart", "PhysicalPT", "FluidStep"}
            else:
                cfg = check_plastic_content.configuration("pt" if case == "pt-opening-heat" else "explicit", 10)
                cfg["control"].update(fluid_mass_option="1", porosity_evolution_option="2",
                                      is_using_mixed_stress="true")
                cfg["bc"].update(vbc_val_z1="-.02", hbc_x0="2", hbc_val_x0="8000")
                cfg["ic"]["porosity_by_mattype"] = "[0]"
                cfg["mat"].update(permeability_evolution_option="1", hydraulic_perm="[1e-9]",
                                  biot_coeff="[0]", permeability_reference_porosity="[0.2]")
                required = {"PoreStart", "FluidStep"}
                if case == "pt-opening-heat":
                    cfg["control"].update(has_thermal_diffusion="true", has_darcy_heat_advection="true",
                                          has_thermal_pressurization="true")
                    cfg["ic"].update(temperature_option="4", temperature_background="273",
                                     temperature_anomaly_amplitude="0")
                    cfg["bc"].update(surface_temperature="273", mantle_temperature="273")
                    cfg["mat"].update(alpha="[3e-5]", fluid_alpha=".0002", heat_capacity="[1000]",
                                      fluid_heat_capacity="4180")
                    required.add("PhysicalPT")
            cfg["sim"].update(modelname="result", max_steps="40", output_step_interval="10")
            label = f"pore-{case}-{ndims}d"
            reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
            with h5py.File(reference / "result.save.000002.vtkhdf") as checkpoint:
                history = "pore dilation" if case == "recovery" else "fluid mass"
                if not (checkpoint[history][:] > 0).any():
                    raise RuntimeError(f"{label}: no {history} at restart")
            for ranks in (3, 2):
                if ranks == 2:
                    cfg["sim"].update(is_restarting="yes", restarting_from_modelname=str(current / "result"),
                                      restarting_from_frame="2")
                current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
                if case == "pt-frame":
                    with h5py.File(current / "result.save.000004.vtkhdf") as checkpoint:
                        assert checkpoint["Checkpoint/hydraulic pressure consumed"][0] == 1
                if not required.issubset(timing["kernels"]):
                    raise RuntimeError(f"{label}: missing distributed pore updates")
                frames = range(1, 5) if ranks == 3 else (3, 4)
                if case == "pt-opening-heat":
                    # Use the PT force scale for residuals in this loaded plastic cell.
                    from run_pt_mpi import compare_outputs
                    report = compare_outputs(reference, current, rtol=1e-8, atol=1e-12, frames=frames)
                    exact = report["bit_exact"]
                else:
                    exact = all([compare(reference, current, frame, env) for frame in frames])
                results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact, timing=timing))
            print(f"{label}: MPI and repartitioned restart passed", flush=True)

        label = f"pore-draining-{ndims}d"
        reference = work / (label + "-parent")
        cfg, exchange_rate = check_mass.draining_history(executables["serial" + suffix], reference)
        current, timing = run(label + "-mpi2", cfg, executables["mpi" + suffix], 2)
        log = (current / "run.log").read_text()
        limited = re.search(r"Hydraulic donor-limited RKL2 stages at step 1: ([1-9]\d*)", log)
        if "FluidStep" not in timing["kernels"] or not limited:
            raise RuntimeError(f"{label}: distributed step did not update the limited flux history")
        exact = compare(reference, current, 1, env, exchange_rate)
        results["checks"].append(dict(case=label, ranks=2, bit_exact=exact, timing=timing))
        print(f"{label}: {limited[1]} donor-limited RKL2 stages, water balance passed", flush=True)

        # Refine after the first heat update. Both the size and numbering
        # of the temperature baseline change with the mesh.
        cfg = read_config(ROOT / "tests/functional/pt_remesh_restart.cfg", inline_comment_prefixes=("#", ";"))
        cfg["sim"].update(modelname="result", max_steps="2")
        cfg["control"].update(porosity_evolution_option="1", PT_absolute_tolerance="1e-8",
                              has_thermal_diffusion="true")
        cfg["mat"]["permeability_evolution_option"] = "1"
        label = f"pore-remesh-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        current, timing = run(label + "-mpi2", cfg, executables["mpi" + suffix], 2)
        if not timing["remeshes"]:
            raise RuntimeError(f"{label}: expected mesh refinement")
        frames = sorted(int(p.name.split(".")[-2]) for p in reference.glob("result.save.*.vtkhdf"))
        exact = all([compare(reference, current, frame, env) for frame in frames])
        results["checks"].append(dict(case=label, ranks=2, bit_exact=exact, timing=timing))
        print(f"{label}: {timing['remeshes']} remeshes passed", flush=True)


def check_unsaturated_flow(args, executables, env, results, run):
    unsaturated = [("fixed", 2), ("remesh", 2), ("weighted", 2), ("inertia", 2),
                   ("layer", 2), ("unused", 2)]
    if args.serial3d:
        unsaturated.append(("fixed", 3))
    for variant, ndims in unsaturated:
        moving = variant == "remesh"
        cfg = configure(ndims, moving, 1000, steps=20 if moving else 8, output_interval=5 if moving else 2)
        cfg["control"]["has_hydraulic_diffusion"] = "yes"
        cfg["ic"].update(porosity_by_mattype="[0.1]", hydrostatic_head="-3000")
        cfg["mat"].update(hydraulic_perm="[1e-16]", pore_saturation_option="[1]",
                          pore_saturation_alpha="[1e-6]", pore_saturation_n="[1.6]",
                          pore_saturation_residual="[0.1]")
        cfg["bc"].update(hbc_z1="3", hbc_val_z1="-1e-10")
        if variant in ("layer", "unused"):
            # One partition can be entirely saturated. Both ranks must
            # exchange the same hydraulic fields, even when the layer is absent.
            cfg["mesh"].update(xlength="4000", zlength="20000")
            cfg["ic"].update(mattype_option="1", num_mattype_layers="2",
                             layer_mattypes="[1,0]" if variant == "layer" else "[0,0]",
                             mattype_layer_depths="[0.1]", porosity_by_mattype="[0.1,0.1]")
            cfg["mat"].update(num_materials="2", pore_saturation_option="[0,1]")
        if variant == "weighted":
            cfg["mat"]["pore_saturation_storage_option"] = "1"
        if variant == "inertia":
            cfg["control"].update(is_quasi_static="no", fixed_dt="0")
        label = f"unsaturated-{variant}-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" if ndims == 2 else "serial3d"])
        current, timing = run(label + "-mpi2", cfg, executables["mpi" if ndims == 2 else "mpi3d"], 2)
        if moving and timing["remeshes"] == 0:
            raise RuntimeError(f"{label}: the run did not remesh")
        frames = sorted(int(p.name.split(".")[-2]) for p in reference.glob("result.save.*.vtkhdf"))
        exact = all([compare(reference, current, frame, env) for frame in frames])
        results["checks"].append(dict(case=label, ranks=2, frames=frames, bit_exact=exact, timing=timing))
        print(f"{label}: {'bit-exact' if exact else 'within rounding of the node sums'} "
              f"({len(frames)} frames)", flush=True)


def check_surface_water(executables, work, env, results, run):
    sys.path.insert(0, str(ROOT / "tests/functional/hydromechanics"))
    import h5py
    import check_plastic_content

    # Surface diffusion of a slope with finite-density water, gravity and two rocks of different
    # density and heat capacity. The isostasy adjustment mixes sediment into the material
    # fractions before the ranks receive the fields, and the ranks rebuild the solid inventory
    # from them. Each surface exchange sends the new nodal volumes to the ghost nodes. The side
    # where sediment settles pushes, so the growing top elements carry plastic pore content,
    # which root dilutes and sends back to the ranks.
    poly = work / "surface-water.poly"
    poly.write_text("4 2 0 0\n0 0 -1\n1 1 -1\n2 1 .15\n3 0 0\n4 1\n0 0 1 16\n1 1 2 2\n2 2 3 32\n3 3 0 1\n"
                    "0\n1\n0 .5 -.5 0 -1\n")
    cfg = check_plastic_content.moving_surface_configuration("explicit", 1)
    cfg["sim"].update(modelname="result", max_steps="4", output_step_interval="1")
    cfg["mesh"].update(meshing_option="90", meshing_elem_shape="0", poly_filename=str(poly),
                       xlength="1", zlength="1", resolution=".1", smallest_size=".01", largest_size="1",
                       quality_check_step_interval="1000")
    dt = .001
    cfg["control"].update(fluid_mass_option="1", porosity_evolution_option="2", surface_diffusivity="8",
                          gravity="10", fixed_dt=repr(dt), has_thermal_diffusion="true",
                          has_darcy_heat_advection="true", has_thermal_pressurization="true")
    reset_boundaries(cfg["bc"], tbc="0", hbc="0")
    cfg["bc"].update(vbc_val_x0=".1", vbc_val_z1="0", surface_temperature="273",
                     mantle_temperature="273", hbc_z1="2", hbc_val_z1="0")
    cfg["ic"].update(pore_pressure_option="2", pore_pressure_value="0", temperature_option="4",
                     temperature_background="273", temperature_anomaly_amplitude="0",
                     isostasy_adjustment_time_in_yr=repr(20.5*dt/(365.2422*86400)), mattype_option="1",
                     layer_mattypes="[0,1]", mattype_layer_depths="[.5]", num_mattype_layers="2",
                     porosity_by_mattype="[.25,.25]")
    cfg["mat"].update(num_materials="2", mattype_sediment="1", rheology_type="elasto-plastic",
                      rho0="[2600,3200]", heat_capacity="[800,1600]", alpha="[3e-5,3e-5]",
                      therm_cond="[2,2]", hydraulic_perm="[1e-10,1e-10]", biot_coeff="[.8,.8]",
                      cohesion0="[.1,.1]", cohesion1="[.1,.1]", dilation_angle0="[5,5]",
                      dilation_angle1="[5,5]", fluid_rho0="1000", fluid_alpha=".0002",
                      fluid_heat_capacity="4180", fluid_visc=".001")
    label = "surface-water"
    reference, _ = run(label + "-parent", cfg, executables["serial"])
    with h5py.File(reference / "result.save.000004.vtkhdf") as checkpoint:
        if not (checkpoint["plastic pore content"][:] != 0).any():
            raise RuntimeError(f"{label}: no plastic pore content")
    for ranks in (3, 4):
        current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi"], ranks)
        if not {"FluidContent", "SurfaceExchange", "FluidStep"}.issubset(timing["kernels"]):
            raise RuntimeError(f"{label}: missing distributed surface exchange")
        exact = all([compare(reference, current, frame, env) for frame in range(5)])
        results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact, timing=timing))
        print(f"{label}: ranks={ranks}: {'bit-exact' if exact else 'within rounding of the node sums'}",
              flush=True)


def check_pore_weight(args, executables, work, env, results, run):
    sys.path.insert(0, str(ROOT / "tests/functional/hydromechanics"))
    import check_mass

    for ndims in ((2, 3) if args.serial3d else (2,)):
        suffix = "" if ndims == 2 else "3d"
        cfg = check_mass.configuration()
        cfg["sim"]["has_marker_output"] = "true"
        size = ".035" if ndims == 2 else ".25"
        cfg["mesh"].update(resolution=size, largest_size=size, smallest_size=size)
        cfg["control"].update(has_PT="false", is_quasi_static="true", has_moving_mesh="true",
                              gravity="10", fixed_dt=".01")
        cfg["bc"]["vbc_val_z1"] = "-.001"
        cfg["sim"].update(modelname="result", max_steps="40", output_step_interval="10")
        label = f"pore-weight-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        current, timing = run(label + "-mpi2", cfg, executables["mpi" + suffix], 2)
        required = {"PoreStart", "FluidStep"}
        if not required.issubset(timing["kernels"]):
            raise RuntimeError(f"{label}: missing distributed pore updates")
        frames = sorted(int(p.name.split(".")[-2]) for p in reference.glob("result.save.*.vtkhdf"))
        exact = all([compare(reference, current, frame, env) for frame in frames])
        results["checks"].append(dict(case=label, ranks=2, frames=frames, bit_exact=exact, timing=timing))
        print(f"{label}: {'bit-exact' if exact else 'within rounding of the node sums'} "
              f"({len(frames)} frames)", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serial", type=Path, required=True)
    parser.add_argument("--mpi", type=Path, required=True)
    parser.add_argument("--serial3d", type=Path)
    parser.add_argument("--mpi3d", type=Path)
    parser.add_argument("--launcher", default="mpiexec", help="Launcher and optional arguments")
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--ranks", type=int, nargs="+", default=[1,2,3,4,6,8])
    args = parser.parse_args()
    if bool(args.serial3d) != bool(args.mpi3d):
        parser.error("--serial3d and --mpi3d must be provided together")
    if not args.ranks or min(args.ranks) < 1 or len(set(args.ranks)) != len(args.ranks):
        parser.error("--ranks must contain distinct positive process counts")
    executables = {"serial": args.serial.resolve(), "mpi": args.mpi.resolve()}
    if args.serial3d:
        executables.update(serial3d=args.serial3d.resolve(), mpi3d=args.mpi3d.resolve())
    for path in executables.values():
        if not path.is_file():
            parser.error(f"Missing executable: {path}")
    work = args.workdir.resolve() if args.workdir else Path(tempfile.mkdtemp(prefix="des-mpi-"))
    work.mkdir(parents=True, exist_ok=True)
    # Reserve a fresh child so even an explicitly reused --workdir cannot replace a run.
    work = Path(tempfile.mkdtemp(prefix="run-", dir=work))
    print(f"Artifacts: {work}", flush=True)
    launcher = shlex.split(args.launcher)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (str(ROOT), env.get("PYTHONPATH"))))
    results = {"comparison": "All VTKHDF and Checkpoint datasets exact and finite; walltime_sec and frame id excluded",
               "executables": {k: str(v) for k, v in executables.items()}, "checks": []}

    def run(name, cfg, exe, ranks=None, threads=1, *, expected_failure=False):
        directory = work / name
        directory.mkdir()
        with (directory / "model.cfg").open("w") as f:
            cfg.write(f)
        command = [str(exe), "model.cfg"]
        if ranks is not None:
            command = launcher + ["-n", str(ranks)] + command
        run_env = dict(env, OMP_NUM_THREADS=str(threads))
        log, elapsed = execute(command, directory, run_env, expected_failure=expected_failure)
        return directory, metrics(log, elapsed)

    # Keep example geometry, materials and physics. Only cap run duration and
    # choose deterministic, frequent output; resolve mesh assets against examples/.
    cases = [("defaults.cfg",2,40),("aniso_test.cfg",2,2),
             ("core-complex.cfg",2,80),("core-complex-mmg.cfg",2,80),
             ("subduction.cfg",2,40)]
    if args.serial3d:
        cases += [("defaults.cfg",3,40),("aniso_test.cfg",3,2)]
    for example, ndims, steps in cases:
        cfg=read_config(ROOT / "examples" / example, inline_comment_prefixes=("#",";"))
        cfg["sim"].update(modelname="result",max_steps=str(steps),max_time_in_yr="1e20",
                          output_step_interval=str(max(1,steps//4)),
                          output_time_interval_in_yr="1e20",is_outputting_averaged_fields="no")
        if "poly_filename" in cfg["mesh"]:
            cfg["mesh"]["poly_filename"]=str(ROOT / "examples" / cfg["mesh"]["poly_filename"])
        name=f"example-{Path(example).stem}-{ndims}d"
        serial=executables["serial" if ndims==2 else "serial3d"]
        mpi=executables["mpi" if ndims==2 else "mpi3d"]
        reference, baseline=run(name+"-parent",cfg,serial)
        for ranks, threads in [(r,1) for r in args.ranks if r>1]+[(2,2)]:
            current,timing=run(f"{name}-mpi{ranks}-omp{threads}",cfg,mpi,ranks,threads)
            frames=sorted(int(p.name.split(".")[-2]) for p in reference.glob("result.save.*.vtkhdf"))
            exact=all([compare(reference,current,frame,env) for frame in frames])
            required={"Temperature","StrainRate","Stress","Force","Velocity","Mass"}
            if not required.issubset(timing["kernels"]):
                raise RuntimeError(f"Missing MPI kernels: {required-set(timing['kernels'])}")
            results["checks"].append(dict(case=name,ranks=ranks,threads=threads,frames=frames,
                                         bit_exact=exact,timing=timing,serial_timing=baseline))
            print(f"{name}: ranks={ranks} OMP={threads}: bit-exact ({len(frames)} frames)",flush=True)

    # Exercise optional kernels that the stock examples leave disabled.
    optional = [(name,ndims) for name in ("hydraulic","hydraulic-sources","pt-hydraulic","thermal-off",
                                          "material-fractions")
                for ndims in ((2,3) if args.serial3d else (2,))]
    for name,ndims in optional:
        if name=="material-fractions":
            # Two layers of unequal density and strength on a moving mesh. The first
            # remesh creates their volume fractions, which then set the properties
            # that every rank's kernels read.
            cfg=configure(ndims,True,1000,steps=40,output_interval=10)
            cfg["mesh"]["conservative_material_remap"]="yes"
            cfg["ic"].update(mattype_option="1",num_mattype_layers="2",layer_mattypes="[0, 1]",
                             mattype_layer_depths=f"[{.45*float(cfg['mesh']['zlength'])}]")
            cfg["mat"].update(num_materials="2",rho0="[2700, 3300]",cohesion0="[4.4e7, 1e7]",
                              cohesion1="[4e6, 1e6]")
        else:
            cfg=configure(ndims,False,1000,steps=8,output_interval=2)
        if name=="thermal-off":
            cfg["control"]["has_thermal_diffusion"]="no"
        elif name!="material-fractions":
            cfg["control"]["has_hydraulic_diffusion"]="yes"
            cfg["ic"]["porosity_by_mattype"]="[0.01]"
            cfg["mat"]["hydraulic_perm"]="[1e-20]"
        if name=="hydraulic-sources":
            # A well screen and a point source inside the mesh, so that they
            # cross rank boundaries. Include timed face flux, rotated permeability
            # and matrix exchange.
            x, z = float(cfg["mesh"]["xlength"]), float(cfg["mesh"]["zlength"])
            y = float(cfg["mesh"].get("ylength", "0"))
            cfg["mat"].update(hydraulic_perm="[1e-16]",
                              dual_porosity_storage="[1e-10]", dual_porosity_exchange="[1e-17]")
            cfg["bc"].update(hbc_x0="3", hbc_val_x0="1e-12", num_hbc_period_x0="2",
                             hbc_period_x0_time_in_yr="[0,1e-5]", hbc_period_x0_ratio="[1,2]",
                             hbc_z1="3", hbc_val_z1="-1e-12", num_hbc_period_z1="2",
                             hbc_period_z1_time_in_yr="[0,1e-5]", hbc_period_z1_ratio="[1,0]")
            rate = "[-1e-6]" if ndims==2 else "[-1e-3]"
            cfg["fluid_source"] = dict(
                num_wells="1", well_x=f"[{0.37*x}]", well_y=f"[{0.41*y}]",
                well_screen_top=f"[{-0.3*z}]", well_screen_bottom=f"[{-0.7*z}]", well_rate=rate,
                num_points="1", point_x=f"[{0.63*x}]", point_y=f"[{0.55*y}]",
                point_z=f"[{-0.45*z}]", point_rate=rate)
            if ndims==2:
                del cfg["fluid_source"]["point_y"]
                del cfg["fluid_source"]["well_y"]
        if name=="pt-hydraulic":
            # The loaded fixed-mesh PT start exercises total strain in the
            # finite-density solid inventory on partition nodes.
            cfg = read_config(ROOT / "tests/functional/pt_hydrostatic_equilibrium.cfg",
                              inline_comment_prefixes=("#", ";"))
            cfg["sim"].update(modelname="result", max_steps="8", max_time_in_yr="1e20",
                              output_step_interval="2", output_time_interval_in_yr="1e20")
            cfg["mesh"].update(resolution="0.2", smallest_size="0.2", largest_size="0.2")
            cfg["control"].update(fluid_mass_option="1", porosity_evolution_option="1",
                                  has_poroelastic_pressure_feedback="yes",
                                  has_thermal_diffusion="no", has_darcy_heat_advection="no",
                                  has_thermal_pressurization="no")
            cfg["mat"].update(biot_coeff="[0.98]", fluid_bulk_modulus="2.17e9",
                              hydraulic_perm="[1e-20]")
            cfg["bc"]["stress_val_z1"] = "-20000"
            cfg["ic"].update(porosity_by_mattype="[0.3]", weakzone_option="0")
        label=f"optional-{name}-{ndims}d"
        reference,_=run(label+"-parent",cfg,executables["serial" if ndims==2 else "serial3d"])
        if name=="material-fractions":
            log=(reference/"run.log").read_text()
            if "Remeshing finished" not in log:
                raise RuntimeError(f"{label}: no remesh created the fractions")
        ranks_to_check = (2, 3, 4) if name == "pt-hydraulic" else (2,)
        for ranks in ranks_to_check:
            current,timing=run(f"{label}-mpi{ranks}",cfg,
                               executables["mpi" if ndims==2 else "mpi3d"],ranks)
            if name=="pt-hydraulic":
                compare_physical_hdf5(reference,current,0)
            exact=all([compare(reference,current,frame,env) for frame in range(1,5)])
            results["checks"].append(dict(case=label,ranks=ranks,bit_exact=exact,timing=timing))
            print(f"{label}: ranks={ranks}: "
                  f"{'bit-exact' if exact else 'within rounding of the node sums'}",flush=True)

    # A rank can own no fast element even when another rank does. Every rank
    # must still enter the two halo exchanges used to refresh the fast fluxes.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        label = f"local-linear-pressure-{ndims}d"
        cfg = configure_local_linear_pressure(ndims)
        if ndims == 2:
            reference, _ = run(label + "-parent", cfg, executables["serial"])
        else:
            # The generated 3D mesh can differ by partition count. Compare two
            # MPI runs so this check isolates the pressure update and halo path.
            reference, _ = run(label + "-mpi1", cfg, executables["mpi3d"], 1)
        current, timing = run(label + "-mpi2", cfg,
                              executables["mpi" if ndims == 2 else "mpi3d"], 2)
        log = (current / "run.log").read_text()
        match = re.search(r"Local Darcy pairs at step 1: (\d+), fine elements (\d+)/(\d+)", log)
        if not match or int(match[1]) < 1 or not 0 < int(match[2]) < int(match[3]):
            raise RuntimeError(f"{label}: the paired Darcy update did not run: {log[-2000:]}")
        if ndims == 2:
            global_match = re.search(r"Local Darcy pairs at step 1: (\d+), fine elements (\d+)/(\d+)",
                                     (reference / "run.log").read_text())
            if not global_match or int(match[2]) != int(global_match[2]):
                raise RuntimeError(f"{label}: the fast elements must belong to one rank")
        frames = sorted(int(p.name.split(".")[-2])
                        for p in reference.glob("result.save.*.vtkhdf"))
        matches = all(compare_local_pressure_state(reference, current, frame) for frame in frames)
        if not matches:
            raise RuntimeError(f"{label}: MPI pressure or checkpoint state differs from serial")
        results["checks"].append(dict(case=label, ranks=2, frames=frames,
                                      state_matches=True, timing=timing))
        print(f"{label}: ranks=2: checkpoint state and pore pressure match", flush=True)

    # Use the same cells as the water-budget tests. Exercise both histories,
    # including newly wetted corners carried through a change of partition.
    check_pore_histories(args, executables, work, env, results, run)

    check_pore_weight(args, executables, work, env, results, run)
    check_surface_water(executables, work, env, results, run)

    # A well on a mesh pushed from one side, which moves some ranks' nodes and not others:
    # the screen moves with the material on every rank as in serial.
    cfg = read_config(ROOT / "benchmarks/poromechanics/1d-consolidation-des2d_traction.cfg",
                      inline_comment_prefixes=("#", ";"))
    cfg["sim"].update(modelname="result", max_steps="5", max_time_in_yr="1e20",
                      output_step_interval="1", output_time_interval_in_yr="1e20")
    cfg["mesh"].update(meshing_option="1", xlength="1200", zlength="100", resolution="10",
                       quality_check_step_interval="100")
    cfg["control"].update(has_PT="no", is_quasi_static="no", gravity="0", fixed_dt="0.001",
                          has_thermal_diffusion="no", has_moving_mesh="yes",
                          has_poroelastic_pressure_feedback="no")
    cfg["bc"].update(vbc_val_x1="1", stress_bc_z1="0", stress_val_z1="0", hbc_z1="0")
    cfg["fluid_source"] = dict(num_wells="1", well_x="[1100]",
                               well_screen_top="[-25]", well_screen_bottom="[-75]",
                               well_rate="[-1e-8]")
    cfg["ic"].update(weakzone_option="0", has_body_force_adjustment="no")
    cfg["mat"]["hydraulic_perm"] = "[1e-18]"
    reference, _ = run("moving-well-parent", cfg, executables["serial"])
    current, timing = run("moving-well-mpi2", cfg, executables["mpi"], 2)
    exact = all([compare(reference, current, frame, env) for frame in range(1, 5)])
    results["checks"].append(dict(case="moving-well", ranks=2, bit_exact=exact, timing=timing))
    print(f"moving-well: {'bit-exact' if exact else 'within rounding of the node sums'}", flush=True)

    # Fluid points outside a .poly mesh, with opposite rates that cancel in every total,
    # stop the run once with the serial report and exit code.
    (work / "box.poly").write_text("4 2 0 0\n0 0 0\n1 0 -100\n2 1200 -100\n3 1200 0\n"
                                   "4 1\n0 0 1 1\n1 1 2 16\n2 2 3 2\n3 3 0 32\n0\n"
                                   "1\n0 600 -50 0 0\n")
    cfg["mesh"].update(meshing_option="90", meshing_elem_shape="0", poly_filename=str(work / "box.poly"))
    cfg["control"]["has_moving_mesh"] = "no"
    cfg["fluid_source"] = dict(num_points="2", point_x="[-25, 1225]",
                               point_z="[-43, -57]", point_rate="[1e-6, -1e-6]")
    for label, command in (("serial", [str(executables["serial"])]),
                           ("mpi2", launcher + ["-n", "2", str(executables["mpi"])])):
        directory = work / f"outside-points-{label}"
        directory.mkdir()
        with (directory / "model.cfg").open("w") as f:
            cfg.write(f)
        log, _ = execute(command + ["model.cfg"], directory, env, expected_failure=True)
        if log.count("[DES exit 51]") != 1 or log.count("could not be mapped") != 1:
            raise RuntimeError(f"{label}: expected one unmapped-point report and DES exit 51")
    results["checks"].append(dict(case="outside-points", ranks=2, passed=True))
    print("Points outside the mesh stop the run on two ranks as in serial: passed", flush=True)

    # The same points inside the mesh: every balance entry cancels to rounding, which
    # the ranks leave in another order.
    cfg["fluid_source"]["point_x"] = "[375, 825]"
    rates = [float(r) for r in cfg["fluid_source"]["point_rate"].strip("[]").split(",")]
    reference, _ = run("cancelling-points-parent", cfg, executables["serial"])
    current, timing = run("cancelling-points-mpi2", cfg, executables["mpi"], 2)
    exact = all([compare(reference, current, frame, env, sum(map(abs, rates)))
                 for frame in range(1, 6)])
    results["checks"].append(dict(case="cancelling-points", ranks=2, bit_exact=exact, timing=timing))
    print(f"cancelling-points: {'bit-exact' if exact else 'within rounding of the node sums'}",
          flush=True)

    for moving in (False, True):
        case = "remesh" if moving else "fixed"
        cfg = configure(2, moving, 1000)
        reference, baseline = run(f"{case}-parent", cfg, executables["serial"])
        if moving and not baseline["remeshes"]:
            raise RuntimeError("The remesh test did not exercise remeshing")
        for ranks, threads in [(r,1) for r in args.ranks]+[(2,2)]:
            current, timing = run(f"{case}-mpi{ranks}-omp{threads}", cfg, executables["mpi"],
                                  ranks, threads)
            exact = all([compare(reference, current, frame, env) for frame in range(1, 5)])
            # Each frame holds the checkpoint data; frame 0 too matches in every dataset.
            compare_physical_hdf5(reference, current, 0)
            if moving and ranks > 1 and timing["ownership_reports"] < 2*ranks:
                raise RuntimeError("Ownership was not updated across remeshing")
            results["checks"].append(dict(case=case, ranks=ranks, threads=threads,
                                           bit_exact=exact, timing=timing))
            print(f"{case}: ranks={ranks} OMP={threads}: "
                  f"{'bit-exact' if exact else 'within regression tolerance'}", flush=True)
        # Restart on two ranks from a checkpoint that the last MPI run wrote.
        written = current
        cfg["sim"].update(is_restarting="yes", restarting_from_modelname=str(written / "result"),
                          restarting_from_frame="2")
        current, timing = run(f"{case}-restart", cfg, executables["mpi"], 2)
        exact = compare(reference, current, 4, env)
        results["checks"].append(dict(case=case + "-restart", ranks=2, bit_exact=exact, timing=timing,
                                      checkpoint_source=str(written)))
        print(f"{case}: restart on two ranks from an MPI checkpoint: "
              f"{'bit-exact' if exact else 'within regression tolerance'}", flush=True)

    # Explicit global velocity scaling changes dt every step, and update_stress() strains the
    # elements over the dt of the last mesh motion, which the ranks get with each command.
    cfg = configure(2, True, 1000, steps=40, output_interval=10)
    cfg["control"]["use_global_velocity_scaling"] = "yes"
    reference, _ = run("gvs-parent", cfg, executables["serial"])
    for ranks in (r for r in args.ranks if r > 1):
        current, timing = run(f"gvs-mpi{ranks}", cfg, executables["mpi"], ranks)
        exact = all([compare(reference, current, frame, env) for frame in range(1, 5)])
        results["checks"].append(dict(case="gvs", ranks=ranks, bit_exact=exact, timing=timing))
        print(f"gvs: ranks={ranks}: {'bit-exact' if exact else 'within regression tolerance'}",
              flush=True)

    # Prescribed slip: root selects the band on its whole mesh and the ranks get their rows. A
    # step of slip builds the band at the first step and frees it at the next. The finite ramp
    # crosses remeshes and an MPI checkpoint, then frees the band before the last output.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        for kind, (steps, interval) in SLIP_CASES.items():
            cfg, expected_moment = configure_slip(ndims, kind, work)
            name = f"slip-{kind}-{ndims}d"
            frames = range(1, steps // interval + 1)
            serial = executables["serial" if ndims == 2 else "serial3d"]
            mpi = executables["mpi" if ndims == 2 else "mpi3d"]
            reference, baseline = run(f"{name}-parent", cfg, serial)
            builds = (reference / "run.log").read_text().count("Prescribed slip: eigenstrain band")
            if not builds or (kind == "ramp" and not baseline["remeshes"]):
                raise RuntimeError(f"{name}: the serial run built no band or did not remesh")
            if kind in SLIP_BAND_FRAMES:
                check_slip_band_frames(reference, SLIP_BAND_FRAMES[kind])
            if expected_moment is not None:
                moment = check_slip_source(reference, ndims, frames, cfg["slip_source"], SLIP_RIGIDITY,
                                           expected_moment, kind=kind)
                print(f"{name}: moment {moment:.8e}, integrated elastic response verified", flush=True)
            for ranks in (r for r in args.ranks if r > 1):
                current, timing = run(f"{name}-mpi{ranks}", cfg, mpi, ranks)
                if (current / "run.log").read_text().count("Prescribed slip: eigenstrain band") != builds:
                    raise RuntimeError(f"{name}: ranks={ranks} built the band a different number of times")
                if "PrescribedSlip" not in timing["kernels"]:
                    raise RuntimeError(f"{name}: ranks={ranks} never ran the PrescribedSlip operation")
                exact = all(compare(reference, current, frame, env) for frame in frames)
                compare_physical_hdf5(reference, current, 0)
                results["checks"].append(dict(case=name, ranks=ranks, bit_exact=exact, timing=timing))
                print(f"{name}: ranks={ranks}: {'bit-exact' if exact else 'within regression tolerance'}",
                      flush=True)
            if kind == "ramp":
                written = current
                cfg["sim"].update(is_restarting="yes", restarting_from_modelname=str(written / "result"),
                                  restarting_from_frame="2")
                current, timing = run(f"{name}-restart", cfg, mpi, 2)
                exact = compare(reference, current, 4, env)
                results["checks"].append(dict(case=name + "-restart", ranks=2, bit_exact=exact,
                                              timing=timing, checkpoint_source=str(written)))
                print(f"{name}: restart on two ranks from an MPI checkpoint inside the ramp: "
                      f"{'bit-exact' if exact else 'within regression tolerance'}", flush=True)
            if kind == "subfaults":
                table = Path(cfg["slip_source"]["subfault_filename"])
                cfg["sim"].update(is_restarting="yes", restarting_from_modelname=str(reference / "result"),
                                  restarting_from_frame="2")
                equivalent = work / f"{name}-equivalent.txt"
                equivalent.write_text("# Same source in a new file\n" + table.read_text())
                cfg["slip_source"]["subfault_filename"] = str(equivalent)
                resumed, timing = run(f"{name}-restart", cfg, mpi, 2)
                for frame in range(3, steps + 1):
                    compare_physical_hdf5(reference, resumed, frame)
                results["checks"].append(dict(case=name + "-restart", ranks=2, bit_exact=True, timing=timing))

                changed = work / f"{name}-changed.txt"
                rows = [line.split() for line in table.read_text().splitlines()]
                rows[0][6] = "2"
                changed.write_text("".join(" ".join(row) + "\n" for row in rows))
                cfg["slip_source"]["subfault_filename"] = str(changed)
                for difference in ("amplitude", "disabled"):
                    if difference == "disabled":
                        cfg["slip_source"]["slip_option"] = "0"
                    rejected, _ = run(f"{name}-restart-{difference}", cfg, mpi, 2, expected_failure=True)
                    log = (rejected / "run.log").read_text()
                    if ("[DES exit 22]" not in log or
                            "Cannot change the prescribed slip source during an active ramp" not in log):
                        raise RuntimeError(f"{name}: {difference} restart did not report a source mismatch")
                print(f"{name}: equivalent source restarts exactly; changed and disabled sources are rejected",
                      flush=True)

    for ndims in ((2, 3) if args.serial3d else (2,)):
        serial = executables["serial" if ndims == 2 else "serial3d"]
        mpi = executables["mpi" if ndims == 2 else "mpi3d"]
        for method in ("explicit", "pt"):
            name = f"slip-ramp-clock-{ndims}d-{method}"
            reference = check_slip_ramp_clock(ndims, work, run, serial, method=method)
            current = check_slip_ramp_clock(ndims, work, run, mpi, 2, method=method)
            if method == "pt":
                from run_pt_mpi import compare_outputs

                comparison = compare_outputs(reference, current, rtol=1e-8, atol=1e-12)
            else:
                for frame in (2, 3):
                    compare_physical_hdf5(reference, current, frame)
                comparison = dict(bit_exact=True)
            results["checks"].append(dict(case=name, ranks=2, **comparison))
            verdict = "bit-exact" if comparison["bit_exact"] else "within PT tolerance"
            print(f"{name}: partial and final slip, restart bit-exact, MPI fields {verdict}", flush=True)

    # Surface option 1 runs on the ranks between mesh checks, so the 3D checkpoints written
    # between them hold surface accumulators collected from the ranks.
    if args.serial3d:
        cfg = configure(3, True, 1000)
        reference, _ = run("remesh-3d-parent", cfg, executables["serial3d"])
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"remesh-3d-mpi{ranks}", cfg, executables["mpi3d"], ranks)
            exact = all([compare(reference, current, frame, env) for frame in range(1, 5)])
            compare_physical_hdf5(reference, current, 0)
            results["checks"].append(dict(case="remesh-3d", ranks=ranks, bit_exact=exact, timing=timing))
            print(f"remesh-3d: ranks={ranks}: {'bit-exact' if exact else 'within regression tolerance'}",
                  flush=True)

    # Surface option 1 on small 2D tops: an element with two top facets, a top that folds back
    # over itself so that some x-order neighbors miss a rank (root then moves the top nodes), and
    # a surface report between mesh checks, which needs the accumulators held on the ranks.
    surfaces = {
        "roof": ([(10000, 0), (4500, 4400), (0, 0)], "25000", 2, False),
        "overhang": ([(10000, 0), (8500, 0), (8100, 550), (8400, 1200), (6900, 1700), (5000, 700),
                      (2300, 500), (0, 0)], "1200", 2, False),
        "report": ([(10000, 0), (8500, 0), (7600, 800), (6900, -500), (5800, -120), (5200, 600),
                    (4100, -270), (3000, 600), (2000, 20), (1600, 0), (0, 0)], "1000", 10001, True),
    }
    # The folded profile starts diffusion-limited. The moved surface also
    # contributes to the mechanical wave limit at the slow dt update.
    surfaces["folded-dt"] = (*surfaces["overhang"][:2], 10, False)
    for name, (top, resolution, steps, report) in surfaces.items():
        points = [(0, -4000), (10000, -4000)] + top
        facets = ([(0, 1, 16), (1, 2, 2)] + [(i, i + 1, 32) for i in range(2, len(points) - 1)]
                  + [(len(points) - 1, 0, 1)])
        poly = work / f"surface-{name}.poly"
        poly.write_text(f"{len(points)} 2 0 0\n" + "".join(f"{i} {x} {z}\n" for i, (x, z) in enumerate(points))
                        + f"{len(facets)} 1\n" + "".join(f"{i} {a} {b} {f}\n" for i, (a, b, f) in enumerate(facets))
                        + "0\n1\n0 1000 -2000 0 -1\n")
        cfg = read_config(ROOT / "examples/defaults.cfg", inline_comment_prefixes=("#", ";"))
        cfg["sim"].update(modelname="result", max_steps=str(steps), max_time_in_yr="1e20",
                          output_step_interval=str(max(1, steps // 2)), output_time_interval_in_yr="1e20",
                          is_outputting_averaged_fields="no")
        cfg["mesh"].update(meshing_option="90", poly_filename=str(poly), xlength="10000", ylength="4000",
                           zlength="4000", resolution=resolution, smallest_size="0.001", min_quality="0.001",
                           min_angle="8", remeshing_option="0", quality_check_step_interval=str(2 * steps))
        cfg["control"].update(surface_process_option="1", surface_diffusivity="1e-6", has_moving_mesh="yes",
                              is_reporting_terrigenous_info="yes" if report else "no")
        if name == "folded-dt":
            cfg["control"].update(surface_diffusivity="1e6", dt_fraction="0.2", inertial_scaling="1e5")
        label = f"surface-{name}"
        reference, _ = run(label + "-parent", cfg, executables["serial"])
        if name == "folded-dt":
            import h5py
            import numpy as np
            from des_test_utils import simplex_heights
            control = cfg["control"]
            for frame in (0, 2):
                with h5py.File(reference / f"result.save.{frame:06d}.vtkhdf") as f:
                    top = f["segment"][...][(f["segflag"][...].ravel() & 32) != 0]
                    coord = f["coordinate"][...]
                    x = coord[np.unique(top), 0]
                    # The 1D centered Laplacian has maximum rate 4*kappa/dx^2.
                    dx = np.diff(np.sort(x)).min()
                    diffusion = dx**2 / (4 * control.getfloat("surface_diffusivity"))
                    h = simplex_heights(coord, f["connectivity"][...]).min()
                    speed = max(f["max_vbc_val"][0], .5*f["max_surf_vel"][0])
                    wave = .5*h/(control.getfloat("inertial_scaling")*speed)
                    expected = control.getfloat("dt_fraction")*min(diffusion, wave)
                    np.testing.assert_allclose(f["dt"][0], expected, rtol=1e-12)
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi"], ranks)
            for frame in range(3):
                compare_physical_hdf5(reference, current, frame)
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=True, timing=timing))
            print(f"{label}: ranks={ranks}: bit-exact", flush=True)

    # The per-side BC table, which every rank reads from the input: letters with a velocity,
    # a traction and an oblique n boundary on the cut-corner box of tests/functional/bc, the
    # Winkler and water supports, and a restart that changes x0's velocity, which applies it
    # where it changes and keeps the boundary normals of the checkpoint.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        suffix = "" if ndims == 2 else "3d"
        free, zeros = "f" * (ndims - 1), ", 0" * (ndims - 1)
        cfg = read_config(ROOT / "examples/defaults.cfg", inline_comment_prefixes=("#", ";"))
        cfg["sim"].update(modelname="result", max_steps="20", max_time_in_yr="1e20",
                          output_step_interval="10", output_time_interval_in_yr="1e20",
                          has_marker_output="yes", is_outputting_averaged_fields="no")
        cfg["mesh"].update(meshing_option="90", meshing_elem_shape="0",
                           poly_filename=str(ROOT / f"tests/functional/bc/cut-corner-{ndims}d.poly"),
                           xlength="10000", ylength="10000", zlength="10000", resolution="2500",
                           remeshing_option="0", quality_check_step_interval="1000")
        cfg["bc"].update(vbc_x0="v" + free, vbc_val_x0=f"[1e-9{zeros}]",
                         vbc_x1="t" + free, vbc_val_x1=f"[-2e4{zeros}]",
                         vbc_n0="v" + free, vbc_val_n0=f"[-1e-9{zeros}]",
                         has_winkler_foundation="yes", has_water_loading="yes")
        if ndims == 3:
            cfg["bc"].update(vbc_y0="v" + free, vbc_val_y0=f"[0{zeros}]",
                             vbc_y1="v" + free, vbc_val_y1=f"[0{zeros}]")
        else:
            cfg["bc"]["bottom_shear_zone_thickness"] = "4000"  # 2D x0 normal taper
        label = f"bc-table-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
            exact = all([compare(reference, current, frame, env) for frame in range(3)])
            for frame in range(3):
                compare_physical_hdf5(reference, current, frame, groups=("/",))
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact, timing=timing))
            print(f"{label}: ranks={ranks}: {'bit-exact' if exact else 'within regression tolerance'}",
                  flush=True)
        cfg["bc"]["vbc_val_x0"] = f"[2e-9{zeros}]"
        cfg["sim"].update(is_restarting="yes", restarting_from_modelname=str(reference / "result"),
                          restarting_from_frame="1")
        restarted, _ = run(label + "-restart-parent", cfg, executables["serial" + suffix])
        ranks = max(args.ranks)
        current, timing = run(f"{label}-restart-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
        exact = compare(restarted, current, 2, env)
        compare_physical_hdf5(restarted, current, 2, groups=("/",))
        results["checks"].append(dict(case=label + "-restart", ranks=ranks, bit_exact=exact, timing=timing))
        print(f"{label}: restart with x0 changed on {ranks} ranks: "
              f"{'bit-exact' if exact else 'within regression tolerance'}", flush=True)

    # Averaging maintains persistent local accumulators across remeshing.
    # Compare all output frames in both dimensions, including the initial one and the frames
    # before and after each remesh, which hold the window's averages, the latter carried to the
    # new mesh on rank zero. Every derived-field group is on, so they are compared from the
    # averaged tensors too.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        cfg = configure(ndims, True, 1000, steps=40, output_interval=10)
        cfg["sim"].update(is_outputting_averaged_fields="yes", has_derived_fields="yes",
                          has_output_during_remeshing="yes",
                          derived_fields="[initial-position, invariants, tensor-components, "
                                         "principal-stress, heat-flux]")
        suffix = "" if ndims == 2 else "3d"
        label = f"averaged-remesh-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        import h5py
        with h5py.File(reference / "result.save.000004.vtkhdf", "r") as f:
            missing = ({"horizon", "stress II", "stress XX", "s1", "heat flux"}
                       - set(f["VTKHDF/grid/CellData"]) - set(f["VTKHDF/grid/PointData"]))
        if missing:
            raise RuntimeError(f"{label}: the frame holds no {sorted(missing)}")
        frames = sorted(int(p.name.split(".")[2]) for p in reference.glob("result.save.*.vtkhdf"))
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
            exact = all([compare(reference, current, frame, env) for frame in frames])
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact,
                                           frames=frames, timing=timing))
            print(f"{label}: ranks={ranks}: bit-exact", flush=True)

    # The Duvaut-Lions rheology relaxes each element's plastic return over its relaxation time;
    # the update is per element, so the ranks must reproduce the serial run bit for bit,
    # through the remeshes, in both dimensions. With the example's cohesion nothing yields in
    # 40 steps, and the plastic strain is only the weak-zone seed; 1 MPa makes the run flow, so
    # the comparison covers the relaxed return. Before comparing, the serial run must flow
    # plastically, and tau must slow the flow: an unrelaxed run (tau = 0) is a control.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        cfg = configure_duvaut_lions(ndims, 40, 10)
        suffix = "" if ndims == 2 else "3d"
        label = f"duvaut-lions-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        control_cfg = copy.deepcopy(cfg)
        control_cfg["mat"]["duvaut_lions_time"] = "[0]"
        control, _ = run(label + "-tau0", control_cfg, executables["serial" + suffix])
        check_duvaut_lions(label, reference, control)
        frames = sorted(int(p.name.split(".")[2]) for p in reference.glob("result.save.*.vtkhdf"))
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
            exact = all([compare(reference, current, frame, env) for frame in frames])
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact,
                                           frames=frames, timing=timing))
            print(f"{label}: ranks={ranks}: bit-exact", flush=True)

    # A restart between mesh checks with averaging switched on opens its first averaging
    # window after the next mesh check, step 10, which so ends no full window. The short time
    # interval makes every allowed step due. With sim.is_waiting_for_full_window the frame due
    # at step 10 and the run's end wait for step 20, whose frame 2 holds the window 11-20;
    # without it, frame 2 is of step 10 and holds the step's own fields under the averaged
    # names. Every dataset in the file is compared.
    cfg = configure(2, False, 1000, steps=4, output_interval=2)
    checkpoint, _ = run("averaged-restart-checkpoint", cfg, executables["serial"])
    import h5py
    ranks = max(args.ranks)
    for wait, want_step, want_own in (("yes", 20, 4), ("no", 10, 0)):
        cfg["sim"].update(is_outputting_averaged_fields="yes", max_steps="10",
                          output_step_interval="10", output_time_interval_in_yr="1e-9",
                          is_waiting_for_full_window=wait, is_restarting="yes",
                          restarting_from_modelname=str(checkpoint / "result"),
                          restarting_from_frame="1")
        label = f"averaged-restart-wait-{wait}"
        reference, _ = run(label + "-parent", cfg, executables["serial"])
        with h5py.File(reference / "result.save.000002.vtkhdf", "r") as f:
            step = int(f["steps"][0])
            names = [name for name in f if name.endswith(" averaged")]
            own = sorted(name for name in names if f[name] != f[name[:-len(" averaged")]])
        if step != want_step or len(names) != 4 or len(own) != want_own:
            raise RuntimeError(f"{label}: frame 2 is of step {step} and holds the averaged "
                               f"names {sorted(names)}, of which {own} are arrays of their own")
        current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi"], ranks)
        compare_physical_hdf5(reference, current, 2, groups=("/",))
        results["checks"].append(dict(case=label, ranks=ranks, bit_exact=True, timing=timing))
        print(f"Restart between mesh checks with averaging (wait {wait}) on {ranks} ranks: "
              "bit-exact", flush=True)

    cfg = configure(2, False, 1000)
    cfg["ic"]["isostasy_adjustment_time_in_yr"] = "10"
    reference, _ = run("isostasy-parent", cfg, executables["serial"])
    current, timing = run("isostasy-mpi2", cfg, executables["mpi"], 2)
    exact = compare(reference, current, 4, env)
    results["checks"].append(dict(case="fixed-isostasy", ranks=2, bit_exact=exact, timing=timing))
    print(f"Fixed mesh after isostasy: {'bit-exact' if exact else 'within tolerance'}", flush=True)

    cfg = configure(2, False, 10000, steps=4, output_interval=1)
    cfg["mesh"].update(meshing_option="1", xlength="1000", zlength="1000")
    cfg["ic"]["weakzone_option"] = "0"
    reference, _ = run("empty-partitions-parent", cfg, executables["serial"])
    current, timing = run("empty-partitions-mpi6", cfg, executables["mpi"], 6)
    exact = compare(reference, current, 4, env)
    results["checks"].append(dict(case="empty-partitions", ranks=6, bit_exact=exact, timing=timing))
    print(f"Empty node partitions: {'bit-exact' if exact else 'within tolerance'}", flush=True)

    if args.serial3d:
        cfg = configure(3, False, 1000)
        reference, _ = run("3d-parent", cfg, executables["serial3d"])
        current, timing = run("3d-mpi2", cfg, executables["mpi3d"], 2)
        exact = all([compare(reference, current, frame, env) for frame in range(1, 5)])
        results["checks"].append(dict(case="3d-fixed", ranks=2, bit_exact=exact, timing=timing))
        print(f"3d: {'bit-exact' if exact else 'within regression tolerance'}", flush=True)

    # Fail after MPI initialization while the worker waits for work; failure must terminate it.
    cfg = configure(2, False, 1000)
    directory = work / "root-io-failure"
    # A folder under the name that the first frame is written to.
    (directory / f"{cfg['sim']['modelname']}.save.000000.vtkhdf.part").mkdir(parents=True)
    with (directory / "model.cfg").open("w") as f:
        cfg.write(f)
    log, _ = execute(launcher + ["-n", "2", str(executables["mpi"]), "model.cfg"],
                     directory, env, expected_failure=True)
    if "H5Fcreate failed" not in log or "[DES exit 20]" not in log:
        raise RuntimeError("The failure test did not stop with the serial I/O exit code 20")
    print("Root I/O failure terminates the MPI job: passed", flush=True)

    cfg["sim"]["modelname"] = "result"
    cfg["mesh"].update(meshing_option="91", poly_filename="missing.poly")
    with (directory / "model.cfg").open("w") as f:
        cfg.write(f)
    log, _ = execute(launcher + ["-n", "2", str(executables["mpi"]), "model.cfg"],
                     directory, env, "missing-mesh.log", expected_failure=True)
    if "[DES exit 20]" not in log:
        raise RuntimeError("The missing-mesh test did not reach DES exit 20")
    execute(launcher + ["-n", "2", str(executables["mpi"]), "--help"],
            directory, env, "help.log")
    print("DES error and --help exit without hanging: passed", flush=True)

    # A signal to rank zero, whose pid the manifest names, or the wall time stops every rank after a
    # frame, which is that of a serial run to the same step. The exit code comes through the launcher.
    # MMG sets handlers of its own for SIGTERM, and MPI has threads that DES did not start.
    for label, signum, moving in (("signal", signal.SIGUSR1, False), ("remesh", signal.SIGTERM, True),
                                  ("walltime", None, False)):
        cfg = configure(2, moving, 1000)
        cfg["sim"]["max_steps"] = "100000000"
        if signum is None:
            cfg["sim"]["max_walltime"] = "00:00:02"
        directory = work / f"early-stop-{label}"
        end = stop_early(launcher + ["-n", str(max(args.ranks)), str(executables["mpi"])], directory, cfg, env,
                         signum)
        reason = end["stopped_by"]
        cfg["sim"]["max_steps"] = end["last_step"]
        cfg["sim"].pop("max_walltime", None)
        reference, _ = run(f"early-stop-{label}-serial", cfg, executables["serial"])
        exact = compare(reference, directory, int(end["restart_frame"]), env)
        print(f"Early stop by {reason} on {max(args.ranks)} ranks: exit 70, frame "
              f"{'bit-exact' if exact else 'within tolerance'} with serial", flush=True)

    # METIS takes SIGTERM too, and works for a short part of each remesh. Without KeepStopSignals
    # about one in ten of these runs failed.
    cfg = configure(2, True, 1000)
    cfg["sim"]["max_steps"] = "100000000"
    cfg["mesh"]["quality_check_step_interval"] = "1"
    stops = 40
    for i in range(stops):
        stop_early(launcher + ["-n", str(max(args.ranks)), str(executables["mpi"])],
                   work / f"early-stop-repartition-{i}", cfg, env, signal.SIGTERM, delay=0.1 * i / stops)
    print(f"{stops} stops by SIGTERM at different times of a run that remeshes in each step: passed", flush=True)

    # A NaN velocity found by compute_dt inside the time-step op stops the run with
    # the serial error frame, which root writes, and one message. A NaN Winkler
    # density leaves the initial state finite; GVS checks the velocity after step 1.
    cfg = configure(2, False, 1000, steps=4, output_interval=1)
    cfg["control"]["use_global_velocity_scaling"] = "yes"
    cfg["bc"]["winkler_delta_rho"] = "nan"
    ranks = max(args.ranks)
    runs = {"serial": [str(executables["serial"])],
            f"mpi{ranks}": launcher + ["-n", str(ranks), str(executables["mpi"])]}
    for label, command in runs.items():
        directory = work / f"nan-velocity-{label}"
        directory.mkdir()
        with (directory / "model.cfg").open("w") as f:
            cfg.write(f)
        log, _ = execute(command + ["model.cfg"], directory, env, expected_failure=True)
        if "[DES exit 50]" not in log or log.count("Error: NaN velocity in") != 1:
            raise RuntimeError(f"{label}: expected one NaN-velocity report and DES exit 50")
    compare_physical_hdf5(work / "nan-velocity-serial", work / f"nan-velocity-mpi{ranks}", 1,
                          finite=False)
    results["checks"].append(dict(case="nan-velocity-error-frame", ranks=ranks, bit_exact=True))
    print(f"NaN velocity on {ranks} ranks writes the serial error frame: passed", flush=True)

    # A failure that every rank reaches inside an op stops with one report and the
    # serial exit code. A negative fixed dt fails the first PT step on every rank.
    cfg = configure(2, False, 1000, steps=4, output_interval=1)
    cfg["control"].update(has_PT="yes", fixed_dt="-1")
    for label, command in runs.items():
        directory = work / f"common-failure-{label}"
        directory.mkdir()
        with (directory / "model.cfg").open("w") as f:
            cfg.write(f)
        log, _ = execute(command + ["model.cfg"], directory, env, expected_failure=True)
        if log.count("[DES exit 11]") != 1 or log.count("PT requires positive domain length") != 1:
            raise RuntimeError(f"{label}: expected one report and DES exit 11")
    results["checks"].append(dict(case="common-failure-report", ranks=ranks, passed=True))
    print(f"A failure on all {ranks} ranks is reported once with the serial exit code: passed",
          flush=True)

    # A Mohr-Coulomb return rejected on some ranks stops the run with one report of the whole
    # mesh's count and lowest element, as in serial. The strength jumps up at a plastic strain
    # that two elements, in different parts, reach at step 7.
    cfg = configure(2, False, 1000, steps=20, output_interval=20)
    cfg["mat"].update(pls0="[1e-5]", pls1="[1e-5]", cohesion0="[4e5]", cohesion1="[4.4e7]")
    reports = {}
    for label, command in runs.items():
        directory = work / f"rejected-return-{label}"
        directory.mkdir()
        with (directory / "model.cfg").open("w") as f:
            cfg.write(f)
        log, _ = execute(command + ["model.cfg"], directory, env, expected_failure=True)
        if log.count("[DES exit 54]") != 1 or log.count("no admissible Mohr-Coulomb return") != 1:
            raise RuntimeError(f"{label}: expected one rejected-return report and DES exit 54")
        # Open MPI 5's launcher ends some of its help messages with a NUL byte, so a report
        # line that arrives after one starts with that NUL.
        reports[label] = [line.lstrip("\0") for line in log.splitlines()
                          if "no admissible Mohr-Coulomb return" in line or "First element" in line]
    if reports["serial"] != reports[f"mpi{ranks}"]:
        raise RuntimeError(f"The rejected-return reports differ: {reports}")
    results["checks"].append(dict(case="rejected-return-report", ranks=ranks, passed=True))
    print(f"A return rejected on {ranks} ranks is reported once, as in serial: passed", flush=True)

    # Partly saturated flow on two ranks as in serial: a water table at 3 km
    # depth under a van Genuchten zone that an infiltration flux wets from the
    # top. The node updates read the pore weights of ghost elements. Variants:
    # a fixed mesh in 2D and 3D, MMG remeshing, which remaps the water content
    # on root, the saturation-weighted storage, and physical inertia, which
    # rebuilds the mass from the pressure at every step.
    check_unsaturated_flow(args, executables, env, results, run)

    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    print(f"Passed. Results: {work / 'results.json'}")


if __name__ == "__main__":
    main()
