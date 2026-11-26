#!/usr/bin/env python3
"""Compare CPU MPI timestep kernels with a serial executable.

Pass an executable built on the parent commit as --serial for regression testing.
All generated configs, logs, snapshots and results.json stay under --workdir (a new
temporary directory by default). No existing run or reference is overwritten.
Both executables must use HDF5 output; full physical datasets are checked exactly.
"""
import argparse
import configparser
import json
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import sys
import tempfile
import threading
import time


ROOT = Path(__file__).resolve().parents[3]
# Output fields the current executables write that a reference from an earlier commit may lack.
ADDED_FIELDS = {"dv surface acc facets", "max_vbc_val"}


def command_text(command):
    # Offline CentOS compute hosts may provide Python 3.6 (before shlex.join).
    return ' '.join(shlex.quote(str(word)) for word in command)


def configure(ndims, moving, resolution, steps=196, output_interval=49):
    cfg = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
    cfg.optionxform = str
    cfg.read(ROOT / "examples/core-complex-mmg.cfg")
    cfg["sim"].update(modelname="result", max_steps=str(steps), max_time_in_yr="1e20",
                      output_step_interval=str(output_interval),
                      output_time_interval_in_yr="1e20", checkpoint_frame_interval="1")
    cfg["mesh"].update(resolution=str(resolution), quality_check_step_interval="10",
                       max_boundary_distortion="1e-6" if moving else "0.2", mmg_verbose="-1")
    cfg["control"]["has_moving_mesh"] = "yes" if moving else "no"
    if ndims != 2:
        cfg["mesh"].update(xlength="10000", ylength="4000", zlength="4000")
    return cfg


# mesh.geometry_option 1, from tests/functional/sph/sector.cfg (gravity 0, its bottom held): a
# 2D sector with both walls pushed in under remeshing_option 13, surface option 1 and a held
# bottom temperature; a full annulus under remeshing_option 1 on an elastic foundation; a
# great-circle chunk (3D) with n0 pushed in under 13, surface option 1 and a free-slip bottom; a
# full shell (3D) as the annulus, which turns freely; and the sector under PT and gravity, n0
# pushed in 1e-9 m/s, n1 free and the bottom free slip, both under their lithostatic support.
# A mesh check every 10 of 40 steps remeshes (any boundary distortion), so the steps between
# them run on the ranks, surface diffusion and the removal of the net rotation included.
SPHERICAL = ("sector", "annulus", "chunk", "shell", "sector-pt")


def configure_spherical(name):
    changes = {
        "sector": (2, dict(mesh=dict(remeshing_option="13"),
                           control=dict(surface_process_option="1", surface_diffusivity="1"),
                           bc=dict(vbc_val_n0="-3e-4", vbc_val_n1="-3e-4", mantle_temperature="1400",
                                   has_bottom_temperature="yes"))),
        "annulus": (2, dict(mesh=dict(angle_min="0", angle_max="360", remeshing_option="1"),
                            control=dict(gravity="10", ref_pressure_option="1"),
                            bc=dict(vbc_z0="0", has_elastic_foundation="yes",
                                    mantle_temperature="1400", has_bottom_temperature="yes"))),
        "chunk": (3, dict(mesh=dict(outer_radius="6371e3", zlength="300e3", xlength="1200e3",
                                    ylength="800e3", resolution="100e3", chunk_option="1",
                                    chunk_center_lon="127.5", chunk_center_lat="36",
                                    chunk_azimuth="30", remeshing_option="13"),
                          control=dict(surface_process_option="1", surface_diffusivity="1"),
                          bc=dict(vbc_val_n0="-3e-4", vbc_n2="1", vbc_val_n2="0", vbc_n3="1",
                                  vbc_val_n3="0", vbc_z0="1"))),
        "shell": (3, dict(mesh=dict(resolution="75e3", chunk_option="2", remeshing_option="1"),
                          control=dict(gravity="10", ref_pressure_option="1"),
                          bc=dict(vbc_z0="0", has_elastic_foundation="yes"))),
        "sector-pt": (2, dict(mesh=dict(remeshing_option="13"),
                              control=dict(has_PT="yes", PT_max_iter="20000",
                                           PT_relative_tolerance="1e-8", fixed_dt="1e10",
                                           gravity="10"),
                              bc=dict(vbc_val_n0="-1e-9", vbc_n1="ff", vbc_val_n1="[0, 0]",
                                      vbc_z0="1", vbc_val_z0="0"))),
    }
    ndims, sections = changes[name]
    cfg = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
    cfg.optionxform = str
    cfg.read(ROOT / "tests/functional/sph/sector.cfg")
    cfg["sim"].update(modelname="result", max_steps="40", output_step_interval="10",
                      checkpoint_frame_interval="1", has_marker_output="yes")
    cfg["mesh"].update(quality_check_step_interval="10", max_boundary_distortion="1e-6")
    # an adaptive dt: remeshing refines the walls past what sector.cfg's fixed dt holds
    cfg["control"].update(has_moving_mesh="yes", fixed_dt="0")
    for section, values in sections.items():
        cfg[section].update(values)
    return ndims, cfg

def stop_group(process, grace=5):
    """SIGTERM to the command's process group, then, after grace seconds, SIGKILL to whatever of
    it is left: a launcher's ranks too, even if they ignore SIGTERM or outlive the launcher."""
    # an ended launcher is reaped first: its zombie would still count in the group, and some
    # systems refuse to signal a group of zombies (EPERM), as if it were gone
    gone = (ProcessLookupError, PermissionError)
    process.poll()
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except gone:
        process.wait()
        return
    end = time.perf_counter() + grace
    while time.perf_counter() < end:
        process.poll()
        try:
            os.killpg(process.pid, 0)
        except gone:
            break
        time.sleep(0.05)
    else:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except gone:
            pass
    process.wait()


def execute(command, directory, env, logname="run.log", expected_failure=False, timeout=180,
            sift=None):
    """Run command in directory with its output in logname. sift, if given, sees each line of
    the output and returns what of it the log keeps (to leave out a trace gigabytes long); an
    error in it fails the run."""
    start = time.perf_counter()
    with (directory / logname).open("w") as log:
        process = subprocess.Popen(command, cwd=directory, env=env,
                                   stdout=subprocess.PIPE if sift else log,
                                   stderr=subprocess.STDOUT, start_new_session=True,
                                   text=sift is not None, errors="replace" if sift else None)
        reader, failure = None, []
        if sift:
            def read():
                try:
                    for line in process.stdout:
                        log.write(sift(line))
                except BaseException as error:   # reported by the caller
                    failure.append(error)
            reader = threading.Thread(target=read, daemon=True)
            reader.start()
        try:
            if reader:
                # the command, reaped as soon as it ends (a process it started may wait for
                # that), and the end of its output, which a process it detached may hold open,
                # both within the limit
                while process.poll() is None or reader.is_alive():
                    if failure:
                        break
                    remaining = timeout - (time.perf_counter() - start)
                    if remaining <= 0:
                        raise subprocess.TimeoutExpired(command, timeout)
                    if reader.is_alive():
                        reader.join(min(0.05, remaining))
                    else:   # the output is done: block on the command, not poll it
                        process.wait(timeout=remaining)
                if failure:
                    stop_group(process)
                    raise RuntimeError(f"Filtering the output failed: {command_text(command)}; "
                                       f"log: {directory / logname}") from failure[0]
                returncode = process.returncode
            else:
                returncode = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            stop_group(process)
            raise RuntimeError(f"Timed out: {command_text(command)}; log: {directory / logname}")
    elapsed = time.perf_counter() - start
    log = (directory / logname).read_text()
    if bool(returncode) != expected_failure:
        raise RuntimeError(f"Command returned {returncode}: {command_text(command)}\n"
                           f"{log[-5000:]}")
    return log, elapsed


def compare_physical_hdf5(reference, current, frame, prefix="result", kind="save", finite=True,
                          group="VTKHDF"):
    import h5py
    import numpy as np

    name = f"{prefix}.{kind}.{frame:06d}.vtkhdf"
    with h5py.File(reference / name) as old, h5py.File(current / name) as new:
        def datasets(file):
            found = {}
            def visit(path, obj):
                if isinstance(obj, h5py.Dataset) and path.split("/")[-1] != "walltime_sec":
                    found[path] = obj
            file[group].visititems(visit)
            return found
        left, right = datasets(old), datasets(new)
        # A reference from an older executable lacks the fields added since; compare the rest.
        right = {path: data for path, data in right.items()
                 if path in left or path.split("/")[-1] not in ADDED_FIELDS}
        if not left or left.keys() != right.keys():
            raise RuntimeError(f"Physical HDF5 dataset sets differ in frame {frame}")
        for path in left:
            a, b = left[path][()], right[path][()]
            if a.shape != b.shape or a.dtype != b.dtype:
                raise RuntimeError(f"Shape or dtype differs: frame {frame}, {path}")
            if finite and a.dtype.kind in "fc" and (not np.isfinite(a).all() or not np.isfinite(b).all()):
                raise RuntimeError(f"Non-finite physical data: frame {frame}, {path}")
            if a.tobytes() != b.tobytes():
                raise RuntimeError(f"Physical data differ: frame {frame}, {path}")
        report = dict(frame=frame, bit_exact=True, datasets=sorted(left))
        (current / f"full-compare-{kind}-{frame}.json").write_text(json.dumps(report, indent=2) + "\n")


def compare(reference, current, frame, env):
    # The standard comparator checks invariants and selected coordinates; also check
    # complete vectors/tensors, connectivity, material fields, force and marker records.
    compare_physical_hdf5(reference, current, frame)
    log, _ = execute([sys.executable, str(ROOT / "benchmarks-cores/compare.py"),
                      str(reference / "result"), str(current / "result"), str(frame)],
                     current, env, f"compare-{frame}.log")
    return "Status: BIT-EXACT" in log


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
    results = {"comparison": "All VTKHDF datasets exact and finite; walltime_sec excluded",
               "executables": {k: str(v) for k, v in executables.items()}, "checks": []}

    def run(name, cfg, exe, ranks=None, threads=1):
        directory = work / name
        directory.mkdir()
        with (directory / "model.cfg").open("w") as f:
            cfg.write(f)
        command = [str(exe), "model.cfg"]
        if ranks is not None:
            command = launcher + ["-n", str(ranks)] + command
        run_env = dict(env, OMP_NUM_THREADS=str(threads))
        log, elapsed = execute(command, directory, run_env)
        return directory, metrics(log, elapsed)

    # Keep example geometry, materials and physics. Only cap run duration and
    # choose deterministic, frequent output; resolve mesh assets against examples/.
    cases = [("defaults.cfg",2,40),("aniso_test.cfg",2,2),
             ("core-complex.cfg",2,80),("core-complex-mmg.cfg",2,80),
             ("subduction.cfg",2,40)]
    if args.serial3d:
        cases += [("defaults.cfg",3,40),("aniso_test.cfg",3,2)]
    for example, ndims, steps in cases:
        cfg=configparser.ConfigParser(inline_comment_prefixes=("#",";"))
        cfg.optionxform = str
        cfg.read(ROOT / "examples" / example)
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
    optional = [(name,ndims) for name in ("hydraulic","pt-hydraulic","thermal-off")
                for ndims in ((2,3) if args.serial3d else (2,))]
    optional.append(("hydration",2))
    for name,ndims in optional:
        if name=="hydration":
            cfg=configparser.ConfigParser(inline_comment_prefixes=("#",";"))
            cfg.optionxform = str
            cfg.read(ROOT / "examples/subduction.cfg")
            cfg["sim"].update(modelname="result",max_steps="40",max_time_in_yr="1e20",
                              output_step_interval="10",output_time_interval_in_yr="1e20",
                              is_outputting_averaged_fields="no")
            cfg["mesh"]["poly_filename"]=str(ROOT / "examples/poly-subduction.poly")
            cfg["control"]["has_hydration_processes"]="yes"
            cfg["mat"]["phase_change_option"]="1"
        else:
            cfg=configure(ndims,False,1000,steps=8,output_interval=2)
            if name=="thermal-off":
                cfg["control"]["has_thermal_diffusion"]="no"
            else:
                cfg["control"]["has_hydraulic_diffusion"]="yes"
                cfg["mat"]["porosity"]="[0.01]"
                cfg["mat"]["hydraulic_perm"]="[1e-20]"
            if name=="pt-hydraulic":
                # The physical-step solver must converge, including its
                # initial equilibrium, so the case starts from the
                # hydrostatic-equilibrium cfg.
                cfg = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
                cfg.optionxform = str
                cfg.read(ROOT / "tests/functional/pt_hydrostatic_equilibrium.cfg")
                cfg["sim"].update(modelname="result", max_steps="8", max_time_in_yr="1e20",
                                  output_step_interval="2", output_time_interval_in_yr="1e20")
        label=f"optional-{name}-{ndims}d"
        reference,_=run(label+"-parent",cfg,executables["serial" if ndims==2 else "serial3d"])
        current,timing=run(label+"-mpi2",cfg,executables["mpi" if ndims==2 else "mpi3d"],2)
        exact=all([compare(reference,current,frame,env) for frame in range(1,5)])
        results["checks"].append(dict(case=label,ranks=2,bit_exact=exact,timing=timing))
        print(f"{label}: bit-exact",flush=True)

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
            # The checkpoints MPI writes match the serial ones in every dataset.
            for frame in range(5):
                compare_physical_hdf5(reference, current, frame, kind="chkpt", group="/")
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

    # Surface option 1 runs on the ranks between mesh checks, so the 3D checkpoints written
    # between them hold surface accumulators collected from the ranks.
    if args.serial3d:
        cfg = configure(3, True, 1000)
        reference, _ = run("remesh-3d-parent", cfg, executables["serial3d"])
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"remesh-3d-mpi{ranks}", cfg, executables["mpi3d"], ranks)
            exact = all([compare(reference, current, frame, env) for frame in range(1, 5)])
            for frame in range(5):
                compare_physical_hdf5(reference, current, frame, kind="chkpt", group="/")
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
    for name, (top, resolution, steps, report) in surfaces.items():
        points = [(0, -4000), (10000, -4000)] + top
        facets = ([(0, 1, 16), (1, 2, 2)] + [(i, i + 1, 32) for i in range(2, len(points) - 1)]
                  + [(len(points) - 1, 0, 1)])
        poly = work / f"surface-{name}.poly"
        poly.write_text(f"{len(points)} 2 0 0\n" + "".join(f"{i} {x} {z}\n" for i, (x, z) in enumerate(points))
                        + f"{len(facets)} 1\n" + "".join(f"{i} {a} {b} {f}\n" for i, (a, b, f) in enumerate(facets))
                        + "0\n1\n0 1000 -2000 0 -1\n")
        cfg = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
        cfg.optionxform = str
        cfg.read(ROOT / "examples/defaults.cfg")
        cfg["sim"].update(modelname="result", max_steps=str(steps), max_time_in_yr="1e20",
                          output_step_interval=str(max(1, steps // 2)), output_time_interval_in_yr="1e20",
                          checkpoint_frame_interval="1", is_outputting_averaged_fields="no")
        cfg["mesh"].update(meshing_option="90", poly_filename=str(poly), xlength="10000", ylength="4000",
                           zlength="4000", resolution=resolution, smallest_size="0.001", min_quality="0.001",
                           min_angle="8", remeshing_option="0", quality_check_step_interval=str(2 * steps))
        cfg["control"].update(surface_process_option="1", surface_diffusivity="1e-6", has_moving_mesh="yes",
                              is_reporting_terrigenous_info="yes" if report else "no")
        label = f"surface-{name}"
        reference, _ = run(label + "-parent", cfg, executables["serial"])
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi"], ranks)
            for frame in range(3):
                for kind, group in (("save", "VTKHDF"), ("chkpt", "/")):
                    compare_physical_hdf5(reference, current, frame, kind=kind, group=group)
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=True, timing=timing))
            print(f"{label}: ranks={ranks}: bit-exact", flush=True)

    # The per-side BC table, which every rank reads from the input: letters with a velocity,
    # a traction and an oblique n boundary on the cut-corner box of tests/functional/bc, the
    # Winkler and water supports, and a restart that changes x0's velocity, which applies it
    # where it changes and keeps the boundary normals of the checkpoint.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        suffix = "" if ndims == 2 else "3d"
        free, zeros = "f" * (ndims - 1), ", 0" * (ndims - 1)
        cfg = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
        cfg.optionxform = str
        cfg.read(ROOT / "examples/defaults.cfg")
        cfg["sim"].update(modelname="result", max_steps="20", max_time_in_yr="1e20",
                          output_step_interval="10", output_time_interval_in_yr="1e20",
                          checkpoint_frame_interval="1", has_marker_output="yes",
                          is_outputting_averaged_fields="no")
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
        label = f"bc-table-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
            exact = all([compare(reference, current, frame, env) for frame in range(3)])
            for frame in range(3):
                compare_physical_hdf5(reference, current, frame, kind="chkpt", group="/")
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
        compare_physical_hdf5(restarted, current, 2, kind="chkpt", group="/")
        results["checks"].append(dict(case=label + "-restart", ranks=ranks, bit_exact=exact, timing=timing))
        print(f"{label}: restart with x0 changed on {ranks} ranks: "
              f"{'bit-exact' if exact else 'within regression tolerance'}", flush=True)

    # mesh.geometry_option 1 (configure_spherical); the chunk needs the 3D pair.
    for name in SPHERICAL:
        ndims, cfg = configure_spherical(name)
        if ndims == 3 and not args.serial3d:
            continue
        suffix = "" if ndims == 2 else "3d"
        label = f"spherical-{name}"
        reference, baseline = run(label + "-parent", cfg, executables["serial" + suffix])
        if not baseline["remeshes"]:
            raise RuntimeError(f"{label}: the case did not remesh")
        runs = {}
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
            exact = all([compare(reference, current, frame, env) for frame in range(5)])
            for frame in range(5):
                compare_physical_hdf5(reference, current, frame, kind="chkpt", group="/")
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact, timing=timing))
            print(f"{label}: ranks={ranks}: {'bit-exact' if exact else 'within regression tolerance'}",
                  flush=True)
            runs[ranks] = current
        if name in ("annulus", "shell") or not runs:   # option 13 only
            continue
        # option 13 keeps each wall's side profile in the checkpoint: frame 2 of the run on the
        # fewest ranks, restarted on as many, ends as the serial run's frame 2 restarted serially
        ranks = min(runs)
        cfg["sim"].update(is_restarting="yes", restarting_from_frame="2",
                          restarting_from_modelname=str(reference / "result"))
        restarted, _ = run(f"{label}-restart-parent", cfg, executables["serial" + suffix])
        cfg["sim"]["restarting_from_modelname"] = str(runs[ranks] / "result")
        resumed, timing = run(f"{label}-restart-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
        exact = all([compare(restarted, resumed, frame, env) for frame in (3, 4)])
        for frame in (3, 4):
            compare_physical_hdf5(restarted, resumed, frame, kind="chkpt", group="/")
        results["checks"].append(dict(case=label + "-restart", ranks=ranks, bit_exact=exact, timing=timing,
                                      checkpoint_source=str(runs[ranks])))
        print(f"{label}: restart on {ranks} ranks from an MPI checkpoint: "
              f"{'bit-exact' if exact else 'within regression tolerance'}", flush=True)

    # Averaging maintains persistent local accumulators across remeshing.
    # Compare all output frames in both dimensions, including the initial one.
    for ndims in ((2, 3) if args.serial3d else (2,)):
        cfg = configure(ndims, True, 1000, steps=40, output_interval=10)
        cfg["sim"]["is_outputting_averaged_fields"] = "yes"
        suffix = "" if ndims == 2 else "3d"
        label = f"averaged-remesh-{ndims}d"
        reference, _ = run(label + "-parent", cfg, executables["serial" + suffix])
        for ranks in (r for r in args.ranks if r > 1):
            current, timing = run(f"{label}-mpi{ranks}", cfg, executables["mpi" + suffix], ranks)
            exact = all([compare(reference, current, frame, env) for frame in range(5)])
            results["checks"].append(dict(case=label, ranks=ranks, bit_exact=exact,
                                           frames=list(range(5)), timing=timing))
            print(f"{label}: ranks={ranks}: bit-exact", flush=True)

    # A restart between mesh checks with averaging switched on opens no averaging window
    # before its first output, at the next mesh check, so that frame's averaged fields are
    # empty. compare.py cannot read empty fields; every dataset in the file is compared.
    # With averaging, only a mesh-check step writes output; the short time interval makes
    # the first one, step 10, write frame 2.
    cfg = configure(2, False, 1000, steps=4, output_interval=2)
    checkpoint, _ = run("averaged-restart-checkpoint", cfg, executables["serial"])
    cfg["sim"].update(is_outputting_averaged_fields="yes", max_steps="10", output_step_interval="10",
                      output_time_interval_in_yr="1e-9", is_restarting="yes",
                      restarting_from_modelname=str(checkpoint / "result"), restarting_from_frame="1")
    reference, _ = run("averaged-restart-parent", cfg, executables["serial"])
    ranks = max(args.ranks)
    current, timing = run(f"averaged-restart-mpi{ranks}", cfg, executables["mpi"], ranks)
    compare_physical_hdf5(reference, current, 2, group="/")
    results["checks"].append(dict(case="averaged-restart", ranks=ranks, bit_exact=True, timing=timing))
    print(f"Restart between mesh checks with averaging on {ranks} ranks: bit-exact", flush=True)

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
    cfg["sim"]["modelname"] = "missing-directory/result"
    directory = work / "root-io-failure"
    directory.mkdir()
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
        reports[label] = [line for line in log.splitlines()
                          if "no admissible Mohr-Coulomb return" in line or "First element" in line]
    if reports["serial"] != reports[f"mpi{ranks}"]:
        raise RuntimeError(f"The rejected-return reports differ: {reports}")
    results["checks"].append(dict(case="rejected-return-report", ranks=ranks, passed=True))
    print(f"A return rejected on {ranks} ranks is reported once, as in serial: passed", flush=True)

    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    print(f"Passed. Results: {work / 'results.json'}")


if __name__ == "__main__":
    main()
