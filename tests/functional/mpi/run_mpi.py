#!/usr/bin/env python3
"""Compare CPU MPI timestep kernels with a serial executable.

Pass an executable built on the parent commit as --serial for regression testing.
All generated configs, logs, snapshots and results.json stay under --workdir (a new
temporary directory by default). No existing run or reference is overwritten.
Both executables must use HDF5 output; full physical datasets are checked exactly,
except the sums over nodes in NODE_SUMS, which the ranks add in another order.
"""
import argparse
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
from des_test_utils import read_config
# Output fields the current executables write that a reference from an earlier commit may lack.
ADDED_FIELDS = {"dv surface acc facets", "max_vbc_val", "max_surf_vel"}
# Sums over the nodes of a frame, which MPI adds in another order. Each order of n
# terms is within (n - 1) eps/2 of their summed sizes from the exact sum (Higham,
# Accuracy and Stability of Numerical Algorithms, 2nd ed., sec. 4.2), so two orders
# differ by at most (n - 1) eps times that size. A frame does not store the terms, so
# the larger of the reference's largest entry and the volume the case's sources move
# in a step (source_rate times dt) stands in for it: sources of opposite rate cancel
# in every entry. Every other dataset, the fields included, must still match exactly.
NODE_SUMS = {"fluid balance"}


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


def compare_physical_hdf5(reference, current, frame, prefix="result", finite=True,
                          groups=("VTKHDF", "Checkpoint"), source_rate=0.0):
    # source_rate: the summed absolute rates of the fluid sources, in the units of the
    # fluid balance per second (m^2/s in 2D, m^3/s in 3D).
    import h5py
    import numpy as np

    name = f"{prefix}.save.{frame:06d}.vtkhdf"
    with h5py.File(reference / name) as old, h5py.File(current / name) as new:
        def datasets(file):
            found = {}
            def visit(path, obj):
                if isinstance(obj, h5py.Dataset) and path.split("/")[-1] not in ("walltime_sec", "frame id"):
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


def compare(reference, current, frame, env, source_rate=0.0):
    # The standard comparator checks invariants and selected coordinates; also check
    # complete vectors/tensors, connectivity, material fields, force and marker records.
    exact = compare_physical_hdf5(reference, current, frame, source_rate=source_rate)
    log, _ = execute([sys.executable, str(ROOT / "benchmarks-cores/compare.py"),
                      str(reference / "result"), str(current / "result"), str(frame)],
                     current, env, f"compare-{frame}.log")
    return exact and "Status: BIT-EXACT" in log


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
    results = {"comparison": "All VTKHDF and Checkpoint datasets exact and finite; walltime_sec and frame id excluded",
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
    optional = [(name,ndims) for name in ("hydraulic","hydraulic-sources","pt-hydraulic","thermal-off")
                for ndims in ((2,3) if args.serial3d else (2,))]
    for name,ndims in optional:
        cfg=configure(ndims,False,1000,steps=8,output_interval=2)
        if name=="thermal-off":
            cfg["control"]["has_thermal_diffusion"]="no"
        else:
            cfg["control"]["has_hydraulic_diffusion"]="yes"
            cfg["ic"]["porosity_by_mattype"]="[0.01]"
            cfg["mat"]["hydraulic_perm"]="[1e-20]"
        if name=="hydraulic-sources":
            # A well screen and a point source inside the mesh, so that they
            # cross rank boundaries, with timed flux on two faces: everything the
            # distributed pressure step assembles.
            x, z = float(cfg["mesh"]["xlength"]), float(cfg["mesh"]["zlength"])
            y = float(cfg["mesh"].get("ylength", "0"))
            cfg["mat"].update(hydraulic_perm="[1e-16]")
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
            # The physical-step solver must converge, including its
            # initial equilibrium, so the case starts from the
            # hydrostatic-equilibrium cfg.
            cfg = read_config(ROOT / "tests/functional/pt_hydrostatic_equilibrium.cfg",
                              inline_comment_prefixes=("#", ";"))
            cfg["sim"].update(modelname="result", max_steps="8", max_time_in_yr="1e20",
                              output_step_interval="2", output_time_interval_in_yr="1e20")
        label=f"optional-{name}-{ndims}d"
        reference,_=run(label+"-parent",cfg,executables["serial" if ndims==2 else "serial3d"])
        current,timing=run(label+"-mpi2",cfg,executables["mpi" if ndims==2 else "mpi3d"],2)
        exact=all([compare(reference,current,frame,env) for frame in range(1,5)])
        results["checks"].append(dict(case=label,ranks=2,bit_exact=exact,timing=timing))
        print(f"{label}: {'bit-exact' if exact else 'within rounding of the node sums'}",flush=True)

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
        label = f"surface-{name}"
        reference, _ = run(label + "-parent", cfg, executables["serial"])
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
    unsaturated = [("fixed", 2), ("remesh", 2), ("weighted", 2), ("inertia", 2)]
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

    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    print(f"Passed. Results: {work / 'results.json'}")


if __name__ == "__main__":
    main()
