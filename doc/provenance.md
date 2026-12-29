# Provenance

DES records where each build, run and frame came from:

| What | Where |
|---|---|
| The build | in the executable, as a `build.snapshot` block |
| The run | in `<modelname>.manifest`, beside the model's output |
| Each frame | in the frame: a `/provenance` group |

Times are local, with their UTC offset and zone: `2026-09-26T18:53:59-05:00 CDT`. Unknown values
read `"unknown"`, `-1` or `0`.

## The build

The `build.snapshot` block holds the revision, make options, dependency versions and providers,
toolchain, and the compile and link flags. Read it without running the executable:

```bash
strings <exe> | grep '^build\.snapshot\.'
```

A toolchain that also puts the block in `.debug_*` may print it more than once; the copies are
identical.

### Uncommitted changes

`make snapshot_diff=1` (off by default) also embeds the working-tree diff:

```bash
strings <exe> | sed -n '/^build\.code-changes\.begin :$/,/^build\.code-changes\.end   :$/p'
```

* The diff covers `*.c *.h *.cxx *.hpp *.cpp *.cu`, `Makefile` and `3x3-C/Makefile`, tracked in
  `HEAD` only.
* Other changed files are counted, not embedded.
* The `-dirty` suffix of `rev` and the `dirty=` counts use the same file patterns.

## The run: `<modelname>.manifest`

The manifest uses the cfg format, with these sections in this order:

| Section | What it holds |
|---|---|
| `[runtime.model]` | the model name, the start time, and on a restart the model and frame it read |
| `[runtime.host]` | the OS, the user@host running it, the CPU and its cores, the memory |
| `[runtime.device]` | `kernel` (`CPU` or `GPU`) and `knn` (`kdtree` or `lbvh`), the neighbour search of the remesh; on a GPU run, the device, its driver and memory |
| `[runtime.threads]` | whether OpenMP is on, the team size, and the wait policy |
| `[runtime.mpi]` | MPI builds only: ranks, nodes, ranks per node, threads per rank, the MPI thread level and the MPI library |
| `[runtime.env]` | the thread and device variables that are set, DES's own macOS default included |
| `[build.*]` | the executable's `build.snapshot` block, and `exe_mtime`, the file's own mtime |
| `build.code-changes` | under `snapshot_diff=1` the diff, else a line saying it was not embedded |
| `[runtime.end]` | how the run ended; see below |

* `omp_threads` is the team size as measured, not read from `OMP_NUM_THREADS`. `OMP_NUM_THREADS`
  sets the team; unset, OpenMP takes every logical CPU, which on a hybrid CPU includes the
  efficiency cores.
* `omp_wait_policy_src` says who set the wait policy: `env`, `des-default` or `runtime`.
* The run prints the same sections at start, one line each as `[group][topic]`: `[build][...]`
  lines, then `[runtime][...]`. `has_runtime_info_display = no` in the cfg silences them.

### When it is written

The record is written with the first frame, together with the first `.info` row.

* A fresh run starts the file over.
* A restart appends its record, after a `# ---- restart: another record follows ----` line.
* A run that dies before its first frame leaves the file as it was.
* A GPU build that finds no device appends its record at once, after a
  `# ---- a run that could not start follows ----` line.
* A manifest deleted or emptied during the run gets its start record back at the end, after a
  `# ----` line saying so.

### How the run ended: `[runtime.end]`

When the time loop ends, `[runtime.end]` closes the record. A record without it died, was killed,
or is still running.

Its first three fields are `end_time`, `stopped_by` (`max_steps` or `max_time_in_yr`) and
`wall_time`, so this shows how every run of a sweep ended and how long it took:

```bash
grep -A3 '^\[runtime.end\]' */*.manifest
```

The other fields:

| Fields | What they say |
|---|---|
| `last_step`, `steps_this_run`, `model_time_yr`, `nnode`, `nelem` | how far it got |
| `cpu_time`, `mem_peak_rss_gib` | what it cost |
| `init_time`, `compute_time`, `remesh_time`, `output_time` | the screen's time summary |
| `compute_sec_per_step` | the compute time over `steps_this_run` |
| `remeshings`, `remesh_sec_per_remesh` | this run's remesh count and average (the log's `Remeshing starts (#N` counts the model's) |
| `outputs`, `output_sec_per_output` | the output count and average; the time includes checkpoints |
| `phase_change_time`, `phase_changes`, `phase_change_sec_per_call` | the time phase changes took, with the serpentinization grid that serves them, their count and average; without a phase change, only the time |
| `surface_time`, `surface_process_calls`, `surface_sec_per_call` | the time surface processes took, their count and average |

* As on screen, wall = init + compute + remesh + output + phase changes + surface processes.
* Under MPI, the remesh, phase-change and surface-process times include gathering the fields
  to rank zero and sending them back.
* `compute_sec_per_step` is left out when the run made no step, `remesh_sec_per_remesh` when it
  did not remesh, and the three phase-change fields when no phase change ran.
* Every total is written twice, to read and in seconds to the millisecond:
  `wall_time = 3d 01:01:11` (the day part from one day up) and `wall_time_sec = 262871.412`.

### Which executable wrote it

A manifest describes the executable that *wrote* it. To see whether that executable was rebuilt
since, compare the manifest's `exe_mtime` and `state_time` with the executable you have now. A
plain `cp` or `touch` moves the mtime, so `exe_mtime` dates the file, not the build.

## Each frame

Every frame names its own origin:

```bash
h5dump -A -g /provenance <model>.save.000000.vtkhdf
```

### Where it came from

| Fields | What they say |
|---|---|
| `code_rev`, `code_branch`, `code_dirty`, `code_origin`, `code_state_time` | the source |
| `build_os`, `builder`, `exe_mtime` | the build's OS and user@host, the executable's mtime |
| `os`, `runner`, `cpu_model`, `logical_cores`, `mem_total_gib`, `kernel` | the machine it ran on |
| `omp_threads` | the team size at this write, as measured; `-1` in an `openmp=0` build |
| `restart_from` | `no`, or the `<model>:<frame>` this run restarted from |
| `gpu_model`, `gpu_device`, `gpu_visible_devices`, `gpu_cuda_driver` | the GPU, on a GPU run |
| `gpu_mem_total_gib`, `gpu_mem_free_at_start_gib` | its memory |

`gpu_mem_free_at_start_gib` is genuinely free device memory, unlike the host's MemAvailable
estimate. The static host inventory (physical, performance and efficiency cores, free memory at
start) is in the `.manifest` only.

### The cfg, the defaults and the build

Three text datasets of `/provenance` hold what made the frame:

| Dataset | What it holds |
|---|---|
| `cfg` | the input file of the run, byte for byte, comments included; for a restart leg, the merged cfg (below) |
| `defaults` | the default of every key of the executable, one `section.key = value` line each, sorted; a key without a default is its name alone |
| `build` | the executable's `build.snapshot` block |

Read one without a DES tool:

```bash
h5dump -d /provenance/cfg -b -o run.cfg <model>.save.000000.vtkhdf
```

* Numbers in `defaults` have the fewest digits (6 to 17) that read back to the value; a bool is `0`
  or `1`.
* A record is in the frame only, not in a marker file (`sim.has_separate_marker_file`).

A restart prints one block after the cfg check and before the `[build]` report. It names the
frame and both build revisions, then each key whose value differs from the parent's cfg, then each
default that differs between the frame's executable and this one:

```
Warning: control.key_a takes this build's default 1e-10; result:12 ran with 1e-12. Set it in the cfg to keep 1e-12.
[restart][frame] result:12, written by v2.0.2-960-g<hash>; this executable is v2.0.2-971-g<hash>
[restart][cfg] sim.max_time_in_yr = 4e6  (was 2e6)
[restart][cfg] mesh.min_quality = 0.5  (was the default 0.4)
[restart][cfg] control.damping_factor = the default 0.8  (was 0.3)
[restart][cfg] sim.key_e: retired in this build  (was 7)
[restart][defaults] changed, in effect: control.key_a  1e-12 -> 1e-10
[restart][defaults] changed, set in cfg: mesh.key_b  0.01 -> 0.05
[restart][defaults] changed, set in the parent's cfg: control.key_f  0.7 -> 0.8
[restart][defaults] new: sim.key_d = 0
[restart][defaults] retired: mat.key_c  (was 3)
```

* `[restart][cfg]`, with and without `is_inheriting_frame_cfg`: a changed value; a key that the
  parent's cfg did not set, with the default that the parent used; a key that a full cfg drops, with
  the default that the run now takes; a key of the parent's cfg that this build retired.
* "Set in cfg": the input file of the restart sets the key. "In effect": neither the input file
  nor the parent's cfg sets it, so the run takes another value than the parent did. This kind
  changes the run, so it comes first, and each such key also gets a `Warning:` line on stderr,
  with the warnings of the cfg check. "Set in the parent's cfg": the parent did not use its
  default; the `[restart][cfg]` line gives the value now.
* Equal lists print no `[restart][defaults]` line. A frame of restart revision 5.4 or earlier holds
  no records, and one that `utils/convert_checkpoint.py` converted holds empty ones: the restart
  prints no block.
* `defaults` holds the declared defaults only. A default that DES resolves from other keys at
  start (`mat.porosity`, `mat.biot_coeff`, ...) is not compared.

### A restart from the stored cfg

With `sim.is_inheriting_frame_cfg = yes` the stored cfg is the base of the restart, and a key of the
input file replaces the stored one:

```ini
[sim]
is_restarting = yes
is_inheriting_frame_cfg = yes
restarting_from_modelname = result
restarting_from_frame = 12
max_time_in_yr = 4e6   # 4 Myr
```

The block above lists each key that the file replaced, as `[restart][cfg]` lines. A frame of restart
revision 5.4 or earlier, or a converted one, holds no cfg: restart with a full cfg.

The frames of a restart leg store the merged cfg, with and without `is_inheriting_frame_cfg`, so
that the cfg shows the history of the run:

```ini
# The description of the first run.
# ---- restart from result:12 ----
# The description of the restart.
[sim]
# max_time_in_yr was 2e6 in result:12 # 2 Myr
max_time_in_yr = 4e6   # 4 Myr
```

* The comment block at the top of each leg's cfg stays, below a line that names the parent frame.
* A key that the leg changes keeps the parent's line above it as a note, `# <key> was <value> in
  <model>:<frame>`, with the parent's comment. A key that the parent did not set has its default
  as the old value. Values compare as values: `4e6` and `4000000` give no note.
* A key that a full cfg drops: `# <key> = <value> in <model>:<frame>, now the default <default>`;
  a key that this build retired: `..., retired in this build`.
* The notes of earlier legs stay. `is_restarting` and `restarting_from_*` get no note, and
  `is_inheriting_frame_cfg` is not stored.
* Without `is_inheriting_frame_cfg`, the input file is the base and its layout and comments stay;
  with it, the stored cfg is the base.

### Restore the cfg of a frame

```bash
python utils/recreate_cfg.py <model>.save.000012.vtkhdf -o run.cfg    # without -o: to the screen
```

The tool (h5py) writes the stored cfg below a header:

```ini
# ==== restored by utils/recreate_cfg.py from result.save.000012.vtkhdf (written 2026-12-28T10:02:11-06:00 CST) ====
# Restart: no
#
# Executable: DynEarthSol v2.0.2-1330-g<hash>, clean, branch master
#   git clone https://github.com/GeoFLAC/DynEarthSol.git && cd DynEarthSol
#   git checkout <hash>
#   make ndims=2 opt=2 openmp=1
# Toolchain:  compiler=Apple LLVM 21.0.0 (clang-2100.5.3.3) target=arm64-darwin
# Libraries:  hdf5=2.1.0(brew) openmp=202011(brew) libcxx=220106(toolchain) cli11=2.7.2(vendored)
# Compile:    -O2 -std=c++17 -g -Xpreprocessor -fopenmp   Defines: -DGPP1X -DSOA
# Ran on:     macos-26.6, Apple M3 Max, omp_threads=6, CPU kernel
# Input files that this cfg sets (not stored): rifting-2d.poly
# ==== end of the recreate_cfg.py header ====
```

* A build from a changed tree gets a warning line with the `code_dirty` counts: the revision alone
  does not rebuild it.
* The list of input files holds the files that the cfg sets: a file that the run reads through a
  default (`mesh.poly_filename = mesh.poly`) is not listed.
* The cfg of a restart leg is a restart cfg: `Restart:` names the frame that its rerun needs.
* A header that an earlier restore wrote, and that a rerun stored, is replaced: a cfg restored twice
  has one header.
* The tool does not read `defaults`. A fresh rerun on another revision takes that revision's
  defaults without a word: compare the frame's `defaults` with the executable's first
  (`h5dump -d /provenance/defaults -b -o defaults.txt` on a frame of each).
* Not promised: the same bits on another machine, compiler or thread count. The header names them.

### Health over the run

Each frame also samples the run and the machine at its write, so a run's frames form a time
series:

| Fields | What they say |
|---|---|
| `mem_rss_gib`, `mem_peak_rss_gib` | this run's memory, now and its peak so far |
| `mem_avail_gib`, `load_avg_1m` | the machine's available memory and 1-minute load |
| `cpu_time_sec` | this run's CPU time |
| `gpu_mem_used_dev_gib` | the device memory in use: the whole device, not this run |
| `write_time` | when the frame was written |

Read the series with its caveats:

* `mem_rss_gib` and `cpu_time_sec` restart from zero on a restart leg.
* `mem_rss_gib` also falls when the kernel reclaims pages under external pressure (macOS).
* `cpu_time_sec / (walltime_sec x omp_threads)` cannot see a stall while workers spin, which is
  the macOS default, since DES sets `OMP_WAIT_POLICY=active` there.
* `mem_avail_gib` and `load_avg_1m` say whether the machine itself went bad rather than the model,
  and include this run's own load.
