# GoSPL Coupling for DynEarthSol

This directory contains the code that couples DynEarthSol (DES) with
[GoSPL](https://github.com/Geodels/gospl) (Global Scalable Paleo Landscape
Evolution), a Python landscape evolution model for river incision, sediment
transport, hillslope diffusion and marine deposition. DES handles tectonics;
GoSPL handles the surface.

For a step-by-step walkthrough with exercises, see the tutorial
[Coupling with GoSPL](https://geoflac.github.io/DynEarthSol/docs/tutorial/couplinggospl).
This file is the reference kept with the code.

## Files

- `gospl-driver.hpp` - Header file for the GoSPL C++ interface wrapper
- `gospl-driver.cxx` - Implementation of the GoSPL C++ interface wrapper
- `examples/` - A ready-to-run Gaussian weak zone rift, a DES cfg and its GoSPL YAML

## Prerequisites

To skip the setup below, use the Docker image ([Run with Docker](#run-with-docker)).

1. **GoSPL 2026.6.30 or later in a conda environment with Python 3.11.**
   Earlier releases do not read the letter boundary codes the example uses (see
   [GoSPL YAML](#gospl-yaml)). conda and mamba take the same arguments:
   ```bash
   conda create -n gospl -c geodels -c conda-forge "gospl>=2026.6.30" python=3.11
   conda activate gospl
   ```
   With mamba, write `mamba` for `conda`; mamba 2 needs
   `mamba shell init --shell bash` (or `zsh`) once, then a new shell, before
   `mamba activate` works. If conda prints "retrying with next repodata
   source" and then stalls, it is using the slow classic solver: add
   `--solver=libmamba` (conda 23.10 or later), or set it once with
   `conda config --set solver libmamba`. See also
   [the GoSPL installation procedure](https://gospl.readthedocs.io/en/latest/getting_started/installConda.html).

2. **gospl_extensions**, the bridge between GoSPL (Python) and DES (C++). It
   provides a C++ entry point (`libgospl_extensions.so` and its header), the
   `EnhancedModel` GoSPL subclass that can be stepped externally, take imposed
   velocities and return an elevation change, and the interpolation between the
   DES and GoSPL meshes, which are built independently and at different
   resolutions. Build it with the gospl environment active:
   ```bash
   git clone https://github.com/GeoFLAC/gospl_extensions.git ~/opt/gospl_extensions
   cd ~/opt/gospl_extensions/cpp_interface
   command -v python3        # must be $CONDA_PREFIX/bin/python3
   make install-local                                                     # Linux
   make install-local PYTHON_LIBS="$CONDA_PREFIX/lib/libpython3.11.dylib" # macOS
   ```
   The build takes its Python headers from the first `python3` on `PATH`. If
   that is another Python (Homebrew's, say), it builds against the wrong
   headers without a warning: put `$CONDA_PREFIX/bin` first on `PATH`.
   On success it reports
   `✅ Installed locally to gospl_extensions/lib and gospl_extensions/include`,
   having created `lib/libgospl_extensions.so` and `include/gospl_extensions.h`,
   the layout DynEarthSol's Makefile expects.

## Build

GoSPL coupling is 3D only. The Makefile finds the gospl environment through
`CONDA_ENV_PATH`, by default `~/miniforge3/envs/gospl`. With the environment
active, `CONDA_ENV_PATH=$CONDA_PREFIX` works wherever it is (Miniconda, or a
Homebrew mamba, keep it elsewhere):

```bash
conda activate gospl          # or: mamba activate gospl
make clean
make ndims=3 usegospl=1 -j4 CONDA_ENV_PATH=$CONDA_PREFIX
```

`make config` shows what was picked. On macOS:

- OpenMP comes from the gospl environment's `libomp`, not Homebrew's. GoSPL's
  Python loads the environment's copy into the DES process, and two copies
  stop the run with `OMP: Error #15`.
- The paths to `libgospl_extensions.so` and `libpython` are written into the
  executable, so no `DYLD_LIBRARY_PATH` is needed. The `dynearthsol-gospl`
  wrapper could not pass one on anyway: macOS removes `DYLD_*` variables when
  it starts `/bin/bash`.

- `ndims=3` is required.
- `GOSPL_EXT_DIR` (default `~/opt/gospl_extensions`) and `CONDA_ENV_PATH`
  (default `~/miniforge3/envs/gospl`) locate the two prerequisites; set them on
  the command line, in the Makefile or as exported variables if yours are
  elsewhere.
  `PYTHON_VERSION`, `PYTHON_INCLUDE_DIR` and `PYTHON_LIB_DIR` cover a
  non-conda Python.
- The build also writes `dynearthsol-gospl`, a wrapper that puts
  `gospl_extensions/cpp_interface` on `PYTHONPATH` and runs `dynearthsol3d`.
  A successful build ends with `✅ DynEarthSol built with GoSPL support!`.

### Verify the build

```bash
./dynearthsol3d --help | grep gospl                # options registered?
conda activate gospl && python -c "import gospl"   # GoSPL importable?
ldd dynearthsol3d | grep python                    # linked to Python? (macOS: otool -L)
cat dynearthsol-gospl                              # wrapper script written?
```

If `dynearthsol-gospl` is missing, the build did not complete with
`usegospl=1`.

## Configuration

### DES parameters

All are in the `[control]` section; `examples/defaults.cfg` lists them and
`./dynearthsol3d --help` describes them.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `surface_process_option` | 0 | Set to **11** to enable GoSPL |
| `surface_process_gospl_config_file` | (empty) | Path to the GoSPL YAML, resolved relative to the working directory |
| `gospl_coupling_mode` | `steps` | `steps` or `time`, selecting which of the next two triggers coupling |
| `gospl_coupling_frequency` | 1 | Couple every N DES steps (`steps` mode) |
| `gospl_coupling_interval_in_yr` | 1000 | Couple every T model years (`time` mode) |
| `gospl_velocity_coupling` | `true` | Pass surface velocities (vx, vy, vz) to GoSPL |
| `gospl_mesh_resolution` | -1 | GoSPL node spacing in metres; -1 sizes it from the DES surface nodes |
| `gospl_mesh_padding` | 0.1 | Fraction by which the GoSPL mesh extends beyond the DES domain on each side |
| `gospl_mesh_perturbation` | 0.3 | Random perturbation of GoSPL node positions, as a fraction of the spacing (0-1) |

```cfg
[control]
surface_process_option = 11
surface_process_gospl_config_file = gospl_config.yml
gospl_coupling_mode = steps
gospl_coupling_frequency = 100
gospl_mesh_resolution = 500
```

For slow erosion, a large `gospl_coupling_frequency` (100 or more) cuts run
time: GoSPL runs less often over the accumulated time. If the result changes
when you lower it, the interval was too coarse.

### GoSPL YAML

The coupling drives the `EnhancedModel` from gospl_extensions, not stock GoSPL,
so a standard GoSPL configuration may not work. Start from
`examples/gospl_config_gaussian_weakzone_3D.yml` and keep its five required
sections: `domain`, `time`, `spl`, `diffusion` and `output`. The keys most
often changed:

| Key | What it sets |
|-----|--------------|
| `spl: K` | Bedrock river incision rate (erodibility) |
| `spl: m`, `spl: n` | Drainage-area and slope exponents of the stream power law (`n` defaults to 1) |
| `diffusion: hillslopeKa` | Hillslope diffusivity, m²/yr |
| `domain: flowdir` | Flow routing (`6` is multi-direction) |
| `domain: bc` | Boundaries in the order N, E, S, W: `o` open, `f` fixed, `w` wall. `'wowo'` opens east and west and closes north and south. The letters need GoSPL 2026.6.30 or later; earlier releases read only the digits `0` and `1`, in the order S, E, N, W |
| `domain: seadepo` | Marine deposition on or off |
| `sea: position` | Sea level in metres relative to the initial surface |

`time: dt` and `time: end` are overridden by DES at run time, but they still
bound `tout` (see [Output timing](#output-timing)). The GoSPL mesh is
generated at startup and saved as `gospl_mesh.npz` in the working directory.

### Output timing

GoSPL writes output on its own clock, every `time: tout` years, but only at a
coupling event. Each event runs GoSPL for one step, and GoSPL checks for output
at that step's start and end. Its clock starts at `time: start` and advances by
the coupling interval, so it trails DES time by whatever has accumulated since
the last event.

- **Outputs snap to coupling events.** A file is written at the first coupling
  event at or after each multiple of `tout`, so outputs are exactly `tout` apart
  only when the actual coupling times land on those multiples. A configured
  interval that divides `tout` does not guarantee it. In `time` mode an event
  fires once the accumulated DES time reaches `gospl_coupling_interval_in_yr`,
  usually overshooting it by part of a DES step that is not carried over (see
  [Known Limitations](#known-limitations)); in `steps` mode the interval in
  years follows DES's adaptive `dt`. Expect spacing near `tout`, off by up to
  one coupling interval.
- **A coupling interval longer than `tout` mislabels outputs.** Every event then
  writes, but the time stamped in the XDMF is the nominal output time,
  `start + k·tout`, which falls further behind the model time with each write.
  In `steps` mode the interval in years varies with DES's adaptive `dt`, so this
  can happen unnoticed.
- **`dt` and `end` still bound `tout`.** When GoSPL reads the YAML it raises
  `tout` to `dt` if smaller, and lowers it to `end − start` if
  `start + tout > end`, printing a one-line notice for each. Keep `dt ≤ tout`
  and `end` at least `max_time_in_yr`.

To line GoSPL frames up with DES frames, set `tout` to
`output_time_interval_in_yr` and couple at a divisor of it. GoSPL frames still
fall on coupling events, up to one coupling interval from the DES frame.

## Run

Run from the directory that holds the GoSPL YAML, since the path in
`surface_process_gospl_config_file` is resolved relative to the working
directory, not to the cfg. Or give an absolute path.

```bash
conda activate gospl          # or: mamba activate gospl
cd DynEarthSol/gospl_driver/examples
../../dynearthsol-gospl ./gaussian-weakzone-3d-with-gospl.cfg
```

To manage `PYTHONPATH` yourself, run the executable directly:

```bash
conda activate gospl
export PYTHONPATH="$HOME/opt/gospl_extensions/cpp_interface:${PYTHONPATH}"
cd DynEarthSol/gospl_driver/examples
../../dynearthsol3d ./gaussian-weakzone-3d-with-gospl.cfg
```

DES output goes to the working directory, GoSPL output to the YAML's
`output: dir`.

### Run with Docker

`GOSPL=1 ./build.sh` in the repository root builds `dynearthsol/gcc-11-gospl`
with the gospl conda environment, gospl_extensions and a 3D `dynearthsol3d`
already inside, and the environment activated in every
login shell. Put your cfg and GoSPL YAML in `./runs`, which is mounted at `~/DynEarthSol/runs`, and
run there, so the output lands back in `./runs` on the host:

```bash
docker run --rm -it --network none -v "$PWD/runs":/home/human/DynEarthSol/runs \
  dynearthsol/gcc-11-gospl bash -lc 'cd runs && ../dynearthsol-gospl your_input.cfg'
```

## Coupling Details

DES and GoSPL exchange data following the ASPECT-FastScape simple coupling
scheme.

1. **Initialization**: GoSPL is initialized once from the YAML config file. At the first coupling event, GoSPL's elevation field (`hGlobal`) is seeded from DES's initial surface via `apply_elevation_data()`.
2. **Each coupling event** (every `gospl_coupling_frequency` DES steps, or every `gospl_coupling_interval_in_yr` years when `gospl_coupling_mode = time`):
   - **Time-averaged tectonic velocity** is computed as `Δcoord/Δt` over the coupling interval (not the instantaneous DES velocity), where `Δcoord` is each surface node's displacement since the previous event and `Δt` the model time elapsed since then. DES uses inertial scaling (quasi-dynamic formulation), so instantaneous velocities contain damped-wave components that are numerical artifacts and would perturb GoSPL's drainage network. Averaging over the interval filters these out. On the first coupling event and the first after a remesh, instantaneous velocity is used as a fallback.
   - DES surface velocities (vx, vy, vz) are IDW-interpolated onto the GoSPL mesh via `set_surface_velocity()`.
   - `run_and_get_erosion(dt)` advances GoSPL by one step of length `dt`. Internally: horizontal advection (vx, vy), vertical uplift (vz via `upsub`), SPL erosion, and hillslope diffusion are applied to GoSPL's `hGlobal`. The returned `delta_h` contains **only the erosion and diffusion component** — the uplift (`upsub * dt`) is subtracted before returning because DES already applied the same displacement through its Lagrangian mechanical solver. Returning the full delta_h would double-count the tectonic uplift.
   - DES adds `delta_h` (erosion + diffusion only) to its surface node z-coordinates. `delta_h` is not `Δcoord_z`: the latter is DES's tectonic displacement, the former the surface-process change added on top of it.
3. GoSPL **owns** the topography between coupling events and accumulates its drainage network state continuously. DES remeshing does **not** reset GoSPL's elevation or drainage state, so drainage divides survive mesh adaptation.
4. **Padded GoSPL mesh**: the GoSPL mesh extends beyond the DES domain by `gospl_mesh_padding` on each side, keeping DES surface nodes away from GoSPL's boundary artifacts.

```
 DES time    t_prev   ────────── DES steps ──────────    t_now
               │◄────────── Δt = t_now − t_prev ──────────►│
          coord_prev                                   coord_now
               └───── Δcoord = coord_now − coord_prev ─────┘
 At t_now:
   DES ───────── v̄ = Δcoord / Δt  (vx, vy, vz) ─────────►  GoSPL
                                                             │  advances Δt:
                                                             │  advection, uplift,
                                                             │  incision, diffusion
   DES ◄──── Δh (erosion + diffusion, uplift removed) ───────┘
   DES then sets   z_surface ← z_surface + Δh
```

### Performance Note: GoSPL's Step Cost Is Mostly Parallel

GoSPL prints its own `--- step done in X s` line. That number comes from Python's `time.process_time()`, which adds up CPU time across every thread, not real wall-clock time. GoSPL runs in the same process as DES (through the `gospl_driver` C++ to Python bridge), so it inherits DES's `OMP_NUM_THREADS` setting. The numerical libraries it calls, PETSc's solves and numpy's BLAS/LAPACK backend, are themselves OpenMP-parallel, even though GoSPL's own Python code never spawns a thread itself.

We checked this by timing the actual call directly: from DES's `vel DES->GoSPL...` print right before the call, to GoSPL's own `step done in...` print right after it returns, then comparing that against `/proc/<pid>/stat`'s `utime+stime`. At `OMP_NUM_THREADS=4`:

| Wall-clock time | CPU time (all threads) | ratio |
|---|---|---|
| ~1.04 s | ~4.1–4.3 s | ~4.0 |

So a step logged as "5 s" is really only about **1 second of real time**, with close to all available cores busy for that second. DES's own OpenMP work and GoSPL/PETSc/BLAS's OpenMP work never actually overlap in time. `use_gospl()` is one blocking call from DES's serial main loop, so the two sides take turns using the same cores instead of competing for them. If you want to estimate how long a run actually takes from the logged GoSPL step times, divide by the thread count (`OMP_NUM_THREADS`) instead of trusting the printed number as-is.

**One caveat: a busy-core ratio isn't the same as a guaranteed speedup.** A CPU/wall ratio of about 4.0 tells us roughly 4 threads were busy almost the whole time, which is good evidence the work really is spread across threads and not stuck in one small serial chunk. But it doesn't prove that the same step on a single thread would take exactly 4 times as long. Some of that 1 second is genuinely parallel work in PETSc's solves and BLAS calls, which tends to scale well at this problem size. But anything inherently serial, like Python-level bookkeeping or moving data between DES and GoSPL, takes the same wall time no matter how many threads you give it. Because of that serial leftover, the true single-thread time is probably somewhat less than 4 times the current wall time (maybe 2 to 3 times), not a full 4 times. Nailing down the exact number would mean timing the same call directly at `OMP_NUM_THREADS=1` versus `=4` on their own, which we haven't done yet.

**A known issue: for this example's problem size, GoSPL's step stops getting faster past about 4 OpenMP threads, no matter how many more you give it.** We ran this on a 64-core, 128-thread machine with plenty of room to spare, so `OMP_NUM_THREADS=16` is nowhere close to overloading it. Repeating the same timing test at `OMP_NUM_THREADS=16`, on the `gaussian-weakzone-3d-with-gospl.cfg` example (`gospl_mesh_resolution = 500`, which gives a GoSPL mesh of **9195 surface nodes**), gave:

| Wall-clock time | CPU time (all threads) | ratio |
|---|---|---|
| ~1.035 s | ~17.0–17.4 s | ~16.7 |

The wall-clock time barely moved from the 4-thread case (about 1.035 seconds either way). Going from 4 threads to 16 bought no real speedup at all, even with 16 real cores sitting there ready to use. The extra CPU-seconds burned (about 17 seconds instead of about 4) reflect genuine thread activity, not threads spinning idle. At this particular mesh size (9195 nodes), there just isn't enough independent work to keep more than about 4 threads usefully busy. We haven't pinned down the exact reason, whether it's the problem size itself, a thread cap built into PETSc or BLAS, or a memory bandwidth limit.

**This 4-thread plateau is a fact about this one example, not a general rule for GoSPL.** A finer `gospl_mesh_resolution` (more GoSPL surface nodes) would hand PETSc's solves and the BLAS calls more independent work each step, and the point where adding threads stops helping would probably move higher too. We haven't measured that though, so don't assume "about 4 threads" is right for a different problem. Run the same wall-clock/CPU-time timing test (described above) on your own problem's mesh size before picking a `gospl_thread_count`.

#### Giving GoSPL its own thread count, separate from DES's (`gospl_thread_count`)

For this example's mesh size, GoSPL's step gets nothing out of more than about 4 threads (see above), so letting it use DES's full thread count just wastes cycles.

By default, `gospl_thread_count` is `-1`, meaning GoSPL's PETSc/BLAS calls just use whatever OpenMP thread count DES itself is already running with, exactly as before this option existed. Nothing changes until you set it to something else. To give GoSPL its own, smaller thread count instead, set this in `[control]`:

```
gospl_thread_count = 4   # thread count during GoSPL calls only; -1 (default) keeps the old behavior above
```

`GoSPLDriver::run_and_get_erosion()` calls `omp_set_num_threads(gospl_thread_count)` right before calling into GoSPL, then puts DES's own thread count back (it captures that count with `omp_get_max_threads()` beforehand) as soon as the call returns. So this only touches the GoSPL part of each coupling cycle, not DES's own stepping.

**This is a plain override, not a ceiling.** Setting `gospl_thread_count` higher than DES's own thread count gives GoSPL *more* threads than DES is using, not fewer. In practice you'll usually want it set *lower* than DES's own thread count, not higher. When DES is coupled to GoSPL, it's solving the full 3D volume mesh every mechanical step, which generally needs more threads to keep up than GoSPL's step does, since GoSPL only touches its own surface mesh, usually a much smaller one. So the usual setup is a higher `OMP_NUM_THREADS` for DES's own stepping and a lower `gospl_thread_count` for GoSPL's part of each coupling cycle, not the other way around.

### Known Limitations

- **Coupling interval is a trigger, not a clamp.** In `gospl_coupling_mode = time`, `gospl_coupling_interval_in_yr` only gates *when* coupling fires (`accumulated_dt >= gospl_coupling_interval_in_yr`); the `dt` actually passed to GoSPL is `accumulated_dt` itself. If DES's adaptive `dt` exceeds the configured interval, coupling fires every DES step and GoSPL's Δt silently becomes DES's `dt` instead of the configured value — there is no sub-stepping or truncation back to the nominal interval.

- **Remeshing mid-interval.** The coupling clock (`accumulated_dt`/`step_counter`) is time-based and unaffected by DES remeshing — a remesh occurring between two coupling events does not skip or reset the coupling schedule, and GoSPL's elevation state is not reseeded from DES after a remesh (consistent with "GoSPL owns the topography" above). A remesh renumbers the nodes, so the coupling event after one uses the instantaneous velocity instead of the time-averaged one, and the log says so: `GoSPL: instantaneous velocity at t=... yr: remeshed since the last coupling (surface nodes N0 -> N1)`.

- **GoSPL mesh domain is fixed at initialization.** `generate_mesh()` runs once, at startup, sized to the DES model's *initial* top-surface extent plus `gospl_mesh_padding` (default 10%) on each side. It is never regenerated during the run (and on restart, an existing mesh file is reused as-is rather than rebuilt). There is currently no mechanism to re-center or resize the GoSPL domain as the DES model deforms. Consequently, the padding fraction effectively upper-bounds the lateral extension the DES model can accumulate before its surface nodes migrate out of the padded domain's interior and approach the GoSPL mesh boundary, where the truncated-drainage-basin / BC-enforcement artifacts the padding was meant to avoid can reappear. No runtime check warns when this happens, so choose a generous `gospl_mesh_padding` for strongly extensional models.

### Coupling API (`GoSPLDriver` C++ class)

These calls are internal, but their names appear in the log.

| Method | Purpose |
|---|---|
| `set_surface_velocity(coords, vx, vy, vz, n)` | IDW-interpolate DES velocities onto GoSPL mesh |
| `run_and_get_erosion(dt, coords, n, out, k, p)` | Advance GoSPL one step; return `delta_h` at query points |
| `apply_elevation_data(coords, elev, n, k, p)` | Seed GoSPL `hGlobal` from DES surface (called once at init) |
| `interpolate_elevation_to_points(coords, n, out, k, p)` | Query current `hGlobal` at arbitrary coordinates |

## Troubleshooting

Most of these come from a path assumption, fixed by a directory variable in the
Makefile or by changing directory before running.

### Build Issues

| Message | Cause and fix |
|---------|---------------|
| `cannot find -lpython3.11`, or (macOS) `no such file` for `libpython3.11.dylib` | The gospl environment is not at `~/miniforge3/envs/gospl` with Python 3.11. Set `CONDA_ENV_PATH` |
| `ld: library 'python3.11' not found`, building gospl_extensions on macOS | Pass `PYTHON_LIBS="$CONDA_PREFIX/lib/libpython3.11.dylib"` to `make install-local` |
| `cannot find -lgospl_extensions` | gospl_extensions is not built at `~/opt/gospl_extensions`. Set `GOSPL_EXT_DIR` |
| `gospl-driver.hpp: No such file` | The `gospl_driver` directory is missing from the source tree |

### Runtime Issues

| Message | Cause and fix |
|---------|---------------|
| `GoSPL not initialized`, or an `ImportError` for `gospl` | The gospl environment is not active: `conda activate gospl` |
| macOS: `Library not loaded: libgospl_extensions.so` | DES was built from an older checkout, or gospl_extensions moved. Rebuild DES: `make clean`, then the build above (set `GOSPL_EXT_DIR` if it moved) |
| macOS: `OMP: Error #15: ... libomp.dylib already initialized` | DES was built with another `libomp` than the gospl environment's. Rebuild with `CONDA_ENV_PATH` pointing at that environment |
| `No module named 'gospl_python_interface'` | `PYTHONPATH` lacks `gospl_extensions/cpp_interface`. Use the `dynearthsol-gospl` wrapper, or export it as in [Run](#run) |
| `The input file is not found`, `Unable to open file` | The YAML path is resolved from the working directory. Run from the YAML's directory or use an absolute path |
| `Error in run_and_get_erosion: error code 77` ... `bad hmax in TSAdaptChoose()` | Intermittent PETSc error in marine deposition; the run recovers. See `examples/README.md` |
| Run is slow | GoSPL is called every step (`gospl_coupling_frequency = 1` by default). Raise it, or use `time` mode |

If GoSPL fails to initialize with a valid path, check that the YAML parses and
has the five required sections (see [GoSPL YAML](#gospl-yaml)).
