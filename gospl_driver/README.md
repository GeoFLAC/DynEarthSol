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
- `gospl-remote.hpp`, `gospl-remote.cxx` - How an MPI build of DES reaches GoSPL
- `run_coupled.py` - Starts an MPI build of DES together with GoSPL
- `gospl_worker.py`, `gospl_surface.py`, `gospl_state.py` - GoSPL's processes in such a
  run: the calls of DES, the exchange with several GoSPL ranks, and the state for a restart
- `examples/` - A ready-to-run Gaussian weak zone rift, a DES cfg and its GoSPL YAML

## Prerequisites

To skip the setup below, use the Docker image ([Run with Docker](#run-with-docker)).

1. **GoSPL 2026.6.30 or later in a conda environment with Python 3.11.**
   Earlier releases do not read the letter boundary codes the example uses (see
   [GoSPL YAML](#gospl-yaml)). conda and mamba take the same arguments:
   ```bash
   conda create -n gospl -c geodels -c conda-forge "gospl>=2026.6.30" python=3.11 zlib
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
| `gospl_allow_inexact_restart` | `false` | Restart after a coupling, though GoSPL then starts again ([Known Limitations](#known-limitations)) |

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

### Run with MPI

An MPI build of DES runs GoSPL in processes of its own, with their own number of
MPI ranks. DES then loads neither Python nor GoSPL's libraries, so the two may use
different MPI libraries. The build needs METIS (see `doc/mpi.md`), but neither GoSPL
nor gospl_extensions:

```bash
make ndims=3 usempi=1 usegospl=1 -j4      # MPI_CXX=/path/to/mpicxx for another MPI
```

Start the run with `run_coupled.py`, with the gospl environment active, from the
directory that holds the GoSPL YAML. What follows `--` is the command that starts DES:

```bash
conda activate gospl
python ../run_coupled.py -n 2 -- /usr/bin/mpirun -n 4 ../../dynearthsol3d.mpi ./my-case.cfg
```

Name DES's `mpirun` by its path: in the active environment, plain `mpirun` is that of
GoSPL's MPI. `-n` is the number of GoSPL ranks, 1 by default, and `--help` lists the
other options. GoSPL's output goes to `gospl-worker.log`.

- **Cores.** Allocate one for each rank of both. DES and GoSPL take turns, but the ranks of
  most MPI libraries wait at full load, and those of DES do so while GoSPL works. GoSPL's
  ranks sleep while DES works. GoSPL's ranks are not bound to cores
  (`--gospl-mpiexec` changes that); if DES's are, bind them to others.
- **Hosts.** DES's rank 0 must run on the host of `run_coupled.py`, since they meet at a local
  socket. Other ranks can run on other hosts if all see the working directory.
- **Results.** They do not depend on the number of DES ranks. With one GoSPL rank they are those
  of the serial build. GoSPL's own result depends a little on its number of ranks: in the case of
  `tests/functional/check_gospl_mpi.py`, two ranks for one changed the surface by up to
  3 mm of 43 m of relief after one coupling, and by 35 mm of 424 m after six without a remesh.
- **Restart.** A run continues exactly. Beside each frame `x.save.000003.vtkhdf` GoSPL
  keeps its state in the folder `x.save.000003.gospl`; move or delete the two together. The
  restart needs the same number of GoSPL ranks, the same GoSPL and PETSc versions, and the
  same YAML but for the `output` section and `time: end`, which stay as they were in the run.
  Otherwise it stops with exit 22. The number of DES ranks may change.
  With `gospl_allow_inexact_restart = yes`, GoSPL starts again instead (see
  [Known Limitations](#known-limitations)). The state is a Python pickle, which can run code when
  it is read: restart only from frames that you trust.
- **Early stop.** `sim.max_walltime` ends the run with a frame and exit code 70, and a restart from it
  goes on exactly. So does SIGUSR1 to `run_coupled.py`, if the MPI launcher of DES passes it on, as Open
  MPI's does. Ctrl-C and SIGTERM to `run_coupled.py` end both programs at once, without a frame.
- **Failures.** If GoSPL's processes stop, DES stops with exit 53, and the reason is in
  `gospl-worker.log`. `run_coupled.py` returns DES's exit code.

`python tests/functional/check_gospl_mpi.py dynearthsol3d.mpi OUT --serial dynearthsol3d`
repeats the comparisons above.

## Coupling Details

DES and GoSPL exchange data following the ASPECT-FastScape simple coupling
scheme.

1. **Initialization**: GoSPL is initialized once from the YAML config file. At the first coupling event, GoSPL's elevation field (`hGlobal`) is seeded from DES's initial surface via `apply_elevation_data()`.
2. **Each coupling event** (every `gospl_coupling_frequency` DES steps, or every `gospl_coupling_interval_in_yr` years when `gospl_coupling_mode = time`):
   - **Time-averaged tectonic velocity** is computed as `Δcoord/Δt` over the coupling interval (not the instantaneous DES velocity), where `Δcoord` is each surface node's displacement since the previous event and `Δt` the model time elapsed since then. DES uses inertial scaling (quasi-dynamic formulation), so instantaneous velocities contain damped-wave components that are numerical artifacts and would perturb GoSPL's drainage network. Averaging over the interval filters these out. On the first coupling event and the first after a remesh, instantaneous velocity is used as a fallback.
   - DES surface velocities (vx, vy, vz) are IDW-interpolated onto the GoSPL mesh via `set_surface_velocity()`.
   - `run_and_get_erosion(dt)` advances GoSPL by one step of length `dt`. Internally: horizontal advection (vx, vy), vertical uplift (vz via `upsub`), SPL erosion, and hillslope diffusion are applied to GoSPL's `hGlobal`. The returned `delta_h` contains **only the erosion and diffusion component** — the uplift (`upsub * dt`) is subtracted before returning because DES already applied the same displacement through its Lagrangian mechanical solver. Returning the full delta_h would double-count the tectonic uplift.
   - DES adds `delta_h` (erosion + diffusion only) to its surface node z-coordinates. `delta_h` is not `Δcoord_z`: the latter is DES's tectonic displacement, the former the surface-process change added on top of it.
   - At the next mesh quality check, DES removes the markers above the new surface. Where the deposit on a surface facet has reached the volume of one marker, it adds a marker of `mat.mattype_sediment` (default 0): set it when the model has more than one material.
   - `delta_h` divided by the coupling interval is the speed of the surface until the next event. It limits the DES timestep as the speeds of the other surface processes do (`doc/time-step.md`, section 2.1.3).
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

### Performance note: GoSPL's threads

This is about the serial build; `run_coupled.py` gives each GoSPL rank one BLAS thread unless
`OPENBLAS_NUM_THREADS` is set. DES and GoSPL never run at the same time. `use_gospl()` is one
blocking call from DES's main loop, so the two take turns on the same cores.

GoSPL's own Python and Fortran code runs on one thread. The only part of a GoSPL
step that uses more threads is the BLAS library underneath numpy and PETSc. In the
conda-forge gospl environment that library is OpenBLAS, built with its own thread
pool (the `pthreads` build string in `conda list -n gospl openblas`). It is not
OpenMP, so DES's OpenMP settings inside a run do not reach it. When OpenBLAS loads,
it takes its thread count from `OPENBLAS_NUM_THREADS`, or from `OMP_NUM_THREADS`
if that is not set. So by default GoSPL's BLAS starts as many threads as DES's
OpenMP loops use.

For the `gaussian-weakzone-3d-with-gospl.cfg` example (`gospl_mesh_resolution = 500`),
those extra threads made GoSPL's step no faster. These are five coupling steps on a
4-core machine with `OMP_NUM_THREADS=4`. "CPU / wall" is the CPU time of all threads
during the GoSPL call divided by its real time, about how many cores were busy:

| Launch | GoSPL step, real time | CPU / wall |
|---|---|---|
| `OMP_NUM_THREADS=4` | 1.27–1.54 s | 3.6 |
| `OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1` | 1.07–1.36 s | 1.00 |

With one BLAS thread the step was a little faster, not slower, and it used a
quarter of the CPU time. An earlier test on a 64-core machine found the same: the
step took about 1.03 s with 4 threads and with 16, while the CPU time grew from
about 4 s to 17 s.

To give GoSPL its own thread count, set `OPENBLAS_NUM_THREADS` when launching DES.
DES itself does not call BLAS, so this changes only GoSPL's step, and
`OMP_NUM_THREADS` still sets the threads of DES's own loops:

```bash
OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 ./dynearthsol-gospl my-case.cfg
```

If the environment uses another BLAS, its own variable plays the same role:
`MKL_NUM_THREADS` for MKL, `BLIS_NUM_THREADS` for BLIS. One BLAS thread was best
for this example's GoSPL mesh. A much finer `gospl_mesh_resolution` gives the BLAS
calls more work and might benefit from a few threads; the CPU / wall ratio above
is a quick way to check.

### Known Limitations

- **Same interval, other velocity.** GoSPL 2026.7.14 keeps the matrix of its horizontal advection as long as the interval is the same, and gospl_extensions does not drop it when the velocity changes. So with one GoSPL rank, two couplings in a row over exactly the same interval, as with `fixed_dt`, both move the topography with the velocity of the first.

- **Coupling interval is a trigger, not a clamp.** In `gospl_coupling_mode = time`, `gospl_coupling_interval_in_yr` only gates *when* coupling fires (the time since the last coupling reaches it); the `dt` actually passed to GoSPL is that time itself. If DES's adaptive `dt` exceeds the configured interval, coupling fires every DES step and GoSPL's Δt silently becomes DES's `dt` instead of the configured value — there is no sub-stepping or truncation back to the nominal interval.

- **An older gospl_extensions keeps GoSPL's first hillslope operator.** GoSPL 2026.7.14 builds the operator for the interval of the first coupling event and rebuilds it only when the coastline moves (`_hillMat` in `gospl/sed/hillslope.py`). gospl_extensions drops it whenever the interval changes, since [GeoFLAC/gospl_extensions#3](https://github.com/GeoFLAC/gospl_extensions/pull/3). With a checkout from before that, each later event diffuses for the length of the first; in `steps` mode, with `hillslopeKa` of 100 m²/yr or more, the timestep then ran down to zero in tests. Run `git pull` in the checkout: the fix is in Python, which DES loads from the checkout, so nothing needs to be rebuilt.

- **Remeshing mid-interval.** The coupling clock (`GoSPLCoupling`) is time-based and unaffected by DES remeshing — a remesh occurring between two coupling events does not skip or reset the coupling schedule, and GoSPL's elevation state is not reseeded from DES after a remesh (consistent with "GoSPL owns the topography" above). A remesh renumbers the nodes, so the coupling event after one uses the instantaneous velocity instead of the time-averaged one, and the log says so: `GoSPL: instantaneous velocity at t=... yr: remeshed since the last coupling (surface nodes N0 -> N1)`.

- **In the serial build, a restart does not restore GoSPL's own surface.** (An MPI build does, see [Run with MPI](#run-with-mpi).) GoSPL itself starts again: its sediment is lost, its time is `time.start` of its configuration file, so that a climate or a sea level that changes with time starts again too, and at the first coupling its surface is set to the DES surface, as in a new run. So the run would continue in another way, and DES stops such a restart with exit 22. It also stops one from a frame that does not say whether GoSPL coupled before: a frame of an earlier revision, or of a run without GoSPL, unless it is of step 0. To continue a long run anyway, or to start GoSPL at a later frame, set `gospl_allow_inexact_restart = yes`: DES then only warns. Remove the setting after that restart, or later ones only warn too. A frame saves the time since the last coupling and the DES surface at its end, so the coupling keeps its schedule, its interval and the velocity over it. A restart from a frame before the first coupling needs no setting. It is exact if the `gospl_mesh.npz` of the run is in the folder. DES cannot tell whether the file is of this run, so it warns of it at every restart; without the file, it makes another mesh from the present surface.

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
| `Start DES with gospl_driver/run_coupled.py` | An MPI build was started without GoSPL's processes. See [Run with MPI](#run-with-mpi) |
| `GoSPL's processes stopped` (exit 53) | The error is at the end of `gospl-worker.log` |
| `Error in run_and_get_erosion: error code 77` ... `bad hmax in TSAdaptChoose()` | Intermittent PETSc error in marine deposition; the run recovers. See `examples/README.md` |
| Run is slow | GoSPL is called every step (`gospl_coupling_frequency = 1` by default). Raise it, or use `time` mode |

If GoSPL fails to initialize with a valid path, check that the YAML parses and
has the five required sections (see [GoSPL YAML](#gospl-yaml)).
