<!-- Citation & License -->
[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.20293557-blue.svg)](https://doi.org/10.5281/zenodo.20293557)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
<br> <!-- CI on master -->
[![Nightly](https://github.com/GeoFLAC/DynEarthSol/actions/workflows/nightly.yml/badge.svg)](https://github.com/GeoFLAC/DynEarthSol/actions/workflows/nightly.yml)
[![Docker](https://github.com/GeoFLAC/DynEarthSol/actions/workflows/docker.yml/badge.svg)](https://github.com/GeoFLAC/DynEarthSol/actions/workflows/docker.yml)

# Overview

DynEarthSol, DES in short, is a finite element code that solves the momentum
balance and the heat transfer in Lagrangian form using unstructured meshes, in
two or three dimensions. It can be used to study the long-term deformation of
Earth's lithosphere and problems alike.

# Building DES

## Getting the Source Code
This repository uses Git submodules for three libraries: `nanoflann` and `mmg`
(always) and `knn-bvh` (with `openacc=1`). `make` initializes the ones a build
needs. It downloads a submodule only if no local copy has the pinned commit (see
[Building without a network](#building-without-a-network)).

For environments without internet access (such as certain HPC compute nodes), pre-downloading all dependencies is highly recommended. To ensure all necessary source files are downloaded upfront, clone the repository with its submodules using the `--recurse-submodules` flag:

```bash
git clone --recurse-submodules https://github.com/GeoFLAC/DynEarthSol.git
```

If you have already cloned the repository without the submodules, you can initialize and update them by running the following command inside the DynEarthSol directory:

```bash
git submodule update --init --recursive
```

### Building without a network
`make` needs no network if a DES on the same machine, or on a shared disk, has
the submodules. It takes them from there in

* a `git worktree`, from its main clone, and
* a clone of a local path, such as `git clone ~/DynEarthSol test`, from that
  path.

To use the MMG that is built there too, instead of compiling it again, add its
two directories:

```bash
make MMG_INCLUDE=$HOME/DynEarthSol/mmg/build/include MMG_LIB_DIR=$HOME/DynEarthSol/mmg/build/lib
```

Git can also take a submodule from your own copy instead of GitHub, for example on
a server that you reach over ssh. Make the copy once with `git clone --bare`, set
`uploadpack.allowReachableSHA1InWant` to `true` in it, and redirect the URL on each
machine:

```bash
git config --global url."ssh://server/path/mmg.git".insteadOf https://github.com/MmgTools/mmg.git
```

Do the same for `nanoflann` and, with `openacc=1`, for `knn-bvh` and its own
submodule [lbvh](https://github.com/ToruNiina/lbvh). For a copy on a local path, git
also needs `protocol.file.allow` set to `always`. Update the copies when DES moves a
submodule.

## Requirements

Install the dependencies with your package manager; the build finds them on its
own, with no paths to edit and none to pass on the command line.

```bash
# macOS (Homebrew, with the Xcode Command Line Tools for clang, make and git)
# -- libomp because Apple clang ships no OpenMP runtime
brew install libomp cmake hdf5

# Debian / Ubuntu
sudo apt install git g++ make cmake libhdf5-dev

# Fedora / RHEL
sudo dnf install git gcc-c++ make cmake hdf5-devel
```

The requirements in detail:
* You will need a C++17 compiler: g++ 8 or newer, nvc++ 25.7 or newer (NVIDIA
  HPC SDK), or clang++ 5 or newer. CI builds with g++ 8 through 15, nvc++
  25.7, clang 14 and 18, and the Apple clang of the current macOS runner.
  Intel's compilers, the classic `icpc` and the oneAPI `icpx`, are not
  supported, nor is PGI's `pgc++`: `make check-deps` refuses them.
* Git, which `make` uses to fetch the submodules (see
  [Getting the Source Code](#getting-the-source-code)).
* cmake 3.5 or newer, which configures the `mmg` submodule (see
  [Submodules](#submodules)).
* [HDF5](https://www.hdfgroup.org/solutions/hdf5/): DES writes its results in
  the HDF5-based [vtkhdf](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format)
  format, which is compressed (up to 50 % smaller) and opens directly in ParaView.
  * HDF5 must be version 1.10.3 or newer, which `make check-deps` checks, and have
    its deflate filter, as it has by default.
  * The build locates it via `pkg-config` and then the usual install layouts,
    picking the prefix that matches the host architecture: on a Mac that has
    used both Homebrew prefixes, `h5cc` and `pkg-config` on `PATH` are often the
    x86_64 ones.
  * With `useexo=1` it looks first in seacas's prefix, and on Linux with
    `usegospl=1` in the prefix of the embedded Python. On Linux the first HDF5
    library loaded answers every HDF5 call in the process, so DES must link the
    one that seacas's NetCDF or GoSPL's h5py loads: `make check-deps` asks
    libexodus which one that is, checks the Python's lib directory for another
    `libhdf5.so`, and stops the build, with the fix, on a mismatch. A pip wheel
    of h5py brings its own HDF5 instead: DES loads such an h5py so that it uses
    its own libraries first.
  * `HDF5_INCLUDE_DIR` and `HDF5_LIB_DIR` force one specific HDF5, an HPC module,
    a conda env or a hand-built copy:
    `make HDF5_INCLUDE_DIR=/prefix/include HDF5_LIB_DIR=/prefix/lib`.
    Set both: with one set, detection fills neither, so a partial override
    cannot pair the headers of one install with the library of another.
  * A directory with only a static `libhdf5.a` links when the archive needs no
    library but zlib: the build adds only `-lz` (Homebrew's also needs
    `-lsz -laec`).
* [zlib](https://zlib.net), with its headers, which compresses the results. The
  HDF5 packages above bring it; in a conda env, install `zlib`.
* The config-file parser, [CLI11](https://github.com/CLIUtils/CLI11) 2.7.2, is
  vendored as a single header in `third_party/CLI11/`; there is nothing to
  install for it.
* The Python tools (`2vtk.py`, `2vtk-legacy.py`, `Dynearthsol.py`) need Python 3
  with NumPy and SciPy, plus h5py to read vtkhdf output.
* **macOS users**: Apple clang has no built-in OpenMP, so the runtime has to
  come from somewhere; `brew install libomp` is the whole answer for most
  people. See [OpenMP on macOS](#llvm) for the search order, the overrides, and
  how to build LLVM OpenMP from source when a package manager is not an option.

## Building

From the repository root:

```bash
make ndims=2    # 2D executable, dynearthsol2d
make            # 3D executable, dynearthsol3d
```

That is the whole procedure. `make config` prints the compiler and every
dependency path the build resolved to; it is the quickest way to see that
something was found somewhere you did not expect, and the most useful thing to
paste into a bug report. The subsections below cover the cases where the
defaults are not what you want.

### Build options

* Options go on the command line (`make ndims=2 openmp=0`) or into the
  corresponding variable at the top of the `Makefile`; the command line wins.
  Changing a flag rebuilds what it reaches, so no `make clean` is needed.
* `make check-deps` verifies the external libraries, including their
  architecture, without building.
* `HDF5_INCLUDE_DIR`, `HDF5_LIB_DIR` and `NVHPC_DIR` sit
  together in an **Optional paths** block near the top of the `Makefile`. All
  may stay blank; set them only to force a specific install, which skips
  detection for that dependency (HDF5's two go together). Every other
  dependency's path is declared beside the feature that uses it (`OPENMP_*`,
  `EXO_*`, `MMG_*`, the GoSPL group).
  An *exported* value is honoured too, which is how a module file or a conda
  activation hook names a prefix once; the catch is that a stale export in a
  shell profile silently defeats a good package-manager install. `make config`
  shows which prefix was used.
* `opt=2` is the default optimized build; `opt=3` adds `-march=native -O3`;
  `opt=0` is for debugging; `opt=-1` adds `-fsanitize=address`, which reports
  where a memory error occurs and where the memory was allocated without gdb or
  valgrind, but cannot be combined with valgrind.
* `fieldcheck=1` stops a run that loses a field in a frame, a restart or a remesh, skips a call of a
  step, changes a field in another step or call than those of its row, or leaves a derived field out of
  date. It is off by default. CI sets it, and so should you while you change the code
  ([doc/field-table.md](doc/field-table.md)).
* `openmp=0` builds a single-threaded executable, which is what valgrind needs.

### Submodules
* [nanoflann](https://github.com/jlblancoc/nanoflann): header-only KD-tree for
  nearest-neighbour searches on the CPU. Always required.
* [mmg](https://github.com/MmgTools/mmg): the remesher, in 2D and 3D. Always
  required; `make` configures it with cmake and builds `libmmg2d`
  and `libmmg3d` under `mmg/build`, with the C and C++ compilers of `CXX`'s
  toolchain. The configure step ignores an exported `CFLAGS`; a tree configured
  earlier keeps its cached flags and compilers until `mmg/build` is removed. A
  `mmg/build` configured at another path (the tree mounted into a container,
  say) is removed and rebuilt automatically.
  To use another build of MMG, set or export both `MMG_INCLUDE` (it holds
  `mmg/mmg2d/libmmg2d.h`) and `MMG_LIB_DIR` (it holds `libmmg2d.a`; in 3D, the
  `3d` files). `cmake --install` puts the library in `lib64` on some systems,
  such as RHEL, and in `lib` on others. `make` then neither fetches nor builds the
  submodule. It warns if that MMG is older than 5.8.
* [knn-bvh](https://github.com/GeoFLAC/knn-bvh): K-nearest-neighbour searches
  on Bounding Volume Hierarchies, the GPU counterpart of nanoflann. Required with
  `openacc=1`.

### Optional packages
* [Exodus](https://github.com/sandialabs/seacas/), `useexo=1`, for importing a
  mesh in the ExodusII format. 3D only.
  * Suggested building procedure, run in the root directory of DES. It builds
    only the Exodus C library, on the system's NetCDF and HDF5 (Debian/Ubuntu:
    `apt install libnetcdf-dev libhdf5-dev`), so Exodus and DES load the same
    HDF5 library. Headers and libraries land in `./seacas/include` and
    `./seacas/lib`. seacas needs cmake 3.23 or newer.
    ```BASH
    git clone https://github.com/sandialabs/seacas.git
    cd seacas && export ACCESS=`pwd`
    mkdir build; cd build
    T=$(gcc -dumpmachine)
    COMPILER=gnu FORTRAN=NO NETCDF_PATH=/usr HDF5_PATH=/usr/lib/$T/hdf5/serial \
      ../cmake-exodus -DNetCDF_LIBRARY_DIR=/usr/lib/$T
    make; make install
    ```
    `/usr/lib/$T/hdf5/serial` is Debian's prefix for its serial HDF5. Elsewhere,
    set `NETCDF_PATH` and `HDF5_PATH` to the prefixes of the NetCDF and HDF5
    that DES builds with.
  * Without a system NetCDF, run
    `COMPILER=gnu MATIO=NO GNU_PARALLEL=NO CGNS=NO FMT=NO ./install-tpl.sh` in
    `seacas/` first, then `../cmake-exodus` without the paths: seacas builds its
    own NetCDF and HDF5, and DES links that HDF5 (see Requirements).
  * `EXO_INCLUDE` and `EXO_LIB_DIR` override those defaults.
* [GoSPL](https://gospl.readthedocs.io/) (Global Scalable Paleo Landscape
  Evolution), `usegospl=1`, for two-way coupling with a surface process model.
  GoSPL handles erosion, deposition and hillslope diffusion; DES handles
  tectonics. At each coupling event DES surface velocities are passed to GoSPL,
  which returns the erosion/deposition increment applied to DES surface nodes.
  * Requires a GoSPL conda (or mamba) environment and the
    [gospl_extensions](https://github.com/GeoFLAC/gospl_extensions) C++
    interface library, built in it:
    ```bash
    conda create -n gospl -c geodels -c conda-forge "gospl>=2026.6.30" python=3.11 zlib
    conda activate gospl
    git clone https://github.com/GeoFLAC/gospl_extensions.git ~/opt/gospl_extensions
    cd ~/opt/gospl_extensions/cpp_interface
    make install-local      # macOS: add PYTHON_LIBS="$CONDA_PREFIX/lib/libpython3.11.dylib"
    ```
  * Coupling is 3D only. With the environment active, build with
    `make ndims=3 usegospl=1 CONDA_ENV_PATH=$CONDA_PREFIX`.
    `GOSPL_EXT_DIR` and `CONDA_ENV_PATH` default to `~/opt/gospl_extensions`
    and `~/miniforge3/envs/gospl`. `make usegospl=1` also writes the
    `dynearthsol-gospl` wrapper script.
  * GoSPL coupling is not yet available in MPI builds; `make usempi=1 usegospl=1`
    stops with an error.
  * The tutorial
    [Coupling with GoSPL](https://geoflac.github.io/DynEarthSol/docs/tutorial/couplinggospl)
    walks through setup and a worked example; `gospl_driver/README.md` is the
    reference for build, runtime and coupling details, and
    `gospl_driver/examples/` holds the example configs. The Docker image below
    ships the whole stack ready to run.
* [Geodynamic World Builder](https://github.com/GeodynamicWorldBuilder/WorldBuilder)
  (GWB), `usegwb=1`, to build initial conditions from a GWB world file of plates,
  slabs and faults, named by `ic.gwb_filename`. Option 936 of
  `ic.temperature_option`, `ic.mattype_option` and `ic.weakzone_option` takes,
  each on its own, the initial temperature, the initial marker materials (GWB
  composition *i* is mattype *i*; the world must give every point one) and the
  weak zone (`weakzone_plstrain` inside the world's `fault` features) from it.
  With `ic.gwb_fault_is_gaussian = yes` the weak zone's plastic strain falls off
  as a Gaussian of the distance from each fault's plane, with standard
  deviation `ic.weakzone_standard_deviation` (in metres).
  Examples: `examples/gwb-subduction.cfg` (2D, all three),
  `examples/gwb-slab-3d.cfg` (3D, all three) and `examples/gwb-core-complex.cfg`
  (2D, only the weak zone: `core-complex.cfg` with its seed fault from GWB).
  * GWB needs CMake 3.5 or newer and a C++14 compiler. Build it as a shared
    library and install it (under a minute on 4 cores):
    ```bash
    git clone https://github.com/GeodynamicWorldBuilder/WorldBuilder.git
    cmake -S WorldBuilder -B WorldBuilder/build -DCMAKE_BUILD_TYPE=Release \
      -DBUILD_SHARED_LIBS=ON -DWB_ENABLE_TESTS=OFF -DWB_ENABLE_PYTHON=OFF \
      -DWB_MAKE_FORTRAN_WRAPPER=OFF -DCMAKE_INSTALL_PREFIX=$HOME/opt/WorldBuilder
    cmake --build WorldBuilder/build -j 4
    cmake --install WorldBuilder/build
    ```
    DES links `libWorldBuilder` as a shared library, so keep
    `-DBUILD_SHARED_LIBS=ON`. The three `OFF` options skip parts DES does not
    use; with Python on, the install also runs GWB's `setup.py install` into
    the active Python.
  * The install puts the headers in `include/` and the library in `bin/`, not
    `lib/`. Build DES with `make usegwb=1`; `GWB_DIR` (default
    `~/opt/WorldBuilder`) names another install prefix, and `GWB_LIB_DIR`
    (default `$(GWB_DIR)/bin`) the library's directory. `make usegwb=1 config`
    prints both. The executable records the library's directory, so no
    `LD_LIBRARY_PATH` is needed.
  * CI tests GWB at the commit pinned by `GWB_SHA` in
    `.github/workflows/features.yml`; to build the same one, run
    `git -C WorldBuilder checkout <GWB_SHA>` before `cmake`.
  * GWB's `gwb-dat`, which prints a world's temperature and compositions at
    given points, is not installed: it stays in `WorldBuilder/build/bin/`. It
    helps when writing a world, and `tests/functional/gwb/check_gwb.py` compares
    DES with it.

<div id="llvm"></div>

### OpenMP on macOS

Apple clang implements the OpenMP *pragmas* but ships no OpenMP *runtime*, so
one has to be installed. Almost always this is enough:

```bash
brew install libomp
```

Nothing else to configure: `make` locates the header and the library itself.
`make config` reports which one it picked.

* **Search order**, highest priority first:
  1. `external/openmp-install` in the source tree — an LLVM OpenMP built here by
     hand (see below) keeps taking priority over anything installed system-wide
  2. Homebrew `libomp`
  3. Homebrew `llvm`
  4. MacPorts `libomp`
  5. the activated conda environment, `$CONDA_PREFIX`

  `omp.h` and `libomp.dylib` are searched separately over that same list,
  because Homebrew's `llvm` keeps its `omp.h` under `lib/clang/<version>/include`
  rather than beside the library. Whichever provider is installed therefore
  supplies both — but a provider holding only one half is skipped for that half
  alone, so `make config` is worth a glance if you have several installed.

  Homebrew is looked for at the prefix matching the machine's architecture --
  `/opt/homebrew` on Apple Silicon, `/usr/local` on Intel -- and never via
  `PATH`. On a Mac that has run both, `PATH` regularly offers the other one's
  tools, and building against those produces libraries of the wrong
  architecture. Pass `BREW_PREFIX=/your/prefix` if yours is somewhere else.

* **Overrides**, when the runtime is somewhere the search does not look, or when
  you want a specific one. Set these on the command line, or edit them in the
  clang++ branch of the `Makefile`, where the OpenMP search lives:

  ```bash
  make OPENMP_ROOT_DIR=/prefix                        # /prefix/include + /prefix/lib
  make OPENMP_INCLUDE_DIR=... OPENMP_LIB_DIR=...      # when they are not siblings
  ```

  The second form is what Homebrew's `llvm` needs if named explicitly, for the
  reason given above. The exported-variable behaviour is the same as for the
  Optional paths block.

* **Thread-wait performance on Apple Silicon.** LLVM `libomp` hardcodes
  hybrid-CPU detection for all Apple Silicon, setting thread *blocktime* to
  **0 µs**: threads yield immediately after each parallel region instead of
  spin-waiting, which cuts CPU utilisation to ~250 % on a 6-core Mac against
  ~600 % on Linux. DES therefore sets `OMP_WAIT_POLICY=active` at startup on
  macOS unless `OMP_WAIT_POLICY` or `KMP_BLOCKTIME` is already set, and prints a
  notice saying so. To override:
  ```bash
  export OMP_WAIT_POLICY=passive   # yield immediately, lower power
  export KMP_BLOCKTIME=20          # fine-grained control (ms, libomp only)
  ```

* **Building LLVM OpenMP from source**, if a package manager is not an option.
  The result lands in `external/openmp-install`, which the search prefers, so no
  build variable has to be set afterwards. (LLVM OpenMP 19.1.7 or newer will
  suffice; replace `arm64` with `x86_64` on an Intel Mac.)

  ```BASH
  mkdir -p external && cd external
  curl -L https://github.com/llvm/llvm-project/releases/download/llvmorg-19.1.7/cmake-19.1.7.src.tar.xz -o cmake-19.1.7.src.tar.xz
  tar xf cmake-19.1.7.src.tar.xz
  curl -L https://github.com/llvm/llvm-project/releases/download/llvmorg-19.1.7/openmp-19.1.7.src.tar.xz -o openmp-19.1.7.src.tar.xz
  tar xf openmp-19.1.7.src.tar.xz

  mkdir -p openmp-19.1.7.src/build && cd openmp-19.1.7.src/build
  cmake -DCMAKE_INSTALL_PREFIX=$(pwd)/../../openmp-install \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_MODULE_PATH=$(pwd)/../../cmake-19.1.7.src/Modules \
        -DCMAKE_OSX_ARCHITECTURES=arm64 \
        -DLIBOMP_INSTALL_ALIASES=OFF \
        ..
  make -j4 && make install && cd ../../
  ```

### Docker

* Build the image. `build.sh` sets the dimension (`NDIMS=2`) and the compiler
  (`gcc-11`, or `clang-14`) at its top; edit them there or pass them in the
  environment. It needs Docker with BuildKit (the `docker buildx`
  plugin) and a regular clone, not a `git worktree`. Building needs network
  unless the clone already has the `mmg` and `nanoflann` submodules. It reads
  the compiler and conda layers from the cache that CI publishes on ghcr.io
  (`ghcr.io/geoflac/dynearthsol/docker-cache`). It builds them itself when the
  cache cannot be reached, or was built from another `Dockerfile`. The base
  image comes from Amazon ECR Public; where that cannot be reached, `UBUNTU`
  takes it from another registry, with the digest of `ARG UBUNTU` in the
  `Dockerfile` so the cache still matches:
  `UBUNTU=ubuntu:22.04@sha256:<digest> ./build.sh` (Docker Hub).
  ```bash
  ./build.sh
  ```
  The plain image installs HDF5 with apt. The GoSPL image uses the `gospl`
  conda env's HDF5, and its login shell exports `HDF5_INCLUDE_DIR`/`HDF5_LIB_DIR`
  so that a build in it links that same one.
* Run it. The shell starts in `~/DynEarthSol`, and `./runs` on the host is
  mounted at `~/DynEarthSol/runs`: run models there, since results written
  there stay on the host and anything written elsewhere in the container is
  lost when it exits (`--rm`). Create `runs` first: on Linux, Docker would
  create it owned by root. The container user has your uid (`USER_ID`, which
  `build.sh` takes from `id -u`, or 1000 under `sudo`), so it can write there.
  OpenMP uses every CPU the container has; `omp N` sets `OMP_NUM_THREADS`.
  `--network none` is optional: the image holds everything a build or run
  needs, so the mount is its only link to the host.
  ```bash
  mkdir -p runs && docker run --rm -it --network none -v "$PWD/runs":/home/human/DynEarthSol/runs dynearthsol/gcc-11
  ```
* `GOSPL=1 ./build.sh` builds `dynearthsol/gcc-11-gospl` instead
  (`dynearthsol/clang-14-gospl` with `CXXVERSION=clang-14`): a 3D
  executable with GoSPL coupling, the `gospl` conda environment and
  `gospl_extensions` included, so no conda setup is needed on the host. Mount a
  directory holding the cfg and the GoSPL YAML and run `dynearthsol-gospl`
  inside it; see `gospl_driver/README.md`. Miniforge, `gospl` and
  `gospl_extensions` are pinned in the `Dockerfile`
  (`--build-arg GOSPL_VERSION=...` and the like override them).
* `docker/Dockerfile.cuda` builds the NVHPC images (nvc++ 25.7 and 26.5) the
  GPU CI builds in.

### Common make invocations

Here are a few practical examples for common build configurations (run these from the project root):

```bash
# default optimized 3D build
make

# show the compiler, flags and dependency paths the build resolved to
make config

# check the external libraries are present, without building
make check-deps

# debugging build (no optimizations, no OpenMP)
make opt=0 openmp=0

# build 2D version
make ndims=2

# enable Exodus mesh import, 3D only (requires seacas/exodus libs)
make useexo=1

# experimental CPU MPI timestep kernels (requires mpicxx; separate .mpi executable)
make ndims=2 usempi=1

# enable GoSPL surface process coupling (requires gospl_extensions and gospl conda env)
make usegospl=1

# enable Geodynamic World Builder initial conditions (requires an installed GWB)
make usegwb=1

# NVHPC/profiler build (uses nvc++ when set)
make nprof=1

# debug build with the same bits on the CPU and the GPU (see doc/cpu-gpu-comparison.md)
make nofma=1

# embed the uncommitted code changes in the executable (off by default)
make snapshot_diff=1

# OpenACC build (NVHPC compiler)
make openacc=1

# OpenACC targeting a specific GPU (else from nvidia-smi, default 80; see make config)
make openacc=1 GPU_CC=90
```

# Running DES

The experimental [MPI backends](doc/mpi.md) use spatial partitions, compact
local meshes and neighbor halo exchanges. They rebuild ownership after every MMG
remesh. Rank zero retains a global mesh for MMG, marker management and output.
METIS partitions the mesh, so MPI builds need METIS 5. The guide
covers correctness checks and scaling limits. The existing MMG policy
and field transfer remain in use.
Thermal, force and mass assembly support interior-node/halo overlap; per-rank
profiles expose operation and communication costs. `usempi=1 openacc=1`
adds NVIDIA GPU timestep executables with one GPU per rank, pinned host staging
for halos and CPU mesh management. Full-field/checkpoint tests accompany the
backend; verify scientific equivalence and performance for the intended case.
The [reviewer quickstart](doc/mpi-quickstart.md) gives copyable build/run commands,
small examples and expected results for CPU MPI and multiple GPUs.

* Execute `dynearthsol2d input.cfg` (or `dynearthsol3d`). The input file is
  required; `-h` or `--help` lists every parameter with its description.
* `dynearthsol2d input.cfg --sim.max_steps=100 '--mat.rho0=[3000, 3300]'` replaces keys of the input
  file, or adds them. The cfg that each frame stores holds these values, marked `# command line`.
* `dynearthsol2d input.cfg --output-dir=out/a` puts the frames, `.info` and `.manifest` of the run in
  `out/a`, whatever directory `sim.modelname` has. A restart reads its parent frame where
  `sim.restarting_from_modelname` says.
* `dynearthsol2d input.cfg --validate` checks the input. `--dry-run` also builds the mesh and the
  initial fields, or reads the frame of a restart, and prints the number of nodes and elements and
  `dt`. Both stop before the isostasy adjustment and write no file.
* The input format is documented in `examples/defaults.cfg`, and working cases
  are under `examples/`.
* Process exit codes are two digits whose first digit says who fixes it: 1x the
  input, 2x the environment, 3x-6x the code. 7x is no error: the run stopped before its end.
  The list is in `exit_codes.hpp`.
* `sim.max_walltime` or `kill -USR1 <pid>` ends a run early with a frame to restart from and
  exit code 70: [doc/provenance.md](doc/provenance.md#a-run-that-stops-early).
* The [input file generator](https://geoflac.github.io/des-inputgen) builds a
  cfg from a web form.
* Benchmark cases with analytical solutions are under `benchmarks/`; the
  regression cases the developers compare against are under `benchmarks-cores/`.
* **What a time step does**: the order of the main loop and the equations of each stage,
  following the method section of Choi et al. (2013), are in
  [doc/time-step.md](doc/time-step.md).
* **Provenance**: every executable, run and frame records where it came from:
  `strings <exe> | grep '^build\.snapshot\.'` shows the build, `<modelname>.manifest`
  each run, and every frame its own origin. The fields are described in
  [doc/provenance.md](doc/provenance.md).
* **State of a run**: `python utils/inspect_run.py <modelname>` (NumPy and h5py) says how a run ended or
  how far it is, whether its last frame holds NaN, and the frame to restart from; `--json` prints one line
  for a script ([doc/provenance.md](doc/provenance.md#the-state-of-a-run-in-one-line)).
* **Fields**: `dynearthsol2d --list-fields` prints every field with the file that saves it
  and how a restart gets it back. To add a field, follow
  [doc/field-table.md](doc/field-table.md).
* **Restart from the checkpoint of an earlier frame revision** (a `.save`/`.chkpt` pair,
  des-binary or `.vtkhdf`, or a frame whose `revision` and `restart_revision` attributes are
  below this build's, where no `restart_revision` counts as 0; DES stops such a restart with
  exit 22 and names both revisions):
  `python utils/convert_checkpoint.py modelname FRAME -o DIR`
  (NumPy and h5py) writes a `.vtkhdf` checkpoint frame to `DIR` and prints the
  `restarting_from_modelname` and `restarting_from_frame` to set. A frame of revision 5.2 or 5.3
  restarts directly, without it, if the rheology has no rate-and-state friction. So does one of
  revision 5.1, if also no side wall has a free normal or the run has no gravity. A frame of 5.4
  restarts directly; it holds no cfg or defaults, so the restart compares no defaults. With GoSPL, see
  [its Known Limitations](gospl_driver/README.md#known-limitations).
* **Restart from the cfg that a frame stores**: `sim.is_inheriting_frame_cfg = yes` with four keys
  restarts a run, and `python utils/recreate_cfg.py FRAME -o run.cfg` restores the cfg of any frame,
  below a header that says how to rebuild its executable
  ([doc/provenance.md](doc/provenance.md#a-restart-from-the-stored-cfg)).
* **Running with GoSPL**: set `surface_process_option = 11` in the cfg and use
  the generated wrapper; in the Docker image the environment is already active.
  ```bash
  conda activate gospl
  ./dynearthsol-gospl your_input.cfg
  ```
  Run from the directory holding the GoSPL YAML, whose path is resolved from
  the working directory. See the
  [GoSPL tutorial](https://geoflac.github.io/DynEarthSol/docs/tutorial/couplinggospl)
  and `gospl_driver/README.md` for the details.

# Visualizing DES outputs
* Run `2vtk.py modelname` to convert the output to VTK files; `2vtk.py -h`
  lists the options, among them markers (`-m`), principal stresses (`-p`) and
  full tensors (`-t`).
* What a frame contains is set in the input file (`has_marker_output`,
  `has_separate_marker_file`, `is_outputting_averaged_fields`, ... in the `[sim]` section of
  `examples/defaults.cfg`), not by editing sources.
* The output is already `.vtkhdf`, which
  [ParaView](https://www.paraview.org/download/) opens directly. With
  `sim.has_derived_fields = yes` it also holds the derived fields (invariants,
  tensor components, initial positions, ...) that `sim.derived_fields` lists;
  `2vtk.py -u` adds them in place to a frame written without them. Plain VTK files open in ParaView or
  [VisIt](https://visit-dav.github.io/visit-website/).
* Des-binary frames (`modelname.save.NNNNNN`, without an extension) convert with
  `2vtk-legacy.py modelname`; `2vtk-legacy.py -h` lists its options.

# Contributing and bug reports

Bug reports, comments and suggestions are welcome on the
[issue tracker](https://github.com/GeoFLAC/DynEarthSol/issues); a template
asks for what a fix needs. Development conventions -- building, regression
tests, commit messages, pull requests, releases -- are in
[CONTRIBUTING.md](CONTRIBUTING.md), and user-visible changes per release in
[CHANGELOG.md](CHANGELOG.md). AI-assisted contributions are welcome under the
policy there; you remain responsible for what your assistant produces. An
assistant working in a checkout reads [AGENTS.md](AGENTS.md), which points it at
the parameter reference, the templates and the conventions.

# Citing

Cite the [DynEarthSol v2.0 paper](https://doi.org/10.5194/egusphere-2026-2922)
and the version you used. [CITATION.cff](CITATION.cff) carries the version DOI,
and GitHub renders it under *Cite this repository*; the badge above is the
concept DOI that always resolves to the latest release.

# License

This program is free software: you can redistribute it and/or modify
it under the terms of the MIT / X Windows System license. See
[LICENSE](https://github.com/GeoFLAC/DynEarthSol/blob/master/LICENSE) for the full text.

The files under `3x3-C/`, `tetgen/` and `triangle/` are distributed under their
own licenses. The submodules `knn-bvh`, `mmg` and `nanoflann` are separate
projects with their own.

