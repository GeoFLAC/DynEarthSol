# -*- Makefile -*-
#
# Makefile for DynEarthSol
#
# Author: Eh Tan <tan2@earth.sinica.edu.tw>
#
## Build notes
## - Run simply `make` to build the optimized production executable.
## - For a debugging build, run for example: `make opt=0 openmp=0`.
## - A flag rebuilds only what it reaches (useexo: one unit; LDFLAGS: relink
##   only). `make feature-map` prints the reach; `make config` summarises it.
## Common configuration variables (set on the make command line or edit below):
##  - ndims = 3 : build 3D code; set to 2 for the 2D code.
##  - opt = 0..3 : optimization level. 0 = debugging (no optimizations),
##       1 = low optimization, 2 = default optimized build, 3 = aggressive
##       optimizations (-march=native, -O3, etc.).
##  - openacc = 1 : enable OpenACC compilation (NVHPC).
##  - GPU_CC = 80 : GPU compute capability to target, for openacc=1. Default: the
##       capability of the GPU in this host, else 80. `make config` prints it.
##  - openmp = 1 : enable OpenMP parallelization.
##  - nprof = 1 : enable NVHPC nprof profiling build (uses nvc++ when set),
##       1 = main dynearthsol loop profiling, 2 = detailed profiling.
##  - gprof = 1 : enable GNU gprof instrumentation (-pg).
##  - usempi = 1 : MPI timestep kernels; openacc=1 builds dynearthsol[23]d.mpi.gpu.
##       Requires METIS 5, which partitions the mesh (METIS_INCLUDE_DIR, METIS_LIB_DIR).
##  - useexo = 1 : enable ExodusII import support (3D only; requires seacas/exodus libs).
##  - snapshot_diff = 1 : embed uncommitted code changes in the executable.
##  - fieldcheck = 1 : stop a run that does not match field_table.hpp, as CI does.
##  - nofma = 1 : slower debugging build whose results have the same bits on the CPU and
##       the GPU: no fused multiply-add (FMA), strict division and sums, and exp() and
##       the like from portable_math.hpp. Not with opt = 3.
## MMG (the mmg submodule) is always built, which needs cmake. HDF5 is required.
## HDF5 and, on macOS, the OpenMP runtime are found automatically -- see
## the "Optional paths" block below for the HDF5 and NVHPC overrides; every
## other dependency's path is declared beside the code that uses it.

ndims = 3
opt = 2
openacc = 0
openmp = 1
nprof = 0
gprof = 0
usempi = 0
useexo = 0
usegospl = 0
usegwb = 0
snapshot_diff = 0
fieldcheck = 0
nofma = 0
## Every knob above but ndims and opt; the build.snapshot records those not at 0, in this
## order. The check below accepts only listed knobs, so a new one cannot be missed here.
KNOB_VARS = openmp openacc usempi useexo usegospl usegwb nprof gprof nofma snapshot_diff fieldcheck

ifeq ($(ndims), 2)
	useexo = 0    # for now, can import only 3d exo mesh
endif

## Reject a variable this Makefile does not know: make accepts any NAME=VALUE
## silently, so `ndim=2` builds 3D and reports success. Command-line names only.
KNOWN_VARS = ndims opt $(KNOB_VARS) GPU_CC CXX MPI_CXX METIS_INCLUDE_DIR METIS_LIB_DIR \
             BOOST_ROOT_DIR HDF5_INCLUDE_DIR HDF5_LIB_DIR NVHPC_DIR NVHPC_HOST_TARGET \
             OPENMP_ROOT_DIR OPENMP_INCLUDE_DIR OPENMP_LIB_DIR \
             BREW_PREFIX MACPORTS_PREFIX CONDA_PREFIX \
             PYTHON_VERSION PYTHON_INCLUDE_DIR PYTHON_LIB_DIR \
             EXO_INCLUDE EXO_LIB_DIR MMG_INCLUDE MMG_LIB_DIR \
             GOSPL_EXT_DIR CONDA_ENV_PATH GWB_DIR GWB_LIB_DIR
CMDLINE_VARS = $(foreach v,$(.VARIABLES),$(if $(filter command line,$(origin $(v))),$(v)))
UNKNOWN_VARS = $(filter-out $(KNOWN_VARS),$(CMDLINE_VARS))
ifneq ($(UNKNOWN_VARS),)
$(error unknown make variable(s): $(UNKNOWN_VARS). Known: $(KNOWN_VARS))
endif
ifeq ($(strip $(opt))$(strip $(nofma)),31)
$(error nofma=1 needs opt=0, 1 or 2: opt=3 compiles with -ffast-math)
endif

OSNAME := $(shell uname -s)

########################################################################
## Optional paths -- HDF5 and NVHPC. All of these may stay blank.
##
## The build locates them by itself; `make config` prints what it found. Set a
## variable here, or on the make command line, only to force one specific install
## -- an HPC module, a conda env, a hand-built library -- which skips detection
## for that dependency entirely.
##
## Every other dependency's path is declared beside the code that consumes it, so
## it is read together with the flags it feeds: OPENMP_* in the clang++ branch, and
## MMG_* in the MMG block, and EXO_* and the GoSPL and PYTHON_* group inside their
## useexo=1 and usegospl=1 blocks.
##
## Everything here uses `?=`, so an EXPORTED value is honoured -- that is how a
## module file or a conda activate hook can name a prefix once instead of every
## make invocation repeating it. A value on the make command line still outranks
## both. The same holds for OPENMP_ROOT_DIR, declared with the OpenMP search.
##
## The catch, since naming a path skips detection for that dependency: a stale
## export is preferred over a perfectly good installed copy. It is not silent --
## `make check-deps` names the prefix it was given and what it expected under it,
## and `make config` prints every resolved path with each library's architecture --
## but it is the one way these knobs surprise people, so unset what you no longer
## use rather than leaving it in a shell profile.
########################################################################

## HDF5. Set both, or neither to have them detected; with one set, detection fills
## neither. Layouts the search knows about, if you would rather name them:
##   Debian/Ubuntu  /usr/include/hdf5/serial  /usr/lib/<arch>-linux-gnu/hdf5/serial
##   Fedora/RHEL    /usr/include              /usr/lib64
##   Homebrew       $(brew --prefix hdf5)/include  $(brew --prefix hdf5)/lib
HDF5_INCLUDE_DIR ?= # /usr/include/hdf5/serial
HDF5_LIB_DIR ?= # /usr/lib/x86_64-linux-gnu/hdf5/serial

## NVHPC. Blank takes nvc++ from PATH; naming an SDK uses its compilers/bin/nvc++
## for openacc=1 and nprof, and its CUDA toolkit for nprof's NVTX headers.
NVHPC_DIR ?= # /cluster/nvidia/hpc_sdk/Linux_x86_64/21.2
NVHPC_HOST_TARGET ?= # blank lets nvc++ select the host CPU target

## Package-manager prefixes the macOS searches start from. Chosen by host
## architecture, never from PATH: a Mac that has run both Homebrews keeps the
## other one's pkg-config and headers on PATH, and building against those links
## the wrong architecture. `brew --prefix <formula>` is not used either -- it
## prints the would-be path and exits 0 for a formula that is not installed.
ifeq ($(OSNAME), Darwin)
	ifeq ($(shell uname -m), arm64)
		BREW_PREFIX ?= /opt/homebrew
	else
		BREW_PREFIX ?= /usr/local
	endif
	MACPORTS_PREFIX ?= /opt/local
endif

## $(call needs_rpath,<dir>) -- <dir>, or empty when the loader searches it anyway.
## The linker and the loader search an rpath before a compiler wrapper's own
## directories, so /usr/lib64 as one gives an MPI's libraries the system copies of
## what they depend on. LOADER_LIB_DIRS is glibc's "system search path", read without
## LD_LIBRARY_PATH (it hides system directories); empty (musl, macOS): all get an rpath.
LOADER_LIB_DIRS := $(subst :, ,$(shell LD_LIBRARY_PATH= LD_DEBUG=libs LD_PRELOAD=libdes-none.so /bin/sh -c : 2>&1 \
	| sed -n 's/.*search path=\(.*\)(system search path).*/\1/p' | head -1))
needs_rpath = $(if $(filter-out $(LOADER_LIB_DIRS),$(abspath $(1))),$(1))

## $(call firstdir,<file>,<candidate dirs>) -- first directory in the list that
## really holds <file>, else empty. Globs allowed in both arguments
## (`lib/clang/*/include`, `libhdf5.*`); the candidate list is a priority list.
##
## $(wildcard) expands the globs, `test -f` decides. Not `ls` and not $(wildcard)
## alone: both accept a DANGLING SYMLINK, and $(BREW_PREFIX)/opt/<formula> is a
## symlink into the Cellar, so a half-removed keg would stop the search on a dud
## instead of falling through to a provider that works.
firstdir = $(patsubst %/,%,$(dir $(call firstfile,$(1),$(2))))
firstfile = $(firstword $(shell for f in $(wildcard $(addsuffix /$(1),$(2))); do \
	test -f "$$f" && { echo $$f; break; }; done))

## Drop a candidate whose prefix is empty, so an unset CONDA_PREFIX contributes
## nothing rather than a bare, plausible-looking /include or /lib.
under = $(if $(strip $(1)),$(addprefix $(strip $(1)),$(2)))

## Select C++ compiler and set paths to necessary libraries
## A named NVHPC_DIR picks the compiler out of that SDK, so a host with several
## installed builds against the one whose CUDA toolkit nprof is also given.
NVHPC_CXX = $(if $(strip $(NVHPC_DIR)),$(strip $(NVHPC_DIR))/compilers/bin/nvc++,nvc++)
ifeq ($(openacc), 1)
	CXX = $(NVHPC_CXX)
	suffix = .gpu
else
	ifneq ($(nprof), 0)
		CXX = $(NVHPC_CXX)
	else
		# Select compiler based on platform
		ifeq ($(OSNAME), Darwin)
			# clang++ is the default optimized compiler for macOS
			CXX = clang++
		else
			CXX = g++
		endif
	endif
endif
ifeq ($(usempi), 1)
ifneq ($(filter-out 0,$(nprof)),)
$(error usempi=1 currently supports builds without nprof)
endif
MPI_CXX ?= mpicxx
CXX = $(MPI_CXX)
## Open MPI and MPICH spell the wrapper introspection differently.
CXX_BACKEND := $(shell $(CXX) --showme:command 2>/dev/null || $(CXX) -show 2>/dev/null)
suffix = .mpi
ifeq ($(openacc), 1)
suffix = .mpi.gpu
## OpenACC flags are set only for nvc++; another backend would build a CPU
## executable under the GPU name. check-deps refuses it, and `make config` says so.
ifeq (, $(findstring nvc++, $(CXX_BACKEND)))
MPI_ACC_BACKEND_MISSING = yes
endif
endif
else
CXX_BACKEND = ${CXX}
endif

ifeq ($(useexo), 1)
	# path to exodus header files
	EXO_INCLUDE = ./seacas/include

	# path of exodus library files, if not in standard system location
	EXO_LIB_DIR = ./seacas/lib

	EXO_CXXFLAGS = -I$(EXO_INCLUDE) -DUSEEXODUS
	EXO_LDFLAGS = -L$(EXO_LIB_DIR) -lexodus
	## Recorded absolute here, in libexodus's macOS install name and in HDF5's rpath: a
	## relative path is read against the directory DES runs in, not the executable's.
	ifneq ($(OSNAME), Darwin)  # Apple's ld doesn't support -rpath
	ifneq ($(call needs_rpath,$(EXO_LIB_DIR)),)
		EXO_LDFLAGS += -Wl,-rpath=$(abspath $(EXO_LIB_DIR))
	endif
	endif
endif

## An MPI build reaches GoSPL in processes of its own (gospl_driver/run_coupled.py), so it
## compiles and links nothing of GoSPL's environment.
GOSPL_IN_PROCESS := $(if $(filter 1,$(usempi)),,$(filter 1,$(usegospl)))
ifeq ($(usegospl)$(usempi), 11)
	GOSPL_CXXFLAGS = -DHAS_GOSPL_CPP_INTERFACE -Igospl_driver
endif

ifeq ($(GOSPL_IN_PROCESS), 1)
	# GoSPL extensions library configuration
	# Path to locally built gospl_extensions (clone from GitHub)
	GOSPL_EXT_DIR ?= $(HOME)/opt/gospl_extensions
	GOSPL_INCLUDE = $(GOSPL_EXT_DIR)/include
	GOSPL_LIB_DIR = $(GOSPL_EXT_DIR)/lib
	GOSPL_PYTHONPATH = $(GOSPL_EXT_DIR)/cpp_interface

	# Export PYTHONPATH for GoSPL extensions
	export PYTHONPATH := $(GOSPL_PYTHONPATH):$(PYTHONPATH)

	GOSPL_CXXFLAGS = -I$(GOSPL_INCLUDE) -DHAS_GOSPL_CPP_INTERFACE -Igospl_driver
	GOSPL_LDFLAGS = -L$(GOSPL_LIB_DIR) -lgospl_extensions
	ifneq ($(OSNAME), Darwin)  # Apple's ld doesn't support -rpath
	ifneq ($(call needs_rpath,$(GOSPL_LIB_DIR)),)
		GOSPL_LDFLAGS += -Wl,-rpath=$(GOSPL_LIB_DIR)
	endif
	endif

	# Python include/lib dirs — override on the command line for non-conda builds:
	#   make usegospl=1 PYTHON_VERSION=3.12 PYTHON_INCLUDE_DIR=/usr/include/python3.12 PYTHON_LIB_DIR=/usr/lib/x86_64-linux-gnu
	CONDA_ENV_PATH ?= $(HOME)/miniforge3/envs/gospl
	PYTHON_VERSION     ?= 3.11
	PYTHON_INCLUDE_DIR ?= $(CONDA_ENV_PATH)/include/python$(PYTHON_VERSION)
	PYTHON_LIB_DIR     ?= $(CONDA_ENV_PATH)/lib

	GOSPL_CXXFLAGS += -I$(PYTHON_INCLUDE_DIR)
	ifneq ($(OSNAME), Darwin)
		GOSPL_LDFLAGS += -lpython$(PYTHON_VERSION) -L$(PYTHON_LIB_DIR)
	ifneq ($(call needs_rpath,$(PYTHON_LIB_DIR)),)
		GOSPL_LDFLAGS += -Wl,-rpath=$(PYTHON_LIB_DIR)
	endif
	else
		# Full path, as for libomp: -L on a conda env would also pick its libc++.
		# The rpath, for @rpath/libpython, is added after the link.
		GOSPL_LDFLAGS += $(PYTHON_LIB_DIR)/libpython$(PYTHON_VERSION).dylib
		GOSPL_RPATH = $(abspath $(PYTHON_LIB_DIR))
	endif

	## <prefix>/include of the prefix that holds the embedded Python's headers.
	PYTHON_PREFIX_INCLUDE = $(abspath $(PYTHON_INCLUDE_DIR)/..)
endif

## Each HDF5 stage below runs only while both dirs are blank, and sets both (see
## HDF5_INCLUDE_DIR above).
##
## 1. A library's own HDF5, as on Linux DES must link the file it loads: seacas's prefix
## (see EXO_LIBHDF5), and on Linux the embedded Python's prefix, whose h5py loads that
## libhdf5 unless it is a pip wheel (see hdf5_same_file). A system Python's prefix holds
## no hdf5.h on Debian, so detection goes on. macOS keeps the detected HDF5 with GoSPL:
## the env's include dir is OpenMP's -idirafter there, which an -I of the same dir
## cannot move ahead of /usr/local/include.
ifeq ($(strip $(HDF5_INCLUDE_DIR))$(strip $(HDF5_LIB_DIR)),)
	ifeq ($(useexo), 1)
		HDF5_INCLUDE_DIR := $(call firstdir,hdf5.h,$(EXO_INCLUDE))
		HDF5_LIB_DIR := $(if $(HDF5_INCLUDE_DIR),$(EXO_LIB_DIR))
	endif
endif
ifeq ($(strip $(HDF5_INCLUDE_DIR))$(strip $(HDF5_LIB_DIR)),)
	ifeq ($(GOSPL_IN_PROCESS), 1)
		ifneq ($(OSNAME), Darwin)
			HDF5_INCLUDE_DIR := $(call firstdir,hdf5.h,$(PYTHON_PREFIX_INCLUDE))
			HDF5_LIB_DIR := $(if $(HDF5_INCLUDE_DIR),$(PYTHON_LIB_DIR))
		endif
	endif
endif

## 2. pkg-config, for its directories only: --libs adds -lsz/-lz/-ldl that differ per
## build. On macOS the architecture-matched Homebrew's (see BREW_PREFIX). Debian and
## Ubuntu name the module hdf5-serial.
ifeq ($(strip $(HDF5_INCLUDE_DIR))$(strip $(HDF5_LIB_DIR)),)
	PKGCONFIG := $(if $(filter Darwin,$(OSNAME)),$(BREW_PREFIX)/bin/pkg-config,pkg-config)
	HDF5_PC := $(shell for m in hdf5 hdf5-serial; do \
		$(PKGCONFIG) --exists $$m 2>/dev/null && { echo $$m; break; }; done)
	ifneq ($(HDF5_PC),)
		HDF5_INCLUDE_DIR := $(shell $(PKGCONFIG) --variable=includedir $(HDF5_PC))
		HDF5_LIB_DIR := $(shell $(PKGCONFIG) --variable=libdir $(HDF5_PC))
	endif
endif

## 3. Install layouts without a .pc file: Fedora/RHEL ship none, and Debian splits its
## serial build into two trees, so headers and library are searched apart. /usr/local
## comes before the plain /usr dirs, so a hand-built HDF5 there wins over one in them.
ifeq ($(strip $(HDF5_INCLUDE_DIR))$(strip $(HDF5_LIB_DIR)),)
	HDF5_INCLUDE_DIR := $(call firstdir,hdf5.h,$(call under,$(BREW_PREFIX),/opt/hdf5/include) \
		/usr/include/hdf5/serial /usr/local/include /usr/include)
	HDF5_LIB_DIR := $(call firstdir,libhdf5.*,$(call under,$(BREW_PREFIX),/opt/hdf5/lib) \
		/usr/lib/*-linux-gnu/hdf5/serial /usr/local/lib /usr/local/lib64 \
		/usr/lib/*-linux-gnu /usr/lib64 /usr/lib)
endif

########################################################################
## Select compiler and linker flags
## (Usually you won't need to modify anything below)
########################################################################

## MMG, built from the mmg submodule by make/build_mmg.sh. Set both dirs to use another build,
## with its headers in MMG_INCLUDE/mmg and libmmg2d.a or libmmg3d.a in MMG_LIB_DIR: `prepare`
## then leaves the submodule alone.
MMG_INCLUDE ?=
MMG_LIB_DIR ?=
ifeq ($(strip $(MMG_INCLUDE))$(strip $(MMG_LIB_DIR)),)
	MMG_SUBMODULE = 1
	MMG_INCLUDE := ./mmg/build/include
	MMG_LIB_DIR := ./mmg/build/lib
endif

MMG_CXXFLAGS = -I$(MMG_INCLUDE)
ifeq ($(ndims), 3)
	MMG_LDFLAGS = -L$(MMG_LIB_DIR) -lmmg3d
else
	MMG_LDFLAGS = -L$(MMG_LIB_DIR) -lmmg2d
endif
ifneq ($(OSNAME), Darwin)  # Apple's ld doesn't support -rpath
ifneq ($(call needs_rpath,$(MMG_LIB_DIR)),)
	MMG_LDFLAGS += -Wl,-rpath=$(MMG_LIB_DIR)
endif
endif

MMG_LIB = $(MMG_LIB_DIR)/libmmg$(ndims)d.a

## MMG's compilers come from CXX's toolchain, so the archive matches the objects'
## architecture (a gcc on PATH can be another Homebrew's x86_64 one). nvc++ builds it
## with GNU, whose C++ library it also uses. CMake takes a compiler path, so only the
## word of CXX that names the compiler: CXX may start with a wrapper (`env clang++`).
MMG_CXX_WORD = $(firstword $(foreach w,$(CXX),$(if $(findstring clang++,$(w))$(findstring g++,$(w)),$(w))))
ifneq (, $(findstring clang++, $(MMG_CXX_WORD)))
	MMG_CC = $(subst clang++,clang,$(MMG_CXX_WORD))
	MMG_CXX = $(MMG_CXX_WORD)
else ifneq (, $(findstring g++, $(MMG_CXX_WORD)))
	MMG_CC = $(subst g++,gcc,$(MMG_CXX_WORD))
	MMG_CXX = $(MMG_CXX_WORD)
else
	MMG_CC = gcc
	MMG_CXX = g++
endif


ifeq ($(usegwb), 1)
	# Geodynamic World Builder (github.com/GeodynamicWorldBuilder/WorldBuilder) for
	# ic.temperature_option, ic.mattype_option and ic.weakzone_option 936. Build it as a
	# shared library and install it (README.md, "Optional packages"):
	#   cmake .. -DBUILD_SHARED_LIBS=ON -DCMAKE_INSTALL_PREFIX=$(GWB_DIR) && make install
	# Its install puts the headers in include/ and the library in bin/.
	GWB_DIR ?= $(HOME)/opt/WorldBuilder
	GWB_LIB_DIR ?= $(GWB_DIR)/bin
	GWB_CXXFLAGS = -I$(GWB_DIR)/include -DUSEGWB
	GWB_LDFLAGS = -L$(GWB_LIB_DIR) -lWorldBuilder
	ifneq ($(OSNAME), Darwin)  # Apple's ld doesn't support -rpath
	ifneq ($(call needs_rpath,$(GWB_LIB_DIR)),)
		GWB_LDFLAGS += -Wl,-rpath=$(GWB_LIB_DIR)
	endif
	endif
	GWB_RPATH = $(GWB_LIB_DIR)   # Darwin: added by install_name_tool after the link
endif


## GCC's uninitialized and array-bounds analyses use optimizer information.
## -Werror=vla rejects variable-length arrays, a C++ compiler extension.
## The suppressions cover file-static helpers used by only some translation units.
WARNFLAGS = -Wall -Werror=vla -Wno-unused-variable -Wno-unused-function

## For g++ and clang++
EXACT_FLAGS = $(if $(filter 1,$(nofma)),-ffp-contract=off -DPORTABLE_MATH)

ifneq (, $(findstring clang++, $(CXX_BACKEND)))
	CXX_SUPPORTED = yes
	## -Wno-unused-private-field is the member-field half of the WARNFLAGS suppressions
	## and has no g++ spelling. It fires on members a sibling configuration uses -- the
	## THREED-only axis, the ACC-only knn state -- which is the same deliberate pattern,
	## not a finding.
	CXXFLAGS = -g -std=c++17 $(EXACT_FLAGS) -DGPP1X $(WARNFLAGS) -Wno-unused-private-field
	## Everything but opt=0 and opt=-1; those two are the builds that report acc pragmas.
	ifeq (,$(filter 0 -1,$(opt)))
		CXXFLAGS += -Wno-unknown-pragmas
	endif
	LDFLAGS = -lm
	TETGENFLAG = 
	
	# macOS needs extra headerpad for install_name_tool
	ifeq ($(OSNAME), Darwin)
		LDFLAGS += -Wl,-headerpad_max_install_names
	endif 

	ifeq ($(opt), 1)
		CXXFLAGS += -O1
	else ifeq ($(opt), 2)
		CXXFLAGS += -O2
	else ifeq ($(opt), 3)
		## -ffast-math assumes no NaN or infinity; -fno-finite-math-only keeps the NaN checks.
		CXXFLAGS += -march=native -O3 -ffast-math -fno-finite-math-only -funroll-loops
	else # debugging
		CXXFLAGS += -O0
		ifeq ($(opt), -1)
			CXXFLAGS += -fsanitize=address
			LDFLAGS += -fsanitize=address
		endif
	endif
 
	ifeq ($(openmp), 1)
	ifeq ($(OSNAME), Darwin)
		## Apple clang ships no OpenMP runtime, so one has to be found. Set
		## OPENMP_ROOT_DIR to force a prefix (its include/ and lib/), or
		## OPENMP_INCLUDE_DIR / OPENMP_LIB_DIR when they are not siblings.
		## Plain `=`: an exported value is ignored.
		OPENMP_ROOT_DIR ?= # /path/to/openmp
		ifneq ($(strip $(OPENMP_ROOT_DIR)),)
			ifeq ($(strip $(OPENMP_INCLUDE_DIR)),)
				OPENMP_INCLUDE_DIR := $(OPENMP_ROOT_DIR)/include
			endif
			ifeq ($(strip $(OPENMP_LIB_DIR)),)
				OPENMP_LIB_DIR := $(OPENMP_ROOT_DIR)/lib
			endif
		endif

		## Candidate lists in priority order, named once and reused by the
		## search, the check-deps `Searched:` line and `make config`, so the
		## three cannot disagree. external/openmp-install is first: it is where
		## this project's build-from-source instructions put LLVM OpenMP.
		## Header and library are searched separately because Homebrew's llvm
		## keeps omp.h under lib/clang/<ver>/include, not beside the library.
		## usegospl=1 takes the gospl env's libomp first: GoSPL's Python loads
		## it into the DES process, and a second libomp there aborts the run.
		OPENMP_INC_DIRS = $(if $(filter 1,$(GOSPL_IN_PROCESS)),$(CONDA_ENV_PATH)/include) \
			external/openmp-install/include \
			$(BREW_PREFIX)/opt/libomp/include \
			$(BREW_PREFIX)/opt/llvm/lib/clang/*/include \
			$(MACPORTS_PREFIX)/include/libomp \
			$(call under,$(CONDA_PREFIX),/include)
		OPENMP_LIB_DIRS = $(if $(filter 1,$(GOSPL_IN_PROCESS)),$(CONDA_ENV_PATH)/lib) \
			external/openmp-install/lib \
			$(BREW_PREFIX)/opt/libomp/lib \
			$(BREW_PREFIX)/opt/llvm/lib \
			$(MACPORTS_PREFIX)/lib/libomp \
			$(call under,$(CONDA_PREFIX),/lib)

		ifeq ($(strip $(OPENMP_INCLUDE_DIR)),)
			OPENMP_INCLUDE_DIR := $(call firstdir,omp.h,$(OPENMP_INC_DIRS))
		endif
		ifeq ($(strip $(OPENMP_LIB_DIR)),)
			OPENMP_LIB_DIR := $(call firstdir,libomp.dylib,$(OPENMP_LIB_DIRS))
		endif

		## Flags only when both halves were found, so a half-detected runtime
		## cannot produce a truncated command line; check-deps does the
		## reporting, which keeps `make clean` and `make config` working.
		ifneq ($(strip $(OPENMP_INCLUDE_DIR)),)
		ifneq ($(strip $(OPENMP_LIB_DIR)),)
			## rpath must be absolute, so a relative OPENMP_LIB_DIR
			## (external/... above) is anchored at the build directory. It is
			## needed when the dylib's install name is @rpath-relative --
			## conda's libomp is, Homebrew's is not.
			ifeq ($(filter /%,$(OPENMP_LIB_DIR)),$(OPENMP_LIB_DIR))
				OPENMP_RPATH := $(OPENMP_LIB_DIR)
			else
				OPENMP_RPATH := $(CURDIR)/$(OPENMP_LIB_DIR)
			endif
			## -idirafter, not -I: placed after the system directories it can
			## only supply a header the toolchain lacks, i.e. omp.h. With -I,
			## Homebrew llvm's omp.h dir -- a compiler *resource* dir holding
			## its own stdint.h -- breaks the SDK ("unknown type name
			## 'uint8_t'" from sys/resource.h). Conda shadows the same way.
			##
			## Full path, not -L/-lomp: every -L dir also answers the implicit
			## -lc++/-lz/-lm, and a conda prefix ships its own libc++.dylib.
			CXXFLAGS += -Xpreprocessor -fopenmp -idirafter $(OPENMP_INCLUDE_DIR)
			LDFLAGS += $(OPENMP_LIB_DIR)/libomp.dylib
		endif
		endif
	else
		## Non-Apple clang drives OpenMP itself: -fopenmp both enables the
		## pragmas and links the runtime, with no paths to find.
		CXXFLAGS += -fopenmp
		LDFLAGS += -fopenmp
	endif
	endif

else ifneq (, $(findstring g++, $(CXX_BACKEND))) # if using any version of g++
	CXX_SUPPORTED = yes
	CXXFLAGS = -g -std=c++17 $(EXACT_FLAGS) $(WARNFLAGS) -Wno-unknown-pragmas
	LDFLAGS = -lm
	TETGENFLAG = -Wno-unused-but-set-variable -Wno-int-to-pointer-cast

	ifeq ($(opt), 1)
		CXXFLAGS += -O1
	else ifeq ($(opt), 2)
		CXXFLAGS += -O2
	else ifeq ($(opt), 3) # experimental, use at your own risk :)
		## -ffast-math assumes no NaN or infinity; -fno-finite-math-only keeps the NaN checks.
		CXXFLAGS += -march=native -O3 -ffast-math -fno-finite-math-only -funroll-loops
	else # debugging flags
		CXXFLAGS += -O0 -fbounds-check -ftrapv
		ifeq ($(opt), -1)
			CXXFLAGS += -fsanitize=address
			LDFLAGS += -fsanitize=address
		endif
	endif

	ifeq ($(openmp), 1)
		CXXFLAGS += -fopenmp
		LDFLAGS += -fopenmp
	endif

	ifeq ($(gprof), 1)
		CXXFLAGS += -pg
		LDFLAGS += -pg
	endif

	GCCVERSION = $(shell $(CXX) --version | grep g++ | sed 's/^.* //g' | cut -d. -f1)

	ifeq ($(shell expr $(GCCVERSION) \> 8), 1)
		CXXFLAGS += -DGPP1X
	endif

else ifneq (, $(findstring nvc++, $(CXX_BACKEND)))
	CXX_SUPPORTED = yes
	## No WARNFLAGS: nvc++ rejects -Wno-unknown-pragmas ("Unknown switch").
	## NVHPC reports unused file statics by default. Suppress those diagnostics
	## for header helpers and keep the warnings for values set but never read.
	CXXFLAGS = -g -std=c++17 -Minfo=mp,accel --diag_suppress=declared_but_not_referenced
	LDFLAGS =
	TETGENFLAGS = 

	ifneq ($(strip $(NVHPC_HOST_TARGET)),)
		CXXFLAGS += -tp=$(strip $(NVHPC_HOST_TARGET))
		LDFLAGS += -tp=$(strip $(NVHPC_HOST_TARGET))
	endif

	ifeq ($(opt), 1)
		CXXFLAGS += -O1
	else ifeq ($(opt), 2)
		CXXFLAGS += -O2
	endif

	ifeq ($(nofma), 1)
		## -Kieee alone does not keep sums in the order of the source.
		## Not -mno-fma: nvc++ then fails for AVX-512 hosts, and does not know it on ARM.
		CXXFLAGS += -Mnofma -Kieee -Mvect=noassoc -DPORTABLE_MATH
	endif

	ifeq ($(openacc), 1)
		## Name the GPU target; origin read before the := below rewrites it to "file".
		GPU_CC_NOTE := $(if $(filter command line environment,$(origin GPU_CC)),overridden,detected)
		GPU_CC := $(strip $(GPU_CC))
		ifeq ($(GPU_CC),)
			GPU_CC := $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null \
			            | head -1 | tr -d '.')
		endif
		## $(warning) indented with SPACES, not a tab: a tab-indented one this early
		## reads as a recipe line and make reports "commands commence before first
		## target" instead of the message.
		ifeq ($(GPU_CC),)
			## 80 = A100, what the CI matrix targets. Nothing is known about
			## the local host here, so this is a guess that at least links.
			GPU_CC := 80
			GPU_CC_NOTE := no GPU found, default
        $(warning No GPU detected via nvidia-smi -- targeting cc$(GPU_CC). Pass GPU_CC=<cc> to override.)
		endif

		## TODO: stop openacc=1 when nvc++ uses GCC 8 headers (_GLIBCXX_RELEASE < 9),
		## once our RHEL 8 hosts have a newer GCC. There, C++17 compiles std::string
		## into our objects, mem:managed allocates it, and std::getline in
		## libstdc++.so frees it with glibc (see Registry::scan_lines in options.hpp).
		CXXFLAGS += -acc=gpu -cuda -DACC
		ifeq ($(usempi), 1)
			CXXFLAGS += -Kieee
		endif
		LDFLAGS += -acc=gpu -gpu=cc$(GPU_CC),mem:managed -cuda
		# CXXFLAGS += -acc=gpu -Mcuda -DACC
		# LDFLAGS += -acc=gpu -gpu=managed -Mcuda

		## Keep our symbols out of .dynsym
		LDFLAGS += -Wl,--version-script=local-symbols.map
		ifeq ($(nofma), 1)
			CXXFLAGS += -gpu=cc$(GPU_CC),mem:managed,nofma
			# CXXFLAGS += -gpu=managed,nofma
		else
			CXXFLAGS += -gpu=cc$(GPU_CC),mem:managed
			# CXXFLAGS += -gpu=managed
		endif
	endif

	ifeq ($(openmp), 1)
		CXXFLAGS += -fopenmp
		LDFLAGS += -fopenmp
	endif

	ifneq ($(nprof), 0)
		CXXFLAGS += -I$(NVHPC_DIR)/cuda/include -DNPROF
		ifeq ($(nprof), 2)
			CXXFLAGS += -DNPROF_DETAIL
		endif
		LDFLAGS += -g
	endif
else
## check-deps rejects an unsupported compiler when CXX_SUPPORTED is unset.
endif

ifeq ($(fieldcheck), 1)
	CXXFLAGS += -DFIELD_CHECK
endif

## The library file the link takes: the shared library when the directory has one,
## else the static libhdf5.a. Linked by its path, not -L/-l: on macOS -L on a conda env
## would also answer the implicit -lc++.
HDF5_SHLIB_EXT := $(if $(filter Darwin,$(OSNAME)),dylib,so)
HDF5_LIB := $(firstword $(call firstfile,libhdf5.$(HDF5_SHLIB_EXT),$(HDF5_LIB_DIR)) \
	$(call firstfile,libhdf5.a,$(HDF5_LIB_DIR)))

CXXFLAGS += -I$(HDF5_INCLUDE_DIR)
## Its directory is an rpath: a conda or hand-built libhdf5 lies off the loader's path, and a
## conda one names itself @rpath/... on macOS. Apple ld takes this spelling, not -rpath=.
LDFLAGS += $(HDF5_LIB)
## zlib, for HDF5's deflate filter: DES compresses the chunks of a frame itself.
## A conda env has it beside its HDF5, where the linker does not look by itself.
LDFLAGS += $(firstword $(call firstfile,libz.$(HDF5_SHLIB_EXT),$(HDF5_LIB_DIR)) -lz)
HDF5_RPATH := $(call needs_rpath,$(abspath $(HDF5_LIB_DIR)))
ifneq ($(HDF5_RPATH),)
LDFLAGS += -Wl,-rpath,$(HDF5_RPATH)
endif

## Is git in the path?
HAS_GIT := $(shell git --version 2>/dev/null)
ifneq ($(HAS_GIT),)
        ## Is this a git repository?
        IS_REPO := $(shell git rev-parse --is-inside-work-tree 2>/dev/null)
endif

SRCS =	\
	barycentric-fn.cxx \
	ats_output_scheduler.cxx \
	brc-interpolation.cxx \
	bc.cxx \
	binaryio.cxx \
	dynearthsol.cxx \
	earthquake_state.cxx \
	fields.cxx \
	geometry.cxx \
	hydraulics.cxx \
	hydraulic_response.cxx \
	point_sources.cxx \
	ic.cxx \
	ic-read-temp.cxx \
	input.cxx \
	matprops.cxx \
	mesh.cxx \
	mmg_utils.cxx \
	mpi_simulation.cxx \
	mpi_partition.cxx \
	monitor.cxx \
	nn-interpolation.cxx \
	output.cxx \
	phasechanges.cxx \
	prescribed_slip.cxx \
	pseudo_transient.cxx \
	remeshing.cxx \
	rheology.cxx \
	runtime_info.cxx \
	utils.cxx \
	markerset.cxx \
	knn.cxx \
	gwb.cxx

ifeq ($(usegospl), 1)
	SRCS += gospl_driver/gospl-driver.cxx
endif
ifeq ($(usegospl)$(usempi), 11)
	SRCS += gospl_driver/gospl-remote.cxx
endif

INCS =	\
	array2d.hpp \
	ats_output_scheduler.hpp \
	barycentric-fn.hpp \
	bc.hpp \
	binaryio.hpp \
	brc-interpolation.hpp \
	constants.hpp \
	earthquake_state.hpp \
	fields.hpp \
	geometry.hpp \
	gwb.hpp \
	hydraulics.hpp \
	hydraulic_response.hpp \
	ic.hpp \
	ic-read-temp.hpp \
	input.hpp \
	knn.hpp \
	markerset.hpp \
	matprops.hpp \
	mesh.hpp \
	mmg_utils.hpp \
	mpi_simulation.hpp \
	mpi_partition.hpp \
	mpi_transport.hpp \
	mpi_halo_kernels.hpp \
	mpi_acc.hpp \
	exit_codes.hpp \
	field_table.hpp \
	monitor.hpp \
	nn-interpolation.hpp \
	output.hpp \
	parameters.hpp \
	phasechanges.hpp \
	point_sources.hpp \
	prescribed_slip.hpp \
	profile_range.hpp \
	pseudo_transient.hpp \
	remesh-scratch.hpp \
	remeshing.hpp \
	rheology.hpp \
	runtime_info.hpp \
	sortindex.hpp \
	unsaturated.hpp \
	portable_math.hpp \
	utils.hpp

ifeq ($(usegospl), 1)
	INCS += gospl_driver/gospl-driver.hpp gospl_driver/gospl-remote.hpp
endif

OBJS = $(SRCS:.cxx=.$(ndims)d$(suffix).o)

# INVARIANT: a flag either renames the output or lands in the build stamp.
# BUILD_STAMP uses this same $(ndims)d$(suffix) key, so the two cannot drift --
# else configs writing disjoint files share a stamp and invalidate each other.
EXE = dynearthsol$(ndims)d$(suffix)


## Libraries

## Same $(ndims)d$(suffix) key as everything else. On $(suffix) alone, one
## triangle.o served both 2d and 3d despite -DTHREED: last build won.
TET_SRCS = tetgen/predicates.cxx tetgen/tetgen.cxx
TET_INCS = tetgen/tetgen.h
TET_OBJS = $(TET_SRCS:.cxx=.$(ndims)d$(suffix).o)

TRI_SRCS = triangle/triangle.c
TRI_INCS = triangle/triangle.h
TRI_OBJS = $(TRI_SRCS:.c=.$(ndims)d$(suffix).o)

M_SRCS = $(TRI_SRCS)
M_INCS = $(TRI_INCS)
M_OBJS = $(TRI_OBJS)

ifeq ($(ndims), 3)
	M_SRCS += $(TET_SRCS)
	M_INCS += $(TET_INCS)
	M_OBJS += $(TET_OBJS)
	CXXFLAGS += -DTHREED
endif

ifeq ($(useexo), 1)
	CXXFLAGS += $(EXO_CXXFLAGS)
	LDFLAGS += $(EXO_LDFLAGS)
endif

CXXFLAGS += $(MMG_CXXFLAGS)
LDFLAGS += $(MMG_LDFLAGS)

ifeq ($(usempi), 1)
	CXXFLAGS += -DUSEMPI -DOMPI_SKIP_MPICXX=1 -DMPICH_SKIP_MPICXX=1
	# MPI runs always partition with METIS. Blank overrides use the
	# compiler/linker's normal search paths.
	METIS_INCLUDE_DIR ?=
	METIS_LIB_DIR ?=
	METIS_CXXFLAGS = $(if $(strip $(METIS_INCLUDE_DIR)),-I$(METIS_INCLUDE_DIR))
	CXXFLAGS += $(METIS_CXXFLAGS)
	LDFLAGS += $(if $(strip $(METIS_LIB_DIR)),-L$(METIS_LIB_DIR)) -lmetis
ifneq ($(call needs_rpath,$(METIS_LIB_DIR)),)
	LDFLAGS += -Wl,-rpath,$(METIS_LIB_DIR)
endif
endif

ifeq ($(usegospl), 1)
	CXXFLAGS += $(GOSPL_CXXFLAGS)
	LDFLAGS += $(GOSPL_LDFLAGS)
endif

ifeq ($(usegwb), 1)
	CXXFLAGS += $(GWB_CXXFLAGS)
	LDFLAGS += $(GWB_LDFLAGS)
endif

C3X3_DIR = 3x3-C
C3X3_LIBNAME = 3x3$(suffix)
ifeq ($(usempi), 1)
ifneq ($(openacc), 1)
	# MPI changes the DES executable, not this CPU-only eigensolver library.
	C3X3_LIBNAME = 3x3
endif
ifeq ($(openacc), 1)
	# Device routines must come from the GPU eigensolver archive.
	C3X3_LIBNAME = 3x3.gpu
endif
endif
## GPU_CC goes to the sub-make as itself: it folds the capability into the one -gpu= it
## assembles, and its flag stamp covers CFLAGS, so a changed capability deletes the
## objects it invalidates.
ifeq ($(openacc), 1)
	C3X3_SUBMAKE = CC=$(NVHPC_CXX) GPU_CC=$(GPU_CC)
endif
## With nofma=1, INCFLAGS follows the CFLAGS of the sub-make: strict arithmetic whatever opt is, and
## sin(), cos() and atan2() as in our own files. The sub-make takes nvc++ for openacc=1 and nprof=1, else g++.
C3X3_FLAGS = $(if $(filter 1,$(openacc) $(nprof)),-Kieee -Mvect=noassoc,-fno-fast-math -ffp-contract=off -Wno-unknown-pragmas) \
	-include ../portable_math.hpp -DPORTABLE_MATH -DPORTABLE_MATH_FOR_C
C3X3_HEADERS = $(notdir $(wildcard $(C3X3_DIR)/*.h)) ../portable_math.hpp

ANN_DIR = nanoflann
CXXFLAGS += -I$(ANN_DIR)/include

## CLI11 is a single vendored header, third_party/CLI11/CLI11.hpp. Only input.cxx
## includes it.
CLI11_DIR = third_party/CLI11
CXXFLAGS += -I$(CLI11_DIR)

## Warn when BOOST_ROOT_DIR is supplied on the make command line.
ifeq ($(origin BOOST_ROOT_DIR), command line)
$(warning BOOST_ROOT_DIR is ignored: Boost is no longer a dependency)
endif

GOSPL_DIR = gospl_driver
CXXFLAGS += -I$(GOSPL_DIR)

KNN_BVH_DIR = knn-bvh
ifeq ($(openacc), 1)
	CXXFLAGS += -I$(KNN_BVH_DIR)/include
	KNN_BVH_LIB = $(KNN_BVH_DIR)/lib/libknn_bvh.$(ndims)d.sm$(GPU_CC).a
	LDFLAGS += $(KNN_BVH_LIB)
endif

# Enable Array2D structure of Array
CXXFLAGS += -DSOA

## nanoflann uses std::thread, which needs pthread on glibc. openmp=1 gets it for
## free from -fopenmp; openmp=0 linked nothing and failed with an undefined
## pthread_create. Harmless where libc already provides it.
ifneq ($(strip $(openmp)), 1)
	CXXFLAGS += -pthread
	LDFLAGS += -pthread
endif

## Action

.PHONY: all clean take-snapshot prepare build check-deps config FORCE

all: prepare
	@$(MAKE) build

## Rebuild when the FLAGS change, not just when a source file does.
##
## Objects are named only for ndims and suffix, so every other switch -- openmp,
## opt, the compiler under nprof=1 -- reuses whatever was built
## last. `make openmp=0` then `make` reports success, relinks nothing, and leaves
## a single-threaded executable behind. The stamp holds the last build's flags;
## its recipe runs every time (FORCE) but only rewrites the file when they
## differ, so a changed flag rebuilds and an unchanged one costs one `cmp`.
##
## One stamp per configuration (key $(ndims)d$(suffix)), split three ways:
##   BUILD_STAMP    flags every object sees -- rebuild every unit.
##   FEATURE_STAMPS one per FEATURES macro -- rebuild only what it reaches.
##   LINK_STAMP     LDFLAGS -- relink only, never recompile.
BUILD_STAMP  = .build-flags.$(ndims)d$(suffix)
LINK_STAMP   = .link-flags.$(ndims)d$(suffix)

## Feature table: macros whose flags are separable and that reach only part of
## the tree. Each needs FEATURE_<macro>_FLAGS naming the chunk to subtract.
## Omitted: THREED (ndims already renames outputs), HAS_GOSPL_CPP_INTERFACE
## (in parameters.hpp, so it reaches everything).
FEATURES = USEEXODUS USEGWB
FEATURE_USEEXODUS_FLAGS = $(EXO_CXXFLAGS)
FEATURE_USEGWB_FLAGS    = $(GWB_CXXFLAGS)

FEATURE_FLAGS  = $(foreach f,$(FEATURES),$(FEATURE_$(f)_FLAGS))
FEATURE_STAMP  = .build-flags-$(1).$(ndims)d$(suffix)
FEATURE_STAMPS = $(foreach f,$(FEATURES),$(call FEATURE_STAMP,$(f)))

## What is left once every feature chunk is removed (filter-out is exact-token).
GLOBAL_CXXFLAGS = $(filter-out $(FEATURE_FLAGS),$(CXXFLAGS))

## Stamps DELETE what they invalidate; mtime is not trustworthy here. make 3.81
## compares to the whole second and treats equal as up to date, and a 4-object
## feature rebuild can finish in the same second the stamp was written, so an
## object still carrying a feature's -D flag would link without its library.
## A deleted object has no mtime to be wrong about.
##
## The delete must run in an earlier PROCESS: make 3.81 stats a target before its
## prerequisites' recipes and reuses that mtime, so deleting from the stamp
## recipe dropped 4 objects but rebuilt 3. Hence FLAG_STAMPS hangs off `prepare`,
## which the outer make finishes before `all` runs `$(MAKE) build`. The map's
## dependency edges stay too: they cover a stamp that does not exist yet.
FLAG_STAMPS = $(BUILD_STAMP) $(LINK_STAMP) $(FEATURE_STAMPS)
CXX_ID = command -v $(firstword $(CXX)); v=`$(CXX) --version 2>/dev/null | head -1`; \
         test -n "$$v" || v=`$(CXX) -V 2>&1 | grep -m1 .`; echo "$$v"

$(BUILD_STAMP): FORCE
	@{ echo '$(CXX)|$(GLOBAL_CXXFLAGS)'; $(CXX_ID); } > $@.tmp
	@if cmp -s $@.tmp $@; then rm -f $@.tmp; else \
		test -f $@ && echo "   compiler or compile flags changed since the last build -- rebuilding"; \
		mv $@.tmp $@; rm -f $(OBJS) $(M_OBJS); \
	fi

$(LINK_STAMP): FORCE
	@echo '$(CXX)|$(LDFLAGS)' > $@.tmp
	@if cmp -s $@.tmp $@; then rm -f $@.tmp; else \
		test -f $@ && echo "   link flags changed since the last build -- relinking"; \
		mv $@.tmp $@; rm -f $(EXE); \
	fi

## One rule per feature via eval, so FEATURES stays the only place one is named.
## FEATURE_<macro>_OBJS comes from the map; empty makes the rm a harmless no-op.
define FEATURE_STAMP_RULE
$(call FEATURE_STAMP,$(1)): FORCE
	@echo '$$(FEATURE_$(1)_FLAGS)' > $$@.tmp
	@if cmp -s $$@.tmp $$@; then rm -f $$@.tmp; else \
		test -f $$@ && echo "   $(1) changed since the last build -- rebuilding what uses it"; \
		mv $$@.tmp $$@; rm -f $$(FEATURE_$(1)_OBJS); \
	fi
endef
$(foreach f,$(FEATURES),$(eval $(call FEATURE_STAMP_RULE,$(f))))

## Which objects each feature reaches. DERIVED every build, never hand-written;
## regenerated on any source or header change, so a new #ifdef widens the set
## first. If the generator cannot run, the fallback depends every object on every
## feature -- slow and correct. Under-reporting would mean a stale object in a
## plausible binary, so nothing here may risk it.
FEATURE_DEPS = .feature-deps.$(ndims)d$(suffix).mk

$(FEATURE_DEPS): $(SRCS) $(INCS) make/gen_feature_deps.py
	@python3 make/gen_feature_deps.py \
		--obj-suffix .$(ndims)d$(suffix).o \
		--stamp-prefix .build-flags- --stamp-suffix .$(ndims)d$(suffix) \
		--sources $(SRCS) --headers $(INCS) -- $(FEATURES) > $@.tmp \
	  && mv $@.tmp $@ \
	  || { rm -f $@.tmp; \
	       echo "   feature map unavailable -- every object depends on every feature" >&2; \
	       { echo '$$(OBJS): $$(FEATURE_STAMPS)'; \
	         $(foreach f,$(FEATURES),echo 'FEATURE_$(f)_OBJS = $$(OBJS)';) } > $@; }

## Build goals only: under `make clean` this would generate the map just to
## delete it, and warn about a missing python3 during a clean.
ifeq (,$(filter clean cleanall deepclean config openmp-dirs check-deps show-exe,$(MAKECMDGOALS)))
-include $(FEATURE_DEPS)
endif

## The map for the current flags -- first thing to check on a surprise rebuild.
.PHONY: feature-map
feature-map: $(FEATURE_DEPS)
	@cat $<

FORCE:

## Name the missing dependency and the command that installs it, rather than
## letting it surface as a linker error hundreds of lines down. A recipe, not
## $(error), so `make clean` and `make config` still work on a machine that
## cannot build yet.
##
## The OpenMP check is fatal on macOS only: there this detection is the sole
## source of -I/-L and there is no Apple omp.h, so a miss is certain. Elsewhere
## the toolchain has paths no filesystem probe can see (CPATH, LIBRARY_PATH, a
## module sysroot), so a failed guess must not block a working build.
ifeq ($(OSNAME), Darwin)
DEP_FATAL = exit 1
else
DEP_FATAL = echo "         (continuing: your compiler may find it via CPATH or a module)"
endif

## $(call hdf5_same_file,<who>,<its include dir>,<its lib dir>): stop when <its lib dir>
## holds a libhdf5.so that is not the file DES links: on Linux the first libhdf5 loaded
## answers every H5* call in the process. test -ef follows symlinks.
define hdf5_same_file
@f="$(3)/libhdf5.so"; test ! -e "$$f" || test "$$f" -ef "$(HDF5_LIB)" || { \
		echo "HDF5: $(1) loads $$f, and DES would link another file,"; \
		echo "      $(HDF5_LIB). On Linux the first libhdf5 loaded answers every HDF5"; \
		echo "      call in the process, so the calls of $(1) would fail. Link its copy,"; \
		echo "      with this added to the make line: HDF5_INCLUDE_DIR=$(2) HDF5_LIB_DIR=$(3)"; \
		exit 1; }
endef

## The libhdf5 that libexodus loads through seacas's NetCDF: on Linux the first libhdf5
## loaded answers every H5* call in the process, so it must be the file DES links. ldd
## follows the chain; awk takes the first libhdf5 that is not the _hl library, which can
## come first (Debian names the file libhdf5_serial). Empty when libexodus.so or its
## libhdf5 is missing, or its NetCDF is static.
EXO_LIBHDF5 = ldd "$(EXO_LIB_DIR)/libexodus.so" 2>/dev/null \
	| awk '$$1 ~ /^libhdf5/ && $$1 !~ /_hl/ && $$3 ~ /^\// {print $$3; exit}'

## $(call header_meets,<header>,<condition>): shell test that the build's flags find <header>
## and that the preprocessor <condition> holds in it; 1 asks for the header only. Another
## library needs one more call in check-deps, for example with zlib.h,ZLIB_VERNUM >= 0x1280.
## README.md, "The requirements in detail", lists the minimum versions: change both together.
## \043 is the hash sign, which make would read as a comment.
header_meets = printf '\043include <%s>\n\043if !(%s)\n\043error\n\043endif\n' '$(1)' '$(2)' \
	| $(CXX) $(CXXFLAGS) -E -x c++ - > /dev/null 2>&1

check-deps:
	@test -n "$(CXX_SUPPORTED)" || { \
		echo "Unsupported compiler '$(CXX)': no flags would be set. Use clang++,"; \
		echo "g++ or nvc++, e.g. make CXX=g++."; exit 1; }
	@test -z "$(MPI_ACC_BACKEND_MISSING)" || { \
		echo "usempi=1 openacc=1 needs an MPI wrapper around nvc++, but '$(CXX)'"; \
		echo "runs '$(CXX_BACKEND)'. Set MPI_CXX to an NVHPC MPI wrapper."; exit 1; }
	@# Each half checked on its own: one without the other is still unbuildable, and
	@# failing here beats a confusing compile or link error further down. Fatal on every
	@# OS: a blank include dir leaves a bare -I in the flags, which takes the next word.
	@test -f "$(strip $(HDF5_INCLUDE_DIR))/hdf5.h" || { \
		echo "Missing: the HDF5 headers$(if $(strip $(HDF5_INCLUDE_DIR)), (no hdf5.h in '$(HDF5_INCLUDE_DIR)'))."; \
		echo "         Install: brew install hdf5 (macOS), apt install libhdf5-dev (Debian/Ubuntu),"; \
		echo "                  dnf install hdf5-devel (Fedora/RHEL)"; \
		echo "         Or set both dirs (with one set, detection fills neither):"; \
		echo "         make HDF5_INCLUDE_DIR=/prefix/include HDF5_LIB_DIR=/prefix/lib"; \
		exit 1; }
	@test -n "$(strip $(HDF5_LIB))" || { \
		echo "Missing: libhdf5 (HDF5 headers found in $(HDF5_INCLUDE_DIR))."; \
		echo "         $(if $(strip $(HDF5_LIB_DIR)),No libhdf5.$(HDF5_SHLIB_EXT) or libhdf5.a in '$(HDF5_LIB_DIR)'.,HDF5_LIB_DIR is not set.)"; \
		echo "         Set both dirs (with one set, detection fills neither):"; \
		echo "         make HDF5_INCLUDE_DIR=/prefix/include HDF5_LIB_DIR=/prefix/lib"; \
		exit 1; }
	@$(call header_meets,H5public.h,H5_VERSION_GE(1,10,3)) || { \
		echo "Too old: DES needs HDF5 1.10.3 or newer. Found in $(HDF5_INCLUDE_DIR):"; \
		grep -h 'define H5_VERS_INFO' "$(strip $(HDF5_INCLUDE_DIR))"/H5public*.h; \
		exit 1; }
	@# No test -f: the header can come from an SDK or from CPATH.
	@$(call header_meets,zlib.h,1) || { \
		echo "Missing: the zlib headers."; \
		echo "         Install: apt install zlib1g-dev (Debian/Ubuntu), dnf install zlib-devel"; \
		echo "                  (Fedora/RHEL), conda install zlib (a conda env)"; \
		exit 1; }
ifneq ($(MMG_SUBMODULE), 1)
	@test -n "$(strip $(MMG_INCLUDE))" && test -n "$(strip $(MMG_LIB_DIR))" || { \
		echo "Error: set both MMG_INCLUDE and MMG_LIB_DIR, or neither to build the mmg submodule."; \
		echo "       Now MMG_INCLUDE='$(MMG_INCLUDE)' and MMG_LIB_DIR='$(MMG_LIB_DIR)'."; \
		exit 1; }
	@test -f "$(strip $(MMG_INCLUDE))/mmg/mmg$(ndims)d/libmmg$(ndims)d.h" || { \
		echo "Missing: mmg/mmg$(ndims)d/libmmg$(ndims)d.h in MMG_INCLUDE='$(MMG_INCLUDE)'."; \
		exit 1; }
	@test -f "$(MMG_LIB)" || { \
		echo "Missing: libmmg$(ndims)d.a in MMG_LIB_DIR='$(MMG_LIB_DIR)'."; \
		echo "         cmake --install puts it in lib64 on some systems, in lib on others."; \
		exit 1; }
	@# A warning only. MMG 5.7.1 to 5.7.3 call themselves 5.7.0.
	@$(call header_meets,mmg/common/mmgversion.h,MMG_VERSION_GE(5,8)) || { \
		echo "Warning: DES is tested with MMG 5.8.0 or newer. Found in $(MMG_INCLUDE):"; \
		grep -h 'define MMG_VERSION_RELEASE' "$(strip $(MMG_INCLUDE))"/mmg/common/mmgversion.h || true; }
endif
ifneq ($(OSNAME), Darwin)
ifeq ($(useexo), 1)
	@f=$$($(EXO_LIBHDF5)); d=$${f%/*}; \
	if test -z "$$f"; then \
		echo "HDF5: ldd finds no libhdf5 for $(EXO_LIB_DIR)/libexodus.so; skipped the same-file check."; \
	elif ! test "$$f" -ef "$(HDF5_LIB)"; then \
		echo "HDF5: libexodus loads $$f,"; \
		echo "      and DES would link $(HDF5_LIB)."; \
		echo "      On Linux the first libhdf5 loaded answers every HDF5 call in the process,"; \
		echo "      so the calls of libexodus would fail. Build seacas's NetCDF and exodus"; \
		echo "      on the HDF5 that DES links (see Exodus in README.md)."; \
		if test -f "$$d/../include/hdf5.h"; then \
			echo "      Or link its copy, with this added to the make line:"; \
			echo "      HDF5_INCLUDE_DIR=$$(cd "$$d/../include" && pwd) HDF5_LIB_DIR=$$d"; \
		fi; \
		exit 1; \
	fi
endif
ifeq ($(GOSPL_IN_PROCESS), 1)
	$(call hdf5_same_file,GoSPL's h5py,$(PYTHON_PREFIX_INCLUDE),$(PYTHON_LIB_DIR))
endif
endif
ifeq ($(OSNAME), Darwin)
ifeq ($(openmp), 1)
ifneq (, $(findstring clang++, $(CXX_BACKEND)))
	@test -f "$(OPENMP_INCLUDE_DIR)/omp.h" \
	  && test -f "$(OPENMP_LIB_DIR)/libomp.dylib" || { \
		echo "Missing: an OpenMP runtime -- Apple clang has the pragmas, ships none."; \
		echo "         Install: brew install libomp        (or https://brew.sh)"; \
		echo "         Searched: $(strip $(OPENMP_LIB_DIRS))"; \
		echo "         Or: make openmp=0        make OPENMP_ROOT_DIR=/prefix"; \
		echo "             make BREW_PREFIX=/your/prefix   (now $(BREW_PREFIX))"; \
		exit 1; }
endif
endif
endif

## The directories of omp.h and libomp, for tests/build_flags.mk; one that lacks its file is left out.
.PHONY: openmp-dirs
openmp-dirs:
	@echo $(abspath $(dir $(wildcard $(OPENMP_INCLUDE_DIR)/omp.h $(OPENMP_LIB_DIR)/libomp.dylib)))

## Print what the build resolved to -- the first thing to ask for when a build
## misbehaves elsewhere. Each library's architecture is shown because a path
## alone does not tell you whether it matches the host.
config:
	@echo "target             $(EXE)   (ndims=$(ndims), opt=$(opt))"
	@echo "platform           $(OSNAME) $(shell uname -m)"
	@echo "compiler           $(CXX)$(if $(CXX_SUPPORTED),,   ** UNSUPPORTED -- no flags will be set **)"
	@echo "openmp             $(strip $(openmp))"
	@echo "usempi             $(strip $(usempi))"
ifeq ($(usempi), 1)
	@echo "  wrapper runs     $(CXX_BACKEND)$(if $(MPI_ACC_BACKEND_MISSING),   ** openacc=1 needs nvc++ -- set MPI_CXX **)"
	@echo "  metis include    $(if $(strip $(METIS_INCLUDE_DIR)),$(METIS_INCLUDE_DIR),compiler default)"
	@echo "  metis lib dir    $(if $(strip $(METIS_LIB_DIR)),$(METIS_LIB_DIR),linker default)"
endif
ifeq ($(OSNAME), Darwin)
	@echo "brew prefix        $(BREW_PREFIX)"
ifeq ($(openmp), 1)
	@echo "  omp.h from       $(if $(strip $(OPENMP_INCLUDE_DIR)),$(OPENMP_INCLUDE_DIR),** NOT FOUND **)"
	@echo "  libomp from      $(if $(strip $(OPENMP_LIB_DIR)),$(OPENMP_LIB_DIR) [`lipo -archs $(OPENMP_LIB_DIR)/libomp.dylib 2>/dev/null || echo missing`],** NOT FOUND **)"
endif
endif
	@echo "loader lib dirs    $(if $(strip $(LOADER_LIB_DIRS)),$(strip $(LOADER_LIB_DIRS)),unknown: every library directory gets an rpath)"
	@echo "hdf5 include       $(if $(strip $(HDF5_INCLUDE_DIR)),$(HDF5_INCLUDE_DIR),** NOT FOUND **)"
	@echo "hdf5 library       $(if $(strip $(HDF5_LIB)),$(HDF5_LIB),** NOT FOUND **)"
	@echo "mmg include        $(MMG_INCLUDE)"
	@echo "mmg archive        $(MMG_LIB)   ($(if $(MMG_SUBMODULE),built from the mmg submodule,set by MMG_INCLUDE and MMG_LIB_DIR))"
	@echo "useexo             $(strip $(useexo))"
	@echo "usegospl           $(strip $(usegospl))"
	@echo "usegwb             $(strip $(usegwb))"
ifeq ($(usegwb), 1)
	@echo "  gwb include      $(GWB_DIR)/include"
	@echo "  gwb lib dir      $(GWB_LIB_DIR)"
endif
	@echo "openacc            $(strip $(openacc))"
ifeq ($(openacc), 1)
	@echo "  gpu target       cc$(GPU_CC)   ($(GPU_CC_NOTE))"
	@echo "  knn-bvh archive  $(KNN_BVH_LIB)"
endif
	@echo
	@echo "CXXFLAGS           $(CXXFLAGS)"
	@echo "LDFLAGS            $(LDFLAGS)"
	@echo
	@echo "rebuild scope      global compile flags -> all objects"
	@echo "                   LDFLAGS              -> relink only"
	@$(foreach f,$(FEATURES),r=$$(sed -n 's/^# $(f): //p' $(FEATURE_DEPS) 2>/dev/null); \
		printf "                   %-10s %-5s -> %s\n" "$(f)" \
		"$(if $(strip $(FEATURE_$(f)_FLAGS)),[on],[off])" \
		"$${r:-? run make feature-map}";)

ifeq ($(GOSPL_IN_PROCESS), 1)
.PHONY: install-gospl-wrapper
install-gospl-wrapper: 
	@echo '#!/bin/bash' > dynearthsol-gospl
	@echo '# Auto-generated wrapper for DynEarthSol with GoSPL support' >> dynearthsol-gospl
	@echo 'export PYTHONPATH="$(GOSPL_PYTHONPATH):$$PYTHONPATH"' >> dynearthsol-gospl
	@echo 'exec "$$(dirname "$$0")/$(EXE)" "$$@"' >> dynearthsol-gospl
	@chmod +x dynearthsol-gospl
endif

## check-deps first, as a prerequisite rather than another line in this recipe,
## so that the ordering holds under `make -j` and `make check-deps` still works
## on its own.
prepare: check-deps $(FLAG_STAMPS)
	@sh make/get_submodule.sh $(ANN_DIR) include/nanoflann.hpp DES
ifeq ($(openacc), 1)
	@sh make/get_submodule.sh $(KNN_BVH_DIR) Makefile openacc=1
	@sh make/get_submodule.sh $(KNN_BVH_DIR)/lbvh lbvh/bvh.cuh openacc=1
endif
ifeq ($(MMG_SUBMODULE), 1)
	@sh make/get_submodule.sh mmg CMakeLists.txt DES
	@MMG_LIB="$(MMG_LIB)" MMG_CC="$(MMG_CC)" MMG_CXX="$(MMG_CXX)" MAKE="$(MAKE)" sh make/build_mmg.sh
endif

build: $(EXE) tetgen/tetgen triangle/triangle take-snapshot

## LINK_STAMP, not BUILD_STAMP: objects already carry the compile-flag edge, so
## only LDFLAGS is new here -- and that must relink without recompiling.
$(EXE): $(M_OBJS) $(OBJS) $(C3X3_DIR)/lib$(C3X3_LIBNAME).a $(KNN_BVH_LIB) $(MMG_LIB) $(LINK_STAMP)
		$(CXX) $(M_OBJS) $(OBJS) $(LDFLAGS) \
			-L$(C3X3_DIR) -l$(C3X3_LIBNAME) \
			-o $@

ifeq ($(GOSPL_IN_PROCESS), 1)
	@+$(MAKE) install-gospl-wrapper
	@echo ""
	@echo "=============================================="
	@echo "✅ DynEarthSol built with GoSPL support!"
	@echo "=============================================="
	@echo "🚀 To run with GoSPL support:"
	@echo ""
	@echo "Use the wrapper script (PYTHONPATH is set automatically):"
	@echo "  ./dynearthsol-gospl your_input.cfg"
	@echo ""
	@echo "Or set PYTHONPATH manually and use the regular executable:"
	@echo "  PYTHONPATH=$(GOSPL_PYTHONPATH):\$$PYTHONPATH ./$(EXE) your_input.cfg"
	@echo "=============================================="
	@echo ""
endif
ifeq ($(OSNAME), Darwin)  # fix for dynamic library problem on Mac
		@# Record each dependency's directory as an rpath, skipping any that is
		@# already there: install_name_tool fails outright on a duplicate, and
		@# with usegospl=1 OPENMP_RPATH and GOSPL_RPATH are both the env's lib.
		@# An empty one (openmp=0, or no runtime found) drops out of the loop, as does
		@# GWB_RPATH without usegwb=1 (GWB's library names itself @rpath/...).
		@for d in $(OPENMP_RPATH) $(GOSPL_RPATH) $(GWB_RPATH); do \
			otool -l $@ | grep -qF " path $$d (" || install_name_tool -add_rpath $$d $@; \
		done
ifeq ($(GOSPL_IN_PROCESS), 1)
		@# gospl_extensions records a bare install name; point it at the file.
		install_name_tool -change libgospl_extensions.so $(abspath $(GOSPL_LIB_DIR))/libgospl_extensions.so $@
endif
ifeq ($(useexo), 1)  # fix for dynamic library problem on Mac
		install_name_tool -change libexodus.dylib $(abspath $(EXO_LIB_DIR))/libexodus.dylib $@
endif
ifeq ($(ndims), 3)
		install_name_tool -change libmmg3d.dylib $(MMG_LIB_DIR)/libmmg3d.dylib $@
else
		install_name_tool -change libmmg2d.dylib $(MMG_LIB_DIR)/libmmg2d.dylib $@
endif
endif # end of Darwin

take-snapshot:
	@# snapshot of the code for building the executable
	@echo Flags used to compile the code: > snapshot.diff
	@echo '  '  CXX=$(CXX) opt=$(opt) openmp=$(openmp) >> snapshot.diff
	@echo '  '  CXXFLAGS=$(CXXFLAGS) >> snapshot.diff
	@echo '  '  LDFLAGS=$(LDFLAGS) >> snapshot.diff
	@echo '  '  PATH="$(PATH)" >> snapshot.diff
	@echo '  '  LD_LIBRARY_PATH="$(LD_LIBRARY_PATH)" >> snapshot.diff
	@echo >> snapshot.diff
	@echo >> snapshot.diff
ifneq ($(HAS_GIT),)
ifneq ($(IS_REPO),)
	@echo '==== Summary of the code ====' >> snapshot.diff
	@git show -s >> snapshot.diff
	@echo >> snapshot.diff
	@echo >> snapshot.diff
	@git status >> snapshot.diff
	@echo >> snapshot.diff
	@echo '== Code modification (not checked-in) ==' >> snapshot.diff
	@echo >> snapshot.diff
	@git diff >> snapshot.diff
	@echo >> snapshot.diff
	@echo '== Code modification (checked-in but not in "origin") ==' >> snapshot.diff
	@echo >> snapshot.diff
	@git log --patch -- origin..HEAD >> snapshot.diff
else
	@echo "Warning: Not a git repository. Cannot take code snapshot." | tee -a snapshot.diff
	@echo "Warning: Use 'git clone' to copy the code!" | tee -a snapshot.diff
endif
else
	@echo "'git' is not in path, cannot take code snapshot." >> snapshot.diff
endif

## The build identity: make derives the flag lists and exports them as DES_REV_*, and
## make/gen_build_revision.sh adds git, host and providers. Never list it in INCS.
comma := ,
## Flags as recorded: path- and define-free, ordered opt/codegen/language/debug/misc;
## -Xpreprocessor -fopenmp is glued with @ so the ranking keeps the pair (undone below).
SNAP_GLUE = $(subst -Xpreprocessor -fopenmp,-Xpreprocessor@-fopenmp,$(CXXFLAGS))
## Keeping only -% words drops every path, absolute or relative.
SNAP_CXX = $(filter -%,$(filter-out -I% -idirafter -D%,$(SNAP_GLUE)))
## Codegen display order; -gpu= must rank here, not in -g%'s debug slot.
SNAP_CODEGEN = -acc% -cuda% -gpu=% -f% -m% -M%
SNAP_CXX_ORDERED = $(strip \
    $(filter -O%,$(SNAP_CXX)) \
    $(foreach p,$(SNAP_CODEGEN),$(filter $(p),$(SNAP_CXX))) \
    $(filter -std=%,$(SNAP_CXX)) \
    $(filter-out -gpu=%,$(filter -g%,$(SNAP_CXX))) \
    $(filter-out -O% $(SNAP_CODEGEN) -std=% -g% -W% --diag_%,$(SNAP_CXX)))
## -W% is gcc/clang; --diag_% is nvc++'s diagnostic control (one word via =).
SNAP_WARN = $(strip $(filter -W% --diag_%,$(SNAP_CXX)))
## Link flags ranked the same, libraries last; search dirs, rpaths and paths stay out.
SNAP_LD = $(filter -%,$(filter-out -L% -Wl$(comma)-rpath%,$(LDFLAGS)))
SNAP_LD_ORDERED = $(strip \
    $(foreach p,$(SNAP_CODEGEN),$(filter $(p),$(SNAP_LD))) \
    $(filter-out $(SNAP_CODEGEN) -l%,$(SNAP_LD)) \
    $(filter -l%,$(SNAP_LD)))

## The knobs that are on or carry a value; opt always, 0 being a choice.
MK_OPTS = opt=$(strip $(opt)) \
          $(foreach k,$(KNOB_VARS),$(if $(filter-out 0,$(strip $($(k)))),$(k)=$(strip $($(k)))))

## Exported, not passed as argv, so no shell quoting touches the flag lists; -DTHREED
## stays out of the dimension-neutral header.
export DES_REV_DEFINES   = $(strip $(filter-out -DTHREED,$(filter -D%,$(CXXFLAGS))))
export DES_REV_CXXFLAGS  = $(subst @, ,$(SNAP_CXX_ORDERED))
export DES_REV_WARNFLAGS = $(or $(subst @, ,$(SNAP_WARN)),none)
export DES_REV_LDFLAGS   = $(SNAP_LD_ORDERED)
export DES_REV_MK_OPTS   = $(strip $(MK_OPTS))
export DES_REV_GPU_CC    = $(strip $(GPU_CC))
export DES_REV_SNAPSHOT_DIFF = $(strip $(snapshot_diff))
export DES_REV_KNN_DIR   = $(KNN_BVH_DIR)
export DES_REV_ANN_DIR   = $(ANN_DIR)
export DES_REV_CLI11_DIR = $(CLI11_DIR)
export DES_REV_MMG_DIR   = mmg
## Dependency prefixes: paths, which the script turns into provider labels.
export DES_REV_PREFIX_HDF5   = $(strip $(HDF5_INCLUDE_DIR))
export DES_REV_PREFIX_MMG    = $(strip $(MMG_INCLUDE))
export DES_REV_PREFIX_OPENMP = $(strip $(OPENMP_LIB_DIR))

## Exit 10: the header changed, so this variant's object compiled from it goes; another
## variant's is rebuilt by that variant's own build, which regenerates the header.
build_revision.hpp: FORCE
	@sh make/gen_build_revision.sh $@; \
	case $$? in \
	    0) ;; \
	    10) rm -f runtime_info.$(ndims)d$(suffix).o ;; \
	    *) echo "   build_revision.hpp could not be generated" >&2; exit 1 ;; \
	esac

runtime_info.$(ndims)d$(suffix).o: build_revision.hpp

## nanoflann.hpp reaches every unit through parameters.hpp.
$(OBJS): %.$(ndims)d$(suffix).o : %.cxx $(INCS) $(ANN_DIR)/include/nanoflann.hpp $(BUILD_STAMP)
	$(CXX) $(CXXFLAGS) -c $< -o $@

## The config parser is the only unit that includes options.hpp and CLI11.hpp.
input.$(ndims)d$(suffix).o: options.hpp $(CLI11_DIR)/CLI11.hpp

$(KNN_BVH_LIB): FORCE
	@$(MAKE) --no-print-directory -C $(KNN_BVH_DIR) NDIM=$(ndims) SM=$(GPU_CC)

$(TRI_OBJS): %.$(ndims)d$(suffix).o : %.c $(TRI_INCS) $(BUILD_STAMP)
	@# Triangle cannot be compiled with -O2
	$(CXX) $(CXXFLAGS) -O1 -DTRILIBRARY -DREDUCED -DANSI_DECLARATORS -c -x c++ $< -o $@

triangle/triangle: triangle/triangle.c
	$(CXX) $(CXXFLAGS) -O1 -DREDUCED -DANSI_DECLARATORS -x c++ triangle/triangle.c -o $@

tetgen/predicates.$(ndims)d$(suffix).o: tetgen/predicates.cxx $(TET_INCS) $(BUILD_STAMP)
	@# Compiling J. Shewchuk predicates, should always be
	@# equal to -O0 (no optimization). Otherwise, TetGen may not
	@# work properly.
	$(CXX) $(CXXFLAGS) -DTETLIBRARY -O0 -c $< -o $@

tetgen/tetgen.$(ndims)d$(suffix).o: tetgen/tetgen.cxx $(TET_INCS) $(BUILD_STAMP)
	$(CXX) $(CXXFLAGS) -DNDEBUG -DTETLIBRARY $(TETGENFLAG) -c $< -o $@

tetgen/tetgen: tetgen/predicates.cxx tetgen/tetgen.cxx
	$(CXX) $(CXXFLAGS) -O0 -DNDEBUG $(TETGENFLAG) tetgen/predicates.cxx tetgen/tetgen.cxx -o $@

$(C3X3_DIR)/lib$(C3X3_LIBNAME).a: FORCE
	@# CUDA_DIR only with an NVHPC_DIR, else the sub-make got a literal "/cuda".
	@+$(MAKE) -C $(C3X3_DIR) openacc=$(openacc) nofma=$(nofma) $(C3X3_SUBMAKE) \
		$(if $(filter 1,$(nofma)),INCFLAGS="$(C3X3_FLAGS)" HEADER="$(C3X3_HEADERS)") \
		NVHPC_HOST_TARGET=$(strip $(NVHPC_HOST_TARGET)) \
		$(if $(strip $(NVHPC_DIR)),CUDA_DIR=$(NVHPC_DIR)/cuda)

clean-submodules:
	@echo "   Cleaning external submodules..."
	@if [ -d "mmg/build" ]; then \
		echo "   Removing MMG build directory..."; \
		rm -rf mmg/build; \
	fi
	@if [ -f "$(KNN_BVH_DIR)/Makefile" ]; then \
		$(MAKE) -C $(KNN_BVH_DIR) clean NDIM=$(ndims) >/dev/null 2>&1; \
	fi

deepclean: 
	@rm -f $(TET_OBJS) $(TRI_OBJS) $(OBJS) $(EXE)
ifeq ($(GOSPL_IN_PROCESS), 1)
	@rm -f dynearthsol-gospl
endif
	@+$(MAKE) -C $(C3X3_DIR) clean openacc=$(openacc)
	
cleanall: clean
	@rm -f $(TET_OBJS) $(TRI_OBJS) $(OBJS) $(EXE)
	@+$(MAKE) -C $(C3X3_DIR) clean openacc=$(openacc)
ifeq ($(GOSPL_IN_PROCESS), 1)
	@rm -f dynearthsol-gospl
endif
	@+$(MAKE) -C $(C3X3_DIR) clean

clean:
	@rm -f $(OBJS) $(EXE) $(BUILD_STAMP) $(LINK_STAMP) $(FEATURE_STAMPS) $(FEATURE_DEPS)
	@rm -f build_revision.hpp build_revision.hpp.*
