# Flags for a test that builds its own executable; include it after ROOT and CXX.
# OMP_CXXFLAGS and OMP_LDFLAGS turn OpenMP on, GC_LDFLAGS drops the functions
# that the test never calls. FP_CXXFLAGS: the nofma=1 of the root Makefile.
FP_CXXFLAGS := -ffp-contract=off -DPORTABLE_MATH
OMP_CXXFLAGS := -fopenmp
OMP_LDFLAGS := -fopenmp
GC_LDFLAGS := -Wl,--gc-sections
ifeq ($(shell uname -s),Darwin)
GC_LDFLAGS := -Wl,-dead_strip
ifneq (,$(findstring clang,$(shell $(CXX) --version)))
# Apple clang ships no OpenMP runtime: use the one that the root Makefile finds.
OMP_DIRS := $(shell env -u MAKEFLAGS -u MFLAGS $(MAKE) -s -C $(ROOT) openmp-dirs)
ifneq ($(words $(OMP_DIRS)),2)
OMP_DIRS = $(error No OpenMP runtime: run `make check-deps` in the repository root)
endif
# -idirafter and the rpath: see the OpenMP search in the root Makefile.
OMP_CXXFLAGS = -Xpreprocessor -fopenmp -idirafter $(word 1,$(OMP_DIRS))
OMP_LDFLAGS = $(word 2,$(OMP_DIRS))/libomp.dylib -Wl,-rpath,$(word 2,$(OMP_DIRS))
endif
endif
