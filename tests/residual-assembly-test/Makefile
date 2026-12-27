# Directly link the real assembly/BC/material routines. Unused solver sections
# are discarded; no production routine is replaced by a test stub.
CXX = g++
ndims ?= 2
mode ?= B0
backend ?= serial
ROOT := ../..
TARGET := residual-$(ndims)d-$(backend)-$(mode)
CPPFLAGS += -I$(ROOT) -I$(ROOT)/nanoflann/include -DSOA -D$(mode)
# As in the root Makefile: g++ 8 and older reject a const variable in an OpenMP shared() clause.
GCCVERSION = $(shell $(CXX) --version | grep g++ | sed 's/^.* //g' | cut -d. -f1)
ifneq (,$(findstring clang,$(shell $(CXX) --version)))
CPPFLAGS += -DGPP1X
else ifeq ($(shell expr $(GCCVERSION) \> 8),1)
CPPFLAGS += -DGPP1X
endif
ifeq ($(ndims),3)
CPPFLAGS += -DTHREED
endif
include ../build_flags.mk
# -pthread: nanoflann starts threads, and glibc before 2.34 keeps them in a library of its own.
CXXFLAGS += -std=c++17 -O0 -g -ffunction-sections -fdata-sections -pthread
LDFLAGS += $(GC_LDFLAGS)
ifeq ($(backend),omp)
CXXFLAGS += $(OMP_CXXFLAGS)
LDFLAGS += $(OMP_LDFLAGS)
endif
ifeq ($(backend),asan)
CXXFLAGS += -fsanitize=address,undefined
endif
ifeq ($(backend),acc)
CXX = nvc++
GPU_CC ?= $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -d '.')
CPPFLAGS += -DACC -I$(ROOT)/knn-bvh/include
CXXFLAGS += -acc=gpu -gpu=cc$(GPU_CC),mem:managed -cuda
endif
SOURCES := main.cxx $(addprefix $(ROOT)/,fields.cxx hydraulics.cxx hydraulic_response.cxx point_sources.cxx bc.cxx matprops.cxx utils.cxx geometry.cxx rheology.cxx pseudo_transient.cxx thermal-remap.cxx)
HEADERS := $(wildcard $(ROOT)/*.hpp)
.PHONY: check clean
ifeq ($(backend),acc)
# NVHPC retains device registrations even for otherwise unused functions.
# Reuse the production dependency graph instead of substituting test stubs.
check:
	env -u MAKEFLAGS -u MFLAGS mode=$(mode) $(MAKE) -C $(ROOT) -f Makefile -f tests/residual-assembly-test/acc.mk ndims=$(ndims) openacc=1 GPU_CC=$(GPU_CC) residual-assembly-check
else
.DEFAULT_GOAL := $(TARGET)
$(ROOT)/3x3-C/lib3x3.a: $(wildcard $(ROOT)/3x3-C/*.c $(ROOT)/3x3-C/*.h)
	$(MAKE) -C $(ROOT)/3x3-C openacc=0
$(TARGET): $(SOURCES) $(HEADERS) $(ROOT)/3x3-C/lib3x3.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SOURCES) $(LDFLAGS) $(ROOT)/3x3-C/lib3x3.a -o $@
check: $(TARGET)
	sh check.sh ./$(TARGET)
endif
clean:
	rm -rf residual-2d-* residual-3d-* driver.*.o des-main.*.o
