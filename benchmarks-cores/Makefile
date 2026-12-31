# -*- Makefile -*-
#
# Regression-test driver for DynEarthSol benchmarks.
#
# Quick start
# -----------
#   make set                        # run once and store as reference
#   make cmp                        # re-run and compare against reference
#   make fresh-restart-cmp          # full restart determinism check
#
# Key variables (override on the command line)
# --------------------------------------------
#   CASE    Config file to use          (default: test-3d-equ-tiny.cfg)
#   FRAME   Output frame to compare     (default: 4); --all = every number of every frame
#   OMP     OMP_NUM_THREADS             (default: 1)
#   NDIMS   2 or 3 — picks dynearthsol2d / dynearthsol3d  (default: 3)
#   ACC     1 = GPU build via OpenACC   (default: 0)
#   DEBUG   1 = run under valgrind/CUDA memcheck            (default: 0)
#   NSYS    1 = profile with nsys                           (default: 0)
#   VTK     1 = also convert output to VTK after run        (default: 0)
#   PYTHON  Python with numpy and h5py  (default: python, or python3 where there is no python)
#   INDIR   1 = write into a subdirectory (model-<CASE>-<MODELNAME>) to avoid overwriting output from other runs (default: 0)
#   ARGS    More arguments of the executable, such as --sim.max_steps=10    (default: none)
#   RESTART_FRAME  Frame that fresh-restart-cmp restarts from  (default: restarting_from_frame of CASE, or 2)
#
# Targets
# -------
#   test              Run the simulation without comparing.
#   set               Run and store output as the reference (creates orig-<CASE>/).
#   cmp               Re-run and compare against the stored reference.
#   restart           Resume from an existing checkpoint and compare.
#   fresh-restart-cmp Full determinism check: fresh run → checkpoint → restart → diff.
#                     Stores the fresh run in orig-frc-<CASE>/.
#   store             Move current output into orig-<CASE>/ (called by 'set').
#   job               Run in the background; copy config with a timestamped name.
#   cmpjob            Compare orig-job/ against ~/data/jobs/<CASE>/ (Form 2 compare).
#   vtk               Convert current output to VTK via 2vtk.py.
#
# Comparison exit codes (from compare.py)
# ----------------------------------------
#   0  No serious differences (bit-exact or round-off only).
#   1  At least one field has relative diff >= 1e-8, or contains NaN/Inf; any difference with FRAME=--all.

CASE := test-3d-equ-tiny.cfg
#CASE := test-tiny-long.cfg
#CASE := test-big.cfg
#CASE := test-topo.cfg
FRAME := 4
OMP := 1
ACC := 0
TFLAG = # time -v
DEBUG := 0
NSYS := 0
VTK := 0
NDIMS := 3
INDIR := 0
ARGS :=
# python first: in a conda environment it is the one that has h5py.
PYTHON := $(if $(shell command -v python 2>/dev/null),python,python3)
EXE := ../dynearthsol$(NDIMS)d
NUM := 0
DATE := $(shell date +%Y-%m-%d)
HOST := $(shell hostname -s)
KERNEL := CPU
ifeq ($(ACC), 1)
	KERNEL := GPU
	EXE := ../dynearthsol$(NDIMS)d.gpu
endif

# Reject a knob this Makefile does not know: a misspelled CASES= would otherwise
# benchmark the default case and report a plausible-looking time.
KNOWN_VARS = CASE FRAME OMP NDIMS ACC DEBUG NSYS VTK INDIR EXE NUM TFLAG \
             ORIG CURR KERNEL PYTHON ARGS RESTART_FRAME
CMDLINE_VARS = $(foreach v,$(.VARIABLES),$(if $(filter command line,$(origin $(v))),$(v)))
UNKNOWN_VARS = $(filter-out $(KNOWN_VARS),$(CMDLINE_VARS))
ifneq ($(UNKNOWN_VARS),)
$(error unknown make variable(s): $(UNKNOWN_VARS). Known: $(KNOWN_VARS))
endif

MODELNAME := $(shell awk -F '=' '/^modelname/ {gsub(/^[ \t]+|[ \t]+/, "", $$2); print $$2}' $(CASE))
# As the binary reads it: this key only (not is_restarting_weakzone), no trailing comment, any
# case; true is yes, true, on, 1 or empty. HASH: make 3.81 reads a bare "#" in a function call
# as a comment, 4.3+ reads "\#" as is.
HASH := \#
IS_RESTARTING := $(shell awk -F '=' '/^[ \t]*is_restarting[ \t]*=/ {sub(/$(HASH).*/, "", $$2); gsub(/[ \t]/, "", $$2); print ($$2 == "" ? "true" : tolower($$2))}' $(CASE))
RESTARTING_FROM_MODELNAME := $(shell awk -F '=' '/^[ \t]*restarting_from_modelname/ {gsub(/^[ \t]+|[ \t]+$$/, "", $$2); print $$2}' $(CASE))
JOBNAME = ${CASE}.${OMP}-${DATE}-${HOST}-${KERNEL}-${NUM}
CASENAME = $(notdir $(CASE))

GITID = $(shell git rev-parse HEAD | cut -c1-7)

ifeq ($(DEBUG), 1)
	ifeq ($(ACC), 1)
		DEBUGFLAG = CUDA_LAUNCH_BLOCKING=1 CUDA_MEMCHECK=1 # NV_ACC_NOTIFY=3 NV_ACC_DEBUG=0x800  # compute-sanitizer #  # 
	else
		DEBUGFLAG = valgrind --tool=helgrind --log-file=valgrind-out.txt -v
	endif
endif
ifeq ($(NSYS), 1)
	DEBUGFLAG = nsys profile --trace=cuda,nvtx,osrt,openmp,openacc --output=${MODELNAME}.${GITID}.${CASE}.${OMP}
	# NSYSSUM = nsys stats -o ${MODELNAME}.${GITID}.${CASE}.${OMP}.csv ${MODELNAME}.${GITID}.${CASE}.${OMP}.nsys-rep
endif
ifeq ($(VTK), 1)
	VTKFLAG = ${MAKE} vtk
endif


# Use single cpu for omp to avoid round-off errors
RESTART_TEST = OMP_NUM_THREADS=${OMP} ${TFLAG} ${DEBUGFLAG} ${EXE} ${CASE} ${ARGS}
RUN_TEST = rm -f ${MODELNAME}.*; ${RESTART_TEST}

# One model under another spelling ("./result", an absolute path, a symlinked directory):
# resolve the directory. A prefix differing only in case is not caught.
model_loc = $(realpath $(dir $(1)))/$(notdir $(1))
ifneq ($(filter yes true on 1,$(IS_RESTARTING)),)
  ifeq ($(call model_loc,$(MODELNAME)),$(call model_loc,$(RESTARTING_FROM_MODELNAME)))
    define RUN_TEST
      @echo "Warning: MODELNAME '$(MODELNAME)' and RESTARTING_FROM_MODELNAME '$(RESTARTING_FROM_MODELNAME)' name one model: Avoid rm -f"
      ${RESTART_TEST}
    endef
  endif
endif

ORIG = orig-${CASE}
CURR = ~/data/jobs/${CASE}

all: cmp

test:
ifeq ($(INDIR), 1)
	@echo "Test in directory: model-${CASE}-${MODELNAME} ..."
	rm -f model-${CASE}-${MODELNAME}/${MODELNAME}.*
	${RESTART_TEST} --output-dir=model-${CASE}-${MODELNAME}
else
	${RUN_TEST}
endif

job:
	# run jobs on server
	${RUN_TEST} > screen-${JOBNAME}.log &
	cp ${CASE} ${JOBNAME}.cfg

auto:
	${MAKE} CASE=test-big.cfg OMP=4
	${MAKE} CASE=test-topo.cfg OMP=4
	${MAKE} CASE=test-model.cfg OMP=4

set:
	# run test, store test output to old/
	${RUN_TEST}
	${MAKE} store

detect-orig:
	$(if $(wildcard ${ORIG}),,$(error Error: Original results directory '${ORIG}' doesn't exist. Please run 'make set' first.))

cmp: detect-orig
	${RUN_TEST}
	${NSYSSUM} > /dev/null
	${VTKFLAG}
	$(PYTHON) ./compare.py ${ORIG}/${MODELNAME} ${MODELNAME} ${FRAME}
	cp ${MODELNAME}.info ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.info
	-cp ${MODELNAME}.manifest ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.manifest

restart: detect-orig
	${RESTART_TEST}
	${NSYSSUM} > /dev/null
	${VTKFLAG}
	$(PYTHON) ./compare.py ${ORIG}/${MODELNAME} ${MODELNAME} ${FRAME}
	cp ${MODELNAME}.info ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.info
	-cp ${MODELNAME}.manifest ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.manifest

# restart reproducibility test
FRC_ORIG = orig-frc-${CASE}
RESTART_FRAME := $(or $(shell awk -F '=' '/^[ \t]*restarting_from_frame[ \t]*=/ {sub(/$(HASH).*/, "", $$2); gsub(/[ \t]/, "", $$2); print $$2}' $(CASE)),2)
fresh-restart-cmp:
	rm -f ${FRC_ORIG}/${MODELNAME}.* ${MODELNAME}.*
	${RESTART_TEST} --output-dir=${FRC_ORIG} --sim.is_restarting=no
	${MAKE} restart ORIG=${FRC_ORIG} ARGS='${ARGS} --sim.is_restarting=yes --sim.restarting_from_modelname=${FRC_ORIG}/${MODELNAME} --sim.restarting_from_frame=${RESTART_FRAME}'

store:
	rm -rf ${ORIG}
	mkdir -p ${ORIG}
	mv ${MODELNAME}.* ${ORIG}
	cp ../snapshot.diff ${ORIG}

setjob:
	# st job to compare
	rm -rf orig-job
	ln -s ~/data/jobs/${CASE} orig-job

cmpjob:
	$(PYTHON) ./compare.py orig-job/${MODELNAME} ${CURR}/${MODELNAME} ${FRAME}

vtk:
	$(PYTHON) ../2vtk.py -m  ${MODELNAME}

.PHONY: all set cmp store test job fresh-restart-cmp
