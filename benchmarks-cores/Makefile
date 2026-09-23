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
#   FRAME   Output frame to compare     (default: 4)
#   OMP     OMP_NUM_THREADS             (default: 1)
#   NDIMS   2 or 3 — picks dynearthsol2d / dynearthsol3d  (default: 3)
#   ACC     1 = GPU build via OpenACC   (default: 0)
#   DEBUG   1 = run under valgrind/CUDA memcheck            (default: 0)
#   NSYS    1 = profile with nsys                           (default: 0)
#   VTK     1 = also convert output to VTK after run        (default: 0)
#   INDIR   1 = run in a subdirectory (model-<CASE>-<MODELNAME>) to avoid overwriting output from other runs (default: 0)
#
# Targets
# -------
#   test              Run the simulation without comparing.
#   set               Run and store output as the reference (creates orig-<CASE>/).
#   cmp               Re-run and compare against the stored reference.
#   restart           Resume from an existing checkpoint and compare.
#   fresh-restart-cmp Full determinism check: fresh run → checkpoint → restart → diff.
#                     Requires is_restarting / restarting_from_frame /
#                     restarting_from_modelname to be present in CASE.
#   store             Move current output into orig-<CASE>/ (called by 'set').
#   pins              Which build made each pin, from the .manifest in every orig-<CASE>/
#                     (rev, vs-HEAD, state_time, threads, end_time); PIN=<substring> filters.
#                     Read it BEFORE re-pinning a drifted case: a pin from a commit that is
#                     not in HEAD's history is what a drift has to be classified against.
#   job               Run in the background; copy config with a timestamped name.
#   cmpjob            Compare orig-job/ against ~/data/jobs/<CASE>/ (Form 2 compare).
#   vtk               Convert current output to VTK via 2vtk.py.
#
# Comparison exit codes (from compare.py)
# ----------------------------------------
#   0  No serious differences (bit-exact or round-off only).
#   1  At least one field has relative diff >= 1e-8, or contains NaN/Inf.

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
             ORIG CURR KERNEL PIN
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
RUN_TEST = rm -f ${MODELNAME}.*; OMP_NUM_THREADS=${OMP} ${TFLAG} ${DEBUGFLAG} ${EXE} ${CASE}
RESTART_TEST = OMP_NUM_THREADS=${OMP} ${TFLAG} ${DEBUGFLAG} ${EXE} ${CASE}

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
	mkdir -p model-${CASE}-${MODELNAME}
	cp $(CURDIR)/${EXE} model-${CASE}-${MODELNAME}/
	cp $(CURDIR)/${CASE} model-${CASE}-${MODELNAME}/
	@if [ -f "$(CURDIR)/../snapshot.diff" ]; then cp "$(CURDIR)/../snapshot.diff" model-${CASE}-${MODELNAME}/; fi
	cd model-${CASE}-${MODELNAME} && \
	rm -f ${MODELNAME}.* && \
	OMP_NUM_THREADS=${OMP} ${TFLAG} ${DEBUGFLAG} ./$(notdir ${EXE}) $(notdir ${CASE})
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

pins:
	@./pins.sh ${PIN}

detect-orig:
	$(if $(wildcard ${ORIG}),,$(error Error: Original results directory '${ORIG}' doesn't exist. Please run 'make set' first.))

cmp: detect-orig
	${RUN_TEST}
	${NSYSSUM} > /dev/null
	${VTKFLAG}
	python ./compare.py ${ORIG}/${MODELNAME} ${MODELNAME} ${FRAME}
	cp ${MODELNAME}.info ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.info
	-cp ${MODELNAME}.manifest ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.manifest

restart: detect-orig
	${RESTART_TEST}
	${NSYSSUM} > /dev/null
	${VTKFLAG}
	python ./compare.py ${ORIG}/${MODELNAME} ${MODELNAME} ${FRAME}
	cp ${MODELNAME}.info ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.info
	-cp ${MODELNAME}.manifest ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.manifest

# restart reproducibility test; config file with restart information is needed
IS_RESTART_EXISTS := $(shell grep -i "^[[:space:]\#]*is_restarting[[:space:]]*=" $(CASE))
RESTART_FRAME := $(shell awk -F '=' '/^[[:space:]]*restarting_from_frame/ {gsub(/^[ \t]+|[ \t]+/, "", $$2); print $$2}' $(CASE))
MODELNAME_EXISTS := $(shell grep -i "^[[:space:]\#]*restarting_from_modelname[[:space:]]*=" $(CASE))
FRC_CASE = $(CASE:%.cfg=%-frc.cfg)
fresh-restart-cmp:
	$(if $(strip $(IS_RESTART_EXISTS)),,$(error Error: 'sim.is_restarting' does not exist in ${CASE}...))
	$(if $(strip $(RESTART_FRAME)),,$(error Error: 'sim.restarting_from_frame' is not set in ${CASE}...))
	$(if $(strip $(MODELNAME_EXISTS)),,$(error Error: 'sim.restarting_from_modelname' does not exist in ${CASE}...))
	@sed 's|^[[:space:]\#]*is_restarting[[:space:]]*=.*|is_restarting = no|' ${CASE} > ${FRC_CASE}
	${MAKE} set CASE=${FRC_CASE}
	@sed 's|^[[:space:]\#]*is_restarting[[:space:]]*=.*|is_restarting = yes|' ${CASE} > ${FRC_CASE}
	@sed 's|^[[:space:]\#]*restarting_from_modelname[[:space:]]*=.*|restarting_from_modelname = orig-${FRC_CASE}/${MODELNAME}|' ${FRC_CASE} > ${FRC_CASE}.tmp
	@mv ${FRC_CASE}.tmp ${FRC_CASE}
	${MAKE} CASE=${FRC_CASE}
	rm -f ${FRC_CASE}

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
	python ./compare.py orig-job/${MODELNAME} ${CURR}/${MODELNAME} ${FRAME}

vtk:
	python ../2vtk.py -m  ${MODELNAME}

.PHONY: all set cmp store pins test job fresh-restart-cmp
