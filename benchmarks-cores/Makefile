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
#   CASE    Config file to use          (default: test-cf-visco.cfg)
#   FRAME   Output frame to compare     (default: 4)
#   OMP     OMP_NUM_THREADS             (default: 6; stored references record the
#           thread count -- regenerate references at the SAME count you compare with)
#   NDIMS   2 or 3 — picks dynearthsol2d / dynearthsol3d  (default: 2)
#   PYTHON  Python interpreter for compare.py / 2vtk.py    (default: python3)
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
#   restart-cmp       The same check on the output a 'make cmp' of CASE just left here, so the
#                     fresh run is not repeated (CASE must start fresh).
#   store             Move current output into orig-<CASE>/ (called by 'set').
#   pins              Which build made each pin, from the .manifest in every orig-<CASE>/
#                     (rev, vs-HEAD, state_time, threads, end_time); PIN=<substring> filters.
#                     Read it BEFORE re-pinning a drifted case: a pin from a commit that is
#                     not in HEAD's history is what a drift has to be classified against.
#   cf-t0            Compaction flow T0 regression gate: flag-off bit-identity, compaction flow
#                     snapshot, background-flux invariant, restart determinism.
#                     Run before every commit touching compaction_flow/rheology/fields.
#   cf-t1            Stage-1 gate: pair solitary-wave speed vs the YPC15
#                     finite-phi0 law (compaction-flow-tests/cf_magmon_speed_check.py).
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
PYTHON := python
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
             ORIG CURR KERNEL PYTHON PIN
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
DIR = model-${CASE}-${MODELNAME}-${NUM}

all: cmp

test:
ifeq ($(INDIR), 1)
	@echo "Test in directory: ${DIR} ..."
	mkdir -p ${DIR}
	cp $(CURDIR)/${EXE} ${DIR}/
	cp $(CURDIR)/${CASE} ${DIR}/
	@if [ -f "$(CURDIR)/../snapshot.diff" ]; then cp "$(CURDIR)/../snapshot.diff" ${DIR}/; fi
	cd ${DIR} && \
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
	${PYTHON} ./compare.py ${ORIG}/${MODELNAME} ${MODELNAME} ${FRAME}
	cp ${MODELNAME}.info ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.info
	-cp ${MODELNAME}.manifest ${MODELNAME}.${GITID}.${CASENAME}.${OMP}.manifest

restart: detect-orig
	${RESTART_TEST}
	${NSYSSUM} > /dev/null
	${VTKFLAG}
	${PYTHON} ./compare.py ${ORIG}/${MODELNAME} ${MODELNAME} ${FRAME}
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

# The same check on the output 'make cmp CASE=<same>' just left here (cmp's .info copy names the case):
# it moves to orig-<FRC_CASE>/ and the restart from its checkpoint is compared there, with no second
# fresh run. Valid only when CASE starts fresh, which is what the fresh run of fresh-restart-cmp forces.
CMP_INFO = $(wildcard ${MODELNAME}.*.${CASENAME}.${OMP}.info)
restart-cmp:
	$(if $(strip $(IS_RESTART_EXISTS)),,$(error Error: 'sim.is_restarting' does not exist in ${CASE}...))
	$(if $(strip $(RESTART_FRAME)),,$(error Error: 'sim.restarting_from_frame' is not set in ${CASE}...))
	$(if $(strip $(MODELNAME_EXISTS)),,$(error Error: 'sim.restarting_from_modelname' does not exist in ${CASE}...))
	$(if $(filter yes,$(IS_RESTARTING)),$(error Error: restart-cmp reuses a fresh run, but ${CASE} has is_restarting = yes; use fresh-restart-cmp))
	$(if $(strip $(CMP_INFO)),,$(error Error: no output of 'make cmp CASE=${CASE}' here; run it first or use fresh-restart-cmp))
	@sed 's|^[[:space:]\#]*is_restarting[[:space:]]*=.*|is_restarting = yes|' ${CASE} > ${FRC_CASE}
	@sed 's|^[[:space:]\#]*restarting_from_modelname[[:space:]]*=.*|restarting_from_modelname = orig-${FRC_CASE}/${MODELNAME}|' ${FRC_CASE} > ${FRC_CASE}.tmp
	@mv ${FRC_CASE}.tmp ${FRC_CASE}
	${MAKE} store CASE=${FRC_CASE}
	${MAKE} CASE=${FRC_CASE}
	rm -f ${FRC_CASE}

# Compaction flow T0 regression gate (run before every commit touching compaction_flow/rheology/fields):
#   1. flag-off bit-identity      (non-compaction-flow cfg must be untouched by compaction flow-gated code)
#   2. Compaction-flow snapshot regression    (solitary-wave family, viscous rheology, tiny; viscous as
#      maxwell, plus a run to the end of the explicit viscous update, the switch's default)
#   3. background-flux invariant  (uniform-phi0 column carries the analytic q0 to ~7 digits (legacy; ~4.4 digits with the solid-velocity state))
#   4. restart determinism        (the case run -> checkpoint -> restart -> bit-identical)
#   5. coverage pins (run-3 Stage 0): the pair kitchen sink
#      (bulk_yield + decompaction) -- the knobs the Tier-1/2 remediation
#      changed with zero gate coverage. Field-compare pins also freeze dt/nsub implicitly
#      (a dt_compaction change shifts the substep sizes and the fields drift).
#   6. Skempton undrained response (cf-skem below)
#   7. Reservoir base inflow (test-cf-basefeed-tiny): the ONLY case with
#      fix_bottom_porosity = yes. That branch evaluates the permeability law on its own
#      line, so before this case a change to it passed the whole gate unseen.
#   8. Cavitation floor (test-cf-cavit-tiny, -cavit-relax-tiny): kitchen sink + mat.cavitation with
#      the floor set above the shallow pf so the clamp/void/writeback path fires; its
#      restart check proves the 'vapour porosity' state is checkpointed. cavit-relax-tiny
#      runs the same floor on the relaxation (non-pair, viscous) row.
#      test-cf-cavit-n2-tiny = a pulled-apart cavit-tiny with a tension cutoff below the MC apex: the cutoff
#      fires beside dilation voids, and control.compaction_cavitation_nmd_exclude (N2) keeps the voided elements out of
#      the NMD averaging; pinned + restart determinism; compaction-flow-tests/cf_nmd_void_check.py: its voids open, tensile
#      returns (deformation type 3) sit beside them, and frame 2 differs from a switch-off twin run here
#      (the case with the switch sed'ed off).
#      test-cf-cavit-n2-dry-tiny = the same with a cold top and Katz freezing: the top freezes below
#      porosity_min, so dry void-free cutoff elements leave NMD by N2's dry rule alone; pinned + restart
#      determinism; compaction-flow-tests/cf_nmd_void_check.py --dry asserts that they exist.
#   9. Surface extrusion (test-cf-extrude-tiny): visco-tiny + bc.surface_extrusion --
#      erupted melt becomes a surface deposit (node uplift, edvacc_extr, extrusive markers);
#      its restart check covers the 'dv surface extr' checkpoint.
#  10. Extrusion HEAT + SPREADING (test-cf-extrude-therm-tiny): the same case with
#      mat.extrusion_latent_heat, mat.extrusion_temperature and mat.extrusion_spread armed --
#      the parent case pins the inert defaults of all three, so both branches are covered.
#      Energy closure is checked by analysis/examples/167 against a disarmed twin; the
#      spreading operator's volume conservation by analysis/examples/168; the gather's
#      normalization by analysis/examples/172. Its restart check covers the temperature
#      field resuming under armed heat terms, and compaction-flow-tests/cf_extr_restart_check.py covers the three
#      checkpointed LEDGER scalars, which compare.py cannot see: they are accumulators with no
#      feedback into any field, so losing their restart read leaves every field bit-exact.
#  11. Extrusion into a DIFFERENT material (test-cf-extrude-2mat-tiny): num_materials = 2 with
#      the extrusive material given its own rho0 and heat_capacity. Every other case has
#      mattype_extrusive == the host, which made the deposit's cp and the host's cp equal and
#      hid a real mismatch (deposit mass x host specific heat) until 2026-09-07. Here they
#      differ by 50 %, so the ledger coefficient separates 1.375 from 1.250; it is also the
#      only case that seeds markers of a distinct extrusive material. Figure: examples/171.
#  12. Advection-only melt-borne transport (test-cf-advonly-tiny): visco-tiny with
#      has_thermal_diffusion = no and a 273 K surface. Melt-borne transport became
#      unconditional under porosity_evolution_option = 3, so with conduction off update_temperature runs
#      the advection term ALONE -- and nothing else in the repo reaches that mode, because every
#      other compaction-flow case either has conduction on or is isothermal (q.grad T = 0, measured 4.5e-13 K).
#      Measured here: 0.624 K of pure advective transport over frames 1-4 on 1570 of 1636 nodes.
#  13. Linear-geotherm IC (test-linear-geotherm-tiny): test-rect-tiny with
#      ic.temperature_option = 104 and nothing else changed, so it isolates the IC. Gated
#      ANALYTICALLY, not just by a pin: a linear profile is the exact steady state of 1-D
#      conduction between two Dirichlet ends, and option 104 writes no radiogenic source, so the
#      closed form must hold at frame 0 and each node must keep its temperature afterwards.
#      The cfg pins the base (bc.has_bottom_temperature_bc = yes): a free base is zero-flux and
#      conducts away from the profile.
#      Measured: IC error 0.0 (bit-exact on the closed form, both anchors exact), node-wise drift
#      5.5e-12 relative over 4 steps. The instrument matters -- comparing the last frame at each
#      node's CURRENT position measures the 0.35 m of Lagrangian node motion instead, and reads
#      7.0e-6. Verified in 3-D off-gate too (4649 nodes: IC 1.7e-16, drift 1.5e-12).
#  14. Free-surface phi pin (test-cf-toppin-tiny): basefeed-tiny with bc.fix_top_porosity = yes.
#      The only case that arms the top pin, so it is the only cover for budget slot [8], the
#      .compaction led_pinned_top column and the bcflag & BOUNDZ1 element selection. It also pins the
#      two-boundary SIGN split that motivated a separate slot: at frame 2 the base pin is a
#      sink (led_pinned_base +2.32e2) while the top pin is a SOURCE (led_pinned_top -2.24e1),
#      refilling a band the upward segregation had drained below phi0.
#  15. Plastic-damage permeability (test-cf-damage-tiny): route-tiny + 1 cm/yr per-side
#      extension, forced remeshes and mat.damage_strain_scale armed with scaled eps_D/tau_h. The only
#      case that arms damage. Compaction-flow-tests/cf_damage_check.py checks D against its growth law, healing, opened
#      sub-threshold elements, Darcy flux where the intact threshold allows none (proof the kernels
#      read D), the base inflow following D (the pin/outflux ratio was 21.6 while it did not), a
#      remesh, and led_clip at round-off; its restart check covers 'damage'.
#      test-cf-damage-ka-tiny adds mat.damage_permeability_factor = 100: the same checks, plus the
#      sub-threshold Darcy flux against the damage-tiny pin (22x; 1x with the factor off).
#  16. Facet gate (test-cf-facet-tiny): route-tiny + control.compaction_facet_gate. Compaction-flow-tests/cf_facet_gate_check.py
#      requires that no sub-threshold element loses melt, that the phi_min clamp never fires and
#      that the ledger closes; on route-tiny's own (flag-off) output the same check fails (the soft
#      trap). Its restart check covers the facet table rebuilt at restart.
#  17. Facet gate + extrusion (test-cf-facet-extrude-tiny): extrude-tiny with the flag, phi_c above
#      the background and a blob erupting through it, so gated top elements flank the vent. The
#      deposit must equal the transport's top outflux to 1e-8, with gated top facets carrying upward
#      raw flux sampled (top_teeth); its flag-off twin misses the identity by ~1e-4. The ledger
#      closes to ~1.9e-8, 50x inside the checker's default tolerance (1e-6).
#  18. Facet gate + damage (test-cf-facet-damage-tiny): damage-tiny + the flag, where damage
#      lowers the gate floor to phi_ce and damaged crust exports. Compaction-flow-tests/cf_damage_check.py as for 15:
#      under the gate the facet rules are conservative in the domain, so led_clip stays 0. Every
#      frame pair is remeshed, so the facet check does not apply; the pin freezes the gate.
#  19. Facet gate positivity limiter (test-cf-facet-limiter-tiny): 18 with porosity_min just below
#      the crust, so the limiter binds. The phi_min clamp nearly never fires (DES_MODE=clamp,
#      DES_CLAMP_TOL 2e-7 of led_total: 6.9e-8 measured, 0.034 m^2, from near-floor elements the
#      smoothed phi row drains; 5.1e-6, 2.53 m^2, on the flag-off twin).
#  20. Facet gate ceiling (test-cf-facet-ceiling-tiny): 16 with a uniform 0.09 mantle under the
#      gated crust and porosity_max 0.0905, so the pond reaches the ceiling by frame 2 on any mesh.
#      DES_MODE=clamp with DES_PHI_MAX, kept in step with the cfg's porosity_max (the initial state
#      is below the ceiling and a later frame gets within 1e-5 of it). The gate's ceiling is the
#      facet rule plus the phi_max clamp, so DES_CLAMP_SIDE=max: the clamp may remove what transport
#      pushes past phi_max (158 m^2 on the Mac mesh), the net led_clamped must not go negative, and
#      no gated element may lose melt. The pin guards the ceiling path.
#  21. Extrusion under erosion (test-cf-extrude-erode-tiny): a sustained source feeds one vent
#      that 10x surface diffusion erodes ~as fast as lava lands (the c22pwsrc0r50v025 condition).
#      compaction-flow-tests/cf_extrude_erode_check.py: deposited markers track the deposit (0.94 of its volume at the
#      initial density, 64 markers; 1.82 at 5 kyr when the extrusive balance booked the gross deposit), the
#      vent does not densify (1.01x; 1.84x at 5 kyr in that defect) and the ledger closes at every frame
#      (worst -2.7e-9; -1.46e-3 with the per-deposit (V-dV)/V dilution). Erosion here takes melt with the
#      solid (booked). Nodal-flux path, no facet gate; 4 kyr, frames every 0.5 kyr; its restart check
#      restarts at 3.5 kyr (frame 7).
#  22. Top-row mean stress (test-top-mean-stress-tiny, no compaction flow): uniform elastic shortening of a
#      free-topped box without gravity. Compaction-flow-tests/top_mean_stress_check.py: the top row carries the interior's
#      sxx (ratio 0.9998); it froze at +0.008 vs -98.2 MPa while correct_surface_element zeroed dv.
#  23. Extruded deposit under rock melting (test-cf-extrude-rockmelt-tiny): the item-11 case with
#      fluid_source.melting_law armed but inert (melt_time_in_yr = 1e12 yr). Gated ANALYTICALLY by
#      compaction-flow-tests/cf_extr_fmelt_check.py: every deposit marker carries mat.rock_melt_solid_depletion exactly
#      (-0.7, not the default), every host marker stays fertile (measured 3.6e-9, tol 1e-6). No pin.
#      The pre-change code seeded the same 18 deposit markers fertile: |D - D_sol| = 0.7.
#      Scope: the seeding plumbing only. The deposit material is neither fertile nor solidified
#      melt here, so its D is never read, and no sediment marker is seeded (the 0.0 of the
#      sediment call is covered by reading, not by this item).
#  24. Rock melting (test-cf-rockmelt-tiny, -L0, -solid): the Katz-equilibrium conversion source
#      through the compaction-flow socket, pinned snapshots + restart determinism (budget slot 9
#      checkpointed).
#  25. Rock phase change vs the porosity clamp (test-cf-rockfreeze-tiny, -rockfreeze-pair-tiny,
#      -rockmelt-ceiling-tiny): the melt is immobile (hydraulic_perm 1e-15), so the clamp must never act.
#      compaction-flow-tests/cf_rock_clamp_check.py: freezing (floor 0) takes phi through porosity_min = 0.005 to ~1e-5 with
#      led_clamped 0, under the viscous mode and under EVP + compaction_yp_pair; melting passes
#      porosity_max = 0.1 and stops at melt_porosity_ceiling = 0.2 (Katz phi_eq ~0.3) without deleting melt;
#      heat_rock == L rho_s led_rock. With fluid_source.has_freezing = no (-rockfreeze-off-tiny) the
#      same column keeps phi 0.03 and led_rock stays 0, and so does mat.rock_melt_freeze_dT = 1200
#      (-rockfreeze-dT-tiny: the melt's own solidus Ts - dT below the coldest node; dT = 0 is the
#      freeze case, an intermediate dT freezes only above the Ts - dT isotherm, analysis/examples/317). The pair
#      arm relies on the default mat.cavitation (on under gravity): without it the suction of melt
#      freezing in the rigid cold frame detonates the pair. It also guards compute_dt's Courant bound on
#      the xReyn-capped K_u mass: DES_CB_TOL = 5 MPa on the deep-half element pressure checkerboard over
#      the frames from 1 kyr (cured <= ~1 MPa on gcc and nvc++; without the bound 1.7, 13.5 and 17 MPa
#      at 1, 1.5 and 2 kyr on gcc, and the FMA GPU build ran away; analysis/examples/333).
#  26. The relaxed pf-diffusion bound (test-cf-kitchen-f4-tiny): kitchen-tiny with
#      control.compaction_cfl_factor = 4 (default 1). Pins the factor and its residual guard on the pair
#      (nsub 40 -> 10 at frame 2); the other pair cases run the default pointwise bound.
#  27. The Anderson pf solver (control.compaction_pressure_solver = anderson): test-cf-aa-tiny = the cavitation
#      kitchen sink with one backward-Euler solve per substep (pinned + restart determinism of the
#      checkpointed dt_compaction halves, at compaction_substep_max = 16 so the restart dt clamp must use the Anderson
#      bound); test-cf-aa-fb-tiny = basefeed-tiny with compaction_aa_maxit = 1, every substep restored (base
#      influx phi_n included) and redone by the Picard path, compared against the basefeed-tiny pin itself;
#      compaction-flow-tests/cf_aa_counters_check.py gates the .compaction Anderson work columns on it (maxit 1 fixes them exactly)
#      and, for converged solves, on test-cf-aa-tiny's fresh run.
#  28. Melt refinement at init and the melt-change trigger (mesh.mmg_remesh_phi_trigger):
#      test-cf-phi-init-on/-off-tiny run one step on the near-surface blob, refined to the melt at t = 0
#      or not; compaction-flow-tests/cf_phi_init_check.py: the refined start holds a fresh start's ICs (T bitwise where x is,
#      no shear stress, melt = the Gaussian IC). test-cf-phi-trigger-tiny pins the trigger path (fires
#      at 3.2 and 7.0 kyr) + restart determinism across the second fire (the checkpointed baseline).
#      test-cf-phi-sealed-tiny pins mesh.mmg_metric_phi_sealed: test-cf-damage-tiny (crust 0.01 < phi_c 0.02 <
#      mantle 0.03, damage on) at coeff 20, where the linear rule never splits -- 55 R9 splits, all crust melt,
#      against 0 with the switch off.
#  35. Restart from every frame, the remesh frames included (test-cf-kitchen-tiny forced to remesh at
#      each quality check, with has_output_during_remeshing): restart_every_frame.py. A step-only
#      array a restart does not read back shows in the frame written before a remesh on the restart
#      step, though every later regular frame stays bit-exact. One thread: the frame's melt-ledger
#      scalars are OpenMP sums in thread-arrival order (Mac libomp, 4 threads: 3 of 26 differ run to run).
#  36. Water loading (test-cf-kitchen-tiny under 1 km of water against item 5's dry run): cf_water_check.py.
#  37. Subcycle cost floor (mesh.mmg_compaction_nsub_target = 1 on test-cf-phi-trigger-tiny against item 28's floor-off
#      run): compaction-flow-tests/cf_nsub_floor_check.py -- completes through the step-0 and trigger remeshes (the floor's D_h is
#      taken before remesh frees var.mat), an [nsub-floor] line per remesh with elements held, a coarser mesh.
#      A uniform water layer adds the same p_w to the solid stress and to pf, so pf shifts by p_w and the
#      compaction pressure, solid velocity and Darcy flux stay (tol 1e-4; measured <= 8e-6). A fluid datum
#      without the water head misses by O(1). ~2 s.
# Prerequisites: 'make set' pins for 1-3 at the current baseline; the invariant check needs
# a python with h5py+numpy (override PYTHON=... locally, e.g. the conda python).
# A drifted case: 'make pins PIN=<case>' names the build that made its pin; classify the drift
# (intended / round-off / unexplained) against that commit, then 'make set CASE=<case>' re-pins.
# cf-t0 runs 2-D cases only: NDIMS=2 on the sub-make's command line reaches every nested make,
# so a 3-D default elsewhere cannot pick dynearthsol3d against the 2-D pins.
cf-t0:
	${MAKE} cf-t0-run NDIMS=2

# The same recipe in parallel groups (cf_t0_par.py): lines that share a case, a model or a folder stay
# in order in one group; CF_T0_JOBS groups run at once, at 1 thread each, and the CF_T0_HEAVY cases
# start first at CF_T0_HEAVY_OMP threads. 16 cores: 12 jobs. Add --self-pin on a host without pins.
CF_T0_JOBS ?= 12
CF_T0_HEAVY := compaction-flow-tests/test-cf-extrude-erode-tiny.cfg compaction-flow-tests/test-cf-phi-trigger-tiny.cfg \
	compaction-flow-tests/test-cf-extrude-tiny.cfg
CF_T0_HEAVY_OMP ?= 4
cf-t0-par:
	${PYTHON} cf_t0_par.py --jobs ${CF_T0_JOBS} --omp 1 --heavy "${CF_T0_HEAVY}" --omp-heavy ${CF_T0_HEAVY_OMP} \
		--python ${PYTHON} --exe ../dynearthsol2d

cf-t0-run:
	${MAKE} cmp CASE=test-rect-tiny.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-linear-geotherm-tiny.cfg
	cd .. && DES_MODEL_PATH=benchmarks-cores/linear-geotherm-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/linear_geotherm_check.py
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-visco-tiny.cfg
	sed -e 's|^compaction_viscous_as_maxwell = yes|compaction_viscous_as_maxwell = no|' \
	    -e 's|^modelname = cf-visco-test|modelname = cf-visco-explicit-test|' \
	    compaction-flow-tests/test-cf-visco-tiny.cfg > compaction-flow-tests/test-cf-visco-explicit-tiny.cfg
	grep -q '^compaction_viscous_as_maxwell = no' compaction-flow-tests/test-cf-visco-explicit-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-cf-visco-explicit-tiny.cfg
	rm -f compaction-flow-tests/test-cf-visco-explicit-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-viscous-limit-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-viscous-limit-capped-tiny.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-noflow.cfg FRAME=2
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-noflow-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_noflow_check.py
	${MAKE} fresh-restart-cmp CASE=../tests/functional/2d-cf-tiny.cfg
	${MAKE} fresh-restart-cmp CASE=../tests/functional/2d-cf-tiny-nmd.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-kitchen-tiny.cfg FRAME=2
	cd .. && OMP_NUM_THREADS=6 DES_EXE=benchmarks-cores/${EXE} DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_water_check.py
	rm -rf cf-water-check
	rm -rf cf-kitchen-remesh-restart
	OMP_NUM_THREADS=1 ${PYTHON} ../tests/functional/restart_every_frame.py ${EXE} compaction-flow-tests/test-cf-kitchen-tiny.cfg \
		cf-kitchen-remesh-restart --timeout 900 --set sim.has_output_during_remeshing=yes \
		--set mesh.min_quality=0.99 --set mesh.quality_check_step_interval=10 \
		--set sim.output_step_interval=10
	rm -rf cf-kitchen-remesh-restart
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-kitchen-f4-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-basefeed-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-toppin-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-cavit-tiny.cfg FRAME=2
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-cavit-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-cavit-relax-tiny.cfg FRAME=2
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-cavit-relax-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-cavit-n2-tiny.cfg FRAME=2
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-cavit-n2-tiny.cfg FRAME=2
	sed -e 's|^compaction_cavitation_nmd_exclude = yes|compaction_cavitation_nmd_exclude = no|' \
	    -e 's|^modelname = cf-cavit-n2-tiny-test|modelname = cf-cavit-n2off-tiny-test|' \
	    compaction-flow-tests/test-cf-cavit-n2-tiny.cfg > compaction-flow-tests/test-cf-cavit-n2off-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-cf-cavit-n2off-tiny.cfg
	rm -f compaction-flow-tests/test-cf-cavit-n2off-tiny.cfg
	${PYTHON} ./compaction-flow-tests/cf_nmd_void_check.py cf-cavit-n2off-tiny-test orig-compaction-flow-tests/test-cf-cavit-n2-tiny-frc.cfg/cf-cavit-n2-tiny-test 2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-cavit-n2-dry-tiny.cfg FRAME=2
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-cavit-n2-dry-tiny.cfg FRAME=2
	${PYTHON} ./compaction-flow-tests/cf_nmd_void_check.py --dry orig-compaction-flow-tests/test-cf-cavit-n2-dry-tiny-frc.cfg/cf-cavit-n2-dry-tiny-test 2
	${MAKE} test CASE=compaction-flow-tests/test-cf-void-fs-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-cf-void-fs-tiny-back.cfg
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-void-fs-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_void_fs_check.py
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-extrude-tiny.cfg
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-extrude-tiny.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-extrude-therm-tiny.cfg FRAME=6
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-extrude-therm-tiny.cfg FRAME=6
	${PYTHON} ./compaction-flow-tests/cf_extr_restart_check.py \
		orig-compaction-flow-tests/test-cf-extrude-therm-tiny-frc.cfg/cf-extrude-therm-test.compaction \
		cf-extrude-therm-test.compaction
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-extrude-2mat-tiny.cfg FRAME=6
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-extrude-erode-tiny.cfg FRAME=8
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-extrude-erode-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_extrude_erode_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-extrude-erode-tiny.cfg FRAME=8
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-advonly-tiny.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-route-tiny.cfg FRAME=2
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-route-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_route_clip_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-route-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-damage-tiny.cfg FRAME=2
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-damage-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_damage_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-damage-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-damage-ka-tiny.cfg FRAME=2
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-damage-ka-tiny-test \
		DES_KA_REF=benchmarks-cores/orig-compaction-flow-tests/test-cf-damage-tiny.cfg/cf-damage-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_damage_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-damage-ka-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-facet-tiny.cfg FRAME=2
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-facet-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_facet_gate_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-facet-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-facet-extrude-tiny.cfg FRAME=120
	cd .. && DES_MODE=extrude DES_PHI_C=0.035 DES_JSON=1 \
		DES_MODEL_PATH=benchmarks-cores/cf-facet-extrude-tiny-test \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_facet_gate_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-facet-extrude-tiny.cfg FRAME=120
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-facet-damage-tiny.cfg FRAME=2
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-facet-damage-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_damage_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-facet-damage-tiny.cfg FRAME=2
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-facet-limiter-tiny.cfg FRAME=2
	cd .. && DES_MODE=clamp DES_CLAMP_TOL=2e-7 DES_MODEL_PATH=benchmarks-cores/cf-facet-limiter-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_facet_gate_check.py
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-facet-ceiling-tiny.cfg FRAME=2
	cd .. && DES_MODE=clamp DES_CLAMP_SIDE=max DES_PHI_MAX=0.0905 DES_MODEL_PATH=benchmarks-cores/cf-facet-ceiling-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_facet_gate_check.py
	${MAKE} cmp CASE=compaction-flow-tests/test-top-mean-stress-tiny.cfg
	cd .. && DES_MODEL_PATH=benchmarks-cores/top-mean-stress-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/top_mean_stress_check.py
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-rockmelt-tiny.cfg
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-rockmelt-tiny.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-rockmelt-tiny-L0.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-rockmelt-solid-tiny.cfg
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-rockmelt-solid-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-cf-extrude-rockmelt-tiny.cfg
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-extrude-rockmelt-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_extr_fmelt_check.py
	${MAKE} test CASE=compaction-flow-tests/test-cf-rockfreeze-tiny.cfg
	cd .. && DES_MODE=freeze DES_MODEL_PATH=benchmarks-cores/cf-rockfreeze-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_rock_clamp_check.py
	${MAKE} test CASE=compaction-flow-tests/test-cf-rockfreeze-pair-tiny.cfg
	cd .. && DES_MODE=freeze DES_CB_TOL=5e6 DES_MODEL_PATH=benchmarks-cores/cf-rockfreeze-pair-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_rock_clamp_check.py
	${MAKE} test CASE=compaction-flow-tests/test-cf-rockfreeze-off-tiny.cfg
	cd .. && DES_MODE=nofreeze DES_MODEL_PATH=benchmarks-cores/cf-rockfreeze-off-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_rock_clamp_check.py
	${MAKE} test CASE=compaction-flow-tests/test-cf-rockfreeze-dT-tiny.cfg
	cd .. && DES_MODE=nofreeze DES_MODEL_PATH=benchmarks-cores/cf-rockfreeze-dT-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_rock_clamp_check.py
	${MAKE} test CASE=compaction-flow-tests/test-cf-rockmelt-ceiling-tiny.cfg
	cd .. && DES_MODE=melt DES_MODEL_PATH=benchmarks-cores/cf-rockmelt-ceiling-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_rock_clamp_check.py
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-aa-tiny.cfg FRAME=2
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-aa-tiny.cfg FRAME=2
	${MAKE} test CASE=compaction-flow-tests/test-cf-aa-fb-tiny.cfg
	${PYTHON} ./compare.py orig-compaction-flow-tests/test-cf-basefeed-tiny.cfg/cf-basefeed-tiny-test cf-aa-fb-tiny-test 2
	${PYTHON} ./compaction-flow-tests/cf_aa_counters_check.py cf-aa-fb-tiny-test.compaction orig-compaction-flow-tests/test-cf-aa-tiny-frc.cfg/cf-aa-tiny-test.compaction
	${MAKE} test CASE=compaction-flow-tests/test-cf-phi-init-on-tiny.cfg
	${MAKE} test CASE=compaction-flow-tests/test-cf-phi-init-off-tiny.cfg
	${PYTHON} ./compaction-flow-tests/cf_phi_init_check.py cf-phi-init-on-test cf-phi-init-off-test compaction-flow-tests/test-cf-phi-init-on-tiny.cfg
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-phi-trigger-tiny.cfg FRAME=7
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-phi-trigger-tiny.cfg FRAME=7
	cd .. && OMP_NUM_THREADS=6 DES_EXE=benchmarks-cores/${EXE} DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_nsub_floor_check.py
	rm -rf cf-nsub-floor-check
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-phi-sealed-tiny.cfg FRAME=2
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-phi-sealed-tiny.cfg FRAME=2
	${MAKE} cf-skem
	@echo "=== cf-t0 gate PASSED ==="

# Facet gate in 3-D (control.compaction_facet_gate): not in cf-t0, which runs 2-D only. Needs dynearthsol3d;
# pin once with 'make set CASE=compaction-flow-tests/test-cf-facet-3d-tiny.cfg NDIMS=3'. The checker must also FAIL on
# the same cfg with the flag off (the soft trap), which is how its teeth were verified. The 3-D
# ledger closed to ~2e-6 with the flag off too, hence the closure tolerance (measured before the top
# elements' led_voladv share was booked; not re-measured).
cf-facet-3d:
	${MAKE} cmp CASE=compaction-flow-tests/test-cf-facet-3d-tiny.cfg NDIMS=3
	cd .. && DES_PHI_C=0.04 DES_CLOSE_TOL=1e-5 DES_MODEL_PATH=benchmarks-cores/cf-facet-3d-tiny-test DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_facet_gate_check.py
	${MAKE} restart-cmp CASE=compaction-flow-tests/test-cf-facet-3d-tiny.cfg NDIMS=3

# Skempton undrained-response check (Tier-2 plan section 2b): B discriminates the three
# pair states in one number -- 0 (conjugate exchange missing), 0.526 (old storage), 0.909
# (correct) -- and before this target NOTHING would have failed if the exchange were
# removed again. Runs the pair arm (~1 min) and gates on its B within 5% of the
# alpha = 1 Gassmann value via benchmarks-cores/compaction-flow-tests/cf_skempton_probe.py (DES_GATE=1).
cf-skem:
	rm -f cf-skem-pair.*
	OMP_NUM_THREADS=6 ${EXE} compaction-flow-tests/cf-skem-pair.cfg
	cd .. && DES_RUN_DIR=benchmarks-cores DES_GATE=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_skempton_probe.py

# Stage-1 regression: the pair solitary-wave SPEED scored against the YPC15 finite-phi0 law,
# the law the seeder plants and the banner prints for pair runs (cf_magmon_speed_pair; run6
# closure-attribution note). Scoring pair arms against 2A+1 is a -13% category error this
# check exists to prevent. The speed leg needs the full validated 12-kyr horizon (~10 min at
# OMP=4; shorter windows bias the fit low -- see the cfg header). Run cf-t0 AND cf-t1
# before any commit touching the rheology branches, the P_s coupling, or the pair rows.
cf-t1:
	${MAKE} test CASE=compaction-flow-tests/test-cf-magmon-pair.cfg
	cd .. && DES_MODEL_PATH=benchmarks-cores/cf-magmon-pair DES_JSON=1 \
		${PYTHON} benchmarks-cores/compaction-flow-tests/cf_magmon_speed_check.py
	@echo "=== cf-t1 (pair magmon vs YPC15 law) PASSED ==="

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
	${PYTHON} ./compare.py orig-job/${MODELNAME} ${CURR}/${MODELNAME} ${FRAME}

vtk:
	${PYTHON} ../2vtk.py -m  ${MODELNAME}

.PHONY: all set cmp store pins test job fresh-restart-cmp restart-cmp cf-t0 cf-t0-run cf-skem cf-facet-3d
