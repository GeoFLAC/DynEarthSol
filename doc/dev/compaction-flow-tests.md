# Compaction flow: regression and verification tests

## 1. Purpose

This note records the test gates of compaction-flow melt transport (`control.porosity_evolution_option = 3`).
The gate cases and their check scripts live in `benchmarks-cores/compaction-flow-tests/`; the gates are
targets of `benchmarks-cores/Makefile` (cases run as `CASE=compaction-flow-tests/<case>.cfg`, pins in
`orig-compaction-flow-tests/<case>.cfg/`):

- `cf-t0`: the pre-commit gate. It runs 2-D only. Run it before every commit that touches
  `twophase`, rheology or fields (the Makefile rule). `make cf-t0-par` runs the same recipe in parallel
  groups (`cf_t0_par.py`: lines that share a case, a model or a folder keep their order in one group;
  `CF_T0_JOBS` groups at 1 thread, the `CF_T0_HEAVY` cases first at `CF_T0_HEAVY_OMP` threads); with
  `--self-pin` it pins each case from the binary under test first.
- `cf-t1`: the pair solitary-wave speed against the YPC15 finite-phi0 law (~10 min).
- `cf-skem`: the Skempton undrained response of the pair. `cf-t0` calls it last.
- `cf-facet-3d`: the facet gate in 3-D. It needs `dynearthsol3d`; `cf-t0` does not run it.


The test cfgs and check scripts will leave the tree. This note keeps what each one covered and what it
asserted, so that a later developer can rebuild a gate item from it.

## 2. Check kinds

| Kind | Make target or script | What it asserts |
|---|---|---|
| pin compare | `make cmp CASE=<cfg> FRAME=<n>` | `compare.py orig-<cfg>/<model> <model> <n>` compares one frame against the pin. Fields: T, coordinates, coord0, velocity, Darcy and solid velocity, plastic strain, the first and second invariants of stress, strain and strain rate, `fluid pressure`, `liquid porosity`, `vapour porosity`, `damage`, `rock solid acc`, `vol drift`, `phi_excess_remesh`, viscosity, marker x/z/mattype/time/fmelt (`m_fmelt` = depletion D). A flag-gated field that a frame does not hold reads as zeros. Per field: `max|new-old|/max|old| + std/max|old|`. Exit 1 if that sum is > 1e-8, if it is NaN/Inf, or if a size differs. Status line: BIT-EXACT, round-off (<= 1e-8) or SOMETHING WRONG. Default `FRAME` is 4. |
| restart-cmp | `make restart-cmp CASE=<cfg>` after `make cmp` of the same cfg | The cfg must hold `is_restarting = no`, `restarting_from_frame` and `restarting_from_modelname`. The target moves the fresh output to `orig-<cfg>-frc.cfg/`, restarts from its checkpoint frame and compares with `compare.py`. No second fresh run. |
| fresh-restart-cmp | `make fresh-restart-cmp CASE=<cfg>` | The same, but it makes the fresh run itself (`make set` on a `-frc.cfg` copy). Use it when no `make cmp` of the cfg ran before. |
| restart every frame | `tests/functional/restart_every_frame.py EXE CFG DIR [--set ..]` | A restart from each frame continues byte for byte to every later frame of the fresh run, the frames before and after a remesh included (with `sim.has_output_during_remeshing`). Parts 2-6 check the marker file, exit 22 on a bad checkpoint, `convert_checkpoint.py` and `Dynearthsol.py`. |
| analytic or ledger script | `benchmarks-cores/*_check.py`, `cf_skempton_probe.py` | A closed form, an identity or a conservation ledger, read from the frames and the `.compaction` budget file. No pin. Most scripts set the exit code only with `DES_JSON=1`; `cf-t0` always sets it. |
| run to end | `make test CASE=<cfg>` | The run exits 0 (reaches `max_steps` or `max_time_in_yr`). |

How a pin is made and kept:

- `make set CASE=<cfg> [FRAME=..]` runs the case and `make store` moves `<model>.*` to `orig-<cfg>/`, with
  `../snapshot.diff` (the build writes it) and the run's `.manifest`.
- `make pins [PIN=<substring>]` (`pins.sh`) prints, per pin: the build revision, its relation to HEAD
  (`head`, `ancestor`, `rewritten`, `gone`, `-` for a pre-manifest pin), state time, threads, end time, kernel.
- Rule: when a pinned case drifts, first read `make pins PIN=<case>`. Classify the drift against the commit
  that made the pin: intended, round-off, or unexplained. Re-pin (`make set CASE=<case>`) only an intended
  or round-off drift. A pin from a `rewritten` or `gone` commit cannot tell you which change moved it.
- A pin freezes dt and `nsub` implicitly: a change of `dt_cf` shifts the substeps and the fields drift.

## 3. Gate items

Item numbers are the numbers of the `cf-t0` comment block in the Makefile. "pin" = `make cmp` (bit-exact
or round-off vs the pin). "+R" = also `restart-cmp` on the same frame. F = frame. Up = upstream candidate:
YES when the check holds from physics or an identity, independent of this branch's pins.

### 3.1 Flag-off and solid (no compaction flow)

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 1 | `test-rect-tiny.cfg` | flag-off bit identity: compaction flow-gated code leaves a non-compaction-flow run untouched; at the default `control.nmd_stab_modulus = 0` | pin F4 | bit-exact vs pin | NO |
| 13 | `test-linear-geotherm-tiny.cfg` | `ic.temperature_option = 104` (linear 273 -> 1573 K over 50 km, `bc.has_bottom_temperature_bc = yes`) | pin F4 + `linear_geotherm_check.py` | frame 0: `max|T - T_lin(z)|/(T_bot-T_top) <= 1e-13`; top and bottom anchors exact to 1e-13; last frame: node-wise `max|T_last - T_0|/(T_bot-T_top) <= 1e-10` (measured 5.5e-12); node count unchanged. Compare node-wise, never at current positions (node motion reads 7e-6). | YES |
| 34 | `test-viscous-limit-tiny.cfg`, `test-viscous-limit-capped-tiny.cfg` | `rheology_type = viscous` without compaction flow, the explicit `2*eta*edot` update, at `eta*dt/(rho*h^2)` ~15, held by `dt_viscous`; uncapped and xReyn-capped pseudo-mass | run to end | exit 0 at `max_steps` (without `dt_viscous` the update goes NaN within tens of steps) | YES |
| 22 | `test-top-mean-stress-tiny.cfg` | top-row mean stress under uniform elastic shortening, no gravity (`correct_surface_element`, `volume_old`) | pin F4 + `top_mean_stress_check.py` | last frame: interior `sxx <= -10 MPa` (teeth); `|sxx_top/sxx_int - 1| <= 0.01` (measured 2e-4); side-wall elements out | YES |

### 3.2 Coupling, pair and core transport

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 2 | `test-cf-visco-tiny.cfg` | compaction-flow snapshot: viscous solitary-wave family, relaxation path, `compaction_viscous_as_maxwell = yes`; a copy with it off runs the explicit viscous update to its end | pin F4; run to end | bit-exact vs pin; exit 0 | NO |
| 3 | `test-cf-noflow.cfg` | background flux of a uniform-phi0 column on the lithostat attractor; projection centring, flux coefficients, valve BCs, transport | pin F2 + `cf_noflow_check.py` | the frames of the last 2 kyr of the 6-kyr run, interior = central 50 % in z: `|mean of median(qz)/q0 - 1| <= 1e-4`; largest `(max-min)(qz)/q0 <= 1e-3`; largest `max|qx|/q0 <= 1e-3`; in the last frame `max|phi*J - phi0|/phi0 <= 1e-4` (J = volume/vol_ref). `q0 = hydraulic_perm*phi0^n*drho_eff*g/eta_f`, drho_eff 600. The start-up transient of the spread is long under the Maxwell update and the median swings with a period near 1.9 kyr; `cf_noflow_check.py` gives the numbers behind the window. | YES |
| 4 | `tests/functional/2d-cf-tiny.cfg`, `2d-cf-tiny-nmd.cfg` | restart determinism of the full compaction-flow kernel and the budget checkpoint scalars; -nmd arms `control.nmd_stab_modulus = 5e8`, `nmd_stab_deadband = 0` (vol_drift lagged state) | fresh-restart-cmp | restart bit-exact vs the fresh run (pin-free) | YES |
| 5 | `test-cf-kitchen-tiny.cfg` | pair kitchen sink: EVP + `compaction_yp_pair`, `has_bulk_yield = yes`, `decompaction_weakening = 4`, 200 yr | pin F2 | bit-exact vs pin (a plumbing pin, not a stability statement) | NO |
| 36 | kitchen-tiny under 1 km of water (`bc.has_water_loading = yes`, `control.surf_base_level = 1000`) | water-loading invariance (Terzaghi): the load shifts solid stress and pf by the same `p_w` | `cf_water_check.py` (runs the wet twin) | same step count and mesh as the dry run; `max|pf_wet - pf_dry - p_w|/p_w <= 1e-4`; compaction pressure, solid velocity, Darcy flux: `max|wet-dry|/max|dry| <= 1e-4` (measured <= 8e-6) | YES |
| 35 | kitchen-tiny with `has_output_during_remeshing = yes`, `min_quality = 0.99`, `quality_check_step_interval = 10`, `output_step_interval = 10` | restart from every frame, the remesh frames included | `restart_every_frame.py`, OMP 1, timeout 900 s | every later frame byte-equal after a restart (see section 2) | YES |
| 26 | `test-cf-kitchen-f4-tiny.cfg` | `control.compaction_cfl_factor = 4` and its residual guard on the pair (nsub 40 -> 10 at F2) | pin F2 | bit-exact vs pin | NO |
| 6 | `cf-skem-pair.cfg` (`make cf-skem`) | Skempton undrained response: weightless sealed box, phi 0.20, `hydraulic_perm = [1e-20]`, viscous drain parked (tau_b 25 kyr) | `cf_skempton_probe.py`, `DES_GATE=1` | B = fitted slope `d(pf)/d(P_t)` from the `.probe` series (t > 5 % of the run), `P_t = (1-phi)*P_s + phi*pf`; `|B - 0.909| <= 0.05*0.909` (alpha = 1 Gassmann, `M = 1/(phi*beta_f)`). B = 0 means the conjugate exchange is missing, 0.526 the old storage | YES |
| t1 | `test-cf-magmon-pair.cfg` (`make cf-t1`) | pair solitary-wave speed, A = 3, weakening off | run to end + `cf_magmon_speed_check.py` | xcorr speed of the x-averaged phi(z) on a 5-m grid, fit over [4, 12] kyr; `|c/c_YPC15 - 1| <= 0.07`. Never score a pair arm against `2A+1` (-13 %). Do not shorten the column or the horizon (both bias the fit). | YES |

### 3.3 Boundaries

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 7 | `test-cf-basefeed-tiny.cfg` | `bc.fix_bottom_porosity = yes` (reservoir base inflow; the only case that reaches its permeability line in `compute_darcy_flux`) | pin F2 | bit-exact vs pin | NO |
| 14 | `test-cf-toppin-tiny.cfg` | `bc.fix_top_porosity = yes`: budget slot 8, `led_pinned_top`, the `bcflag & BOUNDZ1` selection; base pin is a sink, top pin a source at F2 | pin F2 | bit-exact vs pin | NO |

### 3.4 Cavitation and void

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 8 | `test-cf-cavit-tiny.cfg` | `mat.cavitation` floor at 20 MPa on the kitchen sink; the `vapour porosity` checkpoint | pin F2 +R | bit-exact vs pin and across restart | NO |
| 8 | `test-cf-cavit-relax-tiny.cfg` | the same floor on the relaxation (non-pair, viscous) row | pin F2 +R | bit-exact vs pin and across restart | NO |
| 8 | `test-cf-cavit-n2-tiny.cfg` + switch-off twin (sed `compaction_cavitation_nmd_exclude = no`) | tension cutoff beside dilation voids; `control.compaction_cavitation_nmd_exclude` (N2) keeps voided elements out of NMD averaging | pin F2 +R, twin run + `cf_nmd_void_check.py` | at F2: >= 10 voided elements; >= 10 tensile returns (deformation type 3), >= 5 of them in or beside a void; `max|stress - stress_twin|/max|stress_twin| > 1e-8` | NO |
| 8 | `test-cf-cavit-n2-dry-tiny.cfg` | N2 dry rule: cold top, Katz freezing below `porosity_min` | pin F2 +R + `cf_nmd_void_check.py --dry` | at F2: >= 10 void-free type-3 elements with phi < 0.005 | NO |
| - | `test-cf-void-fs-tiny.cfg`, then `test-cf-void-fs-tiny-back.cfg` (same-name restart at 16 kyr, walls reversed) | `control.compaction_cavitation_finite_strain`: sealed box stretched to J 1.51, then compressed to J 1.13 | run to end (both legs) + `cf_void_fs_check.py` | every frame, interior: `max|phi*J_own - phi0| <= 1e-12`; `max|vap - (J-1)/J| <= 5e-4` (J = patch-averaged dilation); vap > 0, phi + vap < 1; peak mean J >= 1.4; last mean J <= peak - 0.2; no remesh | YES |

### 3.5 Surface extrusion

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 9 | `test-cf-extrude-tiny.cfg` | `bc.surface_extrusion` on visco-tiny: node uplift, `edvacc_extr`, extrusive markers, the `dv surface extr` checkpoint | pin F4 +R | bit-exact vs pin and across restart | NO |
| 10 | `test-cf-extrude-therm-tiny.cfg` | `mat.extrusion_latent_heat`, `mat.extrusion_temperature`, `mat.extrusion_spread` armed | pin F6 +R + `cf_extr_restart_check.py` | `.compaction` of the restart: `led_extruded`, `led_deposit`, `heat_extruded`, `heat_adv` nonzero in its first row (resumed) and equal to the fresh run's last row to 1e-8; derived identity `heat_melt_bnd = (heat_melt_debit/created)*bnd_vol` within a print-precision budget (RTOL 1e-8 on the input magnitudes) | YES |
| 11 | `test-cf-extrude-2mat-tiny.cfg` | extrusion into a different material (`num_materials = 2`, deposit rho0 and heat_capacity differ by 50 %) | pin F6 | bit-exact vs pin | NO |
| 21 | `test-cf-extrude-erode-tiny.cfg` | extrusion under 10x surface diffusion at one vent; 4 kyr, 48 markers per element, restart at 3.5 kyr | pin F8 +R + `cf_extrude_erode_check.py` | `d led_extruded >= 5e3 m^2`; >= 30 deposited (genesis 2) markers; their count `<= 1.3x` the deposit at the initial marker density; densest top element `<= 1.3x` its frame-0 density; ledger residual `<= 1e-5` of led_total at every frame | YES |
| 23 | `test-cf-extrude-rockmelt-tiny.cfg` | deposit markers under `fluid_source.melting_law` (conversion inert, tau 1e12 yr) | run to end + `cf_extr_fmelt_check.py` | last frame: every deposit marker has `fmelt == mat.rock_melt_solid_depletion` (-0.7) exactly; every host marker `|fmelt| <= 1e-6`; at least one deposit marker | YES |

### 3.6 Phase change

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 24 | `test-cf-rockmelt-tiny.cfg`, `-tiny-L0.cfg`, `-solid-tiny.cfg` | Katz rock melting through the compaction-flow source (budget slot 9); L0 = no latent heat, no depletion; solid = consolidation into `mat.mattype_solidified_melt` markers | pin F4 (+R for rockmelt and solid) | bit-exact vs pin and across restart | NO |
| 25 | `test-cf-rockfreeze-tiny.cfg` | freezing to floor 0 vs the transport clamp (immobile melt, `hydraulic_perm = 1e-15`), viscous | run to end + `cf_rock_clamp_check.py` `freeze` | all modes: `|led_clamped|/melt_total(0) <= 1e-9`; `|heat_rock - L*rho_s*led_rock|/|heat_rock| <= 1e-8`. freeze: `max phi <= 0.1*porosity_min` (0.005) | YES |
| 25 | `test-cf-rockfreeze-pair-tiny.cfg` | the same under EVP + `compaction_yp_pair` (needs the default `mat.cavitation`); `compute_dt`'s Courant bound on the xReyn-capped K_u mass | as above, `DES_CB_TOL=5e6` | freeze checks + deep-half element pressure checkerboard rms `<= 5 MPa` in every frame from 1 kyr | YES |
| 25 | `test-cf-rockfreeze-off-tiny.cfg` (`fluid_source.has_freezing = no`), `test-cf-rockfreeze-dT-tiny.cfg` (`mat.rock_melt_freeze_dT = 1200`) | no freezing | as above, `nofreeze` | `max|phi*J/0.03 - 1| <= 1e-6`; `led_rock == 0` | YES |
| 25 | `test-cf-rockmelt-ceiling-tiny.cfg` | melting past `porosity_max = 0.1` to `melt_porosity_ceiling = 0.2` (phi_eq ~0.3) | as above, `melt` | every element `phi >= 0.1`; `|phi - min(phi_eq, 0.2)|/target <= 1e-3` | YES |

### 3.7 Routed clip, damage and facet gate

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| - | `test-cf-route-tiny.cfg` | routed lower clip, `compaction_facet_gate = no`: sub-threshold crust (phi 0.01 < phi_c 0.02) over a percolating mantle | pin F2 +R + `cf_route_clip_check.py` | last frame: >= 3 elements with phi <= phi_c and raw div q > 0; `|d led_clip| <= 1e-12` of led_total; ledger closure `<= 1e-6` | YES |
| 15 | `test-cf-damage-tiny.cfg` | `mat.damage_strain_scale` (2e-4, healing 100 yr), 1 cm/yr extension, forced remeshes, gate off | pin F2 +R + `cf_damage_check.py` | last frame: 0 <= D <= 1; off the surface `D - (1 - exp(-pls/eps_D)) <= 1e-12`; D = 0 where pls = 0; >= 3 healed below half the bound; >= 3 sub-threshold elements open; >= 3 all-sub-threshold nodes carry flux; `|d led_pinned_base|/|d led_outflux_raw| <= 6`; remeshed after F1; `|d led_clip| <= 1e-12` of led_total. No ledger closure (the forced remeshes move melt) | YES |
| 15 | `test-cf-damage-ka-tiny.cfg` | `mat.damage_permeability_factor = 100` | as above, `DES_KA_REF` = the damage-tiny pin | damage checks + sub-threshold flux `>= 5x` the reference's (measured 22x) | YES |
| 16 | `test-cf-facet-tiny.cfg` | `control.compaction_facet_gate` (default on when phi_c > 0 and phi_min < phi_c) on route-tiny; the facet table rebuilt at restart | pin F2 +R + `cf_facet_gate_check.py` | frame pairs with an unchanged mesh, boundary rows out: no element with `phi <= phi_c - 1e-6` loses `phi*A` (to 1e-14); >= 3 of them border percolating melt; `|d led_clamped| <= 1e-12` of led_total; closure `<= 1e-6`. route-tiny's own output fails this check | YES |
| 17 | `test-cf-facet-extrude-tiny.cfg` | gate + extrusion: phi_c 0.035 above the background, a blob erupts through gated top elements | pin F120 +R + same, `DES_MODE=extrude DES_PHI_C=0.035` | gate checks + `|d led_extruded - d led_outflux| <= 1e-8 * d led_extruded`; `d led_extruded >= 1 m^2`; >= 1 gated top element with upward raw flux | YES |
| 18 | `test-cf-facet-damage-tiny.cfg` | gate + damage: the gate floor drops to phi_ce | pin F2 +R + `cf_damage_check.py` | damage checks (every frame pair remeshes, so the facet check does not apply) | NO |
| 19 | `test-cf-facet-limiter-tiny.cfg` | gate positivity limiter (`porosity_min` just below the crust) | pin F2 + same, `DES_MODE=clamp DES_CLAMP_TOL=2e-7` | `|d led_clamped| <= 2e-7` of led_total (measured 6.9e-8; flag-off twin 5.1e-6) | YES |
| 20 | `test-cf-facet-ceiling-tiny.cfg` | gate ceiling: 0.09 mantle, `porosity_max = 0.0905` | pin F2 + same, `DES_MODE=clamp DES_CLAMP_SIDE=max DES_PHI_MAX=0.0905` | net `d led_clamped >= -1e-12` of led_total; no gated loss; >= 3 border; initial max phi <= 0.0905; a later frame within 1e-5 of it. Keep `DES_PHI_MAX` equal to the cfg's `porosity_max` | YES |
| 3-D | `test-cf-facet-3d-tiny.cfg` (`make cf-facet-3d`, `NDIMS=3`) | facet gate in 3-D on the pair, phi_c 0.04 | pin F4 +R + same, `DES_PHI_C=0.04 DES_CLOSE_TOL=1e-5` | gate checks; closure `<= 1e-5`. The checker computes `phi*A` with triangle areas and asserts 3 nodes per element in the frame-pair loop, so a 3-D frame pair on an unchanged mesh stops at that assertion: make the check NDIMS-aware before you use this target | YES |

### 3.8 Mesh refinement and remesh

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 28 | `test-cf-phi-init-on-tiny.cfg`, `-off-tiny.cfg` | melt refinement at t = 0 (`mesh.mmg_remesh_phi_trigger`): the refined start holds a fresh start's ICs | run to end (both) + `cf_phi_init_check.py` | frame 0: on-leg has more elements; T bitwise equal at bitwise-equal node coordinates (> 50 % of nodes, span > 100 K); off-diagonal stress exactly 0; phi = the Gaussian IC at centroids to 1e-14; strain rate exactly 0 (both legs) | YES |
| 28 | `test-cf-phi-trigger-tiny.cfg` | the melt-change trigger fires at 3.2 and 7.0 kyr; restart from 6 kyr needs the checkpointed baseline | pin F7 +R | bit-exact vs pin and across restart | NO |
| 37 | phi-trigger-tiny with `mesh.mmg_compaction_nsub_target = 1` | subcycle cost floor; its diffusivity is read before `remesh()` frees `var.mat` | `cf_nsub_floor_check.py` (runs the twin) | exit 0; one `[nsub-floor]` line per remesh; >= 1 remesh holds elements; last frame has fewer elements than the floor-off run | YES |
| 28 | `test-cf-phi-sealed-tiny.cfg` | `mesh.mmg_metric_phi_sealed` on damage-tiny at coeff 20 (55 R9 splits vs 0 with the switch off) | pin F2 +R | bit-exact vs pin and across restart | NO |

### 3.9 Solver (Anderson) and thermal

| # | Case cfg | Covers | Check | Assertion and tolerance | Up |
|---|---|---|---|---|---|
| 27 | `test-cf-aa-tiny.cfg` | `control.compaction_pressure_solver = anderson` on the cavitation kitchen sink, `compaction_substep_max = 16`; checkpointed `dt_cf_diff`/`dt_cf_rate` | pin F2 +R | bit-exact vs pin and across restart | NO |
| 27 | `test-cf-aa-fb-tiny.cfg` | `compaction_aa_maxit = 1` on basefeed-tiny: every substep restored and redone by Picard | run to end; `compare.py` vs the basefeed-tiny pin F2; `cf_aa_counters_check.py` | fields equal to the Picard pin (<= 1e-8). `.compaction`, each window: aa-fb: `sol_aa_solves_fcount >= steps`, `sol_aa_iters_mean == 1`, `fallback == solves`, `fb_substeps >= fallback`; aa-tiny: `1 <= iters_mean <= sol_sweeps_fmax`, `fallback <= solves`, and `iters_mean > 1` on some row | NO |
| 12 | `test-cf-advonly-tiny.cfg` | melt-borne heat with `control.has_thermal_diffusion = no`: `update_temperature` assembles the advection term alone | pin F4 | bit-exact vs pin | NO |

## 4. Tests in no target

These cfgs are in the tree but no Makefile target runs them. A static check of every key against
`input.cxx` (the registered options) finds no unknown key in
any of them. They were not run for this note, so value checks in `validate_parameters` are not confirmed.
The judge scripts of the four analytic cases are not in the DES tree; the pass criteria below are from the
cfg headers.

| Cfg | What it would check | Pass criterion (cfg header) |
|---|---|---|
| `test-cf-pf-diffusion.cfg` | pf diffusion from a 2 MPa offset (`ic.pore_pressure_offset`) against the half-space erf solution; relaxation parked (`compaction_viscosity_ratio = 1e7`), `compaction_substep_max = 1` | at 50 m: fitted `D_eff/D` in [1.00, 1.20] and shape residual after the fit `<= 3 %`. The lumped elem-node-elem divergence carries an O(h) positive bias (1.24 at 100 m, 1.13 at 50 m) |
| `test-cf-yield-onset.cfg` | effective-stress Mohr-Coulomb onset, wet (pf 20 MPa) vs dry; friction 15 deg (30 deg makes the uniaxial path parallel to the yield surface) | MC residual at onset `<= 10 %` of q_u for both runs; `Delta p_xx(dry - wet) = (K_p-1)*pf/(1-K_p*r)` within 10 %. The dry run is the same cfg with `pore_pressure_offset = 0` |
| `test-cf-hf-cap.cfg` | hydrofracture cap `pf <= max(P_s, pf_hyd) + ten_max` (yield-onset with a 200 MPa offset) | over all elements, frames >= 1: overshoot `<= 1e-3 * ten_max`, and the `.compaction` cap counter engages at least once |
| `test-cf-thermal-column.cfg` | melt-borne heat transport: the noflow column with a 100 K erf lid, 100 kyr | x-averaged T(z, t) against the 1-D advection-diffusion solution integrated from the run's frame-0 profile |
| `test-cf-visco.cfg` | the 50-kyr viscous solitary wave at 50 m; the Makefile's default `CASE` | none: a pin when `make cmp` runs without `CASE` |
| `test-cf-visco-r100.cfg` | the same family at 100 m, 25 kyr | none (no assertion) |

## 5. CI coupling

`.github/workflows/functional-tests.yml` (2-D job) runs three items from this note:

- `make fresh-restart-cmp NDIMS=2 OMP=2 CASE=../tests/functional/2d-cf-tiny.cfg` in `benchmarks-cores/`.
- `make test NDIMS=2 OMP=2 CASE=compaction-flow-tests/test-cf-noflow.cfg`, then `compaction-flow-tests/cf_noflow_check.py` with `DES_JSON=1`.

`.github/workflows/omp-gcc-matrix.yml` uses `benchmarks-cores/compare.py` on `2d-ep-irregular.cfg`.
`2d-cf-tiny-nmd.cfg` is not in CI.

Before the `benchmarks-cores/` test cfgs leave the tree, move to `tests/functional/`:

1. `test-cf-noflow.cfg` and `cf_noflow_check.py` (CI reads both from `benchmarks-cores/`).
2. A restart-determinism driver for `2d-cf-tiny.cfg` that does not need the Makefile's `fresh-restart-cmp`,
   or keep the Makefile targets `set`, `store`, `fresh-restart-cmp` and `compare.py`.
3. `compare.py`, if `omp-gcc-matrix.yml` keeps its 4-thread compare (it is master's file; the branch adds
   the compaction-flow fields).


## 6. How to add a gate item

1. Write the cfg from the nearest parent case. Change only the switch under test, and say so in the header:
   what the case covers, why no other case reaches it, which check gates it, the measured values.
2. Choose the frame (`FRAME=`) and the checkpoint frame (`restarting_from_frame`). Keep the restart keys in
   the cfg with `is_restarting = no`, so `restart-cmp` can use them.
3. For an analytic or ledger check, write `benchmarks-cores/<name>_check.py`:
   - read `DES_MODEL_PATH` (run from the repo root) and per-check tolerances from `DES_*` variables, with
     the cfg's values as defaults;
   - print one line per check: value, tolerance, ok/FAIL;
   - with `DES_JSON=1`, write `benchmarks-cores/<name>_<model>.json` and exit 0/1;
   - add a teeth check (a minimum count or magnitude), so a run that never reaches the feature fails;
   - make the check fail on the flag-off twin or the pre-fix build at least once, and record that.
4. Add the lines to `cf-t0` in subject order: `make cmp`, the check, then `make restart-cmp`. A check that
   runs its own twin (water, nsub floor) removes its output directory after it.
5. Add the item to the numbered comment block above `cf-t0`, with the measured values.
6. Pin with `make set CASE=<cfg> FRAME=<n>` at `OMP=6` and record the case in this note.
