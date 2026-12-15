# Compaction flow: development notes

This file holds the targets of the `DEV(...)` tags in the code, in `--help` and in `examples/defaults.cfg`.
Each `## <slug>` heading is a citation target: `git grep -n "compaction-flow.md"` lists the sites. Do not rename a slug.
The file exists on the development branch only. It leaves the tree at graduation, before a PR to master.
Each section states what the code does now, why, and the commit or run that holds the full record.

## substep-uncapped

`control.compaction_substep_max` (default 2000). `cf_substep_count` (compaction_flow.cxx) returns the subcycle count.
- `0` = uncapped: `nsub = ceil(dt/(0.9*dt_cf))`, and `dt_cf` never clamps the global dt.
- `> 1` = capped: `compute_dt` keeps `dt <= compaction_substep_max*dt_cf`, and `nsub <= compaction_substep_max`.
- Why the cap: the frozen-solid operator split fails long before such ratios. On the R = 50
  chimney, uncapped took ~42 000 substeps per step at startup and gave NaN at step 10.
- A cap that binds clamps the dt. It costs nothing when it does not bind. `sol_nsub_demand_fmax`
  in the `.compaction` log shows a truncated demand.
- 2000 is provisional: it rests on the R = 50 chimney series only (its modeldb records).
- Evidence: commit "feat: subcycle compaction flow, seed solitary waves, add phi controls".

## dc-budget

`mesh.mmg_dc_max_nelem` (default 0 = 3x the base metric's predicted count). In `compute_metric_field`
(remeshing.cxx), a dc-clamped metric that predicts more elements enlarges all dc targets by one
factor `h_scale`. A `[dc-metric]` line prints the elements per delta_c reached.
`var.mmg_metric_scale` passes `h_scale` to every consumer (metric, R5, R8, size trigger).
- Why: with `mmg_dc_nodes` armed where all of the background is below its delta_c legality, the
  unbudgeted refinement grew the element count 73x.
- A dropped legality target must be visible, so the code prints it.
- Evidence: commit "feat(remesh): refine the mesh to keep delta_c resolved".

## pair-band

The pair owns the free-surface band (`var.is_top_elem`). `control.compaction_yp_pair_top` is retired.
In `evolve_pore_pressure_body` (compaction_flow.cxx), a pinned band element relaxes its solid row toward
the drained datum `P_y0 = max(0, (1-phi)*(ref_pressure_e - pf_pin))`, not toward 0.
- Why the band: with the band outside the pair, its leak rate was 0 one element edge from the
  interior's `r_b = K*dt/((1-phi)*zeta) ~ 0.36` per step. This gave a +1.755e5 Pa
  `P_t - ref_pressure_e` offset and a dilational blister at 9x the local lithostat. The blister
  ended a 216-kyr run.
- Why the datum: a zero datum pulls the band's total pressure to `pf_pin`. The band then stops
  supporting its own overburden and creeps down.
- Evidence: commits "feat: the pair owns the free-surface band; single-source delta_c" and
  "refactor: retire drain, hyperdiffusion, sponge, pair_top, coeff_smooth".

## melt-freeze-tau

- Why: a 1-Myr run with one tau for both directions detonated. Risen melt piled up under the
  solidus. A shorter freezing time fixed it.
- Evidence: commit "feat(melt): rock melting through the two-phase conversion source".

## phi-min-clip

`mat.porosity_min`, the lower porosity clamp of transport (`update_porosity`; the div(q) clip in
`compute_divq`; the facet limiter in `compute_divq_facet`).
- Above 0 it is not a positivity guard. Production cfgs use 0.005-0.015 against backgrounds of
  0.01-0.03, so the clamp and its one-sided clip can create melt at the floor.
- The `.compaction` columns `led_clip` and `led_clamped` measure that melt.
- Open: the clip ledger was null on c1c2-smoke. Chimney-class runs are not checked.
- Evidence: commit "feat: subcycle compaction flow, seed solitary waves, add phi controls".

## c1-mass-dump

`mat.has_bulk_yield`, the bulk-yield branch of `evolve_pore_pressure_body` (compaction_flow.cxx). The code
weakens the compaction resistance (Bingham overstress, Keller et al. 2013). It does not move the
clipped residual into porosity.
- The first C1 attempt hard-projected P_e onto the yield surface. It sent the clipped residual to
  porosity, with an in-step pf suction `-dphi_pl/S_f`. It detonated in ~500 yr (NaN, vmax ~ 1e150).
- Mechanism: the suction injects the residual through the amplifier `1/S_f`. This makes a
  grid-scale pf/P_t shock in each substep. The explicit diffusion term turns it into a
  supercritical 2-cycle.
- No published code puts the residual into pf. Keller et al. (2013) and Yarushina-Podladchikov
  modify the viscosity.
- Do not quote the old gain numbers ("~40x", "loop gain ~50"). They used the storage
  `phi*beta_f + (1-phi)/K`. The pair now uses `S_f = phi*beta_f` (`hydraulic_inverse_biot_modulus`
  at alpha = 1), which is smaller, so the gain is larger.
- Evidence: commit "feat: add bulk yield, decompaction weakening and dilatancy to the pair";
  analysis/examples/37 (`37_cf_c1_bulk_yield_accept.py`).

## pair-writeback-relax

The pair writes the new intrinsic solid pressure `P_s = pf + P_e/(1-phi)` back into the stress
diagonals (`evolve_pore_pressure_body`, compaction_flow.cxx). The writeback is not under-relaxed.
- Under-relaxing it (w_tr = 0.95, 0.9, 0.8) changed the accumulator's growth exponent by <= 10 %
  in both estimator windows. w_tr = 0.8 died earlier. The instability does not run through the
  writeback amplitude. Sweep: modeldb `r3-accumulator-spike`.
- An explicit sigma_c-style damping on pair elements at production dt was 7.5x worse at
  r_zeta = 1e3. A force proportional to velocity, of order zeta, violates its own explicit
  stability bound, which shrinks as 1/zeta.
- The cure that shipped: momentum is integrated in the solid velocity `vel_s` (always on; see
  retired `control.compaction_solid_vel_state`).
- Evidence: commit "fix: P_s residual, P_c growth monitor, |drho| sigmoid, fixed-stress CFL".

## maxwell-trace-anchor

`compute_compaction` (compaction_flow.cxx) sets `ps_from_ref = !control.compaction_yp_pair`. Off the pair (the
relaxation path), P_s is the reference lithostat `ref_pressure_e`, not the stress trace.
`validate_parameters` (input.cxx) allows the relaxation path only with `rheology_type = viscous`.
Maxwell and elasto-visco-plastic need the pair, which reads the trace.
- Why: the incremental maxwell mean stress, read as P_s, closes two loops. The fast loop is
  divq -> eigenstrain*K -> P_s -> pf -> divq; only a global-dt limit bounded it, at a large dt cost.
  The slow loop is wave imprints -> standing P_s holes -> melt traps.
- Relaxing the elastic memory instead (maxwell `bulk_relax`) removed the pf anchor and stalled
  the magmon. With the reference anchor, the De -> 0 recovery gate passed at 0.18 %.
- The raw non-pair trace read no longer exists (`control.compaction_ps_from_ref` is retired). Its dt limit
  survives only as the column `dt_pe_retired` (always DBL_MAX) in the `compute_dt` debug dump.
- Evidence: commit "feat: read P_s from the lithostat for every compaction-flow rheology";
  analysis/examples/37 (`37_maxwell_wake_stress_memory.py`).

## anderson-depth

`CF_AA_DEPTH = 10` and `CF_AA_DROP = 1e-10` (compaction_flow.hpp), used by `cf_anderson_sweeps`
under `control.compaction_pressure_solver = anderson`.
- The prototype rebuilt the operator from saved frames (analysis/examples/289).
- Depth 10: 21-22 iterations on three c22 frames (depth 8: 24-25; depth 20: 20-22), and 42 on
  the stiffest rm-evp-f0 frame (depth 20: 30).
- A drop ratio from 1e-12 to 1e-8 changed the prototype's counts by <= 10 %.
- Provisional: four saved frames only.
- Evidence: commit "feat: add the Anderson-accelerated pf solver for compaction flow".

## rock-freeze-subsolidus

Consolidation rules in `cf_rock_melt_rate` (melting.cxx), under `fluid_source.has_freezing`:
- Melt freezes only in subsolidus rock (fertile F = 0) and below the melt's own solidus
  (`mat.rock_melt_freeze_dT` under the dry Katz solidus).
- It freezes down to `fluid_source.melt_porosity_floor`, not to zero and not to `mat.porosity_min`.
Why each rule:
- Freezing above the solidus turned melt in transit into enriched markers. They raised the target,
  re-melted and froze again: an enrichment runaway (phi 0.29 at 212 kyr; phi_eq 0.10 -> 0.27 at a
  constant 1500 K).
- Freezing to zero: a lid drained to k = 0 admits no melt. The last element below it filled until
  it broke (99 kyr).
- `porosity_min` as the freezing floor made the base row an unlimited melt reservoir (19 kyr).
- Evidence: commit "feat(melt): rock melting through the two-phase conversion source".

## coeff-smooth

`compute_darcy_flux` (compaction_flow.cxx) evaluates `k(phi)` and `S_f(phi)` at the raw transported
`porosity`. `control.compaction_coeff_smooth` is retired.
- The retired option evaluated them on an NMD-smoothed copy of phi, to remove the checkerboard's
  "generator".
- Without it the phi field is smoother: edge-neighbour correlation 0.9225 -> 0.9316 on the pair gate
  case. Every arm completed, the six EVP + pair arms included. It cost 8-15 % wall time.
- Evidence: commit "refactor(compaction): retire drain, hyperdiffusion, sponge, pair_top".

## dc-trigger-holdoff

`mesh.mmg_size_trigger_holdoff_yr` (default 3000 yr). `trigger_held_off` (remeshing.cxx) blocks a
metric-size or melt-change trigger for `max(5 quality-check intervals, holdoff)` after any remesh.
- Each remesh leaves an SPR force-dipole transient that heals in ~3 kyr (compaction-flow remesh-crossing smoke).
- A 400-kyr acceptance run with a shorter holdoff destabilized. The fire interval fell from 1.2 to
  0.4 kyr, because refinement caused faster erosion and so more refinement. The velocity grew
  6 orders of magnitude at t = 284.7 kyr.
- So the default sits at the healing time. Do not set it below the healing time of your setup.
- Evidence: commit "feat(remesh): refine the mesh to keep delta_c resolved".

## dt-collapse-guard

`control.dt_collapse_factor` (default 1e25). `compute_dt` (geometry.cxx) calls `die_dt_collapse`
when `dt_elastic` falls this factor below the previous output interval's minimum. It acts only on
quasi-static runs with `strain_inert > 0` and without global velocity scaling.
- The pseudo-mass follows the global vmax, so one local slip lightens every element and dt dips.
- Run `cf-mor-fy-pm40-wz0-rift-coh`, restarted from 630.615 kyr: remesh #39 makes a
  cohesion-softening shear zone the smallest elements. It slips ~65 m; dt dips 1e18-1e20x, then
  recovers. Factors 1e11..1e18 stop it (exit 50); 1e20 and above pass, and 1e25 reaches 645 kyr.
- Not the cause there: NMD off, the tension-cutoff mask, each remesh correction off, NN stress and
  pf, the EVP admissibility fix. Each still stopped at 1e10.
- The reference is the previous interval's minimum, so the outcome depends on the frame interval.
- The runaway the guard was made for (`rm-evp-f0-aavisc-nopw`, NaN at 667.7 kyr) still trips at
  1e25, 15430 steps before the NaN.
- Limit: a larger factor cannot tell a slip that ends from a runaway. It only trips later.
- Provisional: 1e25 rests on that one run set. Evidence: commit "fix: raise the dt_collapse_factor
  default to 1e25".

## bulk-yield-band-chatter

`mat.has_bulk_yield` with `mat.pore_collapse_yield` > 0. At startup (dynearthsol.cxx) the code prints
`Lambda_Y = Y_c/(|drho|*g*delta_c)` and warns when `Lambda_Y < 1`.
- Why: the band's drained datum `P_y0` is of order Y_c at Lambda_Y ~ 1. With Y_c far below the
  tensile datum `pe_lo = (1-phi)(tau_II - sigma_T)`, the two clamp branches cover all values. The
  clamp fires on every band element in every substep, and the datum switches between Y_c and pe_lo.
- An EVP channeling demo cfg (since removed) at Lambda_Y = 0.027: corr(P_e, P_y0) = -0.134 (against +0.749 at Y_c = 0); each
  switch gave a ~7.7x pressure kick.
- The band kept its overburden support. The symptom was chatter: an 8x rougher free surface (z std
  0.181 m against 0.022 m) and ~2x the near-surface porosity roughness.
- Cure: `pore_collapse_yield = 0`, or a value above `|drho|*g*delta_c`.
- Evidence: commit "feat: let the Y&P pair own the free-surface band, control.compaction_yp_pair_top".

## lateral-seed-piston

`ic.porosity_blob_perturb` (`initial_porosity_blob`, ic.cxx): a lateral seed on the 1-D melt column
(`ic.porosity_blob_1d_column`). It multiplies the column's anomaly by `1 + eps*S(x)`.
- Why: a horizontally uniform column forces the coherent domain-wide piston mode most strongly.
  Three arms of the first V6 attempt logged 20-52 velocity excursions above 1 m/s (peak 1e150).
  The same operating point with a localized seed stayed at 1e-7 m/s.
- Open: the seed has zero domain mean, so it does not remove the k = 0 forcing. That its k > 0
  content outgrows the piston mode is not verified.
- Evidence: commit "feat(ic): lateral porosity seed for the 1-D column; dc_h_melt column".

## retired-options

| Key | Passes | Reason |
|---|---|---|
| (no key) NMD pair-write skip | - | pair elements take the `NMD_stress` mean write (geometry.cxx). Safe because `vel_s` is the state: with the mixture as the state, the writes detonated the EVP + pair smoke at ~8 kyr. Commit "feat(compaction): exact sweep restore, hoisted solid row, pair NMD write" |

Default flips and renames (the `Migration (DEV, ...)` lines; each becomes a CHANGELOG entry):

| Option | Change | Where stated |
|---|---|---|
| `control.porosity_evolution_option` | compaction flow was 2, is 3; 2 with `permeability_evolution_option = 3` stops the run | input.cxx `validate_parameters`, defaults.cfg |
| renamed fluid keys (`melt_rho`, `hydraulic_perm`, `permeability_exponent`, `percolation_threshold`, `fluid_visc`, `fluid_bulk_modulus`, `fluid_heat_capacity`) | exit 11 with the successor; old defaults (basaltic melt) differ from the new ones (water) | defaults.cfg |
| `control.has_rock_melting` | removed: `fluid_source.melting_law = katz`; `mattype_partial_melting_mantle` -> `mattype_meltable` | `--help` `fluid_source.melting_law` |
| `control.compaction_substep_max` | default 0 -> 2000 | `--help` |
| `control.compaction_pt_relax` | default 0.7 -> 1 | `--help` |
| `control.nmd_stab_modulus` | default 0 -> 0.01; 0 reproduces earlier runs | `--help` |
| `control.dt_collapse_factor` | default 1e10 -> 1e25 | `--help`, defaults.cfg |
| `control.compaction_cavitation_nmd_exclude` | dry tension-cutoff elements now leave the NMD average too | defaults.cfg |
| `mat.rheology_type = viscous` | under compaction flow the Maxwell update from 2026-12-05; the explicit `2*eta*edot` update again from 2026-12-22, Maxwell with `control.compaction_viscous_as_maxwell = yes` | `--help`, defaults.cfg |
| `mat.visc_cut` | the branch applied 1e15 in every run; default now 0 | `--help`, defaults.cfg |
| `ic.temperature_option = 104` | was option 4 | `--help` |
| `bc.has_bottom_temperature_bc` | remeshing options 1/13 reset a zero-flux base to the bottom temperature (master's rule) | `--help`, defaults.cfg |
| `bc.hold_base_temperature` | `vbc_z0 = 1` or 3 with Winkler off held the base this way | `--help`, defaults.cfg |

## open-limits

Each line: the limit, where it lives, and whether it was checked against the code.

- Biot alpha must be 1: `validate_parameters` (input.cxx) refuses `mat.biot_coeff != 1`. The pair's
  closed form, the conjugate exchange (1/K), the yield shift and the Skempton seed (ic.cxx) assume
  alpha = 1. Work left: thread alpha through them; gate with Terzaghi and Skempton. Checked.
- The effective-stress yield shift `sigma' = sigma + pf` (`update_stress`, rheology.cxx) acts on
  every connected element of a plastic run, the pf-pinned band included. Those rows yield at
  cohesion below ~150 kPa. Whether the band should be shifted is undecided. Code checked; the
  150 kPa number is not re-measured.
- Surface extrusion without `control.compaction_facet_gate` uses the vertical nodal flux `q_z`
  (`update_porosity`, flat-surface approximation), not the outward-normal flux. With the gate it
  uses the gated top-facet flux. Checked.
- The compressibility term: `cf_scale_porosity_by_volume` keeps the liquid volume `phi*V`, but the
  pair also changes the liquid volume by `-phi*beta_f*dpf/dt`. No arm carries it. It matters under
  fast undrained loading. Adding it breaks the exact liquid-volume ledger. Checked (term absent).
- The lumped projection of psi to nodes (`compute_darcy_flux`, step 1b) is an unweighted support
  mean: not linearly consistent, a zeroth-order gradient error (18-19 % on DES meshes, not
  re-measured). The lithostat centering limits it to the residual. A consistent projection
  (volume-weighted L2 or patch least squares) behind a flag is not written. Code checked.
- The P_c clamp (`compute_compaction`, `control.compaction_pc_limit_ratio`) binds up to 100 % of the mesh in one
  Tier-1 verification run but is inert in the 15 manuscript arms. No `pc_ratio` sensitivity
  arm exists. Clamp checked in code; the binding fractions are unverified.
- No insensitivity harness shows that pair-mode results do not depend on the numerical knobs
  (subcycle cap, sweeps, CFL factor). Unverified (no such harness found in `benchmarks-cores/`).
- The element-composition cache (`material_changed`, the main loop) is refreshed every step,
  because the Katz depletion of compaction flow moves markers every step. Master refreshes it only at
  a mesh check or a deposit. A gate to the features that move markers per step is not written.
  Code checked; the cost of the per-step refresh is not measured.

## refuted-mechanisms

Mechanisms that measurement refuted as the driver of the pair-mode instability. Do not re-propose.
Source: review run 5 (F-numbers are its measurements).

| Claim | Verdict |
|---|---|
| The `copysign` dead-zone damping (`apply_damping`, fields.cxx) drives it | refuted: smooth damping gave +4.053 /kyr; removing the gate changed it by 3 % (F6) |
| Mesh coordinates are the missing state of the step Jacobian | refuted: the map has no derivative in that direction (F5) |
| Pair mode has no pf diffusion | contradicted: 100x lower k cut the growth 4.2x; 100x higher killed the run (F7) |
| `res_pe_fmax = 0` is a dead detector | refuted: it is the melt-heat Peclet number and is 0 there (F4) |
| The `force_residual` bug causes a spurious PT early exit | refuted: the PT loop converges; only the instrument is blind (F2) |
