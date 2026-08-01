# Compaction-flow melting: the conversion socket (`fluid_source.melting_law`)

This note records how solid converts to melt and back in compaction flow
(`control.porosity_evolution_option = 3`). One socket carries every conversion: the
prescribed point source (`fluid_source.gaussian_rate`) and the melting law of
`fluid_source.melting_law = off | katz`. The Katz freezing rules are in `doc/dev/compaction-flow.md`
(`melt-freeze-tau`, `rock-freeze-subsolidus`); this note does not repeat them.

## socket

The socket rate `Gamma_v` [1/s] is the SOLID volume vacated per unit volume and time
(melting > 0, freezing < 0). Every law gives its rate in this convention. The conversion is
two-sided, never one-sided:

- Porosity side (`update_porosity`): `Dphi/Dt += Gamma_v`.
- Fluid row (`evolve_pore_pressure`): `S_f dP_f/dt += Gamma_v (r_rho - 1)`,
  `r_rho = rho0[mattype_ref] / fluid_rho0`. The term sits in the same slot as `-div q`, so
  every pf form (relaxation row, pair fluid row) gets it.
- No solid-row eigenstrain. At `biot_coeff = 1` the pair's `(P_f - pf0)` exchange already
  carries the fluid-row change into `P_t`. An extra `K Gamma_v dt` counts it twice.
- `rho_s` is the reference density `rho0[mattype_ref]`, not the local mixture density.

`mat.porosity_min/max` clamp TRANSPORT only: under a melting law `update_porosity` widens
them to `phi0 + drk`, where the conversion alone takes the element (up to the ceiling, down
to the floor). `phi >= 0` is the one hard floor. The storage sites then floor at
`max(porosity_min, CF_PHI_EPS)` (`cf_storage_phi_floor`).

## point-source

`fluid_source.gaussian_rate` is a test harness for the socket plumbing: a Gaussian ball of peak
rate `Gamma_v`, no thermodynamics, no latent heat.

- The porosity source, the pf source and the `compute_dt` cap all build it through
  `cf_melt_src_setup` (compaction_flow.cxx), so all three see the same field.
- Center `fluid_source.gaussian_{x,y,z}` (domain fractions, z from the BOTTOM), sigma
  `gaussian_radius * zlength`, on for `gaussian_start_in_yr <= time < gaussian_end_in_yr`. The center is Eulerian: a
  stationary heat anomaly, not a material blob. Ledger slot `LED_SOURCE` (`led_source`).
- The pair's fluid row reads it per element: it is smooth by construction, so it does not
  join the NMD-smoothed copy (`pair-reads-smoothed-rate`).

## katz-law

`cf_rock_melt_rate` (melting.cxx). The melt MASS fraction `m_e = phi rho_f / M`
(`M = (1 - phi) rho_s + phi rho_f`) relaxes toward the Katz et al. (2003) equilibrium:

    Gamma_v = (M / rho_s) (F_t - m_e) / tau_m       melting, F_t = min(F_e, ceiling as mass fraction)

- `P` is `ref_pressure_e` in GPa (`max(0, P)`), `T` the nodal mean. Not the stress trace: its
  volumetric part carries an element-scale mode that the force balance never damps (commit
  "fix: rock-melt conventions, clamps, Katz at the lithostat; deposits").
- `F_e` is the marker mean of each marker's own target. Non-meltable markers count 0, so the
  fertile share of `mat.mattype_meltable` enters by itself. With `mat.rock_melt_depletion`,
  marker depletion `D` (`fmelt`) gives `D_x = max(D - m_e, 0)` and
  `F_eff = clip((F - D_x)/(1 - D_x))` for a residue (`D >= 0`), `clip(F (1 - D))` for an
  enriched source (`D < 0`).
- The relaxation acts on the mass fraction, then converts by `M / rho_s` to the vacated solid
  volume. A relaxation of the porosity toward its volume target over-melts the solid by
  `rho_s/rho_f` where the matrix does not take up the expansion.
- Freezing (`fluid_source.has_freezing`): only subsolidus (`F = 0`), below the melt's own solidus
  (`rock_melt_freeze_dT`), down to `melt_porosity_floor`, at `tau_f`. Reasons:
  `doc/dev/compaction-flow.md`, `rock-freeze-subsolidus`.
- `update_rock_melt_depletion` (once per step, after the subcycle): melting adds
  `dphi/(1 - phi) (1 - D)` to each meltable marker's `D`. Freezing with
  `mattype_solidified_melt >= 0` fills `var.rock_solid_acc`; each full marker share becomes a
  marker (genesis 5, seeded by the step for restart determinism; `.compaction mk_solid`). With `-1`
  the melt refreezes into the residue (`D` falls to `rock_melt_solid_depletion`).
- `phi_eq` (frame `rock melt phi_eq`) is a diagnostic: the Katz value without the ceiling.

## pressure


## step-cache

The main loop evaluates the law once per mechanical step, after `update_temperature` and
before the stress update, so viscosity and the thermal-stress increment see the corrected
temperature. `cf_melt_rate` is the ONE dispatcher (katz); the cache and `compute_dt`
both call it.

    rate_e = Gamma_v,raw * (1 - exp(-dt/tau)) * tau/dt       (tau_m if Gamma_v > 0, else tau_f)

The step converts `A (1 - exp(-dt/tau))`, `A = |Gamma_v,raw| tau`: the exact increment of a
frozen rate. `tau <= dt` cannot overshoot; `tau << dt` is the equilibrium limit; `tau > dt` a
kinetic lag. Under katz the true e-fold of `m_e` is `tau M/rho_f`. `update_porosity`
integrates `rate_e` in substep pieces (sum = `rate_e dt` to round-off).
`freeze_time_in_yr <= 0` means `tau_f = tau_m` (`validate_parameters`).

## latent-heat

`apply_rock_melt_latent_heat` (melting.cxx) runs right after the cache, with `var.dt` the
full step:

- Element heat density `dH = -L rho_s rate_e dt` [J/m^3].
- Ledger `.compaction heat_rock == L rho_s led_rock` by construction. `L = 0` runs katz athermal.

## dt-and-substeps

`control.compaction_dphi_frac` sets the cap `cf_dphi_cap = compaction_dphi_frac * ic.porosity_blob_background`
on the porosity change per (sub)step.

- `compute_dt` (geometry.cxx), katz: per element,
  fresh rate, `A = |Gamma_v,raw| tau`. If `A > cap`, `dt_cf_rate <= -tau ln(1 - cap/A)`;
  none when `A <= cap`. A bound on the raw rate would send `dt_cf -> 0` as `tau -> 0`. This
  bound is independent of the additive `|div q| + |src|` cap, so one element can take up to
  `2 cap`.
- Katz keeps the `compute_dt` term as a substep bound: at `tau <~ dt` it shrinks the substeps
  to ~`tau` (see `known-limits`).
- A substep demand past `INT_MAX` stops the run (exit 52), also under a `compaction_substep_max` cap.

## pair-reads-smoothed-rate


## restart-and-remesh

- Frames write `rock melt phi_eq`, `rock melt rate`, `rock melt depletion` (and
  `rock solid acc` under katz with solidified markers). The restart reads the caches back only
  for the frame written before a remesh on its first step; a frame without them leaves zeros.
- `rock solid acc` is persistent: NN-remapped on remesh, restored on restart. The rate caches
  are per step: `reallocate_variables` zeroes them. The ledger scalars (`compaction_fluid_source`,
  `compaction_fluid_rock`, `compaction_heat_rock`, `compaction_nsolid_markers`) are checkpointed.

## input-checks

`validate_parameters` (input.cxx):

- Katz: range checks on its knobs; `mattype_solidified_melt >= 0` needs
  `rock_melt_depletion`.
- Point source: needs option 3; radius `> 0`; `t1 > t0`; centers in `[0, 1]`.

## verification


## known-limits

- Full melting (`phi -> 1`): the ceiling stops it.
- Katz books the pinned nodes' share of the latent heat that never reaches the field.
  Not quantified.
- Katz at `tau <~ dt` keeps the substep-shrinking `compute_dt` bound ; `test-cf-rockmelt-ceiling-tiny.cfg` runs `tau = 200 yr`.
- `compute_dt` runs every `slow_updates_interval` (10) steps, so its melting bound and the
  point-source onset lag up to 10 steps. The frozen-rate increment and the phi clamps bound
  the result.
- With `compaction_dphi_frac > 0` and `ic.porosity_blob_background = 0` the cap is 0: a converting
  element gives `dt_cf_rate = 0` and the run stops on `dt <= 0`. No input check names it.
- The free-node count is computed in three places (bc.cxx extrusion deposit, the latent sink).
