# The Yarushina–Podladchikov effective-pressure pair (`control.compaction_yp_pair`)

The pair is the volumetric law of compaction flow (`control.porosity_evolution_option = 3`)
on the incremental rheologies. It solves the poro-viscoelastic closure of Yarushina &
Podladchikov (2015) per element, implicitly, in every pore-pressure (pf) substep. It owns
the stress trace: it reads the mean stress, drains it, and writes it back.

## 1. Coupling modes and when each runs

`maxwell` and `elasto-visco-plastic` require the pair; without it the
input check stops the run. `viscous` runs the relaxation path; with
`control.compaction_viscous_as_maxwell = yes` it is the `maxwell` update (deviatoric relaxation time
`eta/G`, at least `mat.visc_cut/G`), and then the pair accepts it with the same incremental trace. The
explicit viscous update rebuilds the mean stress from the strain in every step, so the pair refuses it.
Other rheologies have no compaction-flow path.

**Relaxation path** (off the pair). The solid keeps an elastic volumetric law. The melt
volume enters the solid as an eigenstrain `dv_fluid = -div(q)*dt`, clamped at
`compaction_eigenstrain_max` (`update_stress`). pf relaxes implicitly toward `pf_target = P_s - P_c`
with `tau = S_sigma*zeta` (`cf_storage_legacy`). `P_s` is the reference lithostat
`ref_pressure_e`, never the trace (`compute_compaction`). `update_force` adds
`sigma_c = -P_c`. A startup note says the fluid is blind to dynamic mean stress.

**Pair**. The input checks and auto-fills (`validate_parameters`):

- `porosity_min` must be set: the default 0 stops the run, an explicit 0 warns (section 3).
- `compaction_pt_sweeps >= 2`: a defaulted value becomes 3 (printed note); an explicit value
  below 2 stops the run, because the one-pass IMEX of the pair is supercritical.
- `porosity_max < 1`: the writeback `P_s = pf + P_e/(1-phi)` is singular at `phi = 1`.
- `biot_coeff = 1` (all compaction-flow runs): `alpha = 1`, incompressible grains.
- `has_bulk_yield` defaults to on in an `elasto-visco-plastic` pair (printed note), off
  elsewhere; an explicit value is honoured.
- On restart (`dynearthsol.cxx`) the checkpoint must carry `compaction_stress_conv = 1`, the tag
  of diagonals written under the pair's intrinsic-solid convention; else the run stops.

## 2. The continuum law

Compression-positive, `alpha = 1`, per Yarushina & Podladchikov (2015, Y&P) eqs. 9–10:

```
P_t = (1-phi) P_s + phi P_f          total (mixture) pressure
P_e = P_t - P_f = (1-phi)(P_s - P_f) effective pressure
solid:  div v_s = -(1/K) dP_e/dt - (P_e - P_y) / zeta1,      zeta1 = (1-phi) zeta
fluid:  S_f dP_f/dt = -div q + (1/K) dP_e/dt + (P_e - P_y) / zeta1
zeta  = r_zeta * eta * phi^(-m_visc)                         (compute_compaction)
S_f   = phi * beta_f                                         (constant-strain storage)
```

`eta` is the melt-weakened matrix viscosity (floor `compaction_weakened_viscosity_floor`). `P_y` is the
exchange datum: 0 in the interior; the band (section 4), the frame cap and bulk yield
(section 6) move it.

Both drains of `P_e`, elastic `(1/K) dP_e/dt` and viscous `(P_e - P_y)/zeta1`, appear in
both rows with opposite sign. So the rows sum to mass conservation,
`div v_s + div q = -phi beta_f dP_f/dt`, and the exchange decays energy. The rest state is
`P_e -> P_y`. Mean-stress memory decays on `tau_b = zeta1/K`; the compaction length is
`delta_c = sqrt(zeta k / eta_f)`. As `K -> inf` or `dt >> tau_b`, `P_e -> 0`
each substep and the viscous McKenzie (1984) compaction law returns.

## 3. The discrete kernel

Per element, per sweep, backward Euler over the substep `dt` (`evolve_pore_pressure_body`):

```
read:   P_s0 = -tr(sigma)/NDIMS,  P_t0 = (1-phi) P_s0 + phi pf0,  P_e_old = P_t0 - pf0
        dvol = edvoldt * dt,       X = P_e_old - K dvol
        r_b  = K dt / zeta1,       s_c = dt / (S_f zeta1)
solid:  P_e  = (X + r_b P_y) / (1 + r_b)          (interior, P_y = 0: X / (1 + r_b))
fluid:  pf   = pf0 - dt divq / S_f + (P_e - P_e_old)/(K S_f) + s_c (P_e - P_y)
write:  P_s  = pf + P_e / (1 - phi)    (uniform shift of the stress diagonals)
```

Facts the code rests on:

- **`P_e` does not depend on pf** at `alpha = 1`. So the solid row is a closed form, the
  fluid row is explicit in `P_e`, and no 2x2 inversion is needed.
- **The cross-substep loop cancels**: after the writeback, the next `P_e_old` equals this
  `P_e`, whatever pf is. pf feeds back only through momentum (`dvol`) on the mechanical step.
- **The writeback stores the intrinsic solid pressure** and leaves the deviator (and
  plane-strain `syy`) alone. `var.stress` is intrinsic solid stress in every mode.
  `update_force` forms `sigma_mix = (1-phi) sigma - phi pf I`, so momentum gets
  `P_f + P_e`; storing `P_t` would deliver `P_f + (1-phi) P_e`. The conversion `phi` must
  be the raw `porosity` that `update_force` uses.
- **The solid row is substep-invariant.** All its inputs are frozen for the substep
  (`freeze_substep_start` keeps the diagonals; `restore_stress_diagonals` resets them per
  sweep). Sweep 0 computes it and stores it in `var.cf_solid_row`; later sweeps reload it
  (`reuse_solid`), bit-identically.
- The `omega` damping blend runs before the writeback, so the trace and the stored pf
  stay the same value.

What the rest of the step does differently under the pair:

| Mechanism | Relaxation path | Pair |
|---|---|---|
| `P_s` the fluid sees | `ref_pressure_e` | the live trace |
| Melt volume into the solid | eigenstrain `-div(q) dt` | none: `dP_f` and the `P_e` drain carry it |
| Volumetric part in `maxwell()` | elastic `K dv` | `dv = 0`; only the deviator evolves |
| Compaction resistance | `sigma_c = -P_c` in `update_force` | none: it lives in the trace |
| Rest state | `pf -> pf_target` | `P_e -> P_y` |

`update_force`'s `sigma_c` gate and the pair test the same flag: an element that neither
drains runs to NaN.

**Storage and its floor.** `S_pair = hydraulic_inverse_biot_modulus(phi)`
`= phi beta_f + (1 - phi) beta_s`, and `beta_s = 0` at `alpha = 1`. Frame elasticity
reaches the fluid only through the `(1/K) dP_e/dt` exchange, never through storage. The
relaxation path uses the constant-total-stress storage `S_sigma` instead. `S_pair` sits in
three denominators (`divq/S_f`, `1/(K S_f)`, `s_c`) and has no floor of its own. The
transport clamp (`update_porosity`) and the mesh-move scaling
(`cf_scale_porosity_by_volume`) hold `phi >= porosity_min`; this is the floor. Under
`fluid_source.melting_law` freezing may go below it, so each storage site then floors at
`max(porosity_min, 1e-8)` (`cf_storage_phi_floor`).

**Skempton acceptance.** In the undrained limit (`divq = 0`, `zeta -> inf`):
`dP_e = -K dvol`, `dpf = -dvol/S_f`, so `dP_t = -(K + 1/S_f) dvol`. That is Gassmann at
`alpha = 1`, with `B = 1/(1 + K phi beta_f)` = 0.909 at `phi = 0.2`, `beta_f = 5e-11 1/Pa`,
`K = 1e10 Pa`. `make cf-skem` (`cf_skempton_probe.py`, cfg `cf-skem-pair.cfg`) gates
`B` within 5 % of that value. `B` separates the three kernel states: about 0 without the
elastic exchange, 0.526 with the old storage `phi beta_f + (1-phi)/K`, 0.909 correct.

**The CFL follows the scheme.** `dvol` is frozen through the subcycle and `P_e` does not
depend on pf, so pf diffuses at the raw `D = k/(eta_f S_pair)`. Consolidation damping
enters only on the mechanical step. So `dt_cf` uses `S_pair` (`cf_pf_diffusivity`); the
relaxation path uses `S_sigma`. Within a mechanical step the pair responds undrained, so
the inertial mass uses `K_u = K + 1/S_pair` (`geometry.cxx`: `inertial_bulkm`), and
`compute_dt` bounds `dt_elastic` by the capped-mass Courant bound.

## 4. The free-surface band and its datum `P_y0`



With `has_bulk_yield`, keep `Lambda_Y = Y_c/(drho g delta_c) >= 1` or
`pore_collapse_yield = 0`. Below 1 the two clamp branches tile the real line and the band
datum chatters; `dynearthsol.cxx` warns (`doc/dev/compaction-flow.md`, bulk-yield-band-chatter).

## 5. PT sweeps and the Anderson solver

**Picard sweeps** (`cf_coupled_sweeps`, the default `compaction_pressure_solver = picard`). Each
sweep runs `compute_darcy_flux -> compute_divq -> evolve_pore_pressure` at the latest pf
iterate, but always advances from the frozen substep start (`pf_base`). So `n` sweeps
converge one step; they do not advance time `n` times. `compute_compaction` runs once per
substep, in `freeze_substep_start`. This is the pseudo-transient practice of Räss, Duretz
& Podladchikov (2019) at a fixed count.

Sweep 0 is undamped; later sweeps blend with `omega = compaction_pt_relax` (default 1). The
residual is `r = ||x^k - x^(k-1)|| / ||x^k - x^0||`, for pf and for the written-back `P_s`.
`compaction_pt_sweeps_max > compaction_pt_sweeps` makes the count adaptive: it stops at
`max(r_pf, r_ps) < compaction_pt_tol/4` (`CF_PT_TOL_GROW`). `.compaction` columns:
`sol_pt_resid_pf_fmax`, `sol_pt_resid_ps_fmax`, `sol_mu` (contraction ratio),
`sol_sweeps_fmax`. With `compaction_cfl_factor > 1` the residual guard (`update_cf_cfl_guard`)
sets the factor in use (`sol_cfl_eff_fmin`).

**Anderson** (`compaction_pressure_solver = anderson`, `cf_anderson_sweeps`). Each substep is one
backward-Euler step of the pair's pf row. Anderson acceleration (Walker & Ni 2011) runs on
the same sweep map `F(x)`, evaluated undamped. Depth 10 (`CF_AA_DEPTH`); a column whose
Cholesky pivot falls below `1e-10` of its diagonal is dropped with every older one. The
mixing `beta = 1/(1 + dt/dt_cf_diff)` damps the update. The solve stops at `k >= 1` when
`||F(x_k) - x_k|| < compaction_pt_tol/4 * ||F(x_k) - pf_start||`. `compaction_aa_max_cfl` times the
pointwise diffusion bound and the porosity-rate caps size the substeps. After
`compaction_aa_maxit` evaluations (default 100) or a non-finite residual, the substep start is
restored (pf, void, diagonals, `P_c`, `phi_n`), and Picard redoes the substep in
`m = ceil(dt/(0.9 dt_cf))` parts. The host sums the Gram row over 256 fixed element
blocks in fixed order, so the iterate does not depend on the thread count. Counters:
`.compaction` `sol_aa_solves_fcount`, `sol_aa_iters_mean`, `sol_aa_fallback_fcount`,
`sol_aa_fb_substeps_fcount`; status line `compaction_aa_iters_mean`, `cf_aa_iters_max`,
`compaction_aa_fallback`, `compaction_aa_fb_m`. Depth and drop tolerance are provisional
(`doc/dev/compaction-flow.md`, anderson-depth).

## 6. Plasticity on top

**The EVP split** (`rheology.cxx`, `rh_evp`). The Maxwell trial gets `dv = 0`. The plastic
trial's elastic predictor gets `de` without its trace, with the same deviator. So the mean
stress that enters the yield function is the `P_t` the pair keeps. Plasticity keeps its
own volumetric physics: the return mapping (dilation, tension cutoff) still writes the
trace, and the pair drains that trace in the next substep. The fault-valve loop
(dilation, `P_e < 0`, pf suction into the band) follows from this.

**C1, bulk yield** (`has_bulk_yield`; Keller, May & Kaus 2013, eqs. 37–43). Bingham
overstress on the pair. When the trial `P_e` leaves `[pe_lo, Y_c]`, with
`pe_lo = (1-phi)(tau_II - ten_max)` and `Y_c = pore_collapse_yield` (0 = no cap), the datum
moves to that bound: `P_e = (X + r_b P_y)/(1 + r_b)`, and the fluid exchange uses the
same `P_y`. Both conjugate terms switch together. The tensile branch is the dyking
criterion: pf rises toward `P_t - P_y` and the fracture porosity arrives by `div q`. It
replaces the hydrofracture pf cap on pair elements. It requires `elasto-visco-plastic`.
`.compaction lim_bulk_yield` counts clamps; above `|deps_v^pl| = 1e-3` per step the run warns.

**C2, decompaction weakening** (`decompaction_weakening = R > 1`; Räss et al. 2019, eq. 8).
`zeta_eff = zeta g(P_e)`, `g = 1 + (1/2)(1/R - 1)(1 + tanh(-P_e/lam))`, with
`lam = decompaction_weakening_width |rho_s - rho_f| g delta_c_bg`. The closed form becomes a
scalar equation. `decomp_pe_solve` brackets it between the `g = 1` and `g = 1/R` closed
forms and runs safeguarded Newton (at most 40 iterations). `g_eff` divides both `r_b` and
`s_c`. Counters: `sol_noconv_fmax` (not converged), `sol_nonmono_fmax` (a 12-point scan
found more than one root; only for a negative datum). C2 requires `compaction_dphi_frac > 0`.
Channels live on `delta_c/sqrt(R)`; watch `res_dc_h_min`.

**Frame cap** (`frame_yield`). Off the band, a trial `X <= Y_f` is held poroelastic
(`P_e = X`, no drain, no viscous exchange); above it the datum is `Y_f`. The tensile
branch of C1 overrides a hold.

**Known limit.** An EVP pair with an explicit `has_bulk_yield = no` keeps the
hydrofracture cap, which clips pf after the trace writeback. The trace and pf then
disagree for that element (DEV(open) note in `evolve_pore_pressure_body`).

## 7. Rejected alternatives

- **Raw trace read off the pair** (`compaction_ps_from_ref = no` alone). The incremental Maxwell
  trace keeps every `K dv_fluid` imprint. Reading it closes a fast loop
  (`divq -> K eigenstrain -> P_s -> pf`) and a slow one (standing `P_s` holes, melt traps,
  a chaotic wake). Relaxing the memory instead (`maxwell` `bulk_relax`) removed the pf
  anchor and stalled the wave. Now unrepresentable. Evidence: `doc/dev/compaction-flow.md`,
  maxwell-trace-anchor; `analysis/examples/37`.
- **Mass dump in C1.** The first C1 projected `P_e` onto the yield surface and routed the
  residual to porosity with a conjugate suction `-dphi_pl/S_f`. The `1/S_f` amplifier made
  a grid-scale shock and a supercritical 2-cycle: NaN in about 500 yr. Evidence:
  `doc/dev/compaction-flow.md`, c1-mass-dump.
- **Fixed-stress form of the fluid row** (`compaction_pair_fs_form`). The same row, with
  `S_pair + a` in the `divq` denominator to relax the pf CFL. At 3 sweeps `B = 0.7216`
  against 0.909: the split contracts only by about `1/(1 + K S_pair)` per sweep. Other
  `dt_cf` limiters held the relief to 1.24x. Evidence: `doc/dev/compaction-flow.md`, pair-fs-form.
- **Under-relaxing the trace writeback** (`w_tr` = 0.95, 0.9, 0.8). The accumulator's
  growth changed by at most 10 %; 0.8 failed earlier. An explicit `sigma_c`-style damping
  on pair elements was 7.5x worse: its stability bound shrinks as `1/zeta`. Evidence:
  `doc/dev/compaction-flow.md`, pair-writeback-relax.
- **A strain-state architecture.** An elastic/plastic split misses the problem: pure
  Maxwell has the melt trap too. A full split (`eps_e + eps_visc + eps_p + eps_melt`) needs
  `d eps_v,visc/dt = -P_e/zeta1` to compact: the pair again, in strain space, at the cost of
  a rewrite of the hypoelastic core. It would pay only for other reasons (remap
  equilibrium, tensor plastic strain).

One rule follows from the stabilization study: do not add a one-sided or clamped
correction to one row of the pair. It breaks the conjugacy and grows labyrinth artifacts.


## 8. Solitary-wave speed law

**Relaxation path: the small-phi law** (`cf_magmon_speed`). In units of
`w0 = k(phi0) drho g/(eta_f phi0)`,
`c = int_1^A zt (1 - s^-n) ds / int_1^A zt (s-1) s^-n ds`, with the normalized
compaction-viscosity weight
`zt(f) = exp(-aphi0 (f-1)) (rz_frac f^-m_visc + 1 - rz_frac)`,
`aphi0 = porosity_weakening phi0`, `rz_frac = r_zeta phi0^-m / (r_zeta phi0^-m + C)`,
`C = 2(NDIMS-1)/NDIMS`. At `m_visc = 0`, `aphi0 = 0` it is `2A+1` (n = 3). This path's
`pf_target` anchors to the constant-density reference lithostat. So its fluid feels the
full `drho g` by construction, and the small-phi law is right for it.

**Pair: the YPC15 finite-phi0 law** (`cf_magmon_speed_pair_bary`). The pair lets `P_t`
float on the mixture-density momentum balance. So the fluid feels `(1-phi) drho g`, which
is lighter inside the wave. Separating YPC15 eqs. 17–18 (all `(1-phi)` factors kept) with
the same `zt` weight gives

```
omega_bary = [ int zt dx - (1-phi0)^2 int zt x^-n (1-phi0 x)^-2 dx ]
           / [ int zt (x-1) x^-n (1-phi0 x)^-2 dx ],        x in [1, A]
c_lab      = omega_bary + phi0 (1-phi0)                     (cf_magmon_speed_pair)
```

It reduces to `cf_magmon_speed` as `phi0 -> 0`. `omega_bary` is in the barycentric frame
(zero net volume flux). DES pins the far-field solid, so the banner and the gates use
`c_lab`. At `phi0 = 0.03`, n = 3, no weakening: `c_lab` = 4.518 / 6.174 / 7.777 at
A = 2 / 3 / 4 (A = 3: 88.2 % of `2A+1`).

The gap to `2A+1` comes from the `(1-phi) drho` buoyancy and the solid counterflow it
drives. A 1-D solver with the pair's rows isolated both; the pair's extra terms (storage,
elastic exchange) are negligible. Y&P (2015) App. A require the `(1-phi)` placements for
non-negative entropy production, so the finite-phi law is the correct one. Evidence: the
run-6 attribution study; `benchmarks-cores/compaction-flow-tests/cf_magmon_speed_check.py` gates the law. Known limits:

- The `zt` weight at finite `phi0` extends the constant-zeta law by analogy; at
  `aphi0 = 0.75` it over-predicts the measured speed by about 5 % (`compaction_flow.hpp`).
- The law is d = 1 theory. A radial 2-D/3-D blob is slower; the input banner brackets it
  (`d_lo` = 0.85 in 2-D, provisional; 0.775 in 3-D).
- With `m_visc = 1` (the Y&P pore-scale `zeta ~ 1/phi`) the target is a different law.
- The run6 attribution assumed DES advances `D_s phi/Dt = -div q`, without the
  `-phi div v_s` term of the exact law; that term was named as the candidate for the
  1-D solver's +1.7–3.0 % excess. DES now carries it: `cf_scale_porosity_by_volume` keeps
  `phi V` through the mesh move. So DES advances the porosity law that the YPC15
  derivation assumes, except `-phi beta_f dpf/dt` (`compaction-flow.md`, `open-limits`).
  The shift of the measured speed (expected lower by O(phi0)) is not measured yet.

**Seeder** (`ic.cxx`, `ic.has_porosity_blob`). For pair runs it plants the YPC15 shape and
speed: an RK4 shot from the peak of the dimensionless YPC15 eqs. 17–18 with
`c = omega_bary`, which reduce to the small-phi shape ODE at `phi0 = 0`. The relaxation
path seeds with `cf_magmon_speed`.

**Banner** (`validate_parameters`) prints `c_lab` for pair runs, the small-phi law otherwise.

**Gate** (`make cf-t1`: case `test-cf-magmon-pair.cfg`, A = 3, `phi0 = 0.03`, weakening
off; script `benchmarks-cores/compaction-flow-tests/cf_magmon_speed_check.py`). It x-averages `phi(z)` per frame
on a 5-m grid and fits the sub-cell cross-correlation lag against time for
`t >= 4 kyr`. The window must be the validated 4–12 kyr: shorter windows read 10–22 % low.
PASS is `|measured/c_lab - 1| <= 0.07` (`DES_SPEED_TOL`). The band covers the measured
98.7–101.2 % spread plus instrument noise, and fails the 13 % wrong-law (`2A+1`) error.

## 9. References

- Keller, May & Kaus (2013), *GJI* 195, 1406–1442: dyking criterion (C1 tensile branch).
- McKenzie (1984), *J. Petrol.* 25, 713–765: compaction equations, `delta_c`.
- Räss, Duretz & Podladchikov (2019), *GJI* 218, 1591–1616: decompaction weakening, PT sweeps.
- Walker & Ni (2011), *SIAM J. Numer. Anal.* 49, 1715–1735: Anderson acceleration.
- Yarushina & Podladchikov (2015), *JGR* 120, 4146–4170: the pair's constitutive law.
- Yarushina, Podladchikov & Connolly (2015), *JGR* 120, 4843–4862: solitary porosity waves (YPC15).
