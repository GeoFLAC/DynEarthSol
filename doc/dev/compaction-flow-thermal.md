# Melt-borne heat transport (compaction flow)

Under `control.porosity_evolution_option = 3` the melt moves relative to the Lagrangian mesh with
the Darcy flux `q`. The mesh frame does not see this motion, so the code adds one term to the
energy equation. This note gives the term, its discrete form, its limits and its read-outs.
Melt transport itself is in `compaction-flow-transport.md`; the `.compaction` columns are in `compaction-flow-log.md`.

## 1. The term

The mixture energy balance in local thermal equilibrium (McKenzie 1984; Keller, May & Kaus 2013),
written in the frame of the solid (the mesh), has one new term:

```
rhocp_mix DT/Dt|mesh = div(k_mix grad T) - rho_f c_f (q . grad T) + H
```

- `rho_f` = `mat.fluid_rho0`, `c_f` = `mat.fluid_heat_capacity` (`cf_rho_f`, `fluid_heat_capacity` in
  compaction_flow.hpp; one value for all materials).
- The term carries sensible heat only. Latent heat is not in this term.
- It is the advective (non-conservative) form. The conservative enthalpy form is not written.
- The effective transport speed is `v_T = rho_f c_f |q| / rhocp_mix`.

`temperature_step` (fields.cxx) assembles it per element, like the other element sources:

- `q_e` = the mean of the nodal `darcy_flux` over the element's nodes. This is the same field
  that the porosity transport reads.
- `grad T` comes from the linear shape functions (one value per element).
- The element power is `adv_pw = rho_f c_f (q_e . grad T) V`. It enters `tr[]` with a plus sign,
  because `tr` positive means cooling (`T -= dt*tr/tmass`). Upward `q` against a temperature that
  increases downward gives `q . grad T < 0`, so the term heats.
- `darcy_flux` lags one step: `update_temperature` runs before the compaction-flow chain in the step
  (dynearthsol.cxx). In a subcycled step it is the flux of the last substep.

## 2. Mixture properties

`MatProps::k(e)` and `rhocp_mix(e)` read `MatProps::compaction_flow`, set from `control.porosity_evolution_option == porosity_evolution_compaction_flow` (matprops.cxx). Then:

- `MatProps::k(e) = (1 - phi) k_s + phi fluid_conductivity` (parallel bound). `mat.fluid_conductivity` default 1.5
  (basaltic melt; water 0.56).
- `MatProps::rhocp_mix(e) = (rho(e) - phi rho_f) cp(e) + phi rho_f c_f`. `rho(e)` already
  returns the phi mixture, so `rho(e) - phi rho_f` is `(1 - phi) rho_s`. Do not multiply
  `rho(e)` by `(1 - phi)` again: an earlier form did, and was 1.4 % low at phi = 0.083
  (commit "feat(compaction): unconditional melt-borne heat, heat ledgers, status").
- `compute_mass` (geometry.cxx) builds `tmass` from `rhocp_mix` under temperature transport
  or compaction flow. The advection term divides by `tmass`, so `tmass` must exist with
  conduction off too.
- Without melt, both reduce to the solid value.

## 3. The percolation-floor gate

`temperature_step` assembles the term only where
`porosity > cf_gate_floor(porosity_min, phi_c, percolation_threshold_damaged, D)`.
This is the floor of the one-way gate of the transport (`compaction-flow-transport.md`, section 2), with the
damage-lowered threshold.

- Why: at or below the floor the melt is disconnected and `k = 0`. The nodal `q` that such an
  element sees is the projected flux of its neighbours, which it does not carry.
- Measured before the gate: where a melt column met a cavitated lid, elements at phi = 0 took up
  to 160 K per 5-kyr frame from that projected flux (commit "feat: basaltic fluid defaults, gated
  melt heat, sealed-melt refinement").
- The gated element writes `cf_adv_heat_rate = 0` every step, so no stale rate survives.

## 4. Streamline-upwind shares

The centered term disperses at a high cell Peclet number. The code moves the element power
toward the downstream nodes (Brooks & Hughes 1982, streamline upwind, not full SUPG):

```
node share  = adv_pw (1/N + su_i)
su_i        = xi h (q_e . grad N_i) / (2 |q_e|)
xi          = coth(a) - 1/a           (a/3 for a < 1e-3)
a           = rho_f c_f |q_e| h / (2 k_eff)
h           = sqrt(2V) in 2-D, cbrt(6V) in 3-D
```

- `rhocp_mix` cancels out of `su_i`.
- `sum_i grad N_i = 0`, so the shares sum to the centered power. The rate field and the
  `heat_adv` ledger keep the centered value. Only the place where the heat lands changes.
- The shift equals a streamline artificial diffusivity `xi v_T h / 2`. It holds the effective
  streamline Peclet number near 2. Cross-stream, only the physical conduction damps.
- The series branch for `a < 1e-3` avoids the cancellation of two `~1/a` terms (truncation
  `a^2/15`, below 7e-8 relative).
- `k_eff` is the mixture `k(e)` with conduction on, or the artificial conductivity of section
  4.1 with conduction off.

### 4.1 Advection-only mode

With `control.has_thermal_diffusion = no` and compaction flow, `update_temperature` still runs
(dynearthsol.cxx) and `temperature_step` assembles the advection term alone:

- Centered advection with forward Euler and no conduction is unconditionally unstable
  (`|G|^2 = 1 + C^2 sin^2(kh)`). A Courant limit sets the growth rate; it cannot stop it.
- So the element gets the artificial conductivity `k_eff = rho_f c_f |q_e| h / 2`. Centered plus
  this diffusivity is first-order upwind; it makes `a = 1` exactly. The SU shares then use
  `xi(1)` on top of it.

## 5. Validation

1. Flag-off and solid cases: non-compaction-flow cases stay bit-exact when this term changes. cf-t0 pins
   every compaction-flow case with a temperature gradient (`compaction-flow-tests.md`).
2. T1, the transport itself: `benchmarks-cores/compaction-flow-tests/test-cf-thermal-column.cfg`. The
   noflow column with a 100 K erf lid runs 100 kyr. The horizontal mean `T(z, t)` must match the
   exact 1-D advection-diffusion solution, integrated from the run's frame-0 profile. The judge
   script is not in the tree. At Pe 0.04 the SU shares change the result by 5 mK (commit
   "feat: basaltic fluid defaults, gated melt heat, sealed-melt refinement").
3. Advection-only: `test-cf-advonly-tiny.cfg` (cf-t0 item 12, pin F4, bit-exact).

The old on/off A/B (`control.compaction_thermal_advection`) is gone with the flag. The term is now
unconditional under compaction flow, so no cfg can turn it off.

## 6. The time step: dt_tadv

`compute_dt` (geometry.cxx) adds, for every element under compaction flow:

```
dt_tadv = min_e 0.5 minh / v_T,   v_T = rho_f c_f |q_e| / rhocp_mix(e)
```

- It clamps the global dt, not `dt_cf`. The temperature update runs once per mechanical step,
  so a subcycle cannot satisfy it (the same class as `dt_diffusion`).
- It reads the lagged `darcy_flux`, like the porosity-rate limit beside it.
- It is outside the `D_h > 0` test and has no gate: a sub-threshold element still receives melt.
- It also bounds the explicit SU diffusion while `h <= 2 minh` (element aspect ratio about 4 or
  less). The SU term has no limit of its own.
- In advection-only mode `dt_diffusion` is `DBL_MAX`, so `dt_tadv` is the only thermal limit.
- `debug.dt` prints it as the last value of the dt line.

## 8. Read-outs

- `.compaction` `res_pe_fmax` (`var.cf_pe_max`): a running maximum since the last frame; the `.compaction`
  writer resets it. With conduction on it is the cell Peclet number of the centered term,
  `rho_f c_f |q_e| h / k_mix` (the `a` of section 4 times 2). With conduction off it is the
  advective Courant number `v_T dt / h`, because the artificial conductivity fixes the Peclet
  number at 2. The column thus holds two different quantities.
- The stderr nudge: `update_temperature` prints one line when `pe_max > 2` and
  `var.steps % 100000 == 0`. It uses no static state. The interval can exceed a whole run, so the
  absence of the line is no evidence of a low Peclet number. Read the column.
- Element field `fluid heat advection` [W/m^3], heating positive: `-rho_f c_f (q_e . grad T)`.
  It is the only view of this term in one run, because `update_temperature` folds all sources
  into one residual. It is written to the frames and read back at restart.
- `.compaction` `heat_adv[J]`: the domain and time integral of the same expression,
  `p_adv * dt` per substep. Checkpointed.
- `has_shear_heating` (the accepted nonelastic work) is refused with compaction flow.
- What the ledger is not (not heat that reached the field; no melt debit):
  `compaction-flow-log.md`, "`heat_adv`".

## 9. Known limits

- Sensible enthalpy through the one-way gate: a sub-threshold element that imports melt gets no
  melt-borne heat, so the import's enthalpy is lost. For a lid that fills once it is a few K.
  Where rock freezing holds an element at the floor against a steady import, the loss is
  standing. The named fix is a conservative facet enthalpy source from `cf_facet_F`.
- Isotropic `h`: `h` is the element size, not the length along `q`. Off-axis flow is
  over-diffused by up to the square root of the aspect ratio. The named refinement is the
  Tezduyar-Park streamline length `2 / sum_i |q^ . grad N_i|`.
- Non-conservative form: the term is melt enthalpy delivered to the solid. The companion debit
  of the melt is not booked.
- Lag: the flux is one step old; a remesh zero-fills it, so about one step per remesh carries no
  melt-borne heat.
- `dt_tadv` does not see the `k_a^dD` jump of the damage law (`compaction-flow-transport.md`, section 4).
- Darcy friction heating (`eta_f q^2 / k`) is not assembled.
- Tensor conduction (`mat.ti_conductivity_ratios`, `mat.conductivity_factor_tensor`) is refused
  with compaction flow: its branch of `temperature_step` returns before this term.
- Default fluid pair: `mat.fluid_heat_capacity` defaults to 4180 (water) and `mat.fluid_conductivity` to
  1.5 (basaltic melt). A cfg must set both for one fluid.
