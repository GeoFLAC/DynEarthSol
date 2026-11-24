# The `.compaction` log

A compaction-flow run (`control.porosity_evolution_option = 3`) writes `<modelname>.compaction`: one row per output frame,
with the melt ledger, the heat ledgers and the health of the compaction-flow solver.
`Output::write_cf_budget` (`output.cxx`) writes it.

## Format

* The first line starts with `#` and names the columns. The names are separated by tabs.
* Each other line is one frame. The values are separated by tabs and are in the order of the header.
* A name has the form `group_quantity[unit]`. A column without a unit is a count, a ratio or a
  volume. Volumes are in m^NDIMS: m² in 2D, m³ in 3D.
* Read the columns by name, not by position. A new column goes into its group, so positions change.

```python
with open(path) as f:
    lines = [line for line in f if line.strip()]
names = [n.split('[')[0] for n in lines[0].lstrip('#').split()]
rows = [dict(zip(names, map(float, line.split()))) for line in lines[1:]]
```

### Groups

| Prefix | Content | Kind of number |
|---|---|---|
| (none) | `frame step time[s] dt[s] nsub` | the frame |
| `led_` | melt ledger | running total since the start of the run, except `led_total` |
| `heat_` | heat ledgers [J] | running total since the start of the run |
| `st_` | state of the fields | value at the frame |
| `lim_` | limiter counts | number of elements at the frame |
| `res_` | resolution monitors | value at the frame, or see the suffix |
| `sol_` | work of the pressure solver | since the last frame, see the suffix |
| `nmd_` | NMD sub-patch penalty | value at the frame |
| `mk_` | markers | running total |

### Suffixes

| Suffix | Meaning |
|---|---|
| `_fmax` | the maximum since the last frame |
| `_fmin` | the minimum since the last frame |
| `_fcount` | the count since the last frame |
| `_absmax` | the maximum of the absolute value over the mesh, at the frame |

The writer clears every since-the-last-frame accumulator after it writes the row.

### "No data" values

| Column | Value | Meaning |
|---|---|---|
| `res_dc_h_min`, `res_dc_h_melt` | `0` | no percolating element (`res_dc_h_melt`: none with melt above the porosity floor). This is also the value at frame 0, before the bulk viscosity is filled. Mask `> 0`. |
| `res_cb_rms` | `0` | no element was checked |
| `sol_pt_resid_pf_fmax` | `-1` | no multi-sweep data in the frame (`control.compaction_pt_sweeps <= 1`) |
| `sol_pt_resid_ps_fmax` | `-1` | no PT sweep ran in the frame: `control.compaction_pt_sweeps <= 1`, or every substep was a converged Anderson solve. A multi-sweep run without the pair reads a real `0`. |
| `sol_mu` | `-1` | fewer than 3 sweeps, or an Anderson solve set `sol_pt_resid_pf_fmax` |
| `sol_aa_iters_mean` | `-1` | no Anderson solve in the frame |

### Restart

A restart under the same model name keeps the rows of the frames before the restart frame, and only
when the header on disk is byte-identical to the header of this build. With a header of another
layout the log starts empty. The old file stays as a backup in both cases.

The `led_`, `heat_` and `mk_` totals are in the checkpoint, so they continue.

The run writes the row of the restart frame again, before any step. The counters of the last step
and the since-the-last-frame accumulators are not in the checkpoint, so that row holds their start
values: `nsub = 1`; `lim_bulk_yield`, `lim_frame_hold`, `lim_cavit`, `res_pe_fmax` and the `sol_`
counts are 0; `sol_pt_resid_pf_fmax`, `sol_pt_resid_ps_fmax`, `sol_mu` and `sol_aa_iters_mean` are
`-1`. A drop of a `lim_` count in that row is not a change of the model.

## Columns

### The frame

| Column | Meaning |
|---|---|
| `frame` | output frame number |
| `step` | time step number |
| `time[s]` | model time |
| `dt[s]` | time step |
| `nsub` | pore-pressure substeps of the last step |

### `led_`: the melt ledger

`led_total` is the melt volume in the domain, `sum(phi*vol)`. Each other slot is the cumulative melt
volume that one non-conserving mechanism **removed** (negative = melt added).
`var.cf_budget` (`parameters.hpp`, `CfLedger`) holds the slots.

| Column | Mechanism |
|---|---|
| `led_total` | melt volume in the domain at the frame |
| `led_clamped` | the porosity clamps of transport at `mat.porosity_min` / `mat.porosity_max`, and the `phi >= 0` floor of freezing |
| `led_pinned_base` | the bottom porosity pin (`bc.fix_bottom_porosity`) and the base re-seat of a remesh (material refilled from below the restored base) |
| `led_pinned_top` | the free-surface porosity pin (`bc.fix_top_porosity`); positive = deleted |
| `led_outflux` | net transport outflux `dt*sum(divq*vol)`, after the porosity-bound clip |
| `led_outflux_raw` | the same before the clip. The nodal Darcy flux is continuous, so the interior facets cancel and this is the boundary flux integral. |
| `led_clip` | melt the porosity-bound clip of `div(q)` creates or removes in the domain: `dt*sum((divq_clipped - divq_raw)*vol)` |
| `led_voladv` | the melt the surface moves of the top elements add or remove at constant `phi` (`correct_surface_element`): every move without extrusion, the shrinking ones with it. The solid's own compaction and dilation change `phi` and keep `sum(phi*vol)` (`cf_scale_porosity_by_volume`), so they book nothing, except where a dilation takes `phi` below `porosity_min`: the floor's melt books here. |
| `led_source` | the prescribed conversion source (`fluid_source.gaussian_rate`); melting is negative |
| `led_rock` | **solid** volume vacated by rock melting (`fluid_source.melting_law`); consolidation is positive |
| `led_extruded` | melt volume erupted through the surface and converted |
| `led_deposit` | solid deposit volume the erupted melt became |

**Closure.** With `d` = the change since the first row:

```
d led_total = -( d led_clamped + d led_pinned_base + d led_pinned_top + d led_outflux_raw
               + d led_clip + d led_voladv + d led_source + d led_rock ) + residual
```

The residual is the remap drift of the remeshes. Use `led_outflux_raw` and `led_clip`, not
`led_outflux`:

* `led_outflux == led_outflux_raw + led_clip` (the NMD smoother is conservative). A closure on
  `led_outflux` is an algebraic identity in `div(q)` and cannot see the clip.
* Under `control.compaction_facet_gate` the facet rules are conservative in the domain: `led_clip` stays 0 and
  `led_outflux_raw` is the gated boundary flux.

`led_extruded` and `led_deposit` are not closure terms: the erupted melt is already in
`led_outflux_raw`.

### `heat_`: the heat ledgers

All in J, heating positive unless the row says otherwise.

| Column | Meaning |
|---|---|
| `heat_rock[J]` | latent heat applied by rock melting (melting is negative). 0 when `fluid_source.latent_heat = 0`. |
| `heat_melt_debit[J]` | latent heat never absorbed for the melt the run created in the domain |
| `heat_melt_bnd[J]` | latent heat of the melt that crossed a boundary and did not erupt |
| `heat_adv[J]` | melt-borne advective heat that `update_temperature` assembled |
| `heat_extruded[J]` | eruption heat injected: latent and sensible |

#### `heat_rock`

`heat_rock == fluid_source.latent_heat * rho0[mattype_ref] * led_rock` to round-off: one rate feeds
both, and the subcycle sums it in pieces. The ratio of the two columns is a live check of the pairing
of energy and porosity. Melt that the porosity clamps remove keeps its latent heat here; it is priced
again in `heat_melt_debit` through `led_clamped`.

#### `heat_melt_debit` and `heat_melt_bnd`

The eruption heat credits `(erupted melt mass)*L` when melt crystallises at the surface. The fluid
phase has no energy state, so nothing debits the latent heat that the creation of that melt would
absorb. These two columns show where the erupted melt came from. Both use
`L = mat.extrusion_latent_heat`, so they are commensurate with `heat_extruded` and are 0 when the
eruption heat is off. Both are diagnostics: nothing subtracts them from the temperature.

```
heat_melt_debit = rho_f * L * -( led_clamped + led_voladv + led_source + led_clip + led_pinned_top
                                    [+ led_rock when fluid_source.latent_heat = 0] )
heat_melt_bnd   = rho_f * L *  ( led_pinned_base + led_outflux_raw - led_extruded )
```

`rho_f` is `mat.fluid_rho0` (the first entry; `cf_rho_f`, compaction_flow.hpp).

`heat_melt_debit` is the net melt **created in the domain** during the run, with no flux and no
absorbed latent heat. A net removal reads negative. Only `led_source` is a real phase change; the
other terms are numerical, and their appearance here is the purpose of the column.
`heat_extruded - heat_melt_debit` is the net energy the extrusion adds; it goes to about 0 when the
erupted melt was all created in the domain.

Why each slot is on its side:

| Slot | Side | Reason |
|---|---|---|
| `led_clip` | debit | The clip creates melt in the domain. `led_outflux` is excluded: it would count `led_clip` twice. |
| `led_voladv` | debit | A surface move, or the `porosity_min` floor at a dilation, changes `sum(phi*vol)` with nothing across a facet. It measures a non-conservation; it is not a reconciliation term. |
| `led_pinned_top` | debit | The top face is an unconditional one-way valve, and `led_outflux_raw` holds all that crossed it. The pin then overwrites melt that crossed nothing. |
| `led_pinned_base` | boundary | The base is a sealed wall, so the pin is a Dirichlet condition: its melt enters from below the domain and brings its latent heat. It is what the facet flux did not supply, so `led_pinned_base + led_outflux_raw` is the boundary supply, with no double count. |
| `led_rock` | debit only when `fluid_source.latent_heat = 0` | With `L > 0` rock melting pays its own latent heat (`heat_rock`). |
| `led_extruded` | subtracted from the boundary | The eruption credit already pays `L` on that share. |

How to read `heat_melt_bnd`:

* It has the removed sign of its slots. **Negative** = net import = the share of `heat_extruded` that
  a boundary fed; that share is a real heat source. **Positive** = net export of latent inventory.
* It is the latent share only. The sensible share, `mass*cp_f*(T_melt - T_ref)`, is not booked at a
  boundary: the fluid has no temperature of its own.
* When almost all the outflux erupts, it is a small difference of two large numbers. Read the
  column; do not form it again from the printed `led_outflux_raw` and `led_extruded`.

The melt that the initial condition placed is a stock, not a flow, and is in neither column. Its
latent heat is `led_total` of the **first** row times `rho_f * L`.

#### `heat_adv`

It is the domain and time integral of the melt-borne heat that `update_temperature` **assembled**:
`(summed element power) * dt` per step. It has the gate of its term, so it is exactly 0 when the
term is off: advection needs `control.porosity_evolution_option = 3`. `update_temperature` folds all
sources into one residual, so this column is the only record of the term in one run. The element
field `fluid heat advection` [W/m³] is the same expression in space.

What it is not:

* It is not the heat that reached the temperature field. Each element source goes to its nodes in
  equal shares. The share on a node with a fixed temperature (the top surface; a pinned bottom node)
  never enters the internal energy.
* It is not an internal source. It is melt enthalpy delivered to the solid field; the companion
  debit of the melt is not booked.

Limits:

* A remesh zero-fills the Darcy flux, and `update_temperature` runs before it is filled again. Each
  remesh thus drops about one step from the ledger.
* It is a floating-point reduction, like the melt ledger: not bit-comparable across OpenMP thread
  counts.

### `st_`: state at the frame

| Column | Meaning |
|---|---|
| `st_phi_min`, `st_phi_max` | porosity range over the elements |
| `st_pf_min[Pa]`, `st_pf_max[Pa]` | fluid-pressure range over the elements |
| `st_pc_absmax[Pa]` | largest absolute compaction pressure |
| `st_divq_absmax[1/s]` | largest absolute `div(q)` |
| `st_vd_absmax[m/s]` | largest Darcy velocity over the nodes |
| `st_vap_total` | cavitation void volume, `sum(phi_vap*vol)` |
| `st_n_wet` | elements with porosity above `mat.percolation_threshold` (undamaged value) |

### `lim_`: limiter counts

The number of elements **at** each limiter at the frame. A saturated limiter is a stabilizer that
overrides the physics, so these counts are the health record of a run.

| Column | Limiter |
|---|---|
| `lim_phi_bound` | porosity at `mat.porosity_min` or `mat.porosity_max`. Under rock melting only the elements exactly at a bound count, because melting and freezing can move `phi` past a bound with no limiter. |
| `lim_dvf_sat` | `abs(div(q)*dt) >= control.compaction_eigenstrain_max`, the threshold of the eigenstrain clamp. Counted over all elements; the clamp itself skips the top row. Always 0 under `control.compaction_yp_pair`, where the clamp does not exist. |
| `lim_pc_sat` | `abs(P_c)` at the `control.compaction_pc_limit_ratio` clamp. A limit of 1 Pa or less (solid pressure near 0 with no `control.compaction_pc_limit_floor`) does not count. |
| `lim_hf_cap` | fluid pressure at the hydrofracture cap. Plastic rheologies only; 0 on pair elements under `mat.has_bulk_yield`, where the pair clamp replaces the cap. |
| `lim_bulk_yield` | elements the bulk yield surface clamped in the last pressure update |
| `lim_frame_hold` | pair elements the frame cap held (no viscous compaction) in the last pressure update |
| `lim_cavit` | elements with vapour porosity above 0 after the last pressure update |

The writer derives the criteria of `lim_dvf_sat`, `lim_pc_sat` and `lim_hf_cap` again, with the same
reference pressures as the kernel. A change of a clamp in the kernel needs the same change in the
writer.

### `res_`: resolution monitors

| Column | Meaning |
|---|---|
| `res_dc_h_min` | minimum over the percolating elements of the local compaction length over the element size, `delta_c(phi, zeta_eff)/h` |
| `res_dc_h_melt` | the melt-weighted mean of the same ratio, with weight `max(phi - mat.porosity_min, 0)*vol` |
| `res_pe_fmax` | with conduction on: largest cell Peclet number of the melt-borne heat advection, `rho_f*cp_f*abs(q)*h/k_mix` (`cp_f` = `mat.fluid_heat_capacity`). Above about 2 the centered Galerkin term is under-diffused. With conduction off (advection-only mode): the advective Courant number, because the artificial diffusivity then fixes the Peclet number at 2. |
| `res_cb_rms` | the element-scale pressure checkerboard |

#### `res_dc_h_min` and `res_dc_h_melt`

Channels have the width `delta_c/sqrt(R)`. The ratio `delta_c/h` says how many elements resolve the
compaction length. `cf_delta_c` and `cf_dc_elem_size` (`compaction_flow.hpp`) give the formula and `h`;
the `delta_c` mesh-refinement metric (`remeshing.cxx`) uses the same two functions.

**In a run that channels, read `res_dc_h_melt`.** `res_dc_h_min` is a raw minimum. Channels drain the
regions between them to `mat.porosity_min`, where `delta_c ~ phi^((n - m)/2)` collapses (`n` = `mat.permeability_exponent`, `m` = `mat.compaction_viscosity_exponent`).
That pins the minimum below the legality floor of 3 at any affordable resolution. `res_dc_h_min`
only shows that drainage reached the floor.

Limits of `res_dc_h_melt`:

* A weighted mean can be above 3 while a part of the melt is far below it. When that matters, use the
  melt-weighted percentile.
* 3 is the hard floor. The converged value is 8 (Connolly & Podladchikov 2007; Dohmen & Schmeling
  2021). Say which bound you mean.

#### `res_cb_rms`


It is 0 when no element was checked: none at the floor (a `mat.visc_fixed` matrix above
`mat.min_viscosity`), or the row after a remesh in a run without melting, where the element
reference pressure is 0 until the next step.

### `sol_`: solver work since the last frame

| Column | Meaning |
|---|---|
| `sol_nsub_demand_fmax` | largest uncapped substep demand, `ceil(dt/(0.9*dt_cf))`. A value above `nsub` means `control.compaction_substep_max` cut it and the pressure row ran above its CFL limit. 0 under `control.compaction_substep_max = 1`. |
| `sol_pt_resid_pf_fmax` | largest fixed-point residual of the last PT sweep for the fluid pressure, `norm(pf^k - pf^(k-1)) / norm(pf^k - pf^0)`. Under `control.compaction_pressure_solver = anderson`: the largest residual of a converged Anderson solve. |
| `sol_pt_resid_ps_fmax` | the same for the stress trace the pair writes back, from the PT sweeps only. 0 without the pair. |
| `sol_mu` | contraction ratio of the PT sweeps, `norm(pf^k - pf^(k-1)) / norm(pf^(k-1) - pf^(k-2))`, at the last sweep of the substep that set `sol_pt_resid_pf_fmax`. The residual after `n` sweeps is about `mu^(n-1) (1-mu)/(1-mu^n)`. |
| `sol_sweeps_fmax` | most PT sweeps of one substep: `control.compaction_pt_sweeps` unless `control.compaction_pt_sweeps_max` is set; 0 on the single pass; Anderson iterations under `control.compaction_pressure_solver = anderson` |
| `sol_cfl_eff_fmin` | smallest `control.compaction_cfl_factor` the residual guard put in use. Equal to `control.compaction_cfl_factor` while the guard has never cut it; a cut value stays in use across frames. |
| `sol_noconv_fmax` | largest number of elements, in one substep, whose effective-pressure solve ended without convergence |
| `sol_nonmono_fmax` | largest number of elements, in one substep, whose effective-pressure root is on the non-monotone branch. Above 0, the tensile datum drove the solve past its uniqueness bound. |
| `sol_aa_solves_fcount` | Anderson solves |
| `sol_aa_iters_mean` | mean map evaluations per Anderson solve |
| `sol_aa_fallback_fcount` | Anderson substeps that did not converge and that the Picard path did again; 0 under `picard` |
| `sol_aa_fb_substeps_fcount` | Picard sub-substeps of those redone substeps. Divide by `sol_aa_fallback_fcount` for the mean. |

`sol_sweeps_fmax` is a maximum: one failed Anderson solve puts it at `control.compaction_aa_maxit`. The
`sol_aa_*` columns give the real work.

### `nmd_`: NMD sub-patch penalty

`control.nmd_stab_modulus`. The penalty stress is a force only and never enters the stress field, so
no other column or output field shows it.

| Column | Meaning |
|---|---|
| `nmd_sig_max[Pa]` | largest penalty stress |
| `nmd_n_armed` | elements where the penalty acts |

### `mk_`: markers

| Column | Meaning |
|---|---|
| `mk_solid` | markers of `mat.mattype_solidified_melt` generated where melt consolidated; 0 when that material is not set |

## Porosity update and ledger closure

The liquid balance of a volume that moves with the solid is

```
D_s phi/Dt = -phi*div(v_s) - div(q) + Gamma_v
```

The code splits it into two parts. Each part keeps the melt volume `phi*V` exact.

* Transport, on the frozen mesh of each (sub)step: `update_porosity` (compaction_flow.cxx) applies
  `-dt*div(q) + dt*Gamma_v` and the clamps. It changes `sum(phi*vol)` only by the boundary flux
  (`led_outflux`), the sources (`led_source`, `led_rock`) and the clamps (`led_clamped`, `led_clip`).
* The mesh move: `cf_scale_porosity_by_volume` (compaction_flow.cxx) runs in `update_mesh`
  (dynearthsol.cxx) right after `update_element_volumes`. It sets `phi *= volume_old/volume`, so
  each element keeps `phi*V`. This is the `-phi*div(v_s)` term. The code uses the exact volume
  ratio, not the rate `-phi*edvoldt*dt`: `edvoldt` is the NMD patch average and does not keep `phi*V`.
* The floor: when a dilation takes `phi` below `mat.porosity_min`, the scaling raises it to the floor
  (an element already below the floor keeps its own value). `NMD_stress` reads `phi < porosity_min`
  as frozen, so the floor must hold here. The melt the floor adds books in `led_voladv`
  (`LED_VOLADV`), so `led_clamped` stays the transport's clamps.
* Top elements: `correct_surface_element` (bc.cxx) scales `volume_old` by the surface move's growth.
  `surface_processes` ends with `restore_top_volumes`, so the swap in `update_mesh` hands that volume
  to the scaling. The scaling then covers only the solid's own deformation. `correct_surface_element` books the melt of the surface move at constant
  `phi` in `led_voladv`. An extruded deposit carries no melt, so a growing top element under
  `bc.surface_extrusion` is diluted by its growth first.
* `relax_base_datum` (bc.cxx) divides `phi` by its volume ratio. It keeps `phi*V` and books nothing.

So `led_voladv` holds only the surface moves and the floor. It is 0 with `surface_process_option = 0`
and no floor event. Without remeshing, the closure residual is round-off.

Limit: `phi*V` is the liquid volume, but the pair stores pf with `S_f = phi*beta_f`, so the liquid
also changes volume by `-phi*beta_f*dpf/dt`. The update does not carry that term. With
incompressible grains (alpha = 1) the exact balance is `D_s phi/Dt = (1 - phi)*div(v_s)`; the
difference is `div(v_s) + div(q) = -phi*beta_f*dpf/dt`. It matters where pf changes fast without
drainage (undrained loading, the startup of a no-flow column), not in quasi-steady percolation.
Commit "feat: couple pf to the stress by fixed-stress, undrained or the Y&P pair"; A/B checker
analysis/examples/490.

## A new column

1. Put a `cf_int` or `cf_real` call into the group of the column in `Output::write_cf_budget`.
   The call gives the name, the format and the value together.
2. Use the group prefix and, for a since-the-last-frame value, the suffix.
3. Clear a since-the-last-frame accumulator where the writer clears the others (`Output::_write`).
4. Put a new running total into the checkpoint (`Output::write_checkpoint_arrays`) and into the
   restart reader (`dynearthsol.cxx`).
5. Give a new slot of the melt ledger its side in `heat_melt_debit` or `heat_melt_bnd`, and its
   place in the closure of the check scripts (`benchmarks-cores/compaction-flow-tests/cf_*_check.py`, `SLOTS`).
6. Add the column to this file.
7. `CF_LINE_MAX` (`output.cxx`) must stay above the length of the header and of a row. The writer
   stops the run when it is not.
