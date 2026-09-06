# Compaction flow: boundary rows

The compaction-flow rows at the top and the base: what the code does now, and why. Code comments
point to its sections. Development branch only; it leaves the tree at graduation. The side walls
are strict no-flux for the Darcy flux in every mode (`darcy_flux_bc_node`).

## 1. One fluid reference column (`CfDatum`, `cf_pf_datum`)

Every site that needs the hydrostatic pore pressure reads one function (compaction_flow.hpp):

    surface-hung:  pf = rho_w*g*h_w - rho_f*g*(z - elev)

- `elev`: the current surface above the point (`SurfaceTopo`); `h_w`: the water depth above it
  under `bc.has_water_loading`, else 0.
- Readers: the hydrostatic pf IC (`initial_compaction_flow_state`, ic.cxx), the free-surface pin
  (`apply_pf_top_bc`), the pair's band pin and drained datum (`evolve_pore_pressure`), the
  hydrofracture cap floor `pf_hyd` and its output twin (`write_cf_budget`, output.cxx).
- One function keeps the band pin bit-equal to `apply_pf_top_bc`. `cf_datum_setup` builds the
  struct once per caller; GPU kernels take it `firstprivate`.

## 2. The free-surface band and its pf pin

The band is `var.top_elems` (the support of the BOUNDZ1 nodes, `var.is_top_elem`).
- `apply_pf_top_bc` pins the band's pf to `cf_pf_datum` (end of `evolve_pore_pressure`, after
  a remesh). Unpinned, band pf runs away from the stress-fed `pf_target` via `1/S_f`.
- Base and side walls are not pinned: a pin against the evolved interior pf makes a spurious
  normal gradient; no-flux gives `d(psi)/dn = 0`.
- The Darcy flux at a top node is a one-way valve: outflow only (`darcy_flux_bc_node`). Under
  `control.compaction_facet_gate` the same valve acts per top facet (`cf_facet_flux`, code <= -2).
- Under the pair the band's fluid row is the pin and its solid row relaxes toward the drained
  datum `P_y0 = max(0, (1-phi)(ref_pressure_e - pf_pin))`. `apply_pf_top_bc` is then a no-op.
  See `doc/dev/compaction-flow-yp-pair.md` §4.

## 3. Porosity pins (`bc.fix_top_porosity`, `bc.fix_bottom_porosity`)

Both pins write the background `phi0` (`cf_bg_phi_elem`: per material under
`ic.porosity_blob_background_mat`) into their row every (sub)step in `update_porosity`. They are
Dirichlet conditions, not conservative. The ledger books what they change.

| Pin | Row | Stage in `update_porosity` | `.compaction` column |
|---|---|---|---|
| `fix_bottom_porosity` | elements with a BOUNDZ0 node | STAGE 2 | `led_pinned_base` |
| `fix_top_porosity` | elements with a BOUNDZ1 node | STAGE 3 | `led_pinned_top` (positive = deleted) |

- The top pin runs per subcycle, after the extrusion accumulation. A target at or below the
  threshold gives `k = 0`: an impermeable lid, and melt ponds below it (warning).
- With `bc.surface_extrusion` the top pin undoes the melt-free dilution of the deposit
  (section 6.4): it acts as a melt source, and part of that melt erupts again (warning).
- A pin target outside `[porosity_min, porosity_max]` is refused: the pin and the transport
  clamp would fight. Read `led_pinned_top`, not the flag.

## 4. The reservoir base (`bc.fix_bottom_porosity`)

The reservoir base is the bottom pin plus a one-way inflow:
- `darcy_flux_bc_node` keeps an upward (inflow) base component and zeroes a downward one, for
  both `darcy_flux` and `vel_d`.
- `compute_darcy_flux` overwrites the base nodes' flux with the Darcy influx
  `q_z = (perm0/eta_f) * max(phi_n - phi_c_eff, 0)^n_perm * (rho0[mattype_ref] - rho_f) * g
  * cf_damage_perm`, on `darcy_flux` only (`div q` feeds porosity and pf). `vel_d` keeps the
  valved projection, and the velocity BCs hold `vel_s`.
- Why: the pin alone is not a reservoir; a no-flux base drains a ~10 `delta_c` depletion layer.
- The influx law twins `cf_permeability` and `cf_delta_c_bg`: change all three or none.

### Buoyancy refusal



## 6. Surface extrusion (`bc.surface_extrusion`)

Melt that leaves through the free surface becomes a solid deposit, fed through the sediment
chain (node uplift, element correction, marker seeding) with no new node-motion or marker code.

### 6.1 Source

`update_porosity` adds the erupted melt per top node to `surfinfo.hmelt_extr` every pf substep
(after the async kernels' wait):
- Without the facet gate: `q_z * dt` of the nodal Darcy flux after the valve, where `q_z > 0`
  (flat-surface approximation).
- With the facet gate: a `1/NDIMS` share of each adjacent top facet's gated outflux
  (`surfinfo.cf_qtop`) times `dt`, a VOLUME. `surface_processes` divides it by the node's
  horizontal share, so the deposit is exactly the melt the transport released. A node that
  erupts with no horizontal share stops the run.

### 6.2 Conversion and spreading (`surface_processes`, bc.cxx)

- `dh_x = h_melt * fluid_rho0 / rho0[x]`, `x = mat.mattype_extrusive` (-1 = `mattype_sediment`):
  mass conservation. A vesicular deposit is a low-`rho0` material; no void field exists for it.
- Lateral spread (`mat.extrusion_spread` a in [0, 1], `extrusion_spread_sweeps` >= 1):
  `dv_n = a * sum_f w_f (mean_f(h) - h_n)`, `h_n += dv_n / sum_f w_f`, `w_f` = horizontal
  facet area / NDIMS. Conservative to round-off and positivity-preserving for `a <= 1`, so no
  CFL. `n` sweeps reach about `sqrt(a n / 2)` facets: the reach is fixed in elements, a
  regularizer that does not converge under refinement.
- `dh_x` is added to the sediment `dh`, so `apply_surface_dh` moves the nodes and accumulates
  `dhacc` as for sediment.

### 6.3 Deposit volume, markers and ledger (`apply_surface_dh`)

Per top facet: `edvacc_surf += (dh_e - dh_x) * base / NDIMS` (sediment only) and
`edvacc_extr += dh_x * base / NDIMS`. A negative `edvacc_surf` (erosion) nets against
`edvacc_extr` first, so extrusive markers follow the facet's NET growth (gross booking
compounds through `set_surface_marker`'s `V/n` under erosion).
`set_surface_marker` seeds `mattype_extrusive` markers from `edvacc_extr` on marker steps;
under `fluid_source.melting_law = katz` with `mat.rock_melt_depletion` they carry
`rock_melt_solid_depletion`. The ledger stays gross: `led_deposit` (`cf_depo_extruded`) and
`led_extruded` (`cf_melt_extruded` = deposit / density ratio). Both are attributions of
`led_outflux_raw`, not closure terms.

### 6.4 Melt-free deposit: the ledger in `correct_surface_element`

`rdv = V_post / V_pre-move` is the growth by the surface move alone (`volume_old` holds the
volume before the move, from `save_surface_element_volumes`).
- With extrusion, a growing top element (`rdv > 1`) divides `phi` by `rdv`: the deposit is
  melt-free, and the element keeps its melt volume. A shrinking one keeps `phi`, so erosion
  takes melt with the solid.
- Each top element's melt change `phi_new * V_prev * rdv - phi * V_prev` is booked in
  `led_voladv` (removed-sign) in the step of the move. Without extrusion every surface move is
  constant-`phi` and is booked the same way.

### 6.5 Heat (`mat.extrusion_temperature`, `mat.extrusion_latent_heat`)

Per top element with deposit volume `dV`:

    E = dV * rho0[x] * (L + cp[x] * (T_dep - T_e))     (sensible term 0 when T_dep < 0)

- `rho0` and `cp` are the deposit's, not the host's. `T_e` is the mean over the element's `m`
  non-Dirichlet nodes (`is_temperature_dirichlet`), which receive `E/m` each (gather over
  `var.support`). With pinned nodes in the mean the source would not vanish at `T_dep`.
- One-sided: nothing removes the erupted melt's enthalpy from the source region, because the
  fluid has no energy state. `.compaction` `heat_extruded` measures what it adds.
- Input: `extrusion_latent_heat >= 0`; `extrusion_temperature = 0` refused (negative = host
  `T`); the heat terms need `control.has_thermal_diffusion`.

### 6.6 State and restart

- `hmelt_extr`, `spread_dv`: per-step scratch, no remap, no checkpoint. `edvacc_extr`: remapped
  and rescaled like `edvacc_surf`, checkpointed as "dv surface extr" (top-facet order).
- Scalars `cf_melt_extruded`, `cf_depo_extruded`, `cf_heat_extruded`: written under the flag,
  read `has_array`-guarded (without `cf_heat_extruded` that column resumes at 0). `compare.py`
  sees none of them; `cf_extr_restart_check.py` (cf-t0 item 10) does.
- Input: needs `control.has_moving_mesh` (else `surface_processes` never runs) and
  `mattype_extrusive` in range. Gate items 9-11, 21, 23 (`doc/dev/compaction-flow-tests.md` §3.5).

## 7. Known limits

- 3-D and GPU: extrusion compiles in 3-D; its gates are 2-D CPU.
- Extrusion without the facet gate uses `q_z`, not the outward-normal flux.
- Spreading is a regularizer, not a flow law. The sensible enthalpy of boundary melt is not
  booked: the fluid carries no temperature.
- Spreading with the heat terms on a geotherm moves deposit between elements of different
  `T_e`; not tested.
- An element with two top facets sums its deposit atomically: its last bits of `dV` vary.
