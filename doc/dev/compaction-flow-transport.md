# Darcy transport of melt (compaction flow)

How `control.porosity_evolution_option = 3` moves melt: the permeability law, the one-way
percolation gate, the routed clip, the facet gate and the plastic damage that lowers the
threshold. The heat the melt carries is in `compaction-flow-thermal.md`; the `.compaction` columns in `compaction-flow-log.md`;
the gate cases in `compaction-flow-tests.md`, section 3.7.

## 1. Permeability law

`mat.permeability_evolution_option = 3` is the compaction-flow law. It and option 3 of porosity
require each other (`validate_parameters`). `cf_permeability` (compaction_flow.hpp):

```
k = k0 * max(phi - phi_ce, 0)^permeability_exponent * k_a^D,
k0 = hydraulic_perm / (permeability_reference_porosity - percolation_threshold)^permeability_exponent
```

- `phi_c` = `mat.percolation_threshold` (default 0 = no threshold). `phi_ce` is the
  damage-lowered value of section 4; without damage `phi_ce = phi_c` bit for bit.
- Each list takes one value for all materials under compaction flow; readers take entry 0.
- At or below `phi_ce`, `k = 0`: the melt is disconnected and drives no flux.
- `n = 3` takes a fast path (two multiplies). Two twins keep `std::pow` for bit-identity with
  older pins: `cf_delta_c_bg` and the base-inflow BC in `compute_darcy_flux`. Change all three
  together.
- `compute_darcy_flux`: element flux `q_e = -(k/eta_f) grad(psi)` from the nodal potential, then a
  volume-weighted projection to the nodes (`var.darcy_flux`). The P1 divergence of that nodal flux
  is the transport source.

## 2. The one-way gate and its floor

```
cf_gate_floor = max(porosity_min, phi_ce(D))
```

At or below its floor an element may only gain melt. `k = 0` stops it driving flux, but the
nodal projection spreads a percolating neighbour's gradient over the shared nodes, so its
`div(q) > 0` is still reachable. The gate stops that drain. Both halves give "in, not out".

Readers of the floor, all with the same per-element `D`:
- the plain-path clip in `compute_divq` and `route_lower_clip`;
- every rule of `compute_divq_facet` (section 5);
- the melt-borne heat gate in `temperature_step` (`compaction-flow-thermal.md`, section 3).

## 3. The routed lower clip (gate off)

With `control.compaction_facet_gate = no`, `compute_divq` (Pass A) clips the raw element divergence:
`div(q) >= 0` is cancelled at or below the floor; `div(q) < 0` is cancelled at `phi >= porosity_max`.
The plain clip creates melt: the gated element keeps its melt while its neighbours still import
it (`.compaction led_clip`).

`route_lower_clip` charges each gated element's cancelled corner outflow to the ungated
elements that share the node, by volume, before the smoother. Then the NMD smoother
(`smooth_elem_field`) runs on the result.

- The trap stays soft: the smoother hands part of the cancelled outflow back. Only `k = 0` is exact.
- Never re-clip the smoothed field. A clip after the smoother re-injects a divergence jump at the
  `1/S_f` amplifier and seeds a pf checkerboard (DEV tried note in `compute_divq`).
- Gate case: `test-cf-route-tiny.cfg` with `cf_route_clip_check.py`.

## 4. Plastic damage D

`mat.damage_strain_scale` (eps_D, default 0 = off). `update_cf_damage` (compaction_flow.cxx) runs once per
mechanical step after `update_stress`, with the mechanical dt, before the subcycle:

```
D <- 1 - (1 - D exp(-dt/tau_h)) exp(-delta_plstrain/eps_D)
phi_ce = phi_c - (phi_c - phi_cd) D                       (cf_phi_c_eff)
```

- `tau_h` = `mat.damage_heal_time_in_yr` (default 1e4). `phi_cd` =
  `mat.percolation_threshold_damaged` (default 1e-3, the crack-percolation fraction in salt).
- Each factor is exact, so `D` stays in [0, 1] at any dt. Off the surface,
  `D <= 1 - exp(-plstrain/eps_D)`; `cf_damage_check.py` asserts it.
- Why a healing driver: an accumulated-strain driver either opens the lid after the
  overpressure is spent, or opens the far-field crust for good after the onset transient. A
  healing driver opens the actively yielding lid and lets transient damage close.
- `D` changes connectivity only. Porosity, strength and the dyking bound do not read it, so no
  plastic effect counts twice. Volume changes by fluid inflow only.
- Readers of `phi_ce`: Darcy `k`, the base-inflow twin, the gate floor and routed clip, `dt_cf`
  (`cf_pf_diffusivity`), the `.compaction` dc_h columns, the MMG dc metric and the melt refinement
  (`melt_phi_c`, remeshing.cxx).
- Readers that keep the intact `phi_c`: the effective-stress yield shift (rheology.cxx),
  `cf_delta_c_bg`, `.compaction st_n_wet` and input validation. So a damaged sub-threshold element
  conducts melt, but its pf does not unload its frictional confinement.
- State: `var.cf_damage`. Saved as `damage` when armed; a restart frame without it warns
  and starts at `D = 0`. NN-remapped like plstrain; zero on pristine side-inflow elements
  (remeshing.cxx); diluted by a surface deposit like plstrain (`correct_surface_element`).
- Base inflow follows `D`: the reservoir twin in `compute_darcy_flux` takes the threshold of the
  base node's support, with `D` volume-averaged like `phi_n`. With the intact threshold a
  yielding base conducted much more than the BC supplied, and the phi pin made up the rest.

### 4.1 The enhancement k_a

`mat.damage_permeability_factor` (k_a, default 1 = off). `cf_damage_perm(k_a, D) = k_a^D` scales
`k` in the same readers as `phi_ce`.

- For small `D` it is `exp(beta eps_pl)` with `beta = ln(k_a)/eps_D`; it saturates at `k_a`.
  `k_a = 1e3` with `eps_D = 1e-3` gives `beta` about 6900 (Rutqvist et al. 2009: 7000).
- What sets k_a: a fracture set of spacing `s` with the melt in it gives `k = s^2 phi^3 / 12`
  (cubic law), so `k_a = s^2 / (12 hydraulic_perm)`. This is a constant only for `n = 3`. Pick
  `s`, set `k_a`, and check that `ln(k_a)/eps_D` is near a measured `beta`. A spacing below one
  grain gives no fracture set, so physical values are about 100 or more.
- `s` is a sub-element property. One fault per element gives a huge `k_a`: channel flow, not
  Darcy flow.
- Stale substep limit: `compute_dt` refreshes `dt_cf` every 10 steps, and `k` can rise by
  `k_a^dD` inside that window. `update_cf_damage` returns the largest `k_a^dD` of the step, and
  the main loop divides `var.dt_cf` and `var.dt_compaction_diff` by it. No new state. It is
  conservative: the maxima of different elements multiply.
- First model test: `benchmarks-cores/compaction-flow/lpl-rifting-evp-ka10-2d.cfg` (k_a = 10,
  a test value; its header has the comparison).
- Gate: `test-cf-damage-ka-tiny.cfg` with `DES_KA_REF`: sub-threshold flux at least 5x the
  damage-tiny pin's.

## 5. The facet gate (control.compaction_facet_gate)

For linear simplices the P1 divergence of the nodal flux is exactly a sum of conservative facet
fluxes. `compute_divq_facet` gates those facets instead of the element divergence:

```
F_i = A_i n_i . mean(q_n on facet i) = -V grad N_i . (Q - q_i),   Q = sum of e's nodal q
```

- The facet table `var.cf_face_nb` / `cf_face_loc` (`create_face_neighbors`, mesh.cxx) holds
  the neighbour across facet i (opposite node i): -1 on a boundary, `-2 - s` on top facet `s`.
  It is rebuilt at init, restart and remesh under compaction flow.
- Pass 0: the owner (the lower element id, or the only side) computes each facet once; the
  other side reads the exact negation (`cf_facet_of`), so both sides agree on the exporter.
- Rules in `cf_facet_flux`, in order: the one-way surface valve on top facets (no inflow);
  the ceiling (no flux into an element at `phi >= porosity_max`); the gate (no flux out of an
  element at or below its floor). A boundary inflow passes.
- The exporter's state decides. There is no upwinded mobility and no cell-centred two-point
  flux: the flux is still the projected nodal flux, split onto facets.
- Pass 1, positivity limiter: an ungated element exports at most its melt above `porosity_min`
  in this (sub)step. If `out * dt > (phi - phi_min) V`, its outgoing facets are scaled by one
  factor `a` (Skamarock 2006 outflow scaling). The neighbour's import uses the same factor, so
  the transport stays conservative. `a = 1` where it does not bind.
- Two rows (Pass 2): the pf row `var.divq` takes the plain smoother, because it is the only
  coupling of undrained (`k = 0`) cells to their neighbours. The phi row `var.cf_divq_phi`
  takes `smooth_elem_field_masked`: gated or limited elements keep their facet divergence;
  the smoother would undo the limit. `update_porosity` moves phi by the phi row.
- The ceiling is the facet rule plus the `porosity_max` clamp in `update_porosity`. The clamp
  removes an importer's overshoot and the smoother's lift; it is not conservative.
- Why no import limiter at `porosity_max`: it cut fluxes that the nodal Darcy field still drove,
  and a melt-fed pond at `phi_max` ran away (commit "feat: facet gate on by default; sealed
  barrier and limiter retired").
- Extrusion coupling: Pass 2 writes each top facet's gated outflux to `surfinfo.cf_qtop`.
  `update_porosity` books a `1/NDIMS` share per top node as volume in `hmelt_extr`, and
  `surface_processes` (bc.cxx) turns it into a height with the node's horizontal share. The
  deposit is then exactly the melt the transport released, for any tilt.
- Default: a defaulted flag resolves to on with compaction flow, `phi_c > 0` and
  `porosity_min < phi_c`, and off elsewhere. A startup note says when the default armed it.

## 6. Damage and the facet gate together

- Every facet rule keys on the gate floor `max(phi_min, phi_ce)`, never on the intact `phi_c`.
  An element with `phi_ce < phi <= phi_c` has `k > 0` and must drain.
- Why: keyed on `phi_c`, the old exporter cap, limiter band and phi-row mask shut a drained
  damaged vent, and melt piled up at the left wall of `lpl-rifting-evp-ka10-2d` (commit "fix: key
  every facet-gate rule on the damaged gate floor").
- The limiter's room is `phi - phi_min`, not `phi - floor`. Room above the floor moved intact
  cf-t0 cases (DEV tried note in `compute_divq_facet`). Draining below the floor in one step
  only gates the element in the next step.
- `cf_facet_gate_check.py` checks the no-loss rule against `phi_c`. It does not apply to
  damaged elements, so the gate + damage case uses `cf_damage_check.py` (cf-t0 item 18).

## 7. Ledger slots

`update_porosity` sums per (sub)step; full definitions and the closure are in `compaction-flow-log.md`.
- `led_outflux_raw`, `led_clip`: from `cf_divq_raw` and `cf_divq_clip`. On the plain path the
  clip and routed clip are the `led_clip` source. Under the facet gate both carriers hold the
  gated divergence: `led_clip` stays 0 and `led_outflux_raw` is the gated boundary flux.
- `led_outflux`: from the row that moved phi (smoothed `divq`, or the phi row).
- `led_clamped`: the `porosity_min` and `porosity_max` clamps. Under the facet gate it is mostly
  the non-conservative ceiling.
- `led_extruded`: under the facet gate it equals the top-facet outflux to round-off.

## 8. Input checks (validate_parameters)

- `percolation_threshold` in `[0, porosity_max)`.
- Facet gate, explicit yes: needs `phi_c > 0` and `porosity_min < phi_c`, so it cannot run with
  `mesh.mmg_dc_nodes`. With compaction flow off, an armed gate is an orphan and stops the run.
- `damage_strain_scale >= 0`; `> 0` needs a plastic rheology (`rh_plastic`, checked after the
  rheology is parsed) and `phi_c > 0` or `k_a > 1`.
- `damage_permeability_factor >= 1`; above 1 it needs `damage_strain_scale > 0`.
- With `phi_c = 0` and damage on, `phi_cd` is set to 0 (a note if a nonzero value was set): a
  nonzero `phi_cd` would raise the threshold with damage. Else `phi_cd` must be in `[0, phi_c)`.
- `damage_heal_time_in_yr > 0`.

## 9. Known limits

- The pf row leaks pressure into gated cells through the plain smoother. The pf row books an
  outflow that the phi row does not make, so gated cells next to draining ones can feel suction.
- The solid eigenstrain and the `compaction_dphi_frac` cap read the pf row (`var.divq`), not the phi
  row, which is sharper where the gate bites.
- The ceiling is not conservative (section 5).
- Percolating exporters are not limited: an element just above `phi_c` can undershoot below it
  in a substep; then the gate holds it.
- An unlimited element near `porosity_min` can take a smoothed row that drains it past the clamp
  (cf-t0 item 19; tolerance 2e-7 of the melt).
- Sources (the conversion source, rock freezing, deposit dilution) can take an element past its
  floor or `porosity_min`: "the clamp creates no melt" holds for transport only.
- The invasion rate into a gated element is the nodal rate.
- The `porosity_min < phi_c` requirement rests on the old `phi_c`-keyed mask. The mask now holds
  every gated element, so it may be obsolete; untested (DEV open note in `validate_parameters`).
- Damage: `delta_plstrain` in a localized band scales about `1/h`, so `eps_D` depends on the mesh.
  `D` uses the total plastic strain (no tensile split). `k` stays isotropic, with no closure
  under normal stress; healing time only.
- The base-inflow twin uses `k_a^(mean D)`, below the mean of `k_a^D` (convex).
- `dt_tadv` reads the lagged Darcy flux, which also jumps by `k_a^dD`; the stale-limit
  correction of section 4.1 does not reach it.
- Surface elements: `surface_plstrain_diffusion` decays plstrain but not `D`, so the growth bound
  of section 4 excludes them.
