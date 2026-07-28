# Reference pressure: the rule, its builders and its readers

The reference pressure is the background compression that the initial stress starts from. It is
also the gauge that the remesh and the compaction flow (compaction flow) kernels subtract before they interpolate or
take a gradient. Master owns the rule (`ref_pressure`, `SurfaceTopo`, `SurfaceReference`,
`update_ref_pressure_e`). This branch adds `ref_pressure_option` 3 and 4, the per-step instance
`var.surf_ref`, and the compaction-flow readers. "Branch" and "master" below mark who owns a site.

## 1. `ref_pressure(param, z)` (matprops.cxx)

`depth = -z`. The option is `control.ref_pressure_option` (input check: 0-4).

| option | profile | z > 0 (above the datum) | owner |
|---|---|---|---|
| 0 | `rho0[mattype_ref]·g·depth`; with `has_hydraulic_diffusion` the density is porosity-mixed with `fluid_rho0` | linear, negative | master |
| 1 | PREM table (`get_prem_pressure`) | 0 (`depth <= 0` guard) | master |
| 2 | modified PREM (`get_prem_pressure_modified`) | 0 (same guard) | master |
| 3 | lithostat with a linear geotherm: `rho0·g·depth·[1 − α(T_top − 273) − α(T_bot − T_top)·depth/(2·zlength)]` | 0 (`depth <= 0` guard) | branch |
| 4 | two layers: `rho0[0]` above `zlength/2`, `rho0[1]` below | linear, negative | branch |

All options give 0 at z = 0. Options 0 and 4 are smooth through the datum. Options 1-3 have a
slope kink there. Section 5 gives why the function stays as it is.

`loading_water_pressure(param, z_surf)` (matprops.cxx) is the water column above a surface at
`z_surf`: `sea_water_density·g·max(surf_base_level − z_surf, 0)`, and 0 without
`bc.has_water_loading`.

## 2. `SurfaceTopo` and `SurfaceReference` (geometry.hpp, geometry.cxx)

`SurfaceTopo::build` takes the top nodes (`var.bnodes[iboundz1]`), sorts them by x and stores the
profile `z_surf(x)` (3-D: a raster on an (x, y) grid). Then it tabulates the attenuated relief
`h_eff(x, d) = Σ w_m a_m e^{−k_m d} cos(k_m (x − x0))`, with `{a_m}` the DCT-I series of the profile
and `k_m = π m / L` (3-D: `|k| = π·sqrt((m/Lx)² + (n/Ly)²)`). `e^{−k d}` is the mean-stress kernel
of a harmonic load on an elastic half-space. The k = 0 mode (a uniform shift) does not attenuate.
Grid limits: `NG_MIN`/`NG_MAX` (2-D 65/257, 3-D 33/97) and `NDG = 65` sqrt-spaced depth rows.

- `elev(p)`: `z_surf` at p (0 when the instance is off).
- `zeff(p)`: the depth coordinate for SOLID references. Off: `z`. Columnar (`elev_only`):
  `z − z_surf`. Attenuated: `z − h_eff(x, d)` with `d = z_surf − z`; at or above the surface
  (`d <= 0`) it is `z − z_surf`, so a surface node gets `zeff = 0` exactly.
- `build(..., elev_only)`: profile only, no table. Fluid columns and the phase-change rules use it.
- `build(..., water_depth)`: profiles the water depth `max(surf_base_level − z_surf, 0)` instead.
  A dry surface leaves the instance off.

`SurfaceReference` holds two instances, `rock` and `water` (`water` only with
`bc.has_water_loading`). Its rule is

```
SurfaceReference::pressure(p) = ref_pressure(rock.zeff(p))
                              + sea_water_density·g·( d > 0 ? water.heff_at(p, d) : water.elev(p) )
```

with `d = rock.elev(p) − z`. The water load attenuates with depth exactly as the relief does.
`update_ref_pressure_e(param, var, [surface,] ref_pressure_e)` evaluates this rule at each element
centroid. The form without `surface` builds a local instance on the current mesh.

When each one is built:

| moment | what is built | where |
|---|---|---|
| init | `var.surf_ref->build`, then `var.ref_pressure_e`; under gravity `var.side_reference` = a copy of `var.surf_ref` | `init_fields` (dynearthsol.cxx; the copy is master's, the shared instance branch) |
| restart | `var.ref_pressure_e` from a local build; `var.side_reference` from the checkpoint record "side wall support reference" (empty after `utils/convert_checkpoint.py`: built below the frame's surface) | `restart` (dynearthsol.cxx, master) |
| each step, compaction-flow only | `var.surf_ref->build`, then `var.ref_pressure_e`, after `update_elem_centroid` | main loop (dynearthsol.cxx, branch) |
| remesh | `surface_old` on the old mesh for `center_stress_to_ref`; `surface_new` on the new mesh for `restore_stress_from_ref` and `var.ref_pressure_e` | `remesh` (remeshing.cxx, master) |
| frame write | `var.ref_pressure_e` from a local build, after the write | `Output::write`, `Output::write_exact` (output.cxx, master) |

`var.surf_ref` is stale between a remesh and the next step. The one compaction-flow call in that window,
`apply_pf_top_bc(..., nullptr)`, builds its own `elev_only` surfaces. `var.surf_ref` is not rebuilt at
restart; the first compaction-flow step rebuilds it. `var.side_reference` is the only instance that keeps the
INITIAL surface for the whole run.

Output: with `sim.has_derived_fields` and `reference-pressure` in `sim.derived_fields`,
`write_derived_fields` (output.cxx) writes "reference pressure": the rule at the frame's own
centroids, below the frame's own surface. The overpressure is `−(stress·I)/NDIMS` minus it.
`2vtk.py -u` cannot add it later.

## 3. Readers

| consumer | function | reference read | owner |
|---|---|---|---|
| initial stress | `initial_stress_state` (ic.cxx) | `ref_pressure_e` | master |
| Winkler base | `initial_stress_state` → `compensation_pressure`, read by `apply_stress_bcs` (bc.cxx) | `ref_pressure(−zlength) + loading_water_pressure(0)`: a rock surface at z = 0; the melt correction is branch | master (+ branch) |
| side-wall support | `apply_stress_bcs` (bc.cxx) | `side_reference->pressure`; above the initial surface and below the sea, the water only | master |
| remesh stress round trip | `center_stress_to_ref`, `restore_stress_from_ref`, `spr_node_to_elem` (geometry.cxx) | `surface_old` / `surface_new`; unchanged elements keep the old value (`spr_p_ref_old`) | master |
| remesh pf round trip | the same three functions, `fluid_pressure` and `pf_n` | same as the stress, opposite sign (pf is compression-positive) | branch |
| compaction-flow pf IC | `initial_compaction_flow_state` (ic.cxx) | `ref_pressure_e` (`ic.pore_pressure_option = 3`) or `cf_pf_datum` | branch |
| Darcy centering | `compute_darcy_flux` (element residual), `build_cf_psi_ref` (nodal add-back) (compaction_flow.cxx) | `ref_pressure_e`; `surf_ref->pressure` at the nodes | branch |
| attractor P_s | `compute_compaction` (compaction_flow.cxx), off the pair (`ps_from_ref`) | `ref_pressure_e` | branch |
| pair band datum P_y0 | `evolve_pore_pressure_body` (compaction_flow.cxx) | `(1 − φ)(ref_pressure_e − cf_pf_datum)`, floored at 0 | branch |
| hf-cap floor, top pin | `evolve_pore_pressure_body`, `apply_pf_top_bc` (compaction_flow.cxx) | `cf_pf_datum` with `surf_ref->rock/water.elev` | branch |
| compaction-flow budget and probe | `Output::write_cf_budget` (local `SurfaceReference`), `write_cf_probe` (compaction_flow.cxx) | the kernels' twins | branch |
| base datum reset | `relax_base_datum` (bc.cxx) | raw `ref_pressure(zc) − ref_pressure(zc − dzc)` | branch |
| phase-change rules 1, 101 | `MarkerSet::get_ZPT` without a topo (markerset.cxx) | raw `ref_pressure(Z)` | master |
| phase-change rules 3 | `MarkerSet::get_ZPT` with a topo (`phase_change_pressure_option = 1`) | `ref_pressure(min(0, zeff)) + loading_water_pressure(elev)`, columnar | master |

## 4. Water loading

With `bc.has_water_loading` four parts must agree.

- Traction (`apply_stress_bcs`, master): on z1 the facet gets `sea_water_density·g·(surf_base_level − z)`
  at its live height, compression only (`facet_pressure_weights`, or `p < 0 → 0`).
- Initial stress (master): `−ref_pressure_e`, whose water term equals that traction at the surface.
- `compensation_pressure` (master): the Winkler base adds the water above z = 0.
- compaction-flow fluid datum (branch): `cf_pf_datum(d, z, elev, h_w) = rho_w_g·h_w − rho_f_g·(z − elev)`, with
  `h_w = surf_ref->water.elev` (columnar) and `rho_w_g = sea_water_density·g`.

Why the fluid datum carries the water head. Take a seafloor under a water column `H`, and a point at
depth `d` below it. The total vertical stress is `ρ_w g H + ρ_s g d`. The pore fluid connects to the
ocean, so `p_f = ρ_w g H + ρ_f g d`. The effective stress is `(ρ_s − ρ_f) g d`: the buoyant
overburden, 0 at the seafloor. A fluid datum hung at zero gauge from the seafloor would give the
seafloor an effective stress of `ρ_w g H`. That over-consolidates the top by the full ocean
column: it suppresses hydrofracture and biases the attractor. With the water head in
`cf_pf_datum`, `ref_pressure_e − pf_pin` is 0 at the seafloor, and P_y0 is the buoyant overburden.

Note the two densities: the column above the seafloor uses `sea_water_density`, the pore column below
uses `cf_rho_f` (`mat.fluid_rho0`). Below a laterally varying seafloor, the solid water term
attenuates and the fluid `h_w` does not; their difference is the spread of the water-load anomaly.

## 5. Why `ref_pressure` has no clamp

In the centering sites the reference is a gauge, not a physical pressure. `center_stress_to_ref`
subtracts it, the SPR fit and the interpolation move the small residual, and the restore adds it
back. `compute_darcy_flux` subtracts `ref_pressure_e` per element and adds the analytic nodal value
back. Only the residual passes through the lossy projection, so the reference must be smooth.

Linear options (0, 4) continue through z = 0 without a kink. A clamp puts a slope-ρg kink into the
domain along the line where the argument crosses 0. The SPR patch fit then gets an `O(ρg·z_top)`
error. The Darcy chain gets a jump in q across an element row: a standing `div(q) ≠ 0`, which φ
integrates. In the top-node pin, `max(0, ·)` is convex: the vertex mean of clamped nodal values
exceeds the clamped centroid value, so a clamp makes the tension bias it should prevent.


The surface-relative `zeff` keeps most arguments at or below 0: a surface node gets 0, and a point
under the columnar profile gets `z − z_surf < 0`. Under the attenuated table, a point just below a
steep, narrow peak can get `zeff > 0` (`z_surf − h_eff` grows faster than `d`). There options 1-3 still
put their kink inside the domain.

## 6. Known limits

- **`relax_base_datum` on raw z (branch).** The shift reads the raw-z difference, not the
  `SurfaceReference` difference that the remesh round trip uses; it omits the attenuation change and
  the water term. Its band is at the base, so the error is second order.
- **Master's raw-z callers, out of this branch's scope.** `MarkerSet::get_ZPT` without a topo (phase-change
  rules 1, 101) reads `ref_pressure(Z)` at absolute Z. `compensation_pressure` assumes the rock surface at
  z = 0. `initial_stress_state_1d_load` (ic.cxx) is dead: its only call in `init_fields` is commented out.
