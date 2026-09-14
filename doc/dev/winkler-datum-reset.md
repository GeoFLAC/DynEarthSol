# Winkler base: the datum snap and the continuous datum reset

Code: `bc.cxx relax_base_datum`, `mesh.cxx create_datum_columns`,
`rheology.cxx return_remapped_stress_to_yield` (called in `remeshing.cxx remesh`),
`remeshing.cxx flatten_bottom`. Options: `bc.datum_relax_steps`, `bc.datum_relax_depth`.

## 1. The snap transient

With `bc.has_winkler_foundation`, the base bows under its elastic support. With
`mesh.remeshing_option` 1 or 13, a remesh triggers when a base node is more than
`max_boundary_distortion × resolution` from `−zlength`, and `flatten_bottom` snaps every
base node back to the plane.

After such a remesh the velocities at every monitor point dip by up to ×0.1 within ~30–300
steps and recover over ~1,500 steps (ex. 214). The stress projection does not remove the dip.

Mechanism (near-identity remesh, 746 → 746 elements, only the base row snapped by
≤ 250 m, ex. 215):

- 92–94 % of the projection residual `|rhs|²` sits on the base row.
- Equilibrating it changes the stress of untouched interior elements by 0.8 MPa (p50) to
  3.4 MPa (p90).
- Yielding elements fall 105 → 57 → 32 within 70 steps and recover over ~1,300 steps.

The snap flattens a base that had bowed under its Winkler support. The stress that balanced the
bow stays. So the flat base is out of equilibrium by O(σ·Δz/λ), about MPa. Any equilibration
(the projection, or the ring-down without it) moves the interior stress by MPa. A shear band
at its yield surface unloads under any perturbation larger than its elastic margin. That is why
a 50 m snap dips as deep as a 250 m one. The cost belongs to the datum reset, not to the remap
or the projection.

Refuted hypotheses:

| hypothesis | test | result |
|---|---|---|
| pseudo-mass / dt re-seat | `debug.dt`: per-step vmax, max F/m, mass | mass depends only on the mesh; dt drops 16–36 % because `minl` does; vmax dips 15 % |
| mixed-stress smoothing | `is_using_mixed_stress = no` | same dip |
| R2 band refinement | `mmg_remesh_active_plstrain = 1e9` (0 free, 0 split) | same dip |
| snap size | `max_boundary_distortion` 0.25 → 0.05 | dips as deep (×0.01–0.05) |
| remapped stress outside yield | `return_remapped_stress_to_yield` | one-step 12–22 MPa plastic dumps gone; dip unchanged |
| Winkler traction jump | carry the per-node deflection, relax it over 1000 steps (reverted) | residual unchanged, interior stress change doubled, dip unchanged |
| the Winkler base itself | pinned base, no Winkler, forced full remesh | only a ×0.4–1.5 wobble, gone in 100 steps |

## 2. return_remapped_stress_to_yield

Stress and plastic strain cross a remesh by different operators (SPR/NN blend vs the
volume-fraction average). An element can arrive outside its yield surface. The SPR blend left
band and surface elements up to `τ/τ_y = 1.40`. The first `update_stress` then returned them in
one step: 12–22 MPa per element, a force shock.

`remesh()` calls the function after `restore_side_fields` and the top pf pin, before the
projection. Per element it:

- shifts the normal stress by the Terzaghi term `failure_pressure_coeff · fluid_pressure` (compaction flow
  flow, above `cf_phi_c`), as `update_stress` does;
- runs the rheology's own `elasto_plastic` / `elasto_plastic2d` with a zero strain increment,
  on the strength at the current plastic strain (no slopes);
- does not accumulate plastic strain;
- counts an element only if the stress changed by more than 1 ppm (relative).

It returns 0 for non-plastic rheologies and for rate-and-state (`rh_rsf`). Rejected returns are
reported, and those elements keep their stress. Measured: p90 |Δσ| in the first 7 steps
2.5 → 1.6 MPa. The log prints `"Yield return after remap: N of M elements ..."`.

## 3. The continuous datum reset (`bc.datum_relax_steps = N > 0`)

`relax_base_datum` runs once per step, right after `update_mesh` in `main`. Instead of a snap
at the remesh, the base relaxes a little every step.

1. `create_datum_columns` binds each node to the horizontally nearest base (`BOUNDZ0`) node.
   It is brute force, O(nnode × nbase), and runs only when the option is on, at init,
   restart and every remesh.
2. Per node: `defl = z(base node) + zlength`,
   `w = max(0, 1 − (z − z_base) / band)`, `dz = −defl · w / N`.
   So the weight is 1 at the column's base node and 0 at `band` above it.
   `band = bc.datum_relax_depth`, or `3 × mesh.resolution` when it is 0.
3. Each element that has a moved node (`touched`) keeps `V_before`. After the move,
   `ratio = V_after / V_before`.
4. Bookkeeping per touched element:
   - `vol_ref`, `volume`, `volume_old` are multiplied by `ratio`. So `dv = volume/volume_old − 1`
     and the NMD drift `ln(V/V_ref)` do not see the move, and `volume` stays the true geometry.
   - Under compaction flow `melt_fraction /= ratio` (φ·V kept, like every mesh move).
   - Stress and pf shift by the reference-pressure change of the centroid move:
     `dp = ref_pressure(z_c) − ref_pressure(z_c − dz_c)`; `stress[i] −= dp` on the normal
     components (and `stressyy`), `fluid_pressure += dp`. This is the re-centring that the remesh
     remap applies.

What rides with the nodes: every field. Temperature, plastic strain, deviatoric stress, φ and
the barycentric markers move with their nodes. Material inside the band moves up by the base
displacement times the weight. The remesh remap instead re-interpolates at fixed positions and
deletes sub-floor material. The band limits this difference.

At steady state the base sits `N ×` (sinking per step) below the plane: ±6 m on the core
complex at `N = 1000`, against ±250 m with the snap. The "too far from the bottom" trigger then
does not fire; remeshes come from mesh quality only.

Measured, core complex 50 kyr (ex. 216):

| arm | remeshes | steps | final dt [s] | elements | surface RMS vs snap |
|---|---|---|---|---|---|
| snap at remesh | 11 | 1.29M | 5.5e5 | 917 | — |
| continuous, whole column | 6 | 1.95M | 3.7e5 | 1009 | 90 m |
| continuous, 3 km band (weight from the base node, shipped) | 3 | 1.11M | 8.1e5 | 944 | 87 m |

The whole-column weight thins every row and costs dt, hence the band default. Monitor points
show no post-remesh dip (interior |v| minimum 8.4e-10 vs 2.1e-11 with snaps). On the pond
restart the "bottom too far" remesh at 209.7 kyr no longer happens.

## 4. Options and checks

| option | default | check (`input.cxx`) |
|---|---|---|
| `bc.datum_relax_steps` | 0 (off) | > 0 needs `bc.has_winkler_foundation = yes` and `control.has_moving_mesh = yes`, else exit; MPI builds accept only 0 |
| `bc.datum_relax_depth` | 0 (= 3 × resolution) | < 0 stops |

`remeshing_option 0` (no boundary change) remains an alternative where the bow stays small.

## 5. Limits

- The `ref_pressure` shift uses the raw centroid depth. The remesh remap uses `topo.zeff`.
  Identical for `ref_pressure_option = 0`; a second-order difference under topography for
  option 3.
- Runs once per step after the outer `update_mesh`, not in PT iterations; untested with `has_PT`.
- `relax_base_datum` runs after `compute_mass` of `update_mesh`. `volume_n` and the nodal masses
  lag the move by one step (the next `update_mesh` refreshes them). The lag is `1/N` of the deflection.
- Measured on the 2-D core complex and pond only; 3-D untested; no MPI kernel.
