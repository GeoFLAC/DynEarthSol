# Compaction flow: MMG mesh refinement

The MMG metric rules that compaction flow adds to `remeshing.cxx`: what the code does now, and why.
Code comments point to its sections. Development branch only; it leaves the tree at graduation.

All rules feed one per-node size target, built by two functions that must stay equal:
`compute_metric_field` (MMG's metric, on the old mesh in `remesh()`) and `build_metric_targets`
(R5 size recovery and the size trigger). Add a new source to both, as a per-element target size.

## 1. delta_c legality refinement (`mesh.mmg_dc_nodes`)

The compaction length `delta_c = sqrt(k(phi) * zeta * g_eff / eta_f)` moves with `phi` and with
the decompaction weakening `g_eff` (`cf_decomp_g`, under `mat.decompaction_weakening > 1`). A static
`mesh.resolution` cannot follow it. Below about 3 elements per `delta_c` the compaction physics is
mesh-pinned (Connolly & Podladchikov 2007); about 8 is converged.

The rule (`dc_target_ctx`, `dc_elem`, `dc_target_size`):

    h_t(e)  = max(h_scale * delta_c(e) / (1.5 * N_dc), h_floor)
    h_floor = max(2 * hmin, mmg_metric_floor, mesh.mmg_dc_min_size)

- `N_dc = mesh.mmg_dc_nodes`, 0 (default) = off. Headroom 1.5 puts a fresh mesh at ~1.5 `N_dc`
  per `delta_c`, so slow decay does not re-trigger at once; it also absorbs the 1.075x (2-D)
  offset between the metric's equilateral `h` and `cf_dc_elem_size`'s `sqrt(2A)`.
- The floor stays above `hmin`, where the tiny-element trigger fires (remesh storm).
  `h_scale >= 1` is the element budget (section 2).

Consumers, all on the same rule:
- `compute_metric_field`: a nodal min clamp after the floor and the wall clamp. Each node takes
  the finest `h_t` of its support. A downward min, so `presubdivide_interface_edges` keeps it.
- `build_metric_targets`: the same min, so R5 does not coarsen a dc-refined element and does see
  a dc-oversized one.
- R8 `rule_cf_legality`: grades SPLIT a FROZEN element with `delta_c < N_dc * h`
  (`cf_dc_elem_size`) whose metric size is above `h_t`. SPLIT keeps the nodes pinned, so the
  fields carry with least damage and the free-surface band refines without unpinning surface
  nodes. The `h_t` test stops a band on the floor from re-splitting at every remesh.
- The metric-size trigger (section 3) counts a top element when its `h_t` is violated.

### The gate it must not fold

`cf_delta_c` (compaction_flow.hpp) returns the length for any `k` and `zeta`. Its callers gate on
`k > 0 && zeta > 0`. Below the percolation threshold the length is undefined, not zero: a
drained band still needs a constraint. So `dc_elem` floors `phi` at `mat.porosity_min` before
`k(phi)`, and `validate_parameters` (input.cxx) refuses `mmg_dc_nodes > 0` with
`porosity_min <= percolation_threshold` (there `k(phi_min) = 0` and the band loses its target).
`g_eff` reads the raw `phi`; the floor is a permeability guard only. Keep `dc_elem` equal to
`Output::write_cf_budget`: the `.compaction` `res_dc_h_min` column is the acceptance metric.

### Two delta_c conventions

The metric and the monitor use the bulk-only `zeta` (`var.zeta`). `cf_delta_c_bg` (banner,
seeder, `var.delta_c_bg`) adds the deviatoric share `C_dev = 2(NDIMS-1)/NDIMS`. The ratio is
`sqrt((rz_m + C_dev)/rz_m)`: 1.41x at `r_zeta = 1` in 2-D, 1.53x in 3-D. `mmg_dc_nodes = 6` is
calibrated on the bulk-only length. A switch to the total length changes every dc-armed mesh by
that ratio; the decision is open. The startup banner prints both, named.

Why 6: the trigger refires at about 0.75 `N_dc` (ratio 2 over headroom 1.5). At `N_dc = 4` that point
sits on the legality floor of 3, and only the minimum of the band reaches it. At `N_dc = 6` the
maintained band is about [4.5, 9] and never illegal. `defaults.cfg` and `--help` recommend 6.
Source: commit "feat(remesh): refine the mesh to keep delta_c resolved".

Read times: `var.zeta` is valid mid-step and in `remesh()` before the remap;
`reallocate_variables` zeroes it, so no dc consumer runs after the remap. `restart()` reads
"compaction viscosity" because the restart step's remesh comes before `compute_compaction`.

## 2. Element budget (`mesh.mmg_dc_max_nelem`)

`compute_metric_field` predicts the element count of the dc-clamped metric. Above the cap it
enlarges all dc targets by one factor `h_scale` (up to 4 iterations) and prints a `[dc-metric]`
line with the elements per `delta_c` reached. A second line says when floors make the cap
unreachable. `var.mmg_metric_scale` carries `h_scale` to R8, R5 and the trigger; it restarts
from 1 at each metric build and is not checkpointed.
- Default 0 = 3x the base metric's predicted count, anchored to `init_elem_size_n` (an anchor on
  `var.nelem` ratchets). A soft cap: the prediction ignores hgrad spreading. `doc/dev/compaction-flow.md`,
  dc-budget.

## 3. Metric-size trigger (`mesh.mmg_size_trigger_frac`)

`metric_size_trigger` fires a remesh (return code 4) when more than `max(32, frac * nelem)`
elements are oversized against `build_metric_targets`. It is generic: it measures the shared
target, whatever rules feed it (plastic strain, wall clamp, delta_c, melt).
- Oversized: `esize > mmg_size_trigger_ratio * max nodal target`, R5's own predicate. The
  fired remesh therefore removes the firing set. A top element counts only when R8 or R9 can
  split it, because R5 skips the surface band.
- `mmg_size_trigger_ratio` (default 2.0, R5's split threshold) must be >= 1.5 when the trigger or
  `mmg_metric_refine_phi` is on. Below that, MMG's output scatter re-crosses it at once.
- `remesh_if_needed` consults codes 4 and 5 last: quality, distortion and tiny triggers win.
- Progress guard: after a fire, the trigger stays quiet while the count stays in
  (`REMESH_PROGRESS_FRAC` = 0.7, 1] of the fired count, with one warning. It re-arms on progress
  or on new work. Derived state, not checkpointed.
- The targets carry the last metric build's `mmg_metric_scale`: after a budget relaxation the run
  stays at the relaxed legality until a remesh solves the scale again.

Holdoff floor (`mesh.mmg_size_trigger_holdoff_yr`):
`trigger_held_off` blocks the size and melt-change triggers for
`max(5 * quality_check_step_interval * dt, holdoff)` after any remesh. Default 3000 yr. Each
remesh leaves an SPR force-dipole transient that heals in about 3 kyr. A shorter cadence lets
the kicks compound: a 400-kyr dc run destabilized. The holdoff is a stability floor, not a cost
knob. Keep it at or above the healing time of the setup. Record: `doc/dev/compaction-flow.md`,
dc-trigger-holdoff.

Arm all three or none: `mmg_dc_nodes = 6`, `mmg_size_trigger_frac = 0.002`, the default
holdoff. Without the trigger the dc metric acts only at other triggers' remeshes (warning).

## 4. Melt-fraction metric (`mesh.mmg_metric_refine_phi`)

The melt term refines where melt IS, by value, like the accumulated plastic strain:

    F_e = max(1 + mmg_metric_refine_coeff * plstrain_e, 1 + mmg_metric_phi_coeff * g_e)
    g_e = max(phi_e - phi_c_eff(e), 0)                      (melt_excess)

- `phi_c_eff` is the damage-lowered threshold (`melt_phi_c`). Sub-threshold melt does not move,
  so it does not refine.
- The max, not a product: a yielding melt pocket is not refined twice.
- With the switch off, `F_e` is the plastic expression bit-identically.
- `mmg_metric_phi_coeff` (default 20, >= 0). R9 acts from `g >= (ratio^NDIMS - 1)/coeff`:
  0.15 in 2-D and 0.35 in 3-D at the defaults. For an edge refinement `r` at excess `g`, use
  `coeff = (r^NDIMS - 1)/g`.
- Unbudgeted: up to `1 + coeff*(porosity_max - phi_c)` more elements in the melt region.

R9 `rule_phi_refine` grades SPLIT a FROZEN element larger than `mmg_size_trigger_ratio` x its own
melt target (`phi_target_size`: the coarsest nodal init size x `F_phi^(-1/NDIMS)`, floored). It
acts on the free-surface band too, which R5 skips. It runs after R8 and before R5, so the
interior also gets the low-damage split instead of R5's FREE re-tessellation. R5 coarsens back
when the melt leaves, outside the band.

## 5. Sealed host (`mesh.mmg_metric_phi_sealed`)

Connected melt (`g > 0`) in an element whose background melt is below `phi_c_eff` takes the cap
excess `porosity_max - phi_c_eff` at any `phi` (`phi_refine_factor_uncapped`). A channel through
sealed rock, such as an eruption path through a lid, then refines fully, where the linear rule
stays under R9's onset. A host with a background above the threshold keeps the linear rule.
- The background is `cf_bg_phi_elem` (`ic.porosity_blob_background_mat` by dominant material, else
  `ic.porosity_blob_background`), as in the transport. Damage that lowers `phi_c` below it unseals.
- Gate: `test-cf-phi-sealed-tiny.cfg`, where the linear rule never splits: 55 R9 splits against
  0 with the switch off (`doc/dev/compaction-flow-tests.md` §3.8).

## 6. Melt-change trigger and initial refinement (`mesh.mmg_remesh_phi_trigger`)

`phi_change_trigger` fires a remesh (return code 5) when any element's `melt_excess` differs from
its baseline `var.phi_excess_remesh` by more than `mmg_remesh_phi_buffer` (default 0.05, > 0).
It shares the holdoff of section 3. It needs no progress guard: `snapshot_melt_excess` takes the
baseline at init and after every remesh, so one change fires at most once.
- The default buffer is a third of the 2-D R9 onset (0.15), a guess. A small buffer fires
  remeshes that change nothing where the melt drifts slowly.

Baseline at restart: `phi_excess_remesh` is taken and checkpointed in every run, whatever the trigger setting, and
`restart()` reads it unconditionally. A restart can therefore switch the trigger on and see the
melt change since the last remesh. Never re-take the baseline at a restart: the reference then
moves to the restart, and a later trigger-on restart remeshes late. Source: commit "fix: restore
the melt-change trigger baseline at every restart"; `compare.py` compares it ('Melt baseline').

### Initial refinement (`refine_initial_mesh_to_melt`, dynearthsol.cxx)

On a fresh start with the trigger on, `init()` refines the mesh to the melt before step 1:
1. Count the elements R9 would split (`count_melt_oversized`, surface band included).
2. Stop at 0, or when a pass left more than 0.7 of the last count (target locally unreachable).
3. `remesh(param, var, 5)`, then `init_fields` on the new mesh: t = 0 has no history, and the
   remesh copied the coarse `phi` into the split elements, so the ICs are re-evaluated.
4. At most 3 passes (a guess; the smoke case needed one). Then `just_remeshed` is cleared.
`init_elem_size_n` stays the coarse hint frozen before the refinement; the melt targets scale it.
`init_fields` returns to the fresh allocation every array the ICs read before they write or
write in part. Gate: cf-t0 item 28 (`test-cf-phi-init-on-tiny.cfg` / `-off-tiny.cfg`,
`cf_phi_init_check.py`).

## 7. Subcycle cost floor (`mesh.mmg_compaction_nsub_target`)

`phi_factor_cap` limits the melt factor so that an element's pf-diffusion share of the substep
bound stays at or above `dt / n_t`:

    h_f = sqrt(2 * D_h * dt / (n_t * s)) / height_per_edge,   cap = max(1, (h0 / h_f)^NDIMS)

`D_h = (k/eta_f)/S_f` is `cf_pf_diffusivity`, the bound `compute_dt` reads. `s` is the solver's
unit: `compaction_aa_max_cfl` (anderson, must be > 0) or `var.compaction_cfl_eff` (picard). A cost guard, not
physics: it never coarsens, and a `[nsub-floor]` line counts the elements it holds.
- What it does not bound: `n_t` is the count of an equilateral element at the floor. Flatter
  elements, elements refined before, and base-size elements can need more. The rate half of the
  anderson bound does not depend on `h` and is not floored. It caps the melt term only, not the
  plastic, dc or wall rules.
- `remesh()` stores `D_h` per old element in `nsub_floor_dh` before it frees `var.mat`. No saving
  measured so far: see the `DEV(tried)` tag at `phi_factor_cap`.

## 8. Interplay with the NMD arrest-core guard

Under `control.nmd_stab_modulus > 0`, `rule_repair_and_refine` marks `nmd_held[e]` on the arrest
core of the held penalty. R2 and R5 leave a held element alone, and R9 does too. R1 and R8 still
win: delta_c legality outranks the arrest. Detail: `doc/dev/nmd-subpatch-stabilization.md` §4.

## 9. Input checks (`validate_parameters`, input.cxx)

| Condition | Result |
|---|---|
| a negative `mmg_size_trigger_frac`, `_holdoff_yr`, `mmg_dc_nodes`, `mmg_dc_min_size`, `mmg_dc_max_nelem` | exit (config) |
| `mmg_size_trigger_ratio < 1.5` with the trigger or the melt term on | exit |
| `mmg_dc_nodes > 0` without compaction flow, or with `porosity_min <= percolation_threshold` | exit |
| `0 < mmg_dc_nodes < 3`; `mmg_dc_nodes > 0` with `mmg_size_trigger_frac = 0` | warning |
| `0 < mmg_dc_min_size < hmin` (= `smallest_size^(1/NDIMS) * resolution`) | exit |
| `control.compaction_facet_gate` with `porosity_min >= percolation_threshold` (so not with dc) | exit |
| `compaction_viscosity_exponent > permeability_exponent` (delta_c shrinks with `phi`) | warning |
| `mmg_metric_phi_coeff < 0` | exit (coeff 0 with the term on: warning) |
| `mmg_remesh_phi_trigger` or `mmg_metric_phi_sealed` without `mmg_metric_refine_phi` | exit |
| trigger without `has_moving_mesh` or with `meshing_elem_shape != 0`; buffer <= 0 | exit |
| `mmg_compaction_nsub_target` invalid, without the melt term, without compaction flow, anderson with `compaction_aa_max_cfl <= 0` | exit |
| sealed switch with no sealed material | exit |

## 10. Known limits

- 3-D: all rules are NDIMS-generic and compile; no gate runs them in 3-D, and
  `presubdivide_interface_edges` is 2-D only.
- No cf-t0 item arms `mmg_dc_nodes`.
- Remap fidelity: `porosity` is NN-remapped, not conservatively. More remeshes leak more
  melt; the `.compaction` ledger residual measures it.
- Hysteresis under strong decompaction weakening: for `decompaction_weakening` above about 4, the
  `sqrt(R)` swing of `delta_c` at channel edges exceeds the 2x band, so edge elements can refine
  and coarsen in turn. A review estimate, not measured.
- The melt-refined surface band does not coarsen back (R5 skips it). Isotropic sizes only. The melt-change trigger fires on one element over the buffer, with no
  test that the remesh will act; the buffer and the holdoff are its only brakes.
- The initial refinement re-runs the field ICs, not the markers: split elements carry remapped
  or replenished markers. MMG moves pinned coordinates by ~1e-12 m, so a refined start's `T`
  differs from an unrefined one at the ulp level.
