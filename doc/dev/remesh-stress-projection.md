# Stress-equilibrium projection after a remesh

The projection is always on under compaction flow (`control.porosity_evolution_option = 3`).
A run without compaction flow keeps master's remap: no projection, no yield return before it
(`return_remapped_stress_to_yield`) and no contact rule in the stress remap (`geometry.cxx`);
master's `mesh.force_balanced_stress_remap` is its correction. Compaction flow refuses that
remap (exit 11): it clips to the total-stress yield surface and is untested there. Before
2026-12-22 all three ran
in every run; the yield return then erased the Duvaut-Lions overstress at each remesh.

Code (`remeshing.cxx`): `project_stress_to_equilibrium`, `constrained_dof_mask`,
`remesh_projection_supported`, the helpers `apply_stiffness`, `stiffness_diagonal`,
`projection_bulkm`, `elastic_stress`, `elem_strain`, and the hook in `remesh()`.

## 1. Purpose

A remesh remaps stress by SPR (rebuilt elements) and NN (untouched ones). The remapped field
is not in discrete equilibrium on the new mesh. The explicit pseudo-dynamics then ring it back
into balance over ~1,000–7,000 steps. Measured on the solitary-wave pond case
(`b2d-evp-frame-demo-small-2nd-3`, same-step pre/post frames, ex. 203, 205):

- nodal |force| p90 ×657 on the base row (the datum snap of a bottom-flattening remesh);
- ×518 on the free-surface nodes (the SPR surface path);
- material-contact kicks, −6.6 MPa on the crust/mantle contact (ex. 204).

The projection removes this force shock. It does not touch per-element state (plastic strain,
`V_ref`, φ, pf).

## 2. Algorithm

In `remesh()`, on the old mesh, before the remap:

1. `remesh_projection_supported` decides; a skip prints `"Stress projection skipped: <why>"`.
2. `update_force` with a `Param` copy that sets `damping_option = 0`. The FLAC damping is
   nonlinear in the force, so the damped residual is not what a stress change moves linearly.
3. `constrained_dof_mask` zeroes the velocity-constrained DOFs. They carry the wall reactions
   (~1e10 N/m). Without the mask a new free node beside a wall inherits a share (measured:
   −39 MPa injected into the wall columns).
4. Subtract `reference_force` (below) and divide by `volume_n`. A nodal force is a patch
   integral (extensive), so the intensive density crosses the remesh in `var.force`
   (`barycentric_node_interpolation`).

On the new mesh, after `compute_mass`:

5. `r_target = force_density · volume_n(new) + reference_force(new)`.
6. `update_force` (undamped) on the remapped stress gives `r_post`.
7. Solve `K u = r_post − r_target` on the free DOFs (Jacobi-PCG).
8. Add `Δσ = C : ε(u)` to `var.stress`. In plane strain also `stressyy += λ tr ε`.

`reference_force` is the force that the reference state balances: `F(σ_ref) − F_{g=0}(0)`, that
is `B·σ_ref` plus the gravity terms (body force, water load, Winkler and side-wall support).
`σ_ref` is the stress the remap centres on (`-p_ref` on the normal components, no shear); on the
new mesh an untouched element keeps its old reference, as `restore_stress_from_ref` does.
`update_force` is affine in the stress and its gravity terms scale with gravity, so the other
terms (NMD penalty, `−φ·Pf`, `σ_c`, Neumann loads) stay in the target. The projection then moves
only the stress above the reference: a stress at its reference stays there (master's
`check_topo_ref_pressure.py`, remesh cases: 2.0 MPa off with the whole residual as the target,
1.2e-7 Pa with this one).

`K` is matrix-free and uses the ingredients of `update_force`: `get_local_shape_fn`,
`λ = K_p − 2G/3`, the gather over `var.support`, and the `(1 − φ)` volume weight under
compaction flow. The sign is flipped, so `K u` is exactly the force change that `Δσ` makes.
No traction term belongs in `K`: the projection moves stress, not nodes.

`K` is symmetric positive semi-definite (rigid modes). A relative diagonal term
`REG = 1e-6` makes it definite. `REG` is below `remesh_projection_tol`, so its bias stays
below the solve tolerance. A rigid part of `u` carries no stress.

Order inside `remesh()`: `return_remapped_stress_to_yield` runs before the projection (see
`winkler-datum-reset.md`). After the projection, a plain `update_force` refreshes `var.force`
for the post-remesh frame.

## 3. Why elastic, capped, and with the pre-remesh target

**Elastic increment.** Among all increments that equilibrate, `C : ε(u)` has the minimum
elastic energy `½ Δσ : C⁻¹ : Δσ`. It is the state the pseudo-dynamics would ring down to,
without the ringing.

**Bulk modulus capped at 10 G** (`PROJ_KG_CAP` in `projection_bulkm`). `K` only selects one
increment among the equilibrating ones, so the capped increment still equilibrates. Uncapped,
the P1 volumetric term is the locking checkerboard that NMD smooths away, and Jacobi-PCG
conditions as `K/G`. The compaction-flow test material (`K/G = 1e12/1e8`) hit the 5000-iteration cap at
`|r|/|rhs| = 2.2e-4` on a one-element remesh (3272 DOFs). Capped, it converged in 286
iterations. The cap binds only for `K/G > 10`. There the increment carries more deviatoric
change than the uncapped elastic one.

**Target = pre-remesh residual, not zero.** The residual carries the physical driving
imbalance (for example the buoyancy of a melt column that the damper works against). A zero
target over-corrects: surface force ×0.2, nothing left to decay.

Rejected variants:

| variant | result |
|---|---|
| minimum-Frobenius increment `Δσ = (1 − φ) ε(u)` (material-blind) | removes the shock, but leaves a self-equilibrated residual stress; core complex 50 kyr: 2.15M steps vs 1.29M elastic, 2.49M without projection (ex. 209) |
| Winkler spring in `K` | left ×43 of the surface shock: the converged `u` did not match the real correction |
| zero target | over-corrects (see above) |
| uncapped elastic | conditions as `K/G`; cap misses on `K/G >= 1e4` |

## 4. Skip conditions (`remesh_projection_supported`)

| condition | reason |
|---|---|
| no compaction flow | master's remap owns the run (checked in `remesh()`, before this function; no log line) |
| slanted boundaries (`iboundn0`–`iboundn3` facets present) | the constant-vector probe of `constrained_dof_mask` cannot see a constrained linear combination |
| `bc.bottom_shear_zone_thickness > 0` | the shear zone scales a component; the probe cannot see it |

`constrained_dof_mask` calls `apply_vbcs` on two constant fields (1 and 2). A component that
comes out equal in both is constrained.

## 5. Options and log line

| option | default | meaning |
|---|---|---|
| `control.remesh_projection_tol` | 1e-4 | stop at `|r| <= tol · |rhs|` |
| `control.remesh_projection_max_iter` | 5000 | iteration cap; a miss warns and applies the partial correction |

The log line, once per remesh:

    Stress projection: |r_post - r_pre| A -> B (N PCG iterations, M DOFs); component sums ...;
    |rhs|^2 share base . top . interior .

- `M` is `nnode · NDIMS`, constrained DOFs included.
- Component sums: along a free rigid translation (for example z with both walls pinned in x)
  a net sum is an external-load change. No stress field can absorb it; it lands in the
  regularized rigid mode. Along a constrained direction it is projectable.
- The `|rhs|²` share splits the imbalance by `BOUNDZ0` (base), `BOUNDZ1` (top) and the rest.
  This instrument located the datum-snap transient (`winkler-datum-reset.md`).

## 6. Key measurements

- Pond, one remesh (ex. 206): `|r_post − r_pre|` 4.2e9 → 4.2e5 in 159 iterations (5428 DOFs);
  top-node median |force| post/pre ×518 → ×1.1; band p90 base/mid/top ×657/×4.7/×45 → ×1.1/×1.0/×1.0.
- Core complex, modeldb `nmdabc-cc-c-fixed`, 50 kyr (ex. 209): force p90 post/pre
  ×356/×3354/×17 (top/base/interior) → ×0.9–1.1; 2.49M → 1.29M steps; held NMD stress peak
  117 → 78 MPa; surface RMS difference inside the chaotic envelope; PCG 264–359 iterations.
- Same remesh, three binaries (ex. 210): the capped build is bit-exact with the uncapped one on
  physical materials.
- Field footprint (ex. 212): stress is the only element field that changes on untouched
  elements; plastic strain, φ, pf, viscosity and velocity stay verbatim.
- Forced-remesh matrix (`benchmarks-cores/remesh-matrix/run-matrix.sh`, ex. 211): force p90
  ×0.4–2 on every band; no cap miss (80–460 iterations, up to 16.6k DOFs in 3-D); run-to-run
  and restart bit-exact.
- Per-step monitors (ex. 213–214): the base and interior velocity rings vanish. A transient
  common to both arms stays: the datum snap (`winkler-datum-reset.md`).
- Not fixed (ex. 207): the post-remesh NMD ratchet at the pond base and the ×3 segregation
  spike. They come from the pf/φ remap and from R2 splits (see the arrest-core guard in
  `nmd-subpatch-stabilization.md`).
- Cost: one PCG solve per remesh, ~0.1 s of a 97 s core-complex run.

- Reference-state target (2026-12-22, ex. 215, one run per arm): core complex, 10 remeshes,
  force p90 post/pre top/base/interior ×28/×90/×6.4 (median) against ×315/×1400/×670 with no
  projection and ×1.0 with the whole residual as the target; steps +3 % against no projection;
  end state inside the run-to-run difference. `test-cf-rifting.cfg` to 25 kyr, 72 remeshes: base row
  ×1.5 (worst ×4.0) against ×4.5 (×23.6) with no projection; 10 % fewer steps; porosity, plastic
  strain and melt ledgers equal to 3-4 digits. The measurements above this item used the whole
  residual as the target.

## 7. Limits

- The change of the reference state's discrete residual across the remesh is not projected:
  master's rule that a stress at its reference stays there wins. A settled run, whose stress
  cancels that residual on the old mesh, sees the difference as the force jump above
  (core complex). The same holds for a body-force change of remapped density.
- `bc.has_elastic_foundation` (default off) is not a gravity term, but `apply_stress_bcs` skips it at
  `gravity = 0`, so `reference_force` removes it too: its jump across a flatten-bottom remesh is not
  projected.

- Pore pressure is not corrected. Under `compaction_yp_pair` the imbalance of the pf remap stays in
  the residual and the solid stress absorbs it.
- The body force and the free-surface water load do not depend on `u` (no node moves). A net
  traction change of a datum reset is reported, not projected.
- Host only: the loops carry OpenMP pragmas and no OpenACC ones; `#pragma acc wait` at entry
  and managed memory are assumed, as in the rest of the remesh path.
- `has_PT = yes`: untested. The projection runs once per remesh, before the PT loop.
- `PROJ_KG_CAP` is a constant, not an option.
- One scarp node rebuilt by MMG at every remesh keeps a ×1e3–1e4 force on the first step with
  and without the projection (ex. 213): its imbalance is geometric.
