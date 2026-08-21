# NMD sub-patch volumetric stabilization

Options: `control.nmd_stab_modulus` (default 0.01) and `control.nmd_stab_deadband` (default 0.01).
The feature adds an elastic penalty on a kinematic null space that the NMD anti-locking
correction creates. `nmd_stab_modulus = 0` turns it off and gives the pre-penalty physics.

Code:

| piece | where |
|---|---|
| drift `d` | `geometry.cxx update_nmd_drift`, called in the main loop (`dynearthsol.cxx`) above the PT/explicit split |
| penalty force | `fields.cxx update_force`, after the `sigma_c` block |
| `V_ref` seed and reseat | `dynearthsol.cxx`: `init` (seed), `main` (after `isostasy_adjustment`), `restart` |
| `V_ref` with mesh moves | `bc.cxx apply_surface_dh`, `reseat_top_vol_ref`, `relax_base_datum` |
| `V_ref` through a remesh | `remeshing.cxx remesh` (ratio conversion), `nn-interpolation.cxx nn_interpolate_elem_fields`, `restore_side_fields` |
| arrest-core guard | `remeshing.cxx rule_repair_and_refine` (R2), `rule_size_recovery` (R5), `rule_phi_refine` (R9) |
| output and restart | `output.cxx` (`"vol drift"`, `"vol ref"`, the two knob scalars, `.compaction` columns `nmd_sig_max[Pa]`, `nmd_n_armed`); `dynearthsol.cxx restart` |
| option checks | `input.cxx validate_parameters` |

## 1. The defect

DES uses linear simplex elements. Under isochoric flow they lock unless the volumetric rate
is averaged over a coarser set. DES uses nodal mixed discretization (NMD):

- `compute_dvoldt` lumps `V_e · div(v)_e` onto the nodes and divides by `volume_n`.
- `compute_edvoldt` averages the nodal values back onto each element: `edvoldt`.
- `update_stress` (`rheology.cxx`, "anti-mesh locking correction") replaces the trace of
  `edot` by `edvoldt` before any constitutive law reads it.

Define the sub-patch residual `r_e = div(v)_e − edvoldt_e`. The stress, the strain, the
compaction-flow pair and the porosity see only `edvoldt`. But `update_coordinate` moves the nodes
with the raw velocity, so each element volume also integrates `r_e`. Nothing prices that
part. It is a zero-energy mode, the volumetric analogue of hourglassing.

Two things usually hide the mode:

- Deviatoric strength resists the node motion. A cohesion of 1 MPa instead of 0.2 MPa cut
  the drift by 8x (ex. 124).
- A remesh rebuilds the geometry before the drift grows.

Where both fail (a melt-weakened yield zone at tensile effective pressure, long remesh
intervals), the drift is secular. In the `stable-sv` run, element areas drifted p5/p95
−14/+11 % and one element lost 46 % of its area over 59 kyr. Patch sums stayed conserved to
< 0.1 %. The run died in a remesh and dt collapse (ex. 121–123). Classic FLAC does not have
the mode: it averages over a fixed two-triangle partition of one quad.

## 2. The penalty

Total (reference-volume) form, derived every step:

    d_e = ln(V_e / V_ref,e) − Π[ln(V / V_ref)]_e

`Π` is `smooth_elem_field`: the same element → node → element operator as
`compute_dvoldt` + `compute_edvoldt`. For a constant-strain simplex `dV/dt = V · div(v)`, so
`ln(V/V_ref)` is the exact time integral of the rate trace. `update_nmd_drift` reads the
geometry that the previous step left (a one-step lag). It runs once per real step, before
`update_stress`, and above the PT/explicit split, so PT trials read the same `d`.

`update_force` adds to each normal component of the assembled element stress `sm`:

    sigma_hg = K_hg · sign(d) · max(|d| − e0, 0)
    K_hg = nmd_stab_modulus · bulkm(e)   if nmd_stab_modulus < 1   (ratio mode)
    K_hg = nmd_stab_modulus [Pa]          if nmd_stab_modulus >= 1  (absolute mode)

Properties, all visible in the code:

- Force only. `var.stress` never holds it, so the yield return, the pair and the `P_e`
  diagnostics do not see it.
- Tension-positive, like `sigma_c`: a dilated element (`d > 0`) gets a tensile stress that
  pulls its nodes back.
- Not `(1 − φ)`-weighted. It prices a numerical mode, not a mixture stress.
- `bulkm(e)` is the marker-averaged cache. `K_hg` steps when the element material changes.
  `bulkm` has no porosity dependence today, so the penalty does not soften where melt
  weakens the matrix.
- `Π` reproduces a constant, so a uniform volumetric strain gives `d = 0`. The volume-weighted
  global sum of `d` is zero for any field (Π is row-stochastic on `volume_n`). Per-patch sums
  are not zero; Π is a smoother, not a projection.
- Momentum: an internal stress term, so nodal forces are equal and opposite. Melt mass: the
  penalty enters neither the porosity nor the pf equation.

At arrest `sigma_hg` equals the driver stress. So `K_hg` sets the drift amplitude at arrest,
`e* = e0 + sigma_driver / K_hg`, not the stress the element holds. `e* >= e0` always.

## 3. V_ref rules

Geometry prices every volume change since `V_ref` was seated. So every mesh move that is not
the velocity must also move `V_ref`.

| event | rule | code |
|---|---|---|
| fresh start | `V_ref = V` after `compute_volume` | `dynearthsol.cxx init` |
| pre-loop equilibration | reseat `V_ref = V` after `isostasy_adjustment` | `dynearthsol.cxx main` |
| surface `dh` | top elements: `V_ref /= V_before`, move, `V_ref *= V_after` | `bc.cxx apply_surface_dh` |
| no surface process | same bracket without a move, so serial runs keep the same round-off | `bc.cxx reseat_top_vol_ref` |
| datum relax | `V_ref`, `volume`, `volume_old` scaled by `V_after/V_before` | `bc.cxx relax_base_datum` |
| remesh | `V_ref /= V` before the remap, NN-injected as an intensive ratio, `*= V_new` after | `remeshing.cxx remesh`, `nn_interpolate_elem_fields` |
| incoming side band (option 13) | ratio 1 (`V_ref = V_new`), `d = 0` | `remeshing.cxx restore_side_fields` |
| restart | read `"vol ref"`; see below | `dynearthsol.cxx restart` |

Notes:

- `surface_process_option` 11 and 101 move coordinates outside the `apply_surface_dh` bracket.
  Those moves stay priced.
- Under MPI an idle surface step returns before `reseat_top_vol_ref`. An MPI run therefore
  keeps `V_ref` where a serial run takes the bracket round-off.
- The initial body-force equilibration (`run_initial_equilibrium_pt`) does not move the mesh,
  so it needs no reseat.
- At a remesh `vol_drift` is only resized by `inject_field`. The next step derives it again.
  The `update_force` calls inside `remesh()` read the injected value.

Restart (`dynearthsol.cxx restart`), with `nmd_stab_modulus > 0`:

- The frame has `"vol ref"`: read it.
- The frame has `"vol drift"` but no `"vol ref"` (penalty-on frame from before `V_ref`
  existed): the run stops (`EXIT_CONFIG`). Reseating would release the held stress in one step.
  Set `nmd_stab_modulus = 0` to continue such a run.
- The frame has neither (penalty-off frame): `V_ref = V` of the restart geometry.
- Changed knobs against a live drift state (`max|d|` above the smaller dead band): a warning.
  Not a stop: modulus 0 is the way to reproduce penalty-off runs.

`output.cxx` writes `"vol drift"`, `"vol ref"` and the two knob scalars only when the penalty
is on, so penalty-off frames stay byte-identical.

## 4. Remesh interaction: the arrest-core guard

A split gives both children the parent's `V/V_ref` ratio. Two sub-patch modes cannot keep one
arrest. In the pond case R2 split two good-quality elements that held 93 % of the peak priced
drift. The halves re-arrested at 0.065 and 0.110 (from 0.084), and the held stress rose
40 → 52 MPa for the rest of the run (ex. 204, 207).

`rule_repair_and_refine` marks `nmd_held[e]` when

    |d_e| − e0 > max(0.5 · peak(|d| − e0), e0)

A held element is not split by R2, not freed or coarsened by R5 (`rule_size_recovery`), and
not split by R9 (`rule_phi_refine`). R1 quality and size repair and R8 δ_c legality still win.
An element beside an R1-freed neighbour can still be split. The log reports
`"R2 held (NMD arrest core)"`. With the guard the same restart held 39.7 → 41.0 MPa.

The 0.5 factor is `DEV(provisional)`: it rests on one case.

## 5. Options

| option | default | meaning | input check |
|---|---|---|---|
| `control.nmd_stab_modulus` | 0.01 | < 1 ratio, >= 1 Pa, 0 off | < 0 stops; ratio > 0.1 warns; absolute > 0.1·min K or < 1e-4·min K warns |
| `control.nmd_stab_deadband` | 0.01 | `|d|` below it is not priced | < 0 stops |

Ratio mode has no lower-bound warning. On low-K benchmarks (K = 1e7–2e8) the default is an
effective no-op.

Why these values:

- Dead band 0.01. It sits above the elastic (~1e-4) and compaction (1e-3 to 1e-2) budgets
  and an order below the 10–20 % mesh-damage scale. Long unremeshed runs pass it (magmon
  0.078, core complex 0.085, 3-D column 0.06), so the penalty is often active.
  Raise it to 0.03–0.05 only if `vol drift` sits on a real front and a verdict changes.

Calibration for a new regime:

1. Run with a huge dead band. Read `vol drift`: physical excursions sit on fronts and
   oscillate; secular drift sits in weak zones and grows monotonically.
2. Set `e0` above the physical scale. Keep the ratio 0.01.
3. A/B the case's own benchmark against its chaotic envelope. Measure the envelope with a
   ~1e-12 material-parameter kick. Thread count is not a chaos probe: DES is bit-deterministic
   across OMP thread counts.
4. Check that dt is unchanged and that drift p5 stays inside the ~2 % compaction budget.

Gates: `make cf-t0` runs `test-rect-tiny.cfg` with the penalty off (`nmd_stab_modulus = 0`)
and `tests/functional/2d-cf-tiny-nmd.cfg` as a fresh-restart compare with a live penalty.
The modeldb records `nmdp-eq-abs` and `nmdp-eq-ratio` hold a manual ratio-vs-absolute tripwire:
bit-exact while `bulkm(e)` has no state dependence. No make target runs it.

## 6. Rejected designs

| design | why it lost |
|---|---|
| viscous (Kelvin) damper on `r_e` | explicit stability caps η at ~2e16 Pa·s at the Maxwell-ceiling dt: a ~5 kPa penalty against a ~0.2 MPa driver |
| option A, Puso–Solberg blend `edot += (1−b)(edvoldt − div)/NDIMS` | the residual enters the stored stress trace: the pair reads it as `P_s` (grid noise into the pf loop), and the yield return clips it where it is needed (`P_e <= 0`) |
| option A sizing (`e* = driver/K_hg ~ 4e-4`) | omits the dead band; `e* >= e0` always. The driver was also misread: cohesion is a resistance, the measured forcing was 43.7 MPa |
| reset the drift at a remesh | at arrest the penalty balances its driver; discarding it released 43.7 MPa in one step: nodal force ×419–599, `|v_d|max` ×9.9, dt halved for good |
| remap the priced excess `sign(d)·max(|d|−e0, 0)` | needed only by the incremental form; the total form derives `d` from `V_ref` |
| incremental form `d += r_e · dt` | a time integral with secular error (its global sum drifted to 0.16 % of its L1, while the identity is exact); the total form agrees to 0.4–0.6 % on `test-cf-visco-tiny` |
| `(1 − φ)` weight | weakens the penalty where the drift is worst |
| skip the NMD_stress write on pair elements | see section 7 |

The total form follows the reference-configuration hourglass control of Hutter, Hora and
Niederer (2000) and Joldes, Wittek and Miller (2008). The ratio-mode split follows the
branch-splitting idea of Gee et al. (2009) in mirror image: DES averages only the volumetric
part, so it prices only the volumetric residual.

The cost of the total form against the incremental one (core complex 50 kyr, ex. 208): R2
refines the band more, 1133 vs 889 elements, +23 % steps.

## 7. Relation to NMD_stress and smooth_strain_rate

Three operators treat three leaks of the same P1 defect:

| operator | acts on |
|---|---|
| anti-locking correction (`update_stress`) | what the constitutive law reads |
| `NMD_stress` (`control.is_using_mixed_stress`, default on) | what the law stores: the mean-stress increment `dpressure` |
| this penalty | what the mesh does |

The penalty does not make `NMD_stress` removable. A zero-net-force pressure checkerboard
passes the penalty. The node drift is invisible to `NMD_stress`.

`smooth_strain_rate` is a one-shot smoothing of the strain rate on the first step after a
remesh (`var.just_remeshed`). It is not related to the drift.

Pair elements take the `NMD_stress` write. This is safe because `vel_s` is the integrated
momentum state. With the mixture velocity as the state, the writes detonated the EVP+pair
smoke at ~8 kyr (modeldb `skipab-a` to `skipab-d`).

N2 exclusion (`control.compaction_cavitation_nmd_exclude`, on by default in a cavitating pair): in
`NMD_stress`, an element with an open void, or a dry element (`φ < porosity_min`) on the
tension cutoff (`deform_type == 3`), neither lends nor receives (`nmd_excluded`). A node that
touches an excluded element averages over the other elements only. This is independent of the
penalty.

## 8. Open gaps

- K = 1e13: the ratio gives `K_hg = 1e11`, about 200x above any measured rung. The
  validated absolute ladder (1e7–5e8 Pa on K = 1e13, ratios 1e-6 to 5e-5) bounds the
  default only from below. Some in-tree cfgs set `bulk_modulus = [ 1e13 ]` and no `nmd_stab`
  line (for example `test-cf-visco-{1d,2d,3d}.cfg`).
  K = 1e12 is covered by the `cf-t0` cases.
- The default combination (ratio penalty with the pair taking the NMD write) has no long run.
- PT-iteration mesh moves (`has_PT` + `has_moving_mesh`) are priced and untested
  (`DEV(open)` in the drift block of `dynearthsol.cxx`).
- The 0.5 core factor of the arrest guard (`DEV(provisional)`, one case).
- `bulkm(e)` has no porosity dependence. When it gets one, the eq-abs/eq-ratio pair stops
  being bit-exact and the neutrality work must be redone.
- 3-D: smoke level only (3-D compaction-flow column, φ(z) diff 0.16 %). 3-D GPU build never run.
