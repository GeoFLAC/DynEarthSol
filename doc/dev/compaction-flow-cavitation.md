# Compaction-flow cavitation: the vapour floor, the void and the pressure-jump term

This note records what happens when the pore fluid of compaction flow
(`control.porosity_evolution_option = 3`) cannot follow the pore space: the cavitation floor
(`mat.cavitation`), the void it books (`var.cf_phi_vap`), its finite-strain form, its
exclusion from the NMD average, void closure under melting, and the pair's rate-form
pressure-jump term (`control.compaction_pressure_jump_rate`). The pair itself: `doc/dev/compaction-flow-yp-pair.md`.

## cavitation-floor

A liquid cannot hold tension. Without a floor, a sealed dilating element reaches
`pf = -strain/(phi beta_f)` (-45 MPa in one case; Neuzil & Pollock 1983 unloading
underpressure; real fluids vaporise near 0, Brantut 2020).

Rule (`evolve_pore_pressure`), applied to the RAW row value, before the omega blend, so a damped
sweep books the full void:

    head = pf_unc - pf_floor                  (> 0: fluid above the floor)
    vap  = vap0 - S_row * head                (void after this substep)
    vap > 0:  pf = pf_floor                   (void open: liquid at vapour pressure)
    vap <= 0: vap = 0, pf = pf_unc - vap0/S_row   (void closed: the rest pressurizes)

- `S_row` is the row's implicit storage: `S_f` on the pair (plus the pressure-jump exchange,
  `pressure-jump`), `cf_storage_legacy` on the relaxation row.
- The void opens by the fluid volume the row asked for and the liquid cannot supply. It must
  close before pf leaves the floor.
- The solid row is NOT touched. `P_e` stays the frame's strain response, so the writeback
  `P_s = pf + P_e/(1 - phi)` lowers the total pressure by the suction the void cannot carry,
  and the momentum balance loads the frame over the next steps. The drained limit comes by
  strain, never by a pressure transfer. Do not move the clamped deficit onto `P_e`: that makes
  frame tension without strain.
- Pinned elements never cavitate: the pair's free-surface band (`pinned_e`) and the legacy top
  row. A void against the Dirichlet pin would grow every substep and never close.
- `vap0` is `cf_phi_vap_start`, frozen at the substep start like `cf_pf_start`
  (`freeze_substep_start`), so every PT sweep and every Anderson map evaluation books the void
  from the same start. A failed Anderson solve restores the void with pf.

Default: a defaulted `mat.cavitation` resolves to `porosity_evolution_option == 3 && gravity > 0`,
with a Note. The floor is an ABSOLUTE-pressure law: under gravity pf carries the lithostat,
and freezing shrinkage detonates the pair without the floor. Gravity-free benchmarks read pf as
a perturbation from 0, so the floor stays off there. Commits "feat: cavitation floor on pf;
SurfaceTopo once per step", "feat: the vapour floor mat.cavitation is on by default under
gravity".

## finite-strain-void

`control.compaction_cavitation_finite_strain` (pair only). The solid and the liquid keep their volumes, and
the element's own growth dilutes phi (`cf_scale_porosity_by_volume`). So an open void becomes
`(vap0 + dvol)/(1 + dvol)`, a gain of `(1 - vap0) dvol/(1 + dvol)`, not `dvol`:

    corr = dvol (vap0 + dvol) / (1 + dvol),   vap -= corr      (only when vap0 > 0)

`dvol = edvoldt * dt` (the NMD-smoothed rate). A substep that opens a void books the
small-strain void (pf continuous); `corr = 0` gives the flag-off expressions. The small-strain
void integrates to `ln J` and passes 1 at `J = e`; the finite-strain void stays below `1 - phi`.

Invariant: `update_porosity` checks `phi + vap <= 1 + 1e-12` in every element. A violation
writes the current state (`write_exact_error`) and stops the run (`EXIT_INTERNAL_ASSERT`). It
is an assertion, not a clamp: the void keeps the sum below 1, so a violation means another
source broke it (the facet gate moves phi and the void with different div q rows, the
`porosity_min` clamp, void-unaware melting, or a restart from a flag-off state above 1).

Default: on where `cavitation` and `compaction_yp_pair` are both on (Note). The legacy row keeps
the small-strain void. Gate: `test-cf-void-fs-tiny.cfg` and `-back.cfg`, a sealed box
stretched to `J = 1.51` and compressed back; the closed form is `vap = 1 - phi - (1 - phi)/J`.
Commit "feat: add the finite-strain cavitation void and melt-driven remeshing".

## nmd-exclude

`control.compaction_cavitation_nmd_exclude` (N2). In `NMD_stress` an element in `nmd_excluded` neither
lends nor receives the patch-averaged pressure increment:

    nmd_excluded(e) = cf_phi_vap[e] > 0
                      || (deform_type[e] == 3 && porosity[e] < porosity_min)

- A node that touches an excluded element averages over the other elements of its patch only
  (as `smooth_elem_field_masked`); every other node keeps the plain sum. An excluded element
  keeps its own increment.
- Why voided elements: in a pair with dilation 0, `update_stress` gives the pair a trace-free
  plastic trial, and the pair's `dvol` is already patch-averaged. So `NMD_stress` only spreads
  the tension-cutoff returns (deformation type 3). Spread into a voided element, they pumped
  compression into it: voided lid elements carried -500 to -750 MPa until a lid block lifted
  (commit "feat: keep voided elements out of the NMD stress averaging").
- Why dry cutoff elements: only freezing (`fluid_source.melting_law`) takes phi below
  `porosity_min`, and there the compaction viscosity sits at its cap. A dry element cannot relax
  an increment NMD lends it, so a dry cutoff hinge loaded the dry roof beside it until the roof
  failed (commit "feat: keep voided elements out of the NMD stress averaging"). Wet cutoff
  elements keep NMD. Masking every cutoff element leaves NMD nothing to average (the same as
  `is_using_mixed_stress = no`) and moved the shallow melt by -50 %: rejected.
- Without a melting law the dry rule never fires.

Default: on where `cavitation`, `compaction_yp_pair` and `control.is_using_mixed_stress` are all
on (Note). If the user sets N2 off with G2 on and mixed stress on, a Warning names the run that
ran away with that combination (`rm-evp-f0` family). Gates: cf-t0 item 8,
`test-cf-cavit-n2-tiny.cfg` (+ switch-off twin) and `test-cf-cavit-n2-dry-tiny.cfg`,
`cf_nmd_void_check.py` (`doc/dev/compaction-flow-tests.md`).

## void-closure

Two kinds of void exist, and the code must keep them apart:


For an interior pair element that is not held, the two exchange terms add up to exactly
`-dvol/S_f`, for any `r_b`. So the fluid row is pure mass balance:

    S_f dpf = -dt (div q - (r_rho - 1) Gamma_v) - dvol


- Rejected: a solid-row eigenstrain for the phase-change volume. It is a no-op for pf in the
  pair (the exchange sum becomes `-(dvol - eps)/S_f`, the source it replaced); only `P_e` moves.
- It stops melting from creating the mode. It does not damp a pattern already present (a
  restart of an older run keeps it).

## pressure-jump


    S_f (pf - pf0) + sum_f (W_f/V_e) ((pf - pf0)_e - (x_n - pf0_n)) = S_f (row - pf0)
    W_f = M |E_f| h_f^2 tau*_f / d_f,   tau* = 9 / (32 (lambda + 4G)),  lambda + 4G = K + 10G/3

- `x_n` is the neighbour's pf at the sweep's incoming iterate (`var.cf_pj_it`, Jacobi; exact
  at convergence), `pf0_n` its substep-start value (`pf_base`). `|E_f|/V_e = NDIMS |grad N_i|`
  for the facet opposite node `i`; `h_f^2` is the mean `V^(2/NDIMS)`; `tau*_f` the harmonic
  mean; `d_f` the centroid distance.
- `W_f` is the same from both sides of the facet, so at convergence the exchange conserves the
  mixture volume. It vanishes in a steady state and drains nothing.
- Boundary facets and facets to the pinned band carry no exchange. A void books against
  `S_row = S_f + sum_f W_f/V_e`, so the void stays conservative too.
- `tau*` is the hexahedral value of Camargo et al. (x3 on tetrahedra), so one `M` differs
  between 2D and 3D.




## checkerboard-flag


- `control.compaction_checkerboard_stop` ends the run cleanly at the first output above it (exit 0,
  manifest `stopped_by = compaction_checkerboard_stop`).

## output-and-restart

- Frame field `vapour porosity` (every output under `cavitation`). `.compaction lim_cavit`
  counts elements with `vap > 0` after the last pf update; `.compaction st_vap_total` is
  `sum(vap V)`. The void is not melt: the melt ledger does not include it.
- Restart reads `vapour porosity` back. A frame without it (the floor was off) starts the floor
  with no void and a Warning; a run that had the floor all along would differ.
- Remesh: `cf_phi_vap` is persistent state, NN-remapped like `fluid_pressure` (`inject_field`,
  untouched elements verbatim). The top row is then reset to 0 (remeshing.cxx): a remapped
  void there would never close. `cf_pj_it` is sized 0 when the term is off.

## input-checks

`validate_parameters` (input.cxx):

- G2 requires `cavitation` and `compaction_yp_pair`; N2 requires those and
  `is_using_mixed_stress`. Both stop the run otherwise.
- The pressure-jump rules above.
- Without compaction flow, an explicit `cavitation`, `compaction_cavitation_finite_strain`,
  `compaction_cavitation_nmd_exclude` or `compaction_pressure_jump_rate != 0` is an orphan and stops the run.
- Each derived default prints a Note: archived cfgs that relied on the old defaults must set
  the switch to `no` to reproduce their runs.

## known-limits

- The frame takes the full element strain while voided: the solid row uses `X = P_e_old -
  K dvol` whatever `vap` is. A voided element that recompresses closes its void by `dvol` and
  loads `P_e` by `-K dvol`. A unilateral void-frame contact was designed but not built; N2 took
  its place.
- The void is hydraulically dead: permeability reads phi only, so an open void beside a melt
  pond takes no melt (no dike path), and it carries no heat.
- N2 with the dry rule: open `DEV` in `NMD_stress` (a deep failure after a remesh in one rift
  arm stays; 3D untested; a +10 % shallow-melt shift is unattributed).
