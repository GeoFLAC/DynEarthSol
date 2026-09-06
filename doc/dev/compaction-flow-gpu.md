# The compaction-flow chain on the device (`openacc=1`)

The `openacc=1` build runs the compaction-flow chain on the GPU: every loop in `compaction_flow.cxx`, the compaction flow
cache and accumulate loops in the main loop (`dynearthsol.cxx`) and the helpers they call. This
note gives the rules the port follows, how to check a change on the device, what was measured
and what stays on the host. The CPU path does not see any of it: the pragmas are invisible to
clang and gcc, and `make cf-t0` stays bit-exact across the port.

## 1. What runs on the device

- Every loop in `compaction_flow.cxx` (28 at the port; more since, each with the same form) and the
  five compaction-flow loops in the main loop carry the house sandwich: `#ifndef ACC` OpenMP, else
  `#pragma acc parallel loop gang vector`, with the reductions mirrored. `schedule(dynamic)`
  stays on the OpenMP side.
- Device-callable helpers (`#pragma acc routine seq`): `darcy_flux_bc_node`, `decomp_pe_solve`,
  `bg_phi_elem` (a hand loop replaces `std::max_element`, same result),
  `SurfaceTopo::elev / zeff / heff_at` (geometry.hpp) and `second_invariant*` (utils.hpp).
- The chain's scratch copies (`pf_start = pf`, `phi_vap_start`, `pf_prev`,
  `phi_coeff = porosity`, the `divq_avg` zeroing) are copy kernels (`copy_elem_field`).
  As host vector assignments they moved the arrays off the device and back every substep.
- One reduction per pf substep: the `div(q)` budget sums and the evolve counters go through
  per-element carriers into a single reduction.
- The melt budget (`cf_budget`) is host-resident, and no kernel reads a field of it.

## 2. Rules for a change to the chain

- **Every kernel in the chain is `async`.** nvc++ puts synchronous kernels on a separate queue,
  so a synchronous kernel is not ordered after earlier async work. A synchronous reduction that
  reads an array the chain is still writing gives NaN (the cavitation case at step 10).
- **A `#pragma acc wait` comes right before each host read of a kernel result**: a reduction
  scalar, a budget value, a `.compaction` writer, a Gram row of the Anderson solver. It also comes
  before a local table dies while an async kernel still reads it. `compaction_flow.cxx` marks each wait
  with the reason.
- **A `+` reduction that feeds the physics must be run-to-run bit-exact on the GPU.** If the
  cross-gang combine of nvc++ ever turns out order-dependent, move it to per-element partials
  and a fixed-order sum. A reduction that only feeds the budget log may stay a reduction.
- **No `std::vector<bool>` reaches a kernel.** The bit-packed proxy read returned run-to-run
  different values for hundreds of deep elements (`is_top_elem`, now `int_vec`).
- **No stack-local struct with pointer members is dereferenced in a kernel**, except through
  the implicit copy-in of a reference parameter (`const SurfaceTopo&`, `const double_vec&`,
  `var`). nvc++ 26.5 adds two traps that 25.7 does not show: a `std::unique_ptr` member read in a
  kernel, and `std::vector<T*>::operator[]` in device code (it returns the address of the
  vector's own buffer). Read the marker set with `var.markersets.front()`, not `[0]`, in
  device melt-rate code (commit "fix: read the marker set with front() in the device melt
  rates").
- **No `const` local in a `shared()` clause.** gcc <= 8 refuses it; use a plain local.

## 3. How to check a change on the device

1. CPU: `make cf-t0` bit-exact against pins from the parent commit.
2. GPU pins with blocking launches: `make set CASE=<case> ACC=1 DEBUG=1`
   (`CUDA_LAUNCH_BLOCKING=1`).
3. GPU gate with async launches: `make cf-t0 ACC=1`. Each case must be bit-exact async against
   blocking, and bit-exact run to run.
4. GPU against CPU: round-off only. With a non-FMA build the drift stays below 8e-9 in every case
   without a remesh. Each remesh seeds about 1e-5 in the remapped element fields, and the damage
   cases (many remeshes) grow it to O(1) by step ~200. This drift is systematic (the FMA and
   non-FMA GPU builds agree to 1e-5), not chaos.
5. `-Minfo=accel` names a GPU kernel for every chain loop and no "serial kernel".
6. Build with both nvc++ 25.7 and 26.5: the traps in section 2 show only on 26.5.

## 4. Measured (provisional, one GPU each)

- Port, RTX A5000 (cc86): 28/28 `compaction_flow.cxx` loops offloaded. Unified-memory migration on the
  30-step cavitation case fell from 1.0 GB to 113 MB. 95k-element viscous case: 92.9 s/step
  (host chain under nsys) to 0.156 s/step, then 0.096 s/step after the one-reduction substep;
  CPU 8 threads 0.192-0.234 s/step. Source: commit "feat(acc): port the compaction-flow loops to the device".
- Gate, A100 (cc80, nvc++ 25.7, managed memory): 25/25 async against blocking bit-exact, 11/11
  restart compares bit-exact, the check scripts pass, Skempton B = 0.9125 (the CPU value). The
  3-D facet case passes too.
- Tiny cf-t0 cases run 4-9x slower on the GPU than on 6 CPU threads: launch latency dominates.
- A non-FMA GPU binary showed wall times from 9 s to 454 s on the same tiny case with the same
  step count, on an idle GPU (host thread in `sched_yield`). Not isolated; the FMA build was
  steady.

## 5. Tried and reverted

- Hoisting `(*var.X)` to references before each chain kernel: no gain in three A/B pairs
  (0.055 vs 0.055, 0.018 vs 0.018, 0.086 vs 0.090 s/step). The remaining unified-memory events
  come from other files' header reads that share pages with host-read headers. The fix would be
  an arena allocator; not done.

## 6. Not handled (deliberate)

- `write_cf_probe` stays on the host: a per-step CSV of a few scalars.
- `SurfaceTopo::build` stays on the host: it is mesh-frozen for the step, the same pattern as
  `geometry.cxx`.
- 3-D on the GPU: both dimensions compile; only the 3-D facet case of cf-t0 has run.
- Float decisions on the GPU path that may still differ from the CPU after a remesh: the first
  containing candidate of the float kNN list in the remap (`find_acm_elem_ratios`), the marker
  remap (`markerset.cxx`) and the nearest-marker copy in replenishment. Untested. The float
  `dist2 < 1e-15` tests were tested and are not the cause.
