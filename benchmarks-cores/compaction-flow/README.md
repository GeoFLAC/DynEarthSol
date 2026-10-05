# compaction flow-flow — solitary-wave benchmark set

Five 2-D compaction flow (McKenzie compaction) cases on ONE compaction-flow point (φ0 = 0.03, A = 3,
k0 = 1e-9, n = 3, η_f = 10, r_ζ = 1, η_s = 1e19, melt weakening α = 25, Δρ = 600 kg/m³,
w0 = 16.72 km/Myr, δ_c = 160 m = 3.2 cells at h = 50 m) that differ only in seed
geometry, rheology, coupling and `dt_fraction` (0.3 in the two viscous arms, default 1.0
in the pair arms). All were parse- and smoke-verified (30 steps, exit 0)
on 2026-09-23; none of the 100–240 kyr runs has been completed from these files yet.

| cfg | seed | rheology | coupling | banner target | expected |
|-----|------|----------|----------|---------------|----------|
| `column-solitary-viscous-2d` | 1-D column, RK4 exact | viscous | legacy | c = 6.046 w0 = 101.1 km/Myr | 98–100 % (the reference arm) |
| `blob-solitary-viscous-2d` | radial Gaussian, σ = 400 m | viscous | legacy | same d = 1 line | 0.85–0.91 × (d = 2 blob; precedent 84.7 %) |
| `blob-solitary-maxwell-2d` | radial Gaussian | maxwell | Y&P pair, anderson pf solver, no cap | pair law c = 5.395 w0 = 90.2 km/Myr | 0.85–0.91 × (precedent 83.5 %) |
| `blob-solitary-evp-2d` | radial Gaussian | elasto-visco-plastic | pair (anderson, no cap) + C1 bulk yield + C3 dilatancy + cavitation | pair law (reference line only) | near the maxwell twin; read `.compaction` n_bulk_yield / melt_plastic |
| `low-phi-layers-evp-2d` | radial Gaussian in a 2–5 km mantle under a φ = 0.01 crust | EVP, 2 materials | pair + C1/C3 + frame yield 50 MPa (crust) + φ_c = 0.02 | not a speed test | pond under the lid, trap-gate infiltration front |

Rules that the headers spell out and that are easy to get wrong:

- **Score against the banner line the run prints.** Legacy (viscous) arms → the legacy
  c; pair arms → the "YPC15 finite-phi0 pair law" c. Never against 2A+1 = 7.
- **The banner c is d = 1.** A radial blob has no exact eigenvalue and runs at
  0.85–0.91 × the column law at the same A (S&S 2011; DES h-ladder limit 0.853).
  Only the column arm is a pass/fail speed test.
- **Measure with a masked instrument** for blobs (half-max core centroid or peak cell); the wake makes a whole-anomaly centroid read a spurious
  deceleration. For the column, `analysis/examples/19` (windowed xcorr).
- `benchmarks-cores/compaction-flow-tests/cf_magmon_speed_check.py` defaults to Δρ_eff = 471.3 (the old
  1573 K / α = 3e-5 cfgs); for these files pass `DES_DRHO_EFF=600`.
- `.probe` (one CSV line per step) sits at mid-depth on the axis for the four
  solitary-wave arms (the wave passes at ~25 kyr for the column, ~30 kyr for the blobs) and 1 km deep inside the crust for the
  layered case (P_s − pf must hold the drained line).

Run one case (always cap at 6 threads):

```bash
cd benchmarks-cores/compaction flow-flow && OMP_NUM_THREADS=6 ../../dynearthsol2d column-solitary-viscous-2d.cfg
```

The two pair arms run the Anderson pf solver uncapped (`compaction_pressure_solver = anderson`, `compaction_aa_max_cfl = 0`):
measured against Picard on both rheologies over 40 kyr, the wave is unchanged and the run is 20x cheaper
(`aa-solitary/REPORT.md`; the sweep's arms and Picard twins are the `aa-solitary/sw-*` cfgs). The viscous
arms cannot use it (anderson needs the pair, the pair rejects `rheology_type = viscous`).

Frame-0 check of the five seeds and probe positions: `analysis/examples/231_two_phase_flow_cfg_set_ic.py`.
