# Force assembly, PT constraints and material trials

Failed-trial checks cover both relaxation options and both tolerance modes. Running-scale PT must preserve
the committed residual maximum, pending remesh exclusion, velocities and material
history when an iteration cap rejects the candidate.

Run from this directory:

```sh
make check ndims=2 backend=asan
make check ndims=3 backend=asan
OMP_NUM_THREADS=4 make check ndims=2 backend=omp
OMP_NUM_THREADS=4 make check ndims=3 backend=omp
make check ndims=2 backend=acc
make check ndims=3 backend=acc
```

OpenACC requires NVHPC, the production build dependencies and a GPU. `GPU_CC`
defaults to the detected device and can be overridden. Accelerator checks use the
root build graph; do not run them concurrently with another root build. The test
entry point replaces only application `main`; all physical routines are real.

The test is built with the rounding of `nofma=1`. The results of `portable_math.hpp`
and of the eigenvalue routines in `3x3-C` are compared with stored hashes, on the
host and in a kernel. A hash changes with a compiler flag that alters rounding, or
with a change of a function. For an intended change, store the hashes that the failed
check prints.

Two positively oriented simplices share one vertex. Checks cover cancellation,
Neumann traction, gravity with porous bulk density, and artificial damping.
The optional output is the unprojected assembled physical force before damping.
Supplying it must preserve both existing outputs bit for bit. The PT damping
bypass must return the raw force; damping it once must recover the legacy result. Analytic assertions
use `abs(x-y) <= 1e-9 + 1e-14*abs(x) + 1e-14*abs(y)` in the fixture's force units.

`mode=BASE` calls the old five-argument API. In both modes the residual is the
assembled force before damping; `B0` also checks it bit for bit against the
undamped output. The default `mode=B0` exercises the optional undamped output.
Both modes now require the current source tree for the added PT tests. The fixture
also checks affine constraint fixed points, projector symmetry/idempotence/rank,
oblique horizontal normals and imposed edge motion; pressure-only responses for
elastic/Maxwell/viscous/EP/EVP at Biot coefficients 0, 0.6 and 1; plane-strain yy;
repeated shear and yielded plastic trials; and frozen initial RSF properties.
It does not qualify full-solve convergence, remeshing or physical RSF aging.
`rotate_stress` is checked against dt·(Ω·σ − σ·Ω) under a rigid spin, for
stress and strain, and a uniaxial stress is turned through 45 degrees.
The viscosity's activation-volume factor is checked against exp(P·V/(nRT)).

The elasto-visco-plastic fixture gives `rh_evp` and `rh_evp_rsf` a Maxwell
candidate with the smaller second invariant, on each side of the yield surface;
the stored stress and plastic strain must be those of the Maxwell model inside
it and those of the plastic model outside. Under Duvaut-Lions the plastic candidate is the
relaxed stress: a Maxwell candidate outside the surface but nearer to it than
the relaxed stress must be kept. `--reject-evp-jump` has both
candidates outside with the plastic return rejected; the run must stop with
status 54. `--reject-evp-jump-tau=r` does the same under Duvaut-Lions with
tau = r dt: a rejected return leaves no relaxed stress to compare with.

`../functional/pt_initial_checkpoint.py EXECUTABLE CONFIG OUTPUT_DIRECTORY`
uses a supplied short PT case to check that frame-zero initialization
is complete, then compares all physical frame fields after a frame-zero
restart. Only the wall clock, the provenance and the frame id are excluded from byte
comparisons.

The initial fixture was authored by Qwen3.8-27B-FP8 under supervision. Codex added
the real material/body-force fixture, null-output equivalence checks and build
drivers, and independently validated the baseline and changed implementations.

The PT constraint/material and initial-checkpoint tests were added by Codex.

The PT residual reduction is tested directly with first/last-node loads, unit,
1e200 and 1e-200 force scales, zero free rank and nonfinite inputs. Integration
comparisons must also use a common mesh and a nonzero initial imbalance: a solver
exit code alone cannot rule out falsely reported convergence on a backend.

The material fixture also calls the actual PT solver with iteration caps 1 and 3,
zero stopping tolerance, nonzero shear velocity and a pending pressure increment.
For elastic/Maxwell/viscous/EP/EVP it requires a positive residual and iteration-limit
failure, then checks exact restoration of stress, strain, all seven captured scalar
histories and velocity. Pressure inputs, physical time/dt and array identities must
remain unchanged. The three-iteration case exercises numerical updates before
rollback. These are rejection/lifecycle checks, not convergence benchmarks.

A planar Winkler fixture checks the trial-height load against the independent
spring resultant `Delta Fz = -rho*g*area*dt*vz`, for dry and hydraulic boundary
densities in 2D/3D. Repeated dt values and a return to dt=0 must recover the same
forces without changing coordinates. The failed-solve lifecycle fixture enables
surface diffusion and requires both the per-step `dh` and accumulated `dhacc`
sentinels to remain untouched by PT iterations. Accepted physical surface updates
are checked separately by the integration lifecycle, not by these force tests.

The Darcy fixture checks the zero-gravity limit of the actual hydraulic update.
Constant hydraulic potential must remain stationary; a nonconstant pressure field
must diffuse with zero net fluid change on the closed two-element mesh. Adding a
hydrostatic background at nonzero gravity must leave the pressure increments and
diffusivity unchanged. These checks run in both dimensions and all test backends;
they do not establish the accuracy of the coupled consolidation time integration.

The constant-load integration regression in `../functional/pt_residual_output.py`
checks both held equilibrium and a load doubled on restart. With the supplied
running-scale elastic example, steps 2/3 must be accepted without relaxation
updates. `../functional/pt_maxwell_creep.py` checks continued traction-driven
Maxwell creep for 100 steps against a homogeneous discrete reference. Commands
and the meaning of candidate evaluations are in `../../doc/pt-solver.md`.

Mohr-Coulomb checks prescribe plastic increments and reconstruct elastic trial
stresses from final stresses on a single face or either edge. Positive and
negative cohesion slopes, dilation angles 0/30 degrees, and equal/unequal edge
multipliers must return to those targets. Rebuilding strength from the recorded
plastic history and applying a second zero-strain step must preserve yield and
history. Plane-strain trials at and on either side of the tensile cap check the
uncut edge return below the cap and, above it, the property checks below.

Returns over the whole strength law are checked by their properties: inside
the shear surface and tensile cap of the stored history and on one of them,
principal order kept, history equal to the measure of the plastic strain implied
by isotropic compliance, that plastic strain a nonnegative combination of the
flows of the active surfaces, nonnegative plastic work, and unchanged by a
second, unloaded update. Cases: a
cohesion drop faster than elastic unloading (the return must reach the residual
strength), also from a nonzero history whose distance to the breakpoint rounds
one ulp short, a cohesion that drops or rises at one plastic strain (`pls0 =
pls1`), also where the return lands exactly on it (the strength there is the
next piece's), two materials whose mean cohesion rises at once and then falls,
at once or over a range (the return lies past the fall), with option 1 a piece
past a cohesion jump whose friction softens while its cohesion hardens, where
`g = recorded - delta` is below 0 at both ends and above 0 between (the return
lies there), also where the trial yields only within the piece, not at its ends
nor where a golden-section search starts, and where cohesion and friction nearly
cancel in the yield function there, in 3D a piece where the active set of the
return goes from two faces and the cap to two faces, all three faces and back
(g is below 0 at both ends and above 0 between, the return at the apex of the
faces), and a piece softening friction and cohesion where g is above 0 at
both ends and below 0 between (the return is its first root); with either option,
in 3D and plane strain, a steep cohesion fall past a jump where the return moves
from a face to an edge and g rises, falls to its first root and rises again
(ending at 1.7e-5 or 2e-5), friction and dilation
softening within the step, tension with a
friction angle constant or 1e-8 degrees from constant (the two returns must
agree), rate-and-state softening to its residual cohesion, a single state update per
step, and friction softening whose stress lies on the face of the stored
friction coefficient, and in 3D biaxial
and triaxial tension, tension-shear corners and the cone apex. The pure 2D,
two-principal-stress formulation (not plane strain) runs the same property
checks for softening past the segment, friction and dilation softening, and
tension at the cap, the face-cap corner, the cap-cap corner and the apex; a
softening case with dilation 0 and 30 degrees also checks that the strength
rebuilt from the stored history keeps its single-face result on yield.

The Mohr-Coulomb tests run twice, with `control.iterative_return_mapping_option`
0 and 1. Where friction or dilation weakens, option 1 is checked against the
strength of the stored history as above. Option 0 is checked against the
friction and dilation at the start of the step, without the second update,
which may yield again because the stored history has weakened them; its
rate-and-state case stores the coefficient of the start of the step.

`check.sh` also runs a non-finite trial in a separate process. It must report
its cause and first element and exit with status 54 on every test backend. So
must two laws that jump up where the return would land, so that no plastic
increment records itself: a cohesion rise, and a tensile cap that opens where
the friction softens to 0 (option 1; pure 2D in 2D, since plane strain measures
plastic strain by its largest shear).
The material kernel completes before the host checks this return status.

For a fixed friction angle, the closed-form return uses
`H = 2*sqrt(Nphi)*dc/d(plstrain)`. Its strength increment is `H*depls`, using
exactly the increment stored in history. On an edge, isotropic elasticity fixes
the difference `d` of the two face multipliers. Their sum `s` satisfies
`E*s + H*depls(s,d) = R`. The recorded plane-strain measure is piecewise linear
in `s,d`; the 3D measure has `depls^2 = A*s^2 + B*d^2`.

The closed form is kept only while the increment stays on the law's linear
piece with fixed angles and tensile cap; plane-strain tension always uses the
general return. Pure 2D uses the same general return over its one shear face
and two tensile caps. Otherwise `consistent_return` solves
`depls = recorded(return at strength(plstrain + depls))`; with option 0 the
strength holds friction and dilation at their values at `plstrain`, so only
cohesion and the tensile cap change with `depls`: for a fixed strength
it takes the first active set of the three shear faces and three tensile caps
(fewest first) with nonnegative multipliers, kept order and no violated
surface, and it searches the law's linear pieces in order, so a cohesion drop
faster than elastic unloading continues to the residual strength. Localization
from such softening needs mesh regularization, which is not part of this
return.
