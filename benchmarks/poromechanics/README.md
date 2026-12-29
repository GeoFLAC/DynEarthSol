# Poromechanics benchmarks and analytical references

Inputs, analytical references and study runners live here. The complete theory,
benchmark comparisons, application figures and figure scripts live in the
[DES manual](https://geoflac.github.io/DynEarthSol/). Set `DES_DIR` to this checkout when using its
`docs/benchmarks/poromechanics/img/_src/` figure scripts.
The [poromechanics theory](https://geoflac.github.io/DynEarthSol/docs/theory/poromechanics)
describes the formulation and diagnostic fields.
Generated study results are ignored by Git. Run and check them on a compute host.

For saturated poromechanics, enter the drained frame bulk modulus `K_d` in
`mat.bulk_modulus`. Biot coupling gives the undrained bulk modulus
`K_u = K_d + alpha^2 M`, which enters the explicit pressure-wave timestep bound.
Set initial porosities in `ic.porosity_by_mattype`. At zero porosity the
solid initially has no pressure coupling. With evolving porosity and
finite-density flow, plastic dilation can [create storage](pore-storage.md).
Porous elements assemble the nodal pressure equation, and facets of
nonporous elements carry zero hydraulic flux. All rocks share one pore fluid.
In mixed marker elements, intrinsic permeability uses the harmonic mean
including the impermeable constituents.
If the reference rock is nonporous, the first porous rock supplies the
elastic and storage properties for the initial undrained load.
For porous materials, supply either the grain
bulk modulus in `mat.bulk_modulus_s` or the Biot coefficient in
`mat.biot_coeff`. DES uses `alpha = 1 - K_d/K_s` to derive the other
coefficient or check a pair. Omitting both assumes incompressible grains
and gives `alpha = 1` and `1/M = phi/K_f`. For a homogeneous isotropic
single-mineral frame, compare `K_u` with the measured undrained modulus
using [Gassmann's equation](https://doi.org/10.5194/se-16-1227-2025).

Build both CPU executables from the repository root, then run:

```sh
make -j2 ndims=2
make -j2 ndims=3
python3 tests/functional/hydromechanics/check_theis_reference.py -v
python3 tests/functional/hydromechanics/check_terzaghi_reference.py -v
python3 tests/functional/hydromechanics/check_averaged_aquifer_reference.py -v
python3 tests/functional/hydromechanics/check_unsaturated_reference.py -v
python3 tests/functional/hydromechanics/check_wells.py ./dynearthsol2d benchmarks/poromechanics/results/wells-2d
python3 tests/functional/hydromechanics/check_wells.py ./dynearthsol3d benchmarks/poromechanics/results/wells-3d --ndims 3
python3 tests/functional/hydromechanics/check_poroperm.py ./dynearthsol2d benchmarks/poromechanics/results/poroperm-2d
python3 tests/functional/hydromechanics/check_poroperm.py ./dynearthsol3d benchmarks/poromechanics/results/poroperm-3d
python3 benchmarks/poromechanics/consolidation.py --output benchmarks/poromechanics/results/baseline
```

NumPy and SciPy are required. The consolidation runner uses one OpenMP thread
and a 180-second timeout per DES run. It reports pressure and settlement
errors at the sampled times. Use a new output directory for each run. To
analyze saved runs:

```sh
python3 benchmarks/poromechanics/consolidation.py --output benchmarks/poromechanics/results/baseline --analyze-only
```

### Mechanical wave limit with pore pressure

With `control.has_local_time_stepping`, an intact solid takes the same mechanical
step with hydraulics on or off. Without it, DES keeps a fifth of the undrained
crossing time described in `doc/time-step.md`.
For a porous solid, start with the existing dry elastic step $t_d$ before
`dt_fraction`. Account for the change in inertia and add the stiffness
from pressure feedback once. Let $B_e$ be the local undrained increment
($\alpha^2 M$ for a uniform saturated material). For evolving pores DES
uses the largest corner response in `hydraulic_wave_increment`.

For a linear simplex with $N=d+1$ nodes, minimum altitude $h_e$ and
shape functions $L_i$, each $|\nabla L_i|\leq 1/h_e$. Therefore
$|\nabla\cdot u|^2\leq (N/h_e^2)\sum_i |u_i|^2$. Dividing the added
stiffness energy by the lumped mass form with nodal shares $\rho_e V_e/N$
bounds the added squared frequency by $N^2 B_e/(\rho_e h_e^2)$.
For linear Biot storage the volume-weighted nodal projection also
satisfies this bound by Cauchy–Schwarz. Using the
[central difference limit and element bound, Eqs. 12.15–16](https://www.sandia.gov/files/sierra/SM_Theory_5_18/main/dynamics.html)
gives the estimate

$$
\frac{1}{t_{\rm wave}^2}
= \frac{1}{r\,t_d^2}
+ \frac{N^2}{4}\max_e\frac{B_e}{\rho_e h_e^2}.
$$

* With physical inertia, use the density at residual saturation (full
  saturation for single-phase flow) as a lower bound for $\rho_e$.
  Set $r=\min(1,\min_e\rho_e/\rho_{s,e})$ to account for lighter pores.
* With scaled inertia, $r=1$ and $\rho_e=K_{d,e}/v^2$ for the scaled
  speed $v$. Global velocity scaling also imposes a density floor.
  DES takes the larger of the two separately reduced minima of
  $\rho_e h_e^2/B_e$. This conservatively bounds the minimum of
  the elementwise maxima and needs no second mesh pass.

At zero coupling the pressure term vanishes. For finite positive fluid
and grain moduli, $0\leq\phi\leq\alpha\to0$ gives $B_e\to0$ and
$r\to1$. The estimate inherits the dry CFL assumptions on mesh quality,
elastic contrasts and time integration. Nonlinear opening and Darcy
transport still have their own step controls. A prescribed `fixed_dt`
bypasses the automatic wave estimate.

### Separate mechanics and Darcy time steps

With explicit finite-density flow and an automatic mechanics step, local
time stepping separates the two clocks. Set `hydraulic_dt_multiplier = 0`
to request automatic hydraulic timing; omitting it keeps the global limit.

```ini
[control]
has_hydraulic_diffusion = yes
fluid_mass_option = 1
fixed_dt = 0
has_local_time_stepping = yes
hydraulic_dt_multiplier = 0
```

DES then takes the minimum of the coupled wave CFL and all other applicable
mechanics, advection and thermal limits, scales it by `dt_fraction`, and
applies the finite-density predictions below when applicable. Darcy
diffusion constrains the internal pressure steps. This requires explicit
pressure coupling (no PT, and pressure feedback in quasistatic runs).
The finite-density solver can also use stabilized stages, local clocks and a
compact exponential response for fast pressure differences. Without local time
stepping, the linear storage and finite-density solvers use explicit pressure
substeps, and the mechanics step keeps the diffusion limit below.

`control.hydraulic_dt_multiplier` adds a diffusion limit to the mechanics step.
Let $h_e$ be the smallest altitude of element $e$ and $D_e$ its hydraulic
diffusivity bound. At the default of one DES uses $(\min_e h_e)^2/(2\max_e D_e)$.
A multiplier $m>1$ multiplies this limit. With local time stepping DES uses
$m\min_{e:D_e>0} h_e^2/(2D_e)$ instead, so a fine, impermeable cell
cannot set the diffusion scale for distant permeable rock. If every
$D_e$ vanishes, diffusion imposes no limit. The pressure solver uses
its assembled bound to choose the substeps. The explicit hydraulic wave limit
applies to explicit mechanics. With pseudo-transient mechanics, check
accuracy by reducing the multiplier or timestep when deformation and pressure
change on comparable time scales. In Terzaghi's instantaneous loading problem,
resolve the load and initial transient with small common steps before
increasing the multiplier during consolidation.

With local stepping, saturated single-network linear Biot flow reuses slow
element fluxes across pairs of explicit steps. The [time-step description](../../doc/time-step.md)
gives the row test and stability argument. The `linear_flux` case in
`check_hydraulic_multirate.py` compares pressure against a refined global
Euler calculation and checks the integrated boundary volume. The `thermal_flux`
case checks the water and heat carried by a prescribed inflow.

For finite-density water with explicit pressure coupling, automatic steps
at $m=0$ or $m>1$ can shorten near first wetting. Let $h$ be the
proposed mechanics interval after all limits and `dt_fraction`. For
$B=\max_e(D_e/h_e^2)>0$, define $h_D=\mathrm{dt\_fraction}/(2B)$ and
$h_f=\max(h/4,h_D)$. The wetting adjustment never increases $h$.

* At the wet edge of an initially intact element, DES extrapolates one
  elastic stress increment at fixed strength. Let $t_y$ be the predicted
  time to the shear or tensile surface. If $t_y\le h$, automatic coupling
  ($m=0$) approaches contact with $\min(h,h_f,\max(h_{min},t_y/2))$.
  Here $h_{min}=\max(h_D,0.05h_f)$. Recomputing this floor from the
  unrestricted interval avoids a sequence of cuts tending to zero.
  The stress update locates contact on the actual elastic trial path.
* Otherwise the preceding interval $\Delta t$ gives an inventory rate
  $r=\max |M_1-M_0|/(\Delta t\max(M_0,M_1))$. Here $M_i$ is physical water
  mass on a nodal patch, excluding the splitting buffer. The maximum covers
  free nodes with positive final mass and a pressure change. For $r>0$
  the next interval is $\min(h,\max(h_{min},0.05/r))$. Filling at constant
  vent pressure alone does not shorten the step.
* For $m>1$ or without evolving openings the floor remains $h_f$ and the
  forecast selects $\min(h,h_f)$. Fixed steps and $m=1$ retain their
  usual limits. The 5% target guides step selection. Check the achieved
  accuracy by refining the time interval.

To predict whether incoming water can pressurize a new pore, the solver
first computes the dilation without that water. This trial uses the same
plastic return and dilation limit as the stress update. A negative
pressure-shifted yield intercept can rule out the closed form. In that
case the full return still determines how much water the opening needs.
The trial changes no history. Only the accepted transport step moves water.

### Automatic coupling interval

At $m=0$ explicit finite-density runs also compare two time integrals
after the pressure correction, momentum update and velocity constraints.
Let $H$ be the CFL and other mechanical limits after `dt_fraction`,
before the wetting adjustments above, and $h$ the step just completed.
The estimates compare endpoint quadrature with a linear ramp over $h$.

* For the load on the solid, use the maximum absolute isotropic stress
  correction divided by the largest absolute mean normal stress just
  before or after correction in the coupled cells. This is $r_s$.
* For the loading of the water, evaluate the velocity divergence $d_0$
  and $d_1$ at the two endpoints on the same final simplex. Let $L$
  denote the longitudinal modulus used by the wave limit and $B_u$ its
  undrained increment. In a homogeneous saturated material
  $B_u=\alpha^2 M$ with Biot modulus $M$. Use the same corner bound as
  the wave calculation for evolving pores. The second ratio is
  $r_v=\max_e B_{u,e}|d_1-d_0|/\max_e[L_e\max(|d_0|,|d_1|)]$.
  This scales the variation of the volumetric loading by its mechanical
  effect. The ratio vanishes when the fluid provides no stiffness.

Take a ratio with zero scale as zero. For $r=\max(r_s,r_v)>0$, the
normalized endpoint discrepancy is $hr/(2H)$. With smooth loading the
local discrepancy is quadratic in the step for fixed reference scales.
Using the [first-order step controller](https://sundials.readthedocs.io/en/v6.0.0/arkode/Mathematics_link.html)
with a 5% target gives a prospective interval
$\sqrt{0.1hH/r}$. Clip it to $[H/4,H]$ and take the smaller of this
interval and the wetting prediction. Without a signal the coupling
estimate allows $H$. Even sealed pores can change the interval.
Remeshing may shorten it again. Restart uses the saved next interval
when the timestep controls are unchanged.

The two ratios are indicators. They do not bound the accumulated
error in pressure, strain or velocity. A first step has no preceding
signal. Abrupt loading, yielding and changes in wetting can violate
the smoothness assumption. No step is repeated by this controller.
Use smaller `dt_fraction` values to check the coupled solution at
matched physical times.

With `debug.dt` enabled, the automatic mode reports the selected interval
$\Delta t$ in seconds and the dimensionless ratio $2 B\Delta t$. This
ratio compares the interval to the elementwise diffusion estimate before
safety scaling. The assembled pressure rows and integration method
determine the actual stage count. The `Coupled step` line gives the
completed interval, ceiling and next interval in seconds and the
dimensionless stress and volume ratios.

For explicit finite-density coupling, `debug.dt` also reports the
largest local discrepancy in the time integral of the isotropic
stress correction, in Pa s. With $h$ the mechanical step and
$c_e$ the normal stress increment applied by the hydraulic corrector,
the diagnostic is $h\max_e |c_e|/2$. It compares holding the final
correction over the step with a linear ramp from zero to that value.
It includes the change of frame stiffness in the mean stress and is
evaluated before nodal smoothing. For smooth loading it scales as
$O(h^2)$ per step. It omits deviatoric rescaling and cannot bound
trajectory error or detect a pulse that returns to its initial value.
It does not change the mechanical CFL or require a second solve.

For finite-density water, a prescribed pressure contributes to boundary
exchange and donor limits. Only free pressures constrain pressure diffusion.
In isothermal flow without sources or imposed fluxes, a vented opening
with no host pores can be empty or drain at zero pressure. While it
receives no water, a mass change affects its fill. Its saturated pressure
slope sets neither the diffusion nor the density drift limit. The local
flux sampling and donor inventory checks still apply. Each assembly
restores both pressure limits as soon as inflow occurs. If the net
rate equals the negative outgoing rate, a small incoming transfer
may have been lost to rounding. In that case the solver checks the
signed pairs before dropping either limit. Empty, isolated nodes
need no pair scan.

For finite-density water, DES can group up to eight initial hydraulic step
lengths when the mechanics interval spans at least sixteen such steps.
Sealed faces, constant pressure and constant prescribed flux are supported.
Hydraulic local stepping excludes wells, fluid point sources and time-varying
hydraulic boundaries. With heat transport, a slow node integrates the water
and its sensible heat over the same interval. Independent heat sources or a
moving wetting front require synchronized transport.

Elements touching a node with a shorter local limit recompute their Darcy
flux on each fine step. All corners of these elements update pressure on
that step. A smooth slow element uses one shared Darcy flux over its
window $W$. Predict the midpoint pressure at a free node from the net
mass inflow $q_i$ and the local storage slope $C_i$ including lag,

$$p_i^*=p_i+\frac{W q_i}{2 C_i}.$$

Keep prescribed pressures fixed. Evaluate the same P1 gradient, gravity,
density and upwind rule at these pressures. This centers the transport
term for frozen geometry. Retention, a changing wet front or a predicted
log-density change above 0.05 keeps the initial sample. Neither motion
nor a shortened window is guaranteed second-order accuracy. The donor
limit and the two opposite mass transfers still apply on each fine step. After a rejected Euler step, the donor
can supply the same mass over a shorter time. DES recomputes the limit
from the original edge fluxes for the new step. Advected heat follows
the accepted mass transfer. Conduction is unchanged. All pressures
synchronize before surface exchange, remeshing or output. As with other first-order
[flux partitions](https://arxiv.org/abs/1310.7168), check transient accuracy
by reducing the physical step.

For isothermal flow with explicit mechanics, a step spanning at least
64 initial hydraulic limits can use [RKL2](https://arxiv.org/abs/1702.05487), an
explicit stabilized Runge–Kutta–Legendre scheme. It uses the same
boundary and source conditions as the local integrator.
For a cycle of duration $t$ and current row limit $d$, DES uses the
smallest odd $s\ge 3$ satisfying $t/d \le (s-1)(s+2)/4$. This is a
stability requirement for the frozen diffusion operator. It does not
bound the error in the coupled solution.

The quadratic extension assumes a real nonpositive diffusion spectrum.
Density upwinding and gravity can break symmetry. For each free row,
sum $\beta (|F|+\rho_{max}|Q_g|)$ over pairs in its incident elements.
Here $F$ is the instantaneous mass flux and $Q_g$ is the volumetric
gravity contribution. Call this conservative bound $D_i$. DES checks
$t D_i \le C_i/2$ over the entire RKL2 cycle. The exponential update
checks the explicit remainder over each stage. This extra screen
limits drift independently of the Legendre stage count. It does not
prove stability for every nonlinear or nonsymmetric operator.

A quiescent state can use one cycle for the entire physical step $h$.
This requires zero volume, pore and shear motion, no opening material
or carried mass correction, and both incoming and outgoing transfers
over $h$ below one machine epsilon times local mass (or zero).
The usual first cycle spans $u=h/7$. When $64\le h/d\le 640$,
DES can probe the transient in a three-stage cycle of length $2d$
instead. At the first common time it measures the change in flux
before choosing the remaining cycles.

- If the row limit grows by a factor of eight or more, each remaining
  seventh splits into three to damp the pressure transient.
- Otherwise DES retains seven cycles for large changes in log density,
  pressure or net flow. The density check is
  $\beta |q|h>0.05(dM/dp+\mathrm{lag})$ on free active rows, where $q$
  is endpoint net inflow and $\beta$ is fluid compressibility. Rows
  with a limit below $h$ also check $|p(u)-p(0)|>0.05|p(0)|$.
  For free rows with positive storage slope and limit below $6h$, the
  flow check compares the signed transfer $Q$ over $u$ to $u q$.
  The defect is $E=\max |u q-Q|$. Scale it by
  $A=\max_i\max(|Q_i|, u|q_i|,0.05u(q_{in,i}+q_{out,i}))$.
  The last term limits sensitivity to cancellation. Grouping requires
  $(h-u)E\le 0.05uA$. After a short probe with $E>0.05A$, the
  regular damping schedule adds one cycle per factor of two in
  $\min(1,E/A)/0.05^2$, rounded up. This estimates damping cost.
  It is independent of the conservation check.
- For smoother flow the middle $5u$ initially uses one cycle per 128
  current row limits, rounded up and bounded between two and five
  cycles. A suffix of this block can shift time into the last cycle.
  DES tests each suffix and maximizes the net saving in odd stages,
  allocating time in proportion to stage capacities. This cannot
  lengthen the longest cycle.
- When two interior cycles remain and the above free storage rows
  also satisfy $6|p(u)-p(0)|\le 0.05|p(0)|$, DES compares this schedule
  with two alternatives. The first combines the interior into $5u$
  and retains the final $u$. The second combines the entire remaining
  $6u$. Each merge must reduce both stage count and predicted work.

A longer polynomial only extends the diffusion limit. Let $L$ be the
smaller of the current drift and motion limits. If a proposed cycle
exceeds $L$, DES divides the remaining time $r$ into
$\lceil r/\min(h/7,0.95L)\rceil$ equal cycles. It recomputes the
partition at each common endpoint and chooses the odd stage count
for the new cycle duration. The 5% margin allows for changing fluxes.
The stage checks still use the measured limits. First inflow after
Euler startup retains its storage-growth schedule.

A cycle costs $W+(s-1)A$ visits, counting one per element and per
pressure row. $W$ counts the full mesh and $A$ counts the fine set.
The first partition estimates three fine sets using local row limits
below $h$, $5h$ and $6h$. The first set gives a lower bound for the
unmerged schedule under frozen row limits. The two larger sets account
for promotions during longer cycles, including nodes shared by several
elements. Counts exclude MPI ghosts and reuse existing reductions.
Actual masks and stage counts are recomputed at synchronization.

These are scheduling heuristics. Each stage still checks stability
and donor inventory. In a mesh without initial host pores, the intrinsic
mobility is fixed during transport. A cell with exactly zero mobility
then contributes neither a flux nor a diffusion row and cannot promote
a neighbor to the fine time grid. For other cells the flux may be frozen
only if every corner permits seven times the synchronization interval.
The usual schedule also requires the full mechanical step to fit. When
the explicit limit forces extra synchronization, each new window
refreshes the slow flux and its midpoint prediction. Nodes touching a
fast element update pressure at every stage. Other nodes accumulate
the constant transfer once at the common time, including any donor
corrections incurred along the way.
The signed transfers at the two ends of each edge remain opposite.
At a depleted donor the pair history records the accepted transfer.
With `debug.dt`, the donor-limited RKL2 count includes each accepted
stage that rewrites the history for a later stage, once across all ranks.
A rejected cycle clears its count. If a limiter is active, the nominal
RKL2 order can drop.
A rejected exponential update returns to the stabilized selection.
If only drift or motion tightens inside an RKL2 polynomial, DES can
replay the mechanical interval once with that smaller limit. A further
rejection, an inadmissible inverse or an incompatible retention law
can require Euler transport. With `debug.dt`, a rejected integration
reports its proposed time and the limiting scales.
A vented opening can still fill
or drain. Limiting transfers at that front can reduce the time order.

When a new pore tightens the diffusion bound, Euler resolves the first
inflow. If the fine step shrinks during a frozen interval, the next
synchronization uses the shorter of the scheduled interval and eight
current fine steps, with the same half-step allowance at the end.
Both endpoints receive the transfer integrated over the actual elapsed
time. This lets the solver reassess a new pressure mode without waiting
for a clock chosen before the pore filled.

At a common time, each newly active node that still violates the
initial Euler bound or the rejected polynomial bound must have positive
pressure and satisfy
`|dM/dt - M/t| ΔT ≤ (dM/dp + lag) p` before RKL2 can resume. Here
`t` is elapsed time in the mechanical step, `dM/dt` is net inflow and
`ΔT` is one seventh of the mechanical step. For initially zero mass and storage,
`M/t` estimates the demand of the growing pore. This estimate only selects
the integrator. Both methods conserve paired fluxes and invert the same
mass law. For a newly open corner with water, positive liquid pressure
indicates filling is complete even before the corner history is saved.
The diffusion bound can then use the common density on a fully wet
stencil. RKL2 can restart once, spacing at least seven new endpoints
at equal ratios of elapsed time. If density drift restricts the first
span, DES increases the number of remaining endpoints. This balances
the stage counts when storage grows in proportion to time. These restart intervals keep the physical
step as the threshold for freezing flux. The donor depletion limit applies
to each attempted stage. A second rejection repeats the full step with Euler.

### Exponential integration of fast pressure differences

During isothermal, explicit finite-density transport a few saturated
nodes can set a much smaller diffusion limit than the rest of the mesh.
DES can integrate their linearized pressure response over a local step
instead of resolving the decay with RKL2 stages. This selection leaves
the permeability, water law and mechanical CFL unchanged.

Let $F$ be the selected free pressure nodes and $r$ the instantaneous
net mass inflow, including gravity and donor density. At the start of
the mechanical step, assemble the columns $K_{:F}$ of the positive P1
diffusion operator using the element mean density. The diagonal $C$
samples the derivative of stored mass with respect to pressure halfway
along the prescribed deformation at the starting pressure. The forcing
$g$ on $F$ includes $r_F$, the carried split correction and the mass
rate needed to account for changing pore volume at fixed pressure.
For a local step of length $d$, freeze these coefficients in
$C\dot u=g-K_{FF}u$, with $u(0)=0$. The mean pressure increment is

$$
 \bar u=d C^{-1/2}\varphi_2(-d C^{-1/2} K_{FF} C^{-1/2}) C^{-1/2}g,
 \qquad \varphi_2(z)=(e^z-1-z)/z^2,\quad \varphi_2(0)=1/2.
$$

Accumulate $d(r-K_{:F}\bar u)$ on all recipients, including prescribed
pressure reservoirs. Each correction column sums to zero. A zero net
inflow at a fast node can still sustain flow between its neighbors.
The usual mass inverse recovers pressure and liquid content. For the
frozen linear problem the decaying modes approach equilibrium as their
rates grow, while conserved modes retain their storage. Frozen exterior
pressures and coefficients give a first-order approximation in general.

DES tries this path at 256 or more initial stabilized row times per
mechanical step. The exponential already damps the fast linear modes.
DES prices two through seven equal updates, keeping at least one
interior evaluation of the nonlinear flux. For shorter steps it also
prices seven intervals with two through eight local subdivisions.
Here $L$ is the smaller of the motion limit and the drift limit
for the exponential response described below.
When $h/56>L$, the schedule uses $\lceil h/(8\times0.95L)\rceil$
intervals and tests the same local subdivision counts. This keeps
the number of candidate schedules fixed even for very fast drift.
All choices must satisfy the drift and inventory bounds below and
at least halve the estimated RKL2 stage count for the same limits.
For longer steps DES also checks estimated changes in log density
and log volume against the squared motion allowance. An initially
empty node gaining water rules out these longer steps.

A stationary element with a closed vertex can share saturated nodes
with fully open elements. Only complete elements enter $K$. The whole
flux of the incomplete element stays in $r$, with its full explicit
row bound checked at setup and during transport. Each corner uses
its own row bound. A closed corner or an open corner with no open
partner has no mass exchange on this element. Its pressure still
contributes to the P1 gradient driving other pairs. Zero flow at
equilibrium does not remove a row. A dry endpoint on an open pair or
a moving front still excludes the affected column. No water or
permeability threshold is needed.

**Gravity near hydrostatic balance.** A small net inflow can coexist
with large pressure and gravity contributions. The exponential update
already damps pressure differences. On a fully wet simplex, split the
donor density into the common minimum $\rho_*$ and the remaining
difference. Only the common part of the gravity derivative has the
same gradient as the frozen P1 operator. Keep the actual mass flux,
the donor density variation and the gravity remainder in the explicit
estimate $D'_e=\sum\beta(|F|+(\rho_{max}-\rho_*)|Q_g|)$.

Let $N$ be the number of simplex vertices, $V$ the volume, $m$ the
scalar mobility, $S$ the permeability shape and $g_z$ gravity. The frozen
element weight is $w_e=(Vm\bar\rho)_0$. With exterior pressures fixed,
the common gravity load $B_e$ on a pressure perturbation $u$ satisfies

$$
 |v^T B_e u|^2 \le (v^T K_e v) E_e \|u_e\|^2, \qquad
 E_e = \frac{(Vm\rho_*\beta\rho_{max}g_z)^2 S_{zz}}{Nw_e}.
$$

This follows by applying Cauchy–Schwarz to the gradient in the $S$
metric and to $\delta\bar\rho=\beta\sum_i\rho_i u_i/N$. Sum over
elements and set $A=C^{-1/2}K_{FF}C^{-1/2}$. For the
[exponential Euler response](https://na.math.kit.edu/download/papers/acta-final.pdf),
$\varphi_1(-x)=(1-e^{-x})/x$ and $x\varphi_1(-x)^2\le1$ for $x\ge0$.
Hence the common load changes the endpoint in the frozen storage
norm by at most $\sqrt{d\max_i\sum_{e\ni i}E_e/C_i}$ times the
initial perturbation. The gradient load vanishes on the nullspace.

For a stage of length $d$, use the smaller of the full explicit
element estimate and $2D'_e+8E_e$ in the half-row-time check. For
elements using the latter estimate, this budgets at most $1/4$ each
for the explicit row fraction and the square-root response. RKL2
retains the full drift check. Explicit exterior rows still satisfy
their incident pair limits. Incomplete elements retain the full
residual and donor depletion remains a separate constraint. The norm
bound concerns the frozen common load only. The stage checks use
current storage tangents and do not certify the full nonlinear step.

An explicit exterior row with pressure rate $v_i$ and row time
$\tau_i$ contributes a rectangle-rule estimate
$\beta_i d^2 |v_i|/(4\tau_i)$ for the log-density error per update.
Over a mechanical interval $h$, summing $h/d$ such estimates gives
$\beta_i h d |v_i|/(4\tau_i)$. Use the synchronization interval for
$d$ when the row can skip local updates. Reject the schedule if the
accumulated estimate exceeds the squared motion allowance or if
$\beta_i h |v_i|$ exceeds the motion allowance. Rows inside the
exponential block can relax quickly, so DES checks their actual
pressure changes instead of extrapolating their initial rates.
The exterior estimate uses the local rate as a proxy for rates
across the stencil. It cannot bound the error of the coupled model.

**Compare work at admissible step sizes.** Fewer updates may put more
nodes in a fast block and increase the polynomial degree. As in
[work estimates for the action of a matrix exponential](https://eprints.maths.manchester.ac.uk/1591/1/alhi11.pdf),
compare setup and repeated products together. The estimates below
describe the DES kernels. They do not change the stability or accuracy
checks.

For $P$ nodes, $E$ elements, $N$ corners and $q=N(N-1)/2$ pairs per
element, count $U=P+(q+3N)E$ visits per full update. Density evaluation,
flux gathering and mass inversion each visit the corners. This charges
a full sweep even if local stepping later skips slow rows. Express
matrix work in mesh-row units with $R=4+3(1+qE/P)$, counting four
row terms and three reads per link with a diagonal and the mean
element-pair count. For $s$ updates compare

$$
 sU + \frac{1}{R}\min\left(
 \sum_b \big[D_b+3s b^2\big],\quad
 m\big[m/2+s(3L+4a)\big]\right).
$$

For a dense block of order $b$, estimate the number of doublings from
the fastest row time in that block. At $j=0,1,2,3,\ldots$ doublings
the triangular product counts are $0,1,3,6,\ldots$. Multiply by
$b^2(b+1)/2$ to obtain $D_b$. For the matrix-free alternative, $m$
is the estimated Chebyshev degree, $a$ the active row count and $L$
the number of links charged to these rows. The paired cosine transform
costs about $m^2/2$ products once. Count each off-diagonal in the
existing graph pass and bin it by the last clock that uses its row.
This can overcount links to columns that become explicit earlier.
MPI sums the bins with the row times. No per-clock exchange is needed
to count links.

Stop searching when the update visits alone reach the best complete
cost. The assembled operator determines the final degree. The scores
are deterministic work estimates and exclude hardware timings,
communication latency and cache hits.

For each candidate clock, join two free pressure nodes when either
off-diagonal entry of the assembled $K_{FF}$ is nonzero. The resulting
connected components give diagonal blocks up to permutation. A matrix
function acts independently on these blocks. A slow node or a pressure
reservoir can receive corrections from several blocks. DES sums those
contributions before recovering the nodal pressure.

For small blocks DES computes the response once per mechanical step
by [scaling and doubling](https://doi.org/10.1016/j.apnum.2008.03.035).
For block orders $b_i$, it compares the storage $\sum_i b_i^2$ with the
element stencil footprint and the setup work $\sum_i b_i^3$ with the
RKL2 visits saved. MPI ranks reduce the packed blocks and capacities
together. Each fine step then needs a reduction of the compact forcing
vector and a multiplication by the cached response weights.

For larger blocks DES can compute the same mean increment as a
[matrix function applied to a vector](https://doi.org/10.1017/S0962492910000048).
It stores the P1 neighbor weights as compressed sparse rows.
The work of each polynomial sweep scales with the number of active
links. The same weights deliver the final flux correction to all rows,
including slow nodes and reservoirs.

**Choose a spectral interval.** The matrix $A=d C^{-1}K_{FF}$ is
similar to a symmetric positive semidefinite matrix. For any positive
vector $v$, its eigenvalues lie between zero and
$B(v)=\max_i (|A|v)_i/v_i$, by diagonal scaling and the row norm.
Compare unit weights, $v_i=1/\sqrt{\tau_i}$ from the row times, and one
additional scaling by $|A|v$. Keep a positive weight on a zero row.

For the last scaling, MPI exchanges $|A|v$ at shared nodes once during
matrix-free setup. Each rank then evaluates the same two products as
in serial, including entries across partition boundaries. Reduce each
maximum globally before choosing the smallest bound. This avoids
extra polynomial stages from a partition-dependent diagonal estimate.

**Choose the degree.** With spectral bound $B$, apply the interpolant
of $f(z)=\varphi_2(B(z-1)/2)$ at $I-2A/B$ by the three-term recurrence
starting from $d C^{-1}g$. The [cosine expansion of the exponential](https://dlmf.nist.gov/10.35#E2)
in $f(z)=\int_0^1(1-t)e^{-Bt/2}e^{Btz/2}\,dt$ gives nonnegative
Chebyshev coefficients. At the extrema of $T_m$, each omitted mode
aliases to a mode with absolute value at most one on $[-1,1]$.
The interpolation error is at most twice the coefficient tail.
Since $T_k(\cosh s)\ge e^{ks}/2$, for $a=B(\cosh s-1)/2>0$ this gives
$$
 \|f-p_m\|_\infty \le 4 f(\cosh s)e^{-(m+1)s}
 < 4 e^{a-(m+1)s}/a^2.
$$
DES sets $a=-\log(\epsilon)$ and chooses the smallest positive degree
meeting this bound at double precision $\epsilon$. The cosine transform
pairs opposite samples. The constant term enforces $\varphi_2(0)=1/2$.
The estimate controls interpolation in the storage-weighted norm in
exact arithmetic. It excludes roundoff, coefficient freezing and
splitting between mechanics and flow.

Setup uses $O(m^2)$ scalar work for the cosine transform. Each application
takes $m$ sweeps over the selected rows and their links. An increasing
diffusion rate or a larger time step can increase $m$. The scheduler
compares setup and row visits with the flux pairs and nodal inversions
saved over the estimated RKL2 cycles. If neither exponential method
fits, the stabilized or Euler path remains available. The cost estimates do
not change stability or mass checks.

**Separate fast pressure modes while they save work.**
One rapidly decaying mode can set the degree for every row. With
$F=d C^{-1}$ and $S=F^{1/2}K_{FF}F^{1/2}$, deleting the row and column
of the largest diagonal gives a principal submatrix. Its absolute row
norm bounds the second eigenvalue from above by interlacing. The
largest diagonal bounds the first eigenvalue from below. DES uses
this gap estimate to budget power iterations against the sweeps they
could save. A previous vector with the same rows can seed the search.
The current operator always determines acceptance.

For a unit direction $u$ in the range of $S$, set $\theta=u^TSu$,
$z=Su/\sqrt{\theta}$ and $P=I-uu^T$. In storage-scaled coordinates,
the mean pressure factor $g(s)=\varphi_2(-s)$ is evaluated as
$$
 g(S)b \simeq P g(S-zz^T)P b + g(\theta)u(u^Tb).
$$
This is exact for an eigenvector. The remaining operator is positive
semidefinite since it factors as $S^{1/2}(I-ww^T)S^{1/2}$ with
$w=S^{1/2}u/\sqrt{\theta}$. The original nullspace retains $g(0)=1/2$.
Each sweep includes the rank-one correction, so roundoff in the fast
direction cannot reintroduce its large eigenvalue. The final flux
still uses the original $K_{:F}$, including reservoir and slow rows.

With $\rho=\|Su-\theta u\|_2$, the mode error in exact arithmetic is
bounded in operator norm by
$$
 \rho/(2\theta)+\rho^2/24+\rho^2/(6\theta).
$$
In the basis of $u$ and its orthogonal complement, dropping the off-diagonal
blocks of $S$ gives the first two terms. In the integral for $g$, the
first Duhamel term has norm at most $\rho(1-e^{-t\theta})/\theta$ and the
remainder at most $t^2\rho^2/2$, each integrated with weight $1-t$ on
$[0,1]$. The orthogonal block changes by at most $\rho^2/\theta$ under
the rank-one correction, giving the last term. DES reserves half the
interpolation tolerance for this test and half for the reduced series.

DES applies the same test to the remaining operator. A new direction
can overlap earlier ones. Apply the input projections in search order
and restore the responses in reverse order. In the storage norm every
projection is contractive, so the error bounds add. All modes share
one half of the error budget. The polynomial gets the other half.

For a short correction, DES inserts every entry of the outer product
into the sparse recurrence, including new links. The work estimate
charges the extra links on every sweep and limits the resulting
stencil to twice the original link count. A larger correction can
instead be the last term, applied by one sparse dot product per
OpenMP thread or per affected device row. The search stops when
setup and the lower-degree recurrence would cost more than the
current plan. A repeated largest rate gives no gap for this search.

For a graph spanning MPI partitions, the candidate rows must fit
within the smallest owned node count. A bound from each rank's
second-largest diagonal can rule out a search before any rows move.
Each owner then contributes its part of the sparse active matrix
and storage factors once per setup. Every rank must accept the split,
and the new degree times the global active row count must be smaller
than the old degree times the largest local active count. Each forcing
then needs one sum of disjoint owner contributions. All ranks evaluate
the same reduced series without exchanging iterates. The full flux
correction remains on the owners.

For a distributed region that keeps the halo path, the first application
measures the cost of exchanging a single layer relative to local work.
When communication dominates, DES can advance several Chebyshev terms
per exchange using a [matrix powers kernel](https://bebop.cs.berkeley.edu/pubs/mohiyuddin2008-ipdps-akx.pdf).
For $s$ remaining products in a batch, the current term needs $s$ layers
of neighbors. The previous term enters pointwise, so it needs only $s-1$
layers, as do the matrix rows. Each product drops the outermost layer.
This gives the same owned terms as exchanging every product. The first
batch needs no previous term. A shorter final batch requests only its
own layers. Each owner sums its terms and exchanges one layer for the
flux correction. Depth one retains the ordinary neighbor exchange.

The depth is a performance estimate. With $r$ the largest rank ratio
of communication to local time (capped at one) and $f$ the largest
ghost-to-owned node ratio, DES balances $r/s$ against $s(f+1/m)$ for
overlap work and setup. Only sparse rows cross the network during setup,
with collective message counts. A wider overlap can send more bytes
while reducing synchronization. It changes neither $m$ nor the time step.

The local clocks and explicit bounds remain active outside the selected
rows. The step must use explicit isothermal transport with no active
retention law, imposed flux, time-varying boundary or well source.
The selected patch needs positive storage and fully occupied conducting
corners. An existing saturated pore can have zero new-pore filling
when the node has no newly created or growing pore space. The node
owner checks its incident elements, including ghost cells, before
admitting the node to the pressure block. The selection uses the 5% motion
allowance to check capacity drift, tightening row limits and changes
in log density. A rejected trial restores the step and retries the
ordinary stabilized or Euler path. These guards do not estimate the
full coupling error. Check convergence under timestep refinement,
particularly across wetting fronts and remeshing.

### Vanishing storage in connected pores

Water in a small pore can equilibrate rapidly even when very little
water moves. When the limiting row time is below $\sqrt{\epsilon}$
times the mechanical interval $H$, DES checks stationary created pores
for fast pressure relaxation. A pressure row needs positive storage and
weak feedback on exterior inventories. A single row uses the secant of
mass inflow against stored mass, including a possible vent event.

For connected saturated rows, freeze the exterior pressures and let
$r_F$ be the signed mass inflow assembled from Darcy pairs. Let $M_F$
be the corresponding patch masses. Solve two local balances by explicit
residual relaxation on the incident elements,

$$
 r_F(p_*) = 0, \qquad
 r_F(\bar p) = \frac{M_F(p_*,t+H)-M_F(p^n,t)}{H}.
$$

For affine flux at fixed exterior pressures the first equation gives
the steady limit. Integrating the mass balance gives the second equation
when the endpoint has equilibrated. This is related to
[eliminating interior pressures](https://arxiv.org/abs/1102.2950)
in a grounded conductance network. A disconnected cluster with no
exterior pressure retains its constant mode and stays on the ordinary
transport path. For nonlinear density and evolving exterior pressures
these equations approximate the endpoint and integrated transfer.

Each simplex contributes the same signed transfer to its endpoints.
Preserve the small endpoint inventory directly and pass the remaining
balance residual along decreasing graph distance to exterior storage.
A pressure reservoir records its share as a boundary reaction.
Reject a component if the residual stops decreasing or the mean and
endpoint differ by more than the squared motion allowance in log
density. Independent components retain their accepted updates. Ranks
exchange trial values only for shared patches and reuse the active halo.

### Diagnostics and checks

Use `debug.dt` to inspect Euler startup steps, local intervals, RKL2
cycles and stages, and exponential steps with their selected row and block counts.
The `opening` case in `check_mass.py` checks partial elements against
a separate Radau integration in the rigid-frame limit. It covers a dry
neighbor, a blocked tip, an isolated corner and a rapid pressure change.
The `local-steps` case in `check_mass.py` compares a saturated block between
two reservoirs with an independent Radau integration, including a
case with an isolated intact layer. The `surface` case checks initially
intact sediment deposited between mesh checks, plastic work at closure
and in mixed cells, and the pressure response of vanishing trapped pores.
It also tests the filling limit and the
[local dilation response](pore-storage.md#pressure-feedback-during-dilation)
with and without drainage, distinguishing point contact from an
exposed pressure facet.

The `local-steps` case checks the transition from Euler to RKL2 during
first wetting and compares both schemes with an independent time
integration of the two-layer diffusion problem. A separate case uses
two aquifers with different permeabilities separated by an impermeable
layer and compares both pressure fields to a single Radau solve. It checks
that one cycle preserves uniform pressure and that a boundary jump
gets more cycles than the subsequent smoother flow. A gravity-driven
column checks the explicit drift limit against the full density-dependent
flux. Its hydrostatic pressure scale equals one fluid bulk modulus.
The test requires more than seven RKL2 cycles. A second test with
zero gravity and a long step checks more than 56 exponential updates
against Radau. A near-hydrostatic column with a 100 Pa perturbation
at its base checks the gravity response against Radau, including
the number of updates and water mass balance. A traction
test checks both coupling indicators and restarts while the step is
restricted. It compares pressure, stress, strain and velocity against
two finer fixed-step runs at the same physical time.
The `biot-limit` case checks the first stress correction against the
independent sealed-cell law in compression and extension. The stability limit alone
does not ensure that mechanical loading or a wetting transient is resolved.

The regression compares a high-permeability Terzaghi column with a finer
common step. A wave-limited case with physical inertia and zero damping
compares the omitted multiplier with explicit 1 (both the global diffusion
limit), then checks a value above 1.

```sh
python3 tests/functional/hydromechanics/check_hydraulic_multirate.py ./dynearthsol2d benchmarks/poromechanics/results/multirate-2d 2
python3 tests/functional/hydromechanics/check_hydraulic_multirate.py ./dynearthsol3d benchmarks/poromechanics/results/multirate-3d 3
```

Each study saves its configurations, logs, raw fields, metrics and provenance.
The Cryer, Mandel, Rudnicki and borehole studies report analytical errors
for their mesh and timestep sequences. Cryer and Rudnicki also have
on-demand refinement checks:

```sh
python3 tests/functional/hydromechanics/check_cryer.py ./dynearthsol3d benchmarks/poromechanics/results/cryer-refinement --check-convergence
python3 tests/functional/hydromechanics/check_rudnicki.py ./dynearthsol3d benchmarks/poromechanics/results/rudnicki-refinement --check-convergence
```

Cryer pairs 0.2 m and 0.1 m meshes with 400 and 800 steps, and checks the
centre pressure peak with 200, 400 and 800 steps on the 0.1 m mesh. The
finest peak error must be within 0.5% of the undrained centre pressure.
Rudnicki compares all meshes at the same 96 locations from 2.5 to 8 m
and twelve times from 20 to 240 s. The finest pressure error must be
within 8% of the analytical pressure maximum over that window. Each
check requires the error to decrease until it meets its budget.

Theis can also enforce a pressure error budget. This run requires a maximum
error of 1% of the pressure scale `Q/(4*pi*T)` between radii 10 and 30 m on a
1.25 m grid:

```sh
python3 tests/functional/hydromechanics/check_theis.py ./dynearthsol3d benchmarks/poromechanics/results/theis-1p25 --spacings 1.25 --max-error 0.01
```

The [implementation guide](https://geoflac.github.io/DynEarthSol/docs/developer/source-layout) describes physical-step
ownership and restart boundaries. `check_boundaries.py` verifies scheduled
top/side flux and pressure, balance and checkpoint continuation.
`check_poroperm.py` checks evolving properties and exact restart on fixed and remeshed domains.
Run it with `--permeability-model 2` for the power law. Run `check_recovery.py`
with the 2D and 3D executables for plastic pore recovery and the sealed
finite-density test of the extra plastic pore volume.

For partly saturated flow, `check_bishop_cell.py`, `check_bishop_column.py`
and `check_unsaturated_drainage.py` enforce reference error bounds on the
finest run of each law or solver mode. Use `--measure` for exploratory
resolutions. With `--check-convergence`, the column and drainage checks
refine the mesh at the standard timestep, then the timestep on the finest
mesh, and compare every run at the same times. Each error must decrease
until it meets that bound:

```sh
python3 tests/functional/hydromechanics/check_bishop_column.py ./dynearthsol2d benchmarks/poromechanics/results/bishop-refinement --check-convergence
python3 tests/functional/hydromechanics/check_unsaturated_drainage.py ./dynearthsol2d benchmarks/poromechanics/results/drainage-refinement --check-convergence
```

`check_unsaturated_column.py` checks accuracy and fluid balance.
`check_plastic_content.py --pore-coupling` checks a sealed, dilatant
saturated column with Biot coefficient 0.6 and failure pressure coefficient 1.
In the fluid content increment, `mat.biot_coeff` weights the elastic
volume change and `mat.failure_pressure_coeff` weights the plastic volume
change. The latter also multiplies the interval's midpoint pressure in the
plastic work. The pressure step consumes the plastic contribution after
the PT solve or in the next explicit step. The accepted contribution and
any pending increment are saved across restart and transferred by overlap
at remeshing. Resolved negative work in an accepted return is reported
with its minimum value and contributes zero heat.

`check_saturated_limit.py` runs PT, explicit and remeshed cases with
pore saturation laws in their saturated range and again without them; every
saved field must match bit for bit.
`check_fluid_remap.py --unsaturated` checks the remesh budget for the lumped
content measured from full saturation,
`storage*p - porosity*(1-S) + alpha*Se*eps_v`, which is the saturated Biot
content where every node is wet. During stepping, the strain source
`alpha*Se*d(eps_v)` adds water only as the strain changes. The budget
represents it by `alpha*Se*eps_v` at the remapped state, which is exact while
`Se` stays constant. The pressure correction leaves the strain, and so this
term, unchanged; the corrected content grows with pressure at the rate
`storage + porosity*dS/dp`. A Gardner column compacted past
`eps_v = -porosity*(1-Sr)/alpha` checks this. The remesh prints its removed,
added and prescribed-pressure contributions. Pressure correction preserves the
Bishop effective stress.

For thermal coupling, `check_mctigue.py`, `check_heat_transport.py`,
`check_injection_temperature.py` and `check_elder.py` check the finest run
against their analytical or grid references. The Ogata–Banks driver also
checks boundedness and, with `--restart`, exact restart.
Use `--check-convergence` with McTigue or Ogata–Banks to refine the mesh
and timestep separately. Each path compares at common saved times and
requires errors to fall until they meet the applicable error budget.
`check_injection_energy.py` checks integrated heat for both the pulse and
doublet inputs. The doublet reports the first-step heat deficit separately
because advection uses the Darcy flux at the start of each physical step.
Use `[heat_source]` for direct heat addition or removal.
`check_point_sources.py` checks the signed `point_rate` and
`point_total_amount` budgets, material-following locations and restart.
`check_heat_restart.py` accepts a
version 1 executable via `--legacy-executable` to check ordinary wet
conduction and resume a nonzero-step checkpoint. Enable Boussinesq buoyancy
with `control.has_darcy_thermal_buoyancy`. The default conduction path uses
one update per physical step. Coupled thermal runs split a prescribed step
if it exceeds the explicit conduction bound.

Linear Biot storage uses the initial porosity in $1/M$ even when permeability
evolves. At remeshing, each connected patch balances fluid content and the
fixed-stress buffer separately. Prescribed pressures can exchange fluid with
the patch. In saturated isothermal elasticity the mobile content per unit
bulk volume is $p/M + \alpha\epsilon_v$, with dilation positive.
The current pore volume is a separate geometric quantity. Cell overlaps
transfer it to the receiving material, whose porosity law gives the new
pore strain. Pressure correction at remeshing is not a physical strain step.
If the receiving law cannot represent the projected fraction, DES reports
the residual in the pore-volume
constraint. The finite-density model remaps water and sensible heat.
The [sealed-cell limit and pore-volume law](pore-storage.md)
derive the Biot response for compression and extension.
`check_mass.py --cases biot-limit` verifies pressure, total stress and mass
as the initial porosity and Biot coefficient decrease together.
Add `pore-cycle` to check dry opening, filling, sealed elastic response
and the spherical-pore stiffness law. Both dimensions check water mass,
storage and transport pore volumes across repeated remeshing and restart.
The 2D case also covers a mixed material contact, an impermeable barrier
and plastic compaction.

`check_mass.py --cases opening` restores a displaced base across a partially
filled layer. At the same physical time it checks total pore volume, water
mass and the excess mass due to compression in the isothermal test.

For evolving porosity with a retention law, set `fluid_mass_option=1`
and disable heat transport. The water mass is $V\rho_w\phi S_w$, and relative
permeability multiplies the current intrinsic permeability. The porosity law
uses water pressure for grain compression and the stress uses Bishop pressure.
`check_mass.py --cases unsaturated unsaturated-flux unsaturated-remap` checks
sealed compression through air entry, a pressure-driven flux, remapping and
restart. In the finite-density model, the accepted increment
$(b-\alpha)\Delta\varepsilon_v^p$ changes pore volume at frozen pressure
and temperature, where \(b\) is `mat.failure_pressure_coeff`. Transport
uses that updated pore volume to solve for pressure and conserve water.
Pore recovery decays the plastic volumetric strain that enters the Biot
porosity law. The independent contribution controlled by
`failure_pressure_coeff - biot_coeff` persists.
Its hydrostatic initialization integrates the exponential density law from
the water table, using a depth profile of horizontally averaged temperature.
The assembled Darcy flux can have a spatial discretization residual on a
finite mesh. `check_mass.py --cases hydrostatic` checks the isothermal
closed-form pressure and measures the resulting pressure drift.

The [multi-well Theis benchmark](https://geoflac.github.io/DynEarthSol/docs/benchmarks/poromechanics/groundwater-flow/theis-wells)
records the small-strain superposition limits, acceptance budgets and
measured results. In `fluid balance`, the third entry is net extraction
by wells and point sources. Positive values count fluid removed. Input
rates in `[fluid_source]` are positive for injection.

Run the cases sequentially:

```sh
(
  ulimit -v 6291456
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
  python3 tests/functional/hydromechanics/check_multiwell.py ./dynearthsol2d /new/multiwell-2d
  python3 tests/functional/hydromechanics/check_multiwell.py ./dynearthsol3d /new/multiwell-3d --ndims 3
)
```

For a behavior-preserving production refactor, keep the parent output and
compare every save/checkpoint physical payload, for each dimension:

```sh
python3 tests/functional/compare_runs.py benchmarks/poromechanics/results/baseline/terzaghi-2d benchmarks/poromechanics/results/hydraulic-module/terzaghi-2d --report benchmarks/poromechanics/results/hydraulic-module/comparison-2d.json
```

The comparison requires identical output-file sets and exact payload equality;
only runtime/provenance records are excluded. It is separate from analytical
accuracy and conservation checks.

To measure the effect of the [mixed stiffness law](pore-storage.md), run a
dry two-layer variant of `examples/core-complex.cfg` for 10,000 steps with
the same mesh, marker fractions and time step in both builds.

```sh
python3 benchmarks/poromechanics/compare_mixed_stiffness.py /path/to/parent/dynearthsol2d ./dynearthsol2d benchmarks/poromechanics/results/mixed-stiffness
```

The summary gives the area-weighted RMS change in the in-plane stress tensor
over the domain and over mixed cells, time spent between frames and binary
hashes. This measures sensitivity to the mixing law. The independent stress
check in `check_mixed_hydraulics.py` tests the constitutive equations.

In a reference run, 45 of 721 elements contained both rocks. At 20 billion
seconds (about 634 years), the RMS change from harmonic to self-consistent
moduli was 0.326 MPa over the domain (0.154% of the baseline RMS) and
0.856 MPa in mixed elements. The mesh did not need remeshing and the
mixture solver ran only at initialization. Changing the marker fractions
requires a new solve for each affected mixed element.

For the intentional Biot storage correction, preserve parent executables in a
separate directory **before rebuilding**, then run the same finite-grain column
with each pair of binaries:

```sh
python3 benchmarks/poromechanics/compare_biot_storage.py --parent-bindir /path/to/parent-binaries --output benchmarks/poromechanics/results/biot-storage-comparison
```

The default is `alpha=0.6`, with `K_s=K/(1-alpha)`. Each dimension uses the
same input before/after and is compared at its own exact saved times.
JSON metrics, logs, hashes and CSV histories are kept together.
`--analyze-only` preserves original provenance.
Use `--biot 1 --fixed-dt-seconds 0.5` in a new output directory to isolate
the effect of the incompressible-grain limit from changes in automatic
timestep size. The alpha=1 run omits the grain modulus.

Executable input validation can be checked independently in both dimensions:

```sh
python3 tests/functional/hydromechanics/check_hydraulic_input.py ./dynearthsol2d
python3 tests/functional/hydromechanics/check_hydraulic_input.py ./dynearthsol3d
```

The mixed-mesh regression checks fluid balance, impermeable exterior faces,
and exact restart after remeshing. Use a new directory for each run.

```sh
python3 tests/functional/hydromechanics/check_mixed_hydraulics.py ./dynearthsol2d benchmarks/poromechanics/results/mixed-2d --ndims 2
python3 tests/functional/hydromechanics/check_mixed_hydraulics.py ./dynearthsol3d benchmarks/poromechanics/results/mixed-3d --ndims 3
```

Non-water reference densities have a separate full executable check, including
hydrostatic pressure/stress stationarity and exact continuation from checkpoint
frame 1. It retains raw data and logs in a new directory:

```sh
python3 tests/functional/hydromechanics/check_reference_density.py ./dynearthsol2d benchmarks/poromechanics/results/reference-density-2d
python3 tests/functional/hydromechanics/check_reference_density.py ./dynearthsol3d benchmarks/poromechanics/results/reference-density-3d
```

- `terzaghi_comparison`: actual DES 2D/3D output against classical Biot
  consolidation pressure and settlement, with normalized errors.
- `terzaghi_pressure_fields`: actual 2D pressure maps at three saved times.
- `theis_reference`: analytical pumping, injection and recovery curves. DES
  wells have separate executable balance and Theis comparisons in
  `tests/functional/hydromechanics/check_theis.py`; reference curves alone
  do not qualify the DES solver.
- `averaged_aquifer_reference.py`: a thickness-averaged Biot pumping reference
  for an infinite aquifer or finite annulus, with numerical Laplace inversion
  for the finite case. Bear-Corapcioglu is a limiting case. See the
  [derivation and storage convention](https://geoflac.github.io/DynEarthSol/docs/benchmarks/poromechanics/poroelastic-consolidation/aquifer).
- `unsaturated_reference.py`: pore saturation laws, conservative explicit column
  updates and transient/steady infiltration references. The
  [unsaturated formulation](https://geoflac.github.io/DynEarthSol/docs/theory/poromechanics#partly-saturated-flow)
  describes the saturation laws and element-aware Bishop coupling.
  `check_unsaturated_column.py EXECUTABLE OUTPUT_DIRECTORY [--ndims 3]` runs transient,
  sharp-front, steady, weighted-storage (2D), mechanics-mode (2D) and
  fixed/remeshed restart checks.
