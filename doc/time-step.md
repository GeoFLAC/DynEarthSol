# The time step of DynEarthSol

This note describes one time step of the main loop (`main()` in `dynearthsol.cxx`). It
follows the method section of Choi et al. (2013), and its sections are
numbered as Section 2 there. Equation numbers such as (C13-8) refer to that paper; the others
are numbered here. Where the code keeps the 2013 algorithm, the note says so and gives only
what changed.

## 2.0 Overview of a step

The loop advances the time by the current step, $t^{n+1} = t^n + \Delta t^n$, and then
performs, in this order:

1. the temperature update (section 2.5; with finite-density water, see the table below);
2. the mechanical step, either explicit (sections 2.1–2.4) or pseudo-transient (section 2.7);
3. the pore-pressure and porosity updates (section 2.6; their place depends on the coupling
   mode, below);
4. every 10 steps, the phase changes (section 2.8);
5. the velocity boundary conditions (explicit path), then, on a moving mesh, the mesh update:
   node positions, surface processes, element volumes and nodal masses (sections 2.1.2, 2.4,
   2.8), and the next time step where it is chosen every step (section 2.1.3). On a fixed mesh,
   only the nodal masses, where the pores, the temperature or the velocity scale changes them,
   and that time step. On a moving mesh, the reference volume of the drift penalty then relaxes in
   viscous rock, the nodal averages of the drift are renewed and, every 10 steps or in each
   pseudo-transient step, the work of the penalty is summed (section 2.2.3);
6. the objective rotation of stress and strain, for rheologies with an elastic part
   (section 2.3.6);
7. monitor and frame output;
8. at each quality check, every `mesh.quality_check_step_interval` steps (default 100),
   the mesh-quality test and, if needed, remeshing (section 2.9).

With pore fluid the place of the pressure update depends on the coupling mode
(`update_pore_pressure()` and `HydraulicStep::advance()`, sections 2.5–2.7). Without
finite-density water, `update_porosity()` follows the mechanics in every mode.


| mode | pore pressure | heat |
|---|---|---|
| explicit, strain form (`control.fluid_mass_option = 0`, hydraulic diffusion with feedback or dynamic) | before `update_stress()`, which reads the new pressure | step 1 |
| explicit, reduced quasi-static flow (no feedback) | after the mechanics | step 1 |
| pseudo-transient, linear (`control.has_PT`, `fluid_mass_option = 0`) | after the solve | step 1 |
| finite density (`fluid_mass_option = 1`), explicit | after deformation, before surface diffusion if enabled. The final force and velocity use the corrected stress | with the water, including the shear heat accepted in this step |
| finite density, pseudo-transient | once after the solve and any mesh motion, before surface diffusion if enabled. No second force update | with the water |

Three cadences therefore exist: every step, every 10 steps (the "slow" updates: phase
changes, the nodal averages of the volume drift in an explicit run and, when no other branch has
chosen it, the next time step), and every quality
check (marker correction at the surface and at a restored bottom, remeshing and the end of an
averaging window).

**Time-step hierarchy.** The existing global-step path is the default:
`control.has_local_time_stepping` defaults to `false`. When enabled, eligible stages
use local clocks or substeps inside a synchronized outer interval. This switch does not
replace the solver used by every process. Hydraulic local stepping requires finite-density
storage (`control.fluid_mass_option = 1`), isothermal flow, no fluid sources, and no
time-varying hydraulic boundaries. Linear storage keeps its globally synchronized pressure
update, including any explicit substeps, and is rejected when local stepping is requested.
Constant prescribed flux boundaries are integrated
on each node's active clock and accumulated over a slow node's synchronization interval.
Automatic multiplier 0 is limited to finite-density explicit coupling.
`control.fixed_dt` prescribes the outer
interval. `control.hydraulic_dt_multiplier` defaults to 1 whether it is omitted
or written explicitly. Set it to 0 to request automatic hydraulic timing; this
requires local stepping, finite-density explicit hydraulic coupling, and
`control.fixed_dt = 0`. Unsupported local-step combinations are checked at
input time.
The following sections give the process-specific limits and integration methods.

`dynearthsol2d --list-fields` prints the functions that each step must call, in this order, with the
fields that each one changes, and for each field the steps in which it can change. A build with
`fieldcheck=1`, as in CI, stops the run if a step skips a call, changes the order, or changes a field in a
step or a call that the field's row does not name; see [field-table.md](field-table.md).

## 2.1 Equation of motion

The momentum balance (C13-1) is solved in Lagrangian form on linear triangles (2D) or
tetrahedra (3D), with displacement, velocity, force and temperature on the nodes and
stress, strain and material properties constant in each element. The nodal equation is
(C13-2),

$$
m_a \mathbf a_a = \mathbf f_a = \mathbf f_a^{\rm int} + \mathbf f_a^{\rm bc} + \mathbf f_a^{\rm ext},
\tag{1}
$$

with the internal force (C13-4), boundary tractions (C13-5) and body force (C13-6) assembled
as in the 2013 paper (`update_force()` in `fields.cxx`). Four additions enter $\mathbf f_a$
today. With pore fluid, the body force of an element uses the bulk density of its solid and
water, and only the saturated share of the water weight in partly saturated pores. An elastic
(Winkler) foundation, a pushing platen, prescribed traction boundaries and water loading add
their boundary forces. The penalty on the volume drift adds to the internal force
(section 2.2.3). The force before damping is kept as the residual force.

### 2.1.1 Damping

The default damping (`control.damping_option = 1`, `damping_factor` $c_d = 0.8$) is that of
(C13-8):

$$
f_{a,i} \leftarrow f_{a,i} - c_d \,\mathrm{sgn}(u_{a,i})\,|f_{a,i}| , \tag{2}
$$

applied where $|u_{a,i}| > 10^{-13}$ m/s. Option 2 damps in proportion to the force,
$f \leftarrow (1-c_d) f$; option 3 damps when force and velocity are parallel and weakly
amplifies otherwise; option 4 takes the larger of the force term (2) and a critical viscous
term $2\sqrt{m_a Y_a}\,u_{a,i}$, with $Y_a$ the lumped Young's modulus. An optional
high-pass damping (`control.has_highpass_damping`) removes the fluctuating part of the
velocity about a running mean $\bar{\mathbf u}_a$:

$$
\mathbf f_a \leftarrow \mathbf f_a - m_a(\mathbf u_a - \bar{\mathbf u}_a)\,
\frac{1-e^{-\alpha\Delta t}}{\Delta t} , \tag{3}
$$

where $\alpha$ is `control.highpass_damping_rate` (0, the default, gives $50\,c_1V/L$ with $L$
the largest extent of the initial domain) and $\bar{\mathbf u}_a$ relaxes toward
$\mathbf u_a$ over `control.highpass_averaging_time`, once per step after the boundary
conditions.

### 2.1.2 Mass scaling

In quasi-static runs (`control.is_quasi_static`, the default) the nodal mass uses a
fictitious density, as in (C13-9) (`compute_mass()` in `geometry.cxx`):

$$
\rho_f = \frac{K}{(c_1 V)^2}, \qquad m_a = \sum_{e \ni a} \frac{\rho_f \Omega_e}{M} , \tag{4}
$$

with $K$ the element bulk modulus, $c_1$ = `control.inertial_scaling` (default $10^5$) and
$M$ the number of element vertices. By default $V$ is the largest prescribed boundary
speed, or `control.characteristic_speed` when set. With global velocity scaling (`control.use_global_velocity_scaling`), $V$ is instead
$|\mathbf u|_{\max} = \max\left(V_{\rm ref},\ \max_e|\bar{\mathbf u}_e|\right)$, the largest
element-mean speed in the model, but not less than the reference speed $V_{\rm ref}$
(`control.characteristic_speed` when set, otherwise the largest boundary speed), which keeps
the mass finite when the model is at rest. The inertia thus follows the fastest motion, for example a rupture, and the scaled wave speed is capped by the physical one:

$$
\rho_f = \frac{K}{\min\!\left(c_1\,|\mathbf u|_{\max},\ \sqrt{M_s/\rho}\right)^2} , \tag{5}
$$

with $\rho$ the physical density and $M_s$ the shear modulus by default
(`control.mass_scaling_reference_speed = shear`) or the bulk modulus. The fictitious density
then never falls below $\rho K/M_s$. In dynamic runs the
physical density is used; with pore fluid, the bulk density of solid and water. The same pass
lumps the thermal capacitance (C13-41) and, with hydraulic diffusion, the hydraulic storage.

### 2.1.3 Time step

DES chooses the next mechanical step first. The pressure solver then divides that
interval into as many hydraulic steps as it needs (section 2.6). For automatic stepping,
`compute_dt()` in `geometry.cxx` first sets a ceiling $H$ from the active limits and
`control.dt_fraction` (default 1).

$$
H = c_{\Delta t}\,\min\!\left(
\frac{h_{\min}}{2 c_1 V},\ \frac{h_{\min}}{2V},\ \frac{\eta_{\min}}{2G},\
\frac{h_{\min}^2}{2\kappa},\ \Delta t_{\rm hydro},\ \Delta t_{\rm RSF},\ \Delta t_{\rm adv}
\right) , \tag{6}
$$

with $h_{\min}$ the smallest element height. The terms are the scaled elastic wave (in
dynamic runs the bulk sound speed $\sqrt{K/\rho}$ of the reference material `mat.mattype_ref`,
capped at half the P-wave crossing time $h_e/\big(2\sqrt{(K_e+4G_e/3)/\rho_e}\big)$ of the
stiffest element; with transversely isotropic elasticity, also the
wave of its stiffest direction, at a fifth of the crossing time), the advection of the mesh, the Maxwell relaxation
time, thermal diffusion, the hydraulic limits below, the change of the
rate-and-state state variable per step when `control.rsf_dtheta_max` is set, and Darcy heat
advection. Without global velocity scaling or `control.characteristic_speed`, $V$ in these
terms also covers half the fastest surface speed when surface processes are on; for GoSPL that
is its change over the last coupling interval, divided by the interval. A prescribed
`control.fixed_dt` replaces the dynamic value. With global velocity
scaling, $V$ in the first two terms is $|\mathbf u|_{\max}$, and the elastic limit is kept no
smaller than $\min_e h_e\big/\!\left(5\sqrt{M_s/\rho}\right)$, the step that the density
floor of (5) allows.

The step is recomputed every step with global velocity scaling, evolving porosity or
finite-density water, and on a fixed mesh with `control.rsf_dtheta_max`; otherwise every 10
steps, at the slow updates of section 2.0.

**Pressure feedback and the wave limit.** In explicit coupling, pressure can stiffen
the rock by the undrained increment $B_e$. Without `control.has_local_time_stepping`, the
step is at most a fifth of the crossing time $h_e/\sqrt{(K_e+4G_e/3+B_e)/\rho_e}$, with
the lightest density at residual saturation, or the scaled density in quasi-static runs.
With it, DES adds $B_e$ to the dry wave estimate once. For a homogeneous saturated material $B_e=\alpha^2 M$, with Biot coefficient
$\alpha$ and Biot modulus $M$. For evolving pores DES bounds the response over the
element corners. With dry elastic limit $t_d$ before `dt_fraction`, the
[wave estimate](../benchmarks/poromechanics/README.md#mechanical-wave-limit-with-pore-pressure)
for a simplex with $N$ vertices is

$$
t_{\rm wave}^{-2} = \frac{1}{r\,t_d^2} + \frac{N^2}{4}\max_e\frac{B_e}{\rho_e h_e^2}.
$$

Here $h_e$ is the minimum altitude and $\rho_e$ a lower bound on the density used
for inertia. For physical inertia $r=\min(1,\min_e \rho_e/\rho_{s,e})$, with solid
density $\rho_{s,e}$. With scaled inertia $r=1$. Global velocity scaling uses the
larger of two lower bounds on $\min_e \rho_e h_e^2/B_e$, one from the scaled density
and one from the density floor in (5). As porosity and $\alpha$ go to zero,
$B_e$ vanishes and $r$ approaches one, recovering the dry wave limit.

**Darcy diffusion.** `control.hydraulic_dt_multiplier` ($m$, default 1) controls how
diffusion limits $H$. The pressure solver still checks its own stability limit.
With hydraulic diffusivity bound $D_e$ in element $e$,

- $m=1$ keeps the global limit $h_{\min}^2/(2\max_e D_e)$.
- $m>1$ multiplies it by $m$. With `control.has_local_time_stepping`, it uses
  $m\min_{e:D_e>0} h_e^2/(2D_e)$ instead, pairing each height with its own diffusivity.
- $m=0$ asks the pressure solver to choose its hydraulic interval and is available only
  with local stepping, `control.fluid_mass_option = 1`, explicit hydraulic coupling and
  `control.fixed_dt = 0`.

If all $D_e$ vanish, diffusion imposes no limit. Values above one require
hydraulic diffusion and `control.fixed_dt = 0`.

**Choosing the next interval.** After the pressure correction and velocity constraints,
`prepare_next_coupled_step()` chooses the next finite-density step and rebuilds the
nodal masses. With `control.has_local_time_stepping`, explicit coupling, positive diffusivity
and $m\ne1$, DES can shorten $H$ when it predicts first yield at a wet edge or sees rapid
changes in water mass at nodes where pressure changed. The mass excludes the splitting buffer.
The stress and flow updates supply the opening and relative water mass rates for
this estimate. `compute_dt()` uses the largest rates across MPI ranks and clears
them after reading them. A restart uses the saved step size.

At $m=0$, DES also checks how much the pressure correction changed the stress and
how much the volumetric loading of the water changed during the completed step $h$.
Let $R$ be the larger of the two [normalized changes](../benchmarks/poromechanics/README.md#automatic-coupling-interval).
For $R>0$ the 5% target gives a second limit

$$
H_c = \min\!\left(H,\max\!\left(H/4,\sqrt{0.1\,hH/R}\right)\right).
$$

For $R=0$, $H_c=H$. DES takes the smaller of $H_c$ and the wetting estimate.
This predicts the next interval without repeating the completed step. Check accuracy
by refining the step. Remeshing can shorten the interval further. An automatic
finite-density restart keeps the saved next interval when the controls are unchanged.
The checkpoint records `hydraulic timestep ratio` for both $m=0$ and $m>1$.
If the entry is absent, the saved calculation used $m=1$.

## 2.2 Nodal mixed discretization

### 2.2.1 Strain rate

The antilocking correction of the strain rate is that of (C13-10)–(C13-14): the
volume-weighted nodal average of the volumetric strain rate (`compute_dvoldt()`),

$$
\dot\epsilon_a = \frac{\sum_{e\ni a} \mathrm{tr}(\dot{\boldsymbol\epsilon}_e)\,\Omega_e}
{\sum_{e\ni a}\Omega_e} , \tag{7}
$$

is averaged back to each element (`compute_edvoldt()`), $\bar{\dot\epsilon}_e = \frac1M\sum_{a\in e}\dot\epsilon_a$,
and replaces the isotropic part of the element strain rate (C13-14) in the strain and stress
updates. In plane strain the in-plane trace is the volumetric rate, since
$\dot\epsilon_{yy} = 0$.

### 2.2.2 Mixed stress

The same averaging is now also applied to the isotropic part of the stress increment
(`NMD_stress()`, on by default, `control.is_using_mixed_stress`). With
$\Delta\tau_e = \Delta\,\mathrm{tr}(\boldsymbol\sigma_e)$ the change of the stress trace in
the stress update of this step,

$$
\Delta\tau_a = \frac{\sum_{e\ni a}\Delta\tau_e\,\Omega_e}{\sum_{e\ni a}\Omega_e},\qquad
\overline{\Delta\tau}_e = \frac1M\sum_{a\in e}\Delta\tau_a,\qquad
\sigma_{e,ii} \leftarrow \sigma_{e,ii} + \frac{\overline{\Delta\tau}_e - \Delta\tau_e}{D} , \tag{8}
$$

for each normal component $i$, with $D$ = NDIMS, or NDIMS + 1 with the out-of-plane stress
$\sigma_{yy}$ in plane strain. The trace increment of each element thus becomes the smoothed
one, while the deviatoric stress is unchanged; this smooths the element-to-element pressure
oscillations of nearly incompressible plastic and viscous flow. The initial isostasy adjustment
(`ic.isostasy_adjustment_time_in_yr`), which repeats the explicit mechanical step before the
main loop, applies it after each stress update as well.

### 2.2.3 Penalty on the volume drift

The nodes move with the velocity itself, so the volume of an element also follows the part of
its volumetric strain rate that (7) averages away. No stress opposes that part. Where the
material is weak it can accumulate until elements collapse. On a moving mesh a soft penalty
resists it. With $\Pi$ the averaging of section 2.2.1 to the nodes and back, the drift of an element
from its reference volume $\Omega^{\rm ref}_e$ is

$$
d_e = \ln\frac{\Omega_e}{\Omega^{\rm ref}_e} - \Pi\!\left[\ln\frac{\Omega}{\Omega^{\rm ref}}\right]_e , \tag{8a}
$$

since, with a constant reference, $\ln(\Omega/\Omega^{\rm ref})$ is the time integral of the volumetric
strain rate of a linear element (`volume_drift()`). The nodal averages of $\Pi$ are renewed in each step,
after a remesh and before a force-balanced stress remap (`update_volume_growth()`), and in viscous rock
also before the reference volume relaxes. So both terms of (8a) are of the same time, and a uniform change
of volume is no drift. The force (`update_force()`) sees the normal stresses

$$
\sigma_{e,ii} + p_e , \qquad
p_e = K_e\,d_e \left[ 0.002 + \frac{0.2\,\sin\psi_e}{(1 + |d_e|/0.001)^{3/4}} \right] , \tag{8b}
$$

with $K_e$ the bulk modulus of the element and $\psi_e$ the dilation angle of its flow rule, 0 if that is
negative (`volume_drift_stress()`). This follows the stabilization of nodally averaged tetrahedra by Puso
and Solberg (2006), a small elastic stiffness on the strain of the element less its nodal average, here on
the volumetric part only. As in the subzonal pressures of Caramana and Shashkov (1998), the stress comes
from volumes and not from a sum of strain increments, so it does not gather their errors. The stored
stress does not change, so no constitutive law sees the penalty. With `volume-drift` in
`sim.derived_fields` a frame holds it as `volume drift stress`, positive in tension. A uniform change of
volume gives no drift; a real change that differs between neighbors does, and meets the same soft penalty.

Two needs pull against each other, and each part of (8b) serves one. In strong rock that dilates, the
drift is a way to deform that the flow rule does not see, so a soft penalty leaves the rock too weak. The
second part holds it: it is stiff for a small drift and grows like the fourth root of a large one. Take a
box of known limit load on a 500 m mesh, with a friction and a dilation angle of 30° and a cohesion of 44
MPa. After 1.3 % of shortening it carries all of its load with (8b), 0.94 of it with a constant modulus of
$0.01\,K$, the default bulk weight of the nodal tetrahedron of Sierra/SolidMechanics (2023, sec. 6.2.1.1),
and about half of it without a penalty. Rock that does not dilate keeps its load without help. There only
the first part acts, and it holds the elements of a weak zone. A stiffer one makes a thin weak zone much
too strong. The numbers of (8b) were tuned on such boxes and zones, with a strength of $4\cdot10^{-6}$ to
$4\cdot10^{-3}$ of the bulk modulus.

A thin weak band stays too strong on an irregular mesh. The border between its elements and the strong
ones is jagged, so the slip needs a volume change of single elements. In a box that slides on a band
without friction (cohesion 1 MPa, 1.2 km wide) the push after 1 % of shortening is 3.6 to 5.4 times the
exact one with three elements across the band and 1.2 times with six; without the penalty, 1.9 and 1.03
times. The excess grows with the slip. Lines along the two edges of a known weak zone in the `.poly` file
(`mesh.meshing_option = 90`) remove most of it: 1.04 times with three elements.

In `examples/core-complex.cfg` the penalty peaks at 29 to 37 MPa in single elements of the fault, about
half of the strength of the rock. Its sign alternates between neighbors, and its mean over the fault is
within 1 % of the strength there. In a dilatant band a few elements wide the drift has one sign, and the
penalty holds the band back. In the sliding box above with a dilation and a friction angle of 10° this is
a limit of the resolution: with three, six and twelve elements across, the band opens 1.3 to 1.6, 1.07 and
1.01 to 1.04 times as much as the flow rule gives, and the push is 2.5 to 3.5, 1.3 to 1.4 and 1.1 times
the exact one. Without the penalty the band opens 1.8 times as much even with twelve, at half of the exact
push. With a friction angle of 30° the motion converges in the same way, but the push more slowly: 6 MPa
with twelve elements, against about 4 MPa by the estimate of Davis (1968) for a dilation angle below the
friction angle. After 48 kyr of the core complex with a dilation angle of 10°, the fault has slipped about
15 % less and the mean horizontal tension of the box is 5 % larger. The elements of the band have then
swelled by 1.3 to 1.6 times the volume strain of the flow rule; without the penalty, by 1.5 to 1.7 times.

At each frame the log prints the work of the penalty over all internal work since the start of the run, or
since its restart. This ratio tells how much a run leans on the penalty: about 1 % after 50 kyr of
`examples/core-complex.cfg`, 4 to 6 % with a fault of 0.2 MPa or a dilation angle of 10°, and below 0.1 %
in rifting, subduction and convection. Both sums add the absolute work of the elements on each mesh,
sampled at every tenth step (`accumulate_drift_work()`), and each sample stands for its ten steps: where
the timestep changes much within them, the ratio is rough. The ratio is one number for the whole box, so a
small fault in a large box hardly shows in it; `volume drift stress` shows where the penalty acts.

In viscous rock the reference volume of the penalty relaxes with the Maxwell time $\eta_e/G_e$ of the
element. The stored stress, and with it the elastic bulk response of every rheology, is not affected: only
the numerical penalty fades, as a spring in series with a dashpot. At the end of each step
`relax_volume_drift()` moves the reference volume by

$$
\ln\Omega^{\rm ref}_e \leftarrow \ln\Omega^{\rm ref}_e +
\frac{\Delta t\,G_e/\eta_e}{1 + \Delta t\,G_e/\eta_e}\, d_e . \tag{8c}
$$

A penalty that never fades slows a viscous flow: in the steady convection of Blankenbach et al. (1989,
case 1a) on 16 cells per side it lowers the velocity by 3 %. With (8c) the penalty acts there as a
viscosity of about $0.002\,\eta_e K_e/G_e$ on the drift alone. A plastic strain does not move the
reference: the elements that yield are those that drift, so a weak fault would collapse as it does without
a penalty.

The reference is the volume at the start of the run, after the isostasy adjustment. It follows
each mesh move that is not by the velocity: the surface processes and the restored bottom
(section 2.8) scale it by the growth of the elements there, and a remesh carries
$\Omega^{\rm ref}/\Omega$ to the new mesh, so the penalty that holds the weak elements is not lost.
Material that enters through a side wall starts from its own volume.

## 2.3 Constitutive update

The stress update (`update_stress()` in `rheology.cxx`) runs element by element. The strain
is accumulated with the corrected strain rate (C13-15), $\boldsymbol\epsilon^{t+\Delta t} =
\boldsymbol\epsilon^t + \Delta t\,\dot{\boldsymbol\epsilon}^{t+\Delta t}$, and the increment
$\Delta\boldsymbol\epsilon$ drives the rheology chosen by `mat.rheology_type`.

### 2.3.1 Elastic, viscous and Maxwell

Elastic stress follows Hooke's law with $K$ and $G$. The viscous rheology replaces the
deviatoric stress by $2\eta\,\mathrm{dev}(\dot{\boldsymbol\epsilon})$ and keeps an elastic
volumetric response. The Maxwell update is (C13-16)–(C13-18). The viscosity comes from a
temperature-, pressure- and strain-rate-dependent power law, bounded by `mat.min_viscosity` and
`mat.max_viscosity`. Transversely isotropic elasticity and viscosity replace $K$, $G$ and
$\eta$ by their tensors where they are set.

### 2.3.2 Elastoplasticity

The elastoplastic update is the Mohr–Coulomb return mapping of (C13-19)–(C13-32): an elastic
trial stress, the shear and tensile yield functions (C13-20)–(C13-21), the decision
function (C13-22) between them, and a return in principal stresses with the dilation angle
of the flow potential (C13-23)–(C13-24). Cohesion, friction and dilation soften linearly with
the accumulated plastic strain between `mat.pls0` and `mat.pls1`. The plastic strain
increment of the step is kept for output and for the earthquake detection.

Three extensions enter the return. With pore pressure, the yield test uses the effective
stress $\boldsymbol\sigma' = \boldsymbol\sigma + b\,p\,\mathbf I$ (tension positive), with
$b$ = `mat.failure_pressure_coeff` (default 1, Terzaghi's effective stress). With explicit finite-density water
(`control.fluid_mass_option = 1`, no PT) and pores that open by plastic dilation, the pressure
of a dilating element is also predicted within the step, at each corner: with the lumped Darcy
operator giving a relaxation rate $D/S$, the return integrates

$$
S\,\frac{dp}{dt} + D\,(p - p_0) = q_{\rm in} - (b - \alpha_h - \alpha_o)\,\frac{d\epsilon_p^v}{dt} \tag{9}
$$

over the step at constant plastic strain rate, with $q_{\rm in}$ the inflow from frozen
neighbours, $\epsilon_p^v$ the plastic volume change, and $\alpha_h$ and $\alpha_o$ the Biot
coefficients of the host and of the pores opened at the corner. A corner whose pores are only
partly filled, or that opens for the first time ($S = 0$), is vented: it builds pressure only
once the inflow over the step fills its deficit and the opening predicted at zero liquid
pressure; until then the predictor adds nothing there. In an element without host porosity,
only inflow from wetted corners counts, and a first opening counts only the part of the step
after yield. If the elastic trial path unloads and then reaches yield again,
`post_yield_time_fraction()` uses the last crossing on loading. The predicted pressure
shift enters the yield test and is removed before storing the stress. Transport in
section 2.6 uses the accepted plastic volume and corrects the stress once.
With evolving porosity, compaction and dilation follow the pore volume, and dilation stops at
the critical state. A return that finds no admissible stress stops the run with a message,
rather than accepting a stress outside the yield surface.

### 2.3.3 Elasto-visco-plasticity

For the elasto-visco-plastic rheologies, both the Maxwell stress $\boldsymbol\sigma_{\rm ve}$
and the elastoplastic stress $\boldsymbol\sigma_{\rm ep}$ are computed, and the weaker one is
kept, as in the 2013 paper: $\boldsymbol\sigma_{\rm ve}$ if its second invariant is the smaller
and it lies on or inside the yield surface. With Duvaut–Lions (section 2.3.4),
$\boldsymbol\sigma_{\rm ve}$ may lie outside the surface, but not farther than the relaxed
$\boldsymbol\sigma_{\rm ep}$.

### 2.3.4 Duvaut–Lions regularization

The `*-duvautlions` rheologies relax the plastic return over a time $\tau$
(`mat.duvaut_lions_time`):

$$
\boldsymbol\sigma^{t+\Delta t} = \boldsymbol\sigma_{\rm trial} + w\,(\boldsymbol\sigma_{\rm ret} - \boldsymbol\sigma_{\rm trial}),
\qquad w = \frac{\Delta t}{\tau + \Delta t} , \tag{10}
$$

where $\boldsymbol\sigma_{\rm ret}$ is the rate-independent return. The plastic strain
increment, the plastic volume change and the pore-pressure response (9) to that volume are
scaled by the same $w$. $\tau = 0$ recovers the rate-independent return. The stress
may then stay outside the yield surface by an overstress that decays over $\tau$. This
introduces a length scale set by $\tau$ and the slip rate, which reduces the mesh dependence of
a shear band's width; it does not remove it once the band is narrower than about three elements.

### 2.3.5 Rate-and-state friction

For the rate-and-state rheologies (`elasto-plastic-rate-state-friction` and its
`elasto-visco-` and `-duvautlions-` variants, or `-rsf` for short), the friction coefficient of the shear yield function
follows a rate-and-state law, with $\mu_0$ the tangent of the softened friction angle.
`mat.state_var_model` chooses the state evolution: by default (0) friction is at steady state,
$\mu = \mu_0 + (a-b)\ln(V/V_0)$, with no state variable; with the aging (1) or slip (2) law
for the state variable $\theta$,
$\mu = \mu_0 + a\ln(V/V_0) + b\ln(V_0\theta/D_c)$. The slip rate $V$ is by default the element
velocity projected onto the direction of maximum shear inferred from the stress, or
$V = 2w\dot\epsilon_{II}$ with $w$ the element's smallest altitude
(`control.rsf_slip_rate_projection_option`). With global velocity scaling, the mass and time
step of section 2.1.2 follow the slip, so one run covers interseismic loading and rupture.

Prescribed fault slip (`slip_source.slip_option`) adds an eigenstrain to a band of elements.
Only the remainder of the strain increment loads the stress.

### 2.3.6 Objective rotation

For rheologies with an elastic part, the Jaumann rotation (C13-33)–(C13-35) is applied after
the mesh update of section 2.4, to both stress and strain, with the time step of the step just taken (`rotate_stress()`). It
uses the spin of the current velocity.

## 2.4 Velocity and displacement update

The velocity is updated with the damped acceleration (C13-36),

$$
\mathbf u_a^{t+\Delta t} = \mathbf u_a^t + \Delta t\,\frac{\mathbf f_a}{m_a} , \tag{11}
$$

then the platen and velocity boundary conditions are imposed (`apply_platen_velocity()`,
`apply_vbcs()`). Boundaries can be slant (a frame turned to each facet's normal), and each side
can prescribe its components independently. On a moving mesh (`control.has_moving_mesh`) the
node positions follow (C13-37), $\mathbf x_a^{t+\Delta t} = \mathbf x_a^t + \Delta t\,
\mathbf u_a^{t+\Delta t}$ (`update_coordinate()`). The surface processes and
the restore of the bottom (section 2.8) then move the boundary nodes. The shape-function
derivatives are computed from the coordinates where they are used.

With explicit finite-density flow, a predicted velocity moves the mesh.
After flow and any surface exchange (sections 2.6 and 2.8), DES applies mixed stress
if enabled and evaluates (11) from the original velocity with the corrected force.
The coordinates advance only once. The next step uses the updated masses.

## 2.5 Thermal evolution

The heat equation (C13-38) is integrated explicitly on the lumped capacitance (C13-39)–(C13-42)
(`update_temperature()`), at the start of the step; with finite-density water it advances with
the water instead (section 2.6). It is subcycled when its stability limit is
shorter than the mechanical step, which the time step of section 2.1.3 can allow with Darcy heat
advection, anisotropic conduction or a fixed time step. Terms beyond the 2013 conduction: an
anisotropic conductivity tensor, radiogenic heating, shear heating (the accepted nonelastic
work of the previous step, `control.has_shear_heating`, or of the current one with finite-density
water), Darcy heat advection by the pore fluid
(`control.has_darcy_heat_advection`), and point heat sources.

## 2.6 Pore fluid

All rocks share one fluid. Its reference density, thermal expansivity,
bulk modulus, viscosity and specific heat each take one value. At a given
nodal pressure and temperature, the mass solve uses the same density in
all incident elements. Their storage and saturation depend on the solid
and the local pore geometry.

With `control.has_hydraulic_diffusion`, the pore pressure $p$ on the nodes obeys Biot's
poroelasticity,

$$
S\,\dot p = \nabla\!\cdot\!\left(\frac{k}{\mu_f}(\nabla p - \rho_f\mathbf g)\right) - \alpha\,\dot\epsilon_v , \tag{12}
$$

with storage $S$, permeability $k$, fluid viscosity $\mu_f$ and Biot coefficient $\alpha$
(`update_pore_pressure()` in `hydraulics.cxx`). $S$ is the storage coefficient of
the discrete update, not only the physical one. In the explicit strain form (feedback on,
`control.has_poroelastic_pressure_feedback`, the default) it is the inverse Biot modulus
$1/M$. The linear pseudo-transient update, and the reduced flow model without feedback, use the
fixed-stress storage $1/M + L$, with $L = \alpha^2/(K + G/3)$ in 2D and $\alpha^2/K$ in 3D, and
with feedback the source carries the matching correction $L\,\Delta p_{\rm prev}/\Delta t$, a
lag that vanishes as $\Delta t$ shrinks. The two can differ widely: in the 2D consolidation
benchmark, $1/M = 1.57\times10^{-10}$ and $1/M + L = 7.51\times10^{-8}$ Pa$^{-1}$. Further sources add to the right side when
enabled: the plastic pore-volume change, thermal pressurization
(`control.has_thermal_pressurization`), exchange with a matrix pressure
(`mat.dual_porosity_exchange`), and wells and point sources. With feedback, the volumetric coupling term is
evaluated from the strain rate before the stress update in the explicit strain form; after it,
from the mean-stress change for a purely elastic run without mixed stress, and otherwise from the
strain with the fixed-stress correction above. Without feedback there is no coupling term. For linear storage,
`update_pore_pressure()` takes explicit substeps using the assembled stability limit.

With `control.fluid_mass_option = 1` the finite-density form conserves water mass,
with partly saturated pores, evolving
pore volume and local recovery of pressure after remeshing. `HydraulicStep::advance()`
advances water and heat to the end of the physical step. With surface diffusion, `update_mesh()`
calls it on the deformed elements before erosion and deposition. Otherwise the main loop
calls it after any mesh motion. In either form the porosity follows
`control.porosity_evolution_option`: 0, fixed; 1, Eulerian Biot porosity from the volumetric
strain, the pressure and the temperature, with the plastic pore-volume change; 2, the same with a
porosity from the plastic strain that sets the permeability.

**Inside a finite-density step.** `HydraulicStep::advance()` assembles the Darcy
fluxes and local limits for the remaining time. It selects a method, advances the
active nodes and elements, and repeats until all pressures are synchronized.
An explicit Euler step is the fallback. These choices reduce the work when the
hydraulic time scales differ.

- A connected group with [vanishing storage](../benchmarks/poromechanics/README.md#vanishing-storage-in-connected-pores)
  can pass water through at local flux balance if it connects to storage outside the
  group. A sealed group cannot lose water this way.
- Local time stepping recomputes fluxes in fast elements on each fine step. Slow
  elements reuse a flux over a common window, evaluated at predicted midpoint
  pressures where the solution is smooth. Each transfer leaves one node and enters
  the other in equal amounts. A donor limit keeps the transfer within the available mass.
- For explicit mechanics, a stabilized Runge–Kutta–Legendre (RKL2) cycle of duration
  $T$ uses the smallest odd stage count $s\ge 3$ with $T/d\le (s-1)(s+2)/4$, where
  $d$ is the diffusion step limit. This bound assumes a frozen diffusion operator with
  real nonpositive spectrum. DES checks density drift and mesh motion separately.
- When the work estimate favors it, DES integrates [fast pressure differences](../benchmarks/poromechanics/README.md#exponential-integration-of-fast-pressure-differences)
  with a local exponential update of the linearized response. The remaining modes
  still obey their step limits.

Local stepping, RKL2 and exponential integration require isothermal flow with
constant pressure or sealed boundaries and no wells or point sources. Only explicit
mechanics uses the last two methods. A failed stage can trigger a shorter hydraulic
step or a return to Euler. All substeps finish before surface exchange, remeshing or
output. Use `debug.dt` to see which methods ran.

## 2.7 The pseudo-transient alternative

With `control.has_PT`, the explicit mechanical step of sections 2.1–2.4 is replaced by a
pseudo-transient iteration to equilibrium within each physical step
(`run_physical_step_pt()`). Each trial restores the mechanical state at the start of the step,
evaluates the full constitutive update of section 2.3 over the physical $\Delta t$ on the fixed
reference geometry, applies the mixed stress (8), and assembles the force. With finite-density
water and an evolving pore frame, each trial also projects the pressure response to its
deformation; the transport is committed only after the solve accepts the state. Iterations stop when the projected undamped residual
meets $R \le \max(R_{\rm abs} + R_{\rm rel}R_0,\ R_{\rm round})$, where $R_{\rm round}$ is
$1000\,\epsilon$ times the rms of the assembled forces, so a step that starts near equilibrium
can still converge; `control.PT_use_running_scale` replaces the first term by $10^{-6}$ times
the largest initial residual so far. The accepted state is then committed once; a solve that
fails restores the state at the start of the step and stops the run. Mesh motion and
surface processes run after the solve, as in the explicit path.

## 2.8 Surface processes, phase changes and markers

After the nodes move, the surface processes (`control.surface_process_option`) change the
elevation of the top nodes: diffusion, sediment deposition, or coupling to the landscape model
GoSPL. GoSPL runs once per coupling interval, and the change of the whole interval is applied in
that one step. The top elements then receive their volume change, and new sediment dilutes their
accumulated plastic strain by the ratio of old to new volume. Markers in the top elements are
corrected for the surface change, and sediment markers are created, at each quality check.

With finite-density water, the only supported surface process is diffusion
(`control.surface_process_option = 1`), on a moving mesh. Only deformation of the
solid enters the Biot volume change. The subsequent change in volume as the surface
moves exchanges material with the domain at the local pressure and temperature.

- Erosion removes the local mixture. The loss of solid mass is weighted by the mass
  of each contributing element and the loss of heat capacity by its heat capacity.
- Deposition adds sediment at its initial porosity. In a growing element the fraction
  of the element occupied by new openings scales by $V_{\rm before}/V_{\rm after}$
  across surface diffusion. This preserves the volume of the existing openings.
- After the material fractions and pore volumes are updated, `HydraulicStep::surface_exchange()`
  recomputes the nodal water mass. For a water mass change $\Delta m_w$ and a solid
  heat capacity change $\Delta C_s$, the sensible heat exchange is
  $\Delta Q = T(\Delta C_s + c_f\Delta m_w)$, with $c_f$ the specific heat of water.
  DES adds the exchanged water and heat to both the change in storage and the net
  boundary input. Positive values mean material enters the domain.

This exchange runs every physical step, independently of the marker checks.
The [surface budget](../benchmarks/poromechanics/pore-storage.md#moving-meshes)
gives the weights for a node shared by different materials.

With `mesh.is_restoring_bottom_every_step`, the surface step also moves each bottom node by $d$ back to its
plane $z=-H$, with $H$ = `mesh.zlength` (`restore_bottom_nodes()`), so rock crosses the bottom and
the Winkler traction there is the compensation pressure. The node keeps its velocity, which is that
of the rock. Its displacement reference (`coord0`) and its temperature become those of the rock now
at the plane. Below rock that leaves ($d>0$) they come from the element above the node. With rock
that enters ($d<0$) the reference moves by $d$ too, and the temperature stays. An insulated bottom
takes the temperature that a remesh would give it (`legacy_bottom_temperature()`). The elements
that touch the bottom (`correct_bottom_rock()`) keep their deviatoric stress and their materials.
Their pressure follows their centroid, which moves by $d_c$,

$$
p \leftarrow p - \rho_e g\, d_c ,
$$

with the element density $\rho_e$ of the Winkler traction, which keeps the nodal forces of a
lithostatic column in balance. Rock that enters dilutes the total and the plastic strain by the ratio
of old to new volume. At each quality check, the markers of these elements are corrected with those
of the surface: a marker below the plane is deleted, and the rock that entered gets markers of its
element's main material at its element's marker density (`add_inflow_markers()`). Where rock leaves and
then enters between two checks, the rock that enters is new for the markers too, as for the strain:
each bottom node keeps the thickness of the rock that entered last,

$$
h \leftarrow \max(0,\, h - d) ,
$$

and the check replaces the markers in that layer. The averaged velocity and strain rate of a frame
leave out the moves and the dilution by the restore.

Every 10 steps, the phase changes convert the material of markers that cross a
pressure–temperature reaction boundary (for example, oceanic crust to eclogite, or mantle to
serpentinite, `mat.phase_change_option`), and the element composition is updated from them.

## 2.9 Remeshing

At each quality check the mesh is tested (`remesh_if_needed()`): the smallest element quality
against `mesh.min_quality` (default 0.4), the smallest element volume against
`mesh.smallest_size` times that of an equilateral element of side `mesh.resolution`, and, with `mesh.remeshing_option` 1 or 13, the
distance of the bottom (and, for 13, the side walls) from their initial planes against
`mesh.max_boundary_distortion` times `mesh.resolution`. A bottom that section 2.8 restores in
each step is always on its plane. A wall can pass that limit by up to one
check interval of motion before it is restored. When a test fails, the boundaries are restored
to their planes, nodes too close to a restored plane are deleted, and a new mesh is built, with
Triangle or TetGen as in the 2013 paper or with MMG, which adapts the element size to a metric
(for example finer where plastic strain localizes). Under option 13, material entering through
a side wall gets the structure recorded at that wall.

The fields move to the new mesh in several ways. Nodal fields, temperature included, are
interpolated linearly, as in the 2013 paper. An element that the remesh left unchanged keeps
its values; a changed element averages the old elements that cover it, weighted by the share of
sample points that falls in each. The stress of rheologies with a viscous part is instead
recovered by superconvergent patch recovery through the nodes. Experimental options
(`mesh.conservative_plstrain_remap`, `_material_remap`, `_radiogenic_remap`,
`_temperature_remap`, off by default) replace these by the conservative overlap transfer of
(C13-43)–(C13-45) on exact simplex intersections. With several materials, finite-density
surface diffusion requires `mesh.conservative_material_remap`. DES enables it when omitted
and rejects an explicit `false`. For a piecewise-constant cell average, such as
plastic strain, material fractions or radiogenic heat, it is

$$
\chi'_q = \frac{1}{\Omega_q}\sum_{p}\chi_p\,\Omega_{p\cap q} . \tag{13}
$$

Temperature, under its option, and the pore water, whenever hydraulic diffusion is on, are
nodal and conserved instead. The transfer integrates the sensible heat, and the fluid content or mass, with
shape-function weights over the overlaps, then corrects the nodal temperatures and recovers
the pore pressure from the transferred water. Markers keep their positions and are relocated in the new mesh; empty elements are
refilled. With the experimental `mesh.force_balanced_stress_remap`, in a dry explicit run, the stress is
instead transferred by overlap and then corrected toward force balance.

## 2.10 Output

Frames are written on a time or step schedule, or, with global velocity scaling, more often
during an earthquake (`sim.earthquake_output_step_interval`). Each frame is a VTKHDF file that
ParaView reads directly and that also holds the checkpoint data, so a run can restart from any
frame, provided its markers were written: with `sim.has_marker_output = no` no frame is
restartable, and with `sim.has_separate_marker_file` a restart needs the frame's matching
marker file. With `sim.is_outputting_averaged_fields` (on by default), velocity, strain rate,
plastic strain rate and stress averaged over a check interval are written alongside the
instantaneous fields.

After the averages and before the frames, once per step, rank zero looks for a signal that stops the run
and for the end of `sim.max_walltime`. Such a stop writes a frame and ends the loop before the remesh of
the step, which a restart from that frame does.

## References

Choi, E., Tan, E., Lavier, L. L., and Calo, V. M. (2013). DynEarthSol2D: An efficient
unstructured finite element method to study long-term tectonic deformation. *J. Geophys. Res.
Solid Earth*, 118, 2429–2444. doi:10.1002/jgrb.50148

Blankenbach, B., Busse, F., Christensen, U., et al. (1989). A benchmark comparison for mantle
convection codes. *Geophys. J. Int.*, 98, 23–38. doi:10.1111/j.1365-246X.1989.tb05511.x

Caramana, E. J., and Shashkov, M. J. (1998). Elimination of artificial grid distortion and
hourglass-type motions by means of Lagrangian subzonal masses and pressures. *J. Comput. Phys.*,
142, 521–561. doi:10.1006/jcph.1998.5952

Davis, E. H. (1968). Theories of plasticity and the failure of soil masses. In I. K. Lee (Ed.), *Soil
Mechanics: Selected Topics*, Butterworths, London.

Puso, M. A., and Solberg, J. (2006). A stabilized nodally integrated tetrahedral. *Int. J. Numer.
Meth. Eng.*, 67, 841–867. doi:10.1002/nme.1651

SIERRA Solid Mechanics Team (2023). *Sierra/SolidMechanics 5.16 User's Guide*. Sandia National
Laboratories, SAND2023-08528.
