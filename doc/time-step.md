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
   and that time step;
6. the objective rotation of stress and strain, for rheologies with an elastic part
   (section 2.3.6);
7. monitor output, any remaining time step selection, then frame output;
8. at each quality check, every `mesh.quality_check_step_interval` steps (default 100),
   the mesh-quality test and, if needed, remeshing (section 2.9).

With pore fluid the place of the pressure update depends on the coupling mode
(`update_pore_pressure()` and `HydraulicStep::advance()`, sections 2.5–2.7). Without
finite-density water, `update_porosity()` follows the mechanics in every mode.

When finite-density flow uses local waves, `update_velocity()` carries out two
half steps. The first sets the velocity for strain and mesh motion. The second
uses the corrected force after flow. Both impose velocity constraints before
exchanging boundary values. The other explicit paths use the full velocity
update described in section 2.4.

| mode | pore pressure | heat |
|---|---|---|
| explicit, strain form (`control.fluid_mass_option = 0`, hydraulic diffusion with feedback or dynamic) | before `update_stress()`, which reads the new pressure | step 1 |
| explicit, reduced quasi-static flow (no feedback) | after the mechanics | step 1 |
| pseudo-transient, linear (`control.has_PT`, `fluid_mass_option = 0`) | after the solve | step 1 |
| finite density (`fluid_mass_option = 1`), explicit | after deformation, before surface diffusion if enabled. The final force and velocity use the corrected stress | with the water, including the shear heat accepted in this step |
| finite density, pseudo-transient | once after the solve and any mesh motion, before surface diffusion if enabled. No second force update | with the water |

Three cadences therefore exist: every step, every 10 steps (the "slow" updates: phase
changes and, when no other branch has chosen it, the next time step), and every quality
check (marker correction at the surface and at a restored bottom, remeshing and the end of an
averaging window).

### Time-step controls

The global-step path remains the default. `control.has_local_time_stepping` defaults to
`false`; enabling it adds local clocks or substeps only to eligible stages. Local
updates synchronize at the outer interval. Local hydraulic integration requires constant
boundary data and excludes wells and point sources. This option does not select a different solver for
every process.

| Layer | Input | Role |
|---|---|---|
| Mechanical solve | `control.has_PT` | Selects pseudo-transient or physical explicit mechanics. |
| Outer interval | `control.fixed_dt`, `control.dt_fraction` | A positive `fixed_dt` prescribes the interval. Otherwise DES applies the active limits and `dt_fraction`. |
| Local integration | `control.has_local_time_stepping` (default `false`) | Enables local explicit updates where supported. |
| Wave work limit | `control.local_wave_max_substeps` (default 2) | Sets the local wave-step ceiling from 2 to 4. |
| Hydraulic timing | `control.hydraulic_dt_multiplier` | 1 keeps the global limit; values above 1 scale it. 0 explicitly requests automatic hydraulic timing (below). |
| RSF accuracy | `control.rsf_dtheta_max` (default 0) | Optionally limits aging-law state change per outer interval; it does not enable local stepping. |

Omitting `hydraulic_dt_multiplier` keeps the global diffusion limit. Setting it to
0 requires local stepping, explicit finite-density coupling and `fixed_dt = 0`.
The pressure solver still applies its
assembled stability limit. Detailed formulas and eligibility conditions are
given below.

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
as in the 2013 paper (`update_force()` in `fields.cxx`). Three additions enter $\mathbf f_a$
today. With pore fluid, the body force of an element uses the bulk density of its solid and
water, and only the saturated share of the water weight in partly saturated pores. An elastic
(Winkler) foundation, a pushing platen, prescribed traction boundaries and water loading add
their boundary forces. The force before damping is kept as the residual force.

A rigid top platen (`bc.vbc_z1 = 8`) shares a vertical acceleration
$\sum_i F_{iz}/\sum_i m_i$ and a velocity $\sum_i m_i v_{iz}/\sum_i m_i$.
The sums count each top node once on its owning rank. The initial velocity
is projected before distribution. Each velocity update projects the owned
nodes before exchanging the velocity halo.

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
\frac{h_{\min}^2}{2\kappa},\ \Delta t_{\rm hydro},\ \Delta t_{\rm RSF},\ \Delta t_{\rm adv},\ \Delta t_{\rm surf}
\right) , \tag{6}
$$

with $h_{\min}$ the smallest element height. The terms are the scaled elastic wave (in
dynamic runs the bulk sound speed $\sqrt{K/\rho}$ of the reference material `mat.mattype_ref`,
capped at half the P-wave crossing time $h_e/\big(2\sqrt{(K_e+4G_e/3)/\rho_e}\big)$ of the
stiffest element; with transversely isotropic elasticity, also the
wave of its stiffest direction, at a fifth of the crossing time), the advection of the mesh, the Maxwell relaxation
time, thermal diffusion, the hydraulic limits below, the change of the
rate-and-state state variable per step when `control.rsf_dtheta_max` is set, Darcy heat
advection and surface diffusion. Without global velocity scaling or `control.characteristic_speed`, $V$ in these
terms also covers half the fastest surface speed when surface processes are on; for GoSPL that
is its change over the last coupling interval, divided by the interval. A prescribed
`control.fixed_dt` replaces the dynamic value. With global velocity
scaling, $V$ in the first two terms is $|\mathbf u|_{\max}$, and the elastic limit is kept no
smaller than $\min_e h_e\big/\!\left(5\sqrt{M_s/\rho}\right)$, the step that the density
floor of (5) allows.

**Surface diffusion.** On a moving mesh the automatic limit is
$\Delta t_{\rm surf}=h_s^2/(2n_f\kappa_s)$. Here $h_s$ is the smallest positive horizontal
spacing in the stored 2D profile or the minimum positive altitude of a projected top
triangle in 3D. $\kappa_s$ includes the largest active erosion or deposition
multiplier. A stationary mesh or zero diffusivity adds no limit.
Local wave steps respect this same outer limit because surface substeps
update elevation only. Mechanics and water exchange once per outer step.
This estimate limits how long mechanics and transport use the old surface
loads and volumes. It is a coupling accuracy estimate, not a stability
requirement for the diffusion substeps or a bound on the splitting error.
The substeps update only elevation. A vertical face can
open during mesh motion, so zero projected lengths do not set the outer step.
The diffusion operator checks the moved geometry before applying any flux.

The sloping-column test in `check_mass.py` compares one 8 ms step with
eight automatic 1 ms steps at the same time. Both runs subcycle elevation
when needed. Against 256 reference steps the shorter coupling interval
reduces the maximum errors in elevation, stress, pore pressure and nodal
water mass. The reference measures temporal convergence on the same mesh.

After mesh motion, each projected facet contributes its P1 gradient Gram
matrix $D_f$ weighted by its length or area. DES divides the assembled rows by
the lumped nodal measure $m_i = \sum_{f\ni i}|f|/n_f$, where $n_f$ is
2 for segments and 3 for triangles. The same normalization enters the bound

$$
B_f = n_f \min\left(\operatorname{tr}D_f,\;2\max_i (D_f)_{ii}\right).
$$

Both terms bound the largest eigenvalue. The first follows from positive
semidefiniteness. For the second, project the shape gradients onto any unit
direction. The two or three projections sum to zero, so the sum of their squares
is at most twice the largest squared projection. Summing the local bounds
with the facet measures gives the same bound for the assembled operator in
the nodal measure norm. In 2D, $\kappa_s$ bounds the active row multipliers.

For an outer interval $H$, including a fixed step, DES takes
$\max(1,\lceil H\kappa_s\max_f B_f\rceil)$ equal Euler steps. Each frozen
diffusion mode has amplification in $[0,1]$. A bound of two on the Euler
diffusion number could leave a short wave oscillating without decay.
Only elevation evolves inside these steps. Diffusion stops with a mesh error
if a 2D segment has zero projected width or a 3D facet has nonpositive
oriented projected area.
The net height change drives the solid, water and heat exchange once per interval.

DES chooses the next interval every step with global velocity scaling, evolving
porosity, finite-density water or a fixed mesh with a rate-and-state limit.
With local stepping enabled, mesh motion, hydraulic diffusion or local friction
steps also require a fresh schedule each step. Otherwise DES uses the slow
updates of section 2.0. A remesh or a change in sediment that introduces a
faster anisotropic Maxwell mode can trigger an earlier update.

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

**Darcy diffusion.** `control.hydraulic_dt_multiplier` ($m$) controls how
diffusion limits $H$. Its default is 1. The pressure solver still checks
its own stability limit.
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

**Local wave steps.** `control.has_local_time_stepping` allows a common interval for eligible explicit
waves. The default is off. After `update_force()` and before
`update_velocity()`, `integrate_local_waves()` corrects the force on a graded
mesh. Each rank builds its own work arrays. With local stepping on, mesh motion
or active flow can change the fine region at every step. Refresh the schedule
with the next time step, even between slow updates. At two substeps the correction to force $F$ is
$-H^2 K P M^{-1}F/16$, using the tangent stiffness, the free fine-node
projector and the diagonal mass. The mesh and tangent are frozen for this
correction. For a mode confined to the fine region with squared frequency
$\lambda$, write $z=H^2\lambda$. The two-step polynomial $z(1-z/16)$
reaches 4 at $z=8$. The leapfrog amplification factors then coincide
at $-1$, so perturbations can grow even without exponential instability.
Reduce the interval when testing sensitivity near this resonance.
Three and four substeps use the [stabilized Chebyshev recurrence](https://arxiv.org/abs/2005.13350)
with shift $1+0.01/p^2$ for $p$ substeps. This modal argument assumes
a frozen, linear system with no damping.
Other stability limits still apply. Rebuild the selection after remeshing
or restart. Step counters advance once per common interval.

For coupled waves, double only the dry travel time in the CFL estimate.
Keep the pressure stiffness and all other limits. Automatic coupling
starts with an ordinary interval and tests extensions with the existing
error controller. A rejected extension uses the ordinary ceiling for
the cutback. A prescribed `fixed_dt` is never extended. It uses two wave
steps only if it exceeds the ordinary interval and fits the coupled
two-step ceiling. A larger prescribed interval retains the user's fixed
step and has no added stability guarantee. Pseudo-transient equilibrium
has no physical wave interval.

Reuse the fine-node selection on a fixed mesh with unchanged material
support and wave speeds. Rebuild it after mesh motion, a change of phase,
remeshing or restart. Evolving openings use current corner weights.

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

With `control.has_local_time_stepping` enabled on a fixed mesh, the same local wave
partition can resolve the aging law. Compare
$H$ with each element's state limit. In fast elements only, take two
half increments of state and stress at the same slip rate. Apply the
Duvaut–Lions weight with the duration of each return. Sum the two
dissipated energies before dividing by the outer interval.

### 2.3.6 Objective rotation

For rheologies with an elastic part, the Jaumann rotation (C13-33)–(C13-35) is applied after
the mesh update of section 2.4, to both stress and strain, with the time step of the step just taken (`rotate_stress()`). It
uses the spin of the current velocity.

## 2.4 Velocity and displacement update

The velocity is updated with the damped acceleration (C13-36),

$$
\mathbf u_a^{t+\Delta t} = \mathbf u_a^t + \Delta t\,\frac{\mathbf f_a}{m_a} , \tag{11}
$$

and `update_velocity()` applies the platen constraint before it returns.
`apply_vbcs()` then imposes the velocity boundary conditions. Boundaries can be
slant (a frame turned to each facet's normal), and each side
can prescribe its components independently. On a moving mesh (`control.has_moving_mesh`) the
node positions follow (C13-37), $\mathbf x_a^{t+\Delta t} = \mathbf x_a^t + \Delta t\,
\mathbf u_a^{t+\Delta t}$ (`update_coordinate()`). The surface processes and
the restore of the bottom (section 2.8) then move the boundary nodes. The shape-function
derivatives are computed from the coordinates where they are used.

With explicit finite-density flow, a predicted velocity moves the mesh.
After flow and any surface exchange (sections 2.6 and 2.8), DES applies mixed stress
if enabled and evaluates (11) from the original velocity with the corrected force.
The coordinates advance only once. The next step uses the updated masses.

**Local wave forces.** The wave correction acts on recoverable deformation. Use the current
elastic stiffness for a plastic frame, the Maxwell increment at fixed old
stress for a relaxing frame and the bulk response for a viscous frame.
The directional CPU path uses the same Kelvin stiffness as the stress
update. Return mapping, phase changes, prescribed slip and frictional
work keep their own update times. They are never applied again to a
trial displacement. A rigid platen has one normal degree of freedom.

With finite-density flow and local waves, first advance velocity by half of the old
impulse. Use that midpoint velocity for strain and mesh motion. Recover
pressure, apply the stress correction and assemble the new force. Apply
the local wave correction to that force, then complete the second half
impulse. The checkpoint carries the accepted force. Linear Biot flow
keeps the ordinary full velocity update.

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

**Local heat transport.** For local conduction, reuse each slow element's complete flux on the
second half step. If the assembled row bound is stricter, recompute all
fluxes at the required substeps. Finite-density transport uses its own
hydraulic partition within the mechanical interval. The smaller of the
mass and heat limits sets each node's clock. Each Darcy pair transports
the donor's enthalpy over the same interval as its mass. Timed sources
and newly opening pores keep the fine thermal update. The pressure-only
midpoint predictor and stabilized cycles stay off during heat transport.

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

**Linear Darcy substeps.** When local stepping is enabled, saturated
single-network flow can reuse a slow element's flux over two Euler ticks of
length $h$. The assembled row bound still determines $h$. An element stays
slow only if every local row satisfies
$$
  2h \sum_j |K^e_{ij}| \le C_i^e ,
$$
where $K^e$ is the Darcy stiffness and $C_i^e$ is the lumped storage
contribution. Both use the current element volume. After the first tick only
the fast elements add $K^e(p^1-p^0)$ to their residuals. Every node uses
the same updated element rows, including across ranks. Internal transfers
sum to zero. Each tick integrates the constant imposed flux once.

For fixed coefficients and fixed pressure data, restrict to free nodes and
scale by the square root of the diagonal storage $C$. Write
$A=C^{-1/2}KC^{-1/2}$ and $F$ for its fast-element part. The two-tick
homogeneous update is $I-h(2I-hF)A$. The assembled bound gives
$0\preceq hF\preceq hA\preceq I$. Thus in the Darcy energy norm the
symmetric correction $h A^{1/2}(2I-hF)A^{1/2}$ has spectrum in $[0,2]$.
This first-order update leaves the constant null mode unchanged.
An unpaired tick, retention and dual-porosity exchange use synchronized
Euler updates. The finite-density automatic interval is independent of
this choice.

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

Local stepping accepts sealed faces, constant pressure and constant prescribed
flux. It excludes wells, point sources and time-varying hydraulic boundaries. Thermal transport can share these intervals when
`control.has_local_time_stepping` is enabled. RKL2 and exponential integration
require isothermal flow and explicit mechanics. A failed stage can trigger a shorter hydraulic
step or a return to Euler. All substeps finish before surface exchange, remeshing or
output. Use `debug.dt` to see which methods ran.

**Pressure response during a local wave step.** For a trial volumetric strain $\delta\epsilon_e$ after the nodal dilation
projection, let $V_e$ be the current volume, $N$ the number of corners and
$C_i$ the derivative of stored mass or volume with respect to pressure.
At a free node the pressure drop and the extra tensile stress are

$$
\delta p_i^{\rm drop} =
\frac{\sum_{e\ni i} V_e a_{ei} \delta\epsilon_e}{N C_i},
\qquad
\delta\sigma_e^{\rm fluid} =
\frac{I}{N}\sum_{i\in e} b_{ei}\delta p_i^{\rm drop}.
$$

- For water mass, $C_i=\partial_p m_i$, $a_{ei}=\rho_i b_{ei}$ and
  the host contribution to $b_{ei}$ is $\alpha_e S_{ei}$. An opening
  contributes its current Biot coefficient once it is full. Until then
  it fills at vent pressure.
- For linear storage, $C_i$ includes the retention slope. Use the same
  element source $a_{ei}=\alpha_e\overline{S_e}$ as the pressure step,
  where the bar averages effective saturation over the corners. The load
  derivative is $b_{ei}=\alpha_e(S_e+p_i\partial_p S_e)$ at the node.
  In saturation both coefficients reduce to $\alpha_e$.

A prescribed pressure or a node with no storage gives zero drop. Smooth
the total mean stress after adding the pressure load when mixed stress
is enabled. These trial quantities only change the force. The transport
step alone advances the water and heat inventories. With finite density,
`HydraulicStep::advance()` stores the pressure derivative in
`nodal_pressure_storage`. A surface exchange updates it at changed nodes.
After the wave correction, `compute_mass()` restores the ordinary storage.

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
(for example finer where plastic strain localizes). By default, MMG holds quiet top and bottom
nodes in place during boundary adaptation. Setting `mesh.mmg_remesh_pin_surface` to false
allows redistribution away from side walls and includes top elements in size recovery.
It does not change the prescribed velocities. Under option 13, material entering through a
side wall gets the structure recorded at that wall.

At a remesh, `mesh.mmg_refinement_criteria` selects the smallest requested edge length
at each node. The default uses plastic strain. For `temperature-difference` the target
is $\Delta T_{\max}/|\nabla T|$ where the gradient is nonzero, with $\Delta T_{\max}$ set
by `mesh.mmg_max_temperature_difference`. For `density-contrast`,
two cells sharing a face request `mesh.mmg_density_target_size` when their bulk densities
differ by at least `mesh.mmg_min_density_contrast` times their mean. These targets are
recomputed from the current fields. Size recovery checks the projected contrast before
coarsening. The criteria do not trigger a remesh.

With `mesh.mmg_local_repair`, DES tries to restore quality using only free
interior vertices when neither refinement nor coarsening is required.
Boundary nodes, required edges, material contacts and cells with directional
sizing stay fixed. Other patches remain eligible in the same mesh.
It projects quality and volume deficits onto admissible vertex directions
and revisits the cells touching each moved vertex. On failure MMG starts
from the original input. Either route transfers the fields once.

After MMG, `mesh.repair_after_mmg` uses the same physical quality and
volume checks before transferring fields. This applies to dry, hydraulic,
plastic and mixed models. Temporary MMG freezes end after adaptation.
DES protects the new vertices inside the bounding box of each constrained
face, mixed cell or directionally sized cell. This handles renumbering and
new vertices without assuming that the two meshes share indices.
With `mesh.mmg_recover_altitude`, a second bounded trial tries to recover
the previous shortest altitude. Rejecting it keeps the quality-checked mesh.

The `force` output records the assembled nodal force, including any damping.
With a reference column, boundary forces are relative to that column.
Use the full stress tensor and the outward normal for absolute traction.

With `control.hydrostatic_density`, the reference pressure $p_r$ is the depth
integral of gravity times a piecewise linear reference density $\rho_r$.
The force assembly uses $\sigma+p_r I$, $\rho-\rho_r$ and the applied
traction plus $p_r n$ with outward normal $n$. Pressure is positive in
compression. The ordinary transfer of stress relative to the reference
column restores it on the new mesh. Fluid pressure remains independent.

The fields move to the new mesh in several ways. Nodal fields, temperature included, are
interpolated linearly, as in the 2013 paper. An element that the remesh left unchanged keeps
its values; a changed element averages the old elements that cover it, weighted by the share of
sample points that falls in each. The stress of rheologies with a viscous part is instead
recovered by superconvergent patch recovery through the nodes. Experimental options
(`mesh.conservative_plstrain_remap`, `_material_remap`, `_radiogenic_remap`,
`_temperature_remap`, off by default) replace these by the conservative overlap transfer of
(C13-43)–(C13-45) on exact simplex intersections. For dry temperature and
centered stress alone, the nearest old cell suffices if its vertices
match and its intersection covers the receiving volume within tolerance.
Transfers of material fractions and pore inventories still use the full
overlap list. With several materials, finite-density
surface diffusion requires `mesh.conservative_material_remap`. DES enables it when omitted
and rejects an explicit `false`. For a piecewise-constant cell average, such as
plastic strain, material fractions or radiogenic heat, it is

$$
\chi'_q = \frac{1}{\Omega_q}\sum_{p}\chi_p\,\Omega_{p\cap q} . \tag{13}
$$

For dry material, `mesh.conservative_mass_remap` adds a solid-mass constraint to
the temperature correction on each connected patch. Hydraulic runs already use
`ContentRemap` to transfer water, solid mass and sensible heat together, so this
dry-only correction is rejected when hydraulic diffusion is enabled. At cell mean temperature
$u$ above 273 K, each component contributes $m_i=V w_i \rho_{0i}(1-\alpha_i u)$
and sensible heat $m_i c_i u$. The two sums use the same volume fractions $w_i$.
The correction respects fixed temperatures and local bounds. When both targets
cannot be met, DES gives heat priority and reports residuals. At zero thermal
expansion the volume fractions already determine the mass.

Temperature, under its option, and the pore water, whenever hydraulic diffusion is on, are
nodal and conserved instead. The transfer integrates the sensible heat, and the fluid content or mass, with
shape-function weights over the overlaps, then corrects the nodal temperatures and recovers
the pore pressure from the transferred water. Markers keep their positions and are relocated in the new mesh; empty elements are
refilled. With the experimental `mesh.force_balanced_stress_remap`, in an explicit run without PT, the stress is
instead transferred by overlap and then corrected toward force balance.
In hydraulic models, the yield limits use the same element-mean equivalent
pore-pressure shift as the constitutive update. The correction uses homogeneous velocity constraints. It projects both the
force residual and the preconditioned search direction onto the admissible
space, removes rigid modes and checks the remaining force against the
relative tolerance and the roundoff scale of the applied loads.

## 2.10 Output

When a local schedule is active, the checkpoint stores the base interval
in `dt` so a restart can use ordinary stepping. With hydraulic flow it also
writes `local wave interval`. Its presence tells the controller to reconstruct
the extended interval from the restored state. The fine partition and the
temporary pressure and heat arrays are rebuilt on each rank.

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

## Reference

Choi, E., Tan, E., Lavier, L. L., and Calo, V. M. (2013). DynEarthSol2D: An efficient
unstructured finite element method to study long-term tectonic deformation. *J. Geophys. Res.
Solid Earth*, 118, 2429–2444. doi:10.1002/jgrb.50148
