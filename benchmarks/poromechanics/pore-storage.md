# Water storage as pores open and close

The finite-density solver conserves water in pre-existing and newly
created pores on the same nodal patches. Plastic dilation can open an
initially intact solid. A local supply of water determines how much of
that new space fills.

## One water balance

For a material volume $V$ (m³), use the current pore volume $V_p=V\phi$,
liquid saturation $S$ and water density $\rho(p,T)$ (kg/m³). With outward
Darcy flux $\mathbf q$ relative to the solid and water source $Q_m$ (kg/s),

$$
m_w=\rho S V_p,\qquad
\frac{d m_w}{dt}=Q_m-\int_{\partial V}\rho\,\mathbf q\cdot\mathbf n\,dA .
$$

In 2D use unit out-of-plane thickness. Opening a pore changes its capacity.
Water must come from existing inventory, a source or a flux. If $V_p=0$,
there is no water storage to invert for pressure and saturation is undefined.
An empty pore has $V_p>0$ and $S=0$. An impermeable material can hold water
at nonzero pressure. A fixed computational mesh must still account for the
physical change in $V$. A moving mesh provides $V$ directly.

## Saturated small-strain limit

Take tension-positive volumetric strain, positive pressure in compression
(Pa), constant temperature and locally constant coefficients. The drained,
grain and fluid bulk moduli are $K_d,K_s,K_f$ (Pa).
For an open, saturated material the incremental pore volume is

$$
\frac{dV_p}{V}
=\alpha\,d\epsilon_v^e+b\,d\epsilon_v^p
+(\alpha-\phi)\frac{dp}{K_s},\qquad
\alpha=1-\frac{K_d}{K_s}.
$$

Here $b$ weights plastic volumetric strain in the DES fluid content law.
Plastic compaction reduces the volume created by dilation. Keeping separate
elastic and irreversible contributions follows the treatment of dilatancy
by [Segall and Rice (1995)](https://doi.org/10.1029/95JB02403).
Since $d\rho/\rho=dp/K_f$ and $dV/V=d\epsilon_v$, differentiation gives

$$
\begin{aligned}
d\phi &= (\alpha-\phi)\left(d\epsilon_v+\frac{dp}{K_s}\right)
           +(b-\alpha)d\epsilon_v^p,\\
\frac{dm_w}{\rho V}
  &=\alpha\,d\epsilon_v+(b-\alpha)d\epsilon_v^p+\frac{dp}{M},\\
M^{-1} &= \phi/K_f+(\alpha-\phi)/K_s .
\end{aligned}
$$

This recovers [Biot storage](https://doi.org/10.1063/1.1712886) in the
elastic limit. Evaluating the full mass already includes fluid compressibility.
Adding the fluid term again would count it twice. At zero deviatoric strain,
the saturated pressure tangent at fixed strain is $-\alpha\mathbf I$.
Its coupling must match the elastic derivative of pore volume. In a mixed
cell, assemble both from the same constituent volumes, including zero
contribution from an intact solid. For a calibrated frame, integrate
$-\alpha\,dp$ along the pore-strain path. This avoids an extra
$-p\,d\alpha$ when the stiffness evolves at fixed pressure.

### Material mixtures

DES treats a mixed isotropic cell as a random aggregate of bonded
spherical inclusions. It uses the 3D material law even for plane strain.
For normalized volume fractions $w_i$, find the drained reference
moduli $K_*,G_*$ from the
[spherical self-consistent equations](https://sep.stanford.edu/data/media/public/sep/berryman/RANDOM/random.pdf#page=39)

$$
\sum_i w_i\frac{K_i-K_*}{K_i+4G_*/3}=0,\qquad
\sum_i w_i\frac{G_i-G_*}{G_i+z}=0,\qquad
z=\frac{G_*(9K_*+8G_*)}{6(K_*+2G_*)}.
$$

DES eliminates $K_*$ and brackets the shear root between the constituent
shear moduli. It updates the cache only when material weights change.
The same bulk localization weights give the pressure response

$$
v_i=\frac{w_i/(K_i+4G_*/3)}{\sum_j w_j/(K_j+4G_*/3)},\qquad
K_*=\sum_i v_i K_i,\qquad \alpha_*=\sum_i v_i\alpha_i.
$$

With two constituents, this gives the
[linear relation between effective coupling and drained modulus](https://sepwww.stanford.edu/data/media/public/docs/sep120/jim2/paper_html/node6.html).
A common grain modulus gives $\alpha_*=1-K_*/K_s$.
For equal volumes of two rocks with different Poisson ratios,
$(K_i,G_i)=(32,24),(40,8)$ GPa, the coupled solution gives
$(K_*,G_*)=(35.7073,13.9915)$ GPa. The two geometric means give
$(35.7771,13.8564)$ GPa. Pure materials keep their
input values. Layering or a prescribed transverse isotropy calls for
a different geometry. The TI stiffness law is unchanged.

DES keeps one pressure coordinate in the host. It represents different
minerals by a single equivalent grain compressibility $\beta=(1-\alpha_*)/K_*$.
For $\Phi_0=\sum_i w_i\phi_{i0}$, the reference saturated storage is

$$
M_*^{-1}=\Phi_0/K_f+(\alpha_*-\Phi_0)\beta.
$$

This is a reduced storage model. It does not resolve separate grain
pressures or the full set of poroelastic localization coefficients.
All rocks share one liquid. Its bulk modulus $K_f$, reference density,
expansivity, specific heat and viscosity are scalars. At a given pressure
and temperature the density is the same on either side of an interface.
Porosity, permeability and the retention curve still belong to the rock.

The mechanical model requires a load-bearing frame. The pressure solve
can evaluate the zero-stiffness endpoint as a trial state. At the end of
finite-density transport, `frame_valid()` rejects a state at or beyond
the rigidity limit before the next mechanical time step and mass scaling.
The model does not continue as a suspension.

For an evolving frame, let $u_i$ denote each material's existing pore
fraction along its own strain path. Use the same reduced strain $y$
throughout the reversible calculation, with

$$
c=\frac{\alpha_*-\Phi_0}{\sum_i w_i\alpha_i-\Phi_0},\qquad
U(y)=\sum_i w_i u_i(cy),\qquad
\alpha_h=U+U',\qquad K_d=(1-\alpha_h)/\beta.
$$

This matches the reference tangent and keeps pore volume conjugate
to pressure. For flat constituent curves DES uses the aggregate Biot
law directly. A finite positive grain modulus, positive shear modulus
and $\alpha_*\ge\Phi_0$ are required for this evolving solid.
The incompressible-grain limit retains the reference moduli.
For shear, fit the modified DEM curve at $(\Phi_0,K_*,G_*,\alpha_*)$
and use its $G(\phi)$ and derivative in the potential below. The
reference calculation is self-consistent. The finite-strain continuation
is a constitutive approximation at fixed composition. It requires
positive stiffness on the path. Newly opened pores retain separate
corner inventories and contribute their own coupling to the total.

For mass-specific solid heat capacities $c_i$, use
$c_s=\sum_i w_i\rho_i(T)c_i/\sum_i w_i\rho_i(T)$.
Thus the capacity per solid volume adds the constituent capacities.
Common thermal expansion cancels from the specific heat. The
adiabatic boundary evaluates the weights at its reference temperature.

### Counting compaction once

Follow a volume of solid with constant grain density and no mass transfer
between phases. Conservation of solid volume gives
$d[(1-\phi)V]=0$, hence $d\phi=(1-\phi)d\epsilon_v$. The equations above
give the same result for incompressible grains and $\alpha=b=1$.
If the measured volume change already includes compaction, adding that
compaction again as a pore source would change the amount of solid.
For general $b$, the term $(b-\alpha)d\epsilon_v^p$ corrects the part
already counted in $\alpha\,d\epsilon_v$.

The plastic increment also drives structural porosity and dilation recovery.
A change in liquid inventory alone cannot supply that strain history.

### One-cell volume balances

Consider a saturated cell moving with the solid. Let $m$ be the mass
transferred from solid to liquid (kg) and $Q$ the net outward liquid
volume (m³) over a step. For constant phase densities, conservation of
each mass gives

$$
V_s'=(1-\phi)V-m/\rho_s,\qquad V_l'=\phi V+m/\rho_l-Q,
\qquad \phi'=\frac{V_l'}{V_s'+V_l'}.
$$

The total volume change is $m(1/\rho_l-1/\rho_s)-Q$, consistent with
the [phase transfer term in ASPECT, Eq. 30](https://aspect-documentation.readthedocs.io/en/stable/user/methods/melt-transport.html).
For a 1 m³ cell at $\phi=0.1$ with phase densities of 3000 and 2500 kg/m³
for solid and liquid, respectively, the targets are

| Process | $m$ (kg) | $Q$ (m³) | Final volume (m³) | Liquid volume (m³) | Final porosity |
| --- | ---: | ---: | ---: | ---: | ---: |
| Drained compression | 0 | 0.010 | 0.990 | 0.090 | 0.090909 |
| Expansion with inflow | 0 | −0.010 | 1.010 | 0.110 | 0.108911 |
| Sealed melting | 30 | 0 | 1.002 | 0.112 | 0.111776 |
| Melting at fixed volume | 30 | 0.002 | 1.000 | 0.110 | 0.110000 |

`biot-limit` runs the first two rows at zero gauge pressure with
incompressible grains. It checks the last two as analytical references
only. The dry tensile test in `pore-cycle` instead opens empty space.
With zero tensile strength and $b=1$, an imposed axial extension
$\epsilon$ gives $\phi=1-\exp(-\epsilon)$ and zero water mass, even
when the opening exceeds the limit for shear dilation.

## Reproduce the limit

Run `tests/functional/hydromechanics/check_mass.py` with `--cases biot-limit`
in 2D and 3D. The fixture imposes axial compression and extension with
zero lateral strain on a sealed 1 m cell at 273 K. Explicit coupling avoids
the numerical fixed-stress buffer. Each run starts at zero gauge pressure.

With $K_s=50$ MPa, $K_f=1$ MPa and $G=10$ MPa, the two synthetic
$(\phi_0,\alpha)$ pairs $(0.2,0.6)$ and $(10^{-4},3\times10^{-4})$ have
the same $-\alpha M$ of about $-2.885$ MPa. The test compares the pressure
with an independent nonlinear mass root and checks axial total stress and
water mass. As strain shrinks from $10^{-3}$ to $10^{-5}$ in magnitude,
the relative difference from $-\alpha M\epsilon_v$ should fall by a factor
of ten per decade.

The smaller cell porosity reduces initial water mass and pressure loading
by a factor of 2,000 at the same pressure. A finite limiting pressure slope
therefore does not imply finite storage at zero porosity.

## Storage and stiffness on a common curve

For a calibrated isotropic material with finite-density water, use the
[frame measured at the reference porosity](#frame-calibration) for both
initialization and subsequent loading. At fixed plastic history let
$x$ be the pore strain, zero at the initial porosity. For saturated,
isothermal hydrostatic loading,

$$
dx=d\epsilon_v+dp/K_s,\qquad
\frac{d\phi}{dx}=\alpha(\phi)-\phi,\qquad
\alpha(\phi)=1-K_d(\phi)/K_s.
$$

Evaluate $K_d$, $G$ and $\alpha$ at the **storage porosity** even when
only plastic deformation changes the permeability. The output field
`porosity` gives this storage porosity at the element mean equivalent
pressure in both evolving models. For a nodal mass balance, integrate
the occupied pore volume at the simplex corners. With compressible
grains and a pressure gradient, the mean of the corner pore fractions
can differ from the fraction at the mean pressure.

For $G_s/K_s=3/4$, both moduli scale as $(1-\phi/\phi_r)^2$ and the
pore-strain equation is logistic. Otherwise DES tabulates
$\int d\phi/(\alpha-\phi)$ per material using four-point Gauss quadrature
and interpolates its inverse and slope together. The same knots supply
quintic Hermite values for $G$ and $G/K_d-3/4$, which scales as $G^{3/5}$.
The final interval near loss of rigidity uses the analytic curve.
As $\phi$ tends to zero,
$K_d$ and $G$ tend to the grain moduli and $\alpha$ tends to zero.
As $\phi$ approaches $\phi_r$ from below, both moduli vanish and
$\alpha$ tends to one. The solid mechanics equations require positive
stiffness. An accepted state must remain below $\phi_r$.

Recovery subtracts the recovered dilation from $x$. The pre-existing
porous share receives the extra plastic volume
$\delta=(b-\alpha)d\epsilon_v^p$ at fixed pressure and temperature.
For a trial fraction $u$, DES uses $u+\delta$ for opening and
$u\exp(\delta/u)$ for closure to preserve positivity. Both increments
have the same first derivative at zero. Inverting the storage curve gives
the strain increment distributed over the transport substeps.

### Recoverable shear in the finite-density step

Consider a saturated, isothermal, initially porous material with a
calibrated frame. Let $e=\log(V/V_0)$, $D$ be recoverable deviatoric
strain, $Q=D:D$ and $G_\phi=dG/d\phi$. Set $u'(y)=\alpha(u)-u$ with
$u(0)=\phi_0$, and $P(y)=\int_0^y K_d(u(z))\,dz$. For an unstressed
reference at zero gauge pressure the reversible target is

$$
y=e+p/K_s-G_\phi Q/K_s,\quad \phi=u(y),\qquad
\sigma_m=P(y)-p+[G+(1-\phi)G_\phi]Q,\quad s=2GD.
$$

The mean stress and pore volume are coupled. Updating only the shear
modulus can leave residual stress after a closed elastic strain path.
This DES model uses the stationary value in $y$ of the following
potential per reference volume, with $A'=u$ and $x=e+p/K_s$.

$$
\Omega=\int_0^e \exp(t)P(t)\,dt+
\exp(e)\bigl[G(u(y))Q-K_s\{A(y)-A(e)+(x-y)u(y)\}\bigr].
$$

At stationarity, $-\partial_p\Omega=\exp(e)\phi$. At $Q=0$, differentiating
the mean stress with respect to pressure gives $-\alpha$ even at nonzero
pressure. The test in `check_mass.py --cases biot-limit` checks this derivative,
the corresponding pore-volume derivative under axial strain, the change
in both derivatives under shear, and three closed strain and pressure paths.

DES infers $Q$ from the deviatoric stress before and after mechanical
loading, including the normal stress out of the plane in plane strain.
The explicit update solves the scalar equation once at the starting pressure.
Each pseudo-transient (PT) trial evaluates the same drained correction
from the physical start state before computing the force residual. On a
fixed mesh, transport reuses the accepted trial. On a moving mesh it
recomputes the pore increment from the accepted volume change. Only
the accepted increment is distributed over transport substeps.
After transport, PT adds the difference from the trial stress and records
the pressure increment as consumed, including across a restart.
The change in $G_\phi$ due to the pressure update enters the next mechanical
step through the saved pressure increment. The accepted stress uses the
new shear stiffness and four-point Gauss–Lobatto integration of the
volumetric and pressure tangents. This splitting leaves a time-step error
when pressure and shear change together.

For a calibrated mixed host, use $u=U$, $K_s=1/\beta$ and the fitted
shear curve in the same potential. The stored elastic energy describes a
reversible, isothermal path at fixed composition and plastic history.
Changing composition, pore creation and dissipation require separate
balances. A closed reversible path checks the continuous constitutive
law. The split time update can still accumulate discretization error.

## Retention and pressure work

For pre-existing pores with finite-density water, take a single-valued,
isothermal retention law and a gas phase at zero gauge pressure. Following
the [equivalent pressure formulation of Kim, Tchelepi and Juanes (2013)](https://suetri-b.stanford.edu/publications/journal-articles/rigorous-coupling-geomechanics-and-multiphase-flow-strong-capillarity),
use the integral of **total** liquid saturation, including residual water,
for the pressure acting on the skeleton,

$$
\Pi(p)=\int_0^p S(q)\,dq,\qquad
d\Pi=S\,dp,\qquad
-\partial_p\Omega(e,D,\Pi)=J\phi S,\quad J=\exp(e).
$$

Thus the pressure contribution to pore strain is $d\Pi/K_s$. The liquid
equation of state, retention curve and Darcy gradient still use $p$.
For one elastic constituent at zero shear, the normal stress and mass
tangents at fixed plastic history obey

$$
-\frac{\partial\sigma_{zz}}{\partial p}
=\frac{1}{\rho V}\frac{\partial m_w}{\partial\epsilon_{zz}}
=\alpha S,\qquad
\frac{1}{\rho V}\frac{\partial m_w}{\partial p}
=\frac{\phi S}{K_f}+\frac{(\alpha-\phi)S^2}{K_s}
 +\phi\frac{dS}{dp}.
$$

The PT fixed-stress buffer is a separate numerical term. In the saturated
range $\Pi=p$ and the saturated tangents follow directly. Linear storage
continues to use Bishop's $S_e p$ for the mechanical load. Pores created
in intact rock use the local filling rule below.

DES integrates the law at each corner before taking an element mean.
Gardner and Brooks–Corey use elementary primitives, as does van Genuchten
with $n=2$. For other van Genuchten exponents DES expands the
[incomplete beta integral](https://dlmf.nist.gov/8.17) from either end,
with coefficients computed once per material. For a mixed host use the
reference pore fractions $r_i=w_i\phi_{i0}/\Phi_0$. The same weights
give $\Pi=\sum_i r_i\Pi_i$ and $d\Pi/dp=\sum_i r_i S_i$.
This assumes fixed shares of the host pore space for retention. It
keeps the pressure work and water content consistent through a pressure
iteration. Initially intact shares contribute through the filling rule.

The unsaturated tests compare a free-top column with a quadrature-based
reference and perturb pressure and strain independently in a two-material
cell. They cover both sides of air entry and restart under suction.

## Compaction without a calibrated frame

For a pre-existing pore fraction $\phi_0$ with $\alpha_0>\phi_0>0$,
let $x$ denote the pore strain. For saturated isothermal elastic loading,
$dx=d\epsilon_v+dp/K_s$. DES limits the fractional rate of pore closure
to $c=\alpha_0/\phi_0$ per unit strain. The two slopes meet at
$\phi_*=\alpha_0/(1+c)$.

$$
\frac{d\phi}{dx}=\min(\alpha_0-\phi,c\phi),\qquad
\phi(x)=
\begin{cases}
\alpha_0-(\alpha_0-\phi_0)e^{-x} & x\ge x_* ,\\
\phi_* e^{c(x-x_*)} & x<x_* ,
\end{cases}
\quad
x_*=\log\frac{\alpha_0-\phi_0}{\alpha_0-\phi_*}.
$$

Both porosity and its slope are continuous. Unloading follows the same
curve. Removing a recoverable dilation $d$ releases the pore fraction
$\phi(x)-\phi(x-d)$. Like the [MOOSE PorousFlow porosity model](https://mooseframework.inl.gov/docs/site/modules/porous_flow/porosity.html),
this construction preserves positive porosity under compression. The
rate and transition above are DES modeling choices.

In the finite-density law the pore-volume derivative
$\alpha_{\rm eff}=\phi+d\phi/dx$ enters both storage and pressure
loading. For a homogeneous host with finite $K_s$, the bulk modulus is
$K_d=(1-\alpha_{\rm eff})K_s$. As pores close, the solid can still
compress. With incompressible grains DES retains the prescribed bulk
modulus. Linear storage keeps its reference Biot coefficients and is
a small-strain approximation even when the transport geometry evolves.

## Initially intact material

A positive frame measurement also determines the curve when the initial
porosity is zero. After plastic opening, the elastic increment follows
the same curve as a pre-existing pore at that fraction. If only the
intact moduli $K_s,G_s$ are known, the rigidity endpoint is undetermined.
DES uses ordinary spherical DEM in that case, setting $\phi_r=1$ in
the same [frame equations](#frame-calibration). This leaves porosity
unscaled. Estimating a lower rigidity endpoint requires a measurement
at positive porosity. Both moduli evolve. At small pore fraction $u$,

$$
K_d/K_s=1-\left(1+\frac{3K_s}{4G_s}\right)\frac{u}{\phi_r}+O(u^2),\qquad
\alpha=1-K_d/K_s .
$$

For $\phi_r=1$ the initial bulk slope agrees with the spherical Mori–Tanaka estimate.
At $u=0$, $K_d=K_s$, $G=G_s$ and $\alpha=0$, so elastic strain alone
cannot create the first pore. As $u$ approaches $\phi_r$ from below,
both moduli approach zero and $\alpha$ approaches one.
The spherical shape is a test assumption. Thin cracks can have a different
compliance at the same porosity. See [Selvadurai and Suvorov
(2020)](https://doi.org/10.1038/s41598-020-75979-6).

In a fully intact mixture, the drained moduli alone cannot recover the
rigidity scale of the measured phases. Fit the effective shear curve
to the initial slope of the opening law already used for pressure work.
For a common local opening $u$ and constituent volume shares $w_i$,

$$
P(K,G)=1+3K/(4G),\qquad
\alpha'_{\rm open}(0)=\sum_i w_i P(K_i,G_i)/\phi_{r,i},\qquad
\phi_{r,*}=P(K_*,G_*)/\alpha'_{\rm open}(0).
$$

This matches the initial tangent. It preserves a common measured curve
when the same rock has several material labels. For distinct phases it
is a reduced model. The bulk response still uses the actual constituent
couplings. Each phase and the fitted curve must remain in range.
DES evaluates the slope when material weights change.

The following opening and venting rules apply to water in porosity
models 1 and 2. The solver stores the created pore volume per bulk
volume at each simplex corner for the lumped mass calculation. For an initially intact share $w$,
that volume fraction is $wu$. The first plastic dilation opens a pore
according to $du=(b-u)d\epsilon_v^p$. For an open pore, integrate this
law with the compaction limit above using the starting $u$ and $b$
as the reference pair. Starting at this trial $u$, apply
$du=(\alpha(u)-u)\,dy$ along the same DEM curve. Here $dy$ includes
elastic volume strain, the recoverable shear shift, $dp/K_s$ and
$-\alpha_s\,dT$ for volumetric solid expansion $\alpha_s$.
The mass inverse and the accepted corner volumes use the same shift.
The pressure increment applies to filled pores. Trapped water resists
further closure. In a mixed element, only the initially porous constituents
enter the separate $(b-\alpha)d\epsilon_v^p$ correction.

Mechanics uses the element mean of the created corner fractions. For the
initially intact share it averages the liquid pressure over the corners,
with zero gauge pressure at vented corners. This pressure and the
effective pressure of the pre-existing pores can therefore differ.
`check_mass.py --cases pore-cycle` fills initially intact material, freezes
plastic history and checks unloading under both constant and varying
pressure. A PT trial uses projected openings at fixed pressure. Only the
accepted physical step commits the corner volumes and liquid content.
Hydraulic substeps remain explicit with either mechanical integrator.

### Pressure feedback during dilation

During an explicit dilatant shear return DES estimates the local
pressure change with frozen neighbours, coefficients and geometry.
Let $N=d+1$, $g_i=\nabla N_i$ for shape function $N_i$, $A$ the
mobility tensor including relative permeability, and $q$ the starting
Darcy flux. Dividing each incoming mass transfer by the lumped volume
$V/N$ and the local density gives the rate

$$R_i = \sum_{j\ne i} (g_i-g_j)^T q \, \rho_{\rm up}/\rho_i.$$

The donor supplies the density. An empty corner without host water
cannot donate. For equal densities and an intact stencil the sum reduces
to $N g_i^T q$. For storage $S_i$ use the volume-weighted mean of the
host and opening tangents over the incident cells with pore space at
this node. A closed corner contributes no storage even if its other
corners have water.

With $c_i=b-\alpha_i$ and $D_i=N g_i^T A g_i$, a constant plastic
volume strain rate gives the diagonal approximation

$$S_i\,\dot{\delta p_i}+D_i\,\delta p_i
=R_i-c_i\,\dot\epsilon_v^p.$$

For a filled corner, $\delta p_i=f_i(\Delta t R_i-c_i\Delta\epsilon_v^p)$
where $x_i=\Delta t D_i$ and $f_i=(1-\exp(-x_i/S_i))/x_i$. At zero
conductance $f_i=1/S_i$. At first contact with zero storage and positive
conductance $f_i=1/x_i$. A vented corner first needs enough supply to
fill its deficit $(1-s_i)\phi_i$ and the additional opening estimated
by a trial shear return at ambient pressure. Only the remaining supply
can raise its pressure. Prescribed and held pressures have zero increment
in this predictor. Both the predictor and transport identify those nodes
from hydraulic exterior facets at the start of the step. Touching the
boundary at a vertex alone leaves the pressure free.
The mean of $c_i\delta p_i$ shifts the trial stress and adds a nonnegative
volumetric modulus. DES removes the prediction before storing stress.
The pressure correction after transport applies the accepted pressure
increment once. This is a split update. The local prediction can differ
from the accepted pressure, so check coupling error by refining the
mechanical step. A filled pore can still sustain negative pressure.

The drainage condition matters as a pore closes. In a homogeneous
spherical frame with a trapped liquid, $S/\phi$ tends to
$1/K_f+3/(4G_s)$ at zero gauge pressure. The added modulus
$(b-\alpha)^2/S$ can therefore diverge even as $\alpha$ tends to zero.
The plastic dilation of a loaded shear face can be of order $\phi$
and still cause a finite pressure change. DES retains that volume from
the return with the added modulus, before removing the pressure shift
from the stress. Subtracting elastic from total strain afterwards can
lose the entire increment to roundoff.

A vented pore at zero gauge pressure has no such resistance to opening.
The yield shift of a filled pore also retains the specified failure
coefficient $b$ at finite suction. A vanishing elastic Biot coefficient
alone does not imply a dry yield surface. These limits assume the liquid
remains continuous once trapped. DES does not model cavitation here.

In a cell with saturated host pores and vented openings, the pressure
work on plastic volume uses the same load as the yield criterion.
For host and opening coefficients $b_h$ and $b_o$ including their
material weights, the load is $b_h\langle p\rangle +
b_o\langle s p\rangle$, where $s$ measures filling of the new pores
and brackets denote the corner mean. The host can sustain suction
while the vented share contributes zero pressure work.

### First contact during an explicit step

A plastic increment can open a corner partway through a mechanical
step. For a conducting element without host pores, let $r$ denote the
fraction of time **remaining** at first yield. Evaluate the smaller
of the shear and tensile margins on the elastic predictor path

$$\sigma(r)=\sigma_{\rm trial}-r\,\Delta\sigma_{\rm el},\qquad
F(r)=\min(\sigma_{\min}-N_\phi\sigma_{\max}+A_{\rm MC},
          T_{\max}-\sigma_{\max}).$$

Here $N_\phi$, $A_{\rm MC}$ and $T_{\max}$ are the return mapping's
friction factor, cohesion term and tension limit at the start of the
step, including the same pore pressure shift. The increment includes
the applied pressure increment. When $F(1)>0>F(0)$, bracket the zero
in $[0,1]$ and recompute the principal stresses along the path. A
secant gives the crossing directly on one affine face. This follows
the [elastic intersection procedure of Sloan, Abbo and Sheng, §3.1](https://www.newcastle.edu.au/__data/assets/pdf_file/0006/22578/47_a_Refined-explicit-integration-of-elastoplastic-models-with-automatic-error-control.pdf#page=7).
When the step starts on yield, check for elastic unloading before
assuming continuous plastic flow. The margin is concave along the
affine path. If a probe finds increasing margin, use an interior
point to bracket the return to yield closest to the trial stress.
Use $r=1$ when no elastic interval is resolved. PT iterations supply
no physical loading path.

Existing pore space carries flow for the entire step. A closed corner
with no positive plastic volume increment has zero exposure. A newly
opened corner has exposure $r$ under explicit coupling, otherwise
one. Use the smaller endpoint exposure for each signed Darcy transfer
and its stability bound. This preserves pairwise mass and advected
heat balance. Heat conduction is unchanged. For a newly opening
corner the local dilation predictor uses $r\Delta t$ in the supply
and conductance terms. The volume term uses the accepted plastic
increment over the mechanical step.

With Duvaut–Lions relaxation the backward Euler weight is
$w=\Delta t/(\tau+\Delta t)$. First yield sets $r$ on the elastic
path. Relaxation scales the trial plastic volume by $w$. The corner
fills if the available supply covers the initial deficit and this
relaxed volume. On a fixed shear face, let $D$ be the driving stress,
$A$ the mechanical return modulus and $H$ the additional hydraulic
modulus for a unit accepted increment. The accepted multiplier solves

$$\gamma=w(D-H\gamma)/A=\frac{wD}{A+wH}.$$

Thus the weight enters both the numerator and the feedback term.
A prescribed neighbour contributes zero feedback. The
`relaxed-opening` check compares these limits at $\tau/\Delta t=0,1,9$,
including the transition from partial filling to positive pressure.
This is a check of the discrete predictor with frozen neighbours.

For the first explicit transport sample at an empty growing corner,
write $B=b_{\rm open}\Delta\epsilon_v^p/\Delta t$ for the accepted
creation rate and $\bar R_i=rR_i$, $\bar D_i=rD_i$ for step averages.
If $\bar R_i\le B$ the corner admits all incoming water at zero gauge
pressure. Otherwise the linearized density and Darcy diagonal give

$$p_*=(\bar R_i-B)/(\bar D_i+\beta_f B),\qquad
R_* = B(1+\beta_f p_*).$$

The incoming edges share $R_*$ in proportion to their mass rates.
Only the first flux uses this estimate. The finite-density mass inverse
recovers pressure and filling at every stage. Averaging the exposed
time assumes frozen coefficients and spreads the accepted opening over
the transport interval. Refine the mechanical step to check transients
when stresses or neighbouring pressures change rapidly.

## Limits on plastic shear flow

With evolving porosity, DES scales negative dilation angles by
$(1-w)\alpha_{\rm eff}/\alpha_0+w\alpha(u)$, omitting the host term
when $w=1$. This assumes that the contractive part of shear flow
decreases with the compliant pore fraction. At zero porosity shear
can still create space, while further pore collapse is impossible.

Positive shear dilation tapers to zero at the critical state porosity
$\phi_c$. Grains can still carry a load at that state. The dilation limit imposes no endpoint on $K_d$, $G$ or
$\alpha$. In particular, an initially intact solid at the dilation limit
still follows the spherical-void bulk law above at its storage porosity.
The CNS model relates $\tan\psi$ to the remaining pore space
([van den Ende et al., 2020, Eq. 2](https://se.copernicus.org/articles/11/2245/2020/index.html)).
DES uses the pore deficit to scale $\sin\psi$ because a single plane-strain
Mohr–Coulomb shear face gives $d\epsilon_v^p=2\sin\psi\,ds$, where $ds$
is half the difference of the extreme principal plastic strain increments.
This is a reference loading path for both dimensions.

The shear limit leaves tensile opening free. Both contributions enter
the same plastic volume increment.

Set `mat.critical_state_porosity` to a measured fraction between $\phi_0$ and
one. The default zero estimates it per material from the input angle
curve $\psi_{\rm in}(s)$, constant up to `pls0` and linear to `pls1`.
Integrating the positive dilation along the reference path gives

$$
A=\int_0^{s_1}2\max(0,\sin\psi_{\rm in}(s))\,ds,\qquad
\phi_c=\phi_0+(b-\phi_0)(1-e^{-A}),\quad s_1=\text{pls1}.
$$

For example, weakening from 10° to 0° over $0\le s\le0.05$ with $b=1$
gives $\phi_c=0.008667$ for intact rock and $0.127627$ for $\phi_0=0.12$.
For a dilating material the estimate requires $A>0$, $b>\phi_0$ and
$\phi_c<1$. The estimate is a DES calibration assumption. Check it
against drained shear data at the relevant effective stress.

Let $\phi_p$ be the porosity due to plastic strain and recovery alone.
For a positive driving angle $\psi_d$ and current friction angle $\varphi$,

$$
r=\mathrm{clamp}\left(\frac{\phi_c-\max(\phi,\phi_p)}{\phi_c-\phi_0},0,1\right),
\qquad
\sin\psi_{\rm eff}=\min(\sin\varphi,r\sin\psi_d).
$$

For nonnegative weakening angles the initial angle drives shear and the
two input angles determine the automatic capacity. Reaching `pls1`
therefore leaves room for renewed dilation after plastic compaction or
recovery, even when `dilation_angle1=0`. Elastic compression alone cannot
erase the structural history. Friction and cohesion still follow cumulative
plastic strain. Hardening and sign-changing angles retain their strain
dependence. Fixed-porosity runs retain the input angle law.

If a step would open the structure past $\phi_c$, DES repeats the stress
return from the same trial with reduced shear dilation. The accepted
plastic volume also drives the water balance. This limit applies to shear
dilation. Tensile failure and elastic loading can still change pore volume.

## Local filling condition

Assume that gas can escape from newly formed pores at zero gauge pressure
with negligible capillary pressure. At each node let $H$ be the water
mass in its pre-existing pores at zero pressure and $A$ the mass needed
to fill the new space at that pressure. Both use the current substep
deformation and temperature. For available liquid mass $m$ on a patch
with gas access, use the numerical inventory less the pressure buffer
evaluated at the vent. If the inventory is $M$ and the split term is
$L(p-p_0)$, this gives $m=M+Lp_0$. The opening contributes to the
initial fixed-stress tangent only when full. Then apply these conditions.

- If $m<H$, leave the new space empty and solve for the existing water.
- If $H\leq m\leq H+A$ and $A>0$, set $p=0$ and fill the fraction
  $(m-H)/A$.
- If $m>H+A$, solve the finite-density mass equation with the new space full.

When the total capacity vanishes the node stores no water. A prescribed
pressure boundary can supply water and its mass reaction enters the balance.
Darcy transfer is pairwise. A vented donor at zero gauge pressure can
drain in less than a substep. In that case each outgoing transfer uses
the same fraction of the substep, limited by available mass divided by
total outgoing mass rate. The recipient gains exactly the amount removed
from the donor. This adapts the [draining time method](https://www.igpm.rwth-aachen.de/Download/reports/pdf/IGPM313_2.pdf#page=14)
to the lumped water balance. A limited pair transfers the same fraction
of the upstream sensible enthalpy $c_f T\,dm$. Conductive heat uses its
own temperature gradient. The physical heat capacity excludes the volume
of newly created pores from the solid share.
The filling rule acts locally. Existing saturated pores retain their
signed pressure response, and existing retention curves still apply.

Once full at the end of a physical step, a patch keeps the new space
saturated, even in extension, until the created volume vanishes. This
assumes no gas re-entry or cavitation. Gas mass, gas pressure dynamics
and capillary entry into new pores are outside this approximation.

### Isolated openings with a short relaxation time

An open corner can have very little storage after conservative projection.
The plastic transport history is an element average and the water occupies
corner volumes. With a conducting path, the limiting pressure balances net
inflow while the individual fluxes can remain finite. A zero-volume corner
still blocks its incident pairs.

For an isolated fast row DES splits off the **whole incident conducting
simplex**, including opposite pairs that depend on the same P1 gradient.
The other elements advance on their normal clocks. At the common time,
freeze the neighbouring pressures and the deformed geometry. Let $F(p)$
denote net mass inflow including gravity and upstream density, and $M(p)$
the full patch inventory. Find a restoring zero $p_*$ of $F$. For starting
pressure $p_0$ and inventory $M_0$, integrate the secant in mass over $h$,

$$
\tau=\frac{M(p_*)-M_0}{F(p_0)},\qquad
w=\tau(1-\exp(-h/\tau)),\qquad
\Delta m_j=w F_j(p_0)+(h-w) F_j(p_*).
$$

Here $F_j$ is a signed transfer rate. For constant storage and affine
fluxes this is the exact frozen-neighbour integral. At equilibrium keep
the steady transfers. The sum of incoming transfers equals the inventory
change. Compute this change directly to avoid cancellation as $\tau$
vanishes. The zero-storage limit retains the through-flow of a local
[Schur complement](https://arxiv.org/pdf/1712.08479#page=10).
A vented opening can first fill at zero pressure or decompress to zero
and drain. Split the interval at that event. Use the finite-density
inverse for the new pressures, including the neighbours.

The Lie split is first order. The selection tests are numerical heuristics.
The pressure row time must be below $\sqrt{\epsilon_{machine}}$ times
the physical interval. At each open neighbour the estimated exchange
for one fluid bulk modulus over that interval must be at most $0.05^2$
of its water mass. The row estimate only screens candidates. This path
requires an isolated free pressure in initially intact material, no local
plastic increment, explicit mechanics and isothermal multirate transport
without retention, wells, point sources or flux boundaries. Adjacent fast
candidates remain on the ordinary clock. No pressure or permeability
cutoff is applied.

## Explicit limits and parallel work

The absolute row sum of the linearized flux operator bounds the explicit
rate. Use half the storage-to-row ratio as a margin for changing mobility
and capacity. Limit ordinary outgoing mass and natural-face withdrawals to
half the available inventory, leaving a positive mass for the next inverse.
Use the same margin on the heat capacity and its transport row. At the
vented front, the pair limiter above instead leaves 64 machine epsilons of
the donor inventory to cover summation roundoff. The separate bound of
0.05 on log-volume change per substep keeps the constitutive inverse local
(about 5% volume change). This is a heuristic. A failed inverse halves the
substep before any state is committed.

The 256-entry loop cutoff is a conservative scheduling choice. It counts
local nodes or elements. Some kernels use the owned count on each rank.
Small partitions can cost more in thread launches or device transfers than
they save in parallel work. Test this independently of the stability limits
by changing only these cutoffs to 1 and 10,000,000 in `hydraulics.cxx`.
For a square mesh with van Genuchten exponent 1.6, compare the median
compute time over three 60-step runs. With 16 OpenMP threads, forcing
parallel loops at 25 nodes took 0.324 ms per step versus 0.296 ms with
these loops serialized. At 289 nodes the times were 0.449 and 2.015 ms. On one GPU,
offloading the hydraulic loops at 25 nodes took 3.34 ms versus 3.47 ms on
the host, and at 289 nodes 4.06 versus 7.62 ms. These are whole-step
times with just the hydraulic loop placement varied. The crossover depends
on thread count, hardware and material law.

## Moving meshes

With `control.fluid_mass_option = 1` and `control.surface_process_option = 1`,
the step first deforms the skeleton and advances Darcy flow. Surface
diffusion then removes or adds material at the local pressure and temperature.
Only deformation enters the Biot volume increment. Erosion exports the
local mixture. Incoming sediment has its initial porosity and no history of
plastic opening. Surface diffusion conserves bulk volume, not solid mass.
Where the sediment porosity differs from that of the eroded mixture, the
domain exchanges solid for water. In a growing element, multiply the
previous opening fraction by $V_{\rm before}/V_{\rm after}$ to preserve the
volume of existing openings.

Weight erosion by the material in each shrinking element. Let $w_e$ be
its pre-transport solid mass and $f_e=\max(0,1-V_{after}/V_{before})$
its eroded fraction after deformation. For each node, remove a fraction
$\sum_e f_e w_e/\sum_e w_e$ of the carried solid mass. Use $w_e c_{s,e}$
as the weight for heat capacity. These separate normalizations retain
the nodal inventory after remeshing. For freshly lumped data the mass
loss is exactly $\sum_e f_e w_e/(d+1)$. A volume fraction alone would
erode some of the denser rock even if only light sediment moved.

On each node, recompute the water mass from the new material fractions
and pore volumes. Its change $\Delta m$ and the sensible heat change
$T(\Delta C_s+c_f\Delta m)$ enter both the inventory and the surface
exchange. Here $C_s$ is the lumped solid heat capacity and $c_f$ the
specific heat capacity of water. Positive exchange adds material to the
domain. With multiple materials DES uses conservative material remapping.

Remeshing changes the support of a nodal mass. For each simplex, the
part assigned to corner $i$ is where its barycentric coordinate $N_i$
is largest. Its volume is $V/(d+1)$ in $d$ dimensions. Intersect these
regions on the old and new meshes and use the same overlap volumes for
created pore space, occupied volume, water mass and its sensible heat.
The filling fraction follows from the transferred volumes. A pressure
solve on each new patch closes its water balance. Unchanged cells retain
their corner values. Plastic transport porosity uses cell overlap volumes.

The geometric projection transfers the host pore fraction at the
interpolated pressure. Recovering the water mass changes the host strain
by $\Delta x = \overline{\Delta p_{\rm eq}}/K_s -
\alpha_s\overline{\Delta T}$, where the bars denote the mean over the
receiving simplex and $\alpha_s$ is solid volumetric thermal expansion.
In a compressible mixed cell the final pore volume can therefore change
even when remeshing takes no physical time. Check the geometric transfer
at the interpolated state and the water balance at the recovered state.

At a mixed wetting front, a small overlap with vented pores can bring
a pressurized corner to atmospheric pressure. The local reconstruction
`separate_front` can fill that overlap from vented parcels in the same
receiving simplex. It moves the same fraction of their water mass and
sensible heat. If the simplex cannot supply the whole deficit, it keeps
the geometric projection. This is a remapping assumption. No physical
time passes and no pressure gradient drives the redistribution.

Where a reconstructed interface separates originally porous and intact
constituents, use each group's mean inventory within its part of the
overlap. Material fractions describe solid shares, so the reconstruction
first adds each group's pore space to obtain its bulk share. Incoming
material outside the old domain starts with its prescribed initial porosity.

Deposition and remapping encode host porosity against the receiving
material. A fixed host can retain a discrepancy of at most 64 machine
epsilons of bulk volume. An invertible host must reproduce the target to
that precision. A larger unrepresentable discrepancy stops with exit 50.

MMG retains intact cells and vertices across a wet/dry front in an
impermeable constituent, including during quality retries. Cells already
collapsed, flattened or below the size floor remain available for repair.
A node has one pressure and filling state. A new node whose support
overlaps wet and dry regions can become partly filled even without a
Darcy step. Repeated remeshing can broaden that front. Resolve barriers
with several elements and check sensitivity to mesh size and remesh
frequency when interpreting water penetration.

## Measurement and initial porosity

Use `mat.reference_porosity` for the porosity at which the drained bulk
and shear moduli, Biot coefficient and intrinsic permeability were measured.
The initial porosity defaults to this value. If only the initial porosity
is given, it also sets the reference. Both default to zero. Supply one
value for all materials or one value per material.

These two inputs describe the same initial state. The first gives the
properties at the start. The second gives measurements at 10% porosity
and starts at 20%. Both use evolving porosity and Kozeny–Carman permeability.

| Input | At the start | At the measurement |
|---|---|---|
| `ic.porosity_by_mattype` | [0.2] | [0.2] |
| `mat.reference_porosity` | omitted | [0.1] |
| `mat.bulk_modulus` (Pa) | [1.8e7] | [3.2e7] |
| `mat.shear_modulus` (Pa) | [1.35e7] | [2.4e7] |
| `mat.biot_coeff` | [0.64] | [0.36] |
| `mat.hydraulic_perm` (m²) | [1.0125e-13] | [1e-14] |

### Frame calibration

DES calibrates the isotropic frame at input. This assumes spherical
voids, a single solid for each material and comparable pressure
and temperature at both states. The [modified differential effective medium
model](https://doi.org/10.1029/95GL00164) uses $c=\phi/\phi_r$, where
$\phi_r$ is the extrapolated loss of rigidity. This is independent of
`mat.critical_state_porosity`, which limits shear dilation. The conversion
requires positive drained moduli, a positive measurement porosity and
a finite $K_s$ supplied directly or inferred from $K_d/(1-\alpha)$.
An intact measurement alone cannot determine $\phi_r$.

For [spherical pores](https://escholarship.org/content/qt49c0w00v/qt49c0w00v.pdf#page=13),
write $\beta=G/K_d$, $B=3/4$, $x=\log(G_s/G_{ref})$. Solve

$$
\beta_s=B+(\beta_{ref}-B)e^{3x/5},\qquad
1-\alpha_{ref}=e^{-x}\beta_s/\beta_{ref}.
$$

Then $t_{ref}=x/2-\log[(\beta_s+B)/(\beta_{ref}+B)]/6$ gives
$\phi_r=\phi_{ref}/(1-e^{-t_{ref}})$. Require $0\le\phi_0<\phi_r\le1$.
At $t=-\log(1-\phi_0/\phi_r)$, solve for $y=\log(G_s/G)$ using

$$
\beta=B+(\beta_s-B)e^{-3y/5},\qquad
y-2t+\tfrac13\log[(\beta+B)/(\beta_s+B)]=0.
$$

This gives $K_d=G/\beta$ and $\alpha=1-K_d/K_s$ at the start.
For finite-density flow, substitute the current storage porosity for
$\phi_0$ to evaluate both moduli and coupling during deformation. Even
when no reference key is supplied, a positive starting porosity with
$\phi_0<\alpha_0<1$ and positive isotropic moduli provides a calibration.
If that same-state fit gives $\phi_r>1$, DES warns and retains the
reference Biot law. Changing the initial state requires a valid fit.
Incompressible grains and linear storage retain their respective laws.

## Inputs and diagnostics

Use `control.fluid_mass_option=1` with coupled quasistatic hydraulics
for initially intact materials. Set the initial porosity to zero.
Explicit and PT mechanics both support thermal coupling. Existing
retention laws still require isothermal flow. Finite-density heat transfer
requires Darcy heat advection and thermal pressurization. With a
positive measurement porosity DES infers the solid moduli. With an
intact measurement, give the solid bulk and positive shear moduli and
use $K_d=K_s$ and $\alpha=0$. Pore recovery requires
pre-existing porosity. With multiple materials on a moving mesh, DES
enables `mesh.conservative_material_remap` when omitted and rejects an
explicit false setting. These input conditions also apply under MPI.
Each node owner advances its own water inventory. A restart can use a
different partition because the checkpoint stores the original simplex
corner order. See [MPI execution](../../doc/mpi.md#distributed-and-central-work).

The `porosity` field gives the physical pore volume divided by bulk
volume. When DES tracks plastic volume strain, `structural porosity`
gives the pore fraction at fixed elastic strain. Both names keep their
meaning across models. The field `permeability` uses the fraction $\phi_k$
selected by `control.porosity_evolution_option`.

- `0` keeps porosity fixed.
- `1` uses the physical porosity, including elastic and plastic changes.
- `2` uses structural porosity. It integrates $d\phi_k=(b-\phi_k)d\epsilon_v^p$
  with the same compaction limit. Elastic loading changes the pore volume
  and pressure while leaving structural porosity unchanged.

Model 2 always tracks structural porosity. In model 1, shear dilation or
compaction activates that history. Restart preserves it even when both
angles are temporarily zero. If it is needed but absent,
DES warns and seeds it from storage porosity. This preserves water mass
but cannot reconstruct the elastic part of the earlier history.

For `mat.permeability_evolution_option` equal to `1` or `2`, use
$k=k_{\rm ref}F(\phi_k)/F(\phi_{\rm ref})$ with $F(x)=x^3/(1-x)^2$
or $F(x)=x^n$, respectively. `mat.hydraulic_perm` gives $k_{\rm ref}$
in m². A positive evolving permeability requires a positive measurement
porosity below one. DES first evaluates each material at the element's
transport porosity, then takes the harmonic mean weighted by material
fraction. This also applies when the exponents differ. Initially intact
materials retain the positive reference for reopening. With option `0`, permeability
is constant when open. A pore-free element has zero permeability.

For a permeability measured at another porosity $p$, enter
$k_{\rm ref}=k(p)F(\phi_{\rm ref})/F(p)$. Legacy inputs with
`mat.permeability_reference_porosity` keep the original permeability-only
normalization and supply the frame properties at the initial state.
Do not combine the two reference keys.

`created pore saturation` is nodal and is saved as zero when there is no
created space. In elements containing an initially intact constituent,
`pore saturation` and `effective pore saturation` weight the host and
created pores by their current storage volumes at the corners. Both
outputs use zero for a cell with no space. The created volume has zero
residual saturation. Its relative permeability factor is one while
open because the vented model neglects capillary entry resistance.
An empty pore can receive water. The donor inventory limits outflow.
Existing pore constituents retain their own relative permeability laws.
When several frames evolve in one element, the host contribution to
water volume per bulk volume is $\sum_m w_m \phi_m S_m$ for material
volume fractions $w_m$. Evaluate each $\phi_m S_m$ and its derivative at
the trial pressure. Flow uses a common transport porosity to evaluate
each $k_m$ before forming the ratio of the harmonic means of $k_m k_{r,m}$
and $k_m$. A change of measurement point preserves both means when
the same physical permeability curve is supplied.

`Biot coefficient` and `drained bulk modulus` are element
fields. DEM runs also output `drained shear modulus`. Restart
preserves the filling state and corner volumes. Finite-density checkpoints
must match the saved frame law, including its grain moduli and rigidity
endpoint. A checkpoint from a different frame law cannot be continued.
With a retention curve, the saved hydraulic law also identifies the
pressure integral. Earlier finite-density retention checkpoints used a
different strain anchor and must be regenerated.

Multi-material checkpoints record the mixture law and save the pore
strain with pore closure version 2. For an older mixture, DES first
converts the strain at fixed mean pore volume. The new pressure response
can still change the water mass at individual nodes.

When the checkpoint includes water mass, DES uses the same local storage
inversion as conservative remapping to recover each affected node's
pressure or filling fraction. This keeps temperature, geometry and the
hydraulic split buffer fixed. No water moves between nodes. The element
strain reference shifts by $\overline{\Delta\Pi}/K_s$, where $\Pi$ is
the equivalent pore pressure. The pending pressure increment preserves
the pressure already applied to the saved stress.

At a prescribed-pressure boundary the first transport step restores
the imposed pressure and records the reservoir exchange. DES checks the
recovered masses before advancing. Invalid inventories or states that
cannot reproduce the saved nodal masses within a relative tolerance of
$10^{-10}$ still stop the restart. DES also checks the time step against
the new stiffness. Checkpoints using the current mixture law skip this
conversion.

Run these checks on a compute host with an unused output directory for
each executable.

```sh
python3 tests/functional/hydromechanics/check_unsaturated_header.py
for dim in 2 3; do
    OMP_NUM_THREADS=1 python3 tests/functional/hydromechanics/check_mass.py \
        "./dynearthsol${dim}d" "results-${dim}d" --cases biot-limit pore-cycle opening-heat \
        unsaturated unsaturated-flux unsaturated-remap
done
```

`opening-heat` opens an intact specimen with and without an inlet. It then
seals, heats and restarts the filled specimen. For a small temperature
increment at fixed strain, differentiating $\rho\phi$ gives
$dp/dT=(\alpha_f+\chi\alpha_s)/(1/K_f+\chi/K_s)$ with
$\chi=(\alpha-\phi)/\phi$. The test compares both integrators with
this tangent and checks injected heat, temperature and stored mass.

The header test compares the pressure primitives with independent
quadrature. Under suction, `biot-limit` checks both coupling derivatives
before and after pure shear and checks recovery of the initial state
on unloading. The three `unsaturated` cases cover drained settlement,
sealed compression, mixed constituents, flux and remeshing.
`unsaturated-flux` also reconstructs a mixed checkpoint under suction
using the earlier storage law. It checks nodal mass, the pressure applied
to the saved stress, reservoir exchange and a second restart.

The `pore-cycle` test uses a synthetic $K_f=1$ MPa. It checks both
permeability laws, elastic compression and extension after filling, and
dry opening without a water source. In 2D an 8 kPa reservoir supplies
a three-column domain. An impermeable middle column must keep the
interior dry. The connected case must admit water and conserve the
total inventory during subsequent sealed compaction. A drained cell
with $\phi_0=0.02$ and $\alpha_0=0.6$ checks the compaction curve and
elastic unloading. After 8% drained compression a further sealed
compression of 0.001 with $K_s=50$ MPa tests the pressure and axial
stress against the independently integrated equations in
[mass_reference.py](mass_reference.py). A separate cell checks shear at $-5^\circ$ before opening and after filling
at 8 kPa. The latter checks mass and pressure under time-step refinement.

The moving-mesh test also uses $K_f=2.2$ GPa in a homogeneous solid.
It seals the inlet before remeshing. At each rebuild it compares the
water mass and both pore volumes at the same physical time, then checks
that continuation from the first rebuilt mesh reproduces the saved fields.
A separate 3D PT run uses $K_f=1$ MPa with heat transport enabled and
a uniform initial temperature of 273 K. It checks liquid mass separately
at fixed time, mass including the splitting buffer between mechanical
steps, and solid heat capacity and sensible heat through each rebuild.
The mixed-material test checks water beyond the support of the barrier.
