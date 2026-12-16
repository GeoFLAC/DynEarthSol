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
Adding the fluid term again would count it twice. For a saturated elastic
increment the pressure part of the total stress is $-\alpha p\mathbf I$.
Its coupling must match the elastic derivative of pore volume. In a mixed
cell, assemble both from the same constituent volumes, including zero
contribution from an intact solid. For created pores the stress correction
uses the change in the full pressure load, including changes in the Biot
coefficient.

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

## Compaction at small pore volume

For a pre-existing pore fraction $\phi_0$ with $\alpha_0>\phi_0>0$,
let $x$ denote the pore strain. For isothermal elastic loading,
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

For the first constitutive test, use the Mori–Tanaka estimate for spherical
voids in an isotropic solid with grain moduli $K_s,G_s$. With $u$ the
current pore fraction of that constituent,

$$
K_d(u)=K_s\frac{1-u}{1+3K_s u/(4G_s)},\qquad
\alpha(u)=1-K_d(u)/K_s.
$$

This updates the drained bulk modulus and scalar pressure coupling together.
The shear modulus stays fixed. At $u=0$ the intact solid has $K_d=K_s$ and
$\alpha=0$, so purely elastic strain cannot create the first pore.
The spherical shape is a test assumption. Thin cracks can have a different
compliance at the same porosity. See [Selvadurai and Suvorov
(2020)](https://doi.org/10.1038/s41598-020-75979-6).

The solver stores the created pore volume per bulk volume at each simplex
corner for the lumped mass calculation. For an initially intact share $w$,
that volume fraction is $wu$. The first plastic dilation opens a pore
according to $du=(b-u)d\epsilon_v^p$. For an open pore, integrate this
law with the compaction limit above using the starting $u$ and $b$
as the reference pair. Use the trial $u$ and its Mori–Tanaka coefficient
as the reference pair for $du=(\alpha-u)(d\epsilon_v^e+dp/K_s)$.
The pressure increment applies to filled pores. Trapped water resists
further closure. In a mixed element, only the initially porous constituents
enter the separate $(b-\alpha_0)d\epsilon_v^p$ correction. The element
uses harmonic bulk stiffness and volume-weighted coupling.

## Limits on plastic shear flow

With evolving porosity, DES scales negative dilation angles by
$(1-w)\alpha_{\rm eff}/\alpha_0+w\alpha(u)$, omitting the host term
when $w=1$. This assumes that the contractive part of shear flow
decreases with the compliant pore fraction. At zero porosity shear
can still create space, while further pore collapse is impossible.

Positive shear dilation tapers to zero at a critical porosity $\phi_c$.
This is the critical state of shear flow. Grains can still carry a load at
that state. The dilation limit imposes no endpoint on $K_d$, $G$ or
$\alpha$. In particular, an initially intact solid at the dilation limit
still follows the spherical-void bulk law above at its storage porosity.
The CNS model relates $\tan\psi$ to the remaining pore space
([van den Ende et al., 2020, Eq. 2](https://se.copernicus.org/articles/11/2245/2020/index.html)).
DES uses the pore deficit to scale $\sin\psi$ because a single plane-strain
Mohr–Coulomb shear face gives $d\epsilon_v^p=2\sin\psi\,ds$, where $ds$
is half the difference of the extreme principal plastic strain increments.
This is a reference loading path for both dimensions.

Set `mat.critical_porosity` to a measured fraction between $\phi_0$ and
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
deformation. For available mass $m$ on a patch with gas access,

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
to the lumped water balance.
The filling rule acts locally. Existing saturated pores retain their
signed pressure response, and existing retention curves still apply.

Once full at the end of a physical step, a patch keeps the new space
saturated, even in extension, until the created volume vanishes. This
assumes no gas re-entry or cavitation. Gas mass, gas pressure dynamics
and capillary entry into new pores are outside this approximation.

## Moving meshes

Remeshing changes the support of a nodal mass. For each simplex, the
part assigned to corner $i$ is where its barycentric coordinate $N_i$
is largest. Its volume is $V/(d+1)$ in $d$ dimensions. Intersect these
regions on the old and new meshes and use the same overlap volumes for
created pore space, occupied volume, water mass and its sensible heat.
The filling fraction follows from the transferred volumes. A pressure
solve on each new patch closes its water balance. Unchanged cells retain
their corner values. Plastic transport porosity uses cell overlap volumes.

Where a reconstructed interface separates originally porous and intact
constituents, use each group's mean inventory within its part of the
overlap. Material fractions describe solid shares, so the reconstruction
first adds each group's pore space to obtain its bulk share. Incoming
material outside the old domain starts with its prescribed initial porosity.

A node has one pressure and filling state. A new node whose support
overlaps wet and dry regions can become partly filled even without a
Darcy step. Repeated remeshing can broaden that front. Resolve barriers
with several elements and check sensitivity to mesh size and remesh
frequency when interpreting water penetration.

## Inputs and diagnostics

Use `control.fluid_mass_option=1` with coupled quasistatic hydraulics,
`control.has_PT=false`, and isothermal conditions for
initially intact materials. Set their initial porosity to zero, give the
solid bulk and positive shear moduli, and use $K_d=K_s$ and $\alpha=0$
if supplying grain modulus or Biot coefficient. Pore recovery requires
pre-existing porosity. With multiple materials on a moving mesh, DES
enables `mesh.conservative_material_remap` when omitted and rejects an
explicit false setting. These input conditions also apply under MPI.
Each node owner advances its own water inventory. A restart can use a
different partition because the checkpoint stores the original simplex
corner order. See [MPI execution](../../doc/mpi.md#distributed-and-central-work).

`control.porosity_evolution_option` selects the geometry $\phi_k$ used
for permeability and the `porosity` output.

- `0` keeps porosity fixed.
- `1` uses the physical porosity, including elastic and plastic changes.
- `2` integrates $d\phi_k=(b-\phi_k)d\epsilon_v^p$ with the same
  compaction limit. Elastic loading still changes `storage porosity`
  and pressure. The transport geometry stays fixed during elastic loading.

Option 2 stores $\phi_p$ as `porosity`. In option 1, shear dilation or
compaction adds a `structural porosity` checkpoint field. Restart preserves
it even when both angles are temporarily zero. If it is needed but absent,
DES warns and seeds it from storage porosity. This preserves water mass
but cannot reconstruct the elastic part of the earlier history.

For `mat.permeability_evolution_option` equal to `1` or `2`, use
$k=k_{\rm ref}F(\phi_k)/F(\phi_{\rm ref})$ with $F(x)=x^3/(1-x)^2$
or $F(x)=x^n$, respectively. `mat.hydraulic_perm` gives $k_{\rm ref}$
in m². `mat.permeability_reference_porosity` defaults to the initial
porosity. Supply a positive value below one when the initial porosity is
zero and $k_{\rm ref}>0$. With permeability option `0`, permeability
is constant when open. A pore-free element has zero permeability.

`created pore saturation` is nodal and is saved as zero when there is no
created space. In elements containing an initially intact constituent,
`pore saturation` and `effective pore saturation` weight the host and
created pores by their current storage volumes at the corners. Both
outputs use zero for a cell with no space. The created volume has zero
residual saturation. Its relative permeability factor is one while
open because the vented model neglects capillary entry resistance.
An empty pore can receive water. The donor inventory limits outflow.
Existing pore constituents retain their own relative permeability laws.

`Biot coefficient` and `drained bulk modulus` are element
fields. Restart preserves the filling state and corner volumes.
Checkpoints store a pore closure version with the strain. For a checkpoint
without this version, DES converts the strain at fixed pore volume and
checks saved nodal water masses when available. If the conversion would
change them beyond a relative tolerance of $10^{-10}$, restart stops.

Run both checks on a compute host with an unused output directory for
each executable.

```sh
for dim in 2 3; do
    OMP_NUM_THREADS=1 python3 tests/functional/hydromechanics/check_mass.py \
        "./dynearthsol${dim}d" "results-${dim}d" --cases biot-limit pore-cycle
done
```

The `pore-cycle` test uses a synthetic $K_f=1$ MPa. It checks both
permeability laws, elastic compression and extension after filling, and
dry opening without a water source. In 2D an 8 kPa reservoir supplies
a three-column domain. An impermeable middle column must keep the
interior dry. The connected case must admit water and conserve the
total inventory during subsequent sealed compaction. A drained cell
with $\phi_0=0.02$ and $\alpha_0=0.6$ checks the compaction curve and
elastic unloading. A further sealed compression of 0.001 in the
exponential regime with $K_s=50$ MPa must produce 19,375 Pa. A
separate cell checks shear at $-5^\circ$ before opening and after filling
at 8 kPa. The latter checks mass and pressure under time-step refinement.

The moving-mesh test also uses $K_f=2.2$ GPa in a homogeneous solid.
It seals the inlet before remeshing. At each rebuild it compares the
water mass and both pore volumes at the same physical time, then checks
that continuation from the first rebuilt mesh reproduces the saved fields.
The mixed-material test checks water beyond the support of the barrier.
