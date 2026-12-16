# Water storage as pores open and close

The sealed-cell test below exercises the existing finite-density solver.
The extension to zero pore volume is a proposal. The current solver requires
positive initial porosity in every material when porosity evolves.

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
physical change in $V$. A moving mesh accounts for each change once.

## Saturated small-strain limit

Take tension-positive volumetric strain, positive pressure in compression
(Pa), constant temperature and locally constant coefficients. The drained,
grain and fluid bulk moduli are $K_d,K_s,K_f$ (Pa).
For an open, saturated material the proposed incremental pore volume is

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
contribution from an intact solid. A change in coupling requires updating
the full pressure load and checking reversible work.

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

## Proposed extension and remaining tests

- **Intact solid.** When $K_d=K_s$, $\alpha=0$. Elastic loading alone
  cannot nucleate pores in that limit. Plastic dilation or damage can create
  the first volume. A closed crack may retain compliance. A constitutive
  law must specify how stiffness and coupling recover together. The
  [dependence on pore shape](https://doi.org/10.1038/s41598-020-75979-6)
  rules out inferring a unique stiffness from a permeability reference.
- **Filling and drainage.** With $V_p>0$, partial saturation contributes
  $\rho V_p\,dS$ to the mass increment. Retain each material's retention
  law and relative permeability. A zero-capillary-pressure filling interval
  requires local gas access and a rule for loss of that access. Existing
  retention curves give $S=1$ at zero gauge pressure. Test that a sealed
  saturated cell in extension keeps its negative gauge pressure when a
  disconnected material becomes permeable. Cavitation would require an
  absolute-pressure criterion. See [Brantut (2020)](https://www.normalesup.org/~brantut/files/Brantut_EPSL_2020.pdf).
- **Permeability.** Use $k=k_{\rm ref}F(\phi_k)/F(\phi_{\rm ref})$
  for evolving permeability, with $F(x)=x^3/(1-x)^2$ or $x^n$.
  A positive initial porosity can supply the default reference. Starting
  from zero with positive reference permeability needs a positive reference
  porosity. A plastic-only transport history $\phi_k$ can stay fixed during
  an elastic cycle while physical storage and pressure respond.
- **Closure.** Test opening without supply, subsequent inflow, sealed
  compression, drainage, closure and reopening. Trapped water must resist
  closure until it can escape. Verify mass and work across mixed materials,
  restart and remeshing. Water carried in by newly added basal material
  belongs to the geometric inlet budget.
