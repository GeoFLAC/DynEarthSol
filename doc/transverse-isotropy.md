# Material anisotropy in mechanics and transport

Elastic stiffness, Maxwell viscosity, Darcy permeability and Fourier
conductivity can be transversely isotropic (TI) about a symmetry axis.
Each material has its own axis. Specify one Cartesian XYZ triplet for all
materials or one triplet per material in material ID order. The input reader
normalizes each axis. The default is vertical. In 2D every axis lies in the
x–z plane.

The axis is fixed in model coordinates. The Jaumann rate rotates the stress
with the material spin, but the axis keeps its direction in space when
layers fold or blocks rotate. This suits a stiffness taken from a seismic
model and deformation with small rotations.

```ini
[control]
is_using_mixed_stress = no
[mat]
rheology_type = maxwell
ti_axis = [0, 0, 1]
ti_stiffness = [160e9, 200e9, 60e9, 75e9, 70e9]
ti_viscosity_ratios = [0.25, 0.5, 2]
ti_permeability_ratios = [1, 0.1]
ti_conductivity_ratios = [1, 0.5]
```

Every anisotropy key takes one group of values for all materials or one group
per material in material ID order.

## Elasticity

The five stiffness values are Love's A, C, L, N and F, that is C11, C33,
C44, C66 and C13 in Pa, in the frame with direction 3 along the axis. They
must give positive elastic energy: A > N > 0, L > 0 and F² < C(A − N). The
TI stiffness also sets `bulk_modulus` and `shear_modulus` to its Reuss
averages, so the input must omit those two keys. The Reuss bulk modulus,
((A − N)C − F²)/((A − N) + C − 2F), is exact under hydrostatic stress. Mass
scaling and other scalar estimates use these moduli. The stress update uses
the full tensor.

The isotropic limit is A = C = λ + 2μ, L = N = μ and F = λ. To use the same
stiffness in an elastic run, select `rheology_type = elastic` and omit the
viscosity ratios.

## Maxwell viscosity

The three viscosity ratios multiply the scalar Maxwell viscosity, which has
units of Pa·s. They set the three isochoric modes of a TI dashpot:

1. shear containing the axis (xz and yz in the material frame)
2. deviatoric deformation in the plane (xy shear and xx − yy extension)
3. extension along the axis at constant volume

Ratios [1, 1, 1] give the scalar Maxwell law. The two-viscosity weak-plane
model has only the first ratio different from one. With stiffness `C` and
dashpot fluidity `M`, the material law is
`strain_rate = inverse(C) : stress_rate + M : dev(stress)`. The dashpot is
evaluated at the midpoint stress. The axial mode couples the axial and mean
stresses through the normal block of the stiffness. The time-step estimate
uses a row-sum bound of the stiffness and the smallest mode viscosity of the
materials in each element.

With `control.has_shear_heating`, the viscous work density is
`dt s_mid : (M : s_mid)`, where `s_mid` is the midpoint deviatoric stress
and `M` is the same element fluidity used by the Maxwell update.
The existing heat balance deposits this work on the next physical step.

## Transport

Each transport law multiplies its scalar property by a dimensionless,
symmetric, positive-definite tensor. Darcy mobility is the intrinsic
permeability `hydraulic_perm` in m² divided by the fluid viscosity in Pa·s.
Fourier conductivity `therm_cond` is in W/(m·K). Give either of these:

- `ti_permeability_ratios` or `ti_conductivity_ratios`: the multipliers in
  the plane perpendicular to `ti_axis` and along it, in that order.
- `permeability_factor_tensor` or `conductivity_factor_tensor`: six
  multipliers in model coordinates [xx, yy, zz, xy, xz, yz], for any
  orientation or symmetry. A 2D model uses the x–z components.

A law without either key stays isotropic. The pressure and temperature
operators use the same tensor in the diffusion residual and in its explicit
stability bound. A prescribed outward Darcy flux and an insulated thermal
face keep their normal-flux conditions.

```ini
[mat]
num_materials = 2
rheology_type = maxwell
ti_axis = [0, 0, 1, 1, 0, 0]
ti_stiffness = [16e6, 20e6, 6e6, 7.5e6, 7e6, 30e6, 35e6, 10e6, 12e6, 9e6]
ti_viscosity_ratios = [0.25, 0.5, 2, 1, 0.5, 1.5]
hydraulic_perm = [1e-14, 1e-15]
ti_permeability_ratios = [1, 3, 1, 0.1]
therm_cond = [3, 2]
ti_conductivity_ratios = [3, 1, 2, 1]
```

## Elements with several materials

An element with markers of several materials mixes their tensors in model
coordinates by marker fraction:

- stiffness: arithmetic (Voigt) mean
- Maxwell fluidity: arithmetic mean. A common factor applies the scalar
  viscosity limits to the harmonic mixture of the material viscosities.
- thermal conductivity: arithmetic mean
- permeability: harmonic mean in every direction. The mean averages the
  inverse tensors and inverts the result, so an impermeable material keeps
  the element impermeable. The element's fluid viscosity scales the result.

The harmonic permeability follows the scalar rule. It is a known limit for
an element that holds two layers. Flow along the layers adds in parallel and
only flow across them adds in series. The element therefore underestimates
the permeability along the layers.

An element whose materials share one axis stays TI about that axis; the axes
n and −n are the same axis. Its stress update is closed form in the axis
frame, where the arithmetic mean of the fluidities is a harmonic mean of each
mode viscosity. Only an element that mixes materials with different axes
couples the modes and solves the 6 × 6 Kelvin system.

## Hydraulic coupling

Saturated flow with TI stiffness uses the scalar Biot law with α = 1. That
law is exact only for incompressible grains. For an anisotropic skeleton
with compressible grains, the Biot coefficient is the tensor
α_ij = δ_ij − C_ijkk/(3 K_s) (Cheng, 1997), and the axial and in-plane
couplings differ. The input therefore rejects `bulk_modulus_s` and
`biot_coeff` other than 1 for porous materials with TI stiffness. TI
viscosity with isotropic stiffness keeps the general scalar Biot law.

## Limits

TI rheology (`ti_stiffness` or `ti_viscosity_ratios`) requires:

- a non-MPI CPU executable
- elastic or Maxwell rheology; TI viscosity requires Maxwell
- explicit mechanics: no `has_PT` or global velocity scaling
- `is_using_mixed_stress = no`
- `is_plane_strain = yes` in 2D
- finite positive viscosity limits for Maxwell
- strain-coupled Biot feedback (`has_poroelastic_pressure_feedback = yes`)
  with hydraulics
- with TI stiffness and hydraulics, incompressible grains (`biot_coeff = 1`,
  no `bulk_modulus_s`)
- isotropic elastic stiffness for thermal pressurization
- fully saturated pores (`pore_saturation_option = [0]`)

Transport tensors run in every build. Permeability tensors also require
fully saturated pores. A GPU build accepts only one tensor shared by all
materials. Other limits are the fixed axis and the harmonic permeability
of mixed elements.

## Checks

The residual-assembly material tests apply normal and tilted-axis strains.
They check stress relaxation in all three modes against the discrete
midpoint solution, and that the closed-form update and the 6 × 6 solve give
the same stresses in an element whose materials share one axis. The
directional transport checks verify an off-diagonal flux, heat and fluid
conservation, and the transient decay of two exact modes. Run the latter on a
built executable with
`python tests/functional/hydromechanics/check_anisotropic_transport.py ./dynearthsol2d OUTPUT --dimension 2`.

## References

- Becker, T. W., and H. Kawakatsu (2011), [On the role of anisotropic viscosity for plate-scale flow](https://doi.org/10.1029/2011GL048584), *GRL*, 38(17). The TI viscosity modes follow their symmetry.
- Cheng, A. H.-D. (1997), [Material coefficients of anisotropic poroelasticity](https://doi.org/10.1016/S0148-9062(96)00055-1), *Int. J. Rock Mech. Min. Sci.*, 34(2), 199–205.
- Király, Á., C. P. Conrad and L. N. Hansen (2020), [Evolving viscous anisotropy in the upper mantle and its geodynamic implications](https://doi.org/10.1029/2020GC009159), *G-Cubed*, 21, e2020GC009159. They describe fluidity in a formulation with evolving olivine texture.
- Love, A. E. H. (1927), *A Treatise on the Mathematical Theory of Elasticity*, 4th ed., Cambridge University Press.
- Mehrabadi, M. M., and S. C. Cowin (1990), [Eigentensors of linear anisotropic elastic materials](https://doi.org/10.1093/qjmam/43.1.15), *Q. J. Mech. Appl. Math.*, 43(1), 15–41.
- Mouhat, F., and F.-X. Coudert (2014), [Necessary and sufficient elastic stability conditions in various crystal systems](https://doi.org/10.1103/PhysRevB.90.224104), *Phys. Rev. B*, 90, 224104.
- Reuss, A. (1929), [Berechnung der Fließgrenze von Mischkristallen auf Grund der Plastizitätsbedingung für Einkristalle](https://doi.org/10.1002/zamm.19290090104), *Z. Angew. Math. Mech.*, 9, 49–58.
