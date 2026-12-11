# Material anisotropy in mechanics and transport

Elastic stiffness, Maxwell viscosity and the TI forms of Darcy and Fourier
transport use the same fixed symmetry axis within each material. Specify one
Cartesian XYZ triplet for all materials or concatenate one triplet per
material in material ID order. The default is vertical. In 2D all axes lie
in the x–z plane. Plane strain retains yy stress with zero out-of-plane strain.

```ini
[control]
is_using_mixed_stress = no
[mat]
rheology_type = maxwell
ti_axis = [0, 0, 1]
ti_stiffness = [160e9, 200e9, 60e9, 75e9, 70e9]
ti_viscosity_ratios = [0.25, 0.5, 2]
permeability_tensor = [1, 0.1]
thermal_conductivity_tensor = [1, 0.5]
```

The five stiffness values are Love's A, C, L, N and F, corresponding to
C11, C33, C44, C66 and C13 in Pa. Supply one quintuple per material.
Mixed elements use the marker fractions to average the stiffness tensors in
model coordinates. To use the same stiffness for an elastic run, select
`rheology_type = elastic` and omit the viscosity ratios. The fixed-axis path
uses explicit mechanics on a non-MPI CPU executable with global velocity
scaling off. Set `is_plane_strain = yes` in 2D. Saturated flow with mechanical
TI requires strain-coupled Biot feedback. If TI stiffness is supplied, its
hydrostatic bulk modulus supplies the drained modulus in the scalar Biot law.
TI rheology with hydraulics and tensor permeability both require fully
saturated pores (`pore_saturation_option = [0]`).

Enter one triplet of viscosity ratios for all materials or one triplet per
material. The ratios multiply the scalar Maxwell viscosity. The three modes are shear
containing the axis (xz and yz in the material frame), in-plane deviatoric
deformation (xy shear and xx–yy extension), and isochoric axial extension.
The viscosities have units of Pa·s. The two-viscosity weak-plane model is
recovered when only the first ratio differs from one.
The shared-axis and shared-ratio form uses the scalar mixture viscosity. With
material-specific axes or ratios, the anisotropic dashpots use a marker-weighted
arithmetic average of the rotated fluidities. A common scale factor applies
the scalar viscosity limits to their harmonic mixture without changing their
relative weights.

With stiffness `C` and dashpot fluidity `M`, the local Maxwell relation
is `strain_rate = inverse(C) : stress_rate + M : dev(stress)` in the material
frame. The dashpot is evaluated at midpoint stress. The axial dashpot
couples axial and mean stress through the normal stiffness block. The
time-step estimate uses a stiffness upper bound and the smallest mode
viscosity. A prescribed fixed time step uses the usual solver override.

Each transport tensor scales the corresponding scalar material property.
Darcy mobility is intrinsic permeability in m² divided by fluid viscosity in
Pa·s. Fourier conductivity is in W/(m·K). A two-entry tensor gives the factors
in the plane perpendicular to `ti_axis` and along the axis, in that order.
For general orientations or symmetries, give six Cartesian components in
the order xx, yy, zz, xy, xz, yz. Both shapes are dimensionless and must be
positive definite in the model dimensions. Omitted shapes use unit factors.
The shared transport keys accept one shape for all materials. A shared TI
pair uses each material's axis. To specify distinct shapes, use
`permeability_tensor_by_material` or `thermal_conductivity_tensor_by_material`
with a flat list of either two factors per material or six per material.
Choose either the shared or the material-specific key for each transport law.
Material-specific transport shapes use a CPU build.

```ini
[mat]
num_materials = 2
rheology_type = maxwell
ti_axis = [0, 0, 1, 1, 0, 0]
ti_stiffness = [16e6, 20e6, 6e6, 7.5e6, 7e6, 30e6, 35e6, 10e6, 12e6, 9e6]
ti_viscosity_ratios = [0.25, 0.5, 2, 1, 0.5, 1.5]
hydraulic_perm = [1e-14, 1e-15]
permeability_tensor_by_material = [1, 3, 1, 0.1]
therm_cond = [3, 2]
thermal_conductivity_tensor_by_material = [3, 1, 2, 1]
```

Mixed elements use the marker-weighted arithmetic mean of the thermal
conductivity tensors and the harmonic mean of the permeability tensors in
model coordinates. The latter averages inverse permeability before
inverting the result and retains zero permeability if any contributing
material is impermeable. The element's fluid viscosity scales this
permeability in the Darcy mobility.

The pressure and temperature operators use the same tensor form in the
diffusion residual and its explicit stability bound. Prescribed outward
Darcy flux and insulated thermal faces retain their respective normal-flux
conditions.

The residual-assembly material tests apply normal and tilted-axis shear
strains and check stress relaxation in all three modes against the discrete
midpoint solution. The directional transport checks verify an off-diagonal
flux, heat and fluid conservation, and transient decay against two exact
modes. Run the latter on a built executable with
`python tests/functional/hydromechanics/check_anisotropic_transport.py ./dynearthsol2d OUTPUT --dimension 2`.

The TI viscosity modes follow the symmetry discussed by
[Becker and Kawakatsu (2011)](https://doi.org/10.1029/2011GL048584).
[Király et al. (2020)](https://doi.org/10.1029/2020GC009159) describe
fluidity in a formulation with evolving olivine texture.
