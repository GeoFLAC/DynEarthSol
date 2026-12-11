# Postseismic relaxation after a buried thrust

This case compares plane-strain DES with PyLith 4.1.3 using a split-node fault.
A 10 km segment centered 10 km below the free surface dips 45° and slips 1 m
at time zero. The 18 km thick elastic cover and the Maxwell substrate have
the same instantaneous moduli (30 GPa shear and 50 GPa bulk). The substrate
viscosity is 3 × 10¹⁸ Pa s, giving a Maxwell time of 10⁸ s. DES approximates
the elastic cover with a viscosity of 3 × 10²⁴ Pa s. Gravity is off and the
sides and bottom are fixed. Both calculations advance by 2 × 10⁶ s per step.

With the 2D DES executable built, run this directory's inputs with Gmsh,
PyLith, and Python with NumPy, SciPy, and h5py.

~~~bash
OMP_NUM_THREADS=4 ../../../dynearthsol2d maxwell.cfg
gmsh plane-strain.geo -2 -format msh4 -setnumber h 500 -o plane-strain.msh
mkdir -p output
pylith plane-strain.cfg
python3 compare.py maxwell output/plane-strain-domain.h5
~~~

`compare.py` compares the change since 2 × 10⁶ s, on common 250 m stations
within 30 km horizontally of the fault center. It samples the free surface
and depths of 20 and 30 km, outside the fault band. Save frames at 2 × 10⁶,
2 × 10⁷, 5 × 10⁷ and 10⁸ s when changing the time step or output cadence.
The relative L2 norm is divided by the norm of the PyLith increment. The
maximum absolute vector difference is in metres.

For 250 m near the fault, use a separate copy of the inputs. Set `mesh.resolution = 250`,
`mesh.largest_size = 80000`, and `control.PT_max_iter = 24000` in the DES
input and pass `-setnumber h 250` to Gmsh.

The PyLith material setup follows the
[PyLith Maxwell example](https://pylith.readthedocs.io/en/v4.1.3/user/examples/reverse-2d/step07-twofaults-maxwell.html).
The displacement basis is linear on each triangle. The total and viscous
strain history fields use elementwise constant bases to match the resulting
strain field.

## Homogeneous half-space reference

For a uniform Maxwell material, remove the material-layer settings under
`[ic]`, set one material, and set both viscosity bounds to `3e18` Pa s. The
bounds fix the viscosity throughout the box. Use a fresh output directory.

~~~bash
mkdir homogeneous
sed -E '/^(mattype_option|num_mattype_layers|layer_mattypes|mattype_layer_depths|visc_)/d;
        s/^num_materials = .*/num_materials = 1/;
        s/^((min|max)_viscosity) = .*/\1 = 3e18/' maxwell.cfg > homogeneous/maxwell.cfg
(cd homogeneous && OMP_NUM_THREADS=4 ../../../../dynearthsol2d maxwell.cfg)
python3 compare.py --halfspace homogeneous/maxwell
~~~

This mode also needs [okada4py](https://github.com/jolivetr/okada4py). An
optional PyLith HDF5 argument compares a uniform PyLith run against the same
reference. Use the Maxwell material settings for both regions, keeping their
distinct material labels. The reference applies the linear viscoelastic correspondence of
[Piombo et al. (2007)](https://doi.org/10.1111/j.1365-246X.2007.03283.x),
eqs. 8–17, to the elastic DC3D fields at mid-strike of rectangles 20,000 and
40,000 km long. Extrapolating in inverse length cancels the leading finite-strike
contribution at depth. The exact plane-strain surface displacement is independent
of the elastic moduli. Its postseismic increment is zero, so the script reports
an absolute error there.
[Singh and Rani (1993), eqs. 2–4](https://doi.org/10.4294/jpe1952.41.87)

Move the fixed walls farther away to check the half-space approximation. To
double the DES box while keeping the same physical refinement region, set
`mesh.xlength = 6000e3`, `mesh.zlength = 3000e3`,
`mesh.refined_zonex = [0.495, 0.505]`, `mesh.refined_zonez = [0.0, 0.01]`,
and `slip_source.patch_center = [3000e3, -10e3]`. Double `half_box` and `depth`
in the PyLith geometry for the same box.

Check spatial refinement and PT convergence independently. In DES, use
`control.PT_relative_tolerance = 1e-8` and `control.PT_max_iter = 40000` to
check sensitivity to the force residual. In PyLith, `Field[2].DistMin = 38e3`
extends the fine mesh over the profile at 30 km depth.
