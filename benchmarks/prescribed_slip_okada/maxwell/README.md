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
within 30 km horizontally of the fault center. It samples the free surface and depths of
20 and 30 km, outside the fault band. The relative L2 norm is divided by the
norm of the PyLith increment. The maximum absolute vector difference is in
metres.

For 250 m near the fault, use a separate copy of the inputs. Set `mesh.resolution = 250`,
`mesh.largest_size = 80000`, and `control.PT_max_iter = 24000` in the DES
input and pass `-setnumber h 250` to Gmsh.

At 10⁸ s, the two programs give the following differences in displacement
increment.

| Near-fault resolution | Profile | Relative L2 | Maximum vector difference |
|---|---|---:|---:|
| 500 m | Surface | 76.3% | 12.0 mm |
| 500 m | 20 km depth | 48.2% | 11.6 mm |
| 500 m | 30 km depth | 68.0% | 10.2 mm |
| 250 m | Surface | 81.1% | 13.4 mm |
| 250 m | 20 km depth | 59.3% | 12.9 mm |
| 250 m | 30 km depth | 95.1% | 13.1 mm |

The surface increment reaches 22.6 mm in the 250 m PyLith run. These results
quantify an open discrepancy in the spatial relaxation response.

The PyLith material setup follows the
[PyLith Maxwell example](https://pylith.readthedocs.io/en/v4.1.3/user/examples/reverse-2d/step07-twofaults-maxwell.html).
