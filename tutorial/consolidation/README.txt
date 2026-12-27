DES3D tutorial: consolidation, a first groundwater model
=========================================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/consolidation

consolidation.cfg       a 10 m saturated column loaded at its top, drained through it
check_consolidation.py  reads the configuration, computes Terzaghi's solution and
                        compares; plots pressure profiles and the degree of consolidation

From a DynEarthSol checkout built with "make ndims=2", extract this bundle
into a new directory inside the checkout, then:

    ../dynearthsol2d consolidation.cfg
    python3 check_consolidation.py consolidation.cfg --source ..

The bundled input uses one number per water property. Its consolidation
coefficient is 0.0239 m2/s and its initial undrained pressure is 99.66 kPa.
The check with DynEarthSol bdccf439 ran for 8400 PT steps. At every saved
frame the pressure error relative to Terzaghi's solution was less than
0.1 % of the applied load.

The original tutorial used DynEarthSol 8349ddc (2026-12-14), which required
brackets around each water property. That run took about 30 s on two
threads. The exercise variants (permeability x4, both ends drained) agreed
with the analytical solution within 0.11 % of the load on that revision.
