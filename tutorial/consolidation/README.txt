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

Checked with DynEarthSol 8349ddc (2026-12-14), 8400 PT steps in about 30 s on
two threads: c_v = 0.0239 m2/s, p0 = 99.66 kPa, pressure within 0.1 % of the
load of Terzaghi's solution at every frame. The exercise variants on the
manual page (permeability x4, both ends drained) agree within 0.11 %.
