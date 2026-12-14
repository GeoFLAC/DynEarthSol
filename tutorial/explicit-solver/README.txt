DES3D tutorial: quasi-static with the explicit solver
=====================================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/explicit-solver

explicit.cfg        the block of "Your first model", with a point monitor and
                    the explicit-solver controls written out at their defaults
check_explicit.py   compares any number of runs with the elastic solution and
                    plots sxx across the block and the monitor velocity

From a DynEarthSol checkout built with "make ndims=2", extract this bundle
into a new directory inside the checkout, then:

    ../dynearthsol2d explicit.cfg
    python3 check_explicit.py explicit --source ..

The manual page shows how to make the variants (inertial_scaling 1e4 and 1e3,
damping_option 0). Checked with DynEarthSol 8349ddc (2026-12-14):
explicit 17402 steps, sxx -252.9 MPa; inertial_scaling 1e4 and 1e3 both 1894
steps, sxx -255.6..-251.3 and -346..-198 MPa; damping_option 0 17402 steps.
