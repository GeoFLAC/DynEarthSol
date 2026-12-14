DES3D tutorial: your first model
================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/first-model

first-model.cfg   an elastic block shortened by its left wall
check_block.py    compares the stress with the plane-strain elastic solution

From a DynEarthSol checkout built with "make ndims=2", extract this bundle
into a new directory inside the checkout, then:

    ../dynearthsol2d first-model.cfg
    python3 check_block.py --source ..

Checked with DynEarthSol 8349ddc (2026-12-14): the mean sxx follows the
solution within 0.2 % over 1000 years; the run takes under a second.
