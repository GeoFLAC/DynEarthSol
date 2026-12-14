DES3D tutorial: gravity and initial stress
==========================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/gravity

column.cfg     case A: one material, started from the lithostatic stress
layered.cfg    case B: a lighter upper layer; the column settles
seed.cfg       case C, part 1: an unstressed column without gravity (frame 0 only)
settle.cfg     case C, part 2: restarts from the seed with gravity on
check_column.py  compares szz with the weight of the column and fits sxx/szz

From a DynEarthSol checkout built with "make ndims=2", extract this bundle
into a new directory inside the checkout, then:

    ../dynearthsol2d column.cfg
    ../dynearthsol2d layered.cfg
    ../dynearthsol2d seed.cfg
    ../dynearthsol2d settle.cfg
    python3 check_column.py column layered settle --source ..

Checked with DynEarthSol 8349ddc (2026-12-14), 1966 steps each:
column  szz exact, sxx/szz = 1.000, top +0.00 m
layered szz within 0.8 MPa of the weight, top +1.42 m (1.417 m expected)
settle  szz rms 1.4 MPa from the weight, sxx/szz = 0.328 (1/3), top -14.95 m (-15.0 m)
