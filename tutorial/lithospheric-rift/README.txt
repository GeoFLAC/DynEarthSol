DES3D tutorial: thermal structure, a lithospheric rift
======================================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/lithospheric-rift

rift-cold.cfg     examples/rifting-2d.cfg with comments: a 100 Myr old plate
rift-warm.cfg     the same with a 20 Myr old plate
rifting-2d.poly   the crust-over-mantle mesh outline (from DynEarthSol's examples/)
check_rift.py     geotherm, viscosity, fault depth and topography of each run

From a DynEarthSol checkout built with "make ndims=2", extract this bundle
into a new directory inside the checkout, then (each run takes about 45 min
on 8 threads; the check works on a run still in progress with --frame):

    OMP_NUM_THREADS=8 ../dynearthsol2d rift-cold.cfg
    OMP_NUM_THREADS=8 ../dynearthsol2d rift-warm.cfg
    python3 check_rift.py rift-cold rift-warm --frame 100 --source ..

Checked with DynEarthSol 8349ddc (2026-12-14):
              1000 K   cap of viscosity   faults at 1 Myr   flank at 1 / 2 Myr
rift-cold     68 km    36 km              33 km             +6.3 / +5.9 km
rift-warm     30 km    13 km              18 km             +2.3 / +2.1 km
The centre geotherm at frame 0 is within 4 K of half-space cooling. The cold
run was checked through a restart at frame 142, identical in its inputs.
