DES3D tutorial: map-view indentation, India and Asia
====================================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/indentation

asia.poly         Asia in map view (x east, z north): six corners, and the
                  boundary flag of each side, two of them slant (n0, n1)
escape.cfg        India pushes north; the Sunda and western Pacific margins
                  are free
rotate.cfg        the same with the western Pacific margin held along its
                  normal
check_indent.py   advance of India, motion of the block east of it and of
                  the margins; with -o, maps of active faults and velocity

From a DynEarthSol checkout built with "make ndims=2", extract this bundle
into a new directory inside the checkout, then (each run takes about 9 min
on 6 threads with both side by side):

    OMP_NUM_THREADS=6 ../dynearthsol2d escape.cfg
    OMP_NUM_THREADS=6 ../dynearthsol2d rotate.cfg
    python3 check_indent.py escape rotate --frames 2 10 20 30 -o indentation.png

Checked with DynEarthSol ad517c9 (2026-12-19), at 30 Myr:
           India advanced   block east of India     centre of the Pacific margin
escape     1501 km          10.0 cm/yr toward 98    moved 1796 km toward 80
rotate     1500 km          13.5 cm/yr toward 149   moved 1415 km toward 201
