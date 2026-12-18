DES3D tutorial: restarting a run
================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/restart

resume.cfg        resume the Quickstart run result3 from the last frame it wrote (set it)
from20.cfg        restart result3 at frame 20 unchanged, as result3-r
extend.cfg        extend result3 from frame 34 (50 kyr) to 80 kyr, as result3-x
invert.cfg        stage 2 from frame 20: the walls move inward, as result3-inv
check_restart.py  compares two runs frame by frame, or plots the inversion

Each cfg is examples/core-complex.cfg with the restart keys in [sim] and, for
invert.cfg, the wall velocities flipped. Run the Quickstart first, then unpack
this bundle in its run directory, next to the result3 frames:

    OMP_NUM_THREADS=4 ../dynearthsol2d from20.cfg
    python3 check_restart.py compare result3 result3-r 20 34
    OMP_NUM_THREADS=4 ../dynearthsol2d extend.cfg
    OMP_NUM_THREADS=4 ../dynearthsol2d invert.cfg
    python3 check_restart.py plot result3 result3-inv 20 34

Checked with DynEarthSol 88a517f (2026-12-17) on an i7-10700, 4 threads: the
full Quickstart run takes 5 min, the restart from frame 20 2.4 min. The
restarted frames 20-34, and a run killed at frame 14 and resumed, match the
uninterrupted run in every dataset but "frame id" and the wall time, also on
8 threads. The inversion lowers the footwall high from 840 m to 350 m.
