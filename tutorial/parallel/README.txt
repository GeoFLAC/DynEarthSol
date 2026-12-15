DES3D tutorial: running in parallel with OpenMP and MPI
=======================================================

Manual page: https://geoflac.github.io/DynEarthSol/docs/tutorial/parallel

scaling.cfg     a 3D elasto-plastic block (15,176 nodes, 78,743 elements),
                2000 steps on a fixed mesh
seed.cfg        meshes the same block once and writes frame 0
restarted.cfg   scaling.cfg started from frame 0 of seed.cfg (no meshing)
remeshing.cfg   restarted.cfg, remeshing every 200 steps
timing.py       collects the time summaries of runs/*/run.log, prints a table
                and plots the speedup of a time step (speedup.png)

Checked with DynEarthSol dc17edc (2026-12-15) on one Intel i7-10700 (8 cores,
16 hardware threads), with Open MPI and --bind-to none. Seconds per step:
  OpenMP threads 1, 2, 4, 8, 16:  0.0316 0.0161 0.0089 0.0061 0.0068
  MPI ranks      1, 2, 4, 8, 16:  0.0321 0.0168 0.0096 0.0073 0.0084
  2x4 0.0064, 4x2 0.0070, 2x8 0.0073, 4x4 0.0075, 8x2 0.0080
Setup 22 s (TetGen) from scaling.cfg, 0.2 s from restarted.cfg.
remeshing.cfg, per remesh: 1 thread 6.7 s, 8 threads 3.4 s, 2x4 4.6 s, 8 ranks 8.6 s.
Every run gives bit-identical stresses and velocities.
