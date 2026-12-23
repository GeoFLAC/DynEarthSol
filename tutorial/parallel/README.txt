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

Checked with DynEarthSol f074408 (2026-12-23) on one Intel i7-10700 (8 cores,
16 hardware threads), with Open MPI 5.0.7: single-thread ranks with its default
binding, ranks of several threads with --bind-to none. Seconds per step:
  OpenMP threads 1, 2, 4, 8, 16:  0.0304 0.0154 0.0082 0.0052 0.0057
  MPI ranks      1, 2, 4, 8, 16:  0.0303 0.0163 0.0089 0.0064 0.0070
  2x4 0.0062, 4x2 0.0065, 8x2 0.0073
Without --bind-to none, Open MPI 5 binds each rank to one core, and 2x4 took
0.0165 s per step, no faster than 2 single-thread ranks.
Setup 22 s (TetGen) from scaling.cfg, 0.2 s from restarted.cfg.
remeshing.cfg, per remesh: 1 thread 8.2 s, 8 threads 3.4 s, 2x4 4.4 s, 8 ranks 8.4 s.
Every run gives bit-identical output fields.
