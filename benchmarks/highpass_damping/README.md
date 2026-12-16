# High-pass damping: core-complex comparison

The runs and scripts behind `doc/highpass-damping-note/` (#137). They compare
`examples/core-complex.cfg` at 167 m to 50 kyr, with `control.has_highpass_damping` off and on.

## Runs

```sh
python3 make_inputs.py ../../examples/core-complex.cfg   # writes the 8 .cfg files here
OMP_NUM_THREADS=2 ../../dynearthsol2d on_q500.cfg       # and so on, one per input
```

- `off_q400`, `off_q500`, `off_q600` and `on_q400`, `on_q500`, `on_q600`: damping off or on, with the mesh
  quality checked every 400, 500 or 600 steps. The check interval only moves the remeshing times,
  so the spread among the three shows how sensitive a run is to small perturbations.
- `on_q500_a05` and `on_q500_a2`: the q500 damped run at 0.5 and 2 times the default damping rate.

The damped inputs set `control.highpass_averaging_time = 1e10`, the default `T_f` (10 L / c) when
the runs were made. The default is now 10 H / c, which is 1e9 s for this domain.

Each run takes 6 to 11 hours on 2 threads of an Apple M-series CPU.

## Analysis

Requires `numpy`, `h5py` and `matplotlib`. Run in the folder with the frames:

```sh
python3 hp_metrics.py off_q400 off_q500 off_q600 on_q400 on_q500 on_q600 on_q500_a05 on_q500_a2
python3 persist.py off_q400 off_q500 off_q600 on_q400 on_q500 on_q600 on_q500_a05 on_q500_a2
python3 hp_figs.py
```

- `hp_metrics.py` writes `hp_metrics.json` and prints, per time window, the main-fault slip rate V,
  its frame-to-frame jump, the jumps of the fault-integrated strain rate and of the domain plastic
  strain-rate integral P, the main-fault width, the background strain rate and the off-fault
  plastic activity. The definitions are in its docstring.
- `persist.py` reads `hp_metrics.json` and measures whether off-fault yielding persists from frame to
  frame: the overlap of the yielding cells of consecutive frames on a 250 m grid.
- `hp_figs.py` draws `fig_hp_timeseries.png` (V, P and the background strain rate over time) and
  `fig_hp_strain.png` (plastic strain and strain rate at the last frame common to `off_q500` and
  `on_q500`). With the two damping-rate runs, it also draws `fig_hp_alpha.png` (V, P and the off-fault
  share of P over time) and `fig_hp_alpha_strain.png` (the plastic strain rate at the last common frame).

`hp_metrics.json` holds the metrics of the eight runs, per frame, as the note uses them.
