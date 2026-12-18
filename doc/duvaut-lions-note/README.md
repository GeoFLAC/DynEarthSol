# Duvaut–Lions regularization note

`main.tex` (Lavier, Choi, Lee, Shyu and Tan) explains the Duvaut–Lions rheology types
`elasto-duvautlions`, `elasto-visco-duvautlions` and their
`-rate-state-friction` variants, with the per-material relaxation time
`mat.duvaut_lions_time`. It covers the return map, its verification against the
Laghost simple-shear solution (`benchmarks/duvaut_lions_simple_shear/`), how tau
sets the shear-band width, how to choose tau and the mesh
(`examples/core-complex-dl.cfg`), the combination with high-pass damping, and
the limitations.

The mesh-convergence runs in the note were made before the option was ported
onto current master, with the retired `remeshing_option = 11`. The example and
the fixed 250 m and 167 m meshes were re-measured on master (last rows of the
note's adaptive-mesh table): the fixed meshes agree with the earlier runs, and
the example is about 10 % wider than the fixed 167 m mesh. The other runs
(the tau sweep, the 500 m and finer meshes) have not been re-measured.

## PDF and figures

The small figures are in `figs/`. The large ones, and the compiled PDF, are
kept out of the repository. They are in the `archive/feat-regularization` tag:

- [main.pdf](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/main.pdf)
  (12 MB, compiled from an earlier `main.tex`; build it as below for the current one)
- [fig_zone_check.png](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/figs/fig_zone_check.png)
- [fig_tau_maps.png](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/figs/fig_tau_maps.png)
- [fig_seed_maps.png](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/figs/fig_seed_maps.png)
- [fig_amr_maps.png](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/figs/fig_amr_maps.png)
- [fig_dl_sr.png](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/figs/fig_dl_sr.png)
- [fig_dl_pl.png](https://github.com/GeoFLAC/DynEarthSol/blob/archive/feat-regularization/doc/duvaut-lions-note/figs/fig_dl_pl.png)

To build the PDF, download those six figures into `figs/` and run
`tectonic main.tex` or `pdflatex main.tex` here.
