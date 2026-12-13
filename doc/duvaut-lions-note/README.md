# Duvaut–Lions regularization note

`main.tex` explains `control.has_duvaut_lions` and `mat.relaxation_time`: the
return map, how tau sets the shear-band width, and how to choose tau and the
mesh (`examples/core-complex-dl.cfg`).

The runs in the note were made before the option was ported onto current
master, with the retired `remeshing_option = 11`. They have not been
re-measured since.

## Figures

The small figures are in `figs/`. The large ones, and the compiled PDF, are
kept out of the repository. They are on the `feat/regularization` branch:

- [main.pdf](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/main.pdf) (compiled note, 12 MB)
- [fig_zone_check.png](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/figs/fig_zone_check.png)
- [fig_tau_maps.png](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/figs/fig_tau_maps.png)
- [fig_seed_maps.png](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/figs/fig_seed_maps.png)
- [fig_amr_maps.png](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/figs/fig_amr_maps.png)
- [fig_dl_sr.png](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/figs/fig_dl_sr.png)
- [fig_dl_pl.png](https://github.com/GeoFLAC/DynEarthSol/blob/feat/regularization/doc/duvaut-lions-note/figs/fig_dl_pl.png)

To build the PDF, download those six figures into `figs/` and run
`pdflatex main.tex` here.
