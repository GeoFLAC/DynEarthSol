# High-pass damping note

`main.pdf` explains `control.has_highpass_damping` (#137): the damping force, its parameters, and what it
changes in `examples/core-complex.cfg` at 167 m over 50 kyr. It covers noise, the main fault,
reproducibility, off-fault yielding, the force balance, the damping rate and the averaging time `T_f`.

The runs and the scripts that compute the metrics and draw the figures are in
`benchmarks/highpass_damping/`.

To rebuild the PDF, run `tectonic main.tex` or `pdflatex main.tex` here.
