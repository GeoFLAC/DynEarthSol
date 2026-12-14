# Duvaut–Lions simple shear

Verifies the stress update of the `*-duvautlions` rheologies against the simple-shear
solution that Eunseo Choi and Sungho Lee derived for Laghost
([viscoplastic simple-shear benchmark](https://github.com/GeoFLAC/Laghost/tree/d92ec93415ebd4cbae60f0202673008ec187d262/tests/benchmarks/viscoplastic_simple_shear_test)).

A two-element unit cell of constant-strength, non-dilatant Mohr–Coulomb material
(shear modulus 200 MPa, cohesion 1 MPa, friction angle 30°, dilation angle 0) is sheared
by moving its top at 1e-5 m/s with 1 s steps for 3000 s. Laghost's recursion for the
shear stress is

    sigma_trial = sigma_n + mu v dt / H
    sigma_n+1   = (sigma_trial + (dt/tau) sigma_bar) / (1 + dt/tau)

with `sigma_bar` the rate-independent return of the trial stress. This is the DES update
`sigma = (1-w) sigma_trial + w sigma_bar`, `w = dt/(tau+dt)`, with Laghost's `viscosity`
read as `mat.duvaut_lions_time` in seconds.

The six cases use the Laghost values of dt/tau: 10, 1e-2, 2e-3, 1e-3, 5e-4 and 1e-6.
The check requires a relative L2 error of the shear-stress history below 1e-3; the
measured errors are 8e-6 to 1e-4, the residual coming from the finite rotation of the
cell. After yield it also checks the strain convention: the overstress equals
`2 mu tau` times the rate of the stored plastic strain `kappa`, so the engineering plastic
shear strain is `2 kappa`.

## Run

~~~bash
cd benchmarks/duvaut_lions_simple_shear
python3 run_benchmark.py --exe ../../dynearthsol2d --plot simple_shear_dl.png
~~~

The cases take a few seconds in total. `--workdir` keeps the runs and `results.json`.
