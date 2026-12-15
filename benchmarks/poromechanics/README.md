# Poromechanics benchmarks and analytical references

Inputs, analytical references and study runners live here. The complete theory,
benchmark comparisons, application figures and figure scripts live in the
[DES manual](https://geoflac.github.io/DynEarthSol/). Set `DES_DIR` to this checkout when using its
`docs/benchmarks/poromechanics/img/_src/` figure scripts.
The [poromechanics theory](https://geoflac.github.io/DynEarthSol/docs/theory/poromechanics)
describes the formulation and diagnostic fields.
Generated study results are ignored by Git. Run and check them on a compute host.

For saturated poromechanics, enter the drained frame bulk modulus `K_d` in
`mat.bulk_modulus`. Biot coupling gives the undrained bulk modulus
`K_u = K_d + alpha^2 M`, which enters the explicit pressure-wave timestep bound.
Set reference porosities in `ic.porosity_by_mattype`. A zero value denotes a nonporous
solid. Porous elements assemble the nodal pressure equation, and facets of
nonporous elements carry zero hydraulic flux. In mixed marker elements, the
fluid properties are averaged over the porous constituents, and intrinsic
permeability uses the harmonic mean including the impermeable constituents.
If the hydrostatic reference material is nonporous, initialization uses the
first porous material in the input list.
For porous materials, supply either the grain
bulk modulus in `mat.bulk_modulus_s` or the Biot coefficient in
`mat.biot_coeff`. DES uses `alpha = 1 - K_d/K_s` to derive the other
coefficient or check a pair. Omitting both assumes incompressible grains
and gives `alpha = 1` and `1/M = phi/K_f`. For a homogeneous isotropic
single-mineral frame, compare `K_u` with the measured undrained modulus
using [Gassmann's equation](https://doi.org/10.5194/se-16-1227-2025).

Build both CPU executables from the repository root, then run:

```sh
make -j2 ndims=2
make -j2 ndims=3
python3 tests/functional/hydromechanics/check_theis_reference.py -v
python3 tests/functional/hydromechanics/check_terzaghi_reference.py -v
python3 tests/functional/hydromechanics/check_averaged_aquifer_reference.py -v
python3 tests/functional/hydromechanics/check_unsaturated_reference.py -v
python3 tests/functional/hydromechanics/check_wells.py ./dynearthsol2d benchmarks/poromechanics/results/wells-2d
python3 tests/functional/hydromechanics/check_wells.py ./dynearthsol3d benchmarks/poromechanics/results/wells-3d --ndims 3
python3 tests/functional/hydromechanics/check_poroperm.py ./dynearthsol2d benchmarks/poromechanics/results/poroperm-2d
python3 tests/functional/hydromechanics/check_poroperm.py ./dynearthsol3d benchmarks/poromechanics/results/poroperm-3d
python3 benchmarks/poromechanics/consolidation.py --output benchmarks/poromechanics/results/baseline
```

NumPy and SciPy are required. The consolidation runner uses one OpenMP thread
and a 180-second timeout per DES run. It reports pressure and settlement
errors at the sampled times. Use a new output directory for each run. To
analyze saved runs:

```sh
python3 benchmarks/poromechanics/consolidation.py --output benchmarks/poromechanics/results/baseline --analyze-only
```

### Porosity evolution and vented flow

`control.porosity_evolution_option=0` holds the geometric porosity fixed.
Option 1 uses total volumetric strain and option 2 uses plastic volumetric
strain. Both use accepted physical steps. Biot water storage uses total
volumetric deformation in both modes. In option 2, `porosity` is the
geometric porosity used for permeability, and the Biot solver also writes
`storage porosity`. Both Biot porosities include grain compression and
thermal expansion. `mat.permeability_evolution_option` selects the
permeability law in the Biot and vented-flow solvers. When porous and
pore-free materials move and remesh, finite-density and vented flow use the
same reconstructed material regions to transfer solids and pore inventories.
At a reconstructed interface, each donor's inventory is piecewise constant
within its pore-bearing and solid regions.
The pressure solve recovers pressure from the pore-bearing part of the mesh.
These cases require `mesh.conservative_material_remap=true`. Omitting
the setting enables it and reports the choice at startup.

Set `mat.hydraulic_perm` in m² at the reference porosity
`mat.permeability_reference_porosity`. The evolving laws use
`F(phi) = phi^3/(1-phi)^2` for Kozeny–Carman (option 1) and
`F(phi) = phi^n` for the power law (option 2), with
`n = mat.permeability_exponent`. Both use `k = k_ref * F(phi)/F(phi_ref)`.
The measured or assigned reference pair sets the normalization independently
of the initial state. [Costa (2006)](https://doi.org/10.1029/2005GL025134)

By default `phi_ref` equals the initial porosity. When an initially
pore-free material has positive `mat.hydraulic_perm` and evolving
permeability, supply `phi_ref` strictly between zero and one. Its initial
permeability is zero and rises as connected pores form. A zero
`mat.hydraulic_perm` keeps a material impermeable.

Both evolving laws require porosity evolution. In vented flow, the
selected strain `eps` contributes `(alpha - phi0) * (1 - exp(-eps))`
to porosity at any initial porosity. The signed plastic pore contribution
from `failure_pressure_coeff - biot_coeff` adds to that change. Porosity
and permeability have a zero lower bound. Elastic compression in option 1
can reduce both. The `plastic-dilation` diagnostic reports the accumulated
plastic dilation and signed plastic volume increments.

Closing pores lose capacity and conductance during Darcy substeps.
If water remains at a node after all its connected
pore volume reaches zero, the prescribed closure has no finite-pressure
solution and the run stops. If an existing pore network starts
underfilled, set its initial water fraction in `ic.water_saturation_by_mattype`.

Vented flow supports fixed and moving isothermal, gravity-free 2D non-MPI
CPU meshes with explicit quasi-static Biot feedback and sealed or
prescribed-pressure faces. On moving meshes, existing pore capacity follows
the accepted Biot strain increment. Remeshing transfers existing pore
capacity, geometric pore volume and water using the cell overlaps. [Conservative remapping](https://epubs.siam.org/doi/10.1137/0908037)

The moving-mesh solver adds symmetric edge diffusion wherever the
assembled Darcy stencil would otherwise give an anti-diffusive flux. Run `./dynearthsol2d --help` for input details.

The serial solver tracks water in deforming continuum pores, such as
dilatant fault gouge connected to a water supply. Option 1 also permits
reversible elastic opening and closure. Tensile cracking and hydraulic
fractures require a separate fracture model. [Segall and Rice (1995)](https://doi.org/10.1029/95JB02403)

Water mass is conserved through opening and Darcy transport. The model
uses a zero-capillary-pressure filling law. Underfilled nodes are at zero
gauge pressure. Once they fill, pressure responds to further water supply
or compression through saturated Biot storage. For existing pores the saturated
small-strain limit gives `alpha * eps_v + p/M` per unit reference volume,
where extension is positive and `1/M = phi0/K_f + (alpha - phi0)/K_s`.
[Biot (1941)](https://doi.org/10.1063/1.1712886)
Each Darcy substep advances its share of the accepted Biot strain change.
The small-strain pore fraction at zero gauge pressure must stay in [0, 1).
With `control.fluid_mass_option=1`, the exponential water density multiplies
the deformed pore volume, including its linear grain-compressibility term.
Vented permeability uses the same geometric porosity as the output,
including the signed plastic pore contribution. The reference-volume water
capacity adds newly created pore space in material that starts pore-free.
In initially porous material, Biot strain and plastic pore content already
account for the deformation contribution to water capacity.

Run `tests/functional/hydromechanics/check_coupled_fault_wetting.py EXE OUT`
with the 2D executable for the connected and sealed fault, and a sealed
aquifer under compression. Add `--mixed-stress` for the mixed-stress
regression or `--finite-density` for the exponential density law.

### Separate mechanics and Darcy time steps

`control.hydraulic_dt_multiplier` multiplies the diffusion bound on the
automatic global step. The pressure solver uses its assembled diffusion bound to choose the actual
substep count. The explicit hydraulic wave limit
applies to explicit mechanics. With pseudo-transient mechanics, check
accuracy by reducing the multiplier or timestep when deformation and pressure
change on comparable time scales. In Terzaghi's instantaneous loading problem,
resolve the load and initial transient with small common steps before
increasing the multiplier during consolidation.

The regression compares a high-permeability Terzaghi column with a finer
common step. A wave-limited case with physical inertia and zero damping
compares three settings: omitting the multiplier, setting it to 1, and setting it
above 1.

```sh
python3 tests/functional/hydromechanics/check_hydraulic_multirate.py ./dynearthsol2d benchmarks/poromechanics/results/multirate-2d 2
python3 tests/functional/hydromechanics/check_hydraulic_multirate.py ./dynearthsol3d benchmarks/poromechanics/results/multirate-3d 3
```

Each study saves its configurations, logs, raw fields, metrics and provenance.
The Cryer, Mandel, Rudnicki and borehole studies report analytical errors
for their mesh and timestep sequences. Cryer and Rudnicki also have
on-demand refinement checks:

```sh
python3 tests/functional/hydromechanics/check_cryer.py ./dynearthsol3d benchmarks/poromechanics/results/cryer-refinement --check-convergence
python3 tests/functional/hydromechanics/check_rudnicki.py ./dynearthsol3d benchmarks/poromechanics/results/rudnicki-refinement --check-convergence
```

Cryer pairs 0.2 m and 0.1 m meshes with 400 and 800 steps, and checks the
centre pressure peak with 200, 400 and 800 steps on the 0.1 m mesh. The
finest peak error must be within 0.5% of the undrained centre pressure.
Rudnicki compares all meshes at the same 96 locations from 2.5 to 8 m
and twelve times from 20 to 240 s. The finest pressure error must be
within 8% of the analytical pressure maximum over that window. Each
check requires the error to decrease until it meets its budget.

Theis can also enforce a pressure error budget. This run requires a maximum
error of 1% of the pressure scale `Q/(4*pi*T)` between radii 10 and 30 m on a
1.25 m grid:

```sh
python3 tests/functional/hydromechanics/check_theis.py ./dynearthsol3d benchmarks/poromechanics/results/theis-1p25 --spacings 1.25 --max-error 0.01
```

The [implementation guide](https://geoflac.github.io/DynEarthSol/docs/developer/source-layout) describes physical-step
ownership and restart boundaries. `check_boundaries.py` verifies scheduled
top/side flux and pressure, balance and checkpoint continuation.
`check_poroperm.py` checks evolving properties and exact restart on fixed and remeshed domains.
Run it with `--permeability-model 2` for the power law. Run `check_recovery.py`
with the 2D and 3D executables for plastic pore recovery and the sealed
finite-density test of the extra plastic pore volume.

For partly saturated flow, `check_bishop_cell.py`, `check_bishop_column.py`
and `check_unsaturated_drainage.py` enforce reference error bounds on the
finest run of each law or solver mode. Use `--measure` for exploratory
resolutions. With `--check-convergence`, the column and drainage checks
refine the mesh at the standard timestep, then the timestep on the finest
mesh, and compare every run at the same times. Each error must decrease
until it meets that bound:

```sh
python3 tests/functional/hydromechanics/check_bishop_column.py ./dynearthsol2d benchmarks/poromechanics/results/bishop-refinement --check-convergence
python3 tests/functional/hydromechanics/check_unsaturated_drainage.py ./dynearthsol2d benchmarks/poromechanics/results/drainage-refinement --check-convergence
```

`check_unsaturated_column.py` checks accuracy and fluid balance.
`check_plastic_content.py --pore-coupling` checks a sealed, dilatant
saturated column with Biot coefficient 0.6 and failure pressure coefficient 1.
In the fluid content increment, `mat.biot_coeff` weights the elastic
volume change and `mat.failure_pressure_coeff` weights the plastic volume
change. The latter also multiplies the interval's midpoint pressure in the
plastic work. The pressure step consumes the plastic contribution after
the PT solve or in the next explicit step. The accepted contribution and
any pending increment are saved across restart and transferred by overlap
at remeshing. Resolved negative work in an accepted return is reported
with its minimum value and contributes zero heat.

`check_saturated_limit.py` runs PT, explicit and remeshed cases with
pore saturation laws in their saturated range and again without them; every
saved field must match bit for bit.
`check_fluid_remap.py --unsaturated` checks the remesh budget for the lumped
content measured from full saturation,
`storage*p - porosity*(1-S) + alpha*Se*eps_v`, which is the saturated Biot
content where every node is wet. During stepping, the strain source
`alpha*Se*d(eps_v)` adds water only as the strain changes. The budget
represents it by `alpha*Se*eps_v` at the remapped state, which is exact while
`Se` stays constant. The pressure correction leaves the strain, and so this
term, unchanged; the corrected content grows with pressure at the rate
`storage + porosity*dS/dp`. A Gardner column compacted past
`eps_v = -porosity*(1-Sr)/alpha` checks this. The remesh prints its removed,
added and prescribed-pressure contributions. Pressure correction preserves the
Bishop effective stress.

For thermal coupling, `check_mctigue.py`, `check_heat_transport.py`,
`check_injection_temperature.py` and `check_elder.py` check the finest run
against their analytical or grid references. The Ogata–Banks driver also
checks boundedness and, with `--restart`, exact restart.
Use `--check-convergence` with McTigue or Ogata–Banks to refine the mesh
and timestep separately. Each path compares at common saved times and
requires errors to fall until they meet the applicable error budget.
`check_injection_energy.py` checks integrated heat for both the pulse and
doublet inputs. The doublet reports the first-step heat deficit separately
because advection uses the Darcy flux at the start of each physical step.
Use `[heat_source]` for direct heat addition or removal.
`check_point_sources.py` checks the signed `point_rate` and
`point_total_amount` budgets, material-following locations and restart.
`check_heat_restart.py` accepts a
version 1 executable via `--legacy-executable` to check ordinary wet
conduction and resume a nonzero-step checkpoint. Enable Boussinesq buoyancy
with `control.has_darcy_thermal_buoyancy`. The default conduction path uses
one update per physical step. Coupled thermal runs split a prescribed step
if it exceeds the explicit conduction bound.

With evolving porosity and linear Biot content, remeshing
interpolates pressure and porosity without a global fluid inventory
constraint. The finite-density model remaps water and sensible heat.
For evolving porosity with a retention law, set `fluid_mass_option=1`
and disable heat transport. The water mass is $V\rho_w\phi S_w$, and relative
permeability multiplies the current intrinsic permeability. The porosity law
uses water pressure for grain compression and the stress uses Bishop pressure.
`check_mass.py --cases unsaturated unsaturated-flux unsaturated-remap` checks
sealed compression through air entry, a pressure-driven flux, remapping and
restart. In the finite-density model, the accepted increment
$(b-\alpha)\Delta\varepsilon_v^p$ changes pore volume at frozen pressure
and temperature, where \(b\) is `mat.failure_pressure_coeff`. Transport
uses that updated pore volume to solve for pressure and conserve water.
Pore recovery decays the plastic volumetric strain that enters the Biot
porosity law. The independent contribution controlled by
`failure_pressure_coeff - biot_coeff` persists.
Its hydrostatic initialization integrates the exponential density law from
the water table, using a depth profile of horizontally averaged temperature.
The assembled Darcy flux can have a spatial discretization residual on a
finite mesh. `check_mass.py --cases hydrostatic` checks the isothermal
closed-form pressure and measures the resulting pressure drift.

The [multi-well Theis benchmark](https://geoflac.github.io/DynEarthSol/docs/benchmarks/poromechanics/groundwater-flow/theis-wells)
records the small-strain superposition limits, acceptance budgets and
measured results. In `fluid balance`, the third entry is net extraction
by wells and point sources. Positive values count fluid removed. Input
rates in `[fluid_source]` are positive for injection.

Run the cases sequentially:

```sh
(
  ulimit -v 6291456
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
  python3 tests/functional/hydromechanics/check_multiwell.py ./dynearthsol2d /new/multiwell-2d
  python3 tests/functional/hydromechanics/check_multiwell.py ./dynearthsol3d /new/multiwell-3d --ndims 3
)
```

For a behavior-preserving production refactor, keep the parent output and
compare every save/checkpoint physical payload, for each dimension:

```sh
python3 tests/functional/compare_runs.py benchmarks/poromechanics/results/baseline/terzaghi-2d benchmarks/poromechanics/results/hydraulic-module/terzaghi-2d --report benchmarks/poromechanics/results/hydraulic-module/comparison-2d.json
```

The comparison requires identical output-file sets and exact payload equality;
only runtime/provenance records are excluded. It is separate from analytical
accuracy and conservation checks.

For the intentional Biot storage correction, preserve parent executables in a
separate directory **before rebuilding**, then run the same finite-grain column
with each pair of binaries:

```sh
python3 benchmarks/poromechanics/compare_biot_storage.py --parent-bindir /path/to/parent-binaries --output benchmarks/poromechanics/results/biot-storage-comparison
```

The default is `alpha=0.6`, with `K_s=K/(1-alpha)`. Each dimension uses the
same input before/after and is compared at its own exact saved times.
JSON metrics, logs, hashes and CSV histories are kept together.
`--analyze-only` preserves original provenance.
Use `--biot 1 --fixed-dt-seconds 0.5` in a new output directory to isolate
the effect of the incompressible-grain limit from changes in automatic
timestep size. The alpha=1 run omits the grain modulus.

Executable input validation can be checked independently in both dimensions:

```sh
python3 tests/functional/hydromechanics/check_hydraulic_input.py ./dynearthsol2d
python3 tests/functional/hydromechanics/check_hydraulic_input.py ./dynearthsol3d
```

The mixed-mesh regression checks fluid balance, impermeable exterior faces,
and exact restart after remeshing. Use a new directory for each run.

```sh
python3 tests/functional/hydromechanics/check_mixed_hydraulics.py ./dynearthsol2d benchmarks/poromechanics/results/mixed-2d --ndims 2
python3 tests/functional/hydromechanics/check_mixed_hydraulics.py ./dynearthsol3d benchmarks/poromechanics/results/mixed-3d --ndims 3
```

Non-water reference densities have a separate full executable check, including
hydrostatic pressure/stress stationarity and exact continuation from checkpoint
frame 1. It retains raw data and logs in a new directory:

```sh
python3 tests/functional/hydromechanics/check_reference_density.py ./dynearthsol2d benchmarks/poromechanics/results/reference-density-2d
python3 tests/functional/hydromechanics/check_reference_density.py ./dynearthsol3d benchmarks/poromechanics/results/reference-density-3d
```

- `terzaghi_comparison`: actual DES 2D/3D output against classical Biot
  consolidation pressure and settlement, with normalized errors.
- `terzaghi_pressure_fields`: actual 2D pressure maps at three saved times.
- `theis_reference`: analytical pumping, injection and recovery curves. DES
  wells have separate executable balance and Theis comparisons in
  `tests/functional/hydromechanics/check_theis.py`; reference curves alone
  do not qualify the DES solver.
- `averaged_aquifer_reference.py`: a thickness-averaged Biot pumping reference
  for an infinite aquifer or finite annulus, with numerical Laplace inversion
  for the finite case. Bear-Corapcioglu is a limiting case. See the
  [derivation and storage convention](https://geoflac.github.io/DynEarthSol/docs/benchmarks/poromechanics/poroelastic-consolidation/aquifer).
- `unsaturated_reference.py`: pore saturation laws, conservative explicit column
  updates and transient/steady infiltration references. The
  [unsaturated formulation](https://geoflac.github.io/DynEarthSol/docs/theory/poromechanics#partly-saturated-flow)
  describes the saturation laws and element-aware Bishop coupling.
  `check_unsaturated_column.py EXECUTABLE OUTPUT_DIRECTORY [--ndims 3]` runs transient,
  sharp-front, steady, weighted-storage (2D), mechanics-mode (2D) and
  fixed/remeshed restart checks.
