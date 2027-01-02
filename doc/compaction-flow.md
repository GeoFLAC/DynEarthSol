# Compaction flow

A fluid, such as melt, moves through the pores of rock that creeps. The pores open where the fluid has more
pressure than rock and fluid together, and close where it has less. This page says when to use the model, how to
set it up and how to read its output. The equations, the discretization and the papers are in
[section 2.6 of time-step.md](time-step.md#26-pore-fluid), comparisons with exact solutions in
[benchmarks/compaction_flow](../benchmarks/compaction_flow/README.md).

## Which model of the pore fluid

| | Biot model | Compaction flow |
|---|---|---|
| Switch | `control.has_hydraulic_diffusion = yes` | `control.porosity_evolution_option = 3` |
| The pores change | with the elastic strain, and with plastic dilation if asked for | with all volume strain of the rock, elastic and creep |
| Rock | also plastic | `elastic` or `maxwell` |
| Fluid pressure | `pore pressure`, on the nodes | `fluid pressure`, in the elements |
| Use it for | water in the crust: consolidation, wells, faults | melt and other fluids in hot rock, whose pores close by creep |
| Start at | [benchmarks/poromechanics](../benchmarks/poromechanics/README.md) | the example below |

## Run the example

```sh
make ndims=2
OMP_NUM_THREADS=4 ./dynearthsol2d examples/compaction-flow-2d.cfg
```

A blob with 9 % of melt lies in rock with 3 %. It rises as a wave of porosity, about five times as fast as the melt
around it. The run has 1,581 elements and takes 10 to 20 s. The highest porosity rises in 300 kyr by:

| Change | Rise |
|---|---:|
| none | 2.0 km |
| `porosity_blob_amplitude = 0.12`: a higher wave is faster | 2.5 km |
| `compaction_viscosity_ratio = [10]`: the rock compacts 100 times more slowly | less than 0.1 km |

## Set up a model

1. **Switch it on.** Set `control.porosity_evolution_option = 3` and `mat.rheology_type = maxwell`; `elastic` rock does
   not creep. Compaction flow also requires `mat.permeability_evolution_option = 3`: `mat.hydraulic_perm` is then the
   permeability at the porosity `mat.permeability_reference_porosity`, `mat.permeability_exponent` the power by which it
   grows, and at or below `mat.percolation_threshold` nothing flows.
2. **Set the fluid and the pores.** By default `mat.fluid_rho0`, `mat.fluid_visc` and `mat.fluid_bulk_modulus` are those
   of water. The weight of the fluid is that of `mat.fluid_rho0` at any temperature: `mat.fluid_alpha` has no effect.
   `ic.porosity_by_mattype` is the porosity of each material, 0 by default.
   Start rock whose pores matter well above 0.001. Below that porosity, a constant of the code, the fluid lets go of
   the rock: at 1e-4 the rock feels a tenth of the fluid pressure, and its pores open and close by a tenth of its
   volume strain. At 0 nothing is left of either.
3. **Set the resistance of the rock to compaction.** The compaction viscosity is
   `zeta = compaction_viscosity_ratio * viscosity / porosity^compaction_viscosity_exponent`. The ratio has no default:
   a run with `maxwell` stops without it. The value is poorly known. Two starting points for melt in hot rock:

   | Ratio | Exponent | `zeta / viscosity` at 3 % pores | From |
   |---:|---:|---:|---|
   | 1 | 1 | 33 | rock that flows around its pores; the ratio is of order 1 ([Simpson et al., 2010](https://doi.org/10.1029/2009JB006376)) |
   | 5/3 (enter 1.67) | 0 | 1.7 | diffusion creep along grain boundaries, with melt between the grains ([Rudge, 2018](https://doi.org/10.1029/2018JB016530)) |

   The exponent is 0 by default, so set both keys. The two laws differ most where the pores are few: run both if the
   compaction decides your result. The 0.1 of the example lies between them and is not a measured value.
4. **Estimate the compaction length.** Over this length the flow and the compaction adjust to each other:

       length = sqrt(k/mu * (1 - phi) * (zeta + 2*(1 - 1/ndims)*eta))

   with the permeability `k`, the fluid viscosity `mu`, the porosity `phi` and the rock viscosity `eta`. With
   `mat.is_plane_strain = yes` the factor of `eta` is 4/3, as in 3D. In the example it is 98 m in the background and
   345 m at the center of the blob. The model must be many lengths high. In the benchmark, a `mesh.resolution` of a
   third to a quarter of the length in the background is fine enough. The example has four fifths of it for speed; on a
   mesh two to three times finer the blob rises by 1 to 2 % more. Of several rocks, take those that conduct: the length
   of a tight one is almost zero.
5. **Fix the walls.** By default x0 and x1 pull the model apart, the base is free on a Winkler foundation, and in 3D y0
   and y1 are free. For a model at rest set `bc.vbc_val_x0 = 0`, `bc.vbc_val_x1 = 0`, `bc.vbc_z0 = 1` and
   `bc.has_winkler_foundation = no`, in 3D also `bc.vbc_y0 = 1` and `bc.vbc_y1 = 1`. If the walls move and the base
   stays on the foundation, `mesh.is_restoring_bottom_every_step = yes` with `mesh.remeshing_option = 1` keeps the base
   on its plane. The rock that enters there has the porosity of the elements at the base, and its fluid comes with it.
   Without this key the base returns to its plane only at a remesh, and the rock that enters then has the porosity of
   `ic.porosity_by_mattype`.
6. **Open the sides to the fluid.** All are closed by default. `bc.hbc_z1 = 2` lets fluid leave through the top, against
   the pressure `bc.hbc_val_z1`, 0 by default, plus the weight of the water up to `control.surf_base_level`
   (`bc.has_water_loading`). None comes back. Type 3 prescribes an outward flux, so a negative value feeds the model.
   A background that carries `k/mu * (1 - phi) * (density difference) * gravity` stays as it is only if the base
   supplies this flux. The density of the rock is that at its temperature: with the default `mat.alpha`, rock at 1500 K
   is 4 % lighter than `mat.rho0`. A side that drains more than the rock supplies pulls the pressure down without a
   limit, and no message says so until an element has lost all its pores (exit 50).
7. **Choose the start.** `ic.porosity_option = 1` adds a Gaussian blob to the porosity, set by the keys
   `ic.porosity_blob_*`. With `ic.pore_pressure_option = 3` the fluid starts at the pressure of the rock, with 0, the
   default, at a hydrostatic one. The rock then squeezes it, and a soft fluid loses volume: in the example 4 % in
   50 kyr. If the surface processes lay down another rock, `mesh.conservative_material_remap = yes` keeps the amount
   of each rock.
8. **Choose the time step.** Three limits matter:
   - *The scaled mass of the solid.* By default `control.characteristic_speed` is 0, which stands for the speed of the
     fastest boundary. If no boundary moves, set it, or the solid hardly moves and no wave rises. Its elastic waves run
     at `characteristic_speed * inertial_scaling` and must cross the model much faster than the porosity changes: in the
     example in 0.8 kyr, while the blob takes about 14 kyr for one compaction length. This is the speed of rock and
     fluid together. The rock alone is slower, by `sqrt(K/(K + fluid_bulk_modulus/porosity))` for its bulk modulus `K`:
     0.91 times in the example, but 0.43 times with 1 % of a fluid as stiff as water. Three times faster waves take
     three times the steps and give the same rise. With ten times slower ones the solid lags, and the blob rises 1.3 km
     in place of 2.0 km.
   - *The Maxwell time.* The limit is half of `mat.min_viscosity` over the shear modulus, whatever the viscosity of the
     rock is. So set `mat.min_viscosity` to the lowest viscosity in the model.
   - *The flow.* `control.hydraulic_dt_multiplier` lets it take up to so many substeps in a step of the solid. This
     helps on fine meshes, as the limit falls with the square of the element size. It also falls where melt gathers. A
     fluid softer than the real one (`mat.fluid_bulk_modulus`) saves time, if it starts at the pressure of the rock.
     The rise in the example is the same with 1e10 Pa as with its 3e8 Pa.

## Read the output

- `porosity`, `fluid pressure` (Pa) and `permeability` (m²) are per element. Pressures are positive in compression.
  `pore pressure`, on the nodes, belongs to the Biot model and is 0 here.
- **`stress` is that of the solid alone, and `velocity` is that of the solid.** Rock and fluid together have
  `(1 - porosity) * stress`, minus `porosity * fluid pressure` in the normal components.
- `sim.has_derived_fields = yes` with `sim.derived_fields = [darcy-flux]` adds `darcy flux`, the flux of the fluid
  through the solid in m/s.
- `liquid balance` holds nine numbers: what the volume of the fluid has gained since the start, in m³ (m² in 2D). In
  this order: through the sides x0, x1, y0, y1, z0 and z1, as the fluid expands, in the pores that the surface
  processes add or remove, and in the rock that crosses a boundary when a remesh, or each step, puts it back. The sum
  is the change of porosity times volume over all elements.

This gives the pressure of the fluid above that of rock and fluid together, which opens the pores. `Dynearthsol.py` is
in the root of the repository; from another folder, put that root in `PYTHONPATH`.

```python
from Dynearthsol import Dynearthsol
des, frame = Dynearthsol('compaction-flow'), 6
porosity, fluid, stress = (des.read_field(frame, name) for name in ('porosity', 'fluid pressure', 'stress'))
solid = -stress[:, :des.ndims].mean(axis=1)    # with mat.is_plane_strain, the mean includes the field stressyy
overpressure = fluid - ((1 - porosity) * solid + porosity * fluid)
```

## If the run warns or stops

| Message | What to do |
|---|---|
| the solid of compaction flow lags behind the fluid | The scaled mass is too large and the result is wrong. Raise `control.characteristic_speed`. See below. |
| the solid closes more pores in a step than there are (exit 50) | Take smaller steps: lower `control.dt_fraction`. Or a side drains more than the rock supplies. |
| Compaction flow does not support ... (exit 11) | The message gives the reason. |
| The frame holds no fluid pressure, or is of a run with compaction flow (exit 22) | A restart (`sim.is_restarting`) can switch compaction flow neither on nor off. |

The run checks the lag at each regular frame, and warns when two in a row fail. The start and a last frame off the
schedule do not count, so let the output interval be at most a third of the run. At the start it can warn only because
the solid has not settled: the example, with a frame every 0.5 kyr, warns until 3.8 kyr. With
`control.use_global_velocity_scaling` or without gravity it does not check.

## What it does not do

- No plasticity, no melting, no heat carried by the fluid, and no shear heating. Melt does not weaken the rock.
- No MPI, no pseudo-transient mechanics (`control.has_PT`), no permeability that depends on the direction, and
  no compressible grains. The help text of `control.porosity_evolution_option` names all that is refused. A build with
  `openacc=1` runs it on one GPU.
- Heat is stored and conducted as in rock without pores.
- Phase changes (`mat.phase_change_option`) are accepted, but not tested.
- **Where rock with many pores meets a tight rock, do not trust single elements.** They exchange some volume of the
  solid, and the fluid pressure alternates between those of the tight rock. An example in 2D: 4 % of melt below a lid
  with 1 % that conducts 1,000 times worse, on a mesh of 150 m. The pressure alternates over about seven rows of the
  lid, by 26 MPa after 100 kyr and by up to 135 MPa until 500 kyr, and some of these elements lose all their pores.
  Averages over several rows stay smooth, and a mesh twice as fine halves it. Section 2.6 of `time-step.md` says more.
