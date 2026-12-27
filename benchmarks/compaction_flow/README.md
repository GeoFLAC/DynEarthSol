# Compaction flow: compaction length and solitary waves

Three exact solutions of compaction flow (`control.porosity_evolution_option = 3`): a fluid rises through the
pores of a creeping rock. How to use the model is in the [guide](../../doc/compaction-flow.md), its equations are
in [doc/time-step.md](../../doc/time-step.md#26-pore-fluid), section 2.6.
`compaction_reference.py` holds the solutions, `compaction_flow.py` the runs and the figures.

**Compaction length** ([McKenzie, 1984](https://doi.org/10.1093/petrology/25.3.713)). On a closed base the
solid sinks into its fluid. Far from the base it sinks at a constant speed, and next to it not at all. The
difference falls off as `exp(-z/length)`, with

    length = sqrt(k/mu * (1 - phi) * (zeta + 2*(1 - 1/ndims)*eta))

for the permeability `k`, the fluid viscosity `mu`, the compaction viscosity `zeta` and the viscosity `eta`
of the rock at the porosity `phi`. The benchmark fits the length to the velocity of the solid, for a constant
`zeta` and for one that falls as `1/phi`. The permeability grows as `phi^3`.

**Planar solitary waves** ([Barcilon and Richter, 1986](https://doi.org/10.1017/S0022112086002628)). A wave of
porosity rises through a uniform background without changing its shape, faster the higher it is. Its exact
speed, derived in `Wave`, holds at any porosity. In the limit of small porosities and a constant `zeta` it is
the known `2A + 1` times the speed of the fluid in the background, for a peak of `A` times the background. The
runs here have a `zeta` that falls as `1/phi`, which makes high waves slower than that. Each run starts from
the exact porosity.

**A round solitary wave.** The same wave can be a circle in 2D and a sphere in 3D ([Simpson and Spiegelman,
2011](https://doi.org/10.1007/s10915-011-9461-y)). It is slower than a planar one of the same height.
`RoundWave` solves for its shape and speed in the limit of small porosities, and it gives the published
values: at a speed of 4 the peak is 1.70618 in 2D and 1.97488 in 3D. Ahead of the wave the fluid has more
pressure than the rock and opens the pores, behind it less, and they close. The peak is 3 times the background
of 0.2 %. With `--fast` the model is a half of the circle or a quarter of the sphere, between walls on which
the wave is symmetric.

## Run

~~~bash
python3 benchmarks/compaction_flow/compaction_flow.py dynearthsol2d OUT --jobs 6
python3 benchmarks/compaction_flow/compaction_flow.py dynearthsol3d OUT --jobs 6 --ndims 3
~~~

In 2D this takes about five minutes on a recent laptop, in 3D about an hour. With `--fast` it is four and 25: the
round wave is then a half or a quarter, and the figures label the part that they mirror. `OUT` then holds a figure
of each model, as PNG and PDF:

- `compaction_length`: the velocity of the sinking solid along a column, and the compaction length over the
  porosity;
- `planar_wave`: a wave as it rises through a column, and the speed over the peak porosity. The columns are a few
  elements wide and drawn wider;
- `round_wave`: the round wave as it rises, and its porosity along the axis. In 3D the maps are a cut through the
  center;
- `round_wave_fields`: the pressure and the flow of the fluid and the velocity of the solid in it. The color
  is the vertical part. The arrows are as long as the whole is large and have the values of single elements
  (fluid) and nodes (solid), those nearest to the points of an even grid. The solid moves from where the pores
  open to where they close. The walls hold back its return flow, so it sinks about 10 % faster than in an
  endless rock.

In all of them a mark is DES and a black line the theory. A profile shows about 32 of the elements at the axis.
Symbols: `δ` compaction length, `φ₀` porosity of the background, `w₀` speed of the fluid in it and `q₀` its flow,
`h` `mesh.resolution`.

Runs in 2D and 3D with the same `OUT` share these figures. The run fails if a value is more than 2 % off (3 % in
3D). `--only length`, `wave` or `round` runs one of them, `--only figures` draws again, and `--rows` sets the
compaction length over `mesh.resolution`. `--only mesh` runs the round wave in 2D on seven meshes and draws
`round_wave_mesh`. It always takes the half, and about half an hour with `--jobs 6`.

## Results

Largest error, for the first two over all porosities from 1 to 30 %:

| | 2D | 3D |
|---|---|---|
| compaction length, `--rows` 6 | 1.0 % | 1.7 % |
| speed of planar waves, 4 | 0.7 % | 1.5 % |
| speed of the round wave, 4 in 2D and 1.5 in 3D | 1.1 % | 1.9 % |
| the same with `--fast` | 1.1 % | 2.1 % |

The waves are always a little slow, mostly because DES scales the mass: with a ninth of it the round wave on a mesh
of `δ/h` = 2 is 1.1 % slow instead of 1.5 %. A stiffer fluid alone does not help, as it raises the scaled mass. And
the exact round wave is that of small porosities: for a planar wave of the same height on the same background
(`Wave` with `ratio=2, exponent=0`) this limit is 0.6 % too fast.

### How fine a mesh

The half of the round wave in 2D, after it has risen by 12 compaction lengths:

| compaction length / `mesh.resolution` | elements | speed over the exact one | shape off by | peak off by |
|---:|---:|---:|---:|---:|
| 1 | 745 | 0.967 | 5.3 % | 0.4 % |
| 1.5 | 1,655 | 0.982 | 2.1 % | 1.5 % |
| 2 | 2,947 | 0.985 | 1.5 % | -0.6 % |
| 3 | 6,659 | 0.988 | 1.0 % | -0.5 % |
| 4 | 11,650 | 0.989 | 0.8 % | 1.3 % |
| 6 | 26,478 | 0.990 | 0.7 % | 1.0 % |
| 8 | 46,838 | 0.990 | 0.6 % | 0.8 % |

From 4 to 8 the speed changes by 0.1 % and the shape by 0.2 % of the background, so `δ/h` of 3 to 4 is fine enough
for this wave. The edges of the elements are then about half a compaction length long. The 1.0 % that is
left at 8 is not from the mesh: 0.6 % is the limit of small porosities, and the scaled mass costs about 0.4 %.
