# Prescribed slip against Okada (1992)

`slip_source.slip_option` puts a fault's slip into the band of elements around it as
an eigenstrain. This benchmark compares the static displacement of one
rectangular patch in a homogeneous elastic box with Okada's half-space
solution (DC3D, through [okada4py](https://github.com/jolivetr/okada4py)).

The patch is 20 km along strike by 10 km down dip, its center 10 km deep, with
1 m of slip; the material has a shear modulus of 30 GPa and Poisson's ratio
0.25. Gravity is off, the top is free, and the other walls are held fixed far
from the fault, with a refined zone around it.

- `ss`: vertical, north-striking, left-lateral (rake 0); 3D only
- `thrust`: dipping 45 degrees east, rake 90. In 2D (plane strain) it is
  compared with an Okada patch 1000 times longer than wide.

## Files

- `okada_base.cfg`, `okada_base_2d.cfg`: the 3D and 2D models
- `run_okada_benchmark.py`: writes a case's cfg from the base with its
  overrides (`--resolution`, `--halfwidth`, `--set section.key=value`), runs
  DES in its own directory and compares; `--write-only` only writes the cfg
- `compare_okada.py`: relative L2 and max errors of the last frame on the
  surface and in the interior, the best-fit scale factor (about 1 when the
  conventions agree), and the change over the last output interval (about 0
  once the model is in equilibrium). Nodes nearer the patch than twice the
  band half-width, where the band smears the slip, are left out. `--extract`
  saves the frames to an `.npz` where okada4py is not installed; `--npz`
  compares such a file.

## Running

~~~bash
cd benchmarks/prescribed_slip_okada
python3 run_okada_benchmark.py --case ss --resolution 2e3
python3 run_okada_benchmark.py --case thrust --resolution 2e3
# 2D: the walls must be far, since a 2D source decays only as 1/r
python3 run_okada_benchmark.py --ndims 2 --case thrust --resolution 500 \
    --largest-size 20000 --set mesh.xlength=3000e3 --set mesh.zlength=1500e3 \
    --set "mesh.refined_zonex=[0.49,0.51]" --set "mesh.refined_zonez=[0.0,0.02]" \
    --set "slip_source.patch_center=[1500e3,-10e3]" \
    --set sim.max_steps=200000 --set sim.output_step_interval=20000
~~~

Each case leaves `okada<N>d-<case>-h<km>-b<halfwidth>/` and a row in
`okada_metrics.csv`. When refining, scale `--largest-size` by
`(2e3 / resolution)^3` to keep the coarse outer mesh unchanged.

## Results

Relative L2 error of the displacement, band half-width 1.0 (two elements
across), nodes within twice the half-width of the patch left out. 3D: 300 km
box, explicit dynamic relaxation; the 1 and 0.5 km cases ran on 32 cores. 2D:
3000 km box.

The excluded zone shrinks with the band, so the interior column compares a
different set of nodes at each h. Holding it at 4 km, the interior error still
falls from 1 to 0.5 km: 1.72% to 1.20% for strike slip, 2.46% to 1.74% for the
thrust. The surface column does not depend on it, since the patch's top edge is
5 km deep.

The strike slip's best-fit a stays near 0.988 at every h. Doubling the box to
600 km at 1 km leaves it at 0.987, with a surface error of 1.99%, which is
within the mesh-to-mesh spread. The fixed walls are therefore not what holds a
below 1, and the 300 km box is large enough.

| case | h | surface | interior | best-fit a |
|---|---|---|---|---|
| 3D strike slip | 2 km | 4.96% | 5.63% | 0.986 |
| 3D strike slip | 1 km | 1.69% | 2.86% | 0.988 |
| 3D strike slip | 0.5 km | 1.34% | 1.90% | 0.989 |
| 3D thrust | 2 km | 8.21% | 9.30% | 0.953 |
| 3D thrust | 1 km | 1.96% | 3.68% | 0.993 |
| 3D thrust | 0.5 km | 1.22% | 2.31% | 1.002 |
| 2D thrust (PT) | 1 km | 2.88% | 3.70% | 1.005 |
| 2D thrust | 0.5 km | 1.44% | 2.67% | 1.000 |

At 1 km, continuing the same 3D strike-slip run from 20,000 to 40,000 steps
changes the best-fit scale from 0.98813 to 0.98815. The surface displacement
changes by 0.018% in relative L2. Integrating twice the xy component of total
strain minus elastic strain over the band gives 1.99999993 × 10⁸ m³ at both
times, compared with the prescribed 2 × 10⁸ m³. An independent finite-element
solve using the same band, mesh, and stress averaging reproduces the 0.9881
ratio, attributing the difference to the discretized band at this resolution.

CI also runs `tests/functional/check_slip_surface.py`. The 2D thrust's
free-surface displacement is compared with the finite-width line dislocation
solution of [Singh and Rani (1993)](https://doi.org/10.4294/jpe1952.41.87),
eqs. 2–4. The relative L2 error is 3.71% over 46 nodes within 30 km of the
patch center (6% tolerance). The check uses NumPy and h5py.

A half-width of 1.0 is the most accurate: in 3D at 1 km, with nodes within
4 km of the patch left out, 0.5, 1.0 and 2.0 give 2.8%, 1.7% and 3.0% on the
surface; in 2D at 0.5 km, 3.7%, 1.5% and 1.8%. A thinner band is not resolved,
a wider one smears farther.

The PT solver (`control.has_PT = yes`) reaches the same answer as dynamic
relaxation (4.95% against 4.96% in 3D at 2 km) in about half the time with
`control.PT_option = 1`; "(PT)" marks the rows it gave. With the default
`control.PT_option = 0` the first step of the 2 km strike slip needs more than
the default 5000 iterations; `control.PT_max_iter = 20000` is enough.

The [Maxwell benchmark](maxwell/README.md) compares displacement changes after
a buried 2D thrust with a split-node PyLith model.
