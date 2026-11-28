# Fill-up sedimentation

This example shows how DynEarthSol fills low ground with sediment, and how the
sediment can be drawn as layers on a cross section.

![Cross section after 50 kyr](cross-section.png)

*The middle of the model after 50,000 years of extension. Each dot is a marker,
a point that moves with the rock. Grey is the starting rock (material 0). The
coloured dots are sediment (material 1), coloured by when they were deposited:
on the top, by age; on the bottom, in stripes that change every 5,000 years.
The surface stays at 0 m because every hollow is filled up.*

## The idea in one paragraph

Pick a height, the **fill-up level**. At every time step the model checks each
point on the top surface. If a point has sunk below the fill-up level, it is
raised back up to the level, and the space this opens is counted as new
sediment. Each new sediment marker records the model time at which it was
deposited. Colouring the sediment by that time shows the layering: the oldest
sediment at the bottom of the basin, the youngest at the top, and the shape of
each layer after faulting has moved it.

## Files here

| File | What it is |
|------|------------|
| `fill-up.cfg` | The input file. Every setting used in this example is in it, with comments. |
| `cross-section.png` | The picture above, from running `fill-up.cfg`. |
| `README.md` | This guide. |

## 1. Build the 2D program

From the top directory of DynEarthSol:

```bash
make ndims=2
```

This makes the program `dynearthsol2d` in the top directory. The main
`README.md` lists the libraries the build needs.

## 2. Run the example

Run it in a directory of its own, because a run writes many files:

```bash
mkdir ~/fill-up-run
cp examples/fill-up-sedimentation/fill-up.cfg ~/fill-up-run/
cd ~/fill-up-run
/path/to/DynEarthSol/dynearthsol2d fill-up.cfg
```

On a laptop this takes about five minutes. The run writes 11 frames, one every
5,000 years from 0 to 50,000 years: `fill-up.save.000000.vtkhdf` to
`fill-up.save.000010.vtkhdf`. The `.chkpt` files are for restarting a run and
can be ignored.

## 3. Look at the result

Use [ParaView](https://www.paraview.org/download/) (free).

The layers are seen on the markers. Convert the frames once (needs Python 3
with NumPy, SciPy and h5py):

```bash
python /path/to/DynEarthSol/2vtk.py -m fill-up
```

This writes, next to the frames, one mesh file per frame (`fill-up.NNNNNN.vtu`)
and one marker file per frame (`fill-up.NNNNNN.vtp`). A marker file holds
points but no cells, and ParaView draws and filters cells, so the first filter
below gives each marker a cell of its own. In ParaView:

1. **File > Open**, pick the group `fill-up..vtp`, click **Apply**.
2. **Filters > Alphabetical > Mask Points**. Set *On Ratio* to 1 and
   *Maximum Number of Points* to 100000000, so that every marker is kept, and
   tick *Generate Vertices* and *Single Vertex Per Cell*. Click **Apply**.
   This shows every marker; give it a grey *Solid Color* and a *Point Size* of 3
   (in the *Properties* panel, under *Styling*; click the gear icon if it is
   hidden).
3. Press the **Last Frame** button to jump to 50,000 years.
4. With Mask Points selected, **Filters > Threshold**: scalar
   `markerset.mattype`, lower and upper threshold both 1, click **Apply**. This
   keeps only the sediment. (Markers of the starting rock have a deposit time
   of 0, so they would otherwise take the colour of the oldest sediment.)
5. Colour the Threshold output by `markerset.time`, the deposit time in years,
   with a *Point Size* of 3.
6. Zoom in on the middle of the box (x = 35 to 65 km, top 5 km).

For stripes like those in the bottom panel, select the Threshold output and
apply **Filters > Calculator** with the expression

```
floor("markerset.time" / 5000) % 2
```

and colour by its `Result`. Each stripe is 5,000 years of sediment. Change
5000 to any other number of years: the stripes are chosen after the run, so one
run can be looked at with thin or thick layers.

## 4. Use it in your own model

Copy these lines into your own 2D input file and change the numbers.

```
[sim]
has_marker_output = yes                 # the frames contain the markers and their deposit times

[control]
surface_process_option = 2              # 2 = fill-up sedimentation
surf_base_level = 0                     # the fill-up level, in m (0 = top of the starting box)

[mat]
num_materials = 2                       # must count the sediment id
mattype_sediment = 1                    # material id given to the sediment
```

Points to keep in mind:

- **Material ids start at 0.** With `num_materials = 2` the ids are 0 and 1.
  `mattype_sediment` must be below `num_materials`.
- **Sediment properties.** Each rock property is a list with one value per
  material, in id order, for example `rho0 = [2700, 2400]` (rock, sediment).
  A list with a single value, as in `fill-up.cfg`, applies to every material.
- **Layer thickness and marker spacing.** A stripe can only be seen if it holds
  several markers. Its thickness is roughly the subsidence rate times the
  stripe's length in years. If the stripes look ragged, make them longer, or
  make the elements smaller (`resolution` in `[mesh]`; smaller elements make
  the run slower and give more markers).
- **Only low ground is filled.** Anything above the fill-up level is left as it
  is. Nothing is eroded.
- **Layer boundaries blur over about one element.** When the mesh is rebuilt,
  a new sediment marker takes its deposit time from the sediment markers
  already in its element (interpolated between them near the surface).

Every parameter, with a short description, is listed by
`./dynearthsol2d --help`. `examples/defaults.cfg` shows the default value of
each.
