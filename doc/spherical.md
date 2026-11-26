# Spherical domains

`mesh.geometry_option = 1` runs a domain centred at the origin, with gravity pointing
to the centre and "up" along the radius. Depth and elevation are measured from the sphere
of radius `mesh.outer_radius`; `mesh.zlength` is the shell's thickness. The default,
`mesh.geometry_option = 0`, is the box, and its results do not change.

## Domains

| | `mesh` parameters | sides |
|---|---|---|
| 2D sector | `angle_min`, `angle_max` (degrees from +z toward +x, at most 180 apart for remeshing option 13) | n0 at `angle_min`, n1 at `angle_max` |
| 2D full annulus | `angle_max - angle_min = 360` | none |
| 3D longitude-latitude chunk (`chunk_option = 0`) | `lon_min`, `lon_max`, `lat_min`, `lat_max` (z toward the north pole, x toward longitude 0) | n0, n1 on the meridians; y0, y1 on the parallels (cones, held at rest) |
| 3D great-circle chunk (`chunk_option = 1`) | `chunk_center_lon`, `chunk_center_lat`, `chunk_azimuth`, and `xlength`, `ylength` along its centre lines at `outer_radius` | n0 to n3, planes through the centre |
| 3D full shell (`chunk_option = 2`) | | none |

In every domain z0 is the inner sphere and z1 the outer one. `meshing_option = 1`
generates the mesh with its top and bottom nodes on their spheres (a shell's spheres are
cubed spheres, nodes about `resolution` apart on the outer one); 90 and 91 read a `.poly`
file in the same centred coordinates, and a full shell's `.poly` keeps its central cavity.
In 3D the nodes come closer than `resolution` where a coarse mesh would misshape a thin or
narrow domain. Where the chords of the spheres' grid cells, diagonals included, would sag
through more than three quarters of the shell's thickness, the grid is refined until none sags
by more than a tenth of the element height across the shell (a 5 km shell on a 1000 km sphere
gets nodes about 45 km apart at any coarser `resolution`); and no latitude wall of a
longitude-latitude chunk bows toward the pole by more than a tenth of a latitude spacing. A
mesh that still has a folded or nearly flat element once its nodes are on the spheres is made
again on a finer grid, up to six times; after that the run stops and asks for a finer
`resolution` or `max_ratio > 0`. A remesh sizes elements from `resolution`: where the chord of
an edge that long, or of the domain's diagonal if shorter, would sag past a tenth of an
element's height across the shell, a moving mesh (`control.has_moving_mesh`) is refused, at a
restart too. MMG's sizes can still run past `resolution`: each 3D remesh holds them on each
sphere to the chord that sags by that tenth there (over √2, for MMG's longer edges), and a
moving mesh is refused where MMG's smallest size (from `smallest_size`) would still draw edges
on either sphere that sag past it: about √2 times that long, as an estimate no longer than the
domain's diagonal nor than a square's across its narrower side. Each remesh, and MMG's
refinement of the initial mesh (`mesh.use_mmg_init`), check the spheres the nodes are put back
on: if an element centre lies outside the shell (above the top, or below the bottom's flat
facets: a centre may lie below the bottom sphere, above a facet cutting under it), or the chord
between a boundary edge's ends sags past that tenth (from the angle between them, whatever
radius a moving wall gave either end), the run stops. On a 3D `.poly`, whose boundary there is
nothing to check against, `use_mmg_init` is refused.

## Boundary conditions

On a sphere, free and fixed at rest mean what they do on a box side. Code 1 (or the
letters `v` then `f`) holds the velocity along each node's radius, outward positive, and
leaves the tangents free: free slip. Such a sphere carries the lithostatic support on its
facets, as a free side wall does, so the pressure inside does not push its nodes along
the chords between them. Other codes and tractions are refused on the spheres.

The walls n0 to n3 take codes 1, 3, 11 and 13 or letters in the frame of their normal,
as a box's slant boundaries do; codes 11 and 13 (horizontal normal) only on a generated
longitude-latitude chunk's meridian walls.

A full annulus or shell whose spheres hold no tangential velocity (free or code 1) can
turn as a whole: each step removes the rigid rotation of its velocity, weighted by the
nodal masses. The sums are exact, so the removal gives the same result on any number of
threads, MPI ranks or GPUs.

## Remeshing

| | options |
|---|---|
| 2D | 0, 1 (restores the bottom arc), 12 (n0 radial through its top corner), 13 (restores the bottom arc and the radial walls n0 and n1) |
| 3D | 0, 1 (restores the bottom sphere); 13 in a great-circle chunk (also restores its four walls) |

Options 1 and 13 put the bottom back on its sphere at each remesh, so a bottom that has
moved, on an elastic or Winkler foundation, keeps the difference as volume. A boundary
whose radial velocity is held at zero for the whole run (the top only without surface
processes) keeps each node's radius as the node slides along it, put back along what the
walls at the node leave free. If it lies on a sphere (to 1e-9 of the radius), it goes back on
that sphere after every remesh, whatever nodes the mesher moved, a node on a wall within the
wall's plane; one with relief keeps it. A wall holding more than its normal velocity, not all of
it zero (code 3 pushing in, for one), moves the nodes it shares with such a sphere itself, off
the sphere where its velocity leads, and a remesh finds the sphere's radius without them.
An n wall moving along its normal carries them onto another sphere: they, and any node the
mesher adds between them, go to its radius within the wall's plane. Nodes that share no radius
stay where the wall and the mesher put them. Such a wall at rest keeps its nodes on the sphere.

Conservative MMG remeshing keeps the quiet top nodes and the bottom nodes where they are, so
a free surface is not re-tessellated at each remesh. Under a free-slip sphere the nodes slide
along it and crowd where the flow converges; pinned, the crowded elements cannot be rebuilt,
and a long convection run comes to remesh at nearly every quality check (a full shell at Ra
7000: 150 to 200 remeshes per output after 0.07 d^2/kappa). `mesh.mmg_remesh_pin_surface = no`
lets MMG move the top and bottom nodes that lie on no other boundary, and size recovery
coarsen the elements on the top. A domain pushed in
through a wall then needs its dynamic relaxation fast enough that the column does not ring on
its foundation: a 600 x 300 x 200 km great-circle chunk with 5 cm/yr of inflow through one
wall, on a Winkler bottom under option 13, oscillated radially at up to 76 cm/yr and rose
4.5 km within 10 kyr with `control.inertial_scaling` 1e4 (the default is 1e5), and rose about
1 km in 100 kyr, without oscillating, with 1e2.

## Supported and refused options

Supported with `geometry_option = 1`: thermal diffusion with a held bottom temperature
(`bc.has_bottom_temperature`), surface processes option 1 (not in a full shell), the
elastic foundation, `ic.temperature_option` 0, 1, 2, 90 (a field given on its own
triangles or tetrahedra in global coordinates) and 936, `ic.mattype_option` 0, 1 and
936 (Geodynamic World Builder; not in a full shell), weak zones laid out along a 2D
sector's arc, `mat.phase_change_option` 3 in 2D, and PT (`control.has_PT`), except in a
full annulus or shell that turns freely. OpenMP, MPI (`usempi=1`) and OpenACC builds run
these domains.

Refused, with a message at startup: water loading, isostasy adjustment, hydraulic
diffusion, hydration processes, other weak-zone, temperature, material and phase-change
options, and the remeshing options not listed above. The Winkler foundation, water loading
and the default weak zone are off unless the cfg sets them.

## Output

Every save of a spherical run carries a nodal `elevation`, `|x| - outer_radius`.
`2vtk.py` then takes the horizon as the initial elevation and the location as the
initial angle (2D, `location_angle`) or longitude and latitude (3D), in degrees.

## Example

`examples/annulus-convection.cfg` is isoviscous convection in a full annulus at Ra = 1e4,
started from a field that `examples/annulus-convection.py` writes for
`ic.temperature_option 90`. Its header gives ASPECT's steady Nusselt number, RMS velocity
and mean temperature for the same case, and this case's at 100 km.

## Checks

`tests/functional/sph/check_sph.py --exe dynearthsol2d --exe3d dynearthsol3d` runs the
spherical checks (some need an HDF5 build and h5py); `tests/functional/mpi/run_mpi.py`
and `run_gpu_mpi.py` include spherical MPI and GPU cases.
