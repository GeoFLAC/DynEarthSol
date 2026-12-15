# Spherical domains

`mesh.geometry_option = 1` runs a domain centred at the origin, with gravity pointing
to the centre and "up" along the radius. Depth and elevation are measured from the sphere
of radius `mesh.outer_radius`; `mesh.zlength` is the shell's thickness. The default,
`mesh.geometry_option = 0`, is the box.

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
In 3D the generated nodes come closer than `resolution` where a coarse grid would misshape a
thin or narrow domain. A great-circle chunk triangulates the surface in stereographic
coordinates and connects copies of that triangulation at successive radii into tetrahedra.
The four walls follow their great circles, and radial spacing accounts for the tangential
mesh size. With `use_mmg_init = yes`, MMG adapts this mesh from a coarser spacing. The
shell's geometry bounds both the target edge length on the spheres and MMG's tolerance
for moving the initial boundary.

The TetGen-generated spherical meshes retry with finer grids if the projected mesh has a
folded or nearly flat element. If they fail, use a finer `resolution` or `max_ratio > 0`.
The `max_ratio` and `min_tet_angle` options set quality bounds for TetGen.

Two angles that differ by 180 or 360 degrees to their rounding (76.1 and 256.1) differ by
exactly that. Every angle lies within two turns of 0 (-720 to 720 degrees). `meshing_option = 1`
stops before meshing a domain whose thickness, width (at its inner radius) or open gap is under
a billionth of `outer_radius`; in 3D, one so thin or narrow for its volume that TetGen would
fill it with more elements than an `int` numbers with their nodes; one that narrows to a point
(a latitude next to a pole, a great-circle chunk nearly `pi * outer_radius` wide), where a
boundary edge is under a billionth of `outer_radius` or, in 3D, a boundary facet's shortest side
under 1e-6 of its longest; and one whose grid would number more nodes than an `int` holds.

A moving mesh (`control.has_moving_mesh`) is refused at startup, and at a restart, where an
edge of `resolution`, taken no longer than the domain's diagonal, would sag on the top sphere
by more than a tenth of an element's height across the shell, or where MMG's smallest edges
(from `smallest_size`), taken no longer than the diagonal nor than a square across its
narrower side, would sag past that on either sphere: a finer `resolution` or a smaller
`smallest_size` avoids it. A remesh, or
MMG's refinement of the initial mesh (`mesh.use_mmg_init`), stops the run if it leaves an
element centre above the top or below the bottom's flat facets, or an edge on a sphere sagging
past that tenth. `use_mmg_init` is refused on a 3D `.poly`, which has no spheres to be checked
against.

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
nodal masses. The removal gives the same result on any number of threads, MPI ranks or
GPUs.

## Remeshing

| | options |
|---|---|
| 2D | 0, 1 (restores the bottom arc), 12 (n0 radial through its top corner), 13 (restores the bottom arc and the radial walls n0 and n1) |
| 3D | 0, 1 (restores the bottom sphere); 13 in a great-circle chunk (also restores its four walls) |

Options 1 and 13 put the bottom back on its sphere at each remesh, so a bottom that has
moved, on an elastic or Winkler foundation, keeps the difference as volume. While a top or bottom
has zero prescribed radial velocity, its sliding nodes retain their radii during mechanical
advection. Surface diffusion can then change the top radii. When a held top still lies
on a sphere within the radius tolerance, remeshing places the new nodes on that sphere.
Remeshing retains planar tops in Cartesian coordinates. Where the old top plane intersects
the restored side-wall rays, their intersection defines the new top edge. On a curved top
remeshing interpolates the previous elevations at the new node directions. If a ray crosses
several old facets, it uses the closest interpolated radius.
For a great-circle chunk whose wall restoration trims a layer of tetrahedra,
MMG adapts a surface whose moved vertices have recovered their old elevations.
If further radial correction would fold tetrahedra, the adapted surface is retained.
Where wall restoration extends the angular domain, it uses the restored wall
geometry with the previous nodal elevations. New directions beyond that surface
use the elevation at its closest boundary point. This keeps chord sag out of the
new elevations.
A wall holding more than its normal velocity (code 3 pushing in, for one) takes the
nodes it shares with such a sphere where its velocity leads, off the sphere; an n wall moving
along its normal takes them to another radius.

By default, the MMG boundary rule pins quiet top nodes and bottom nodes, and size recovery
skips top elements. In a great-circle chunk it also preserves the deformed edge where the top
meets a side. Set `mesh.mmg_remesh_pin_surface = no` to let MMG move nodes that lie only on the
top or bottom and apply size recovery to top elements. This redistributes nodes where
tangential flow crowds them on a free-slip sphere.

For wall inflow above a Winkler foundation, check radial velocity and uplift across
remeshes. Persistent radial oscillations call for a smaller `control.inertial_scaling`.

## Supported and refused options

Supported with `geometry_option = 1`: thermal diffusion with the fixed temperatures
`bc.tbc_z0` and `bc.tbc_z1` on the inner and outer spheres (and `bc.tbc_y0` and
`bc.tbc_y1` on a longitude-latitude chunk's parallels; the walls n0 to n3 are
insulated), surface processes option 1 on 2D sectors and 3D chunks, the elastic
foundation and the Winkler foundation (along the radius), `ic.temperature_option` 0, 1,
2, 91 (a field given on its own triangles or tetrahedra in global coordinates) and 936,
`ic.mattype_option` 0, 1 and 936, weak zones laid out along a 2D sector's arc or given
by `ic.weakzone_option` 936, `mat.phase_change_option` 3 in 2D, and PT
(`control.has_PT`), except in a full annulus or shell that turns freely. OpenMP, MPI
(`usempi=1`) and OpenACC builds run these domains. The 936 options read a Geodynamic
World Builder world: in a 2D sector a cartesian world laid over the arc, or a spherical
one of radius `outer_radius` in a sector of at most 180 degrees; in a 3D chunk a
spherical one only; none in a full shell.

In a 2D sector each top edge exchanges sediment with its two incident nodes
using its arc length. The adaptive diffusion limit is refreshed from the
projected top geometry after each mesh update. If mesh motion narrows an edge
enough to exceed this limit, diffusion takes shorter substeps over the same
mechanical interval. The reference-depth profile used by remeshing and phase
changes follows the current top arc, which must have one radius per angle.
The wet-crust grid uses a fixed angular origin and matches the corresponding
arc across the cut when testing a margin from a saved grid.

In a 3D chunk, the diffusion stencil uses the top triangles projected onto
their local tangent planes. When the timestep is adaptive, the ratio of
stiffness to lumped mass on the advected top bounds the explicit substeps.
The substeps cover the full mechanical interval. In both geometries, option 1
with zero diffusivity follows the inactive surface path.

Directions given in the cfg, such as the symmetry axis `mat.ti_axis`, are along the
global axes: they do not turn with the radius. The conservative remaps of plastic strain,
radiogenic heat and material take material that enters through a wall or the restored
bottom as uncovered volume, which the material remap fills with the receiving cell's
marker fractions.
With `mesh.conservative_temperature_remap`, uncovered volume uses the
temperature after boundary restoration. An adiabatic fixed-temperature face
uses depth below the reference sphere, measured along the radius.

Refused, with a message at startup: water loading, isostasy adjustment, hydraulic
diffusion, prescribed slip (`slip_source.slip_option`), the rigid top platen
(`bc.vbc_z1 = 8`), `mesh.remesh_bottom_material`, other weak-zone, temperature, material
and phase-change options, and the remeshing options not listed above. The Winkler
foundation and the weak zone are off unless the cfg sets them.

## Output

Every frame of a spherical run carries a nodal `elevation`, `|x| - outer_radius`.
In native derived output (`sim.has_derived_fields = yes` and
`sim.derived_fields = [initial-position]`) and in `2vtk.py`, `horizon` is the
initial radial elevation. The initial angles are `location_angle` in 2D and
`longitude` and `latitude` in 3D, in degrees.

A restart reads its mesh and spherical geometry from the selected frame. The
restart input must keep the saved radius, thickness and domain bounds.

## Example

`examples/annulus-convection.cfg` is isoviscous convection in a full annulus at Ra = 1e4,
started from a field that `examples/annulus-convection.py` writes for
`ic.temperature_option 91`. Its header gives the setup and how to run it.

## Checks

`tests/functional/sph/check_sph.py --exe dynearthsol2d --exe3d dynearthsol3d` runs the
spherical checks (some need an HDF5 build and h5py, the `2vtk.py` checks scipy);
`tests/functional/mpi/run_mpi.py` and `run_gpu_mpi.py` include spherical MPI and GPU cases.
