# Plane of weakness: slate, shale and other foliated rock

Slate splits along its cleavage and shale along its bedding: such rock is weaker along one
plane than across it. A material listed in `mat.weak_plane_mattypes` keeps the Mohr–Coulomb
strength of the rock and also has a plane of weakness with a strength of its own, the single
plane of weakness of Jaeger (1960), known in FLAC as the ubiquitous-joint model. The plane
is present in every element of the material, smeared over it, not as a discrete fault.

```ini
[mat]
rheology_type = elasto-plastic
ti_axis = [-0.5, 0, 0.866]            # normal of the plane: cleavage at 30 degrees
weak_plane_mattypes = [0]
weak_plane_cohesion0 = [4e6]
weak_plane_cohesion1 = [1e6]
weak_plane_friction_angle0 = [20]
weak_plane_friction_angle1 = [15]
weak_plane_dilation_angle0 = [0]
weak_plane_dilation_angle1 = [0]
weak_plane_max_tension = [1e6]
```

`examples/slate-cleavage.cfg` is a complete model.

## Input

- `mat.weak_plane_mattypes` lists the materials that have a plane. The other `weak_plane_*`
  keys take one value for all listed materials or one for each, in the order of the list.
- The plane is normal to `mat.ti_axis` of its material, one triplet for all materials or one
  per material. In 2D the axis lies in the x–z plane. A normal $(-\sin a, 0, \cos a)$ gives a
  plane at $a$ degrees from x, rising to the right where $a > 0$. The axis sets only the start:
  the plane then turns with the rock. TI permeability and conductivity
  (`mat.ti_permeability_ratios`, `mat.ti_conductivity_ratios`) keep the input axis and do not turn
  with it, so water and heat do not follow a turned cleavage or bedding.
- Cohesion, friction angle and dilation angle soften linearly between each material's `pls0`
  and `pls1`, as those of the rock do. The dilation angle is at most the friction angle.
- `weak_plane_max_tension` is the tensile strength of the plane, at most
  $c_w/\tan\phi_w$, the apex of its shear surface. It does not soften of its own: a plane that
  has opened keeps it, unless the apex of the softened shear surface falls below it.

The plane needs `rheology_type` elasto-plastic or elasto-visco-plastic, isotropic elasticity
and viscosity (TI stiffness and TI viscosity do not yield) and explicit mechanics. With hydraulic
diffusion, its material must not start intact (zero `ic.porosity_by_mattype`) under
`control.porosity_evolution_option`: the step that approaches the first connection of new pores
predicts the opening of the rock, not of the plane. An input that breaks one of these rules stops
with exit 11. It runs on the CPU and the GPU, with or without MPI.

## The return

After the return of the rock, the traction on the plane, with the element's unit normal
$\mathbf n$, has the normal stress $\sigma_n = \mathbf n\cdot\boldsymbol\sigma\mathbf n$ (tension
positive) and the shear stress $\tau = |\boldsymbol\sigma\mathbf n - \sigma_n\mathbf n|$. They must
meet

$$
f_s = \tau + \sigma_n\tan\phi_w - c_w \le 0, \qquad f_t = \sigma_n - T_w \le 0 .
$$

Where one does not hold, slip $\gamma$ along the shear traction $\mathbf m$, with the plastic strain
$\tfrac12\gamma(\mathbf m\mathbf n + \mathbf n\mathbf m) + \gamma\tan\psi_w\,\mathbf n\mathbf n$, or
an opening along $\mathbf n$, returns the stress to the plane's surface with the isotropic elastic
moduli. An opening leaves $\tau$ as it is, so the plane only opens where $\tau$ is at most that of
the corner, $c_w - T_w\tan\phi_w$; above it, the plane slips, and where slip alone leaves
$\sigma_n > T_w$, the stress returns to the corner, slipping and opening. The slip adds to the
plastic strain, so it also softens the rock. With `control.has_shear_heating`, the work of the slip
and opening heats the rock, also where an elasto-visco-plastic element keeps its viscous stress. An
element takes the plane of its dominant material.

With hydraulic diffusion, the pore pressure acts on the plane as on the rock (Terzaghi): the normal
stress in $f_s$ and $f_t$ is the effective one, $\sigma_n + q$, with $q$ the pore pressure times
`mat.failure_pressure_coeff`, the shift of the rock's own strength. The plane then slips at a
cohesion lowered by $q\tan\phi_w$ and opens at $T_w - q$. The volume that its dilation and opening
make goes to the pore fluid as the rock's plastic volume does, so an undrained opening lowers the
pore pressure.

With a plane at angle $\theta$ between its normal and the compression $\sigma_1$, the unconfined
strength is (Jaeger, 1960)

$$
\sigma_1 = \frac{2 c_w}{(1 - \tan\phi_w\cot\theta)\sin 2\theta}
$$

where the plane slips ($\theta > \phi_w$), and that of the rock elsewhere.

![Unconfined strength against the dip of the plane from the compression: Jaeger's curve and the return of DES at a material point](weak-plane-strength.png)

## The plane turns with the rock

The normal of each element starts along `mat.ti_axis` and then turns as the normal of a material
plane, $\mathbf n \propto \mathbf F^{-\mathsf T}\mathbf N$: spin rotates the plane, and flattening
turns it toward the plane of flattening, as a cleavage does. A remesh carries the orientation
$\mathbf n\mathbf n$, which has no sign, from the old elements of the same dominant material only,
and takes its main eigenvector. A new element that no old element of its material overlaps, at the
edge of a layer, takes the normal of the nearest old element of that material, and `mat.ti_axis`
only if the old mesh had none. Frames hold the normal as `weak plane normal`.

## Restart

A restart reads `weak plane normal` and `weak plane plastic strain` from the frame and continues
the run bit for bit. The plane's strength comes from the cfg, so the `weak_plane_*` values can
change at a restart; each change is listed as a `[restart][cfg]` line.

- `mat.ti_axis` sets only the start: the normals come from the frame, turned since. A restart
  that changes it warns.
- A restart may not add a material to `mat.weak_plane_mattypes`: it stops with exit 22. A remesh
  carries the turned normals of the materials with a plane only, and starts the others again from
  `ti_axis`, so the history of a material without a plane is lost at each remesh.
- A restart that turns the plane on in a run that did not have it stops with exit 22 (as does a
  frame without `weak plane plastic strain`): the normals of the run so far are unknown.
- A restart whose cfg drops `mat.weak_plane_mattypes` continues without the plane and warns: its
  frames no longer hold the normals, so no later restart can bring the plane back.

## Which yielded: the rock or the plane

The slip and opening of the plane add to the element's plastic strain, and frames also hold their
own share of it as `weak plane plastic strain`. The rest, `plastic strain` minus that, is the
rock's own. Where the plane cannot slip, as with the load along or across it, the share stays
zero although the rock yields; where the plane carries the deformation, it is nearly all of the
plastic strain. The share follows the plastic strain wherever that changes without slip: it is
diluted by deposition, scaled where a restored bottom adds rock, zeroed with it in the rock that a
side of remeshing option 13 lets in, and carried through a remesh (with the overlap pass of
`mesh.conservative_plstrain_remap` when that is on) and a restart, and starts again where a
restart seeds a new weak zone (`ic.is_restarting_weakzone`). So it never exceeds the plastic
strain, and the rock's part is never negative.

## What it shows and what it does not

- The strength of the rock depends on the angle of the plane: the curve above, exact at a
  material point.
- The plane opens at its tensile strength.
- Under shortening, slip on the plane localizes in bands across it, kink bands, inside which the
  plane turns by tens of degrees. A band whose plane turns away from the weakest angle hardens.
- A smeared plane does not make faults that follow it. Slip on the plane gives the same strain
  in a band parallel to it as in a band across it, and the turning of the plane relative to the
  stress favours the kink bands in the models tried. A fault along the cleavage needs a discrete
  weak layer in the mesh, such as a weak zone or a layer of another material.
- The number and width of the bands depend on the mesh, as for any softening plasticity.
- The normal belongs to the element, not to its material. An element whose dominant material
  changes during the run, by deposition, a phase change or the motion of markers, keeps the normal
  it had: new shale on basement takes the basement's normal, not its own `mat.ti_axis`. A remesh
  does not reset it either. Models that make plane materials during the run need a record of the
  material of each normal, which this version does not keep.

## References

Jaeger, J. C. (1960). Shear failure of anisotropic rocks. *Geological Magazine*, 97(1), 65–72.
