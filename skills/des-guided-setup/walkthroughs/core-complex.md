# Walkthrough: `examples/core-complex.cfg`

A 2D brittle layer, 100 km long and 10 km thick, pulled apart at both ends. A dipping weak zone
at its centre becomes a normal fault, and the footwall rises as the fault slips. The case
question: **how does a single normal fault form and grow in an extending brittle layer, and what
controls its slip and the topography it builds?** The background is Buck (1991) and Lavier et al.
(2000) in the [reading list](../reading-list.md).

For each stage: the questions to ask, one at a time, and the predictions a well-prepared user
should make. **In tutor mode, never show the predictions.** Use them to judge the answers. The
**Run** values come from the cfg as shipped, run with `./dynearthsol2d core-complex.cfg` in a
2D macOS build with Apple clang: 3,396,491 steps and 13 remeshes to 50 kyr, about 4 minutes on
2 threads of a laptop. Compare the user's run with them in stage 6. A different build gives the
extension, stress drop, fault dips and topography within a few percent, not bit for bit. The
counts of steps, remeshes and elements and the peak plastic strain depend on the remeshing
history and can differ by 10–20%. Two Linux builds with gcc, on different machines, gave the
same numbers digit for digit: 3,125,158 steps, 12 remeshes, 1,059 elements, a peak plastic
strain of 2.34 and relief from −1.41 to +1.38 km at 50 kyr. So the spread comes from the
compiler build, not the machine: tell the user which set to expect for their build.

DES counts stress as positive in tension, so a compressive stress is negative. The
Mohr–Coulomb estimates in stages 2 and 4 use the geological convention instead, compression
positive, with σ1 the most compressive principal stress. When a prediction is compared with a
frame, convert: a decrease of 76 MPa in horizontal compression is Δσxx = +76 MPa in DES output.

## Stage 1. Geometry and mesh

Questions:
- Why a layer 100 km long and 10 km thick? What would the side walls do to the fault in a
  domain 20 km long?
- `mesh.resolution = 1e3` and `meshing_option = 2` with `refined_zonex = [0.3, 0.7]`: where are the
  elements 1 km across, and how large are they elsewhere (`largest_size`)?
- How many elements will the weak zone be across? What does that mean for the width of the
  fault that forms in it?

Predictions:
- The fault zone is about 10 km tall and the walls are 50 km from it, so they load the layer
  uniformly and do not guide the fault. In a short domain the walls would interact with the fault
  and its flexure.
- The refined zone spans x = 30–70 km at about 1 km. Outside it, the element area can grow to
  10 times that of a 1 km element (`largest_size = 10`), so edges up to about 3 km. The initial
  mesh has 412 nodes and 721 elements.
- The weak zone is 2 × 1.2 km wide, measured horizontally (`weakzone_halfwidth` is in units of
  `mesh.resolution`), so 2–3 elements. Changing `resolution` alone therefore also changes the
  physical width of the seed. A softening fault localizes into the narrowest band the mesh allows, so its width is
  set by the mesh, not by the physics (Duretz et al. 2019).

## Stage 2. Materials and rheology

Background: Turcotte and Schubert, *Stress and Strain in Solids* and *Elasticity and Flexure*;
Mohr–Coulomb failure.

Questions:
- From `bulk_modulus` and `shear_modulus`, what are Poisson's ratio and Young's modulus?
- What is the strength of intact rock at the surface and at 5 km? Of the weak zone?
- `cohesion0`, `cohesion1`, `pls0`, `pls1`: how does strength change as the rock deforms? Why
  does this make a fault, and not distributed stretching?
- `alpha = [0]`, and the surface and bottom are both at 273 K. What role does temperature play?
- `dilation_angle` is not set. What is its default, and what would a positive value change?

Predictions:
- ν = (3K − 2G) / (2(3K + G)) = 0.25 and E = 2G(1 + ν) = 75 GPa.
- Mohr–Coulomb with φ = 30° gives N = (1 + sin φ)/(1 − sin φ) = 3. In compression-positive
  principal stresses, under extension the vertical stress ρgz is σ1, and the rock fails when
  σ3 = (σ1 − 2c√N)/N. Cohesion falls linearly from 44 to
  4 MPa as plastic strain grows from 0 to 0.5: strain softening, so a band that yields gets
  weaker and takes the next increment of strain too.
- The tension cut-off is min(`mat.max_tension`, c / tan φ): 76 MPa intact, 6.9 MPa softened.
- Temperature plays no role: no thermal expansion, no temperature difference, and a rheology with
  no viscosity. `min_viscosity` has no effect here.
- `dilation_angle0` and `dilation_angle1` default to 0, so plastic flow keeps the volume.

## Stage 3. Initial conditions

Background: Turcotte and Schubert, *Gravity*; the reading list's *Faults, weak zones and
localization*.

Questions:
- What is the initial stress at 5 km depth?
- Read the `weakzone_*` keys: where is the weak zone, which way does it dip, how deep is it?
- `weakzone_plstrain = 0.5` and `pls1 = 0.5`: how strong is the weak zone at the start?

Predictions:
- The initial stress is lithostatic and isotropic: −ρgz in every direction, −135 MPa at 5 km
  (g = 10 m/s²).
- The plane of the weak zone meets the surface at x = 50 km (`weakzone_xcenter = 0.5`,
  `weakzone_zcenter = 0`) and dips 60° toward decreasing x (`weakzone_inclination = -60`): its
  centreline is x = 50 − d/√3 km at depth d. Only the segment at 5–10 km depth is seeded
  (`weakzone_depth_min`, `_max` are fractions of `zlength`), from x ≈ 47.1 km at 5 km to
  44.2 km at 10 km. So the seed lies west of the centre, and the intercept at x = 50 km is the
  extension of the plane, not part of the seed. The initially weakened elements have a mean x
  near 45.6 km.
- The weak zone starts fully softened, at c = 4 MPa, against 44 MPa around it.

## Stage 4. Boundary conditions

Questions:
- `vbc_x0 = 1`, `vbc_x1 = 1` with values −1e-9 and 1e-9: what moves, at what speed, and in which
  direction? How much will the layer have extended at 50 kyr?
- The bottom has `vbc_z0 = 0`, free. Why does the layer not sink? (`bc.has_winkler_foundation`)
- The top is free, without water loading. What does `surface_process_option = 1` with
  `surface_diffusivity = 1e-7` do to a fault scarp?
- As the walls move apart, how fast does the horizontal compression decrease? (Use E and ν
  from stage 2.) What sign will that change have in DES output?

Predictions:
- The walls move outward at 1e-9 m/s each, so the total extension rate is 2e-9 m/s (6.3 cm/yr).
  At 50 kyr the layer is 3.16 km longer.
- A Winkler foundation supports the bottom with an isostatic restoring force, on by default.
- Diffusion smooths topography. With κ = 1e-7 m²/s it acts over √(κt) ≈ 400 m in 50 kyr, so it
  rounds the scarp but does not remove it.
- With the vertical stress fixed by gravity and no strain out of plane, the horizontal
  compression decreases at E/(1 − ν²) times the strain rate: 80 GPa × 2e-14 1/s ≈ 50 kPa/yr.
  In DES output σxx rises toward zero at that rate.
- Combining this with stage 2: yielding needs the horizontal compression to decrease by
  (2/3)ρgz + 2c/√3. That is 51 MPa in intact rock at the surface (after about 1.0 kyr), 95 MPa at
  the top of the weak zone at 5 km (1.9 kyr), and 141 MPa in intact rock at 5 km (2.8 kyr). So a
  thin surface layer yields first, everywhere, and the weak zone then takes over.

## Stage 5. Numerical controls

Background: the reading list's *The method*: Cundall and Board (1988), Poliakov et al. (1993),
Choi et al. (2013).

Questions:
- DES solves a quasi-static problem with an explicit, dynamic method. What does
  `inertial_scaling = 1e5` do, and why may it not be too small or too large?
- DES takes dt = 0.5 h_min / (V_max × `inertial_scaling`), with h_min the smallest element
  length and V_max the largest boundary speed. Estimate dt and the number of steps to 50 kyr.
- What happens to dt when the mesh is rebuilt around a fault?
- `quality_check_step_interval = 500`, `remeshing_option = 1`: what is checked, and what does
  option 1 do to the bottom?
- `is_outputting_averaged_fields = no`: what will the strain rate in a frame be, and why might it
  flicker from frame to frame?

Predictions:
- Scaling the inertia lowers the pseudo wave speed to c = 1e-9 × 1e5 = 1e-4 m/s, which allows a
  long time step. The boundary speed must stay much smaller than c (here by 1e5) for the
  solution to remain quasi-static. The step scales as 1/`inertial_scaling`: a smaller factor
  gives longer steps but more inertia, and a larger one is closer to quasi-static but slower.
- With h_min ≈ 600 m, dt ≈ 0.5 × 600 / 1e-4 = 3e6 s ≈ 0.1 yr: about 16,000 steps per 1.5 kyr
  frame and 5e5 steps to 50 kyr if the mesh did not change.
- Remeshing puts small elements along the fault, h_min falls and dt with it: the step count is
  set by the smallest element, not by `resolution`.
- Every 500 steps the mesh quality is checked, and a poor mesh is rebuilt. Option 1 moves the
  bottom nodes back to the initial depth.
- The frame holds the strain rate of a single step, which carries the numerical noise of the
  explicit method, so it can vary from frame to frame even when the fault slips steadily.

## Stage 6. Run and compare

Have the user run `./dynearthsol2d core-complex.cfg` (`modelname = result3`), then open the
frames `result3.save.NNNNNN.vtkhdf` in ParaView or read them with `h5py`: `plastic strain`,
`plastic strain-rate`, `coordinate`, `time_yr`. Check each prediction against the frames before
discussing it.

Questions:
- Where is the layer yielding at 1.5 kyr, and at 3 kyr? Does this match the stage 4 estimate?
- What dip does the fault take? Is it the 60° of the weak zone? Why or why not?
- Would a finer mesh change the dip? Predict first, then test it with the seed width held fixed.
- What are the fault's slip and throw at 50 kyr, if it takes all the extension? Compare with
  the topography.
- Why does the footwall rise, and not only the hanging wall drop?
- What is the peak plastic strain at 50 kyr? What would it be with elements six times smaller,
  and why?
- Is there deformation away from the main fault?

Run:

| Quantity | Run |
| --- | --- |
| Length of the layer at 50 kyr | 103.16 km (3.16 km of extension) |
| Decrease in horizontal compression at 4–6 km depth by 1.5 kyr | 76 MPa (about 51 kPa/yr): mean σxx from −135.8 to −59.8 MPa, Δσxx = +76 MPa |
| Yielding at 1.5 kyr | the whole top kilometre, across the full width; nothing below 3 km |
| Yielding at 3 kyr | localized at x = 40–54 km, from the surface to the base of the layer |
| Fault dip (method below) | 50–53° at 3–15 kyr, 46° at 25 kyr, 42° at 50 kyr |
| Topography at 50 kyr | footwall +1.36 km at x ≈ 54 km; hanging wall −1.51 km at x ≈ 50.5 km |
| Peak plastic strain at 15 / 50 kyr | 1.67 / 2.82 |
| Off-fault yielding | east of x = 55 km after about 10 kyr; plastic strain stays below 0.55 there |
| dt | 0.093 yr at the start, 0.040 yr after the first remesh, 0.010–0.018 yr from 10 kyr on |
| Steps to the first frame / to 50 kyr | 16,108 / 3,396,491 |
| Elements at 0 / 50 kyr | 721 / 1,104 |

Expected answers:
- The yielding sequence follows stage 4: a thin layer at the surface first, then the weak zone,
  where the fault forms through the whole layer by 3 kyr.
- The fault starts at about 50°, not the 60° of the weak zone, and flattens as it slips. With
  φ = 30° and no dilation (ψ = 0), the Coulomb orientation is 45° + φ/2 = 60° and the
  orientation for a non-dilatant band 45° + ψ/2 = 45°. Numerical bands in a frictional material
  form between the two, near the intermediate angle 45° + (φ + ψ)/4 = 52.5° (Cundall 1989
  found 52–54° for φ = 40°). With offset, the footwall flexes and the fault rotates to a lower
  dip (Buck 1988). So "about 50° at first, lower with offset" is the answer; 45° alone is not.
- Measure the dip the same way at every frame: in each 1 km depth bin from 0 to 8 km, take the
  centroid of the element with the largest accumulated plastic strain, fit x as a linear
  function of depth by least squares, and give the dip from horizontal.
- The mesh question has no required answer. The angle can depend on the mesh and on the size of
  the weak seed in elements: Kaus (2010) reaches the Coulomb angle only when the seed spans at
  least 5–10 elements. But `weakzone_halfwidth` is in units of `resolution`, so a finer mesh
  alone also narrows the seed. To test the mesh, scale `weakzone_halfwidth` up by the same
  factor that `resolution` goes down. At 3 kyr, measured this way: 50.7° at 1 km with a 2.4 km
  seed, 49.6° at 500 m with a 1.2 km seed, and 48.6° at 500 m with a 2.4 km seed. Neither
  finer run was steeper at that time. Accept whatever trend the user's measurements support,
  and ask them to explain it.
- With all 3.16 km of extension on a fault of mean dip near 47°, the slip is about 4.6 km and
  the throw 3.4 km. The relief at 50 kyr is 2.87 km, smoothed by surface diffusion and shared
  with off-fault deformation.
- The footwall rises because unloading by the fault is compensated isostatically by the Winkler
  foundation, and the layer flexes (Turcotte and Schubert, *Elasticity and Flexure*).
- With slip of a few km over a band 1–2 elements wide, the plastic strain reaches a few units.
  The same case at `mesh.resolution = 166.667` reaches a peak plastic strain of 7.3–8.0 at 50 kyr in three runs:
  a softening band is as narrow as the mesh, so its strain grows as the mesh is refined
  (Duretz et al. 2019). A finer mesh can also change the fault pattern, not only the peak
  strain: the band weakens over an offset of about `mat.pls1` times its width, and Lavier et al.
  (2000) show that this offset decides between one long-lived fault and a series of short ones.
  With `pls1 = 0.5`, the offset is about 1.5 km at 1 km resolution and 0.25 km at 167 m.

Close the session by asking what the user would change to make a second fault form, or to make
the fault rotate to a low angle, and what they predict. Lavier et al. (2000) is the reference
for the first, Buck (1988) for the second, and Buck (1991) for the setting.
