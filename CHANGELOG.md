# Changelog

All notable changes to DynEarthSol are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project aims to
follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Entries are grouped by theme rather than by pull request; each references the
pull request that carries the detail. An entry is one or two sentences on what
a user of the code notices -- a parameter, a result that moved, a build that
now works -- not on how; mechanism and evidence stay in the pull request.
Changes with no effect on users of the code -- CI workflows, repository
metadata, release plumbing -- are not listed.
For a release, the full auto-generated list of merged pull requests is in its
[GitHub release notes](https://github.com/GeoFLAC/DynEarthSol/releases).

## [Unreleased]

### Added

- Share local intervals between Darcy mass and heat fluxes and reuse slow conductive fluxes.

- Allow local rate-and-state updates on a fixed mesh with explicit local stepping.

- `control.has_local_time_stepping` lets explicit waves take smaller steps on fixed and moving meshes.
  It includes linear Biot and finite-density pressure feedback, mixed stress and opening pores. The default is off.

- `control.hydrostatic_density` balances a reference density column in the stress, body force and boundary loads.

- MPI supports a rigid top platen (`bc.vbc_z1 = 8`) across partition boundaries.
- Force-balanced stress remapping now tests the force residual in the free directions, including shared platen motion.

- `mesh.repair_after_mmg` checks shape and size after MMG in every material model. Boundary nodes, sealed wetting fronts, material contacts and directionally sized regions stay fixed.
  Repair and optional minimum-altitude recovery (`mesh.mmg_recover_altitude`) use the same volume margin as the MMG retry check.

- `mesh.mmg_local_repair` can repair isolated defects before MMG while preserving connectivity, material boundaries and directionally sized cells.
  The remesh summary reports `New mesh (local repair)` when this succeeds without MMG.

- `mesh.conservative_mass_remap` lets dry mixtures conserve solid mass and sensible heat together during remeshing.

- MMG can refine by temperature difference and bulk density contrast, alone
  or together with plastic strain. Size recovery allows coarsening after a
  front passes. Plastic strain remains the default.
- `compare.py --all` and `make cmp FRAME=--all` in `benchmarks-cores/` compare
  every number of every output file of two runs, and any difference is a
  failure. `doc/cpu-gpu-comparison.md` shows how to compare a CPU and a GPU
  build ([#282]).
- An optional agent skill, `skills/des-guided-setup`, for students and new
  users: the user builds a case in stages and predicts what each cfg value
  does, and the agent questions and checks the predictions against the run.
  It builds on Jane Street's `socratic-tutor` skill and comes with a reading
  list by stage and a walkthrough of `examples/core-complex.cfg` ([#208]).
- Experimental Duvaut-Lions rheology types `elasto-duvautlions`,
  `elasto-visco-duvautlions` and their `-rate-state-friction` variants relax
  the plastic return over the per-material `mat.duvaut_lions_time` tau, a
  numerical regularization that gives a softening shear band a width set by
  tau and reduces its dependence on the element size; `examples/core-complex-dl.cfg`
  shows how to choose tau and the mesh. tau = 0 reproduces the plastic types.
  In `elasto-visco-duvautlions`, the Maxwell stress may lie outside the yield
  surface, but not farther than the relaxed stress; where the plastic return is
  rejected the run stops with exit 54, as without Duvaut-Lions ([#196]).
- OpenACC builds now accept all four Duvaut-Lions rheologies, with or
  without MPI. They use the same per-material relaxation time as CPU builds.
- The derived output field `reference-pressure` writes the reference
  pressure of each element below the frame's surface; at the start, the one
  the initial stress starts from ([#210]).
- Optional `mesh.is_restoring_bottom_every_step` (default no) puts a Winkler
  bottom back on z = -`mesh.zlength` in every step: rock crosses the bottom,
  which no longer drifts or causes a remesh. It needs `mesh.remeshing_option` 1
  or 13 and is not available with hydraulic diffusion, the viscous rheology or
  MPI ([#258]).
- Optional high-pass mass damping (`control.has_highpass_damping`, default off)
  removes the strain-rate noise that slipping faults radiate in quasi-static
  runs. The damping rate is derived from the model unless set; the averaging
  time `control.highpass_averaging_time` must be set. The startup line prints
  the factor by which slow motion, gravity-driven adjustment included, is
  slowed. It is refused with `control.use_global_velocity_scaling`, and so
  with every RSF rheology ([#137]).
- Finite-density flow now supports surface diffusion on moving meshes.
  Erosion exports the local water and heat. Deposited sediment enters
  at local pressure and temperature with its initial porosity. With several
  materials, DES turns on `mesh.conservative_material_remap` and refuses an
  explicit `false`.
- `control.has_local_time_stepping = yes` lets each region take its own
  explicit steps. The default `no` keeps the existing step limits and
  explicit Euler pressure update. `control.hydraulic_dt_multiplier` now
  defaults to 1 whether omitted or written: this keeps the global diffusion
  limit. Set it to 0 to request automatic hydraulic timing with local stepping,
  finite-density explicit hydraulic coupling and `control.fixed_dt = 0`.
  Constant prescribed hydraulic flux is accumulated on local clocks;
  time-dependent hydraulic boundaries, wells and point sources are rejected.
  With saturated linear Biot storage, slow elements can reuse their flux for
  two explicit pressure substeps. Retention and dual-porosity exchange keep
  synchronized pressure updates. For finite-density flow, slow nodes count
  prescribed water flux and its sensible heat over the same interval.
  Mechanics still chooses the outer interval from the coupled wave limit
  and the other active limits. The finite-density solver can
  use stabilized RKL2 stages and local clocks. Local clocks can
  synchronize early when a pore first fills.
  Disconnected saturated regions can use separate exponential responses
  within the same mechanical step. Large connected regions can use
  Chebyshev sweeps over neighboring nodes to avoid storing a dense
  pressure response. Near hydrostatic balance, saturated regions can
  take fewer pressure updates without changing the Darcy flux law.
  Automatic stepping weighs the work of each pressure solve against
  the cost of repeating the flow update.
- Increasing `control.hydraulic_dt_multiplier` above 1
  lets the automatic mechanics step span several hydraulic substeps within
  the pressure solver's diffusion limit. Values above 1 require hydraulic
  diffusion and `control.fixed_dt = 0` ([#197]).
- Prescribed-pressure faces can use `bc.hbc_reference_depth_*` to specify
  reservoir pressure at a reference depth in metres below `z=0`. The pressure
  at each boundary node follows its current depth ([#209]).
- Elastic stiffness, Maxwell viscosity, intrinsic permeability and thermal
  conductivity can be anisotropic with independent coefficients for each
  material. TI inputs share a fixed symmetry axis within each material and
  can specify a different axis for each material ([#186]).
- A side's velocity boundary condition can be given as letters, one per
  component of the side's frame (outward normal, then two tangents): `v` holds
  the velocity, `t` applies a traction (Pa) and `f` leaves it free, with one
  value per letter in `vbc_val_*`, for example `vbc_x0 = vff` and
  `vbc_val_x0 = [1e-9, 0, 0]`. A free normal carries the side's support: the
  lithostatic pressure beyond a side wall, the Winkler foundation on z0 and
  water loading on z1, which then need `f` for the normal. A normal traction is
  the whole normal traction, without the support, so `t` with 0 is a
  traction-free side under gravity. A traction is per unit of the facet's
  actual area: on a facet tilted by θ it gives 1/cos θ times the vertical load
  of `stress_bc_z1 = 3`, which is per unit of map area. In 2D a held x0 normal
  in letters tapers over the bottom shear zone whatever the other component,
  where of the codes only 3 does, so with `bottom_shear_zone_thickness > 0`
  `vbc_x0 = vf` differs from code 1. The integer codes still work, and the log
  lists each side's resulting conditions at startup ([#146]).
- Experimental `mesh.conservative_plstrain_remap` and
  `mesh.conservative_radiogenic_remap` transfer accumulated plastic strain
  and volumetric radiogenic power over old and new cell intersections.
  Newly added volume starts with zero plastic strain and uses its prescribed
  or interpolated heating.
- Experimental `mesh.conservative_material_remap` keeps the solid volume of each
  material and the pore volume through remeshing, and checkpoints save the
  `material volume fractions`. Each cell that holds more than one material is
  cut by planes into one region per material, with normals fitted to the
  neighbor fractions (LVIRA), so that a contact stays about one cell wide
  through repeated remeshing. `mesh.remesh_bottom_material` sets the material
  added beneath a restored bottom. A phase change moves each converted marker's
  share of its material's volume in its cell, and surface deposition adds
  `mattype_sediment` to the cell it enlarges.
- Experimental `mesh.conservative_temperature_remap` corrects sensible heat
  near changed cells and reports residuals left by local bounds. Nodes
  supported entirely by unchanged cells keep their interpolated temperature.
  Set `mesh.remesh_bottom_temperature` and optionally
  `mesh.remesh_bottom_reference_depth` to prescribe the basal
  inlet temperature and its adiabat. With `bc.tbc_adiabatic_*`, a fixed
  temperature face uses the adjacent materials to evaluate its profile at the
  current depth. Adiabatic faces meeting at a node share one facet-weighted
  material gradient. For `ic.temperature_option = 3`, enabling
  `bc.tbc_adiabatic_z0` also applies the face reference and asthenosphere
  properties to the initial mantle adiabat and can move the initial
  asthenosphere material boundary ([#188]).
- With fixed porosity, linear Biot and Richards flows now recover water
  content and the fixed-stress buffer on local patches after remeshing.
  Prescribed face values are reapplied and the immobile reservoir's
  content is recovered by cell ([#209]).
- Experimental `mesh.force_balanced_stress_remap` for explicit runs without PT. The
  correction starts from the overlap-weighted stress and uses the default
  stress remap outside the old mesh. It matches the force target on free
  velocity components after removing the force residual along allowed rigid
  motions. Mohr-Coulomb and tension yield limits apply to plastic rheologies,
  with the hydraulic pore-pressure shift used by the constitutive update when flow is on.
  The correction starts on patches of rebuilt cells and adds up to three
  layers of neighboring cells where needed. The log reports unresolved
  force mismatch, the residual along allowed rigid motions and the platen
  resultant. The Frobenius metric matches the yield projection and is
  independent of the local constitutive stiffness.
- `bc.consistent_pressure_load` integrates water, Winkler and side-support
  pressure against nodal shape functions at every timestep, including across
  remeshing. Water loads are clipped at the waterline.
- Material-following monitor points use `monitor.point_type` (`particle` or
  `grid`), retain their exact checkpoint location, and preserve CSV histories
  through restart. `monitor.remesh_output` selects before/both remesh rows;
  CSVs identify regular, pre-remesh and post-remesh states in a final `row` column
  ([#135]).
- Native and HDF5 frames include nodal `displacement = coordinate - coord0` ([#135]).
- Experimental CPU MPI timestep kernels, enabled with `make usempi=1`, in separate
  `dynearthsol2d.mpi` and `dynearthsol3d.mpi` executables. Temperature, mechanics,
  geometry, mass and timestep bounds use compact spatial partitions with neighbor
  halo exchanges. Ownership is rebalanced after every MMG remesh; the log reports
  element, node, marker and ghost loads. Rank zero retains the
  global mesh for MMG, phase changes, marker/surface management and output.
  Individual marker records stay on rank zero; compute ranks keep material counts.
  Both PT relaxation methods, including initial equilibrium and failure rollback,
  use the distributed compute meshes and collective convergence checks.
  CPU halo and solver regression checks accompany the backend;
  see `doc/mpi.md`. The `.manifest` and the start report record the MPI layout
  in `[runtime.mpi]`: ranks, nodes, ranks per node, threads per rank, MPI thread
  level and MPI library.
- Experimental NVIDIA GPU MPI executables (`usempi=1 openacc=1`) advance compact
  timestep fields with one device per rank and pinned host staging for halos.
  Root CPU mesh management handles MMG and remapping. GPU identity, full-field,
  checkpoint and restart checks accompany the backend;
  scientific equivalence and speedup must be verified for each workload.
- MPI interior-node/halo overlap for thermal, force and mass assembly. Mesh
  checks collect geometry only, and inactive serpentinization/monitor paths
  avoid unused collections. Per-rank operation and
  communication profiles expose rank loads and halo traffic.
  Shared SoA halo packers have explicit OpenACC host/device test modes; host
  checks alone do not verify full GPU solver behavior or NVLink transport.
- MPI builds (`usempi=1`) require METIS 5 and partition every mesh with it,
  using shared-node connectivity and a communication volume objective; meshes with
  no more elements than ranks use recursive coordinate bisection, and a one-rank
  GPU run keeps every element on its rank.
- The saturated fluid-content check includes the pending PT pressure increment
  when integrating from a checkpoint.

- A coupled inflow/drainage column checks fluid content from pressure and
  strain, quantifies the PT coupling lag, and verifies water budgets through
  adaptive GVS timesteps and exact restarts against an analytical reference.

- A rigid frictionless top platen (`bc.vbc_z1=8`) and normal surface stress
  on arbitrary facets (`bc.stress_bc_*=4`) support Mandel and Cryer
  consolidation benchmarks.
- Groundwater heat advection uses the Darcy flux and subcycles the thermal update. Conduction
  uses one update per physical step, with substeps for coupled thermal runs
  whose prescribed timestep exceeds the explicit conduction bound. Advection
  uses the form rho_f c_f q . grad T with the reference fluid capacity and
  omits the sensible heat associated with changes in stored water. In
  `[heat_source]`, a positive `num_points` enables the `point_*` inputs.
  Coordinates are in metres. Positive rates or amounts supply heat and
  negative values remove it.
- Thermal pressurization couples pore fluid and solid expansion to the
  pressure update. Enable Boussinesq Darcy buoyancy with
  `control.has_darcy_thermal_buoyancy` (default off). The timestep controls
  checkpoint schema records the thermal advection and buoyancy flags.
  Version 1 checkpoints load with both flags disabled in the saved controls.
- `control.has_shear_heating` accumulates accepted viscous, plastic and
  frictional work for the next thermal solve. Viscous heat uses the same
  interval as the constitutive update and the same mode viscosities for TI
  Maxwell. With saturated poroelastic feedback,
  plastic pressure work uses `mat.failure_pressure_coeff`. Negative work of an
  accepted return is reported and adds no heat. Checkpoints and remeshing carry
  pending heat with the mechanical state. Eh Tan co-authored the shear-heating
  design ([#88](https://github.com/GeoFLAC/DynEarthSol/pull/88)).
- The `[fluid_source]` section configures wells and point sources. Positive
  rates inject and negative rates extract. Point sources support signed
  rates or total amounts and exact partial-step schedules. Contributions at
  prescribed-pressure nodes enter the boundary reaction.
- Explicit hydraulic transport supports independent face values
  (`bc.hbc_val_*`) and period tables (`bc.num_hbc_period_*`,
  `bc.hbc_period_*`) for prescribed pressure or flux, and a checkpointed
  fluid balance. Large fixed timesteps use stable hydraulic substeps.
  If too many substeps are needed, the run stops with exit 52.
- `ic.pore_pressure_option` selects hydrostatic pressure with optional excess
  pressure, linear pressure, or uniform pressure. `ic.pore_pressure_value`
  sets the uniform pressure in Pa.
- `mat.dual_porosity_storage` and `mat.dual_porosity_exchange` add an immobile pore reservoir
  whose pressure is saved through checkpoint continuation and remeshing.
  The exchange substep bounds the full coupled pressure operator.
- `control.porosity_evolution_option=1` evolves Biot porosity. `mat.permeability_evolution_option` selects
  Kozeny–Carman or power-law permeability, with the power set by
  `mat.permeability_exponent`. The current porosity and permeability are output.
  With linear Biot storage, 1/M uses the initial porosity throughout the run.
  In linear-storage runs, grain thermal expansion enters the porosity update
  whenever temperature evolves.
- Remeshing transfers pore volume by cell overlap and balances linear Biot
  content and the fixed-stress buffer on each connected patch. This fixes
  a bug where remeshing with evolving porosity and linear Biot
  storage interpolates pressure and porosity without conserving fluid content.
- MPI supports evolving porosity and permeability, pore recovery, finite-density
  flow, thermal pressurization, shear heating, Darcy heat transport and
  buoyancy, heat sources, injection temperature and Darcy flux output.
- `mat.reference_porosity` gives one measurement state for the drained
  moduli, Biot coefficient and intrinsic permeability. The initial porosity
  defaults to that state. In finite-density runs, calibrated isotropic
  materials now follow spherical modified DEM at the current storage
  porosity. This changes pressure and stress even for existing inputs
  that use the initial porosity as their measurement. Restart requires
  the same frame law. The legacy `mat.permeability_reference_porosity`
  still calibrates permeability alone. Intact solids without a porous
  measurement use ordinary spherical DEM, including shear softening.
  Mixed elements evaluate saturated and unsaturated hydraulic resistance
  at the transport porosity and weight retention by current pore volumes.
- Deposition and finite-density remapping stop with exit 50 when the
  receiving material cannot represent the transferred host pore volume
  within roundoff ([#207]).
- OpenACC restarts wait for reconstructed volumes before placing a new
  heat source ([#207]).
- Initially intact solids can open, fill and compact with finite-density
  water and heat in explicit and pseudo-transient runs. Remeshing transfers
  water and pore volumes locally on moving meshes.
  Set `control.porosity_evolution_option=2`
  to let only plastic deformation change transport porosity while preserving
  elastic water storage. As pores close, compaction and negative dilation
  angles now tend to zero. With evolving porosity, positive shear dilation
  is bounded by friction and fades at `mat.critical_state_porosity`, estimated
  from the dilation curve by default. After compaction, nonnegative
  weakening laws can dilate again past `pls1` without restoring strength.
  Restart converts stored strains at fixed pore
  volume and checks the saved water mass ([#207]).
- With finite-density water and an evolving elastic frame, recoverable
  shear now changes pore storage and stress in both explicit and
  pseudo-transient (PT) steps, including after first opening. PT
  evaluates each trial at fixed pressure and applies the pressure
  correction once after transport.
  A restart preserves whether the correction has been applied ([#207]).
- With finite-density water, partial saturation now enters skeleton
  loading and pore strain through the integral of total saturation.
  Density and flow still use liquid pressure. Regenerate finite-density
  checkpoints made with a retention curve before this change. Saturated
  and linear-storage checkpoints retain their previous law ([#207]).
- `mat.pore_recovery_time` lets plastic volumetric strain recover its Biot
  porosity contribution. The additional pore content controlled by
  `mat.failure_pressure_coeff - mat.biot_coeff` remains in the state.
- `control.fluid_mass_option=1` evolves finite-density water mass and
  retained sensible heat. It supports evolving porosity with isothermal
  retention and saturation-dependent Darcy flow. Output reports physical water
  and the numerical fixed-stress buffer separately. The buffer carries sensible
  heat at the local fluid temperature during transport and remeshing.
  The `fixed-stress energy balance` output reports the buffer's stored heat
  change and any numerical reset at prescribed-pressure boundaries.
  Remeshing distributes each
  rebuilt cell's overlapped water, solid mass, heat capacity and sensible heat
  over its nodes using the receiving fluid and solid state. It recovers pressure
  and temperature at those nodes and records exchange with prescribed
  boundaries. Hydrostatic initialization uses the
  compressible fluid equation of state.
  Finite-density remapping owns its heat budget and requires
  `mesh.conservative_temperature_remap=false`.
- Richards transport uses the pore saturation law selected by
  `mat.pore_saturation_option` (van Genuchten–Mualem, Brooks–Corey–Burdine or
  Gardner) for each material, with `mat.pore_saturation_alpha`, `_n` and
  `_residual`; output adds `pore saturation` and `effective pore saturation`.
  Saturation enters Bishop effective stress and the partly saturated bulk
  weight. `ic.hydrostatic_head` sets the initial hydrostatic water table.
  Remeshing conserves water content, which is the saturated Biot content where
  every node is wet, and reports domain exchange and prescribed-pressure
  reactions. In a mixed element, each material holds water in proportion to
  its pore volume, and the materials pass water in series. With physical
  inertia (`control.is_quasi_static = no`), the nodal mass carries the pore
  water at the current saturation. A run stops when a phase change would alter
  the saturation at a node's pressure, or when an undrained initial load
  leaves a node below a saturation law's air-entry pressure. The experimental
  `mat.pore_saturation_storage_option = 1` keeps the fluid storage of the
  pores only in their water. Partly saturated flow runs under MPI.

- Vertical rate-controlled wells in `[fluid_source]` share one period table
  that scales every rate. Screens and point sources move with the
  material and restart from their saved locations. After a remesh cuts a
  screen, the log reports the retained fraction and the in-domain length
  carries the prescribed total rate. A screen with no in-domain length
  stops with exit 51.

- A thickness-averaged Biot pumping reference covers finite well/domain
  radii and compressible fluid and grains, with standalone NumPy/SciPy checks.

- Analytical comparisons report pressure and settlement for 2D/3D Terzaghi
  consolidation. Two-well checks verify small-strain superposition and
  scheduled-volume closure. See `benchmarks/poromechanics/README.md`.

- Infiltration, Bishop stress and gravity drainage checks enforce pressure,
  settlement and fluid balance error limits against independent reference
  solutions. With `--check-convergence`, the Bishop column and drainage
  checks also refine the mesh and the timestep separately. Pore saturation
  laws in their saturated range must reproduce saturated flow bit for bit.

- Independent Theis analytical benchmark reference for pumping, injection,
  rate changes and shut-in, with standalone checks requiring NumPy/SciPy.
  Executable pumping/recovery and superposition comparisons are described
  in `benchmarks/poromechanics/README.md`.

- PT save files expose the accepted projected undamped `PT residual force`
  separately from the legacy damped `force`; `examples/pt-elastic-load.cfg`
  demonstrates both PT options in 2D and 3D.

- Physical-step PT trial/commit mechanics with projected undamped-force
  convergence, rollback on failure, and optional adaptive dynamic relaxation
  (`control.PT_option=1`; the default remains 0). See `doc/pt-solver.md`.
- Optional `control.PT_use_running_scale` convergence history, including
  restart persistence and exclusion of the first post-remesh scale update.
- A Docker image with GoSPL coupling: `GOSPL=1 ./build.sh` ships the conda
  environment, gospl_extensions and a 3D executable ready to run ([#96]).
- Contributor documentation: `CONTRIBUTING.md` (renamed from `DEVELOPING.md`)
  with commit-message guidelines and an AI-usage policy, pull request and issue
  templates, and `AGENTS.md` for coding assistants ([#96]).
- Rules in `CONTRIBUTING.md` for code comments, source files and classes,
  which also keep history out of the docs; `AGENTS.md` asks coding assistants
  and AI reviewers to follow them ([#129]).
- Frames embed their step, counts and time, so a run restarts and is read
  without its `.info` index; `utils/recreate_info.py` rebuilds the index ([#96]).
- Provenance records: the executable embeds its build identity, each run writes
  `<modelname>.manifest` (build, host, device, threads, and how the run ended),
  and each frame and checkpoint names the build and machine that wrote it.
  `doc/provenance.md` describes the fields ([#97]).
- `2vtk.py -g` converts a restarted model's whole series, found through the
  runs' `.manifest`, and links the earlier frames under the model's name; the
  new `-hdf` writes updated `.vtkhdf` copies, and `-u` and `-hdf` list the
  frames in a `.vtkhdf.series` for ParaView ([#97]).
- With `mesh.mmg_remesh_pin_surface = false`, MMG can redistribute nodes
  on the top and bottom away from side walls and recover element sizes at
  the top. Existing boundary constraints remain the default.
- Conservative MMG remeshing (`usemmg=1`) in 2D and 3D: a remesh keeps most
  quiet elements (not yielding, distorted or tiny) as they are, so it no longer
  diffuses the far field, and a yielding band keeps its plastic strain ([#95]).
- With `remeshing_option = 13`, material entering through a restored side wall
  (all four walls in 3D) takes the wall's temperature, layering and radiogenic
  source, and with MMG the mesh along those walls is kept at about `resolution`
  ([#95]).
- A VirtualTopology grid: a background grid that bins markers by cell, so a
  rule can ask which material lies below a marker. It is rebuilt at each
  quality check and after each remesh, ends below the deepest mantle that can
  serpentinize, and checkpoints carry it, so a restart continues with the same
  grid ([#110]).
- `mat.phase_change_option = 3`: geoflac's subduction phase changes (eclogite,
  mantle and serpentinite, chlorite-out, the sediment chain), read with the
  depth below the current surface and the element mean stress or, with
  `mat.phase_change_pressure_option = 1`, the reference lithostat. Mantle
  serpentinizes above wet crust (oceanic crust, sediment or sedimentary rock)
  that the VirtualTopology grid finds, down to `mat.serpentinization_max_depth`;
  a grid cell is wet crust above `mat.wet_crust_fraction_threshold` of its
  markers. `examples/subduction.cfg` runs it ([#110]).
- Initial conditions from a [Geodynamic World Builder](https://geodynamicworldbuilder.github.io/)
  world (`ic.gwb_filename`, build with `usegwb=1`): option 936 of
  `ic.temperature_option`, `ic.mattype_option` and `ic.weakzone_option` takes
  the temperature, each marker's material (GWB composition *i* is mattype *i*)
  and a weak zone in the world's faults from it, uniform or, with
  `ic.gwb_fault_is_gaussian`, a Gaussian across each fault; `examples/gwb-*.cfg`
  show all three ([#117]).

- The Docker images build `usemmg=1` and `hdf5=1` in the container, offline
  (`--network none`), and `docker run` mounts `./runs` for results, written as
  your uid ([#119]).
- The GoSPL image's executable is built with `usemmg=1`, and
  `CXXVERSION=clang-14 GOSPL=1 ./build.sh` builds a GoSPL image with clang,
  and `build.sh` reads a layer cache that CI publishes on ghcr.io, so it does
  not rebuild the compilers and the conda environment, unless that cache was
  built from another `Dockerfile` or `ubuntu:22.04` ([#119]).
- `2vtk-legacy.py` converts des-binary frames, and `utils/convert_checkpoint.py`
  turns a des-binary checkpoint, or one from a build without MMG, into a
  `.vtkhdf` checkpoint that restarts ([#145]).
- A CI workflow builds DES at the last five merges to master and checks that
  the current tools and DES still convert and restart their output ([#145]).
- A CI workflow reruns a run of *macOS build*, *OMP g++ matrix* or *C++20
  compatibility*, up to three times, when every failed job failed because no
  runner took it or its container pull failed ([#164]).
- Prescribed fault slip, `[slip_source]` section: `slip_source.slip_option = 1` puts the
  slip of one rectangular patch (a segment in 2D) set by `slip_source.patch_*` into
  the band of elements within `slip_source.band_halfwidth` of it, as an eigenstrain
  ramped over `slip_source.slip_duration_in_yr`. The band's moment is exact on any
  mesh, and the log reports it. Off by default ([#172]).
- `slip_source.slip_option = 2` builds the patch from an earthquake's moment
  magnitude, hypocenter and mechanism, sized by Wells and Coppersmith (1994);
  `slip_source.slip_option = 3` reads a table of patches, which
  `utils/slip_source.py` writes from a USGS or SRCMOD `.fsp` finite-fault model.
  `benchmarks/prescribed_slip_okada` compares a patch with Okada's (1992)
  half-space solution: within 2% at a 1 km mesh. CPU and GPU MPI builds
  support all prescribed-slip options ([#172]).
- `sim.has_separate_marker_file = yes` writes each frame's markers to
  `modelname.marker.NNNNNN.vtkhdf`, with the frame's time, step and provenance;
  a restart reads either layout and stops with exit 22 on a marker file of
  another write; `2vtk.py -u` and `-hdf` list these files in
  `modelname.marker.vtkhdf.series` ([#165]).
- `sim.has_derived_fields = yes` writes the fields of `sim.derived_fields`
  (invariants, tensor components, principal stresses, …) into each frame, so
  ParaView shows them without `2vtk.py`; `2vtk.py -o` calculates them again
  ([#165]).
- `sim.derived_fields` takes `darcy-flux`: the frames hold the element Darcy
  flux `darcy flux` (m/s) at the frame's state, q = −(k·kr/μ_f)(∇p + ρ_f g e_z).
  With `control.fluid_mass_option=1`, ρ_f is the element mean of the nodal
  densities from the equation of state.
  It needs `has_hydraulic_diffusion` ([#202]).
- A run restarts from the frames that `sim.has_output_during_remeshing` writes
  before and after a remesh ([#165]).
- `sim.is_waiting_for_full_window` (default `no`): with averaged output, regular
  frames after a restart between mesh checks and the run's end wait for a mesh
  check that ends a full window, so that every regular frame holds averages.
  The run may then go a window or more past `max_steps` or `max_time_in_yr`
  ([#165]).
- `ic.temperature_option = 91` interpolates to the nodes a temperature given at
  the nodes of another mesh: `ic.Nodes_filename` lists its nodes,
  `ic.Connectivity_filename` its elements (node numbers counted from 0, in
  either orientation) and `ic.Temp_filename` one temperature per line, in the
  order of the nodes; blank lines and lines starting with `#` are skipped.
  A point outside the source mesh uses its nearest node, and a warning gives the
  number of such points and the largest distance to that node. It
  stops with exit 12, naming the line, node or element, when a line does not
  hold the numbers it needs, the temperature file does not hold one
  temperature per node, a file has no nodes or elements, a node number is out
  of range, a node is in no element or an element has no area or volume, and
  with exit 20 when a file does not open ([#167]).
- `--list-fields` prints every field with the steps in which it can change, the
  calls that change it, which file saves it and how a restart gets it back, and
  the functions that a run must call.
  `doc/field-table.md` says how to add a field ([#242]).
- `make fieldcheck=1`, off by default and on in CI, stops a run with exit code 60
  if a frame, a restart or a remesh loses a field, a call is missing or out of
  order, a field changes in another step or call than those of its row, or a
  derived field is out of date. Every build warns if a restart meets a known gap
  ([#242]).
- A `git worktree`, or a clone of a local path, takes the submodules from
  there, so `make` needs no network. If GitHub does not answer, `make` stops
  after 30 seconds ([#272]).
- Every frame holds the cfg of its run (for a restart, merged with the
  parent's, with a note for each changed key), the default of every key and
  the build block. A restart prints each key that differs from the parent's
  cfg and each default that differs between the two builds, with a warning
  for a changed default that the run now takes. `utils/recreate_cfg.py`
  restores the cfg of a frame; `doc/provenance.md` describes the records
  ([#273]).
- Optional `sim.is_inheriting_frame_cfg` (default no): a restart cfg of a few
  lines takes the cfg stored in the frame and changes only the keys it sets
  ([#273]).
- `<modelname>.manifest` shows how far a run came and why it failed: a checklist
  of its stages, and after an error the exit code and the message. It also names
  the process and the Slurm or PBS job. `doc/provenance.md` says what to do after
  a failure in each stage ([#278]).
- A run creates a missing directory of `sim.modelname` ([#278]).
- `sim.max_walltime = [D-]HH:MM:SS` (default: no limit) ends a run before the
  limit of its batch job, with a frame of its last step. A restart from it goes
  on bit for bit as a run that never stopped, except the averages of the output
  window that the stop cut. `doc/provenance.md` has a Slurm script that restarts
  until the model is done ([#280]).
- `python utils/inspect_run.py <modelname>` says how a run ended or how far it
  is, whether its last frame holds NaN or Inf, and the frame to restart from;
  `--json` prints one line for a script ([#283]).

### Changed

- **Breaking.** Surface diffusion reports a mesh error (exit 42) if, after
  mesh motion, a segment has zero horizontal width in 2D or a triangle
  has nonpositive oriented projected area in 3D. An initially vertical
  segment can open during the first step ([#247]).
- `make nofma=1` is now a debug build that gives the same bits on the CPU and the
  GPU. It also works with g++ and clang++, is slower than before, and refuses
  `opt=3`. Before, it only turned off fused multiply-add in nvc++ builds
  ([#282]).
- `make nprof=1` and `nprof=2` builds take `log()`, `pow()`, `sin()` and `tan()`
  from the math library and no longer from tables, so they compute and time the
  same as other builds. Their results change in the digits that the tables had
  rounded ([#282]).
- `gospl_driver/README.md` explains how to give GoSPL its own thread count with
  `OPENBLAS_NUM_THREADS`: GoSPL's only threads are OpenBLAS's, which by default
  start as many as `OMP_NUM_THREADS`, and on the GoSPL example one BLAS thread
  was as fast as four ([#199]).
- Conservative remapping spends less time intersecting disjoint cells and
  searching for unchanged donors during dry heat and stress transfer.
- Automatic explicit mechanics now uses the dry elastic timestep with a
  correction for pore pressure stiffness and inertia. As porosity and Biot
  coupling vanish, the wave limit approaches the dry value. Coupled runs
  can take larger steps and remesh at different times. Prescribed timesteps
  are unchanged.
- **Breaking.** All materials share one pore fluid. Enter `mat.fluid_rho0`,
  `mat.fluid_alpha`, `mat.fluid_bulk_modulus`, `mat.fluid_visc` and
  `mat.fluid_heat_capacity` as numbers, for example `fluid_rho0 = 1000`.
  Lists, including `[1000]`, are rejected. If the old values differed by
  material, choose the properties of the transported fluid.
- Restart and remeshing allocate fewer marker lists. Restart reports an
  invalid element or material index before using it to index the mesh.
- **Breaking.** A surface process of your own
  (`control.surface_process_option = 101`, `custom_surface_processes()` in
  `bc.cxx`) sets the change of each top node in `surfinfo.dh`, in the order of
  `surfinfo.top_nodes` (by x), and no longer moves the nodes itself. The
  markers, the timestep and the remesh now take that change into account
  ([#241]).
- **Breaking** With `control.porosity_evolution_option = 2`, `porosity` now
  gives the physical pore fraction and `structural porosity` tracks the
  plastic history used for permeability. In older frames containing
  `storage porosity`, that field gives the physical fraction and `porosity`
  holds the plastic history. Restarts accept either layout ([#219]).
- The shear dilation limit is now `mat.critical_state_porosity`.
  Existing inputs can still use `mat.critical_porosity` ([#219]).
- **Breaking.** Frames hold the support of the free-normal side walls of a
  run with gravity, and their revision is 5.2. A frame of revision 5.1
  restarts directly while no side wall has a free normal, or without
  gravity; other earlier
  frames, and 5.1 frames with one, restart only after
  `utils/convert_checkpoint.py` (a direct restart stops with exit 22), and
  free-normal walls then take the support below that frame's surface, not the
  one its stress started from ([#210]).
- **Breaking.** Frames of runs with rate-and-state friction hold the earthquake
  in progress, and the revision of all frames is now 5.4. Earlier frames of such
  runs restart only after `utils/convert_checkpoint.py` ([#259]).
- **Breaking.** Frames hold the cfg, defaults and build records, and their
  revision is 5.5. Frames of 5.4 or earlier restart as before, without the
  comparison of defaults and without `sim.is_inheriting_frame_cfg` ([#273]).
- **Breaking.** A restart with GoSPL stops with exit 22 after its first
  coupling, and after step 0 from a frame that does not record the coupling (of
  an earlier revision, or of a run without GoSPL).
  `control.gospl_allow_inexact_restart = yes` allows it, with a warning
  ([#259]).
- **Breaking.** In 2D the root arrays `s1`, `s3` and `heat flux` hold two
  columns, as `velocity` does, and so do the 2D vectors that `2vtk.py -u`
  writes; ParaView's arrays keep three, the third a virtual 0 ([#204]).
- **Breaking.** Boundary-condition inputs that did nothing are refused with a
  message: side-wall codes that set no velocity component (other than 0 to 7;
  5 and 7 in 2D), negative `vbc_z0` without the Winkler foundation or
  `vbc_z1` without water loading (each support still sets its code to 0), and
  `stress_bc_*` of an unknown type or on a 2D y wall ([#146]).
- The velocities of side-wall code 6 now count toward the largest boundary
  speed, which sets mass scaling and the timestep. Results of
  `examples/oblique-rift-3d.cfg` change markedly: its timestep falls from
  2.64 to 0.398 yr. A restart refreshes the timestep and mass when the
  boundary speed changes. When a checkpoint lacks the recorded speed, the
  saved automatic timestep is capped at the current limit ([#146]).
- A restart with the run's velocity boundary conditions keeps the velocity of
  its checkpoint instead of applying them again, so it continues the run
  exactly, also at the edges of oblique (`n`) boundaries. One that changes
  them applies them at the nodes where they change, so that they hold from its
  first step; a node where the change has no effect, such as a side wall's
  normal value at its edge with an `n` boundary, keeps its velocity.
  Checkpoints record the velocity conditions in force at their time, tractions
  aside, with a layout version; older ones, and ones with another layout, apply
  them everywhere, as before ([#146]).
- A restart keeps the normals of the oblique (`n`) boundaries in the starting
  mesh, as the run itself does; checkpoints now carry them. It recomputed them
  from the mesh it restarted from, so a restart from a new checkpoint differs
  from one before wherever an `n` boundary has rotated since the start, and
  one that has bent, as code 1 can at its corners, no longer stops the restart
  with "boundary 6 is curved". Older checkpoints restart as before ([#146]).
- MMG skips the overlap search after remeshing when it has no frozen mesh
  entities to release. The mesh quality check still runs ([#171]).
- Reference-elevation transfer skips facet projections when a facet's distance bound
  rules it out ([#171]).
- **Breaking.** Remove `control.surf_depo_universal`, the rate of a deposition
  routine deleted in 2023, which nothing has read since; delete it from existing
  inputs. `--help` no longer lists `surface_process_option = 2`, which was never
  implemented. It, and any value other than 0, 1, 11, 101 and 102, now stops at
  input with exit 11, as do 11 in a build without GoSPL (exit 31) and 102 in 3D
  (exit 30); they used to stop at the first surface update, and a fixed-mesh run
  ended normally without any surface process ([#138]).
- For code built on DynEarthSol: the strength functions of `MatProps`
  (`plastic_props`, `plastic_props_rsf`, `piece_strength`, `strength_here`,
  `strength_piece`, `rsf_strength_piece`, `piece_strength_range`) return a
  `MatProps::Strength`, a `PlasticProps`, the `StrengthPiece` or the
  `StrengthRange` instead of filling `double&` arguments, and `PlasticProps` and
  `StrengthPiece` hold their strength in a `Strength` member. `Array2D` no longer
  has `steal_ref` (use a move), `at`, `reset`, `nullify`, the `view` overloads
  (use `view_const`), `ConstAccessor::subset` or the `element` alias. Results are
  unchanged ([#150]).
- **Breaking.** Remove `monitor.remesh_rebind_mode`. Monitor points now follow
  the material through deformation, remeshing and restart; delete the retired
  key from existing inputs ([#135]).
- **Breaking.** Seismic moment uses element plastic-strain increments in N m
  (N m/m in 2D, without Mw), replacing the velocity-based definition ([#135]).
- The time summary and the manifest time phase changes for every
  `mat.phase_change_option`, not only option 3, together with the
  serpentinization grid, show surface processes on a new `Surface` line, and
  count checkpoints as output. Under MPI the remesh, phase-change and surface times
  include the gather to rank zero and the redistribution, which `Compute` no
  longer contains.
- HDF5 output failures stop with the I/O exit codes 20 or 21 instead of an
  uncaught exception (serial) or exit 61 (MPI).
- **Breaking.** Checkpoints record the top facet of each surface deposition
  entry (`dv surface acc`), and a restart puts each entry on its facet. A
  checkpoint written before this, even by one thread, stops the restart with
  exit 22 when an element with two top facets has different entries on them;
  other older checkpoints restart as before.
- Explicit physical-inertia steps and coupled quasistatic steps, including
  GVS, advance pressure before stress. With feedback enabled this uses the
  current strain increment and inverse Biot modulus. PT advances pressure
  after mechanics and uses fixed-stress storage. Disabling mechanical
  feedback with `control.has_poroelastic_pressure_feedback = no` selects
  fixed-stress storage at either inertia setting.
- **Breaking.** Hydraulic checkpoints from an incompatible pressure update
  order stop at restart with exit 22. This includes checkpoints saved after
  step 0 by earlier non-PT hydraulic runs when restarted with the
  strain-first update.
- **Breaking.** Saturated hydraulic materials require
  `0 < porosity <= biot_coeff <= 1` and consistent grain modulus and Biot
  coefficient. Supply either `mat.bulk_modulus_s` or `mat.biot_coeff` to
  derive the other, or omit both for incompressible grains. Inconsistent
  pairs are rejected.
- Elements with zero reference porosity share the mechanical mesh with
  saturated elements and contribute zero hydraulic storage, flux and
  pressure coupling. Hydraulic sources must lie in porous elements.
  Prescribed pressure acts only on exterior facets of porous elements.
- **Breaking.** With hydraulic diffusion, an enabled phase transition
  requires the same initial reference porosity for both materials.
- **Breaking.** Restarting saved point sources or well screens requires the
  input coordinates in their saved order. The rates and time tables can
  change. Frames with saved sources but without their input coordinates
  cannot continue those sources and stop with exit 22.
- With `ic.porosity_option = 0`, `ic.porosity_by_mattype` initializes the
  element pore fraction in [0, 1] from its material markers, with or
  without hydraulic diffusion. The field follows the mesh, is transferred
  by overlap volume on remeshing, and is saved for restart. Linear Biot
  storage uses the reference porosity of the current material mixture.
  `mat.porosity` is accepted as an input alias. A restart frame without
  the field initializes it from the saved markers.
  If donor overlaps exceed the receiving element's volume or nodal weight
  during porosity or fluid remapping, the run stops with exit 42.
- `ic.undrained_uniaxial_load` initializes the uniform pressure increment of
  a laterally confined column. Apply a top traction to load the solid.
  The released name `ic.excess_pore_pressure` is accepted as an alias.
- Mohr–Coulomb and rate-and-state strength use `mat.failure_pressure_coeff`
  for the weight of pore pressure. It defaults to 1 (Terzaghi effective
  stress). For a nonunit `mat.biot_coeff`, specify the same failure
  coefficient to recover Biot-weighted strength.
- With poroelastic feedback, the plastic volume change of a saturated return
  enters the fluid content with `mat.failure_pressure_coeff` instead of
  `mat.biot_coeff`. Restart and remeshing carry this content. Pressure
  results change for plastic hydraulic runs whose two coefficients differ,
  such as `mat.biot_coeff < 1` with the default failure coefficient of 1.
- Saturated hydraulic models use the rock–water volumetric heat capacity
  (1 - phi) rho_s c_s + phi rho_f c_f in every heat update. Radiogenic heat
  is weighted by the solid fraction 1 - phi. This changes existing saturated
  conduction results even with Darcy heat advection disabled.

- **Breaking.** Remove the experimental `control.has_hydration_processes` and
  `control.hydration_migration_speed`, with the hydrous marker set they enabled;
  delete them from existing inputs. The virtual grid of
  `mat.phase_change_option = 3` models the water that serpentinizes the mantle.
  `phase_change_option = 1` no longer turns mantle into serpentinite, a rule that
  needed hydrous markers. A run with hydration stopped with a floating point
  exception at its first remesh ([#138]).
- **Breaking.** `mesh.meshing_option = 2` stops at startup (exit 11) with a message
  naming the axis when `mesh.resolution` leaves no refined zone along it: the zone
  keeps one resolution from each boundary, so a zone that spans an axis needs a
  resolution under half its length. In 2D, Triangle crashed on such a mesh. In 3D,
  TetGen meshed the zone without refinement and the run finished; that run now
  stops too, for example `benchmarks-cores/test-3d-tiny.cfg` with
  `resolution = 5e3` (`ylength = 10e3`). Lower `mesh.resolution`, or widen
  `mesh.refined_zone<axis>` if it does not span the axis.
  `benchmarks/core-complex_new_mesh.cfg` now sets `resolution = 2.5e3`, and the
  four 1D consolidation cfgs use `meshing_option = 1` with
  `meshing_elem_shape = 1`, which is the uniform grid they asked for. The 3D water
  loading one also sets `PT_option = 1`, as the 3D traction one does, since its finer
  grid needs more than its 5000 PT iterations otherwise ([#138]).
- **Breaking.** Remove the obsolete `control.PT_jump` option; delete it from
  existing inputs. Initial equilibrium now uses homogeneous velocity constraints.
- PT stagnation warns once and continues to the iteration cap; failed or
  nonfinite solves restore mechanical history and stop before physical updates.
- Failed PT solves report the requested stopping threshold alongside the
  residual, without changing convergence criteria. Mechanical nonconvergence
  uses exit code 54; code 53 remains reserved for GoSPL failures.
- **Breaking.** An `elasto-visco-plastic` or `elasto-visco-plastic-rsf` element
  whose Maxwell stress has the smaller second invariant but is outside the yield
  surface, and whose plastic return is rejected, stops the run with exit 54; it
  used to go on with the Maxwell stress ([#161]).
- Boost is no longer a dependency. The config file is read with CLI11 2.7.2,
  vendored as a single header in `third_party/CLI11/`, and the build needs a
  C++17 compiler. `make BOOST_ROOT_DIR=...` is now ignored with a warning.
  Valid config files read as before. The `-h` listing is reformatted, parse
  error messages are worded differently, and three malformed inputs that Boost
  took are now errors: an empty bool, and a string value that opens with three
  quotes or with `[` ([#75]).
- A GoSPL-coupled run prints its coupling as one summary line after each DES
  progress line, after the first event, instead of four lines per event,
  GoSPL's `--- step done` among them ([#105]).
- `README.md` matches the current build and tools again: several statements
  were stale, among them exported `BOOST_ROOT_DIR` being ignored, a default
  input file, and MMG built from a hand clone rather than the submodule ([#96]).
- The code is called DynEarthSol and DES in the docs and comments, as the
  repository, `CITATION.cff` and the v2.0 paper already do; the 3D suffix
  predates the 2D executable ([#96]).
- `examples/core-complex.cfg` output is time-driven: 34 frames for the 50 kyr
  run instead of 12047 ([#96]).
- **Breaking.** `2vtk.py -u -c` updates the frames in place, as `-u` does;
  `-hdf -c` writes the updated copies into the current directory instead
  ([#97]).
- **Breaking.** `make usegospl=1` looks for the gospl environment in
  `~/miniforge3/envs/gospl`, where GoSPL's install now puts it; a Miniconda
  install sets `CONDA_ENV_PATH`, which, like `GOSPL_EXT_DIR`, may now also be
  exported ([#104]).
- **Breaking.** The make option `use_gospl` is now `usegospl`, matching
  `usemmg` and `useexo`; `make use_gospl=1` stops with an unknown-variable
  error.
- **Breaking.** The Intel classic `icpc` and PGI `pgc++` branches of the
  Makefile are removed; build with g++ 8 or newer, nvc++ 25.7 or newer, or
  clang++ 5 or newer. A build that overrides the standard with one older than
  C++17 now stops at compile time ([#125]).
- **Breaking.** MMG (built with cmake) and HDF5 are required; the make options
  `usemmg` and `hdf5` are retired ([#145]).
- **Breaking.** A build that had no MMG now remeshes unstructured meshes with
  MMG, so its results change; its checkpoints restart only after
  `utils/convert_checkpoint.py` ([#145]).
- **Breaking.** `remeshing_option` 2, 10 and 11 and the keys
  `is_discarding_internal_segments`, `meshing_sediment` and `sediment_size`
  stop at startup: use 0 for 10 and 1 for 11, and delete the keys ([#145]).
- **Breaking.** DES writes and reads only `.vtkhdf` output, and `Dynearthsol.py`
  and `2vtk.py` read only `.vtkhdf` frames; des-binary frames convert with
  `2vtk-legacy.py`, and des-binary checkpoints restart after
  `utils/convert_checkpoint.py` ([#145]).
- **Breaking.** Every frame holds the checkpoint data in a `/Checkpoint` group,
  outside `VTKHDF` and so hidden from ParaView; a run restarts from any frame,
  and DES writes no `.chkpt` files; frames are larger. DES restarts
  only from frames of this layout (revision 5): convert an older checkpoint
  with `utils/convert_checkpoint.py` ([#165]).
- **Breaking.** Frames hold the surface-process speed that the time step
  reads, and their revision is 5.1: a `restart_revision` attribute beside
  `revision`. A frame written before this restarts only after
  `utils/convert_checkpoint.py`; a direct restart stops with exit 22 ([#181]).
- **Breaking.** `sim.checkpoint_frame_interval` and `sim.has_initial_checkpoint`
  are retired; a config file that sets them stops at input ([#165]).
- **Breaking.** `plastic strain-rate` is the step's plastic strain rate in 1/s,
  not its increment. With averaged output, the plain rate names hold the step's
  own rates and the window's rates are `... averaged` ([#165]).
- With averaged output, the frames before and after a remesh hold the averages
  of the window that ends on that step, carried to the new mesh in the frame
  after, and a restart's first frame holds those of the frame it read. A frame
  with none (a run's first frame, a frame that no full window precedes) holds
  the step's own fields under the `... averaged` names, as HDF5 links that add
  no data ([#165]).
- **Breaking.** A run ends with a frame of its last step, off the output
  schedule, and a restart from it runs no step (`max_steps = 0` runs none).
  With averaged output, a run past `max_time_in_yr` ends on the first step past
  it, not on the next mesh check ([#165]).
- **Breaking.** A restart reads nothing from `.info`, and `Dynearthsol.py`
  reads each frame's step, time and sizes from the frame, so a time is the full
  double, not the 7 digits of `.info` (the time of a `2vtk.py` frame changes
  in its 7th digit): `steps`, `time`, `nnode_list` and `nelem_list` are lazy
  sequences: `==` compares the values and `np.asarray()` gives an array, but
  `.index()`, `+` and `.max()` do not work ([#165]).
- A 2D frame is about 3 % smaller. A copy of its `VTKHDF` group alone reads
  zeros for the point and vector arrays: copy the whole file ([#165]).
- **Breaking.** `HDF5_INCLUDE_DIR` and `HDF5_LIB_DIR` must be set together
  ([#145]).
- On Linux, `make check-deps` stops when libexodus or GoSPL's h5py loads a
  `libhdf5` other than the one DES links ([#145]).
- A GoSPL step that fails stops the run with exit code 53 instead of skipping
  that coupling, and GoSPL's diffusion solvers no longer fail on a round-off
  overshoot of the coupling interval ("bad hmax", PETSc error 77).
- The GoSPL docs follow the des3d coupling tutorial and explain when GoSPL
  writes output; the example's `bc` comments now say north and south are
  fixed outlets, as GoSPL reads them ([#104]).
- **Breaking.** `mmg_hmin_factor` and `mmg_hmax_factor` are retired: MMG takes
  its size band from `smallest_size` and `largest_size`;
  `smallest_size = mmg_hmin_factor^NDIMS / mmg_remesh_defensive_tiny_ratio` and
  `largest_size = mmg_hmax_factor^NDIMS` keep the old band. With
  `use_mmg_init`, a `.poly` region without a size constraint is no longer
  refined to `resolution` ([#95]).
- **Breaking.** `meshing_option = 2` meshes are finer; multiplying
  `largest_size` by 3.46 (2D) or 5.93 (3D) keeps the old initial mesh ([#95]).
- **Breaking.** Checkpoints written before this change do not restart ([#95]).
- **Breaking.** More cfgs stop at startup: `remeshing_option = 13` on an
  unstructured mesh without MMG (`usemmg=1`), `remeshing_option = 2` or
  `is_discarding_internal_segments = no` with MMG, a velocity period table
  without exactly `num_vbc_period_*` points in non-decreasing time, and a
  one-value `ic.radiogenic_heat_boundry` with radiogenic layers. A remesh now
  stops the run, instead of continuing, when it leaves a broken mesh or when
  the top surface has necked down to near the restored bottom ([#95]).
- **Breaking.** Results change for remeshing on every mesher, for 3D side walls,
  which now follow their velocity period tables as in 2D, and for a one-value
  `ic.radiogenic_heat_mat_in_layer`, now given to every layer. With MMG, a
  plastically strained zone is meshed less finely and keeps the finest size it
  has reached unless `mmg_metric_refine_recover = yes`, and the initial mesh is
  refined in its weak zone ([#95]).
- **Breaking.** `mat.mattype_crust` and `mat.mattype_sed` are renamed
  `mat.mattype_continental_crust` and `mat.mattype_sediment`; the old names stop
  at startup ([#110]).
- **Breaking.** `mat.mattype_continental_crust` and `mat.mattype_oceanic_crust`
  default to -1 (unset), so `ic.temperature_option = 1` and an active
  `phase_change_option = 3` rule stop at startup until the material they read
  is set ([#110]).
- **2D results change.** On moving meshes, surface elements now keep their
  accumulated plastic strain between deformation and deposition events.
  Previously, each mesh quality check reduced this strain, so the rate of
  weakening depended on the check interval. Fresh sediment still dilutes
  plastic strain in both 2D and 3D ([#110], [#220]).
- An MMG remesh prints only its trigger, "Remeshing starts", "New mesh" and
  "Remeshing finished" at the default `meshing_verbosity = -1`; `0` restores
  the stage log. Each MMG quality retry prints one line naming the bad elements
  ([#114]).
- GPU runs with averaged output (the default) are faster: the averaging no
  longer moves fields off the device every step (3D 7.9 to 1.6 ms/step on an
  RTX A5000) ([#114]).
- A case-blind search of a run log or a `.manifest` for NaN no longer matches
  a clean run. The remesh lines no longer name the neighbour-search structure
  ("nano-kdtree"); the `[runtime][device]` line and the manifest's
  `runtime.device` section name it once, as `knn=kdtree` or `knn=lbvh`. The
  manifest's submodule key `nanoflann` is now `knn-kdtree` ([#152]).
- The g++ and clang builds stop on a variable-length array (`-Werror=vla`)
  ([#152]).
- **Breaking.** A config with `mat.min_viscosity` above `mat.max_viscosity`
  is rejected (exit code 11). Such a run gave every element `max_viscosity`
  without a message; set both keys to that value to keep it ([#152]).

- **Breaking.** The Docker images no longer set `OMP_NUM_THREADS=8`; OpenMP
  uses every CPU the container has, and `omp N` sets it ([#119]).
- **Breaking.** `build.sh` no longer offers `CXXVERSION=gcc-8`; every image is
  Ubuntu 22.04, with gcc 11 or clang 14 ([#119]).
- **Breaking.** A new run with `ic.temperature_option = 90` stops at startup
  (exit 11) with a message naming option 91; a restart, which takes its
  temperatures from the checkpoint, runs. Option 90 paired each line of
  `ic.Temp_filename`, coordinates and a temperature, with the node within 1 mm;
  for option 91, write the temperatures alone, one per line in the order of
  `ic.Nodes_filename` ([#167]).

- The *macOS build* workflow runs on a self-hosted macOS runner of the
  repository when one is online and idle, else on `macos-latest`; a pull
  request from a fork always runs on `macos-latest` ([#181]).
- The *macOS build* workflow checks a short 3D run with remeshing for memory
  leaks with Apple's `leaks` tool ([#181]).
- **Breaking.** `make` now uses exported `MMG_INCLUDE` and `MMG_LIB_DIR`, which
  it ignored before. With both set, it leaves the `mmg` submodule alone; with
  one set, it stops, and it warns if that MMG is older than 5.8 ([#272]).
- **Breaking.** New build requirements: the zlib headers (`zlib1g-dev`,
  `zlib-devel`), which the HDF5 packages of Ubuntu and Red Hat and the macOS
  SDK bring, and HDF5 1.10.3 or newer ([#268]).
- **Breaking.** A `sim.hdf5_compression_level` outside 0 to 9 stops the run
  with exit 11 ([#268]).
- DES compresses a frame on all threads, about 4 times faster with 8 threads,
  and the files are 7 % smaller ([#268]).
- A remesh takes less time, most of all in 3D: with 197k elements 0.6 instead
  of 5.7 s on an RTX A5000, and 8 instead of 19 s on 8 CPU threads
  ([#268]).
- OpenACC builds fill sedimentary basins (`control.surface_process_option =
  102`) and change the phases of subduction (`mat.phase_change_option = 3`) on
  the GPU, which shortens a step of a rift basin with 96k elements to a third.
  With option 102 the log no longer prints a `dt_next` line each time a basin
  fills to the top, and the sedimentation report names only the first basin
  that each source fills ([#265]).
- **Breaking.** `.manifest` is written when a run starts, after the mesh and the
  initial fields are built, not with the first frame. So a new run that fails
  before its first frame has replaced the file of an earlier run of that name.
  A GPU build that finds no device writes none ([#278]).
- **Breaking.** A GoSPL that fails to start gives exit 53, not 255, and a missing
  GoSPL config file exit 20. That error, an output directory that cannot be
  written and an invalid rigid top plate stop the run before the isostasy
  adjustment ([#278]).
- **Breaking.** SIGTERM, SIGINT (Ctrl-C) and SIGUSR1 end a run after the step
  with a frame, as `sim.max_walltime` does, and no longer at once. A second one
  of the same kind, more than a second later, kills it ([#280]).
- **Breaking.** A run that stops early exits with the new code 70, or with 71 if
  a restart with its cfg as it is does not work; `.manifest` names the frame to
  restart from, or the reason ([#280]).

### Fixed

- In runs with created pores, a remesh no longer leaves an element a trace of
  a rock that it only touches. Runs with a conservative remap change by
  round-off ([#276]).
- A background job that ignores Ctrl-C no longer dies of it after its first mesh
  from MMG ([#280]).
- A kill or a full disk during the write of a frame no longer leaves a broken
  frame or destroys that of an earlier run: DES writes `<frame>.part` and renames
  it when it is complete ([#278]).
- A run that fails while it builds the mesh or the initial fields no longer
  replaces frame 0, `.info` and `.manifest` of an earlier run ([#278]).
- Small tetrahedra inside larger donors no longer trigger a false excess-volume
  error from face tolerances during conservative remapping. Overlapping donors
  still produce an error with the coordinates of the affected cells.
- OpenACC builds run finite-density water (`control.fluid_mass_option = 1`)
  instead of stopping with exit 1 in the first step ([#282]).
- After remeshing, DES checks unresolved markers and nodes against the
  mesh before dropping markers or copying a nearby node in stretched cells.

- **Breaking change** ([#277](https://github.com/GeoFLAC/DynEarthSol/issues/277)).
  Surface diffusion now uses the specified diffusivity. To recover the old
  rate, divide `control.surface_diffusivity` by 2 in 2D or 3 in 3D.
  Recheck explicit time steps if retaining the original input.

- With `ic.temperature_option = 3`, a fixed adiabatic boundary
  (`bc.tbc_adiabatic_*`) now starts with the properties of the asthenosphere
  where the initial geotherm placed it. The start temperature changes at a
  few boundary nodes ([#264]).
- Finite-density flow no longer loses a part of the pore strain in steps whose
  substeps add up to just below the step. The pressure changes in such
  steps ([#264]).
- **Breaking.** A run that cannot write a complete frame or `.info` row, as on
  a full disk, stops with exit 21 instead of going on. `.info` lists only
  complete frames ([#264]).
- The motion of a rigid top plate (`bc.vbc_z1 = 8`) no longer depends on the
  number of threads ([#264]).
- GoSPL-coupled runs whose coupling interval changes, as in
  `gospl_coupling_mode = steps`, now diffuse hillslopes over each interval;
  before, every coupling diffused for the length of the first. The Docker
  image takes gospl_extensions with the fix, and a source build needs a
  gospl_extensions checkout from Dec 28, 2026 or later. Results of such runs
  change ([#235]).
- Mixed isotropic cells now compute bulk and shear stiffness together
  with a spherical self-consistent model. This changes dry and hydraulic
  results. Pressure coupling and reversible pore volume use the same
  effective grain stiffness. Mixed retention curves use fixed reference
  pore shares.
- Restarts from older mixed-material checkpoints now recover pressure
  or filling fraction from the water mass saved at each node. This lets
  compatible runs continue when the mixture law changes. Invalid or
  physically inconsistent water masses still stop the restart.
- Solid heat capacity in a mixed cell now sums the mass times the
  specific heat of each constituent, including thermal expansion.
- On GPU, remeshing a moving bottom boundary could intermittently stop
  with exit 42 or transfer the wrong amount of heat into the new mesh.
- **Breaking.** With GoSPL, erosion now removes the markers above the new
  surface, and deposits get markers of `mat.mattype_sediment` (default 0): set
  it when the model has more than one material. Before, the old markers moved
  with the surface. The timestep now also counts GoSPL's surface change,
  averaged over the coupling interval. Results of coupled runs change ([#241]).
- A restart with another `mesh.quality_check_step_interval` keeps the markers
  in the rock. Before, a remesh at the restarted step could leave them off by
  the surface change since the last mesh check ([#241]).
- The automatic time step of a dynamic run (`control.is_quasi_static = no`) is
  capped at half the P-wave crossing time of the stiffest element. The step
  came from the bulk sound speed of one reference material, so with a soft
  `mat.mattype_ref` a stiffer layer could go unstable and the run still ended
  with exit 0. The bulk sound speed is also that of `mat.mattype_ref` now with
  `control.use_global_velocity_scaling`, instead of material 0. Dynamic runs
  take shorter steps (27 % in `test-tiny` run dynamically); quasi-static runs
  and `control.fixed_dt` do not change. A dynamic run restarted from a
  checkpoint written before this, or with another `mat.mattype_ref` or other
  material moduli, densities or thermal expansion, recomputes its first step
  instead of reusing the saved one ([#239]).
- With rate-and-state friction, a restart continues an earthquake in progress
  and reads the friction coefficient of the frame. With GoSPL, it keeps the
  coupling interval ([#259]).
- On a fixed mesh with nonzero `mat.alpha`, the nodal masses follow the
  temperature. Results of such runs change slightly ([#259]).
- With `markers.replenishment_option = 1` and two or more materials, a restart
  draws the same materials for new markers. Results of such runs change
  ([#259]).
- After a remesh, the frame holds the current `viscosity` and `mass`, and the
  monitor's row the current strain rate, force and viscosity. With
  `control.fixed_dt`, the log and the frames report the largest speed instead of
  0, and a NaN velocity stops the run ([#259]).
- On a 2D regular grid, remeshing now interpolates between the two
  walls at the same elevation, including when the right wall tilts.
- In 2D creep calculations, the GPU reads out-of-plane stress only
  when the plane-strain field exists.
- Depositing initially intact sediment on a porous surface now keeps
  hydraulic communication consistent across MPI partitions.
- Fixed-mesh finite-density MPI starts now use the current total-strain halo
  when computing the initial solid inventory after PT equilibration.
- Nearly closed, liquid-filled pores retain small plastic dilation increments
  that can control the pressure response during undrained shear.
- In a mixture of saturated rock and vented openings, plastic heating uses
  the same liquid pressure load as the yield criterion.
- The dilation predictor and water balance apply prescribed or held pressure
  only through exposed hydraulic facets. A corner contact alone stays free.
- `examples/gwb-slab-3d.cfg`: the slab's trench is at x = 150 km instead of
  80 km, so the slab and its fault end inside the box instead of at the
  x = 0 wall ([#224]).
- Where a slant boundary that holds its normal velocity meets another side
  that holds its normal, the corner or edge now keeps both values. Before,
  a nonzero value of either side was lost there, and in 2D such a corner
  kept only its vertical velocity, so a moving margin left a fixed corner
  behind and the mesh could tangle. Results change near such corners and
  edges ([#221]).
- A traction on a slant boundary (letter `t`) now turns with each facet
  where the boundary bends, so that a normal traction stays normal, like a
  confining pressure. Before, it kept the direction of the starting normal
  and gained a part along the boundary that could drive a node past a
  corner ([#221]).
- A slant boundary with code 11 now holds its value along the horizontal
  part of its normal in explicit runs. Before, part of the previous velocity
  stayed each step and the speed drifted, to about seven times the value in
  six steps of a test model ([#221]).
- GPU remeshing now checks node coincidence in mesh precision. Nearby
  distinct nodes use the same interpolation as on the CPU ([#209]).
- The adaptive time step accounts for explicit surface diffusion on the
  horizontal projection. If the surface shrinks or a prescribed interval
  is too large, only diffusion takes smaller steps so short waves decay
  without reversing sign. Old checkpoints keep a saved interval shorter
  than the new limit ([#247]).
- Basal restoration continues capillary pressure into newly added material
  that is unsaturated at the donor pressure. Saturated extensions retain the
  hydrostatic pressure increase. Prescribed face pressure is applied
  separately ([#209]).
- Maxwell elements, and the Maxwell candidate of the elasto-visco-plastic
  rheologies, take their mean-stress change from the anti-locked volumetric
  strain, as the elastic, plastic and viscous laws do, instead of from their
  own volume change. Results of explicit Maxwell, elasto-visco-plastic and
  TI-viscosity Maxwell runs change; on a fixed mesh such an element now has a
  bulk response ([#217]).
- In 2D plane strain, the viscous, Maxwell and elasto-visco-plastic updates and
  the mixed-stress correction carry the out-of-plane stress in every element,
  and the activation-volume viscosity and `phase_change_pressure_option = 0`
  read the mean of the three normal stresses. Plane-strain results with these
  rheologies change, and so do elastic and plastic ones with mixed stress under
  a non-uniform pressure or with option-0 phase changes ([#213]).
- **Breaking.** A plane-strain run restarted from a frame written before this
  change starts from that frame's `stressyy`, which viscous and Maxwell elements
  did not advance. A viscous element rewrites it at its first step. In a Maxwell
  or elasto-visco-plastic element the stale out-of-plane deviator relaxes over
  about viscosity / shear modulus, so an old frame still serves a run that goes
  on for several such times ([#213]).
- The initial isostasy adjustment applies the mixed-stress correction, as the
  main loop does. Results change for runs with
  `ic.isostasy_adjustment_time_in_yr` > 0 and `control.is_using_mixed_stress`
  on, the default; the relative change can be much larger in the deviatoric
  stress than in the mean stress ([#237]).
- The initial stress starts from the reference pressure below the actual top
  surface, with the load of the relief attenuated with depth as in the stress
  remap at remeshing, instead of the lithostat below z = 0. Free-normal side
  walls carry that initial reference for the whole run. Runs whose initial top
  has relief start from another stress and wall support ([#210]).
- With `bc.has_water_loading`, the initial stress and the stress remap at
  remeshing carry the water above the surface, and the Winkler base,
  free-normal side walls and `mat.phase_change_pressure_option = 1` count it
  too. Runs with a surface below the sea level change ([#210]).
- Keep 2D conservative remapping stable when nearly coincident triangle edges
  meet at a shared vertex. The shared overlap clipping also applies to
  hydraulic remapping ([#188]).
- Empty regions of a reconstructed material interface no longer acquire
  a wetting history from subtraction roundoff ([#207]).
- In 3D, retry the principal stress solve with QL when the principal
  directions lose orthogonality and stall plastic PT iterations. Shared
  cuts in nearly coincident tetrahedra no longer double-count water or
  sensible heat during remeshing ([#207]).
- Material remapping folds fractions at or below `1e-9` of the solid volume
  into the dominant material to preserve total solid volume ([#188]).
- The time per step in a restart counts only steps taken in that run.
- Restarting a checkpoint that stores material volume fractions warns when
  conservative material remapping is disabled and properties use marker
  weights ([#188]).
- Conservative material remapping reports the percentage of domain volume
  where markers and volume fractions identify different dominant materials
  after each remesh ([#188]).
- The rate-and-state slip law (`mat.state_var_model = 2`) preserves the
  transient after rapid reloads and holds the state fixed at zero slip rate
  in explicit and PT runs. Steady-state and aging runs (`0` and `1`) are
  unaffected ([#198]).
- An oblique (`n`) boundary that holds its normal velocity now sets it where
  it meets a side that holds components other than its normal, by the
  smallest change that keeps what the sides at the node hold (the other
  sides' normals and the normals of earlier `n` boundaries included). It also
  sets the normal on an edge with a later free `n` boundary or with the top
  after `vbc_val_z1_loading_period` has passed. This changes runs with those
  intersections, for example `vbc_z1 = 2` ([#146]).
- At an `n` boundary that holds only its normal velocity and is oblique to the
  axes, `control.damping_option` 1, 3 and 4 no longer damp the boundary's
  reaction with the rest of the force. They damp each component by its own
  size, so the reaction changed the force along the wall and the model stopped
  short of equilibrium. Runs with such a wall change, and the saved `force`
  there no longer holds the reaction ([#146]).
- In 2D, side-wall code 4 holds the normal velocity at 0 and no longer adds
  the lithostatic support to the saved `force`; velocities and stresses are
  unchanged ([#146]).
- `--help` gives the 2D meaning of velocity codes 4 and 6, and how
  `stress_bc_*` loads a boundary facet ([#146]).
- The lithostatic support, the Winkler foundation and water loading load every
  facet of an element on their boundary; an element with two, as remeshing can
  make where a boundary has bent, carried only one of them. A boundary with more
  facets than the mesh has elements no longer mixes up their loads ([#146]).
- In 3D, stress and strain rotated against the material spin: the co-rotational
  (Jaumann) update in `rotate_stress` had the opposite sign, so a stress carried by
  a rotating body turned by −θ instead of θ. 2D was correct. Results of every 3D
  run with elasticity change wherever the velocity field has vorticity.
- New boundary nodes outside the old mesh inherit the fallback point's horizontal
  displacement, including where remeshing flattens a raised bottom ([#171]).
- Remeshed surface nodes inherit their reference elevation from the closest point on the old
  surface. An initially level surface keeps its datum through repeated remeshing. The reported
  vertical displacement includes any reshaping of the surface by MMG ([#171]).
- Remeshing options 1 and 13 reset the rebuilt bottom to the bottom's own highest initial
  temperature. They used the highest initial temperature anywhere, so a hot anomaly away from
  the bottom (a plume, a weak zone, a GWB slab, a temperature file) heated the bottom at every
  remesh. A restart from an older checkpoint keeps the old value ([#177]).
- A remeshed element that covers more than 32 old elements no longer counts part of itself as
  outside the old mesh, which blended its plastic strain and strain toward 0. Only coarsening
  by more than 32 times reaches this ([#177]).
- Remeshing with `mesh.meshing_elem_shape = 2` interpolates a side wall along its whole length
  instead of extrapolating from its end segments, which bent a straight wall by round-off at the
  first remesh and more at each remesh after it. The top and the bottom are also correct when
  the new mesh has fewer nodes across than the old one, and a node past the end of the old
  boundary no longer reads beyond it ([#177]).
- Mesh options with a NaN, an infinity or a value the meshers cannot meet are refused at
  input (exit code 11) instead of hanging Triangle or TetGen, stopping MMG (exit 41) or
  remeshing with a silently coarsened, refined or never-triggered mesh: `mesh.smallest_size`
  (nonnegative; positive when MMG2D can run), `mesh.largest_size`, `mesh.min_quality`
  (0 to 1), `mesh.min_angle` (2D, at most 34 degrees), `mesh.max_ratio` (3D, nonpositive
  or at least 1.2), `mesh.mmg_hausd_factor`, `mesh.mmg_init_coarsening_factor` (at least 1),
  `mesh.min_tet_angle` (3D, in [0, 45) degrees when the quality switch is on),
  `mesh.mmg_metric_refine_coeff`, `mesh.mmg_remesh_defensive_tiny_ratio`,
  `mesh.mmg_remesh_defensive_quality_ratio`, `mesh.mmg_remesh_size_recovery_ratio`,
  `mesh.mmg_aniso_wall_ratio` and the two `mesh.remesh_deborah_*` thresholds ([#169]).
- A uniform initial mesh's area or volume cap below 5e-7 (mesh units) reached Triangle and
  TetGen as 0: Triangle stopped and TetGen refined without end. A cap below 0.1 now keeps
  six significant digits; `benchmarks/maxwell.cfg` in 3D gets its cap of 8.75e-5 instead
  of 8.7e-5 ([#169]).
- Prescribed slip computes each increment from the actual step endpoints so
  a pulse at a floating-point step boundary is applied once ([#172]).
- Prescribed slip compares elapsed time with the ramp duration to preserve
  partial increments when the absolute end time rounds down ([#172]).
- Reject nonfinite eigenstrain when resuming an active prescribed-slip ramp ([#172]).
- Normalize representable prescribed-slip eigenstrain components when the area
  to band volume ratio exceeds the floating-point range ([#172]).
- MPI sends only the eigenstrain field when building a prescribed-slip band.
  Each rank releases its copy when the source ends ([#172]).
- A restart during an active prescribed-slip ramp rejects changed source values
  when the checkpoint contains the original inputs ([#172]).
- Prescribed slip rejects nonfinite source parameters and subfault rows that do
  not contain exactly nine finite values ([#172]).
- Prescribed slip checks that patch area, potency, moment and eigenstrain are
  representable before applying them to the stress update ([#172]).
- `mat.visc_activation_volume` lowered the viscosity under compression: the
  creep law added V times the mean stress, negative in compression, to the
  activation energy. It now adds P·V with P the pressure, positive in compression.
  Results of runs with a nonzero activation volume change; negating
  `mat.visc_activation_volume` reproduces a run made before this fix outside
  plane strain ([#174]).
- A failed allocation stops a serial run with exit 52 and a message, as it
  does an MPI run, instead of ending in an uncaught exception ([#167]).
- In an `opt=3` build, a 3D model whose top does not fill its bounding rectangle
  no longer crashes or turns non-finite at the first remesh ([#167]).
- `opt=3` builds keep their NaN checks. With `-ffast-math`, g++ and clang drop
  every `std::isnan` and `std::isfinite` test, so such a build accepted, for
  example, `control.surface_diffusivity = nan`; the flags now add
  `-fno-finite-math-only` ([#169]).
- A checkpoint with a non-finite or negative surface speed stops the restart
  with exit 22 ([#167]).
- `control.surface_process_option` 1 and 102 stop at startup (exit 11) when
  `control.surface_diffusivity` is negative or not finite, as are the 2D
  ratios `surf_diff_ratio_terrig` and `surf_diff_ratio_marine`, or when the
  diffusivity times the larger ratio overflows. Such a run finished with exit 0
  and a growing or non-finite top ([#167]).
- In `make nprof=1` and `nprof=2` builds, five early returns in `bc.cxx`, `geometry.cxx`
  and `nn-interpolation.cxx` left their NVTX range open, so every later range of the run
  nested inside it in Nsight Systems. Ranges now close with the enclosing scope
  (`PROFILE_RANGE` in `profile_range.hpp`) ([#153]).
- Explicit GVS runs strain the elements over the timestep that moved them, so
  stress and mesh no longer drift apart while the timestep changes; their
  results change, and runs without GVS are unchanged. Initial isostasy uses
  this interval even when the subsequent physical steps use PT. A restart that
  stops moving the mesh still applies the pending interval from the checkpoint ([#170]).
- Explicit/GVS output cadence and pending remesh stages survive restart.
  Changed timestep controls refresh timestep and mass together; fixed-mesh
  GVS also refreshes both from the accepted velocity. Large output intervals
  no longer overflow the regular frame-index product ([#135]).
- Restart manifests report only the steps executed in the current run ([#135]).
- A GVS run no longer writes a duplicate regular frame when the elapsed time
  lands on an output time to within rounding ([#135]).
- The benchmark comparator resolves the requested frame through the frame list
  when printing its step, allowing sparse restart outputs beginning above frame 0.
- PT steps that start or end near equilibrium no longer stop with exit 54:
  the default convergence threshold has the same rounding floor as
  `PT_use_running_scale`, and that floor now ignores boundary tractions
  ([#140](https://github.com/GeoFLAC/DynEarthSol/issues/140)).
- The 3×3 eigensolver retains very small shear stresses in its reduction.
  Mohr–Coulomb models can advance when these stresses previously produced
  nonfinite principal stresses and exit 54.
- A 3D Mohr–Coulomb return of a nearly isotropic stress, one whose principal
  stresses spread over about 1e-3 to 1e-1 of their mean, no longer stores a
  wrong stress that can lie outside the yield surface. The principal axes now
  come from the deviator, also for the maximum-shear slip rate of 3D
  rate-and-state friction (`rsf_slip_rate_projection_option = 0`) ([#160], [#168]).
- `elasto-visco-plastic` and `elasto-visco-plastic-rsf` keep the Maxwell stress
  of a step only on or inside the yield surface; it was also kept outside, with
  no plastic strain, where its second invariant was the smaller one. In plane
  strain the test includes the out-of-plane stress ([#161]).
- Elements at the top surface follow their own volume change again, as before
  2.0.0 ([#25]): the mean stress of `maxwell`, `elasto-visco-plastic` and
  `elasto-visco-plastic-rsf` did not, and without hydraulic diffusion a top
  element that grew lost stress and strain in every step, for every rheology. In
  plane strain, a grown element's out-of-plane stress now shrinks with the rest
  of its stress. Under `bc.has_water_loading` (the default), the deposited share
  of a grown element below `control.surf_base_level` takes the water pressure at
  its top as its stress, where it took zero, in every rheology but `viscous`:
  10 m of sediment 4 km deep sank a 1 km elastic column 5 times too far. Results
  change in those three rheologies wherever the top deforms, except in the porous
  elements of a hydraulic run, without hydraulic diffusion in the others where a
  top element grows, and under water loading where one grows below sea level
  ([#181]).

- Fixed-property saturated remeshing preserves global linear Biot excess
  content and its pending pressure buffer separately. Geometric domain
  transfer and prescribed-pressure reactions have their own report.
- Saturated stress remapping accounts for excess pore pressure at the
  mechanical time level when reconstructing total stress on the new mesh.
- Coupled remeshing uses the same cell overlaps for fluid content and
  volumetric strain, preserving hydrostatic pressure for uniform material.
- Prescribed hydraulic pressures are enforced at the end of each
  substep and on the remeshed boundary at the same physical time.
- Point-source windows and hydraulic period tables use substep offsets
  in seconds, preserving their integrals when the substep is shorter
  than the resolution of the elapsed-time clock.
- OpenACC restart waits for the rebuilt mesh volumes before placing
  new fluid sources.
- Well screen integration uses distances measured from the screen bottom
  to retain accuracy on translated meshes.

- Solver help documents hydraulic pressure/flux boundary types, stress
  signs, fluid-viscosity units and the actual simplex mesh layouts and
  region/depth conventions used by the manual examples. Option names,
  defaults and numerical behavior are unchanged.

- PT flow with plastic or viscous rheologies uses accepted volumetric strain
  for the mechanical source and retains the fixed-stress pressure buffer
  across hydraulic substeps and restarts with a changed timestep.

- Imported meshes may prescribe unequal pressures on disjoint tagged
  boundaries. Conflicting pressures at actual shared nodes are rejected
  during initialization, restart and remeshing, including when their tags
  are named as opposite faces of the same nominal axis. Linear initial
  pressure uses the mesh x bounds, including on translated imported meshes.

- Explicit and GVS Maxwell and viscoelastic-plastic stress updates include
  the Biot-weighted pressure increment and use the current step's volumetric
  strain. Viscous stress uses the current pressure and initializes volumetric
  strain from effective mean stress. The explicit wave limit uses the applicable
  mechanical mass. With physical inertia and pressure feedback disabled, it
  uses the drained stiffness for rheologies with an elastic component.
- Global velocity scaling updates the mechanical mass from the accepted
  velocity when using a fixed timestep. Initialization and restart assemble
  the mass with the selected timestep and velocity scale once.
- Explicit restart reuses the accepted velocity when its boundary controls
  match the checkpoint. Changes to those controls are applied before the
  next timestep and mass are selected.
- The first timestep on a remeshed grid uses its current hydraulic
  diffusivities. Conservative overlap groups remap donors by size. In 3D,
  the clipped faces and their cap use the same tolerance-offset plane.
- Saturated viscous models conserve linear Biot content through remeshing,
  including the separate pending pressure contribution in fixed-stress PT.

- Hydrostatic initialization, Darcy gravity, saturated mixture weight, dynamic
  mass and foundation loads honor `mat.fluid_rho0` instead of assuming
  1000 kg/m^3 water. With transport disabled, body force uses the dry solid
  density even when a nonzero porosity is configured.
- The Darcy drive uses element-local differences in pore pressure and elevation
  to preserve weak flow and exact zero flow under a uniform pressure offset.
- `ic.hydrostatic_head` sets the elevation of zero hydrostatic gauge pressure,
  with a default of 0 m. Initial excess pressure from a uniaxial load uses
  the properties of `mat.mattype_ref` and applies at zero gravity as well.

- Poroelastic pressure storage and initial excess-pressure loading include
  grain compressibility from `bulk_modulus_s`, with Biot's
  1/M = phi*beta_f + (alpha - phi)/K_s. At alpha = 1 the grain contribution
  is (1 - phi)/K_s. This storage also sets the hydraulic diffusivity
  used in the timestep bound ([#144]).
- The startup check "pseudo speed is too slow, increase mass scaling!" is
  removed. It compared the pseudo wave speed (m/s) with the hydraulic
  diffusivity (m^2/s) and refused permeable crust that runs stably; the
  timestep is now bounded by the undrained wave speed of the coupled skeleton
  and fluid instead.

- `markers.init_marker_option = 2` places markers `init_marker_spacing * mesh.resolution`
  metres apart, no longer rounded down to whole metres. A model small enough to
  make that spacing under 1 m crashed at startup; a spacing that is not positive,
  or that would place more markers than an `int` counts, now stops with a message
  ([#138]).
- Reading a 3D `.poly` file no longer overruns a stack buffer: a facet line of up
  to 4094 characters is accepted (one over 2549 used to corrupt the stack), and a
  longer one stops with a message, as does a facet line with fewer points than it
  announces ([#138]).
- `control.ref_pressure_option` 1 and 2 stop at startup with a message when
  `mesh.zlength`, or the mesh itself, as an imported one can be, is deeper than the
  2891 km of the PREM table; the run read past the table. Nodes that move deeper during a run, as in a diverged one, get the
  table's last segment extrapolated instead of a read past it ([#138]).
- `ic.layer_mattypes` entries outside `[0, mat.num_materials-1]` are rejected at
  startup with a message; the default `[0,1]` with one material, for example, ran
  on corrupted marker counts and stopped later with NaN values ([#138]).
- Every run bound references to null lookup tables at startup, which UBSan reports
  as undefined behaviour; builds without `nprof` now bind them to an empty table
  they never read ([#138]).
- Terrigenous deposition (`control.surface_process_option = 102`) no longer leaks
  a few bytes at every step that finds no basin ([#138]).
- A marker set that starts empty, as with `markers.markers_per_element = 0`, grows
  when the first marker is added; it used to write through a null array and
  crash at startup ([#138]).
- NVHPC CI builds in an image that holds Python, so its jobs install nothing
  before they compile ([#164]).
- CI build jobs fetch the submodules with `actions/checkout` and the job's
  token, and pull the gcc images from Amazon ECR Public, not Docker Hub. A
  failed GoSPL image test prints the end of its log ([#164]).

- PT step-based output keeps a finite checkpoint clock when the time-output
  interval is omitted, including fresh and resumed runs with either scheduler.

- PT logs distinguish the selected starting residual (`initial`) from the
  first warm trial (`warm_initial`) used for convergence scaling, and report
  actual trial evaluations and the residual's physical-update stage.

- `2vtk.py` reports a missing optional PT residual once per conversion, including
  parallel conversion and selected frame ranges.

- Physical-step PT can retain equilibrium under a held load without replaying
  the preceding deformation rate. The elastic example uses the existing
  running force scale to preserve its load-relative accuracy across steps.

- Darcy flux uses pressure-form mobility, avoiding division by fluid specific
  weight when gravity is zero while retaining the existing density convention.
- PT initial equilibrium preserves hydraulic sidewall support when physical
  stepping begins, avoiding a spurious pore-pressure transient without an
  applied top load.

- PT checkpoints preserve regular output timing across restart, including RSF
  step/time schedules. Older checkpoints retain legacy scheduling with a warning.
- PT restarts at a mesh-quality check now complete the pending remeshing stage
  before advancing to the next physical step.
- A GoSPL-coupled run sent GoSPL velocities of hundreds of m/yr after a remesh
  that kept the surface node count, differencing unrelated nodes; the coupling
  after any remesh now uses the instantaneous velocity.
- The thermal mass was built before the initial temperature was set, so thermal
  diffusion ran 5.4 % slow on hot silicate ([#96]).
- A NaN velocity stops the run with exit code 50 instead of writing frames until
  the mesh dies ([#96]).
- Ctrl-C stops a GoSPL-coupled run; Python's SIGINT handler had swallowed it
  ([#96]).
- `openmp=0` links on glibc ([#96]).
- The MMG build ignores an exported `CFLAGS`, which could change the remeshed
  mesh ([#96]).
- HDF5 file locking is off, so ParaView can open a frame while a run writes it.
  Two runs sharing a `modelname` are no longer refused ([#96]).
- Every `mat.mattype_*` is range-checked against `num_materials` at startup;
  an out-of-range index used to read past the per-material arrays ([#96]).
- Every restart cuts `.info` to the rows before its restart frame, keeping the
  old file as `.info.old`; a repeated restart appended duplicate rows. The
  parent frame a restart overwrites is backed up however the two model names
  are spelled ([#97]).
- MMG remeshing removes material that drifted past a restored boundary instead
  of stopping with "BAD ENDING", and a 3D Triangle/TetGen remesh no longer
  moves a steep free surface by hundreds of metres ([#95]).
- With `remeshing_option = 13`, a remesh no longer skews the displacement output
  beside the restored walls ([#95]).
- Averaged output (the default) divides by the steps its window holds, so it
  changes by about 1 % at the default `quality_check_step_interval`; with an
  interval of 1 it is no longer averaged, and a restart from such a frame works
  ([#110]).
- The lumped masses are rebuilt after phase changes convert markers, so runs
  with `phase_change_option` 1 or 101 change ([#110]).
- A 2D MMG remesh that folds the mesh above a bottom node snapped back to the
  bottom (exit 42) now lifts the interior nodes there and remeshes again; a
  remesh that does not fold is unchanged. This repair is temporary: the full
  fix, `mesh.is_restoring_bottom_every_step`, comes in a later release
  ([#110]).
- `remeshing_option = 12` works with MMG remeshing in 2D; its first remesh used
  to scatter the mesh. With Triangle it deletes only the nodes cut off under
  the slanted x0 wall; it used to delete interior nodes too, coarsening the
  mesh at every remesh. 3D MMG builds refuse it at startup ([#113]).
- `vbc_val_division_x1_min/max` are fractions of the x1 wall's height, as
  documented; they were taken on the x0 wall ([#113]).
- `--help` gives `bottom_shear_zone_thickness` in metres, the unit the code has
  always used; it said km ([#113]).
- GPU builds: the monitor could record stress and strain from before the
  step's rotation, and a remesh could free arrays a kernel was still reading
  ([#114]).
- An `info_display_step_interval` that is not a multiple of
  `quality_check_step_interval` is rounded up as the message says; the run
  used to stop ([#114]).

- On macOS, a `usegospl=1` build runs: the executable records where
  `libgospl_extensions.so` and the env's `libpython` are, links the system
  `libc++`, and takes the gospl env's `libomp`, so GoSPL no longer aborts it
  with `OMP: Error #15`; `usemmg=1` configures MMG with the gospl env active.
  The docs give the macOS gospl_extensions build and the mamba commands
  ([#118]).
- `make usemmg=1` rebuilds an `mmg/build` configured on another machine (a Mac
  build copied into a container) instead of failing to link its library; a
  failed `./build.sh` keeps the previous image instead of deleting it ([#119]).
- With `usegospl=1` on Linux, a pip wheel of h5py no longer fails at import
  ([#145]).

- Plane-strain and 3D plastic shear returns handle two active Mohr-Coulomb
  faces when a single-face correction crosses the principal-stress order.
  Strain-dependent cohesion uses the recorded plastic increment in its return,
  in 3D, plane strain and 2D, including the yield-intercept conversion for
  plane strain. With a nonzero dilation angle the recorded increment exceeds
  the plastic multiplier, so results of dilatant softening models change on
  every yielding face, not only at edges; at zero dilation single-face
  results are unchanged ([#136]).
- An elastic trial at or above the tensile cap can return by shear when that
  return finishes below the cap. When the closed-form returns do not apply,
  the return searches the shear faces and tensile caps for the active set: a
  cohesion drop faster than elastic unloading continues to the residual
  strength, the cohesion-dependent tensile cap uses the stored history, and
  3D biaxial and triaxial tension, tension-shear corners and the cone apex,
  and the pure 2D face-cap and cap-cap corners, return to the composite
  surface. Pure 2D (`mat.is_plane_strain = no`, the default) uses the same
  returns in the same order as 3D and plane strain. Friction and dilation
  stay at their values at the start of the step, as before. Rate-and-state
  models use the same piecewise cohesion law, including its residual value,
  with the step's slip rate and state held fixed during the return.
  Plane-strain tension no longer clips principal stresses: it returns from the
  elastic trial with associated flow on the tensile cap and records that
  plastic strain, as in 3D, so plane-strain results with tensile failure
  change. Other results change only where the closed form does not apply
  (corners, tension, or a step that crosses a weakening breakpoint). A
  non-finite trial stops with exit status 54 in 3D, plane strain and pure 2D,
  on the CPU and the GPU, also within a PT iteration, naming the step, the
  first element and the cause; an elasto-visco-plastic element whose viscous
  stress is selected does not stop. A law that jumps at one plastic strain
  (`pls0 = pls1`) is followed across the jump, and the stored history takes the
  strength past it. Where the law jumps up so that no plastic increment near
  the jump returns the stress to the strength of the history it stores, the
  return lies where a later fall of the law, such as that of a second material
  in the element, brings one back; without one, the run stops with status 54
  and that cause. Where more than one plastic increment returns the stress to
  the strength of the history it stores, as where friction or dilation change
  along a piece of the law or the return moves from a face of the yield
  surface to an edge, the return takes the smallest; where friction or
  dilation change (`control.iterative_return_mapping_option = 1`), it can take
  a later one, with a larger plastic increment, if the active set of the
  return changes and comes back between the returns the search evaluates. A search for the
  return that needs more than 4,096 evaluations stops with status 54 and that
  cause.
  Mesh regularization of strong softening remains separate ([#136]).
- New option `control.iterative_return_mapping_option` (default 0). With 1
  (experimental), the return iterates until cohesion, friction and dilation
  all match the plastic strain at the end of the step (backward Euler), and
  rate-and-state models store the friction coefficient of the final plastic
  history. This depends less on the step size but costs more where friction
  or dilation weakens: on one thread the 2D accretionary-wedge example runs
  about 6% longer than before with the default and about 13% longer with 1.
  Both give the same result when only cohesion weakens ([#136]).
- Terrigenous sedimentation no longer reads one element past the surface
  arrays when a basin found from the left stays below sea level to the right
  edge of the model. Such a basin now gets "No accommodation space" ([#152]).
- `2vtk.py -p` and `2vtk-legacy.py -p` give the principal axes of a 2D
  stress. With a nonzero shear stress, `s1` and `s3` were the mirror image of
  the axes about x ([#152]).
- A frame with an empty marker set, such as a hydration run before the first
  hydrous marker, is written without HDF5 errors, and its empty block is a
  valid one. The marker blocks are numbered in file order, so the second has
  the VTK index 2 ([#152]).
- OpenACC builds by nvc++ 26.5: a pseudo-transient run no longer stops with
  CUDA error 700, and the GPU MPI build compiles with CUDA 13 ([#152]).
- A build with the system HDF5 of Fedora or RHEL no longer records `/usr/lib64`
  as an rpath, so an MPI that ships its own libraries links against them, also
  when `LD_LIBRARY_PATH` names a system directory ([#152], [#181]).
- Under `mpirun`, each line that an MPI executable writes to stderr reaches the
  log whole; a report such as `[DES exit 20] I/O` could arrive cut by other
  output ([#163]).
- After a remesh with `remeshing_option` 1 or 13, the masses use the reset
  bottom temperature, and so does dt with `control.use_global_velocity_scaling`;
  results after a remesh change by its thermal expansion ([#165]).
- Restart and output: a run without marker output warns that it cannot
  restart, and a restart from it stops with exit 22, not 21; a restart at a
  mesh-quality-check step writes its remesh frames on the run's schedule;
  element arrays stay in `CellData` on a mesh with as many nodes as elements;
  `utils/convert_checkpoint.py` refuses a pair or a `.info` of another run and
  keeps an earlier conversion as `.old`; an averaged restart writes no empty
  `... averaged` arrays; an averaged run whose output schedule starts off a
  mesh check writes its regular frames on the next mesh checks;
  `sim.output_step_interval = 0` writes no frames by step, as when unset, also
  with `control.use_global_velocity_scaling`, which stopped with SIGFPE ([#165]).
- A restart from a frame at a mesh-quality check continues bit-exactly also when
  surface processes move the top faster than the side walls; it took another dt
  ([#181]).
- A model name that gives a frame path of 255 characters or more runs and
  restarts. The frame and marker file names were cut, so the frames got a wrong
  name or the run stopped with exit 20 ([#181]).
- A run from an ExodusII mesh (`mesh.meshing_option = 95`) no longer stops at
  startup with `0-th segment is not on any element`, exit 61 ([#181]).
- `2vtk.py` writes the time of a `.vtu` in years of 365.2422 days, as DES
  does; it used 365.2425 days, which is 0.1 yr off at 126 kyr ([#181]).
- A GPU build with nvc++ 26.5 no longer hangs at the first step of a run with
  `control.has_hydraulic_diffusion` ([#200]).

### Removed

- The old consolidation notebooks `1d_consolidation-plot.ipynb` and
  `2d_consolidation-plot.ipynb` and the input `2d-consolidation.cfg` in
  `benchmarks/`.
  The traction columns and analytical comparison are in
  `benchmarks/poromechanics/`.

## [2.0.2] - 2026-09-17

DOI: [10.5281/zenodo.20330979](https://doi.org/10.5281/zenodo.20330979).
A patch release on top of 2.0.0; the full list of merged pull requests is in the
[release notes](https://github.com/GeoFLAC/DynEarthSol/releases/tag/v2.0.2).
There is no 2.0.1: its tag was spent on a release that had to be withdrawn, and
a published release's tag name cannot be reused.

### Added

- A total-strain-invariant slip rate for rate-and-state friction, selected by
  `rsf_slip_rate_projection_option`, with an optional aging-law timestep bound
  `rsf_dtheta_max`. The strain-rate-based simple-shear benchmark and the paper
  localization configurations come with it ([#91]).
- Homogeneous absolute initial stress at zero gravity, via
  `initial_stress_option` and `initial_stress` ([#91]).
- `mass_scaling_reference_speed`, selecting the K/rho elastic-speed ceiling for
  global velocity scaling instead of the historical G/rho ([#91]).
- SPR stress recovery for remeshing, with a free-surface pin, a surface-relative
  reference and a Deborah-number blend ([#71], [#74]).
- Run-time reporting of the host, device and thread count, and two-digit exit codes
  ([#86]).
- This changelog, which DEVELOPING.md's release workflow had required without the
  file existing.

### Changed

- Boost, libomp and HDF5 are located automatically on Linux and macOS, so a
  fresh clone builds with a plain `make` ([#78], [#81]).
- `mmg` and `nanoflann` are proper git submodules ([#68]).
- Global shape-derivative arrays eliminated, and OpenMP/OpenACC defect fixes,
  for a measured 1.55x and 2.17x ([#70], [#86]).

### Fixed

- Restart is deterministic, and checkpoints carry the lagged state that was
  missing ([#72]).
- Remeshing robustness, restart metadata, and GPU and build fixes ([#76]).
- Rate-and-state aging-law timestep bounds are recomputed from the current
  velocity, and a 1e-16 rate floor is applied to state evolution ([#91]).
- Plastic strain is zeroed again on remesh gap elements ([#93]).
- GPU build failures under nvc++ 26.5 ([#90]).

### Removed

- `control.mixed_stress_reference_viscosity`, which the SPR stress remap
  replaced. An unknown key is a hard error, so a 2.0.0 configuration file that
  sets it no longer loads ([#71]).

### Documentation

- goSPL coupling limitations clarified ([#92]).

## [2.0.0] - 2026-05-19

DOI: [10.5281/zenodo.20293558](https://doi.org/10.5281/zenodo.20293558).
Forty-two merged pull requests; the full list is in the
[release notes](https://github.com/GeoFLAC/DynEarthSol/releases/tag/v2.0.0).

Exit codes: 1 user input, 2 IO, 10 triangulation or tetrahedralization,
11 runtime, 12 assertion (a programming error). 2.0.2 replaces them with
two-digit codes ([#86]).

### Added

- Poroelasticity ([#2], [#3]).
- Rate-and-state friction, with a monitor ([#11], [#51]).
- Rayleigh damping ([#18]).
- GPU acceleration and parallelization across the code, later extended with a
  BVH knn search for irregular grids ([#25], [#49], [#56]).
- MMG mesh optimization and MMG mesh initialization ([#44], [#45], [#57]).
- Regular-mesh support ([#16]).
- Multi-segment weak zones, alongside a unified 3D lateral-face velocity
  boundary condition dispatch ([#65]).
- Two-way DES-goSPL coupling, on the ASPECT-FastScape scheme ([#63]).
- `Array2D` structure-of-arrays layouts ([#55]).
- Functional test configurations, and CI with HDF5 ([#40]).
- A profiling level, and timing and performance statistics ([#36], [#39]).
- 2vtk VTKHDF update mode ([#42]).
- Surface-only interpolation for sediment deposits during remeshing, and 3D
  marker correction for surface processes ([#15], [#29]).

### Changed

- **Breaking.** Output and checkpoint files moved from NetCDF to HDF5, which also
  lets ParaView read model data directly ([#34], [#35]).
- **Breaking.** `info_display_interval` is now `info_display_step_interval`
  ([#46]).
- `MatProps` and `Output` simplified, legacy code dropped, and remeshing memory
  management improved ([#37]).

### Fixed

- Stress in `MatProps::rh_evp`, and a missing `break` for the same branch in
  `update_stress()` ([#12], [#24]).
- CPU and HDF5 correctness in barycentric coordinates, interpolation, OpenMP and
  HDF5 output ([#48]), and an index limit in `interpolate_nd` ([#54]).
- Meshing and NumPy compatibility ([#58]), and `normal_vector_of_facet()`,
  `MarkerSet::read_chkpt_file()` and `find_acm_elem_ratios()` ([#33]).
- macOS OpenMP installation and scripts ([#50]).
- Further rounds of bug fixes, including around rate-and-state friction and the
  3D dome parameters ([#13], [#17], [#66]).

### Removed

- `libadaptivity` ([#30]).

## [1.0.0] - 2020-07-01

First tagged release. It predates the changelog and the GitHub release notes; see
the [`v1.0.0`](https://github.com/GeoFLAC/DynEarthSol/releases/tag/v1.0.0) tag.

[Unreleased]: https://github.com/GeoFLAC/DynEarthSol/compare/v2.0.2...master
[2.0.2]: https://github.com/GeoFLAC/DynEarthSol/compare/v2.0.0...v2.0.2
[2.0.0]: https://github.com/GeoFLAC/DynEarthSol/compare/v1.0.0...v2.0.0
[1.0.0]: https://github.com/GeoFLAC/DynEarthSol/releases/tag/v1.0.0
[#2]: https://github.com/GeoFLAC/DynEarthSol/pull/2
[#3]: https://github.com/GeoFLAC/DynEarthSol/pull/3
[#11]: https://github.com/GeoFLAC/DynEarthSol/pull/11
[#12]: https://github.com/GeoFLAC/DynEarthSol/pull/12
[#13]: https://github.com/GeoFLAC/DynEarthSol/pull/13
[#15]: https://github.com/GeoFLAC/DynEarthSol/pull/15
[#16]: https://github.com/GeoFLAC/DynEarthSol/pull/16
[#17]: https://github.com/GeoFLAC/DynEarthSol/pull/17
[#18]: https://github.com/GeoFLAC/DynEarthSol/pull/18
[#24]: https://github.com/GeoFLAC/DynEarthSol/pull/24
[#25]: https://github.com/GeoFLAC/DynEarthSol/pull/25
[#29]: https://github.com/GeoFLAC/DynEarthSol/pull/29
[#30]: https://github.com/GeoFLAC/DynEarthSol/pull/30
[#33]: https://github.com/GeoFLAC/DynEarthSol/pull/33
[#34]: https://github.com/GeoFLAC/DynEarthSol/pull/34
[#35]: https://github.com/GeoFLAC/DynEarthSol/pull/35
[#36]: https://github.com/GeoFLAC/DynEarthSol/pull/36
[#37]: https://github.com/GeoFLAC/DynEarthSol/pull/37
[#39]: https://github.com/GeoFLAC/DynEarthSol/pull/39
[#40]: https://github.com/GeoFLAC/DynEarthSol/pull/40
[#42]: https://github.com/GeoFLAC/DynEarthSol/pull/42
[#44]: https://github.com/GeoFLAC/DynEarthSol/pull/44
[#45]: https://github.com/GeoFLAC/DynEarthSol/pull/45
[#46]: https://github.com/GeoFLAC/DynEarthSol/pull/46
[#48]: https://github.com/GeoFLAC/DynEarthSol/pull/48
[#49]: https://github.com/GeoFLAC/DynEarthSol/pull/49
[#50]: https://github.com/GeoFLAC/DynEarthSol/pull/50
[#51]: https://github.com/GeoFLAC/DynEarthSol/pull/51
[#54]: https://github.com/GeoFLAC/DynEarthSol/pull/54
[#55]: https://github.com/GeoFLAC/DynEarthSol/pull/55
[#56]: https://github.com/GeoFLAC/DynEarthSol/pull/56
[#57]: https://github.com/GeoFLAC/DynEarthSol/pull/57
[#58]: https://github.com/GeoFLAC/DynEarthSol/pull/58
[#63]: https://github.com/GeoFLAC/DynEarthSol/pull/63
[#65]: https://github.com/GeoFLAC/DynEarthSol/pull/65
[#66]: https://github.com/GeoFLAC/DynEarthSol/pull/66
[#68]: https://github.com/GeoFLAC/DynEarthSol/pull/68
[#70]: https://github.com/GeoFLAC/DynEarthSol/pull/70
[#71]: https://github.com/GeoFLAC/DynEarthSol/pull/71
[#72]: https://github.com/GeoFLAC/DynEarthSol/pull/72
[#74]: https://github.com/GeoFLAC/DynEarthSol/pull/74
[#75]: https://github.com/GeoFLAC/DynEarthSol/issues/75
[#76]: https://github.com/GeoFLAC/DynEarthSol/pull/76
[#78]: https://github.com/GeoFLAC/DynEarthSol/pull/78
[#81]: https://github.com/GeoFLAC/DynEarthSol/pull/81
[#86]: https://github.com/GeoFLAC/DynEarthSol/pull/86
[#90]: https://github.com/GeoFLAC/DynEarthSol/pull/90
[#91]: https://github.com/GeoFLAC/DynEarthSol/pull/91
[#92]: https://github.com/GeoFLAC/DynEarthSol/pull/92
[#93]: https://github.com/GeoFLAC/DynEarthSol/pull/93
[#95]: https://github.com/GeoFLAC/DynEarthSol/pull/95
[#96]: https://github.com/GeoFLAC/DynEarthSol/pull/96
[#97]: https://github.com/GeoFLAC/DynEarthSol/pull/97
[#104]: https://github.com/GeoFLAC/DynEarthSol/pull/104
[#105]: https://github.com/GeoFLAC/DynEarthSol/pull/105
[#110]: https://github.com/GeoFLAC/DynEarthSol/pull/110
[#113]: https://github.com/GeoFLAC/DynEarthSol/pull/113
[#114]: https://github.com/GeoFLAC/DynEarthSol/pull/114
[#117]: https://github.com/GeoFLAC/DynEarthSol/pull/117
[#118]: https://github.com/GeoFLAC/DynEarthSol/issues/118
[#119]: https://github.com/GeoFLAC/DynEarthSol/pull/119
[#125]: https://github.com/GeoFLAC/DynEarthSol/pull/125
[#129]: https://github.com/GeoFLAC/DynEarthSol/pull/129
[#135]: https://github.com/GeoFLAC/DynEarthSol/pull/135
[#136]: https://github.com/GeoFLAC/DynEarthSol/pull/136
[#137]: https://github.com/GeoFLAC/DynEarthSol/pull/137
[#138]: https://github.com/GeoFLAC/DynEarthSol/issues/138
[#144]: https://github.com/GeoFLAC/DynEarthSol/issues/144
[#145]: https://github.com/GeoFLAC/DynEarthSol/pull/145
[#146]: https://github.com/GeoFLAC/DynEarthSol/pull/146
[#150]: https://github.com/GeoFLAC/DynEarthSol/pull/150
[#152]: https://github.com/GeoFLAC/DynEarthSol/pull/152
[#153]: https://github.com/GeoFLAC/DynEarthSol/pull/153
[#160]: https://github.com/GeoFLAC/DynEarthSol/pull/160
[#161]: https://github.com/GeoFLAC/DynEarthSol/pull/161
[#163]: https://github.com/GeoFLAC/DynEarthSol/pull/163
[#164]: https://github.com/GeoFLAC/DynEarthSol/pull/164
[#165]: https://github.com/GeoFLAC/DynEarthSol/pull/165
[#167]: https://github.com/GeoFLAC/DynEarthSol/pull/167
[#168]: https://github.com/GeoFLAC/DynEarthSol/pull/168
[#169]: https://github.com/GeoFLAC/DynEarthSol/pull/169
[#170]: https://github.com/GeoFLAC/DynEarthSol/pull/170
[#171]: https://github.com/GeoFLAC/DynEarthSol/pull/171
[#172]: https://github.com/GeoFLAC/DynEarthSol/pull/172
[#174]: https://github.com/GeoFLAC/DynEarthSol/pull/174
[#177]: https://github.com/GeoFLAC/DynEarthSol/pull/177
[#181]: https://github.com/GeoFLAC/DynEarthSol/pull/181
[#186]: https://github.com/GeoFLAC/DynEarthSol/pull/186
[#188]: https://github.com/GeoFLAC/DynEarthSol/pull/188
[#196]: https://github.com/GeoFLAC/DynEarthSol/pull/196
[#197]: https://github.com/GeoFLAC/DynEarthSol/pull/197
[#198]: https://github.com/GeoFLAC/DynEarthSol/pull/198
[#199]: https://github.com/GeoFLAC/DynEarthSol/pull/199
[#200]: https://github.com/GeoFLAC/DynEarthSol/pull/200
[#202]: https://github.com/GeoFLAC/DynEarthSol/pull/202
[#207]: https://github.com/GeoFLAC/DynEarthSol/pull/207
[#204]: https://github.com/GeoFLAC/DynEarthSol/pull/204
[#208]: https://github.com/GeoFLAC/DynEarthSol/pull/208
[#209]: https://github.com/GeoFLAC/DynEarthSol/pull/209
[#210]: https://github.com/GeoFLAC/DynEarthSol/pull/210
[#213]: https://github.com/GeoFLAC/DynEarthSol/pull/213
[#217]: https://github.com/GeoFLAC/DynEarthSol/pull/217
[#219]: https://github.com/GeoFLAC/DynEarthSol/pull/219
[#220]: https://github.com/GeoFLAC/DynEarthSol/pull/220
[#221]: https://github.com/GeoFLAC/DynEarthSol/pull/221
[#224]: https://github.com/GeoFLAC/DynEarthSol/pull/224
[#235]: https://github.com/GeoFLAC/DynEarthSol/issues/235
[#237]: https://github.com/GeoFLAC/DynEarthSol/pull/237
[#239]: https://github.com/GeoFLAC/DynEarthSol/issues/239
[#241]: https://github.com/GeoFLAC/DynEarthSol/pull/241
[#242]: https://github.com/GeoFLAC/DynEarthSol/pull/242
[#243]: https://github.com/GeoFLAC/DynEarthSol/pull/243
[#244]: https://github.com/GeoFLAC/DynEarthSol/pull/244
[#245]: https://github.com/GeoFLAC/DynEarthSol/pull/245
[#246]: https://github.com/GeoFLAC/DynEarthSol/pull/246
[#247]: https://github.com/GeoFLAC/DynEarthSol/pull/247
[#248]: https://github.com/GeoFLAC/DynEarthSol/pull/248
[#249]: https://github.com/GeoFLAC/DynEarthSol/pull/249
[#250]: https://github.com/GeoFLAC/DynEarthSol/pull/250
[#251]: https://github.com/GeoFLAC/DynEarthSol/pull/251
[#252]: https://github.com/GeoFLAC/DynEarthSol/pull/252
[#253]: https://github.com/GeoFLAC/DynEarthSol/pull/253
[#254]: https://github.com/GeoFLAC/DynEarthSol/pull/254
[#255]: https://github.com/GeoFLAC/DynEarthSol/pull/255
[#256]: https://github.com/GeoFLAC/DynEarthSol/pull/256
[#257]: https://github.com/GeoFLAC/DynEarthSol/pull/257
[#258]: https://github.com/GeoFLAC/DynEarthSol/pull/258
[#259]: https://github.com/GeoFLAC/DynEarthSol/pull/259
[#260]: https://github.com/GeoFLAC/DynEarthSol/pull/260
[#261]: https://github.com/GeoFLAC/DynEarthSol/pull/261
[#262]: https://github.com/GeoFLAC/DynEarthSol/pull/262
[#263]: https://github.com/GeoFLAC/DynEarthSol/pull/263
[#264]: https://github.com/GeoFLAC/DynEarthSol/pull/264
[#265]: https://github.com/GeoFLAC/DynEarthSol/pull/265
[#266]: https://github.com/GeoFLAC/DynEarthSol/pull/266
[#267]: https://github.com/GeoFLAC/DynEarthSol/pull/267
[#268]: https://github.com/GeoFLAC/DynEarthSol/pull/268
[#269]: https://github.com/GeoFLAC/DynEarthSol/pull/269
[#270]: https://github.com/GeoFLAC/DynEarthSol/pull/270
[#271]: https://github.com/GeoFLAC/DynEarthSol/pull/271
[#272]: https://github.com/GeoFLAC/DynEarthSol/pull/272
<!-- #273 to #350 are here in advance: pull requests that each add a line here conflict.
     GitHub sends a /pull/ link to the issue if the number is one. -->
[#273]: https://github.com/GeoFLAC/DynEarthSol/pull/273
[#274]: https://github.com/GeoFLAC/DynEarthSol/pull/274
[#275]: https://github.com/GeoFLAC/DynEarthSol/pull/275
[#276]: https://github.com/GeoFLAC/DynEarthSol/pull/276
[#277]: https://github.com/GeoFLAC/DynEarthSol/pull/277
[#278]: https://github.com/GeoFLAC/DynEarthSol/pull/278
[#279]: https://github.com/GeoFLAC/DynEarthSol/pull/279
[#280]: https://github.com/GeoFLAC/DynEarthSol/pull/280
[#281]: https://github.com/GeoFLAC/DynEarthSol/pull/281
[#282]: https://github.com/GeoFLAC/DynEarthSol/pull/282
[#283]: https://github.com/GeoFLAC/DynEarthSol/pull/283
[#284]: https://github.com/GeoFLAC/DynEarthSol/pull/284
[#285]: https://github.com/GeoFLAC/DynEarthSol/pull/285
[#286]: https://github.com/GeoFLAC/DynEarthSol/pull/286
[#287]: https://github.com/GeoFLAC/DynEarthSol/pull/287
[#288]: https://github.com/GeoFLAC/DynEarthSol/pull/288
[#289]: https://github.com/GeoFLAC/DynEarthSol/pull/289
[#290]: https://github.com/GeoFLAC/DynEarthSol/pull/290
[#291]: https://github.com/GeoFLAC/DynEarthSol/pull/291
[#292]: https://github.com/GeoFLAC/DynEarthSol/pull/292
[#293]: https://github.com/GeoFLAC/DynEarthSol/pull/293
[#294]: https://github.com/GeoFLAC/DynEarthSol/pull/294
[#295]: https://github.com/GeoFLAC/DynEarthSol/pull/295
[#296]: https://github.com/GeoFLAC/DynEarthSol/pull/296
[#297]: https://github.com/GeoFLAC/DynEarthSol/pull/297
[#298]: https://github.com/GeoFLAC/DynEarthSol/pull/298
[#299]: https://github.com/GeoFLAC/DynEarthSol/pull/299
[#300]: https://github.com/GeoFLAC/DynEarthSol/pull/300
[#301]: https://github.com/GeoFLAC/DynEarthSol/pull/301
[#302]: https://github.com/GeoFLAC/DynEarthSol/pull/302
[#303]: https://github.com/GeoFLAC/DynEarthSol/pull/303
[#304]: https://github.com/GeoFLAC/DynEarthSol/pull/304
[#305]: https://github.com/GeoFLAC/DynEarthSol/pull/305
[#306]: https://github.com/GeoFLAC/DynEarthSol/pull/306
[#307]: https://github.com/GeoFLAC/DynEarthSol/pull/307
[#308]: https://github.com/GeoFLAC/DynEarthSol/pull/308
[#309]: https://github.com/GeoFLAC/DynEarthSol/pull/309
[#310]: https://github.com/GeoFLAC/DynEarthSol/pull/310
[#311]: https://github.com/GeoFLAC/DynEarthSol/pull/311
[#312]: https://github.com/GeoFLAC/DynEarthSol/pull/312
[#313]: https://github.com/GeoFLAC/DynEarthSol/pull/313
[#314]: https://github.com/GeoFLAC/DynEarthSol/pull/314
[#315]: https://github.com/GeoFLAC/DynEarthSol/pull/315
[#316]: https://github.com/GeoFLAC/DynEarthSol/pull/316
[#317]: https://github.com/GeoFLAC/DynEarthSol/pull/317
[#318]: https://github.com/GeoFLAC/DynEarthSol/pull/318
[#319]: https://github.com/GeoFLAC/DynEarthSol/pull/319
[#320]: https://github.com/GeoFLAC/DynEarthSol/pull/320
[#321]: https://github.com/GeoFLAC/DynEarthSol/pull/321
[#322]: https://github.com/GeoFLAC/DynEarthSol/pull/322
[#323]: https://github.com/GeoFLAC/DynEarthSol/pull/323
[#324]: https://github.com/GeoFLAC/DynEarthSol/pull/324
[#325]: https://github.com/GeoFLAC/DynEarthSol/pull/325
[#326]: https://github.com/GeoFLAC/DynEarthSol/pull/326
[#327]: https://github.com/GeoFLAC/DynEarthSol/pull/327
[#328]: https://github.com/GeoFLAC/DynEarthSol/pull/328
[#329]: https://github.com/GeoFLAC/DynEarthSol/pull/329
[#330]: https://github.com/GeoFLAC/DynEarthSol/pull/330
[#331]: https://github.com/GeoFLAC/DynEarthSol/pull/331
[#332]: https://github.com/GeoFLAC/DynEarthSol/pull/332
[#333]: https://github.com/GeoFLAC/DynEarthSol/pull/333
[#334]: https://github.com/GeoFLAC/DynEarthSol/pull/334
[#335]: https://github.com/GeoFLAC/DynEarthSol/pull/335
[#336]: https://github.com/GeoFLAC/DynEarthSol/pull/336
[#337]: https://github.com/GeoFLAC/DynEarthSol/pull/337
[#338]: https://github.com/GeoFLAC/DynEarthSol/pull/338
[#339]: https://github.com/GeoFLAC/DynEarthSol/pull/339
[#340]: https://github.com/GeoFLAC/DynEarthSol/pull/340
[#341]: https://github.com/GeoFLAC/DynEarthSol/pull/341
[#342]: https://github.com/GeoFLAC/DynEarthSol/pull/342
[#343]: https://github.com/GeoFLAC/DynEarthSol/pull/343
[#344]: https://github.com/GeoFLAC/DynEarthSol/pull/344
[#345]: https://github.com/GeoFLAC/DynEarthSol/pull/345
[#346]: https://github.com/GeoFLAC/DynEarthSol/pull/346
[#347]: https://github.com/GeoFLAC/DynEarthSol/pull/347
[#348]: https://github.com/GeoFLAC/DynEarthSol/pull/348
[#349]: https://github.com/GeoFLAC/DynEarthSol/pull/349
[#350]: https://github.com/GeoFLAC/DynEarthSol/pull/350
