# Agent instructions for DynEarthSol

Conventions are in [CONTRIBUTING.md](CONTRIBUTING.md); its "AI-assisted
contributions" section is the policy you work under. This file holds only what
you cannot infer from the tree.

- Parameter names come from `examples/defaults.cfg` or `./dynearthsol2d --help`.
  Never guess one.
- The same sources build `dynearthsol2d` and `dynearthsol3d`; every change must
  compile with both `make ndims=2` and `make ndims=3`. Compiling is not
  verification: anything that can alter results gets `make set` on the parent
  commit and `make cmp` in `benchmarks-cores/` before you report it done.
  `benchmarks-cores/test-tiny.cfg` is a one-second smoke test.
- Issues and pull requests use the templates under `.github/` verbatim; never
  bypass them with `gh pr create --fill` or a hand-written body, and never open
  either or reply to a review without the user's explicit instruction.
- Commit messages follow the "Commit messages" section, with a `Co-Authored-By`
  trailer naming you.
- Assistants tend to write history into comments and docs, and to add files
  and classes. Read "Code comments" before you write a comment or doc text, and
  "Source files and classes" before you add a file or a class. Check a change
  you review against both.
- No result may depend on the number of OpenMP threads: sums of doubles and
  lists that threads fill follow "Design notes" in `CONTRIBUTING.md`. Elementary
  functions follow "Rules for new code" in `doc/cpu-gpu-comparison.md`, or a GPU
  run cannot be compared exactly with a CPU run.
- A new member of `Variables` gets a row in `field_table.hpp`: follow "Add a
  field" in `doc/field-table.md`. A function that `init()`, every step, slow
  step or remesh must call gets a row in `UPDATE_CALLS` and has a
  `MARK_CALL()`. The rows are in the order of the calls, and the row of a field
  gives the steps in which it can change and the calls that change it. Build
  with `fieldcheck=1`, as CI does: such a run stops if a call or a field is
  missing or out of order, if a field changes in another step or call than those
  of its row, or if a derived field is out of date. If the main loop calls it,
  it also gets its line in `doc/time-step.md` (see below). An input of a derived
  field gets a row in `INPUTS`: no check reminds you of it. A per-node or
  per-element field that a distributed kernel reads goes in an `MPI_` section,
  or MPI runs never distribute it: it stays `nullptr` on every rank and is never
  gathered back for output, checkpoints or remeshing.
  `tests/functional/check_field_table.py` finds a missing row; compare results
  with `tests/functional/mpi/run_mpi.py`.
  A new value of an option read inside a distributed kernel goes into
  `check_mpi_support()` in `input.cxx` only once it works under MPI.
- An OpenACC loop that can also run on root's management mesh (code that a
  management operation calls, such as remeshing, phase changes or output) needs
  `if(des_acc_offload_enabled())`: in a GPU MPI build that mesh stays on the
  host. To make a kernel run on every MPI rank, follow "Adding a distributed
  kernel" in `doc/mpi.md`.
- `doc/time-step.md` describes one time step: the order of the main loop in
  `main()` (`dynearthsol.cxx`) and the equations of each stage. A change to that
  order, to its cadences (every step, `slow_updates_interval`, the quality
  check), or to what a stage computes updates the note in the same commit. A
  stage is any function the main loop calls to advance the state, for example
  `update_force()` with the damping, `update_velocity()`,
  `apply_vbcs()`, `update_mesh()`, `compute_mass()`, `compute_dt()`,
  `compute_dvoldt()`, `compute_edvoldt()`, `NMD_stress()`, `update_stress()`,
  `rotate_stress()`, `update_temperature()`, `update_pore_pressure()`,
  `HydraulicStep::advance()`, `update_porosity()`, `run_physical_step_explicit()`,
  `run_physical_step_pt()`, `surface_processes()`, `phase_changes()`,
  `remesh_if_needed()` and `remesh()`. A new option that changes one of them
  gets its line in the matching section. A change that leaves every stage's
  equations and the order unchanged, such as a refactor, does not.
- When a user asks to learn DES, to be tutored, or to set up a case themselves
  with your guidance, follow `skills/des-guided-setup/SKILL.md`: the user
  chooses the cfg values and predicts their effect, and you question and check.
