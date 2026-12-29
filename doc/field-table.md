# Adding a field: how to use the field table

`field_table.hpp` has one row for each member of `Variables` and `SurfaceInfo`, and for the other data
of a frame. A row says in which steps the field can change, which calls of a step change it, in their
order, which file saves it, how a restart gets it back and how a remesh carries it. The table does not
allocate, write, read or carry the field: you write that code. In a build with `fieldcheck=1`, as in CI,
DES stops with exit code 60 if a frame, a restart or a remesh loses a field, if a call is missing or out of
order, if a field changes in another step or another call than those of its row, or if a derived field is out
of date. No check sees
[some mistakes](#what-the-checks-do-not-see). The option is off by default, so that no production run stops
on a check: without it, a restart only warns of a known gap that makes the run continue in another way.

```sh
make ndims=2 fieldcheck=1                     # build with the checks
./dynearthsol2d --list-fields                 # print the table, and the functions that a run must call
python3 tests/functional/check_field_table.py # find a member or a dataset without a row
```

## What to do for each change

| you | do |
|---|---|
| add a member to `Variables` or `SurfaceInfo` | add its row: [Add a field](#add-a-field) |
| write a new dataset that a frame computes from other fields | add a `computed(FRAME)` row in `OTHER_DATA` |
| write or read another dataset of a field that has a row | add its name to the row's `datasets` |
| compute a derived field from another input | add a row for the input to `INPUTS`: [Marks](#marks) |
| change a field in another call of a step | add the call to the field's row, at its place in the order; `main` if the time loop itself changes it |
| change a field in more or fewer steps than before | change the frequency in its row: [Choose the row](#choose-the-row) |
| add another function that computes a derived field | add its name to the field's row, `derived("f, g", ...)`, and a `MARK_CALL()` to it |
| add another way to carry a field through a remesh | call `mark_carried()` where its last transfer ends |
| add a function that `init()`, every step, every slow step or every remesh must call | add its row to `UPDATE_CALLS`, at its place in the order of the calls: [Marks](#marks). If the main loop calls it, also describe it in [time-step.md](time-step.md) |
| add a function that only a changed input needs, such as `compute_mass()` | no row in `UPDATE_CALLS`: the `derived()` rows of its fields name it, it has a `MARK_CALL()`, and `INPUTS` has its inputs. If the main loop calls it, add it to `WITHOUT_ROW` in `check_field_table.py` |
| change when or where a step calls a function | change the cadence, the `when` or the place of its row, and [time-step.md](time-step.md) |
| add an option that turns a field on or off | change the row's `held when` |
| remove or rename a member | change its row; the compiler finds a row that names no member |
| keep state in a static variable, in a class other than `Variables`, or in a file that a restart reads | add a row in `OTHER_DATA`; no check finds it for you |

## Add a field

The example is `max_strain`: for each element, the largest second invariant of the strain so
far. A run needs it to continue, so it is state.

**1. Declare it** in `Variables` (`parameters.hpp`).

```cpp
double_vec *max_strain = nullptr;   // largest second invariant of the strain so far
```

**2. Add its row** in `field_table.hpp`. [Choose the row](#choose-the-row) explains it.

```cpp
/* field       kind                                              held when datasets */
 F(max_strain, state(STEP, "update_max_strain", FRAME, NEAREST), ALWAYS,   "max strain") \
```

**3. Allocate it** in `allocate_variables()` (`fields.cxx`). A field that the remesh does not
carry must also get its new length in `reallocate_variables()`.

```cpp
var.max_strain = new double_vec(e, 0);
```

**4. Update it.** Put `MARK_CALL()` at the head of the function, before an MPI dispatch.

```cpp
void update_max_strain(const Variables& var, double_vec& max_strain)
{
    MARK_CALL(var);
    #pragma omp parallel for default(none) shared(var, max_strain)
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e)
        max_strain[e] = std::max(max_strain[e], second_invariant((*var.strain)[e]));
}
```

Say when a step calls it, with a row of `UPDATE_CALLS` in `field_table.hpp`. The cadence is `INIT` if
`init()` calls it, and `STEP|ISOSTASY` if the isostasy adjustment calls it too. The rows are in the
order of the calls:

```cpp
/* function                 cadence  when */ \
 F(update_max_strain,        STEP,   true) \
```

This loop does not run on the ranks of an MPI build. For that, follow "Adding a distributed
kernel" in [mpi.md](mpi.md).

Name a member function with its class: `F(Output::average_fields, ...)`.

If a step does not make the call, makes it too late, or the function has no `MARK_CALL()`, the
run stops. It also stops if another call of a step changes the field, as the row of step 2 names only
this one. If only the slow steps update the field, both rows say `SLOW` instead of `STEP`, and the run
stops if the field changes in another step.

**5. Write it** in `Output::_write()` (`output.cxx`), or in `Output::write_checkpoint_arrays()` if
only a restart needs it (`CHKPT`). The name must be the row's.

```cpp
bin.write_cell_array(*var.max_strain, "max strain");
```

**6. Read it** in `restart()` (`dynearthsol.cxx`). A restart that reads a new dataset also needs
a higher `RESTART_REVISION`; the comment in `binaryio.hpp` says what goes with it.

```cpp
bin.read_array(*var.max_strain, "max strain");
```

**7. Carry it through a remesh**, and clear its mark after the transfer. A `NEAREST` element
field goes in `nn_interpolate_elem_fields()` (`nn-interpolation.cxx`); a `LINEAR` nodal field
goes in `barycentric_node_interpolation()` (`brc-interpolation.cxx`).

```cpp
double_vec *new_max_strain = new double_vec(e);
inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.max_strain, *new_max_strain, e);
#pragma acc wait
delete var.max_strain;
var.max_strain = new_max_strain;
mark_carried(var, {FIELD(max_strain)});
```

An optional field that new material enters with zero, such as another strain history, needs less: add it
to the loop over `history` in the same function, and to the `mark_carried()` before that loop.

Four other places change what an element has gone through, such as its plastic strain. No check finds a
field that one of them misses:

- `correct_boundary_elements()` (`bc.cxx`) dilutes it when sediment makes the element grow. The field's row
  then also names `surface_processes`;
- `correct_bottom_rock()` (`bc.cxx`) does the same when rock enters through a restored bottom;
- `restore_inflow_profiles()` (`remeshing.cxx`) sets it to zero in the material that enters at a side wall;
- `correct_surface()` (`mpi_simulation.cxx`) sends the diluted value to the other ranks.

**8. Test it**: [Test the change](#test-the-change).

## Choose the row

**Section.** The section decides which MPI ranks hold the field. No check finds a field in the
wrong section.

| the field is | section |
|---|---|
| per node or per element, and a distributed kernel reads it | the `MPI_` section of its type |
| held by every rank, but not distributed with the mesh | `EVERY_RANK_FIELDS` |
| used on rank 0 only, such as markers and surface data | `RANK_ZERO_FIELDS` |
| not a member of `Variables` or `SurfaceInfo` | `OTHER_DATA`, with its name as a string |

**kind.** Take the first line that fits.

| question | kind |
|---|---|
| Does nothing read it after the step that wrote it? | `scratch(STEP, at_remesh)` |
| Can a restart compute the same bits from other saved fields? | `derived("function", frequency, calls, at_remesh)`, with the function that rebuilds it at a restart; then any other that computes it, after a comma |
| Does the run continue differently without it? | `state(frequency, calls, where, at_remesh)` |
| Is it only for the user? | `output(frequency, calls, where, at_remesh)` |
| Does a frame compute it from other fields? | `computed(where)` |

A field computed from the velocity or the stress is often not `derived()`: a restart has the
values of the end of the step, and the update may have used those of its start.

If the saved value is behind by design, add `.holds(LAG)` or `.holds(PENDING)`. If a frame saves
a field that a restart rebuilds, add `.saved_in(FRAME)`.

**The arguments and the other columns**

| argument or column | value | checked |
|---|---|---|
| frequency | when the field can change, from the table below; join several with `\|` | that one of the calls runs in such steps (compiler); that the field changes in no other step, in every step of a run |
| calls | `"f, g"`: the calls of a step that change the field, in the order of `UPDATE_CALLS`, with `main` for the time loop itself. Leave it out for a field that no step changes, and for a `derived()` field that only its own function changes | the names and their order (compiler); that no other call changes the field, in a few steps of a run |
| where | `FRAME`, `CHKPT` (the `/Checkpoint` group), `MARKER`, or `NONE` | each frame; the group only for `FRAME` or `CHKPT` alone |
| function | the functions that allocate or compute the field | that each exists, and has a `MARK_CALL()` if the row says `REBUILT` (script) |
| at_remesh | carried: `NEAREST`, `LINEAR`, `INTEGRAL`, `RECOVERED`, `RELOCATED`; not carried: `REBUILT`, `RESET`, `KEPT` | that a carried field is carried, not how |
| held when | a C++ expression of `param` and `var` that is true when the run has the field; for an optional field, its pointer: `var.max_strain` | each frame, by its datasets |
| datasets | the names, separated by commas; `?` after a name that only some frames have, `*` after the start of several names | each frame and restart |

The comments beside the enums in `field_table.hpp` define every value.

**The frequency**

| value | the field can change in |
|---|---|
| `STEP` | any step |
| `SLOW` | every step number that `slow_updates_interval` (10) divides |
| `CHECK` | the steps with a mesh check, every `mesh.quality_check_step_interval` steps |
| `SURFACE` | any step, but only in a run with a surface process or with `mesh.is_restoring_bottom_every_step` |
| `NEW_DT` | the steps that choose a new time step, see `can_choose_dt()` in `geometry.cxx` |
| `WRITE` | the steps that write a frame |
| `INIT` | the start of the run: no step changes it |
| `REMESH` | a remesh. Say it for a `KEPT` field that `remesh()` changes, and for a field that no step changes |

Take the rarest that is true. `STEP` is always accepted, but then the run cannot see a change in a wrong step.
A row of `OTHER_DATA` has a frequency too, for the reader only.

## Marks

The checks need five facts: which calls a step must make, which of them change a field, in which steps
they do, what a derived field is computed from, and which transfer of a remesh carries a field. No function
lists the fields that it writes: each field's own row names the calls.

In each step, the checks look at these moments. Green is what you write, blue is automatic, and at red the
run stops and names the field or function:

```mermaid
flowchart LR
    subgraph start ["step starts"]
        direction TB
        a1["mark_due"] -.-> x1["previous step:<br/>call skipped,<br/>field out of date or<br/>changed in a wrong step"]
    end
    subgraph each ["each f(), in order"]
        direction TB
        a2["MARK_CALL"] -.-> x2["wrong order<br/>or step"]
        a3["compare fields"] -.-> x3["row does not<br/>name f()"]
    end
    subgraph frame ["frame"]
        direction TB
        a4["check_frame"] -.-> x4["call skipped,<br/>field out of date"]
    end
    subgraph remesh ["remesh"]
        direction TB
        a5["mark_carried"] -.-> x5["field not<br/>carried"]
    end
    start --> each --> frame --> remesh ~~~ space["&emsp;&emsp;"]
    classDef auto fill:#ddf4ff,stroke:#0969da,color:#0a3069
    classDef you fill:#dafbe1,stroke:#1a7f37,color:#044f1e
    classDef stop fill:#ffebe9,stroke:#cf222e,color:#82071e
    classDef group fill:none,stroke:#8c959f
    style space fill:none,stroke:none
    class a1,a3,a4 auto
    class a2,a5 you
    class x1,x2,x3,x4,x5 stop
    class start,each,frame,remesh group
```

- **A call is due** from the start of its step, remesh or `init()` until the `MARK_CALL()` of its
  function. A frame, or the end of `init()`, of a step, of an isostasy step or of a remesh, stops the
  run if a call is still due.
- **The order of the rows is the order of the calls.** A `MARK_CALL()` stops the run if the call of
  an earlier row is still due. A function that is called at several places in this order has a row
  for each. For example, `update_force()` has another row, as the explicit solver calls it again at
  the new pressure of finite-density water. Only a row with the cadence `EVENT` has no fixed place:
  `mark_stale(var, {CALL(f)})` makes `f()` due.
- **A field changes only in the steps that its row names.** The run keeps a checksum of each field that cannot
  change in every step. It compares it before the next step that can change the field, and at each frame and
  remesh. So the check covers every step, and the message gives the steps since the last comparison. In the
  same way, a function of `UPDATE_CALLS` stops the run if it is called in a step that none of its rows allows.
- **A field changes only in the calls that its row names.** The run looks at all fields but the scratch ones
  at the start and the end of each marked call, in steps 1 to 3 and 10, in the first step with a mesh check
  and in the one after it. A change during a marked call belongs to that call, also if a function that it
  calls makes the change. A change between two marked calls belongs to `main`. As the calls have a fixed
  order, this fixes the order in which a step changes the fields. `--list-fields` prints it, for the calls of
  `UPDATE_CALLS`.
- **A derived field is stale** if an input changed after the field was computed. `INPUTS` says what the
  inputs are. The function that computes the field records a checksum of each one, and the end of a step, a
  frame, a restart or a remesh compares it with a new checksum. So no code marks the change, and a change that
  its author did not think of stops the run too.
- **A carried field is stale** from the start of a remesh until its last transfer.

What you write:

- **`MARK_CALL(var)`** at the head of a function of `UPDATE_CALLS`, and of a function that a `derived()`
  row with `REBUILT` names, not inside an `if` or a loop: it lasts until the function returns. It finds the
  rows by the function's own name.
- **A row of `INPUTS`**, `F(input, derived fields, when)`, for each field that a derived field is
  computed from. For example, `coord` for the volume, and the volume for the masses.
- **`mark_carried(var, {FIELD(a), FIELD(b)})`** in a remesh, only where the last transfer of these fields
  ends: a correction can follow the first one.
- **`refresh_materials()` and `update_volume()`** instead of the function without `Variables`.
- **`mark_stale(var, {FIELD(x)})`** only where a function leaves another value in a derived field on
  purpose, as the hydraulic step does with the pressure storage.
- **`MARK_CALL_BUT(left_out, var)`** instead for a function that does not always compute all its derived
  fields, such as `compute_mass()` with the pressure storage. `left_out` is `FIELD(x)` if this call leaves
  `x` out, else -1. `x` then stays stale if its inputs changed.
- **`MARK_CALL_IF(applies, var)`** instead for a function that can also work on another array, as
  `apply_vbcs()` can.

## Messages

| message | cause |
|---|---|
| `'x' of parameters.hpp has no row in field_table.hpp` | step 2 is missing (script) |
| `FIELD() names no member in field_table.hpp` | the row is missing, or the name in `FIELD()` is wrong (compiler) |
| `the row of x in INPUTS names a field that is no member in field_table.hpp` | the name of the input or of a derived field is wrong (compiler) |
| `CALL() names no function of UPDATE_CALLS in field_table.hpp, or one with several rows` | the row is missing, or the name in `CALL()` is wrong, such as a member function without its class. With several rows, `CALL()` does not say which is due (compiler) |
| `the row of x must name what changes the field in a step` | the row has a frequency of steps but no calls, or calls but only `INIT` or `REMESH`; a name has no row in `UPDATE_CALLS`; or the names are not in the order of its rows (compiler) |
| `the row of x lets the field change in steps in which none of its calls runs, or names a call that runs in other steps only` | the frequency and the calls do not fit, such as `CHECK` with only a call that `UPDATE_CALLS` has as `SLOW`; or it is `EVENT` or `ISOSTASY`, which are for functions only (compiler) |
| `no member named 'x' in 'Variables'` | the row's name is wrong (compiler) |
| `'x' has N rows in field_table.hpp` | a second row for the same field (script) |
| `a state() row of field_table.hpp is neither saved nor a known gap` | the row says `NONE` (compiler) |
| `no source file defines f(), which its row says rebuilds it` | the function name in `derived()` is wrong (script) |
| `dataset 'x' is in no row of field_table.hpp` | the name in the code and the row differ (script) |
| `Output: the frame lacks 'x'` | step 5 is missing, or `held when` is true too often |
| `Output: the frame holds 'x', which field_table.hpp does not list for this run` | the name is in no row, or `held when` is false when it must be true |
| `Output: 'x' is outside the frame's /Checkpoint group` (or `in`) | the write and the row's `where` differ |
| `The step left x out of date, at step N: its input y changed`, `The isostasy adjustment left x out of date`, `Output: x can be out of date, and a restart from this frame rebuilds it` | `y` changed after `x` was computed: the call that computes `x` is missing or comes too early, or something changes `y` later |
| `The step skipped f()`, `Output: before this frame, the run skipped f()`, `The remesh skipped f()`, `init() skipped f()`, `The isostasy adjustment skipped f()` | the call is missing, or its `when` in `UPDATE_CALLS` is true too often |
| `The run calls f() before g(), whose row in UPDATE_CALLS comes first` | the call of `g()` is missing or comes too late, or its `when` is true too often. If the new order is right, move the row |
| `refresh_materials() got a list that lacks an element whose materials changed` | the list of the call is too short, or an earlier change of the materials has no `refresh_materials()` |
| `f() changes x in step N, but the row of x does not name f` | add `f` to the row at its place in the order, or do not change `x` there |
| `The time loop changes x in step N, but the row of x does not name main` | the same for code between the calls: name `main`, or move the change into a call |
| `x changed in step N to M, but its row lets it change only at: slow` (or another frequency) | the code changes `x` in a wrong step. If the step is right, change the frequency in the row |
| `The run calls f() in step N, which is not a step of its rows in UPDATE_CALLS` | the call is outside the `if` of its interval, or the cadence or the `when` of its rows is wrong |
| `The remesh changes x, but its row does not say REMESH` | do not change `x` there, or add `REMESH` to the frequency of the row |
| `x is not allocated` | step 3 is missing, or `held when` is true too often |
| `the time loop calls f(), which has no row in UPDATE_CALLS` | add the row, or add `f()` to `WITHOUT_ROW` in the script if another check finds a missing call or it changes no field (script) |
| `no part of the time loop calls f(), which WITHOUT_ROW names` | remove it from `WITHOUT_ROW` (script) |
| `MARK_CALL() is in a function that no row names` | the row of `UPDATE_CALLS`, or the name in a `derived()` row, is missing or differs, or two rows of `UPDATE_CALLS` differ only in the class (compiler) |
| `f(), which UPDATE_CALLS lists, has no MARK_CALL()`, `f(), which the row of x names, has no MARK_CALL()` | add it at the head of `f()` (script) |
| `The restart did not read 'x'` | step 6 is missing, or the restart leaves the dataset unread on purpose: then call `mark_read()` there |
| `The restart did not rebuild x` | `restart()` does not call the function that computes it, or reads or changes an input after the call |
| `The restart rebuilt x to another value than 'y' of the frame` | the function that rebuilds `x` read other inputs than the last update of the run did |
| `The remesh did not rebuild x` | `remesh()` does not call the function that computes it, or calls it before an input has its last value |
| `The remesh did not carry x` | step 7 is missing, or the transfer does not call `mark_carried()` |
| `The remesh left N values in x for M of the new mesh` | the array kept its old length: carry it or reallocate it |

Do not silence a message with a mark or a changed row. First find out which is wrong, the code
or the row.

**Known gaps.** `.holds(GAP)` and `lost()` mark an existing bug: the run warns and continues. A build
without `fieldcheck=1` warns only of those that make a restart continue in another way. No check
sees the gap of an `output()` or `state()` row: there `.holds(GAP)` only tells the reader.
`is_known_gap()` can limit a gap to the options that have the bug, so that the run stops with the
others. Do not use them for a new field. The change that fixes a gap also puts the correct value in
the row, and the check then protects the field.

## What the checks do not see

- an input of a derived field without a row in `INPUTS`;
- a saved field that no step updates although it should, such as an assignment that is missing beside
  the calls;
- in a distributed MPI run, an input that changed after its derived fields were computed, except the
  markers and the material fractions: rank 0 does not hold the other present fields. Runs without MPI, or
  on one CPU rank, check the same main loop;
- a missing call that computes a derived field, in a run whose inputs do not change, such as a phase-change
  option without a conversion: test with a run in which they do;
- an option or a setting that no CI test uses, as the default build does not check it: add a test;
- a missing part of a function that has a `MARK_CALL()`, such as the dilution of a strain history by new
  sediment ([Add a field](#add-a-field), step 7);
- a missing call, in `init()`, a remesh or another function, of a function that neither `UPDATE_CALLS` nor a
  `derived()` row names, and a missing correction after the transfer of a remesh;
- the order inside a function, of the code between the calls, and of a function without a row that
  only the middle of a step needs;
- a value that only the middle of a step uses and a later update replaces, such as the mass that
  `compute_mass()` gives `update_force()` after the pore pressure;
- an initial value that `init()` assigns itself instead of in a function of `UPDATE_CALLS`, and with
  the pseudo-transient solver the strain rate, stress, force and velocity of the isostasy
  adjustment, or on a fixed mesh with finite-density water its force and velocity. A restart test
  does not find them either: compare the first frame with that of the parent commit;
- a missing allocation of a field whose `held when` is its own pointer, as the run then does not seem
  to hold it, or of a `KEPT` field, which is not of the nodes or elements;
- a restart that reads nothing of a field whose `held when` looks at the field itself, such as the
  side profiles or the point sources: the run then does not seem to hold it;
- the output schedule: a frame that is never written;
- a wrong value, a wrong kind or a wrong section. The restart test finds a `scratch()` field that a
  later step needs, as no frame saves it;
- which way a remesh carries a field;
- a frequency that is too wide, such as `STEP` for a field that only slow steps change;
- a change in a wrong step that something undoes before the next comparison, or after the last frame;
- a change of a field by a call that its row does not name, if it occurs only in steps that the run does not
  look at, such as at the first yielding, or after a restart from a later step;
- in a distributed MPI run, a change by a wrong call, and a change in a wrong step except of the fields of
  `RANK_ZERO_FIELDS`, the markers and the material fractions;
- any change of a field that is not a number or an array of numbers, such as the boundary facets, the node
  supports or the point sources, and of the markers' data except the number, element, material and place in
  the element;
- a name in a row for a change that never occurs.

So the restart test is always part of the work.

## Test the change

Build with `fieldcheck=1`. Run these with a mesh that remeshes, relief and a surface process, and with
the averaged fields both on and off. From `tests/functional`:

```sh
python3 check_field_table.py

python3 restart_every_frame.py ../../dynearthsol2d 2d-ep-irregular.cfg OUT --restarts-only \
  --set sim.max_steps=600 --set sim.output_step_interval=200 --set mesh.quality_check_step_interval=200 \
  --set sim.has_output_during_remeshing=yes --set mesh.min_quality=0.99 --set mesh.meshing_option=90 \
  --set mesh.poly_filename=2d-ridge.poly --set control.surface_process_option=1 \
  --set control.surface_diffusivity=1e-3 --set sim.is_outputting_averaged_fields=yes
```

1. Run it again with `sim.is_outputting_averaged_fields=no` and `sim.output_step_interval=193`:
   the frames then come between the mesh checks.
2. Add the options that turn your field on, and see in the frames that it changes: a restart of a constant
   field always passes. Nothing yields in this setup. For a field that follows the plastic strain, add weak
   rock: `--set 'mat.cohesion0=[1e4]' --set 'mat.cohesion1=[1e4]' --set 'mat.friction_angle0=[2]'
   --set 'mat.friction_angle1=[2]'`.
3. Compare the frames with those of the parent commit:
   `python3 compare_runs.py OUT_PARENT OUT --model fresh --report report.json`. The only
   difference must be your new dataset, unless you changed the physics.
4. For a field in an `MPI_` section, also run `mpi/run_mpi.py`.
5. Remove one step of your change, such as the write, and see that the run stops.
   `check_broken_builds.py` does this for fields that exist, and CI runs it.
