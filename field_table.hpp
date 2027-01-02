#ifndef DYNEARTHSOL3D_FIELD_TABLE_HPP
#define DYNEARTHSOL3D_FIELD_TABLE_HPP

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <initializer_list>

#include "parameters.hpp"
#include "matprops.hpp"
#ifdef USEMPI
#include "mpi_simulation.hpp"
#endif
#include "utils.hpp"

// What a run keeps, where a frame saves it and how a restart gets it back: one row
//   F(name, kind, held when, datasets)
// for each member of Variables and SurfaceInfo, and for the other data of a frame. kind is one of
// the functions below, such as state(). held when is an expression of param and var: true while
// the run holds the field, and for a saved field while a frame does. A dataset name ending in ? is
// in some of those frames only, and one ending in * starts several names.
// `dynearthsol2d --list-fields` prints the table. The MPI_ sections are also the lists of the
// fields that the compute ranks hold: MPI kernels read a field that is in none of them as
// nullptr. In a build with fieldcheck=1, check_frame(), check_remesh() and check_restart() compare
// each frame, remesh and restart with the table; tests/functional/check_field_table.py finds a member
// or a dataset without a row, a function that a row names and that does not exist or has no
// MARK_CALL(), and a call of the time loop without a row.
// doc/field-table.md says how to add a field.
namespace field_table {

// Whether a run is checked against the tables. Without make fieldcheck=1, which CI sets, there are no
// marks, and a restart only warns of the known gaps that make the run continue in another way.
#ifdef FIELD_CHECK
constexpr bool field_check = true;
#else
constexpr bool field_check = false;
#endif

enum Role {
    STATE,      // needed to continue the run
    DERIVED,    // rebuilt from the state
    OUTPUT,     // for the user only
    SCRATCH,    // holds nothing between its uses
    UNUSED      // no code reads it
};

// When a field can change, or when the run calls a function of UPDATE_CALLS. The check build stops if a
// field changes in another step than the ones of its row: is_step_of() says which steps these are.
enum Cadence {
    NEVER = 0,
    INIT = 1,       // the start of the run
    REMESH = 2,     // a remesh. A field that also changes in a step says so only if it is KEPT
    CHECK = 8,      // each step with a mesh check, every mesh.quality_check_step_interval steps
    SLOW = 16,      // every slow_updates_interval steps
    STEP = 32,      // any step
    WRITE = 64,     // each step that writes a frame
    NEW_DT = 256,   // each step that chooses a new dt, see can_choose_dt()
    SURFACE = 512,  // each step of a run with a surface process or mesh.is_restoring_bottom_every_step
    // Only for functions:
    EVENT = 4,      // when another function makes it due, or needs it
    ISOSTASY = 128  // each step of isostasy_adjustment()
};
constexpr unsigned STEPS = CHECK|SLOW|STEP|WRITE|NEW_DT|SURFACE;   // the ones of the time loop

enum Where {
    NONE = 0,
    FRAME = 1,
    CHKPT = 2,      // the /Checkpoint group of the frame
    MARKER = 4      // the frame, or its marker file
};

// The value a frame holds.
enum AtFrame {
    ABSENT,
    CURRENT,
    LAG,        // of the last update, which not every step makes
    PENDING,    // another field of the frame holds a change not applied yet
    WINDOW,     // of the open averaging window; not saved
    GAP         // known gap: can be out of date or rebuilt to another value; a check of it only warns
};

// How remesh() gets the field onto the new mesh, with the default options: a conservative remap
// option, or control.fluid_mass_option = 1 for the temperature, makes some fields INTEGRAL.
enum AtRemesh {
    KEPT,       // not of the nodes or elements, though remesh() can set it; or computed for a frame
    MESHED,     // the new mesh itself
    NEAREST,    // from the nearest old element, or the mean of the old ones that a new one overlaps
    LINEAR,     // interpolated in the old element that holds the new node
    INTEGRAL,   // carried so that its total over the mesh is kept
    RECOVERED,  // carried, then corrected on the new mesh
    RELOCATED,  // points in the material, found again by their positions
    REBUILT,    // not carried: computed on the new mesh, by remesh() or by the next step
    RESET       // not carried: starts again, at the latest before its next use
};
constexpr bool is_carried(AtRemesh at_remesh) { return at_remesh >= NEAREST && at_remesh <= RELOCATED; }

constexpr bool ALWAYS = true;

// How a restart gets the field: one of these, or the function that rebuilds it.
constexpr char READ[] = "read";
constexpr char LOST[] = "not restored";     // known gap: a restart that needs the field warns
constexpr char UNNEEDED[] = "-";

struct Kind {
    Role role;
    unsigned cadence;           // bits of Cadence: when the field can change
    const char *calls;          // the calls of a step that change it, separated by commas in the order of
                                // UPDATE_CALLS, and main for the time loop outside these calls
    unsigned where;             // bits of Where
    const char *restart;
    AtFrame at_frame;
    AtRemesh at_remesh;

    // For a field whose frames do not hold the CURRENT value.
    constexpr Kind holds(AtFrame value) const
    {
        Kind kind = *this;
        kind.at_frame = value;
        return kind;
    }
    // For a field that a frame saves although a restart rebuilds it.
    constexpr Kind saved_in(unsigned place) const
    {
        Kind kind = holds(CURRENT);
        kind.where = place;
        return kind;
    }
};

// The kinds of a row. calls: for a field that a step changes. where: NONE for a field that no frame saves.
constexpr Kind saved(Role role, unsigned cadence, const char *calls, unsigned where, AtRemesh at_remesh)
{
    return {role, cadence, calls, where, where ? READ : UNNEEDED, where ? CURRENT : ABSENT, at_remesh};
}
constexpr Kind state(unsigned cadence, const char *calls, unsigned where, AtRemesh at_remesh)
{
    return saved(STATE, cadence, calls, where, at_remesh);
}
constexpr Kind state(unsigned cadence, unsigned where, AtRemesh at_remesh)
{
    return saved(STATE, cadence, "", where, at_remesh);
}
constexpr Kind output(unsigned cadence, const char *calls, unsigned where, AtRemesh at_remesh)
{
    return saved(OUTPUT, cadence, calls, where, at_remesh);
}
constexpr Kind output(unsigned cadence, unsigned where, AtRemesh at_remesh)
{
    return saved(OUTPUT, cadence, "", where, at_remesh);
}
// function: rebuilds the field. The first of several, separated by commas, does so at a restart. Without
// calls, no other function changes the field in a step.
constexpr Kind derived(const char *function, unsigned cadence, const char *calls, AtRemesh at_remesh)
{
    return {DERIVED, cadence, calls, NONE, function, ABSENT, at_remesh};
}
constexpr Kind derived(const char *function, unsigned cadence, AtRemesh at_remesh)
{
    return derived(function, cadence, "", at_remesh);
}
constexpr Kind scratch(unsigned cadence, AtRemesh at_remesh)
{
    return {SCRATCH, cadence, "", NONE, UNNEEDED, ABSENT, at_remesh};
}
// Written from other fields; no restart reads it.
constexpr Kind computed(unsigned where) { return {OUTPUT, WRITE, "", where, UNNEEDED, CURRENT, KEPT}; }
// State that no restart restores, a known gap.
constexpr Kind lost(unsigned cadence) { return {STATE, cadence, "", NONE, LOST, ABSENT, KEPT}; }
constexpr Kind unused() { return {UNUSED, NEVER, "", NONE, UNNEEDED, ABSENT, KEPT}; }

} // namespace field_table

// The interval of the slow steps, whose functions are expensive and have inputs that change slowly.
constexpr int slow_updates_interval = 10;

#define MPI_NODE_VECTORS(F) \
 /* field                          kind                                                    held when                              datasets */ \
 F(volume_n,                       derived("compute_mass", STEP, "HydraulicStep::advance, HydraulicStep::surface_exchange, compute_mass", REBUILT), \
                                                                                           ALWAYS,                                "") \
 F(mass,                           derived("compute_mass", STEP, REBUILT),                 ALWAYS,                                "") \
 F(tmass,                          derived("compute_mass", STEP, REBUILT),                 ALWAYS,                                "") \
 F(nodal_pressure_storage,         derived("compute_mass", STEP, "HydraulicStep::begin, compute_mass", REBUILT), \
                                                                                           ALWAYS,                                "") \
 F(ymass,                          derived("compute_mass", STEP, REBUILT),                 ALWAYS,                                "") \
 F(temperature,                    state(STEP, "update_temperature, surface_processes, HydraulicStep::advance", FRAME, LINEAR), \
                                                                                           ALWAYS,                                "temperature") \
 F(water_saturation_in_new_pores,  state(STEP, "HydraulicStep::advance", FRAME, INTEGRAL), var.new_porosity_at_vertex,            "created pore saturation") \
 F(ppressure,                      state(STEP, "update_pore_pressure, HydraulicStep::advance", FRAME, RECOVERED), \
                                                                                           ALWAYS,                                "pore pressure") \
 F(pending_pressure_drop,          state(STEP, "update_pore_pressure, HydraulicStep::advance", CHKPT, RECOVERED), \
                                                                                           param.control.has_hydraulic_diffusion, "pending pore pressure increment") \
 F(fluid_source,                   derived("assemble_well_source", INIT|REMESH, REBUILT),  ALWAYS,                                "") \
 F(fluid_point_source,             scratch(STEP, RESET),                                   var.fluid_point_source,                "") \
 F(heat_source,                    scratch(STEP, RESET),                                   var.heat_source,                       "") \
 F(injected_heat_rate,             scratch(STEP, RESET),                                   var.injected_heat_rate,                "") \
 F(injected_volume_rate,           scratch(STEP, RESET),                                   var.injected_volume_rate,              "") \
 F(solid_mass,                     state(INIT|REMESH|SURFACE, "HydraulicStep::surface_exchange", FRAME, INTEGRAL),  var.fixed_stress_buffer,  "solid mass") \
 F(solid_capacity,                 state(INIT|REMESH|SURFACE, "HydraulicStep::surface_exchange", FRAME, INTEGRAL),  var.fixed_stress_buffer,  "solid heat capacity") \
 F(fixed_stress_buffer,            state(STEP, "HydraulicStep::advance", FRAME|CHKPT, INTEGRAL), \
                                                                                           var.fixed_stress_buffer,               "hydraulic split buffer, hydraulic content model, " \
                                                                                                                                  "hydraulic coupling version") \
 F(pending_temperature,            state(STEP, "HydraulicStep::advance", FRAME, INTEGRAL), var.fixed_stress_buffer,               "pending temperature increment") \
 F(init_elem_size_n,               state(INIT|REMESH, CHKPT, LINEAR),                      ALWAYS,                                "init_elem_size_n") \
 F(refined_elem_size_n,            state(INIT|REMESH, CHKPT, LINEAR),                      ALWAYS,                                "refined_elem_size_n") \
 F(volume_growth_n,                derived("update_volume_growth", STEP, "update_volume_growth", REBUILT), var.volume_growth_n,        "")

#define MPI_NODE_ARRAYS(F) \
 /* field          kind                               held when  datasets */ \
 F(coord,          state(STEP, "update_coordinate, surface_processes", FRAME, MESHED), \
                                                      ALWAYS,    "coordinate") \
 F(coord0,         state(INIT|REMESH|SURFACE, "surface_processes", FRAME, LINEAR), \
                                                      ALWAYS,    "coord0") \
 F(vel,            state(STEP, "run_physical_step_pt, update_velocity, apply_platen_velocity, apply_vbcs, HydraulicStep::advance", FRAME, LINEAR), \
                                                      ALWAYS,    "velocity") \
 F(force,          output(STEP, "run_physical_step_pt, update_force", FRAME, REBUILT), \
                                                      ALWAYS,    "force") \
 F(force_residual, output(STEP, "run_physical_step_pt, update_force", FRAME, RESET), \
                                                      param.control.has_PT && var.PT_force_residual_valid, \
                                                                 "PT residual force")

#define MPI_ELEMENT_VECTORS(F) \
 /* field                            kind                                                                            held when                                   datasets */ \
 F(volume,                           derived("update_volume, update_element_volumes, correct_boundary_elements", STEP, \
                                             "surface_processes, update_element_volumes", REBUILT), \
                                                                                                                     ALWAYS,                                     "") \
 F(volume_old,                       state(STEP, "surface_processes, update_element_volumes", CHKPT, NEAREST),       ALWAYS,                                     "volume_old") \
 F(volume_ref,                       state(STEP, "surface_processes, relax_volume_drift", CHKPT, NEAREST),           var.volume_ref,                             "volume_ref") \
 F(penalty_work,                     output(STEP, "accumulate_drift_work", NONE, RESET),                             var.volume_ref,                             "") \
 F(internal_work,                    output(STEP, "accumulate_drift_work", NONE, RESET),                             var.volume_ref,                             "") \
 F(edvoldt,                          scratch(STEP, RESET),                                                           ALWAYS,                                     "") \
 F(plstrain,                         state(STEP, "run_physical_step_pt, update_stress, surface_processes", FRAME, NEAREST), \
                                                                                                                     ALWAYS,                                     "plastic strain") \
 F(delta_plstrain,                   output(STEP, "run_physical_step_pt, update_stress", CHKPT, NEAREST),            ALWAYS,                                     "plastic strain increment") \
 F(plstrain_remesh,                  state(INIT|REMESH|SURFACE, "surface_processes", CHKPT, REBUILT),                ALWAYS,                                     "plstrain_remesh") \
 F(stressyy,                         state(STEP, "run_physical_step_pt, update_stress, NMD_stress, surface_processes, HydraulicStep::advance", CHKPT, RECOVERED), \
                                                                                                                     param.mat.is_plane_strain,                  "stressyy") \
 F(dpressure,                        scratch(STEP, RESET),                                                           ALWAYS,                                     "") \
 F(viscosity,                        output(STEP, "run_physical_step_pt, update_stress", FRAME, REBUILT),            ALWAYS,                                     "viscosity") \
 F(old_mean_stress,                  scratch(STEP, RESET),                                                           param.control.has_hydraulic_diffusion,      "") \
 F(radiogenic_source,                state(INIT|REMESH, FRAME, NEAREST),                                             ALWAYS,                                     "radiogenic source") \
 F(dyn_fric_coeff,                   state(STEP, "run_physical_step_pt, update_stress", FRAME, NEAREST),             param.mat.rheol_type & MatProps::rh_rsf,    "dynamic friction coefficient") \
 F(state_variable,                   state(STEP, "run_physical_step_pt, update_stress", FRAME, NEAREST),             param.mat.rheol_type & MatProps::rh_rsf,    "friction state variable") \
 F(porosity,                         state(SURFACE, "surface_processes", FRAME, INTEGRAL),                           var.porosity && !var.pore_strain,           "porosity") \
 F(pending_shear_heat,               state(STEP, "update_temperature, accumulate_shear_heat, HydraulicStep::advance", FRAME|CHKPT, INTEGRAL), \
                                                                                                                     var.pending_shear_heat,                     "pending shear heat, shear heat version") \
 F(shear_heating_rate,               state(STEP, "run_physical_step_pt, update_stress, accumulate_shear_heat", FRAME, NEAREST), \
                                                                                                                     var.shear_heating_rate,                     "shear heating") \
 F(pore_strain,                      state(STEP, "update_porosity, restore_surface_porosity, HydraulicStep::advance", CHKPT, INTEGRAL), \
                                                                                                                     var.pore_strain,                            "pore strain, pore closure version") \
 F(pore_closure_strain,              scratch(STEP, RESET),                                                           var.pore_closure_strain,                    "") \
 F(recoverable_dilation,             state(STEP, "update_porosity, restore_surface_porosity, HydraulicStep::advance", FRAME, NEAREST), \
                                                                                                                     var.recoverable_dilation,                   "pore dilation") \
 F(plastic_volume_strain_increment,  output(STEP, "run_physical_step_pt, update_stress", FRAME, NEAREST),            var.recoverable_dilation,                   "plastic volume increment") \
 F(matrix_pressure,                  state(STEP, "update_pore_pressure", FRAME, INTEGRAL),                           var.matrix_pressure,                        "matrix pressure") \
 F(structural_porosity,              state(STEP, "update_porosity, surface_processes, HydraulicStep::advance", FRAME, INTEGRAL), \
                                                                                                                     var.structural_porosity && var.pore_strain, "structural porosity") \
 F(plastic_pore_content,             state(STEP, "update_pore_pressure, update_porosity, surface_processes, HydraulicStep::advance", FRAME, INTEGRAL), \
                                                                                                                     var.plastic_pore_content,                   "plastic pore content") \
 F(pending_plastic_pore_content,     state(STEP, "run_physical_step_pt, update_pore_pressure, update_stress, update_porosity, surface_processes, HydraulicStep::advance", FRAME, INTEGRAL), \
                                                                                                                     var.plastic_pore_content,                   "pending plastic pore content")

// One contiguous row per simplex in local corner order.
#define MPI_ELEMENT_CORNERS(F) \
 /* field                  kind                          held when                   datasets */ \
 F(new_porosity_at_vertex, state(STEP, "HydraulicStep::advance, HydraulicStep::surface_exchange", CHKPT, INTEGRAL), \
                                                         var.new_porosity_at_vertex, "created pore volume fractions")

#define MPI_ELEMENT_ARRAYS(F) \
 /* field            kind                               held when             datasets */ \
 F(stress,           state(STEP, "run_physical_step_pt, update_stress, NMD_stress, surface_processes, HydraulicStep::advance, rotate_stress", FRAME, RECOVERED), \
                                                        ALWAYS,               "stress") \
 F(strain,           state(STEP, "run_physical_step_pt, update_stress, surface_processes, rotate_stress", FRAME, NEAREST), \
                                                        ALWAYS,               "strain") \
 F(strain_rate,      state(STEP, "run_physical_step_pt, update_strain_rate, update_stress, surface_processes", FRAME, REBUILT), \
                                                        ALWAYS,               "strain-rate") \
 F(slip_eigenstrain, state(STEP, "prepare_prescribed_slip", CHKPT, RESET), \
                                                        var.slip_eigenstrain, "prescribed slip eigenstrain")

// Copied at partitioning; kernels leave these tables unchanged, and root sends the rows
// again when its phase changes or surface deposition change them.
#define MPI_IMMUTABLE_ELEMENT_TABLES(F) \
 /* field              kind                                       held when               datasets */ \
 F(material_fractions, state(SLOW|SURFACE, "phase_changes, surface_processes", CHKPT, INTEGRAL), \
                                                                  var.material_fractions, "material volume fractions")

// Outside the MPI_ sections, but on every rank: each rank builds its own topology, surface index
// and scratch, and mpi_simulation.cxx sends the scalars, the sums and the surface arrays.
#define EVERY_RANK_FIELDS(F) \
 /* field                       kind                                                                       held when                              datasets */ \
 /* time and speed */ \
 F(steps,                       state(STEP, "main", FRAME, KEPT),                                          ALWAYS,                                "steps") \
 F(time,                        state(STEP, "main", FRAME, KEPT),                                          ALWAYS,                                "time_sec") \
 F(dt,                          state(NEW_DT, "main", CHKPT, REBUILT).holds(LAG),                          ALWAYS,                                "dt") \
 F(opening_rate,                scratch(STEP, RESET),                                                      var.fixed_stress_buffer,               "") \
 F(max_relative_water_mass_rate, scratch(STEP, RESET),                                                     var.fixed_stress_buffer,               "") \
 F(hydro_step_limit,            derived("compute_mass", STEP, "update_pore_pressure, compute_mass", RESET), param.control.has_hydraulic_diffusion, "") \
 F(thermal_step_limit,          derived("compute_mass", STEP, "update_temperature, compute_mass", RESET),  has_temperature_transport(param),       "") \
 F(motion_dt,                   state(STEP, "main", CHKPT, KEPT),                                          ALWAYS,                                "motion dt, motion dt version") \
 F(max_vbc_val,                 derived("init_var", INIT, KEPT).saved_in(CHKPT),                           ALWAYS,                                "max_vbc_val") \
 F(max_global_vel_mag,          state(NEW_DT, "compute_dt", CHKPT, REBUILT).holds(LAG),                    ALWAYS,                                "max_global_vel_mag") \
 F(global_dt_min,               output(NEW_DT, "compute_dt", NONE, REBUILT),                               ALWAYS,                                "") \
 F(last_remesh_time,            state(REMESH, CHKPT, KEPT),                                                ALWAYS,                                "last_remesh_time") \
 F(nremesh,                     output(REMESH, NONE, KEPT),                                                ALWAYS,                                "") \
 F(info_display_next_step,      state(CHECK, "main", CHKPT, KEPT),                                         ALWAYS,                                "info_display_next_step") \
 /* mesh and boundaries */ \
 F(nnode,                       state(INIT|REMESH, FRAME, MESHED),                                         ALWAYS,                                "nnode") \
 F(nelem,                       state(INIT|REMESH, FRAME, MESHED),                                         ALWAYS,                                "nelem") \
 F(connectivity,                state(INIT|REMESH, FRAME, MESHED),                                         ALWAYS,                                "connectivity") \
 F(support,                     derived("create_support", INIT|REMESH, REBUILT),                           ALWAYS,                                "") \
 F(bcflag,                      derived("create_boundary_flags", INIT|REMESH, REBUILT).saved_in(FRAME),    ALWAYS,                                "bcflag") \
 F(bnodes,                      derived("create_boundary_nodes", INIT|REMESH, REBUILT),                    ALWAYS,                                "") \
 F(bfacets,                     derived("create_boundary_facets", INIT|REMESH, REBUILT),                   ALWAYS,                                "") \
 F(bnormals,                    state(INIT, CHKPT, KEPT),                                                  ALWAYS,                                "boundary normals") \
 F(edge_vec,                    derived("create_boundary_edges", INIT, KEPT),                              ALWAYS,                                "") \
 F(edge_slot,                   derived("create_boundary_edges", INIT, KEPT),                              ALWAYS,                                "") \
 F(vbc_vertical_div_x0,         derived("init_var", INIT, KEPT),                                           ALWAYS,                                "") \
 F(vbc_vertical_div_x1,         derived("init_var", INIT, KEPT),                                           ALWAYS,                                "") \
 F(vbc_vertical_ratio_x0,       derived("init_var", INIT, KEPT),                                           ALWAYS,                                "") \
 F(vbc_vertical_ratio_x1,       derived("init_var", INIT, KEPT),                                           ALWAYS,                                "") \
 F(side_reference,              state(INIT, CHKPT, KEPT),                                                  var.side_reference,                    "side wall support reference") \
 F(compensation_pressure,       state(INIT, CHKPT, KEPT),                                                  ALWAYS,                                "compensation_pressure") \
 F(bottom_temperature,          state(INIT, CHKPT, KEPT),                                                  ALWAYS,                                "bottom_temperature") \
 /* material */ \
 F(mat,                         derived("allocate_variables, reallocate_variables, refresh_materials", SLOW|CHECK|SURFACE, REBUILT), \
                                                                                                           ALWAYS,                                "") \
 F(elemmarkers,                 derived("create_elemmarkers", SLOW|CHECK, "phase_changes, surface_processes", REBUILT), \
                                                                                                           ALWAYS,                                "") \
 /* fluid and heat */ \
 F(fluid_points,                state(INIT|REMESH, CHKPT, RELOCATED),                                      !var.fluid_points.element.empty(),     "fluid point count, fluid point elements, fluid point weights") \
 F(heat_points,                 state(INIT|REMESH, CHKPT, RELOCATED),                                      !var.heat_points.element.empty(),      "heat point count, heat point elements, heat point weights") \
 F(fluid_balance,               state(STEP, "update_pore_pressure, HydraulicStep::advance, HydraulicStep::surface_exchange", CHKPT, KEPT),  param.control.has_hydraulic_diffusion, "fluid balance?, fluid mass balance?") \
 F(energy_balance,              state(STEP, "HydraulicStep::advance, HydraulicStep::surface_exchange", CHKPT, KEPT), var.energy_balance,                    "sensible energy balance") \
 F(split_energy_balance,        state(STEP, "HydraulicStep::advance", CHKPT, KEPT),                        var.energy_balance,                    "fixed-stress energy balance") \
 F(fluid_pressure_consumed,     state(STEP, "HydraulicStep::advance", CHKPT, RESET),                       var.fixed_stress_buffer,               "hydraulic pressure consumed") \
 F(fluid_reference_temperature, state(INIT, CHKPT, KEPT),                                                  var.fixed_stress_buffer,               "fluid reference temperature, hydraulic reference law") \
 /* solver */ \
 F(l2_residual,                 output(STEP, "run_physical_step_pt, main", NONE, KEPT),                    ALWAYS,                                "") \
 F(PT_initial_residual_max,     state(STEP, "run_physical_step_pt", CHKPT, KEPT),                          param.control.has_PT && param.control.PT_use_running_scale, \
                                                                                                                                                  "PT initial residual maximum") \
 F(PT_skip_scale_update,        state(REMESH|STEP, "run_physical_step_pt", CHKPT, KEPT),                   param.control.has_PT && param.control.PT_use_running_scale, \
                                                                                                                                                  "PT skip scale update") \
 F(PT_force_residual_valid,     derived("restart", STEP, "run_physical_step_pt", RESET),                   param.control.has_PT,                  "") \
 F(slip_step_increment,         scratch(STEP, KEPT),                                                       param.source.slip_option,              "") \
 /* surface */ \
 F(top_elems,                   derived("create_top_elems", INIT|REMESH, REBUILT),                         ALWAYS,                                "") \
 F(ntop_elems,                  derived("create_top_elems", INIT|REMESH, REBUILT),                         ALWAYS,                                "") \
 F(connectivity_surface,        derived("create_surface_connectivity", INIT|REMESH, REBUILT),              ALWAYS,                                "") \
 F(surfinfo.dh,                 state(STEP, "surface_processes", CHKPT, RESET),                            ALWAYS,                                "surface dh") \
 F(surfinfo.dhacc,              state(SURFACE|CHECK, "surface_processes", CHKPT, RESET),                   ALWAYS,                                "dhacc") \
 F(surfinfo.edvacc_surf,        state(SURFACE|CHECK, "surface_processes", CHKPT, NEAREST),                 ALWAYS,                                "dv surface acc, dv surface acc facets") \
 F(surfinfo.max_surf_vel,       state(STEP, "surface_processes", CHKPT, KEPT),                             ALWAYS,                                "max_surf_vel") \
 F(surfinfo.ntop,               derived("create_surface_info, update_surface_info", INIT|REMESH, REBUILT), ALWAYS,                                "") \
 F(surfinfo.etop,               derived("create_surface_info, update_surface_info", INIT|REMESH, REBUILT), ALWAYS,                                "") \
 F(surfinfo.top_nodes,          derived("create_surface_info, update_surface_info", INIT|REMESH, REBUILT), ALWAYS,                                "") \
 F(surfinfo.top_facet_elems,    derived("index_surface", INIT|REMESH, REBUILT),                            ALWAYS,                                "") \
 F(surfinfo.elem_and_nodes,     derived("index_surface", INIT|REMESH, REBUILT),                            ALWAYS,                                "") \
 F(surfinfo.support_surf,       derived("index_surface", INIT|REMESH, REBUILT),                            ALWAYS,                                "") \
 F(surfinfo.arctop_nodes,       derived("index_surface", INIT|REMESH, REBUILT),                            ALWAYS,                                "") \
 F(surfinfo.base_level,         derived("create_surface_info", INIT, KEPT),                                ALWAYS,                                "") \
 F(surfinfo.surf_diff,          derived("create_surface_info", INIT, KEPT),                                ALWAYS,                                "") \
 F(surfinfo.diff_ratio_terrig,  derived("create_surface_info", INIT, KEPT),                                ALWAYS,                                "") \
 F(surfinfo.diff_ratio_marine,  derived("create_surface_info", INIT, KEPT),                                ALWAYS,                                "") \
 F(surfinfo.total_dx,           scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(surfinfo.total_slope,        scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(surfinfo.basin_work,         scratch(SURFACE, RESET),                                                   ALWAYS,                                "") \
 F(surfinfo.basin_report,       scratch(SURFACE, RESET),                                                   ALWAYS,                                "") \
 /* scratch */ \
 F(old_temperature,             scratch(STEP, RESET),                                                      var.old_temperature,                   "") \
 F(ntmp,                        scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(etmp,                        scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(etmp_int,                    scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(tmp_result,                  scratch(STEP, RESET),                                                      ALWAYS,                                "")

// Rank zero alone: mesh management, markers, surface processes, output and the run's record.
// An MPI build refuses high-pass damping, mesh.is_restoring_bottom_every_step and NPROF.
#define RANK_ZERO_FIELDS(F) \
 /* field                        kind                                                                 held when                         datasets */ \
 /* mesh */ \
 F(nseg,                         state(INIT|REMESH, FRAME, MESHED),                                   ALWAYS,                           "nseg") \
 F(segment,                      state(INIT|REMESH, CHKPT, MESHED),                                   ALWAYS,                           "segment") \
 F(segflag,                      state(INIT|REMESH, CHKPT, MESHED),                                   ALWAYS,                           "segflag") \
 F(ref_pressure_e,               derived("update_ref_pressure_e", WRITE, REBUILT),                    ALWAYS,                           "") \
 F(penalty_work_before,          output(REMESH, NONE, KEPT),                                          var.volume_ref,                   "") \
 F(internal_work_before,         output(REMESH, NONE, KEPT),                                          var.volume_ref,                   "") \
 F(side_profile,                 state(REMESH|SURFACE, "main", CHKPT, KEPT),                          has_side_profiles(var),           "side_prof_sizes, side_prof_wall_shift, side_prof_top_rise, " \
                                                                                                                                        "side_prof_*") \
 F(well_pieces,                  state(INIT|REMESH, CHKPT, RELOCATED),                                !var.well_pieces.element.empty(), "well piece count, well piece wells, well piece elements, " \
                                                                                                                                        "well piece starts, well piece ends, well piece means, " \
                                                                                                                                        "well piece lengths") \
 F(regattr,                      scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(cell,                         scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(nx,                           scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(ny,                           scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(nz,                           scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(ncell,                        scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 /* markers */ \
 F(markersets,                   state(SLOW|CHECK, "phase_changes, surface_processes", MARKER, RELOCATED).holds(PENDING), \
                                                                                                      param.sim.has_marker_output,      "markerset.nmarkers, markerset.last_id, markerset.reserved_space, " \
                                                                                                                                        "markerset.eta, markerset.elem, markerset.mattype, markerset.id, " \
                                                                                                                                        "markerset.time, markerset.z, markerset.distance, markerset.slope, " \
                                                                                                                                        "markerset.genesis") \
 F(markers_in_elem,              derived("create_elemmarkers", CHECK, "surface_processes", REBUILT),  ALWAYS,                           "") \
 F(vtopo,                        state(SLOW|CHECK, "phase_changes, main", CHKPT, REBUILT).holds(LAG), var.vtopo,                        "vtopo_len, vtopo_int, vtopo_dbl, vtopo_dbl_len") \
 /* high-pass damping */ \
 F(vel_highpass_mean,            state(STEP, "update_highpass_mean", CHKPT, LINEAR),                  var.vel_highpass_mean,            "high-pass mean velocity") \
 F(highpass_rate,                state(INIT, CHKPT, KEPT),                                            var.vel_highpass_mean,            "high-pass damping rate") \
 F(highpass_averaging_time,      state(INIT, CHKPT, KEPT),                                            var.vel_highpass_mean,            "high-pass averaging time") \
 F(vel_highpass_mean_from_chkpt, scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 /* bottom that each step restores */ \
 F(boundary_elems,               derived("create_boundary_elems", INIT|REMESH, REBUILT),              param.mesh.is_restoring_bottom_every_step, \
                                                                                                                                        "") \
 F(nboundary_elems,              derived("create_boundary_elems", INIT|REMESH, REBUILT),              param.mesh.is_restoring_bottom_every_step, \
                                                                                                                                        "") \
 F(nbottom_nodes,                derived("create_boundary_elems", INIT|REMESH, REBUILT),              param.mesh.is_restoring_bottom_every_step, \
                                                                                                                                        "") \
 F(bottom_strain_jump,           scratch(STEP, RESET),                                                param.mesh.is_restoring_bottom_every_step, \
                                                                                                                                        "") \
 F(bottom_inflow,                state(SURFACE, "surface_processes", CHKPT, RESET),                   param.mesh.is_restoring_bottom_every_step, \
                                                                                                                                        "bottom inflow") \
 /* run and output */ \
 F(last_step_dt,                 state(STEP, "main", CHKPT, KEPT),                                    ALWAYS,                           "last step dt") \
 F(initial_equilibrium_done,     state(INIT, CHKPT, KEPT),                                            param.control.has_PT,             "initial equilibrium done") \
 F(checkpoint_stage,             state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "checkpoint stage") \
 F(nremesh_prior,                state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "nremesh") \
 F(reference_frame_time,         state(WRITE, "main", CHKPT, KEPT),                                   ALWAYS,                           "reference_frame_time") \
 F(output_start_time,            state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "output start time") \
 F(output_start_step,            state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "output start step") \
 F(output_next_regular_frame,    state(WRITE, "main", CHKPT, KEPT),                                   ALWAYS,                           "next regular frame") \
 F(output_schedule_restored,     scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(output,                       derived("main", INIT, KEPT),                                         ALWAYS,                           "") \
 F(earthquake,                   state(STEP, "update_earthquake_tracking, main", CHKPT, KEPT),        var.earthquake,                   "earthquake in progress, earthquake last output step, " \
                                                                                                                                        "earthquake moment") \
 F(gospl_coupling,               state(SURFACE, "surface_processes", CHKPT, KEPT),                    var.gospl_coupling,               "gospl coupling steps, gospl coupling years, " \
                                                                                                                                        "gospl coupling remeshes, gospl coupling surface") \
 F(noutput,                      output(WRITE, "main", NONE, KEPT),                                   ALWAYS,                           "") \
 F(nphasechange,                 output(SLOW, "phase_changes", NONE, KEPT),                           ALWAYS,                           "") \
 F(nsurface,                     output(STEP, "main", NONE, KEPT),                                    ALWAYS,                           "") \
 F(func_time,                    output(STEP, "phase_changes, main", NONE, KEPT),                     ALWAYS,                           "") \
 F(field_watch,                  scratch(STEP, KEPT),                                                 var.field_watch,                  "") \
 F(stale_fields,                 scratch(STEP, KEPT),                                                 var.stale_fields,                 "") \
 F(input_sums,                   scratch(STEP, KEPT),                                                 var.input_sums,                   "")

#define UNUSED_FIELDS(F) \
 /* field                       kind      held when  datasets */ \
 F(neighbor,                    unused(), ALWAYS,    "") \
 F(contact,                     unused(), ALWAYS,    "") \
 F(ctmp,                        unused(), ALWAYS,    "") \
 F(ncontact,                    unused(), ALWAYS,    "") \
 F(melt_markers,                unused(), ALWAYS,    "") \
 F(surfinfo.efacet_top,         unused(), ALWAYS,    "") \
 F(surfinfo.arctop_facet_elems, unused(), ALWAYS,    "") \
 F(surfinfo.terrig_diffusivity, unused(), ALWAYS,    "") \
 F(surfinfo.terrig_dpeth_coeff, unused(), ALWAYS,    "") \
 F(surfinfo.ero_rate,           unused(), ALWAYS,    "") \
 F(surfinfo.src_locs,           unused(), ALWAYS,    "") \
 F(surfinfo.landform_map,       unused(), ALWAYS,    "") \
 F(surfinfo.drainage,           unused(), ALWAYS,    "") \
 F(surfinfo.ntops,              unused(), ALWAYS,    "") \
 F(surfinfo.nbots,              unused(), ALWAYS,    "") \
 F(surfinfo.tops,               unused(), ALWAYS,    "") \
 F(surfinfo.coasts,             unused(), ALWAYS,    "") \
 F(surfinfo.bots,               unused(), ALWAYS,    "") \
 F(surfinfo.top_elev,           unused(), ALWAYS,    "") \
 F(surfinfo.bot_elev,           unused(), ALWAYS,    "")

// Data outside Variables, members that only some builds have, and datasets that a frame computes
// from the fields above. The names are strings: no compiler check sees one that is wrong.
#define OTHER_DATA(F) \
 /* field                                             kind                                       held when                                      datasets */ \
 /* state outside Variables */ \
 F("mpi",                                             derived("main", INIT, KEPT),               ALWAYS,                                        "") \
 F("gospl_driver",                                    derived("main", INIT, KEPT),               param.control.surface_process_option == 11,    "") \
 F("gospl_mesh.npz",                                  lost(INIT),                                param.control.surface_process_option == 11,    "") \
 F("GoSPL's own surface",                             lost(STEP),                                var.gospl_coupling && !var.gospl_coupling->surface.empty(), "") \
 F("Output, the open averaging window",               state(STEP, NONE, RESET).holds(WINDOW),    param.sim.is_outputting_averaged_fields,       "") \
 F("Output, the last averaged velocity",              output(CHECK, FRAME, LINEAR),              param.sim.is_outputting_averaged_fields && param.mesh.quality_check_step_interval > 1, \
                                                                                                                                                "velocity averaged") \
 F("Output, the last averaged elements",              output(CHECK, FRAME, NEAREST),             param.sim.is_outputting_averaged_fields && param.mesh.quality_check_step_interval > 1, \
                                                                                                                                                "strain-rate averaged, stress averaged, " \
                                                                                                                                                "plastic strain-rate averaged") \
 F("Output, the frame counter",                       derived("main", WRITE, KEPT),              ALWAYS,                                        "") \
 F("Output, the memory peak and start time",          output(WRITE, NONE, KEPT),                 ALWAYS,                                        "") \
 F("monitor points",                                  state(INIT|REMESH, CHKPT, RELOCATED),      param.monitor.enabled,                         "monitor point count, monitor point elements, " \
                                                                                                                                                "monitor point weights, monitor point positions") \
 F("monitor CSV files",                               derived("monitor_initialize", STEP, KEPT), param.monitor.enabled,                         "") \
 F("HydraulicStep",                                   scratch(STEP, RESET),                      var.fixed_stress_buffer,                       "") \
 F("ShearHeatReport",                                 output(STEP, NONE, KEPT),                  var.shear_heating_rate,                        "") \
 /* settings that a restart compares */ \
 F("fluid source positions",                          state(INIT, CHKPT, KEPT),                  !var.fluid_points.element.empty(),             "fluid source input coordinates") \
 F("heat source positions",                           state(INIT, CHKPT, KEPT),                  !var.heat_points.element.empty(),              "heat source input coordinates") \
 F("well positions",                                  state(INIT, CHKPT, KEPT),                  param.bc.num_wells > 0,                        "well screen input coordinates?") \
 F("prescribed slip",                                 state(INIT, CHKPT, KEPT),                  param.source.slip_option,                      "prescribed slip source size?, prescribed slip source?") \
 F("boundary conditions",                             state(INIT, CHKPT, KEPT),                  !param.control.has_PT,                         "boundary condition controls, boundary condition controls version, " \
                                                                                                                                                "boundary condition control count") \
 F("rigid top platen",                                state(INIT, CHKPT, KEPT),                  !param.control.has_PT && param.bc.vbc_z1 == 8, \
                                                                                                                                                "rigid top platen") \
 F("dt options",                                      state(INIT, CHKPT, KEPT),                  ALWAYS,                                        "dt controls, dt controls version") \
 F("material mixture",                                state(INIT, CHKPT, KEPT),                  param.mat.nmat > 1,                            "mixture version") \
 F("dynamic step inputs",                             state(INIT, CHKPT, KEPT),                  !param.control.is_quasi_static && param.control.fixed_dt == 0, "dynamic step inputs") \
 F("hydraulic dt multiplier",                         state(INIT, CHKPT, KEPT),                  param.control.hydraulic_dt_multiplier != 1,    "hydraulic timestep ratio") \
 F("drained wave limit",                              state(INIT, CHKPT, KEPT),                  hydraulic_uses_drained_wave_limit(param),      "drained hydraulic timestep") \
 F("hydraulic step order",                            state(INIT, CHKPT, KEPT),                  hydraulic_strain_form(param),                  "physical hydraulic step") \
 F("transport porosity option",                       state(INIT, CHKPT, KEPT),                  param.control.porosity_evolution_option == 2,  "transport porosity model") \
 F("output intervals",                                state(INIT, CHKPT, KEPT),                  ALWAYS,                                        "output step interval, output time interval") \
 /* the file */ \
 F("frame record",                                    computed(FRAME|MARKER),                    ALWAYS,                                        "frame id, time_yr, dt_sec, walltime_sec") \
 F("groups",                                          computed(FRAME|MARKER),                    ALWAYS,                                        "VTKHDF, Checkpoint, provenance") \
 F("provenance records cfg, defaults and build",      computed(FRAME),                           ALWAYS,                                        "") \
 F("attributes ndims, revision and restart_revision", output(WRITE, NONE, KEPT),                 ALWAYS,                                        "") \
 F("names that a restart reads in older frames",      output(NEVER, NONE, KEPT),                 ALWAYS,                                        "PT output start time, storage porosity, " \
                                                                                                                                                "velocity boundary controls") \
 F("structure of the VTKHDF group",                   output(NEVER, NONE, KEPT),                 ALWAYS,                                        "Points, Connectivity, Offsets, Types, NumberOfPoints, " \
                                                                                                                                                "NumberOfCells, NumberOfConnectivityIds") \
 /* computed for the frame */ \
 F("marker coordinates",                              computed(FRAME|MARKER),                    param.sim.has_marker_output,                   "markerset.coord") \
 F("displacement",                                    computed(FRAME),                           ALWAYS,                                        "displacement") \
 F("plastic strain rate",                             computed(FRAME),                           ALWAYS,                                        "plastic strain-rate") \
 F("density",                                         computed(FRAME),                           ALWAYS,                                        "density") \
 F("dominant material",                               computed(FRAME),                           ALWAYS,                                        "material") \
 F("mesh quality",                                    computed(FRAME),                           ALWAYS,                                        "mesh quality") \
 F("porosity from the pore strain",                   computed(FRAME),                           var.pore_strain || param.mat.permeability_evolution_option, \
                                                                                                                                                "porosity") \
 F("permeability",                                    computed(FRAME),                           var.pore_strain || param.mat.permeability_evolution_option, \
                                                                                                                                                "permeability") \
 F("saturation",                                      computed(FRAME),                           param.control.has_hydraulic_diffusion && (var.mat->has_partial_saturation || var.new_porosity_at_vertex), \
                                                                                                                                                "pore saturation, effective pore saturation, " \
                                                                                                                                                "relative permeability, bulk density") \
 F("fluid mass",                                      computed(FRAME),                           var.fixed_stress_buffer,                       "fluid mass") \
 F("drained moduli",                                  computed(FRAME),                           (var.pore_strain || param.mat.permeability_evolution_option) && (var.new_porosity_at_vertex || var.mat->evolving_frame()), \
                                                                                                                                                "Biot coefficient, drained bulk modulus, drained shear modulus") \
 F("initial position",                                computed(FRAME),                           param.sim.derived_fields & derived_initial_position, \
                                                                                                                                                "horizon, location_x, location_y?") \
 F("invariants",                                      computed(FRAME),                           param.sim.derived_fields & derived_invariants, "strain I, strain II, strain-rate II log10, stress I, stress II, " \
                                                                                                                                                "effective viscosity") \
 F("tensor components",                               computed(FRAME),                           param.sim.derived_fields & derived_tensor_components, \
                                                                                                                                                "strain XX, strain ZZ, strain XZ, strain YY?, strain XY?, " \
                                                                                                                                                "strain YZ?, strain-rate XX, strain-rate ZZ, strain-rate XZ, " \
                                                                                                                                                "strain-rate YY?, strain-rate XY?, strain-rate YZ?, stress XX, " \
                                                                                                                                                "stress ZZ, stress XZ, stress YY?, stress XY?, stress YZ?") \
 F("principal stresses",                              computed(FRAME),                           param.sim.derived_fields & derived_principal_stress, \
                                                                                                                                                "s1, s3") \
 F("conductive heat flux",                            computed(FRAME),                           param.sim.derived_fields & derived_heat_flux,  "heat flux") \
 F("Darcy flux",                                      computed(FRAME),                           param.sim.derived_fields & derived_darcy_flux, "darcy flux") \
 F("reference pressure",                              computed(FRAME),                           param.sim.derived_fields & derived_reference_pressure, \
                                                                                                                                                "reference pressure") \
 F("volume drift",                                    computed(FRAME),                           (param.sim.derived_fields & derived_volume_drift) && var.volume_ref, \
                                                                                                                                                "volume drift, volume drift stress")

// The members of Variables and SurfaceInfo, but for the ones only some builds have.
#define MEMBER_FIELDS(F) \
 MPI_NODE_VECTORS(F) MPI_NODE_ARRAYS(F) MPI_ELEMENT_VECTORS(F) MPI_ELEMENT_ARRAYS(F) \
 MPI_ELEMENT_CORNERS(F) MPI_IMMUTABLE_ELEMENT_TABLES(F) EVERY_RANK_FIELDS(F) \
 RANK_ZERO_FIELDS(F) UNUSED_FIELDS(F)

namespace field_table {

#define FIELD_NAME(name, ...) #name,
constexpr const char* member_names[] = {MEMBER_FIELDS(FIELD_NAME)};
#undef FIELD_NAME
constexpr int member_count = sizeof(member_names) / sizeof(member_names[0]);

// The members that only rank zero has.
#define COUNT_FIELD(...) + 1
constexpr int rank_zero_end = member_count - (0 UNUSED_FIELDS(COUNT_FIELD));
constexpr int rank_zero_begin = rank_zero_end - (0 RANK_ZERO_FIELDS(COUNT_FIELD));
#undef COUNT_FIELD

#define FIELD_KIND(name, kind, ...) kind,
constexpr Kind member_kinds[] = {MEMBER_FIELDS(FIELD_KIND)};
#undef FIELD_KIND

// Whether a name, or the first of a list of names separated by commas, is also the first of list.
constexpr bool is_first(const char* name, const char* list)
{
    while (*name && *name != ',' && *name == *list) { ++name; ++list; }
    return (!*name || *name == ',') && (!*list || *list == ',');
}

// The position in names of the first name of list, or -1.
template <int N>
constexpr int position(const char* const (&names)[N], const char* list)
{
    for (int i = 0; i < N; ++i)
        if (is_first(names[i], list)) return i;
    return -1;
}

// Whether list, names separated by commas, holds name.
constexpr bool holds_name(const char* list, const char* name)
{
    while (*list) {
        if (is_first(name, list)) return true;
        while (*list && *list != ',') ++list;
        while (*list == ',' || *list == ' ') ++list;
    }
    return false;
}

// Whether function computes a derived field, or any of them.
constexpr bool computes(const char* function, const Kind& kind)
{
    return kind.role == DERIVED && holds_name(kind.restart, function);
}
constexpr bool computes_a_field(const char* function)
{
    for (const Kind& kind : member_kinds)
        if (computes(function, kind)) return true;
    return false;
}

// The members that a text such as "coord, volume" names, as positions in member_names.
struct FieldList {
    static constexpr int max_count = 8;   // a longer list does not compile: raise it then
    int count, field[max_count];
    constexpr const int* begin() const { return field; }
    constexpr const int* end() const { return field + count; }
};

constexpr FieldList field_list(const char* names)
{
    FieldList list = {};
    while (*names) {
        list.field[list.count++] = position(member_names, names);
        while (*names && *names != ',') ++names;
        while (*names == ',' || *names == ' ') ++names;
    }
    return list;
}

constexpr bool names_members(const FieldList& list)
{
    for (int i : list)
        if (i < 0) return false;
    return true;
}

// The calls that init(), a step of the isostasy adjustment or of the time loop, a slow step and a
// remesh must make, one row for each, in their order (doc/time-step.md):
//   F(function, cadence, when)
// with the class before the name of a member function. A function that is called at several places in
// this order has a row for each. Not those that only a changed input needs, such as compute_mass(): INPUTS
// shows that they are missing.
// when is an expression of param and var: true if this run makes the call. In a build with
// fieldcheck=1, a call is due from the start of its step, remesh or init() until the function's
// MARK_CALL(), which stops the run if the call of an earlier row is still due: that one is missing or
// comes too late. A frame, and the end of init(), of a step, of an isostasy step or of the remesh, stop the
// run if a call is still due. A row with EVENT has no fixed place: surface_processes() makes
// restore_surface_porosity() due, and MPI ranks call it earlier. A force-balanced stress remap calls
// update_force() many times, so the one for the output after the remesh is not checked there.

#define UPDATE_CALLS(F) \
/* function                   cadence         when */ \
 F(create_boundary_normals,    INIT,           true) \
 F(apply_vbcs,                 INIT,           true) \
 F(initial_temperature,        INIT,           true) \
 F(initial_stress_state,       INIT,           true) \
 F(initial_hydrostatic_state,  INIT,           param.control.has_hydraulic_diffusion) \
 F(initial_weak_zone,          INIT,           true) \
 F(initial_friction_coeff,     INIT,           param.mat.rheol_type & MatProps::rh_rsf) \
 F(initial_state_variable,     INIT,           param.mat.rheol_type & MatProps::rh_rsf) \
 F(update_viscosity,           INIT,           true) \
 F(compute_dt,                 INIT,           true) \
 F(update_temperature,         STEP,           has_temperature_transport(param) && param.control.fluid_mass_option == 0) \
 F(HydraulicStep::begin,       STEP,           var.fixed_stress_buffer || var.recoverable_dilation) \
 F(update_old_mean_stress,     STEP,           param.control.has_hydraulic_diffusion && param.control.fluid_mass_option == 0 && \
                                               hydraulic_mean_stress_source(param)) \
 F(prepare_prescribed_slip,    STEP,           param.source.slip_option != 0) \
 F(run_physical_step_pt,       STEP,           param.control.has_PT) \
 F(update_strain_rate,         STEP|ISOSTASY,  !param.control.has_PT) \
 F(compute_dvoldt,             STEP|ISOSTASY,  !param.control.has_PT) \
 F(compute_edvoldt,            STEP|ISOSTASY,  !param.control.has_PT) \
 F(update_pore_pressure,       STEP,           hydraulic_strain_form(param)) \
 F(update_stress,              STEP|ISOSTASY,  !param.control.has_PT) \
 F(NMD_stress,                 ISOSTASY,       !param.control.has_PT && param.control.is_using_mixed_stress) \
 F(NMD_stress,                 STEP,           !param.control.has_PT && param.control.is_using_mixed_stress && \
                                               param.control.fluid_mass_option == 0) \
 F(update_force,               STEP|ISOSTASY,  !param.control.has_PT && \
                                               (param.control.fluid_mass_option == 0 || param.control.has_moving_mesh)) \
 F(update_velocity,            STEP|ISOSTASY,  !param.control.has_PT && \
                                               (param.control.fluid_mass_option == 0 || param.control.has_moving_mesh)) \
 F(apply_platen_velocity,      STEP|ISOSTASY,  !param.control.has_PT && \
                                               (param.control.fluid_mass_option == 0 || param.control.has_moving_mesh) && param.bc.vbc_z1 == 8) \
 F(accumulate_shear_heat,      STEP,           var.pending_shear_heat) \
 F(update_pore_pressure,       STEP,           param.control.has_hydraulic_diffusion && param.control.fluid_mass_option == 0 && \
                                               !hydraulic_strain_form(param)) \
 F(update_porosity,            STEP,           var.pore_strain && param.control.fluid_mass_option == 0) \
 F(phase_changes,              SLOW,           param.mat.nmat > 1 && param.mat.phase_change_option != 0) \
 F(apply_vbcs,                 STEP,           !param.control.has_PT) \
 F(update_highpass_mean,       STEP,           var.vel_highpass_mean) \
 F(update_coordinate,          STEP|ISOSTASY,  param.control.has_moving_mesh) \
 F(update_element_volumes,     STEP,           has_surface_exchange(param)) \
 F(HydraulicStep::advance,     STEP,           has_surface_exchange(param)) \
 F(surface_processes,          STEP|ISOSTASY,  param.control.has_moving_mesh) \
 F(update_element_volumes,     STEP,           param.control.has_moving_mesh && !has_surface_exchange(param)) \
 F(update_element_volumes,     ISOSTASY,       param.control.has_moving_mesh) \
 F(restore_surface_porosity,   EVENT,          false) \
 F(compute_dt,                 STEP,           chooses_dt_every_step(param) && param.control.fluid_mass_option == 0) \
 F(HydraulicStep::surface_exchange, STEP,      has_surface_exchange(param)) \
 F(HydraulicStep::advance,     STEP,           var.fixed_stress_buffer && !has_surface_exchange(param)) \
 F(NMD_stress,                 STEP,           !param.control.has_PT && param.control.fluid_mass_option == 1 && \
                                               param.control.is_using_mixed_stress) \
 F(update_volume_growth,       STEP,           var.volume_ref && !param.control.has_PT && param.control.fluid_mass_option == 1) \
 F(update_force,               STEP,           !param.control.has_PT && param.control.fluid_mass_option == 1) \
 F(update_velocity,            STEP,           !param.control.has_PT && param.control.fluid_mass_option == 1) \
 F(apply_platen_velocity,      STEP,           !param.control.has_PT && param.control.fluid_mass_option == 1 && param.bc.vbc_z1 == 8) \
 F(apply_vbcs,                 STEP,           !param.control.has_PT && param.control.fluid_mass_option == 1) \
 F(compute_dt,                 STEP,           param.control.fluid_mass_option == 1) \
 F(update_volume_growth,       STEP,           var.volume_ref && (param.mat.rheol_type & MatProps::rh_viscous)) \
 F(relax_volume_drift,         STEP,           var.volume_ref && (param.mat.rheol_type & MatProps::rh_viscous)) \
 F(update_volume_growth,       STEP,           var.volume_ref) \
 F(accumulate_drift_work,      STEP,           var.volume_ref && param.control.has_PT) \
 F(accumulate_drift_work,      SLOW,           var.volume_ref && !param.control.has_PT) \
 F(rotate_stress,              STEP,           param.mat.rheol_type & MatProps::rh_elastic) \
 F(compute_dt,                 SLOW,           !chooses_dt_every_step(param)) \
 F(compute_dt,                 EVENT,          sediment_limits_dt(param)) \
 F(Output::average_fields,     STEP,           param.sim.is_outputting_averaged_fields) \
 F(update_earthquake_tracking, STEP,           var.earthquake) \
 F(update_volume_growth,       REMESH,         param.mesh.force_balanced_stress_remap) \
 F(center_stress_to_ref,       REMESH,         true) \
 F(spr_elem_to_node,           REMESH,         (param.mat.rheol_type & MatProps::rh_viscous) && !param.mesh.force_balanced_stress_remap) \
 F(restore_side_fields,        REMESH,         param.mesh.remeshing_option == 13) \
 F(compute_dt,                 REMESH,         true) \
 F(update_volume_growth,       REMESH,         true) \
 F(update_strain_rate,         REMESH,         writes_after_remesh(param)) \
 F(update_viscosity,           REMESH,         writes_after_remesh(param) && (param.mat.rheol_type & MatProps::rh_viscous)) \
 F(update_force,               REMESH,         writes_after_remesh(param) && !param.mesh.force_balanced_stress_remap)

// The fields that compute_mass() computes.
#define MASS_FIELDS "volume_n, mass, tmass, nodal_pressure_storage, ymass"

// What a field is computed from, one row for each input and condition:
//   F(input, derived fields, when)
// when is an expression of param and var. The functions that compute the derived fields record a
// checksum of the input, and the end of each step, a frame, a restart and a remesh compare it with a new
// one: if the input changed since, whatever changed it, the derived fields are stale.
#define INPUTS(F) \
/* input                    derived              when */ \
 F(coord,                  "volume",            true) \
 F(volume,                 MASS_FIELDS,         true) \
 F(volume,                 "volume_growth_n",   var.volume_ref) \
 F(volume_ref,             "volume_growth_n",   var.volume_ref) \
 F(mat,                    MASS_FIELDS,         true) \
 F(elemmarkers,            "mat, " MASS_FIELDS, !var.material_fractions) \
 F(material_fractions,     "mat, " MASS_FIELDS, var.material_fractions) \
 F(pore_strain,            MASS_FIELDS,         true) \
 F(new_porosity_at_vertex, MASS_FIELDS,         true) \
 F(porosity,               "mass, tmass",       !var.pore_strain) \
 F(temperature,            "tmass",             any_thermal_expansion(param)) \
 F(temperature,            "mass",              any_thermal_expansion(param) && \
                                                (!param.control.is_quasi_static || param.control.use_global_velocity_scaling)) \
 F(ppressure,              "mass",              !param.control.is_quasi_static && any_partial_saturation(param)) \
 F(max_vbc_val,            "mass",              !param.control.use_global_velocity_scaling) \
 F(max_global_vel_mag,     "mass",              param.control.use_global_velocity_scaling)

#define CALL_NAME(name, ...) #name,
constexpr const char* call_names[] = {UPDATE_CALLS(CALL_NAME)};
#undef CALL_NAME
constexpr int call_count = sizeof(call_names) / sizeof(call_names[0]);
constexpr int mark_count = member_count + call_count;   // the calls' marks follow the members'

#define CALL_CADENCE(name, cadence, ...) cadence,
constexpr unsigned call_cadences[] = {UPDATE_CALLS(CALL_CADENCE)};
#undef CALL_CADENCE

// The next name of a list, or its end.
constexpr const char* next_name(const char* name)
{
    while (*name && *name != ',') ++name;
    while (*name == ',' || *name == ' ') ++name;
    return name;
}

// Whether a row says what changes the field in a step, in the order of the calls. A function that computes
// the field, such as compute_mass(), needs no row in UPDATE_CALLS.
constexpr bool names_calls_in_order(const Kind& kind)
{
    if (!(kind.cadence & STEPS) ? *kind.calls : !*kind.calls && kind.role != DERIVED && kind.role != SCRATCH)
        return false;
    int row = -1;
    for (const char* name = kind.calls; *name; name = next_name(name)) {
        int next = row + 1;
        while (next < call_count && !(is_first(call_names[next], name) &&
                                      (call_cadences[next] & (STEP|SLOW|EVENT)))) ++next;
        if (next < call_count) row = next;
        else if (!is_first("main", name) && !(position(call_names, name) < 0 && computes(name, kind))) return false;
    }
    return true;
}

// Whether the calls of a row run in the steps in which the row lets the field change.
constexpr bool cadence_fits_calls(const Kind& kind)
{
    if (kind.cadence & (EVENT|ISOSTASY)) return false;
    if (!*kind.calls) return true;
    bool in_any_step = false;
    for (const char* name = kind.calls; *name; name = next_name(name)) {
        unsigned cadence = position(call_names, name) < 0 ? STEP : NEVER;    // main, or the function of a derived() row
        for (int i = 0; i < call_count; ++i)
            if (is_first(call_names[i], name)) cadence |= call_cadences[i];
        if (cadence & (STEP|EVENT)) in_any_step = true;
        else if (!(kind.cadence & (SLOW|STEP))) return false;
    }
    return in_any_step || !(kind.cadence & STEPS & ~SLOW);
}
#define CHECK_CHANGES(name, kind, ...) \
    static_assert(names_calls_in_order(kind), "the row of " #name " must name what changes the field in a " \
                  "step: functions of UPDATE_CALLS in the order of its rows, or main"); \
    static_assert(cadence_fits_calls(kind), "the row of " #name " lets the field change in steps in which " \
                  "none of its calls runs, or names a call that runs in other steps only");
MEMBER_FIELDS(CHECK_CHANGES)
#undef CHECK_CHANGES

struct InputRow {
    int input;
    FieldList derived;
};
#define INPUT_ROW(input, derived, when) {position(member_names, #input), field_list(derived)},
constexpr InputRow input_rows[] = {INPUTS(INPUT_ROW)};
#undef INPUT_ROW
constexpr int input_count = sizeof(input_rows) / sizeof(input_rows[0]);
#define CHECK_INPUT(input, derived, when) \
    static_assert(names_members(field_list(#input ", " derived)), \
                  "the row of " #input " in INPUTS names a field that is no member in field_table.hpp");
INPUTS(CHECK_INPUT)
#undef CHECK_INPUT

template <int I> struct Member {
    static_assert(I >= 0, "FIELD() names no member in field_table.hpp");
    static constexpr int index = I;
};
template <int I> struct Call {
    static_assert(I >= 0, "CALL() names no function of UPDATE_CALLS in field_table.hpp, or one with several rows");
    static constexpr int index = member_count + I;
};

// The row of a function that has only one, or -1.
constexpr int only_call(const char* name)
{
    const int row = position(call_names, name);
    for (int i = row + 1; i < call_count; ++i)
        if (is_first(call_names[i], name)) return -1;
    return row;
}

// The first row of the function that __FUNCTION__ names, which leaves out the class of a member
// function. -1 if there is none, or if two rows differ only in the class.
constexpr int own_call(const char* function)
{
    int row = -1;
    for (int i = 0; i < call_count; ++i) {
        const char* name = call_names[i];
        for (const char* c = name; *c; ++c)
            if (*c == ':') name = c + 1;
        if (!is_first(function, name)) continue;
        if (row < 0) row = i;
        else if (!is_first(call_names[i], call_names[row])) return -1;
    }
    return row;
}

} // namespace field_table

#define FIELD(name) field_table::Member<field_table::position(field_table::member_names, #name)>::index
#define CALL(name) field_table::Call<field_table::only_call(#name)>::index

// What the check build knows of the present step. A field may change only in the steps, and by the calls,
// of its row.
struct FieldWatch {
    bool in_step = false;               // from the start of a step to a remesh in it or to the next one
    const char *call = nullptr;         // the marked call that runs, not one inside it
    std::vector<char> may_run;          // for the first row of a function in UPDATE_CALLS: in this step

    // The steps, in every step: of the fields that only some steps change.
    std::vector<std::uint64_t> rest;    // the checksum after the last step that could change the field
    std::vector<int> rest_step;         // that step, or -1

    // The calls, only in some steps, as it takes time: a look at every field at the start and the end of
    // each marked call. A change belongs to that call, also if a function inside it makes it, or to the
    // time loop outside the calls.
    bool on = false;
    void (*look)(const Variables&);     // in output.cxx
    std::vector<std::uint64_t> sums;    // of each member, at the last look
};

// A build without fieldcheck=1 has no marks, nor do the compute ranks of an MPI run.
inline bool has_marks(const Variables& var) { return field_table::field_check && var.stale_fields; }

// A derived field is stale from the change of an input until a function of its row computes it again, and
// one that a remesh carries from the start of the remesh to the end of its last transfer. A frame must
// hold no stale field, and a step, a restart or a remesh must leave none.
// Each function of UPDATE_CALLS, and each one that a REBUILT row names, has a MARK_CALL() before an MPI
// dispatch, as only root's Variables keeps the marks. No function names what it writes: the row of each
// field names the calls that change it, and INPUTS shows a change that a derived field misses.
// mark_stale() is for a call that is due, and for a function that leaves another value in a derived field.
inline void mark_stale(const Variables& var, std::initializer_list<int> marks)
{
    if (has_marks(var))
        for (int i : marks) (*var.stale_fields)[i] = 1;
}

// In a remesh, where the last transfer of these fields ends, not where the ones before it do.
inline void mark_carried(const Variables& var, std::initializer_list<int> fields)
{
    if (has_marks(var))
        for (int i : fields) (*var.stale_fields)[i] = 0;
}

namespace field_table {

// The checksum of an input: a sum of the values, each mixed with its place, so that moved or swapped
// values do not cancel. No value waits for the mixing of the one before, which makes it fast.
struct Checksum {
    std::uint64_t sum = 0, place = 0;

    void add(double value)
    {
        std::uint64_t bits;
        std::memcpy(&bits, &value, sizeof(bits));
        constexpr std::uint64_t mixer = 0x9E3779B97F4A7C15u;   // 2^64 / golden ratio: odd, well mixed bits
        bits += place += mixer;
        bits ^= bits >> 32;
        bits *= mixer;
        sum += bits ^ (bits >> 29);
    }
    template <class T> void add(const std::vector<T>& values)
    {
        for (const T& value : values) add(value);
    }
    template <class T, int N> void add(const Array2D<T,N>& values)
    {
        for (std::size_t i = 0; i < std::size_t(values.num_elements()); ++i) add(values.data()[i]);
    }
    void add(const MatProps& mat) { add(mat.element_means()); }
    template <class T> void add(const T *input)
    {
        if (input) add(*input);
    }
};

// The checksum of the input of a row of INPUTS.
inline std::uint64_t input_sum(const Variables& var, int row)
{
    Checksum checksum;
    int i = 0;
#define ADD_INPUT(input, derived, when) if (i++ == row) checksum.add(var.input);
    INPUTS(ADD_INPUT)
#undef ADD_INPUT
    return checksum.sum;
}

// In a distributed run, root does not hold the present fields, but it keeps the markers and the
// material fractions.
inline bool holds_input(const Variables& var, int input)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->distributed())
        return input == FIELD(elemmarkers) || input == FIELD(material_fractions);
#endif
    return true;
}

} // namespace field_table

// function computes the derived fields that name it, from the present inputs. left_out: one that this
// call does not compute, or -1.
inline void mark_computed(const Variables& var, const char* function, int left_out = -1)
{
    using namespace field_table;
    if (!has_marks(var)) return;
    const auto is_computed = [=](int i) { return i != left_out && computes(function, member_kinds[i]); };
    for (int i = 0; i < member_count; ++i)
        if (is_computed(i)) (*var.stale_fields)[i] = 0;
    #pragma acc wait
    for (int row = 0; row < input_count; ++row) {
        const FieldList& derived = input_rows[row].derived;
        if (!holds_input(var, input_rows[row].input) ||
            std::none_of(derived.begin(), derived.end(), is_computed)) continue;
        const std::uint64_t sum = input_sum(var, row);
        for (int k = 0; k < derived.count; ++k)
            if (is_computed(derived.field[k])) (*var.input_sums)[row*FieldList::max_count + k] = sum;
    }
}

// Stops if the call of an earlier row than this one is still due.
inline void check_order(const Variables& var, int row)
{
    using namespace field_table;
    if (call_cadences[row] == EVENT) return;
    for (int i = 0; i < row; ++i)
        if ((*var.stale_fields)[member_count + i] && call_cadences[i] != EVENT)
            die_error(EXIT_INTERNAL_ASSERT, "The run calls ", call_names[row], "() before ", call_names[i],
                      "(), whose row in UPDATE_CALLS comes first, at step ", var.steps,
                      ". See Messages in doc/field-table.md.");
}

// For MARK_CALL(): a function of UPDATE_CALLS is called. row: its first one. The first of its rows that
// is due is this call. A call that no row asks for, such as one of the pseudo-transient solver, can come
// at any place.
inline void mark_call(const Variables& var, int row)
{
    using namespace field_table;
    if (!has_marks(var)) return;
    for (int i = row; i < call_count; ++i) {
        int& due = (*var.stale_fields)[member_count + i];
        if (!due || !is_first(call_names[i], call_names[row])) continue;
        check_order(var, i);
        due = 0;
        break;
    }
}

// A marked call, from its MARK_CALL() to its return.
class MarkedCall {
    const Variables& var_;
    FieldWatch* const watch_;
public:
    // applies: whether this call is the marked one. row: the function's first one in UPDATE_CALLS, or -1.
    MarkedCall(const Variables& var, const char* function, int row, bool computes_fields, bool applies, int left_out)
        : var_(var), watch_(applies && has_marks(var) && !var.field_watch->call ? var.field_watch : nullptr)
    {
        if (!applies) return;
        if (watch_) {
            watch_->look(var);
            watch_->call = row >= 0 ? field_table::call_names[row] : function;
            if (watch_->in_step && row >= 0 && !watch_->may_run[row])
                die_error(EXIT_INTERNAL_ASSERT, "The run calls ", watch_->call, "() in step ", var.steps,
                          ", which is not a step of its rows in UPDATE_CALLS. See Messages in doc/field-table.md.");
        }
        if (row >= 0) mark_call(var, row);
        if (computes_fields) mark_computed(var, function, left_out);
    }
    ~MarkedCall()
    {
        if (!watch_) return;
        watch_->look(var_);
        watch_->call = nullptr;
    }
    MarkedCall(const MarkedCall&) = delete;
    MarkedCall& operator=(const MarkedCall&) = delete;
};

// In the outermost block of a function of UPDATE_CALLS, and of one that a derived() row names, before its
// work. The IF form is for a function that can also work on another array than that of var, and the BUT
// form for one that can leave the derived field FIELD(x) out; -1 for none. __FUNCTION__ goes through
// constexpr variables, as g++ 8 refuses it in a template argument such as that of CALL().
#define MARK_CALL_AS(applies, left_out, var) \
    constexpr int marked_row = field_table::own_call(__FUNCTION__); \
    constexpr bool marked_computes = field_table::computes_a_field(__FUNCTION__); \
    static_assert(marked_row >= 0 || marked_computes, "MARK_CALL() is in a function that no row names"); \
    const MarkedCall marked_call(var, __FUNCTION__, marked_row, marked_computes, applies, left_out)
#define MARK_CALL(var) MARK_CALL_AS(true, -1, var)
#define MARK_CALL_IF(applies, var) MARK_CALL_AS(applies, -1, var)
#define MARK_CALL_BUT(left_out, var) MARK_CALL_AS(true, left_out, var)

// On the mesh of init() or restart(): what is built from the mesh.
inline void mark_mesh_fields_stale(const Variables& var)
{
    using namespace field_table;
    for (int i = 0; i < member_count; ++i)
        if (member_kinds[i].role == DERIVED && member_kinds[i].at_remesh == REBUILT) mark_stale(var, {i});
}

// On the new mesh of remesh(): what it must carry or rebuild.
inline void mark_remesh_fields_stale(const Variables& var)
{
    using namespace field_table;
    mark_mesh_fields_stale(var);
    for (int i = 0; i < member_count; ++i)
        if (is_carried(member_kinds[i].at_remesh)) mark_stale(var, {i});
}

// After a change of the material weights: the material means of the elements, or of the given ones,
// which must be all that changed. Returns whether a weight moved.
inline bool refresh_materials(const Variables& var, const int_vec *elements = nullptr)
{
    MARK_CALL(var);
    const bool changed = var.mat->refresh_elem_cache(elements);
    if (elements && has_marks(var) && var.mat->refresh_elem_cache())
        die_error(EXIT_INTERNAL_ASSERT, "refresh_materials() got a list that lacks an element whose "
                  "materials changed, at step ", var.steps, ". See Messages in doc/field-table.md.");
    return changed;
}

// In init_var().
void create_marks(Variables& var);

// At the start of init() (INIT), of a step (STEP or ISOSTASY) or of remesh() (REMESH): the calls that are
// due. First it ends the step before: the run stops if that step skipped a call, changed a field out of its
// steps or left a derived field out of date. An isostasy step looks for skipped calls itself.
void mark_due(field_table::Cadence cadence, const Param& param, const Variables& var);

// Whether a stale field is the known gap of its row, which only warns, and not a missing update. Give a
// gap that only some options have its condition here: if (field == FIELD(x)) return <those options>;
inline bool is_known_gap(const Param& param, int field)
{
    return field_table::member_kinds[field].at_frame == field_table::GAP;
}

#endif
