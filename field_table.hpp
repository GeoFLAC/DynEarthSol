#ifndef DYNEARTHSOL3D_FIELD_TABLE_HPP
#define DYNEARTHSOL3D_FIELD_TABLE_HPP

#include "parameters.hpp"
#include "matprops.hpp"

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
// or a dataset without a row, and a rebuild function that does not exist.
namespace field_table {

// Whether a run is checked against the table. Without make fieldcheck=1, which CI sets, a restart only
// warns of the known gaps that make the run continue in another way.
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

// When a field can change.
enum Cadence {
    NEVER = 0,
    INIT = 1,       // the start of the run
    REMESH = 2,     // a remesh. A field that also changes in a step says so only if it is KEPT
    CHECK = 4,      // each step with a mesh check, every mesh.quality_check_step_interval steps
    SLOW = 8,       // every slow_updates_interval steps
    STEP = 16,      // any step
    WRITE = 32,     // each step that writes a frame
    NEW_DT = 64,    // each step that chooses a new dt
    SURFACE = 128   // each step of a run with a surface process
};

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

constexpr bool ALWAYS = true;

// How a restart gets the field: one of these, or the function that rebuilds it.
constexpr char READ[] = "read";
constexpr char LOST[] = "not restored";     // known gap: a restart that needs the field warns
constexpr char UNNEEDED[] = "-";

struct Kind {
    Role role;
    unsigned cadence;           // bits of Cadence: when the field can change
    const char *calls;          // the calls of a step that change it, separated by commas in their
                                // order, and main for the time loop outside these calls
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
 F(volume_n,                       derived("compute_mass", STEP, "HydraulicStep::advance, compute_mass", REBUILT), \
                                                                                           ALWAYS,                                "") \
 F(mass,                           derived("compute_mass", STEP, REBUILT).holds(GAP),      ALWAYS,                                "") \
 F(tmass,                          derived("compute_mass", STEP, REBUILT).holds(GAP),      ALWAYS,                                "") \
 F(nodal_pressure_storage,         derived("compute_mass", STEP, "HydraulicStep::begin, compute_mass", REBUILT), \
                                                                                           ALWAYS,                                "") \
 F(ymass,                          derived("compute_mass", STEP, REBUILT),                 ALWAYS,                                "") \
 F(temperature,                    state(STEP, "update_temperature, HydraulicStep::advance", FRAME, LINEAR), \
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
 F(solid_mass,                     state(INIT|REMESH, FRAME, INTEGRAL),                    var.fixed_stress_buffer,               "solid mass") \
 F(solid_capacity,                 state(INIT|REMESH, FRAME, INTEGRAL),                    var.fixed_stress_buffer,               "solid heat capacity") \
 F(fixed_stress_buffer,            state(STEP, "HydraulicStep::advance", FRAME|CHKPT, INTEGRAL), \
                                                                                           var.fixed_stress_buffer,               "hydraulic split buffer, hydraulic content model, " \
                                                                                                                                  "hydraulic coupling version") \
 F(pending_temperature,            state(STEP, "HydraulicStep::advance", FRAME, INTEGRAL), var.fixed_stress_buffer,               "pending temperature increment") \
 F(init_elem_size_n,               state(INIT|REMESH, CHKPT, LINEAR),                      ALWAYS,                                "init_elem_size_n") \
 F(refined_elem_size_n,            state(INIT|REMESH, CHKPT, LINEAR),                      ALWAYS,                                "refined_elem_size_n")

#define MPI_NODE_ARRAYS(F) \
 /* field          kind                               held when  datasets */ \
 F(coord,          state(STEP, "update_coordinate, surface_processes", FRAME, MESHED), \
                                                      ALWAYS,    "coordinate") \
 F(coord0,         state(INIT|REMESH, FRAME, LINEAR), ALWAYS,    "coord0") \
 F(vel,            state(STEP, "run_physical_step_pt, update_velocity, apply_platen_velocity, apply_vbcs, HydraulicStep::advance", FRAME, LINEAR), \
                                                      ALWAYS,    "velocity") \
 F(force,          output(STEP, "run_physical_step_pt, update_force", FRAME, REBUILT), \
                                                      ALWAYS,    "force") \
 F(force_residual, output(STEP, "run_physical_step_pt, update_force", FRAME, RESET), \
                                                      param.control.has_PT && var.PT_force_residual_valid, \
                                                                 "PT residual force")

#define MPI_ELEMENT_VECTORS(F) \
 /* field                            kind                                                                            held when                                   datasets */ \
 F(volume,                           derived("update_volume, update_element_volumes", STEP, "surface_processes, update_element_volumes", REBUILT), \
                                                                                                                     ALWAYS,                                     "") \
 F(volume_old,                       state(STEP, "surface_processes, update_element_volumes", CHKPT, NEAREST),       ALWAYS,                                     "volume_old") \
 F(edvoldt,                          scratch(STEP, RESET),                                                           ALWAYS,                                     "") \
 F(plstrain,                         state(STEP, "run_physical_step_pt, update_stress, surface_processes", FRAME, NEAREST), \
                                                                                                                     ALWAYS,                                     "plastic strain") \
 F(delta_plstrain,                   output(STEP, "run_physical_step_pt, update_stress", CHKPT, NEAREST),            ALWAYS,                                     "plastic strain increment") \
 F(plstrain_remesh,                  state(INIT|REMESH, CHKPT, REBUILT),                                             ALWAYS,                                     "plstrain_remesh") \
 F(stressyy,                         state(STEP, "run_physical_step_pt, update_stress, NMD_stress, surface_processes, HydraulicStep::advance", CHKPT, RECOVERED), \
                                                                                                                     param.mat.is_plane_strain,                  "stressyy") \
 F(dpressure,                        scratch(STEP, RESET),                                                           ALWAYS,                                     "") \
 F(viscosity,                        output(STEP, "run_physical_step_pt, update_stress", FRAME, REBUILT).holds(GAP), ALWAYS,                                     "viscosity") \
 F(old_mean_stress,                  scratch(STEP, RESET),                                                           param.control.has_hydraulic_diffusion,      "") \
 F(radiogenic_source,                state(INIT|REMESH, FRAME, NEAREST),                                             ALWAYS,                                     "radiogenic source") \
 F(dyn_fric_coeff,                   derived("refresh_rsf_friction", STEP, "run_physical_step_pt, update_stress", NEAREST).saved_in(FRAME).holds(GAP), \
                                                                                                                     param.mat.rheol_type & MatProps::rh_rsf,    "dynamic friction coefficient") \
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
 F(new_porosity_at_vertex, state(STEP, "HydraulicStep::advance", CHKPT, INTEGRAL), \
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
 F(motion_dt,                   state(STEP, "main", CHKPT, KEPT),                                          ALWAYS,                                "motion dt, motion dt version") \
 F(max_vbc_val,                 derived("init_var", INIT, KEPT).saved_in(CHKPT),                           ALWAYS,                                "max_vbc_val") \
 F(max_global_vel_mag,          state(NEW_DT, "compute_dt", CHKPT, REBUILT).holds(GAP),                    ALWAYS,                                "max_global_vel_mag") \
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
 F(mat,                         derived("allocate_variables, reallocate_variables, refresh_elem_cache", SLOW|CHECK|SURFACE, REBUILT), \
                                                                                                           ALWAYS,                                "") \
 F(elemmarkers,                 derived("create_elemmarkers", SLOW|CHECK, "phase_changes, surface_processes", REBUILT), \
                                                                                                           ALWAYS,                                "") \
 /* fluid and heat */ \
 F(fluid_points,                state(INIT|REMESH, CHKPT, RELOCATED),                                      !var.fluid_points.element.empty(),     "fluid point count, fluid point elements, fluid point weights") \
 F(heat_points,                 state(INIT|REMESH, CHKPT, RELOCATED),                                      !var.heat_points.element.empty(),      "heat point count, heat point elements, heat point weights") \
 F(fluid_balance,               state(STEP, "update_pore_pressure, HydraulicStep::advance", CHKPT, KEPT),  param.control.has_hydraulic_diffusion, "fluid balance?, fluid mass balance?") \
 F(energy_balance,              state(STEP, "HydraulicStep::advance", CHKPT, KEPT),                        var.energy_balance,                    "sensible energy balance") \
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
 /* scratch */ \
 F(old_temperature,             scratch(STEP, RESET),                                                      var.old_temperature,                   "") \
 F(ntmp,                        scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(etmp,                        scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(etmp_int,                    scratch(STEP, RESET),                                                      ALWAYS,                                "") \
 F(tmp_result,                  scratch(STEP, RESET),                                                      ALWAYS,                                "")

// Rank zero alone: mesh management, markers, surface processes, output and the run's record.
// An MPI build refuses high-pass damping and NPROF.
#define RANK_ZERO_FIELDS(F) \
 /* field                        kind                                                                 held when                         datasets */ \
 /* mesh */ \
 F(nseg,                         state(INIT|REMESH, FRAME, MESHED),                                   ALWAYS,                           "nseg") \
 F(segment,                      state(INIT|REMESH, CHKPT, MESHED),                                   ALWAYS,                           "segment") \
 F(segflag,                      state(INIT|REMESH, CHKPT, MESHED),                                   ALWAYS,                           "segflag") \
 F(ref_pressure_e,               derived("update_ref_pressure_e", WRITE, REBUILT),                    ALWAYS,                           "") \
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
 /* run and output */ \
 F(last_step_dt,                 state(STEP, "main", CHKPT, KEPT),                                    ALWAYS,                           "last step dt") \
 F(initial_equilibrium_done,     state(INIT, CHKPT, KEPT),                                            param.control.has_PT,             "initial equilibrium done") \
 F(checkpoint_stage,             state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "checkpoint stage") \
 F(nremesh_prior,                output(INIT, CHKPT, KEPT),                                           ALWAYS,                           "nremesh") \
 F(reference_frame_time,         state(WRITE, "main", CHKPT, KEPT),                                   ALWAYS,                           "reference_frame_time") \
 F(output_start_time,            state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "output start time") \
 F(output_start_step,            state(INIT, CHKPT, KEPT),                                            ALWAYS,                           "output start step") \
 F(output_next_regular_frame,    state(WRITE, "main", CHKPT, KEPT),                                   ALWAYS,                           "next regular frame") \
 F(output_schedule_restored,     scratch(INIT, KEPT),                                                 ALWAYS,                           "") \
 F(output,                       derived("main", INIT, KEPT),                                         ALWAYS,                           "") \
 F(noutput,                      output(WRITE, "main", NONE, KEPT),                                   ALWAYS,                           "") \
 F(nphasechange,                 output(SLOW, "phase_changes", NONE, KEPT),                           ALWAYS,                           "") \
 F(nsurface,                     output(STEP, "main", NONE, KEPT),                                    ALWAYS,                           "") \
 F(func_time,                    output(STEP, "phase_changes, main", NONE, KEPT),                     ALWAYS,                           "") \
 /* lookup tables */ \
 F(log_table,                    derived("init_var", INIT, KEPT),                                     var.log_table,                    "") \
 F(tan_table,                    derived("init_var", INIT, KEPT),                                     var.tan_table,                    "") \
 F(sin_table,                    derived("init_var", INIT, KEPT),                                     var.sin_table,                    "")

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
 F("gospl_driver",                                    lost(STEP),                                param.control.surface_process_option == 11,    "") \
 F("statics of use_gospl()",                          lost(STEP),                                param.control.surface_process_option == 11,    "") \
 F("EarthquakeState",                                 lost(STEP),                                param.mat.rheol_type & MatProps::rh_rsf,       "") \
 F("rand() of the C library",                         lost(REMESH|CHECK),                        param.markers.replenishment_option == 1 && param.mat.nmat > 1, \
                                                                                                                                                "") \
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
 F("dynamic step inputs",                             state(INIT, CHKPT, KEPT),                  !param.control.is_quasi_static && param.control.fixed_dt == 0, "dynamic step inputs") \
 F("hydraulic dt multiplier",                         state(INIT, CHKPT, KEPT),                  param.control.hydraulic_dt_multiplier > 1,     "hydraulic timestep ratio") \
 F("drained wave limit",                              state(INIT, CHKPT, KEPT),                  hydraulic_uses_drained_wave_limit(param),      "drained hydraulic timestep") \
 F("hydraulic step order",                            state(INIT, CHKPT, KEPT),                  hydraulic_strain_form(param),                  "physical hydraulic step") \
 F("transport porosity option",                       state(INIT, CHKPT, KEPT),                  param.control.porosity_evolution_option == 2,  "transport porosity model") \
 F("output intervals",                                state(INIT, CHKPT, KEPT),                  ALWAYS,                                        "output step interval, output time interval") \
 /* the file */ \
 F("frame record",                                    computed(FRAME|MARKER),                    ALWAYS,                                        "frame id, time_yr, dt_sec, walltime_sec") \
 F("groups",                                          computed(FRAME|MARKER),                    ALWAYS,                                        "VTKHDF, Checkpoint, provenance") \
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
                                                                                                                                                "reference pressure")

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

template <int I> struct Member {
    static_assert(I >= 0, "FIELD() names no member in field_table.hpp");
    static constexpr int index = I;
};

} // namespace field_table

#define FIELD(name) field_table::Member<field_table::position(field_table::member_names, #name)>::index

// Whether this run can have the known gap of a field's row.
inline bool is_known_gap(const Param& param, int field)
{
    if (field_table::member_kinds[field].at_frame != field_table::GAP) return false;
    // On a fixed mesh the masses can keep the density of an earlier temperature or saturation.
    if (field == FIELD(mass) || field == FIELD(tmass))
        return !param.control.has_moving_mesh && !param.control.use_global_velocity_scaling;
    return true;
}

#endif
