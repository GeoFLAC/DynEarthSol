#include <algorithm>
#include <atomic>
#include <csignal>
#include <ctime>
#include <iostream>
#include <limits>
#include <memory>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <numeric>
#include <optional>
#ifdef USEMPI
#include <exception>
#include <new>
#endif


#include "constants.hpp"
#include "parameters.hpp"
#include "ats_output_scheduler.hpp"
#include "bc.hpp"
#include "binaryio.hpp"
#include "earthquake_state.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "gwb.hpp"
#include "hydraulics.hpp"
#include "ic.hpp"
#include "input.hpp"
#include "matprops.hpp"
#include "markerset.hpp"
#include "mesh.hpp"
#include "monitor.hpp"
#include "point_sources.hpp"
#include "mpi_simulation.hpp"
#include "output.hpp"
#include "phasechanges.hpp"
#include "prescribed_slip.hpp"
#include "pseudo_transient.hpp"
#include "remeshing.hpp"
#include "rheology.hpp"
#include "runtime_info.hpp"
#include "utils.hpp"
#include "gospl_driver/gospl-driver.hpp"

void init_var(const Param& param, Variables& var)
{
    var.time = 0;
    var.last_remesh_time = 0;
    var.PT_initial_residual_max = 0;
    var.PT_skip_scale_update = false;
    var.steps = 0;
    var.nremesh = 0;
    var.nremesh_prior = 0;
    var.noutput = 0;
    var.nphasechange = 0;
    var.nsurface = 0;
    var.func_time.output_time = 0;
    var.func_time.remesh_time = 0;
    var.func_time.phase_change_time = 0;
    var.func_time.surface_time = 0;
    var.func_time.start_time = get_nanoseconds();
    create_marks(var);
    var.init_elem_size_n = new double_vec(0);
    var.refined_elem_size_n = new double_vec(0);
    var.reference_frame_time = 0.0;
    var.output_start_time = 0.0;
    var.output_start_step = 0;
    var.output_next_regular_frame = 1;
    var.output_schedule_restored = false;
    var.checkpoint_stage = checkpoint_regular;
    if (param.mat.rheol_type & MatProps::rh_rsf) {
        var.earthquake = new EarthquakeState;
        init_earthquake_state(param, *var.earthquake);
    }
    if (param.control.surface_process_option == 11) var.gospl_coupling = new GoSPLCoupling;
    // compute_dt() leaves global_dt_min with fixed_dt. Initialize both explicitly
    // for heap-backed GPU state as well as static CPU state.
    var.max_global_vel_mag = 0.0;
    var.global_dt_min = 0.0;

    for (int i=0;i<nbdrytypes;++i)
        var.bfacets[i] = new int_pair_vec;
    for (int i=0;i<nbdrytypes;++i)
        var.bnodes[i] = new int_vec;
    var.bnormals = new array_t(nbdrytypes);

    if (param.control.characteristic_speed == 0)
        var.max_vbc_val = find_max_vbc(param.bc);
        // todo max_vbc_val change with boundary period.
    else
        var.max_vbc_val = param.control.characteristic_speed;

    // XXX: Hard coded boundary flag. If the order of ibound?? is changed
    //      in the future, the following lines have to be updated as well.
    var.vbc_vertical_div_x0[0] = 0.;
    var.vbc_vertical_div_x0[1] = param.bc.vbc_val_division_x0_min;
    var.vbc_vertical_div_x0[2] = param.bc.vbc_val_division_x0_max;
    var.vbc_vertical_div_x0[3] = 1.;
    var.vbc_vertical_div_x1[0] = 0.;
    var.vbc_vertical_div_x1[1] = param.bc.vbc_val_division_x1_min;
    var.vbc_vertical_div_x1[2] = param.bc.vbc_val_division_x1_max;
    var.vbc_vertical_div_x1[3] = 1.;

    var.vbc_vertical_ratio_x0[0] = param.bc.vbc_val_x0_ratio0;
    var.vbc_vertical_ratio_x0[1] = param.bc.vbc_val_x0_ratio1;
    var.vbc_vertical_ratio_x0[2] = param.bc.vbc_val_x0_ratio2;
    var.vbc_vertical_ratio_x0[3] = param.bc.vbc_val_x0_ratio3;
    var.vbc_vertical_ratio_x1[0] = param.bc.vbc_val_x1_ratio0;
    var.vbc_vertical_ratio_x1[1] = param.bc.vbc_val_x1_ratio1;
    var.vbc_vertical_ratio_x1[2] = param.bc.vbc_val_x1_ratio2;
    var.vbc_vertical_ratio_x1[3] = param.bc.vbc_val_x1_ratio3;

    // for regular mesh
    var.nx = std::round(param.mesh.xlength/param.mesh.resolution) + 1;
    var.nz = std::round(param.mesh.zlength/param.mesh.resolution) + 1;
    var.ncell = (var.nx-1) * (var.nz-1);
    var.nnode = var.nx * var.nz;
    var.nelem = 2 * var.ncell;
    var.nseg = 2 * (var.nx + var.nz - 2);
#ifdef THREED
    var.ny = std::round(param.mesh.ylength/param.mesh.resolution) + 1;
    var.ncell *= (var.ny-1);
    var.nnode *= var.ny;
    var.nelem = 5 * var.ncell;
    var.nseg = 4 * ( (var.nx-1) * (var.ny-1) + \
                     (var.ny-1) * (var.nz-1) + \
                     (var.nz-1) * (var.nx-1) );
#endif

#ifdef NPROF
    var.log_table = new double_vec(LOG_TABLE_SIZE);
    for (int i=0; i<LOG_TABLE_SIZE; ++i)
        (*var.log_table)[i] = std::log(LOG_XDELTA * i + LOG_XMIN);

    var.tan_table = new double_vec(TAN_TABLE_SIZE);
    for (int i=0; i<TAN_TABLE_SIZE; ++i)
        (*var.tan_table)[i] = std::tan(TAN_XDELTA * i + TAN_XMIN);

    var.sin_table = new double_vec(SIN_TABLE_SIZE);
    for (int i=0; i<SIN_TABLE_SIZE; ++i)
        (*var.sin_table)[i] = std::sin(SIN_XDELTA * i + SIN_XMIN);
#endif
}


// Deposition can create a second material before the first remesh or marker update.
// Bind its continuous fractions when MatProps is constructed, also on a staged restart.
static void initialize_surface_fractions(const Param &param, Variables &var)
{
    if (!var.material_fractions && param.mat.nmat > 1 && param.control.has_hydraulic_diffusion &&
        has_surface_exchange(param)) {
        var.material_fractions = new double_vec2D;
        seed_material_fractions(param,var,*var.material_fractions);
    }
}

void init(const Param& param, Variables& var)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    std::cout << "Initializing mesh and field data...\n";

    gwb_build(param);   // ic options 936 query the world from meshing on
    create_new_mesh(param, var);
    mark_mesh_fields_stale(var);
    mark_due(field_table::INIT, param, var);
    create_boundary_flags(var);
    create_boundary_nodes(var);
    validate_stress_remap_boundaries(param, var);
    create_boundary_facets(var);
    create_support(var);
    // create_neighbor(var);
    create_elemmarkers(param, var);
    create_markers(param, var);
    initialize_surface_fractions(param,var);

    allocate_variables(param, var);

    create_top_elems(var);
    create_boundary_elems(param, var);
    create_surface_info(param,var,var.surfinfo);
    check_allocated(param, var);

    for(int i=0; i<var.nnode; i++)
        for(int d=0; d<NDIMS; d++)
            (*var.coord0)[i][d] = (*var.coord)[i][d];

    update_volume(var);

    #pragma acc wait

    *var.volume_old = *var.volume;
    // Must precede apply_vbcs: it is the only writer of edge_vec/edge_slot, which
    // apply_vbcs reads for any node on two boundaries at once.
    create_boundary_normals(param, var, *var.bnormals, var.edge_vec, var.edge_slot);
    apply_vbcs(param, var, *var.vel); // Global-velocity scaling needs boundary conditions before compute_mass.
    // temperature should be init'd before stress and strain
    initial_temperature(param, var, *var.temperature, *var.radiogenic_source, var.bottom_temperature, *var.markersets[0], *var.elemmarkers, *var.markers_in_elem);
    // initial_temperature() can turn deep markers into the asthenosphere. The pore fraction
    // and the boundary temperatures follow the final materials.
    if (var.material_fractions) seed_material_fractions(param,var,*var.material_fractions);
    if (refresh_materials(var)) initialize_porosity(param, var);
    validate_temperature_bcs(param, var, var.temperature);
    if (var.old_temperature) *var.old_temperature = *var.temperature;
    if (var.structural_porosity)
        for (int e = 0; e < var.nelem; ++e) (*var.structural_porosity)[e] = var.mat->phi0(e);
    validate_hydraulic_boundaries(param, var);
    {
        SurfaceReference surface;
        surface.build(param, var);
        update_ref_pressure_e(param, var, surface, *var.ref_pressure_e);
        // A free-normal side wall is supported by the reference the interior starts on, kept
        // under gravity whether or not a wall is free, as a restart may free one.
        if (param.control.gravity != 0)
            var.side_reference = new SurfaceReference(std::move(surface));
    }
    initial_stress_state(param, var, *var.stress, *var.stressyy, *var.old_mean_stress, *var.strain, var.compensation_pressure);
    // initial_stress_state_1d_load(param, var, *var.stress, *var.stressyy, *var.old_mean_stress, *var.strain, var.compensation_pressure);
    if (param.control.has_hydraulic_diffusion) {
        initial_hydrostatic_state(param, var, *var.ppressure, *var.pending_pressure_drop);
        if (param.mat.rheol_type == MatProps::rh_viscous) {
            // The viscous law reconstructs total mean stress as K*eps_v - alpha*p.
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
            for (int e = 0; e < var.nelem; ++e) {
                if (!hydraulic_element(*var.mat, e)) continue;
                const auto pressure = element_pressure<false>(var, e, *var.ppressure,
                                                              *var.pending_pressure_drop, false, true);
                const double effective = (*var.old_mean_stress)[e] + var.mat->alpha_biot(e)*pressure.equivalent;
                const double normal_strain = effective / var.mat->bulkm(e) / NDIMS;
                for (int d = 0; d < NDIMS; ++d) (*var.strain)[e][d] = normal_strain;
            }
        }
    }
    if (var.matrix_pressure)
        for (int e = 0; e < var.nelem; ++e) {
            double p = 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                p += (*var.ppressure)[(*var.connectivity)[e][j]] / NODES_PER_ELEM;
            (*var.matrix_pressure)[e] = p;
        }

    initial_weak_zone(param, var, *var.plstrain);
    *var.plstrain_remesh = *var.plstrain;   // a prescribed weak zone is not R2 growth
    if (param.mat.rheol_type & MatProps::rh_rsf) {
        initial_friction_coeff(param, var, *var.dyn_fric_coeff);
        initial_state_variable(param, var, *var.state_variable);
    }
    gwb_release();   // the initial fields are set: nothing queries the world after this

    update_viscosity(var, *var.viscosity);

    initialize_fluid_content(param,var);
    place_sources(param, var);
    // Mass assembly uses the initialized density and the velocity scale from compute_dt.
    var.dt = compute_dt(param, var);
    var.last_step_dt = var.dt;
    compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass, *var.nodal_pressure_storage, *var.ymass, *var.tmp_result);

    // After compute_mass: it fills var.volume_n, which this divides by.
    initialize_elem_size_n(var, *var.init_elem_size_n);
    // No refinement reached yet; the wait covers initialize_elem_size_n's async node kernel.
    #pragma acc wait
    *var.refined_elem_size_n = *var.init_elem_size_n;

    check_calls(var, "init() skipped ");
    report_mesh_info(var, "initial");

}


// Points fixed in the material, as Output::write_checkpoint stores them under "<prefix> point
// ...". Returns the saved count, 0 without one, and reads the points only when it is `expected`.
static int read_material_points(HDF5Input &bin, const std::string &prefix, int expected,
                                int_vec &elements, double_vec &weights,
                                double_vec *positions = nullptr)
{
    int count = 0;
    const bool has_count = bin.has_array((prefix + " point count").c_str());
    if (has_count)
        bin.read_scalar(count, prefix + " point count");
    const int fields = has_count + bin.has_array((prefix + " point elements").c_str()) +
        bin.has_array((prefix + " point weights").c_str()) +
        (positions && bin.has_array((prefix + " point positions").c_str()));
    if (fields != 0 && fields != (positions ? 4 : 3))
        die_error(EXIT_IO_RESTART, "Incomplete ", prefix, " checkpoint state.");
    if (count <= 0 || count != expected) {
        for (const char *part : {" point elements", " point weights", " point positions"})
            bin.mark_read(prefix + part);
        return count;
    }
    if (positions) {
        positions->resize(std::size_t(count)*NDIMS);
        bin.read_array(*positions, (prefix + " point positions").c_str());
    }
    elements.resize(count);
    weights.resize(std::size_t(count)*NODES_PER_ELEM);
    bin.read_array(elements, (prefix + " point elements").c_str());
    bin.read_array(weights, (prefix + " point weights").c_str());
    return count;
}

// A checkpoint array that the restart cannot do without: stops with `missing` if the
// checkpoint lacks it, and with `invalid` if an entry fails valid(value, index).
template <class Input, class Valid>
static void read_required(Input &bin, double_vec &a, const char *name, const char *missing,
                          const char *invalid, Valid valid)
{
    if (!bin.has_array(name)) die(EXIT_IO_RESTART, missing);
    bin.read_array(a, name);
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!valid(a[i], int(i))) die(EXIT_IO_RESTART, invalid);
}

static void check_source_coordinates(HDF5Input &bin, const char *key, const double_vec &input,
                                     const char *what)
{
    const std::size_t rows = bin.rows(key);
    if (rows == 0)
        die_error(EXIT_IO_RESTART, "The checkpoint lacks ", what, " input coordinates required for restart.");
    if (rows == input.size()) {
        double_vec saved(rows);
        bin.read_array(saved, key);
        if (saved == input) return;
    }
    die_error(EXIT_IO_RESTART, "Restart requires the saved ", what, " input coordinates in the same order.");
}

static void restore_sources(const Param &param, Variables &var, HDF5Input &bin)
{
    const SourcePositions input = configured_source_positions(param);
    const auto points = [&](const char *name, const char *key, const char *what, const double_vec &coordinates,
                            const Injection &injection, PointSourceOwners &owners, bool porous_only) {
        const int count = injection.enabled ?
            read_material_points(bin, name, injection.num_points, owners.element, owners.weight) : 0;
        if (count < 0) die_error(EXIT_IO_RESTART, "Invalid ", name, " point count in the checkpoint.");
        if (count == 0) {
            place_point_sources(injection, var, owners, nullptr, porous_only);
            return;
        }
        check_source_coordinates(bin, key, coordinates, what);
        if (count != injection.num_points)
            die_error(EXIT_IO_RESTART, "Inconsistent ", name, " point count in the checkpoint.");
        for (int p = 0; p < injection.num_points; ++p)
            if (owners.element[p] < 0 || owners.element[p] >= var.nelem)
                die(EXIT_IO_RESTART, "Invalid point-source element in the checkpoint.");
        for (double w : owners.weight)
            if (!std::isfinite(w)) die(EXIT_IO_RESTART, "Invalid point-source weight in the checkpoint.");
        if (porous_only)
            for (int e : owners.element)
                if (!hydraulic_element(*var.mat, e))
                    die(EXIT_IO_RESTART, "A checkpoint fluid point source lies outside porous elements.");
    };
    points("fluid", "fluid source input coordinates", "point-source", input.fluid,
           param.fluid_point_sources, var.fluid_points, true);
    points("heat", "heat source input coordinates", "heat point-source", input.heat,
           param.heat_point_sources, var.heat_points, false);

    const BC &bc = param.bc;
    int count = 0;
    if (param.control.has_hydraulic_diffusion && bc.num_wells > 0 && bin.has_array("well piece count"))
        bin.read_scalar(count, "well piece count");
    if (count < 0) die(EXIT_IO_RESTART, "Invalid well piece count in the checkpoint.");
    WellPieces &pieces = var.well_pieces;
    if (count > 0) {
        check_source_coordinates(bin, "well screen input coordinates", input.wells, "well-screen");
        pieces.well.resize(count);
        pieces.element.resize(count);
        pieces.length.resize(count);
        for (double_vec *v : {&pieces.start, &pieces.end, &pieces.mean})
            v->resize(std::size_t(count)*NODES_PER_ELEM);
        bin.read_array(pieces.well, "well piece wells");
        bin.read_array(pieces.element, "well piece elements");
        bin.read_array(pieces.start, "well piece starts");
        bin.read_array(pieces.end, "well piece ends");
        bin.read_array(pieces.mean, "well piece means");
        bin.read_array(pieces.length, "well piece lengths");
        double_vec length(bc.num_wells, 0.0);
        for (int k = 0; k < count; ++k) {
            if (pieces.element[k] < 0 || pieces.element[k] >= var.nelem ||
                pieces.well[k] < 0 || pieces.well[k] >= bc.num_wells ||
                !(pieces.length[k] > 0 && std::isfinite(pieces.length[k])))
                die(EXIT_IO_RESTART, "Invalid well piece in the checkpoint.");
            if (!hydraulic_element(*var.mat, pieces.element[k]))
                die(EXIT_IO_RESTART, "A checkpoint well screen lies outside porous elements.");
            length[pieces.well[k]] += pieces.length[k];
        }
        for (int w = 0; w < bc.num_wells; ++w) {
            const double screen = bc.well_z_top[w] - bc.well_z_bottom[w];
            if (std::fabs(length[w] - screen) > 1e-9 * screen)
                die(EXIT_IO_RESTART, "Invalid total well-screen length in the checkpoint.");
        }
    } else place_well_screens(param, var);
    assemble_well_source(param, var);
}

// Revision 1 lacks the side wall support reference, which only a side wall with a free normal reads,
// under gravity: restart() then builds it below the frame's surface.
static const char *no_free_normal_side_wall(const Param &param)
{
    if (param.control.gravity == 0) return nullptr;
    for (int i=0; i<nbdrytypes; ++i)
        if (i != iboundz0 && i != iboundz1 && param.bc.side[i].support)
            return "a side wall has a free normal";
    return nullptr;
}

static const char *no_rate_state_friction(const Param &param)
{
    return param.mat.rheol_type & MatProps::rh_rsf ? "the rheology has rate-and-state friction" : nullptr;
}

// What the frames of the earlier restart revisions from 1 on lack: the last revision without the
// record, and why the run's keys need it (nullptr if they do not). A restart reads a frame whose
// records it does not need. Others need utils/convert_checkpoint.py. Not listed: the mixture version of
// revision 3, without which restart() recovers the pore state itself, GoSPL's coupling, on which
// read_gospl_coupling() decides, and the texts of /provenance, which get_input_parameters() reads
// from RECORDS_RESTART_REVISION on.
struct MissingRecord {
    int last_revision;
    const char *(*refusal)(const Param &param);
};
static const MissingRecord missing_records[] = {
    {1, no_free_normal_side_wall},
    {3, no_rate_state_friction},
};

// Dies unless a restart of this run reads the file path, of restart revision rev.
static void check_restart_revision(const Param &param, const std::string &path, int rev)
{
    if (rev == RESTART_REVISION) return;
    if (rev >= 1 && rev < RESTART_REVISION) {
        for (const MissingRecord &record : missing_records) {
            if (rev > record.last_revision) continue;
            if (const char *why = record.refusal(param))
                die_error(EXIT_IO_RESTART, path, " is of restart revision ", rev, ", and ", why,
                          ". Convert it with utils/convert_checkpoint.py.");
        }
        return;
    }
    die_error(EXIT_IO_RESTART, "mismatching revision in HDF5 file ", path, "\n  Expect: ", FILE_REVISION,
              ".", RESTART_REVISION, "  Got: ", FILE_REVISION, ".", rev,
              "\n  utils/convert_checkpoint.py converts the checkpoint of an earlier revision.");
}

// Whether the frame holds these records, which one run writes together. Dies if it holds only some.
static bool has_records(const HDF5Input &bin, std::initializer_list<const char*> names)
{
    const auto held = [&](const char *name) { return bin.has_array(name); };
    if (std::none_of(names.begin(), names.end(), held)) return false;
    const auto lacking = std::find_if_not(names.begin(), names.end(), held);
    if (lacking != names.end()) die_error(EXIT_IO_RESTART, "The checkpoint lacks '", *lacking, "'.");
    return true;
}

// Reads the array name, which can be empty, with the length that the frame has.
static void read_whole_array(HDF5Input &bin, double_vec &values, const char *name)
{
    values.resize(bin.rows(name));
    if (values.empty()) bin.mark_read(name);
    else bin.read_array(values, name);
}

// GoSPL itself starts again at a restart, so once it has coupled the run would go on in another way.
static void read_gospl_coupling(const Param &param, HDF5Input &bin, int steps, GoSPLCoupling &coupling)
{
    // A frame of a run without GoSPL or of an earlier revision has no record.
    const bool has_record = has_records(bin, {"gospl coupling steps", "gospl coupling years",
                                              "gospl coupling remeshes", "gospl coupling surface"});
    if (has_record) {
        bin.read_scalar(coupling.steps, "gospl coupling steps");
        bin.read_scalar(coupling.years, "gospl coupling years");
        bin.read_scalar(coupling.remeshes, "gospl coupling remeshes");
        read_whole_array(bin, coupling.surface, "gospl coupling surface");
    }
    if (has_record ? coupling.surface.empty() : steps == 0) return;
    if (!param.control.gospl_allow_inexact_restart)
        die_error(EXIT_IO_RESTART, has_record ? "GoSPL coupled before this frame"
                                              : "The frame does not say whether GoSPL coupled before it",
                  ". After a restart GoSPL starts again: its sediment is lost, its time is time.start, and its "
                  "surface is that of DES. To restart anyway, or to start GoSPL at this frame, set "
                  "control.gospl_allow_inexact_restart = yes.");
    // check_restart() warns of a frame with the record.
    if (!has_record)
        std::cerr << "Warning: the frame does not say whether GoSPL coupled before it: GoSPL and its first "
                     "interval start at this step.\n";
}

static void read_earthquake_state(const Param &param, HDF5Input &bin, EarthquakeState &state)
{
    int in_progress = 0;
    bin.read_scalar(in_progress, "earthquake in progress");
    state.in_earthquake_mode = in_progress != 0;
    bin.read_scalar(state.last_output_step, "earthquake last output step");
    // One value per material of the frame's run; a new material has none yet. A frame converted from an
    // earlier revision has no value at all, and is outside an earthquake.
    double_vec &moment = state.cumulative_moment_by_mat;
    read_whole_array(bin, moment, "earthquake moment");
    if (state.in_earthquake_mode && moment.empty())
        die_error(EXIT_IO_RESTART, "The checkpoint has an earthquake in progress, but its 'earthquake moment' is empty.");
    moment.resize(param.mat.nmat, 0.);
}

static void read_pending_shear_heat(HDF5Input &bin, Variables &var)
{
    const int shear_heat_field_count = int(bin.has_array("shear heat version")) +
                                       int(bin.has_array("pending shear heat")) +
                                       int(bin.has_array("shear heating"));
    if (shear_heat_field_count == 0) return;
    if (shear_heat_field_count != 3)
        die(EXIT_IO_RESTART, "Incomplete shear-heat checkpoint.");

    int shear_heat_format = 0;
    bin.read_scalar(shear_heat_format, "shear heat version");
    if (shear_heat_format != 1) die(EXIT_IO_RESTART, "Unsupported shear-heat checkpoint version.");
    double_vec pending(var.nelem), power(var.nelem);
    bin.read_array(pending, "pending shear heat");
    bin.read_array(power, "shear heating");
    for (int e = 0; e < var.nelem; ++e) {
        if (!(std::isfinite(pending[e]) && pending[e] >= 0 &&
              std::isfinite(power[e]) && power[e] >= 0))
            die(EXIT_IO_RESTART, "Invalid shear-heat checkpoint energy or power.");
        if (!var.pending_shear_heat && pending[e] != 0)
            die(EXIT_IO_RESTART, "Cannot disable shear heating with undeposited checkpoint energy.");
    }
    if (var.pending_shear_heat) {
        *var.pending_shear_heat = pending;
        *var.shear_heating_rate = power;
    }
}

static bool finite_pore_value(double value, int)
{
    return std::isfinite(value);
}

static void read_transport_state(const Param &param, HDF5Input &bin, Variables &var)
{
    if (var.fixed_stress_buffer) {
        if (!(bin.has_array("hydraulic coupling version") &&
              bin.has_array("hydraulic pressure consumed")))
            die(EXIT_IO_RESTART,"Finite-density checkpoint lacks pressure ownership.");
        int version = 0, consumed = 0;
        bin.read_scalar(version,"hydraulic coupling version");
        bin.read_scalar(consumed,"hydraulic pressure consumed");
        if (version != 2 || (consumed != 0 && consumed != 1) ||
            (param.control.has_PT && consumed && param.mat.frames.empty()))
            die(EXIT_IO_RESTART,"Incompatible finite-density pressure ownership.");
        var.fluid_pressure_consumed = consumed;
        if (!(bin.has_array("fluid reference temperature") &&
              bin.has_array("hydraulic reference law")))
            die(EXIT_IO_RESTART,"Finite-density checkpoint lacks its reference law.");
        bin.read_scalar(var.fluid_reference_temperature,"fluid reference temperature");
        const auto reference = hydraulic_reference(param);
        const char *mismatch = "Finite-density restart requires its saved EOS, porosity law and geometry ownership.";
        if (bin.rows("hydraulic reference law") != reference.size())
            die(EXIT_IO_RESTART, mismatch);
        double_vec saved(reference.size());
        bin.read_array(saved, "hydraulic reference law");
        if (saved != reference || !std::isfinite(var.fluid_reference_temperature))
            die(EXIT_IO_RESTART, mismatch);
        const char *incomplete = "Incomplete finite-density content checkpoint.";
        const char *invalid = "Invalid finite-density content checkpoint.";
        read_required(bin, *var.fixed_stress_buffer, "hydraulic split buffer", incomplete, invalid, finite_pore_value);
        read_required(bin, *var.solid_mass, "solid mass", incomplete, invalid,
                      [](double mass, int) { return mass > 0 && std::isfinite(mass); });
        read_required(bin, *var.solid_capacity, "solid heat capacity", incomplete, invalid,
                      [](double capacity, int) { return capacity >= 0 && std::isfinite(capacity); });
        read_required(bin, *var.pending_temperature, "pending temperature increment",
                      incomplete, invalid, finite_pore_value);
        if (bin.has_array("fluid mass balance"))
            bin.read_array(*var.fluid_balance,"fluid mass balance");
        if (var.energy_balance && bin.has_array("sensible energy balance"))
            bin.read_array(*var.energy_balance,"sensible energy balance");
        if (var.energy_balance && bin.has_array("fixed-stress energy balance"))
            bin.read_array(var.split_energy_balance,"fixed-stress energy balance");
    } else if (bin.has_array("fluid balance"))
        bin.read_array(*var.fluid_balance, "fluid balance");
}

static void read_pore_strain(HDF5Input &bin, Variables &var)
{
    int version = 0;
    if (bin.has_array("pore closure version")) {
        bin.read_scalar(version,"pore closure version");
        if (version != 1 && version != 2)
            die(EXIT_IO_RESTART,"Unsupported pore closure version.");
    }
    read_required(bin, *var.pore_strain, "pore strain",
                  "Evolving porosity requires pore strain in the checkpoint.",
                  "Invalid porosity checkpoint state.", [&var,version](double strain, int e) {
                      // Preserve the actual pore volume of a checkpoint
                      // written with the unbounded Biot strain coordinate.
                      if (version < 2 && var.mat->mixed_isotropic(e)) {
                          strain = var.mat->legacy_pore_coordinate(e, strain, version == 1);
                          (*var.pore_strain)[e] = strain;
                      } else if (version == 0 && strain < 0) {
                          const double ref = var.mat->phi0(e), a = var.mat->existing_biot(e);
                          if (ref > 0 && a > ref) {
                              const double old = biot_porosity(ref,a,strain);
                              if (!(old > 0)) return false;
                              if (old < pore_transition(ref,a))
                                  (*var.pore_strain)[e] = biot_pore_strain(ref,a,old);
                          }
                      }
                      const double phi = var.mat->phi(e);
                      return std::isfinite(strain) &&
                          ((phi == 0 && var.mat->phi0(e) == 0) ||
                           (phi > 0 && phi < 1 && phi <= var.mat->alpha_biot(e)));
                  });
}

static void read_pore_history(const Param &param, HDF5Input &bin, Variables &var, bool saved_structure)
{
    const bool plastic_transport = param.control.porosity_evolution_option == 2;
    bin.mark_read("transport porosity model");
    if (plastic_transport != bin.has_array("transport porosity model"))
        die(EXIT_IO_RESTART,"Incompatible transport porosity model.");
    if (plastic_transport || saved_structure) {
        // A separate storage field identifies frames with plastic history in "porosity".
        const char *structural_porosity_field = plastic_transport && bin.has_array("storage porosity") ?
            "porosity" : "structural porosity";
        read_required(bin,*var.structural_porosity,structural_porosity_field,
                      "Missing plastic porosity.", "Invalid plastic porosity.",
                      [](double x,int) { return x >= 0 && x < 1; });
    }
    if (var.new_porosity_at_vertex) {
        read_required(bin,*var.new_porosity_at_vertex,"created pore volume fractions","Missing created pore volumes.",
                      "Invalid created pore volumes.",[&var](double x,int i) {
                          const double w = var.mat->pore_frame(i/NODES_PER_ELEM).weight;
                          return x == 0 || (x > 0 && x < w);
                      });
        read_required(bin,*var.water_saturation_in_new_pores,"created pore saturation","Missing created pore filling.",
                      "Invalid created pore filling.",[](double x,int) { return x >= 0 && x <= 1; });
    }
    if (var.pore_strain) read_pore_strain(bin, var);
    if (var.structural_porosity && !plastic_transport && !saved_structure) {
        std::cerr << "Warning: no saved structural porosity. Initializing it from storage porosity.\n";
        for (int e = 0; e < var.nelem; ++e)
            (*var.structural_porosity)[e] = var.mat->phi(e);
    }
    if (var.recoverable_dilation) {
        const char *missing = "Pore recovery requires saved recoverable dilation; its plastic history cannot be reconstructed.";
        read_required(bin, *var.recoverable_dilation, "pore dilation", missing,
                      "Invalid recoverable pore dilation checkpoint.",
                      [](double value, int) { return value >= 0 && std::isfinite(value); });
        read_required(bin, *var.plastic_volume_strain_increment, "plastic volume increment", missing,
                      "Invalid plastic pore volume checkpoint.", finite_pore_value);
    }
}

static bool check_hydraulic_order(const Param &param, HDF5Input &bin, Variables &var)
{
    bool hydraulic_order_changed = false;
    if (param.control.has_hydraulic_diffusion) {
        const bool saved_strain_form = bin.has_array("physical hydraulic step");
        if (saved_strain_form) {
            int marker = 0;
            bin.read_scalar(marker, "physical hydraulic step");
            if (marker != 1) die(EXIT_IO_RESTART, "Invalid hydraulic step ordering in checkpoint.");
        }
        const bool initial = var.steps == 0 && std::all_of(var.pending_pressure_drop->begin(),
            var.pending_pressure_drop->end(), [](double dp) { return dp == 0; });
        hydraulic_order_changed = saved_strain_form != hydraulic_strain_form(param);
        if (hydraulic_order_changed && !initial)
            die(EXIT_IO_RESTART, "Hydraulic step ordering differs from this checkpoint; use its matching solver/formulation.");
    }
    return hydraulic_order_changed;
}


void restart(const Param& param, Variables& var, MonitorCheckpoint& monitor)
{
    std::cout << "Initializing mesh and field data from a checkpoint frame...\n";

    const std::string filename_save = frame_filename(param.sim.restarting_from_modelname, "save",
                                                     param.sim.restarting_from_frame);
    HDF5Input bin(filename_save.c_str());
    check_restart_revision(param, filename_save, bin.restart_revision());
    std::cout << "  Reading " << filename_save << "...\n";

    // The step and the mesh sizes come from the frame, which holds them as every frame of
    // this layout and every frame that utils/convert_checkpoint.py writes do. .info is not read.
    for (const char *name : {"steps", "nnode", "nelem", "nseg"})
        if (!bin.has_array(name))
            die_error(EXIT_IO_RESTART, filename_save, " holds no \"", name, "\".");
    bin.read_scalar(var.steps, "steps");
    bin.read_scalar(var.nnode, "nnode");
    bin.read_scalar(var.nelem, "nelem");
    bin.read_scalar(var.nseg, "nseg");

    // The frame written at a fatal error holds no segments.
    if (!bin.has_array("segment")) {
        die_error(EXIT_IO_RESTART, filename_save, " holds no checkpoint data, so the run cannot "
                  "restart from it. Every frame holds it except the frame written at a fatal "
                  "error.");
    }

    int content_model = 0;
    if (bin.has_array("hydraulic content model"))
        bin.read_scalar(content_model,"hydraulic content model");
    if (content_model != param.control.fluid_mass_option)
        die(EXIT_IO_RESTART,"Hydraulic content model differs from its checkpoint; numerical and material histories are not interchangeable.");

    //
    // Following the same procedure in init()
    //

    // Reading mesh, replacing create_new_mesh()
    {
        var.coord = new array_t(var.nnode);
        bin.read_array(*var.coord, "coordinate");
        var.connectivity = new conn_t(var.nelem);
        bin.read_array(*var.connectivity, "connectivity");

        var.segment = new segment_t(var.nseg);
        bin.read_array(*var.segment, "segment");
        var.segflag = new segflag_t(var.nseg);
        bin.read_array(*var.segflag, "segflag");
    }

    mark_mesh_fields_stale(var);
    create_boundary_flags(var);
    create_boundary_nodes(var);
    validate_stress_remap_boundaries(param, var);
    create_boundary_facets(var);
    create_support(var);
    // create_neighbor(var);
    create_elemmarkers(param, var);

    // Replacing create_markers(). The markers are in the frame, or in the frame's marker file
    // (sim.has_separate_marker_file of the run that wrote it).
    std::unique_ptr<HDF5Input> marker_file;
    if (!bin.has_array("markerset.nmarkers")) {
        const std::string filename = frame_filename(param.sim.restarting_from_modelname, "marker",
                                                    param.sim.restarting_from_frame);
        std::FILE *exists = std::fopen(filename.c_str(), "r");
        if (exists == nullptr)
            die_error(EXIT_IO_RESTART, filename_save, " holds no markers, and its marker file ",
                      filename, " is missing. A run with sim.has_marker_output = no writes neither, "
                      "so it cannot restart.");
        std::fclose(exists);
        std::cout << "  Reading the markers from " << filename << "...\n";
        marker_file = std::make_unique<HDF5Input>(filename.c_str());
        check_restart_revision(param, filename, marker_file->restart_revision());
        // A marker file of another step holds markers of another mesh.
        int marker_steps;
        marker_file->read_scalar(marker_steps, "steps");
        if (marker_steps != var.steps)
            die_error(EXIT_IO_RESTART, filename, " is of step ", marker_steps, ", but ",
                      filename_save, " is of step ", var.steps, ".");
        // A marker file of another frame of the same step (the frames before and after a
        // remesh, or another run under this name): only the frame's own holds its frame id.
        if (!bin.has_array("frame id") || !marker_file->has_array("frame id"))
            die_error(EXIT_IO_RESTART, filename_save, " or its marker file ", filename,
                      " has no frame id.");
        std::uint64_t id, marker_id;
        bin.read_scalar(id, "frame id");
        marker_file->read_scalar(marker_id, "frame id");
        if (marker_id != id)
            die_error(EXIT_IO_RESTART, filename, " is not the marker file of ", filename_save,
                      ": their frame ids differ (see sim.has_separate_marker_file).");
    }
    HDF5Input& marker_bin = marker_file ? *marker_file : bin;
    var.markersets.push_back(new MarkerSet(param, var, marker_bin, std::string("markerset")));

    const bool saved_fractions = bin.has_array("material volume fractions");
    if (saved_fractions && !param.mesh.conservative_material_remap)
        std::cerr << "Warning: this checkpoint stores material volume fractions. "
                  << "With mesh.conservative_material_remap disabled, material properties use marker weights.\n";
    if (saved_fractions && param.mesh.conservative_material_remap) {
        const std::size_t nmat = param.mat.nmat;
        double_vec fractions(std::size_t(var.nelem) * nmat);
        bin.read_array(fractions, "material volume fractions");
        var.material_fractions = new double_vec2D(var.nelem, double_vec(nmat));
        for (int e = 0; e < var.nelem; ++e) {
            auto &values = (*var.material_fractions)[e];
            std::copy_n(fractions.begin() + std::size_t(e) * nmat, nmat, values.begin());
            constexpr double tolerance = 1e-12;
            if (!std::all_of(values.begin(), values.end(), [=](double f) {
                    return f >= -tolerance && f <= 1. + tolerance;
                }) || std::fabs(std::accumulate(values.begin(), values.end(), 0.) - 1.) > tolerance)
                die(EXIT_IO_RESTART, "Invalid material volume fractions in the restart frame.");
            // Each fraction within the tolerance of [0, 1] is read as its nearest value inside.
            for (double &f : values) f = std::clamp(f, 0., 1.);
        }
    }

    if (!param.control.porosity_evolution_option && bin.has_array("porosity")) {
        var.porosity = new double_vec(var.nelem);
        bin.read_array(*var.porosity, "porosity");
        if (!std::all_of(var.porosity->begin(), var.porosity->end(),
                         [](double phi) { return phi >= 0 && phi <= 1; }))
            die(EXIT_IO_RESTART, "Invalid porosity in the restart frame.");
    }
    const bool old_mixture = param.mat.nmat > 1 && !bin.has_array("mixture version");
    if (bin.has_array("mixture version")) {
        int version = 0;
        bin.read_scalar(version,"mixture version");
        if (version != 1) die(EXIT_IO_RESTART,"Unsupported material mixture version.");
    }
    // Preserve the pore structure even through a stage with zero dilation angles.
    const bool saved_structure = param.control.porosity_evolution_option == 1 &&
                                 bin.has_array("structural porosity");
    initialize_surface_fractions(param,var);
    allocate_variables(param, var, saved_structure);
    var.init_elem_size_n->resize(var.nnode);
    var.refined_elem_size_n->resize(var.nnode);

    create_top_elems(var);
    create_boundary_elems(param, var);
    create_surface_info(param,var,var.surfinfo);
    check_allocated(param, var);

    bin.read_array(*var.coord0, "coord0");

    // Misc. items
    {
        bin.read_scalar(var.time, "time_sec");
        bin.read_scalar(var.info_display_next_step, "info_display_next_step");
        bin.read_scalar(var.compensation_pressure, "compensation_pressure");
        bin.read_scalar(var.bottom_temperature, "bottom_temperature");
        bin.read_scalar(var.dt, "dt");
        var.local_step.resume_local_waves = bin.has_array("local wave interval");
        var.motion_dt = param.control.has_moving_mesh ? var.dt : 0.0;
        const bool has_motion_dt = bin.has_array("motion dt");
        if (has_motion_dt)
            bin.read_scalar(var.motion_dt, "motion dt");
        if (bin.has_array("motion dt version")) {
            int version = 0;
            bin.read_scalar(version, "motion dt version");
            if (version != 1 || !has_motion_dt)
                die(EXIT_IO_RESTART, "Invalid mesh motion interval in checkpoint.");
        } else if (!param.control.has_moving_mesh && var.steps > 0) {
            // An unversioned checkpoint can carry the initial dt from a fixed mesh.
            var.motion_dt = 0.0;
        }
        bin.read_scalar(var.last_step_dt, "last step dt");
        bin.read_scalar(var.max_global_vel_mag, "max_global_vel_mag");
        bin.read_scalar(var.reference_frame_time, "reference_frame_time");
        bin.read_scalar(var.last_remesh_time, "last_remesh_time");
        bin.read_scalar(var.nremesh_prior, "nremesh");
        // A converted checkpoint has no stage: it holds the state of a regular frame.
        if (bin.has_array("checkpoint stage")) {
            int stage;
            bin.read_scalar(stage, "checkpoint stage");
            if (stage < checkpoint_regular || stage > checkpoint_after_remesh)
                die(EXIT_IO_RESTART, "Unknown \"checkpoint stage\" in checkpoint.");
            var.checkpoint_stage = static_cast<CheckpointStage>(stage);
        }
        if (param.control.has_PT && param.control.PT_use_running_scale) {
            const int fields = bin.has_array("PT initial residual maximum") +
                bin.has_array("PT skip scale update");
            if (fields != 2)
                die(EXIT_IO_RESTART, "Running-scale PT restart requires its complete checkpoint state.");
            int skip = 0;
            bin.read_scalar(var.PT_initial_residual_max, "PT initial residual maximum");
            bin.read_scalar(skip, "PT skip scale update");
            if (!std::isfinite(var.PT_initial_residual_max) || var.PT_initial_residual_max < 0 ||
                (skip != 0 && skip != 1))
                die(EXIT_IO_RESTART, "Invalid running-scale PT checkpoint state.");
            var.PT_skip_scale_update = skip != 0;
        }

        {
            // Prefer the common keys; older PT checkpoints use a "PT " prefix.
            auto read_clock = [&bin](auto& value, const char* name) {
                if (bin.has_array(name)) {
                    bin.read_scalar(value, name);
                    return 1;
                }
                const std::string alias = std::string("PT ") + name;
                if (!bin.has_array(alias.c_str())) return 0;
                bin.read_scalar(value, alias);
                return 1;
            };
            const int fields = read_clock(var.output_start_time, "output start time") +
                read_clock(var.output_start_step, "output start step") +
                read_clock(var.output_next_regular_frame, "next regular frame");
            if (fields != 0 && fields != 3)
                die(EXIT_IO_RESTART, "Incomplete output schedule in checkpoint.");
            if (fields == 3) {
                if (!std::isfinite(var.output_start_time) || var.output_start_step < 0 ||
                    var.output_start_step > var.steps || var.output_next_regular_frame < 1)
                    die(EXIT_IO_RESTART, "Invalid output schedule in checkpoint.");
                var.output_schedule_restored = true;
            } else if (var.steps > 0) {
                std::cerr << "Warning: checkpoint lacks output schedule; using legacy restart scheduling.\n";
            }
            const int periods = bin.has_array("output step interval") +
                bin.has_array("output time interval");
            if (periods != 0 && (periods != 2 || fields != 3))
                die(EXIT_IO_RESTART, "Incomplete output cadence in checkpoint.");
            if (periods == 2) {
                int step_interval;
                double time_interval;
                bin.read_scalar(step_interval, "output step interval");
                bin.read_scalar(time_interval, "output time interval");
                // A 0 reads as unset, as in validate_parameters().
                if (step_interval == 0)
                    step_interval = std::numeric_limits<int>::max();
                if (step_interval != param.sim.output_step_interval ||
                    time_interval != param.sim.output_time_interval_in_yr) {
                    // An explicitly changed cadence starts at the restart point.
                    var.output_start_time = var.time;
                    var.output_start_step = var.steps;
                    var.output_next_regular_frame = 1;
                }
            }
        }
    }

    // Restore the cached marker-cell index (mat.phase_change_option 3, see
    // VirtualTopology in mesh.hpp) so the restart carries forward the EXACT
    // lagged binning the checkpoint captured, instead of a fresher rebuild.
    // Only when uses_serpentinization_grid(), the one case that builds it: a
    // checkpoint restarted with another option, or with serpentinization off,
    // leaves var.vtopo null, so the hooks and checkpoints do not carry a dead
    // index. has_array-gated: a checkpoint written by a run without the grid
    // has no vtopo arrays -> var.vtopo stays null and the first
    // phase_changes rebuilds it lazily.
    if (uses_serpentinization_grid(param) && bin.has_array("vtopo_int")) {
        // read_array does not auto-resize; pre-size from the known layout.
        // vtopo_int is variable length (VirtualTopology::serialize()), so
        // vtopo_len records that length up front.
        int_vec vt_len(1);
        bin.read_array(vt_len, "vtopo_len");
        if (vt_len[0] < 1)
            die(EXIT_IO_RESTART, "vtopo_len is not a length");
        int_vec vt_i(vt_len[0]);
        bin.read_array(vt_i, "vtopo_int");
        // vtopo_dbl is variable length too (VirtualTopology::serialize()),
        // recorded in vtopo_dbl_len like vtopo_len.
        int_vec vt_dlen(1);
        bin.read_array(vt_dlen, "vtopo_dbl_len");
        if (vt_dlen[0] < 1)
            die(EXIT_IO_RESTART, "vtopo_dbl_len is not a length");
        double_vec vt_d(vt_dlen[0]);
        bin.read_array(vt_d, "vtopo_dbl");
        delete var.vtopo;
        var.vtopo = VirtualTopology::deserialize(vt_i, vt_d);
        // The input checks validated the cfg's cell size, not the checkpoint's:
        // a restart that changed mesh.resolution or mesh.vt_size drops the
        // restored grid, and the next phase_changes or remesh builds one at the
        // cfg's size. The run then no longer continues the checkpointed one exactly.
        // A restart that raises mat.serpentinization_thickness or
        // mat.serpentinization_max_depth keeps the checkpoint's grid bottom until
        // the next rebuild, at most one quality check later, so a look-down near
        // the depth cap may stop at its last row, and a mantle marker below that
        // row (label -1) does not serpentinize. One that changes
        // mat.wet_crust_fraction_threshold keeps the checkpoint's dominant cells
        // until then.
        const double cell_size = param.mesh.resolution * param.mesh.vt_size;
        if (var.vtopo->cell_size() != cell_size) {
            std::cerr << "Warning: the checkpoint's serpentinization grid has " << var.vtopo->cell_size()
                      << " m cells, but mesh.resolution * mesh.vt_size is " << cell_size
                      << " m; the grid is rebuilt at the next phase change or remesh.\n";
            delete var.vtopo;
            var.vtopo = nullptr;
        }
    }

    // Initializing field variables
    {
        bin.read_array(*var.vel, "velocity");
        bin.read_array(*var.temperature, "temperature");
        bin.read_array(*var.strain, "strain");
        bin.read_array(*var.stress, "stress");
        // Derived from the mesh, as the run's write of this frame refreshed it: not in the checkpoint.
        update_ref_pressure_e(param, var, *var.ref_pressure_e);
        // The side-wall support below the initial surface (init()). utils/convert_checkpoint.py
        // gives a checkpoint of an earlier version, which lacks that surface, an empty one: the
        // support is then built below the checkpoint's own surface, as for a frame of an
        // earlier revision without the record (missing_records), to the same bits.
        if (param.control.gravity != 0) {
            const bool direct = !bin.has_array("side wall support reference");
            if (direct && bin.restart_revision() >= 2)
                die_error(EXIT_IO_RESTART, filename_save, " holds no \"side wall support reference\", "
                          "as its run had no gravity. utils/convert_checkpoint.py adds an empty one: the "
                          "support is then built below this frame's surface.");
            double_vec packed(direct ? 0 : bin.rows("side wall support reference"));
            var.side_reference = new SurfaceReference;
            if (packed.empty()) {
                bin.mark_read("side wall support reference");
                var.side_reference->build(param, var);
                std::cout << "  " << filename_save << " holds no side-wall support of its run's initial "
                          "surface (restart revision " << bin.restart_revision() << "): a side wall with a "
                          "free normal takes the support below this frame's surface.\n";
            } else {
                bin.read_array(packed, "side wall support reference");
                var.side_reference->unpack(packed);
            }
        }
        bin.read_array(*var.plstrain, "plastic strain");
        const bool plastic_content = bin.has_array("plastic pore content");
        const bool plastic_pending = bin.has_array("pending plastic pore content");
        if (plastic_content || plastic_pending) {
            if (!(plastic_content && plastic_pending) ||
                bin.rows("plastic pore content") != static_cast<std::size_t>(var.nelem) ||
                bin.rows("pending plastic pore content") != static_cast<std::size_t>(var.nelem))
                die(EXIT_IO_RESTART, "Incomplete plastic pore content checkpoint.");
            double_vec content(var.nelem), pending(var.nelem);
            bin.read_array(content, "plastic pore content");
            bin.read_array(pending, "pending plastic pore content");
            for (int e = 0; e < var.nelem; ++e) {
                if (!(std::isfinite(content[e]) && std::isfinite(pending[e])))
                    die(EXIT_IO_RESTART, "Non-finite plastic pore content checkpoint.");
                if (!var.plastic_pore_content && (content[e] != 0 || pending[e] != 0))
                    die(EXIT_IO_RESTART, "Restart parameters do not support the saved plastic pore content.");
            }
            if (var.plastic_pore_content) {
                var.plastic_pore_content->swap(content);
                var.pending_plastic_pore_content->swap(pending);
            }
        }
        // the R2 baseline, so the first remesh after a restart refines as in a continuous run
        bin.read_array(*var.plstrain_remesh, "plstrain_remesh");
        // a checkpoint from a run without the damping has none: the mean then starts from vel
        if (var.vel_highpass_mean && bin.has_array("high-pass mean velocity")) {
            bin.read_array(*var.vel_highpass_mean, "high-pass mean velocity");
            bin.read_scalar(var.highpass_rate, "high-pass damping rate");
            bin.read_scalar(var.highpass_averaging_time, "high-pass averaging time");
            var.vel_highpass_mean_from_chkpt = true;
        }
        read_prescribed_slip_checkpoint(param, var, bin);
        bin.read_array(*var.radiogenic_source, "radiogenic source");
        read_pending_shear_heat(bin, var);
        bin.read_array(*var.ppressure, "pore pressure");
        if (!var.matrix_pressure && bin.has_array("matrix pressure"))
            die(EXIT_IO_RESTART, "Cannot disable matrix exchange on restart with saved matrix pressure.");
        if (param.control.has_hydraulic_diffusion) {
            if (!bin.has_array("pending pore pressure increment"))
                die(EXIT_IO_RESTART, "Hydraulic checkpoint lacks the pending pressure increment; exact continuation is not recoverable.");
            bin.read_array(*var.pending_pressure_drop, "pending pore pressure increment");
            const auto finite = [](double value, int) { return std::isfinite(value); };
            if (var.matrix_pressure)
                read_required(bin, *var.matrix_pressure, "matrix pressure",
                              "Matrix exchange requires matrix pressure in the checkpoint.",
                              "Non-finite matrix pressure checkpoint.", finite);
            read_transport_state(param, bin, var);
            read_pore_history(param, bin, var, saved_structure);
        }
        if (param.control.has_PT) {
            // Optional save diagnostic, not a new checkpoint requirement.
            if (bin.has_array("PT residual force")) {
                bin.read_array(*var.force_residual, "PT residual force");
                var.PT_force_residual_valid = true;
            }
            if (bin.has_array("initial equilibrium done")) {
                int complete = 0;
                bin.read_scalar(complete, "initial equilibrium done");
                var.initial_equilibrium_done = complete != 0;
            } else {
                // A checkpoint without this flag is written before adjustment at
                // step zero and after the accepted physical step at positive steps.
                var.initial_equilibrium_done = var.steps > 0;
            }
        }
        // The previous step's volume, for the volumetric strain rate; a top element's also
        // holds its growth by the surface move.
        bin.read_array(*var.volume_old, "volume_old");

        bin.read_array(*var.surfinfo.edvacc_surf, "dv surface acc");
        {   // The entries follow the top-facet order of the run that wrote them; put each on its facet.
            const int_vec ids = top_facet_ids(var);
            double_vec& acc = *var.surfinfo.edvacc_surf;
            if (bin.has_array("dv surface acc facets")) {
                int_vec written(ids.size());
                bin.read_array(written, "dv surface acc facets");
                std::vector<std::pair<int,int>> slot(ids.size());   // (facet, index here)
                for (std::size_t i = 0; i < ids.size(); ++i)
                    slot[i] = std::pair(ids[i], int(i));
                std::sort(slot.begin(), slot.end());
                const double_vec saved(acc);
                std::vector<bool> filled(ids.size(), false);
                for (std::size_t i = 0; i < written.size(); ++i) {
                    auto s = std::lower_bound(slot.begin(), slot.end(), std::pair(written[i], 0));
                    if (s == slot.end() || s->first != written[i] || filled[s->second])
                        die(EXIT_IO_RESTART, "The checkpoint's \"dv surface acc facets\" are not each top facet once.");
                    filled[s->second] = true;
                    acc[s->second] = saved[i];
                }
            } else {
                // A checkpoint that utils/convert_checkpoint.py converted from an earlier build.
                // An element's two top facets may hold each other's entries (ids are sorted by
                // element). Equal entries restart the same either way; different ones cannot.
                for (std::size_t i = 1; i < ids.size(); ++i)
                    if (ids[i] / FACETS_PER_ELEM == ids[i-1] / FACETS_PER_ELEM && acc[i] != acc[i-1])
                        die(EXIT_IO_RESTART, "The checkpoint does not record the top facet of each \"dv surface acc\" "
                            "entry, and an element with two top facets has different entries.");
            }
        }
        // for surface marker correction after surface processes
        bin.read_array(*var.surfinfo.dhacc, "dhacc");
        double_vec inflow(var.nnode, 0.);   // the frame of a run without the restored bottom holds none
        const bool has_inflow = bin.has_array("bottom inflow");
        if (has_inflow) bin.read_array(inflow, "bottom inflow");
        if (!has_inflow || !var.bottom_inflow)
            for (int n : *var.bnodes[iboundz0])
                if (inflow[n] != 0. || ((*var.surfinfo.dhacc)[n] != 0. && !((*var.bcflag)[n] & BOUNDZ1)))
                    die_error(EXIT_IO_RESTART, "The markers have not followed the restored bottom of this frame yet. ",
                              has_inflow ? "Restart with mesh.is_restoring_bottom_every_step = yes, or from"
                                         : "It lacks \"bottom inflow\", so restart from", " a frame at a mesh check.");
        if (var.bottom_inflow) *var.bottom_inflow = inflow;
        bin.read_array(*var.init_elem_size_n, "init_elem_size_n");
        bin.read_array(*var.refined_elem_size_n, "refined_elem_size_n");
        {   // the last surface-process dh, stored per node (Output::write_checkpoint_arrays)
            double_vec dh_n(var.nnode);
            bin.read_array(dh_n, "surface dh");
            for (int i = 0; i < var.surfinfo.ntop; ++i)
                (*var.surfinfo.dh)[i] = dh_n[(*var.surfinfo.top_nodes)[i]];
        }
        bin.read_scalar(var.surfinfo.max_surf_vel, "max_surf_vel");
        if (!std::isfinite(var.surfinfo.max_surf_vel) || var.surfinfo.max_surf_vel < 0)
            die(EXIT_IO_RESTART, "Invalid surface speed in checkpoint.");
        if (param.mat.is_plane_strain)
            bin.read_array(*var.stressyy, "stressyy");
    }

    // Restored side-wall columns and wall shifts (remeshing_option 13, SideProfile); no record = no
    // column and no shift at the checkpoint. prepare_side_inflow() handles a side that
    // changed at the restart. A restart without option 13 drops them: nothing would erase them,
    // and the marker replenishment would keep refilling from them.
    if (param.mesh.remeshing_option == 13 && bin.has_array("side_prof_sizes")) {
        int_vec psz(3 * NSIDEWALL);
        bin.read_array(psz, "side_prof_sizes");
        char aname[64];
        double_vec shifts(NSIDEWALL, 0.), rises(NSIDEWALL, 0.);   // wall-restore shifts, top rises
        bin.read_array(shifts, "side_prof_wall_shift");
        bin.read_array(rises, "side_prof_top_rise");
        for (int t = 0; t < NSIDEWALL; ++t) {
            SideProfile &prof = var.side_profile[t];
            prof.clear_column();
            prof.wall_shift = shifts[t];
            prof.top_rise = rises[t];
            const int nn = psz[t], ne = psz[NSIDEWALL + t], ns = psz[2 * NSIDEWALL + t];
            if (nn <= 0) continue;
            const char *sfx_t = SIDEWALL_NAME[t];
            auto rd = [&](double_vec &a, const char *name, int size) {
                a.resize(size);
                std::snprintf(aname, 64, "side_prof_%s.%s", name, sfx_t);
                bin.read_array(a, aname);
            };
            rd(prof.node_reldepth, "node_reldepth", nn);
            rd(prof.node_coord0_z, "node_coord0_z", nn);
            rd(prof.node_temperature, "node_temperature", nn);
            rd(prof.node_init_elem_size, "node_init_elem_size", nn);
#ifdef THREED
            rd(prof.node_strike, "node_strike", nn);
            prof.facet_node.resize(ns * NODES_PER_FACET);
            std::snprintf(aname, 64, "side_prof_facet_node.%s", sfx_t);
            bin.read_array(prof.facet_node, aname);
            prof.facet_elem.resize(ns);
            std::snprintf(aname, 64, "side_prof_facet_elem.%s", sfx_t);
            bin.read_array(prof.facet_elem, aname);
#else
            prof.node_support_idx.resize(nn + 1);
            std::snprintf(aname, 64, "side_prof_node_support_idx.%s", sfx_t);
            bin.read_array(prof.node_support_idx, aname);
            prof.node_support_arr.resize(ns);
            std::snprintf(aname, 64, "side_prof_node_support_arr.%s", sfx_t);
            bin.read_array(prof.node_support_arr, aname);
            rd(prof.elem_reldepth, "elem_reldepth", ne);
#endif
            prof.elem_mattype.resize(ne);
            std::snprintf(aname, 64, "side_prof_elem_mattype.%s", sfx_t);
            bin.read_array(prof.elem_mattype, aname);
            rd(prof.elem_radiogenic_source, "elem_radiogenic_source", ne);
            side_profile_index_elems(prof);
        }
        std::cout << "  Restored incoming side profiles from checkpoint:";
        for (int t = 0; t < NSIDEWALL; ++t)
            if (psz[t] > 0 || shifts[t] != 0.)
                std::cout << " " << SIDEWALL_NAME[t] << " (" << psz[t] << " nodes, "
                          << psz[NSIDEWALL + t] << " elements, wall shift " << shifts[t]
                          << " m, top rise " << rises[t] << " m)";
        std::cout << ".\n";
    }

    // The restarted run's first frame (unaveraged, write_exact()) and a resumed remesh read these
    // values; an averaged frame holds this step's values under these names too (Output::_write).
    bin.read_array(*var.strain_rate, "strain-rate");
    bin.read_array(*var.viscosity, "viscosity");
    bin.read_array(*var.force, "force");
    bin.read_array(*var.delta_plstrain, "plastic strain increment");
    // The restarted frames of this step write the averaged fields the frame holds.
    var.output->read_averages(bin, var);
    var.output->resume_at(var.steps);

    update_volume(var);
    // Source placement and checkpoint recovery read volumes on the host.
    const bool check_inventory = var.fixed_stress_buffer &&
        (old_mixture || !bin.has_array("pore closure version")) &&
        bin.has_array("fluid mass");
#ifdef ACC
    if (check_inventory || param.fluid_point_sources.enabled || param.heat_point_sources.enabled ||
        param.bc.num_wells > 0) {
        #pragma acc wait
    }
#endif
    if (check_inventory) {
        double_vec saved(var.nnode);
        bin.read_array(saved,"fluid mass");
        restore_checkpoint_water_mass(param, var, saved);
    }
    const bool hydraulic_order_changed = check_hydraulic_order(param, bin, var);
    validate_hydraulic_boundaries(param, var);
    validate_temperature_bcs(param, var);
    restore_sources(param, var, bin);

    if (bin.has_array("boundary normals")) {
        // The run keeps the normals of its starting mesh, even where a boundary bends; so
        // does its restart. Checkpoints without them recompute them from the mesh.
        double_vec normals(nbdrytypes * NDIMS);
        bin.read_array(normals, "boundary normals");
        for (int i=0; i<nbdrytypes; ++i)
            for (int d=0; d<NDIMS; ++d) (*var.bnormals)[i][d] = normals[i*NDIMS + d];
        create_boundary_edges(param, var, var.edge_vec, var.edge_slot);
    }
    else
        create_boundary_normals(param, var, *var.bnormals, var.edge_vec, var.edge_slot);

    // Checkpoints carry the velocity the run's boundary conditions left, and those conditions
    // as in force at their time. Applying the same conditions again would move the edge nodes
    // of an n boundary once more, since its edge map is not a projection, so the restart
    // applies its own only at the nodes where they give that velocity another value than the
    // checkpoint's do; the first step then moves the mesh with them and strains it.
    // Checkpoints without that record, or with another layout of it (vbc_controls_version),
    // apply them everywhere. PT checkpoints carry the accepted velocity. After a remesh, the
    // next step starts from the remapped velocity, which no boundary condition has touched yet:
    // unchanged conditions leave it, and the frame after a remesh always holds the record.
    bool velocity_boundary_changed = false;
    if (!param.control.has_PT) {
        int version = 0;
        if (bin.has_array("boundary condition controls version"))
            bin.read_scalar(version, "boundary condition controls version");
        if (version == vbc_controls_version) {
            int count = 0;
            bin.read_scalar(count, "boundary condition control count");
            if (count <= 0) die(EXIT_IO_RESTART, "Invalid boundary condition control count in checkpoint.");
            double_vec saved(count);
            bin.read_array(saved, "boundary condition controls");
            if (std::any_of(saved.begin(), saved.end(), [](double v) { return !std::isfinite(v); }))
                die(EXIT_IO_RESTART, "Invalid boundary condition controls in checkpoint.");
            velocity_boundary_changed = apply_changed_vbcs(param, var, saved, *var.vel);
            bin.mark_read("rigid top platen");
            velocity_boundary_changed |= bin.has_array("rigid top platen") != (param.bc.vbc_z1 == 8);
        }
        else if (version == 0 && bin.has_array("velocity boundary controls") &&
                 std::all_of(std::begin(param.bc.vbc_text), std::end(param.bc.vbc_text),
                             [](const std::string &text) { return text.empty(); })) {
            const double_vec current = legacy_vbc_controls(param, var);
            double_vec saved(current.size());
            bin.read_array(saved, "velocity boundary controls");
            if (std::any_of(saved.begin(), saved.end(), [](double v) { return !std::isfinite(v); }))
                die(EXIT_IO_RESTART, "Invalid velocity boundary controls in checkpoint.");
            velocity_boundary_changed = saved != current;
            if (velocity_boundary_changed) apply_vbcs(param, var, *var.vel);
        }
        else if (var.checkpoint_stage != checkpoint_after_remesh) {
            apply_vbcs(param, var, *var.vel);
            velocity_boundary_changed = true;
        }
    }

    if (param.ic.is_restarting_weakzone) {
        std::cout << "  Creating new weakzone...\n";
        const double_vec old_plstrain(*var.plstrain);
        initial_weak_zone(param, var, *var.plstrain);
        // Shift the R2 baseline by the re-seed only; growth since the last remesh still counts.
        for (int e = 0; e < var.nelem; ++e)
            (*var.plstrain_remesh)[e] += (*var.plstrain)[e] - old_plstrain[e];
    }

    // Restore the RSF state, the friction and the earthquake. A frame of a run without RSF holds none
    // of them: the friction then follows from the initial state and the current fields, and the run
    // starts outside an earthquake.
    if (param.mat.rheol_type & MatProps::rh_rsf) {
        if (has_records(bin, {"friction state variable", "dynamic friction coefficient",
                              "earthquake in progress", "earthquake last output step", "earthquake moment"})) {
            bin.read_array(*var.state_variable, "friction state variable");
            // That of the stress update, which read the velocity of the start of its step.
            bin.read_array(*var.dyn_fric_coeff, "dynamic friction coefficient");
            read_earthquake_state(param, bin, *var.earthquake);
        } else {
            std::cout << "  RSF restart fallback applied for missing state variable dataset.\n";
            initial_state_variable(param, var, *var.state_variable);
            if (param.control.rsf_slip_rate_projection_option ==
                rsf_slip_rate_projection_total_strain_rate) {
                update_strain_rate(var, *var.strain_rate);
                #pragma acc wait
            }
            refresh_rsf_friction(param, var, *var.dyn_fric_coeff, *var.state_variable);
        }
    }
    if (var.gospl_coupling) read_gospl_coupling(param, bin, var.steps, *var.gospl_coupling);

    bool dt_controls_changed = false;
    bool missing_surface_limit = false;
    const int control_fields = bin.has_array("dt controls version") +
                               bin.has_array("dt controls");
    if (control_fields) {
        if (control_fields != 2)
            die(EXIT_IO_RESTART, "Incomplete timestep controls in checkpoint.");
        int version = 0;
        bin.read_scalar(version, "dt controls version");
        if (version < 1 || version > dt_controls_version)
            die(EXIT_IO_RESTART, "Unsupported timestep-controls checkpoint version.");
        const double_vec current = dt_controls(param);
        double_vec saved(version == 1 ? dt_controls_v1_size :
                         version == 2 ? dt_controls_v2_size : current.size());
        bin.read_array(saved, "dt controls");
        saved.resize(current.size(), 0.0);
        if (std::any_of(saved.begin(), saved.end(), [](double v) { return !std::isfinite(v); }))
            die(EXIT_IO_RESTART, "Invalid timestep controls in checkpoint.");
        // Old checkpoints have no surface bound. Preserve any tighter
        // interval selected from transient rates before the checkpoint.
        if (version < 3 && current.back() > 0) {
            missing_surface_limit = true;
            saved.back() = current.back();
        }
        dt_controls_changed = saved != current;
    } else {
        // The old PT clock identifies PT checkpoints without saved dt controls.
        missing_surface_limit = param.control.has_moving_mesh && max_surface_diffusivity(param) > 0;
        dt_controls_changed =
            (!param.control.has_PT && bin.has_array("PT output start time")) ||
            (param.control.fixed_dt != 0 && param.control.fixed_dt != var.dt);
    }
    if (!param.control.is_quasi_static && param.control.fixed_dt == 0) {
        // The saved step holds only for the inputs that capped it.
        const double_vec current = dynamic_step_inputs(param);
        bool same = bin.rows("dynamic step inputs") == current.size();
        if (same) {
            double_vec saved(current.size());
            bin.read_array(saved, "dynamic step inputs");
            same = saved == current;
        } else bin.mark_read("dynamic step inputs");   // another number of materials
        dt_controls_changed |= !same;
    }
    int saved_ratio = 1;
    if (bin.has_array("hydraulic timestep ratio"))
        bin.read_scalar(saved_ratio, "hydraulic timestep ratio");
    if (saved_ratio < 0) die(EXIT_IO_RESTART, "Invalid hydraulic timestep ratio in checkpoint.");
    dt_controls_changed |= saved_ratio != param.control.hydraulic_dt_multiplier;

    const bool has_saved_speed = bin.has_array("max_vbc_val");
    if (has_saved_speed) {
        double saved_speed = 0;
        bin.read_scalar(saved_speed, "max_vbc_val");
        if (!std::isfinite(saved_speed))
            die(EXIT_IO_RESTART, "Invalid boundary speed in checkpoint.");
        dt_controls_changed |= saved_speed != var.max_vbc_val;
    }

    // Absence of the marker selects the undrained rule for restart comparison.
    const bool saved_drained_limit = bin.has_array("drained hydraulic timestep");
    if (saved_drained_limit) {
        int marker = 0;
        bin.read_scalar(marker, "drained hydraulic timestep");
        if (marker != 1) die(EXIT_IO_RESTART, "Invalid hydraulic wave limit in checkpoint.");
    }
    const bool wave_limit_changed = saved_drained_limit != hydraulic_uses_drained_wave_limit(param);

    // Build the mass with the same velocity scale used to select the next interval.
    if (dt_controls_changed || velocity_boundary_changed || hydraulic_order_changed || wave_limit_changed) {
        var.dt = compute_dt(param, var);
    }
    else if (param.control.use_global_velocity_scaling && !param.control.has_PT) {
        // Refresh the velocity scale without losing a cutback selected by
        // the previous coupled step. Its transient rates are no longer live.
        const double limit = compute_dt(param, var);
        var.dt = hydraulic_adaptive_step(param,var) ? std::min(var.dt,limit) : limit;
    }
    else if ((!has_saved_speed || old_mixture || missing_surface_limit) && param.control.fixed_dt == 0) {
        // Apply any missing stability bound without undoing a saved cutback.
        var.dt = std::min(var.dt, compute_dt(param, var));
    }
    clear_inactive_pressure_nodes(var);
    compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass,
                 *var.nodal_pressure_storage, *var.ymass, *var.tmp_result);

    if (param.monitor.enabled) {
        // A changed point set relocates the configured points.
        if (read_material_points(bin, "monitor", param.monitor.num_points, monitor.elements,
                                 monitor.weights, &monitor.positions) < 0)
            die(EXIT_IO_RESTART,"Invalid monitor checkpoint count.");
    }

    check_restart(param, var, bin, marker_bin);
    report_mesh_info(var, "restart");

}


void end(Variables& var) {
    delete var.output;
    delete var.earthquake;
    delete var.gospl_coupling;
    delete var.material_fractions;

    for (size_t i=0; i<var.markersets.size(); i++)
        delete var.markersets[i];
}


// Whether a step on a fixed mesh changes the masses with the temperature or, in partly saturated pores,
// with the pressure (INPUTS in field_table.hpp). The explicit step computes them after the pressure itself.
static bool masses_follow_state(const Param& param)
{
    return (any_thermal_expansion(param) && has_temperature_transport(param)) ||
        (param.control.has_PT && !param.control.is_quasi_static && param.control.has_hydraulic_diffusion &&
         any_partial_saturation(param));
}


struct MeshUpdate {
    bool surface_material_changed;
    bool flow_advanced_before_surface_diffusion;
};

static MeshUpdate update_mesh(const Param& param, Variables& var, HydraulicStep *flow = nullptr, bool local_steps = false)
{
    PROFILE_RANGE(__FUNCTION__);

    var.motion_dt = var.dt;
    update_coordinate(var, *var.coord);

    // Complete material deformation and Darcy transport before erosion and deposition.
    // The latter exchange mass with the surface and must not load the Biot skeleton.
    MeshUpdate result = {};
    if (flow && has_surface_exchange(param)) {
        update_element_volumes(var);
        flow->advance(param,var);
        result.flow_advanced_before_surface_diffusion = true;
    }

    // option 13: each profiled wall's top rise (SideProfile::top_rise)
    double top_before[NSIDEWALL] = {};
    const bool track_tops = param.mesh.remeshing_option == 13 &&
                            param.control.surface_process_option != 0;
    double_vec surface_pores;
#ifdef USEMPI
    if (!var.mpi || !var.mpi->distributed())
#endif
    if (var.pore_strain && param.control.surface_process_option != 0)
        surface_pores.resize(2 * var.ntop_elems);
    {
        // Surface processes are timed whole: under MPI, with the boundary gather below
        // and the op's own gather to rank zero and redistribution.
        ScopedTimer timer(var.func_time.surface_time);
        if (track_tops) {
#ifdef USEMPI
            if (var.mpi) var.mpi->boundary(var);
#endif
            for (int t = 0; t < NSIDEWALL; ++t)
                if (!var.side_profile[t].empty())
                    top_before[t] = side_wall_top_z(var, t);
        }
        surface_processes(param, var, *var.coord, *var.stress, *var.strain, *var.strain_rate, \
                      *var.plstrain, *var.volume, \
                      var.surfinfo, var.markersets, *var.elemmarkers, *var.markers_in_elem,
                      surface_pores.empty() ? nullptr : surface_pores.data());
    }
    ++var.nsurface;
    if (track_tops) {
        for (int t = 0; t < NSIDEWALL; ++t) {
            SideProfile &prof = var.side_profile[t];
            if (!prof.empty())
                prof.top_rise += side_wall_top_z(var, t) - top_before[t];
        }
    }

    if (!result.flow_advanced_before_surface_diffusion) update_element_volumes(var);

    const bool deposits_fractions = var.material_fractions && param.control.surface_process_option != 0;
    if (deposits_fractions || (var.steps != 0 && can_deposit(param, var, var.steps))) {
#ifdef USEMPI
        if (!var.mpi || !var.mpi->distributed())
#endif
            result.surface_material_changed = refresh_materials(var, deposits_fractions ? var.top_elems : nullptr);
    }

    if (!surface_pores.empty()) restore_surface_porosity(var, surface_pores);

    if (result.flow_advanced_before_surface_diffusion) flow->surface_exchange(param,var);

    if (!flow) {
        if (param.control.use_global_velocity_scaling) var.dt = compute_dt(param, var, nullptr, local_steps);
        compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass,
                     *var.tmass, *var.nodal_pressure_storage, *var.ymass, *var.tmp_result);
    }

    #pragma acc wait

    return result;
}


// Both are atomic because threads can run the handler at the same time, and while the main thread
// reads stop_signal.
//
// The last signal that asked the run to stop, 0 for none.
static std::atomic<int> stop_signal{0};
// When the first signal of each kind in stop_signals came, in ms; 0 before it.
static std::atomic<int64_t> first_signal_ms[std::size(stop_signals)];
static_assert(std::atomic<int>::is_always_lock_free && std::atomic<int64_t>::is_always_lock_free,
              "a signal handler must not wait for a lock");

// A second signal of the same kind kills the run, but not within a second of the first: GNU timeout
// sends its signal twice at once. It calls only what is safe in a handler.
extern "C" {
static void on_stop_signal(int signal)
{
    timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    const int64_t now_ms = int64_t(now.tv_sec) * 1000 + now.tv_nsec / 1000000;
    std::size_t kind = 0;
    while (stop_signals[kind].number != signal) ++kind;
    int64_t first_ms = 0;
    if (first_signal_ms[kind].compare_exchange_strong(first_ms, now_ms))
        stop_signal.store(signal, std::memory_order_relaxed);
    else if (now_ms - first_ms > 1000) {
        std::signal(signal, SIG_DFL);
        std::raise(signal);
    }
}
}

// From here on the stop_signals end the run after a step (check_early_stop()).
static void catch_stop_signals()
{
    struct sigaction action = {};
    action.sa_handler = on_stop_signal;
    action.sa_flags = SA_RESTART;
    for (const StopSignal& s : stop_signals) {
        struct sigaction old;
        sigaction(s.number, nullptr, &old);
        // A shell makes a background job ignore the Ctrl-C of its terminal: keep that.
        if (s.number == SIGINT && old.sa_handler == SIG_IGN) continue;
        sigaction(s.number, &action, nullptr);
    }
}

// The times that tell when sim.max_walltime is near, in ns.
struct StepClock {
    int64_t last_check, last_output_time;
    int64_t longest_step, longest_frame;
};

// Before a loop of steps. The frame written before it counts, and the remesh that completes the
// step of a restart.
static StepClock start_step_clock(const Variables &var)
{
    return {get_nanoseconds(), var.func_time.output_time, var.func_time.remesh_time, var.func_time.output_time};
}

// Once per step, so that each step has one answer: fills stop if a signal came, or if the run may
// not end one more step and a frame before sim.max_walltime. Both can take twice as long as the
// longest so far (untuned).
static void check_early_stop(const Param &param, const Variables &var, StepClock &clock, EarlyStop &stop)
{
    const int64_t now = get_nanoseconds();
    const int64_t frame = var.func_time.output_time - clock.last_output_time;
    clock.longest_frame = std::max(clock.longest_frame, frame);
    clock.longest_step = std::max(clock.longest_step, now - clock.last_check - frame);
    clock.last_check = now;
    clock.last_output_time = var.func_time.output_time;

    stop.signal = stop_signal.load(std::memory_order_relaxed);
    if (stop.signal != 0) {
        for (const StopSignal& s : stop_signals)
            if (s.number == stop.signal) stop.stopped_by = std::string("signal ") + s.name;
    }
    else if (param.sim.max_walltime_sec > 0 &&
             (now - var.func_time.start_time + 2 * (clock.longest_step + clock.longest_frame)) * 1e-9 >=
                 param.sim.max_walltime_sec)
        stop.stopped_by = "walltime";
}

// Why the run cannot restart from its last frame with its cfg as it is; empty if it can.
static std::string restart_obstacle(const Param &param, const Variables &var)
{
    if (!param.sim.has_marker_output)
        return "sim.has_marker_output = no, so no frame holds the markers that a restart needs.";
    if (var.gospl_coupling && !var.gospl_coupling->surface.empty() && !param.control.gospl_allow_inexact_restart)
        return "GoSPL has coupled, and its own state is not saved. To go on, though not exactly, restart with "
               "control.gospl_allow_inexact_restart = yes.";
    return "";
}

// Ends a run that stopped in the isostasy adjustment. No frame exists, so nothing can restart: a
// signal ends the process as if it had not been caught.
[[noreturn]] static void end_in_adjustment(RunManifest &run_manifest, EarlyStop &stop)
{
    if (stop.stopped_by == "walltime") {
        stop.code = EXIT_STOPPED_NO_RESTART;
        stop.message = "sim.max_walltime ended in the isostasy adjustment, before the first frame.";
        write_manifest_stop(run_manifest, stop);
        die(stop.code, stop.message.c_str());
    }
    write_manifest_stop(run_manifest, stop);
    std::cerr << "Stopped in the isostasy adjustment, before the first frame: " << stop.stopped_by << ".\n";
    std::signal(stop.signal, SIG_DFL);
    std::raise(stop.signal);
    std::abort();   // not reached: the default action of these signals ends the process
}

// Stops between two steps if stop gets filled.
void isostasy_adjustment(const Param &param, Variables &var, EarlyStop &stop)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    std::cout << "Adjusting isostasy for " << param.ic.isostasy_adjustment_time_in_yr << " yrs...\n";

    const int iso_steps = param.ic.isostasy_adjustment_time_in_yr*YEAR2SEC / var.dt;

    StepClock clock = start_step_clock(var);
    for (int n=0; n<iso_steps; n++) {
        check_early_stop(param, var, clock, stop);
        if (!stop.stopped_by.empty()) return;
        mark_due(field_table::ISOSTASY, param, var);
        update_strain_rate(var, *var.strain_rate);
        compute_dvoldt(var, *var.ntmp, *var.etmp);
        compute_edvoldt(var, *var.ntmp, *var.edvoldt);
        update_stress(param, var, *var.stress, *var.stressyy, *var.dpressure,
            *var.viscosity, *var.strain, *var.plstrain, *var.delta_plstrain,
            *var.strain_rate,
            *var.ppressure, *var.pending_pressure_drop, *var.vel,
            *var.dyn_fric_coeff, *var.state_variable);

        // Nodal Mixed Discretization For Stress
        if (param.control.is_using_mixed_stress)
            NMD_stress(var, *var.stress, *var.ntmp, *var.etmp,
                       param.mat.is_plane_strain ? var.stressyy : nullptr);
        var.last_step_dt = var.dt;

        update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
        update_velocity(param, var, *var.vel);

        #pragma acc wait

        // do not apply vbc to allow free boundary

        // displacment is vertical only
        #pragma omp parallel for default(none)          \
            shared(var, param)
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0; j<NDIMS-1; ++j) {
                (*var.vel)[i][j] = 0;
            }
            if (param.bc.has_winkler_foundation == false &&
                (*var.bcflag)[i] & BOUNDZ0) {
                // holding bottom surface fixed
                (*var.vel)[i][NDIMS-1] = 0;
            }
        }

        update_mesh(param, var);
        check_calls(var, "The isostasy adjustment skipped ");
    }
    if (iso_steps > 0 && !param.control.use_global_velocity_scaling)
        var.dt = compute_dt(param, var);
    std::cout << "Adjusted isostasy for " << iso_steps << " steps.\n";
}


static void initialize_local_steps(const Param &param, Variables &var)
{
    if (!local_mechanics_steps(param)) return;
    // Start with the ordinary coupled interval until an accepted step
    // supplies the error estimate. A restart may already have that approval.
    const bool resume = var.local_step.resume_local_waves;
    var.local_step.resume_local_waves = false;
    if (hydraulic_coupling_control(param,var) && !resume) return;
    // Keep the saved interval when the restored mesh needs no local steps.
    const double interval = compute_dt(param, var, nullptr, true);
    if (var.local_step.active()) var.dt = interval;
}

// Complete the mesh stage after an accepted physical step. Regular checkpoints precede
// this stage, so a restart at a quality-check boundary must also execute it.
// resumes_before_remesh: the restart read the frame written before this remesh, so it does
// not write that frame again. Its state is the regular state of the step, so a restart with
// other mesh settings may also not remesh.
static double remesh_if_needed(const Param& param, Variables& var, bool resumes_before_remesh = false)
{
    double min_quality = 1.0;
    if (param.control.has_moving_mesh)
    {
        int quality_is_bad, bad_quality_index;
        quality_is_bad = bad_mesh_quality(param, var, bad_quality_index, min_quality);
        if (quality_is_bad) {
            if (param.sim.has_output_during_remeshing && !resumes_before_remesh) {
                var.output->write_exact(var, checkpoint_before_remesh);
            }

            monitor_before_remesh(param, var);
            var.local_step.clear_schedule();
            var.local_step.wave_support = LocalTimeStep::WaveSupport::unknown;
            remesh(param, var, quality_is_bad);
            initialize_local_steps(param,var);
            monitor_remesh_update(param, var);

            if (param.sim.has_output_during_remeshing) {
                var.output->write_exact(var, checkpoint_after_remesh);
            }
        }
    }
    return min_quality;
}

static void prepare_next_coupled_step(const Param &param, Variables &var, HydraulicStep &hydraulic_step,
                                      bool local_steps)
{
    const bool automatic = hydraulic_coupling_control(param,var);
    var.dt = compute_dt(param,var,automatic ? &hydraulic_step : nullptr,local_steps);
    compute_mass(param,var,var.max_vbc_val,*var.volume_n,*var.mass,*var.tmass,
                 *var.nodal_pressure_storage,*var.ymass,*var.tmp_result);
}

static void update_explicit_motion(const Param &param, Variables &var, array_t &wave_displacement,
                                   bool after_flow)
{
    update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
    if (var.local_step.has_waves()) {
        if (param.debug.dt)
            std::printf("Local wave substeps at step %d: %d\n",var.steps,var.local_step.wave_substeps);
        integrate_local_waves(param,var,wave_displacement);
    }
    const bool finish_half_step = after_flow && var.local_step.has_waves();
    update_velocity(param, var, *var.vel, finish_half_step ? .5 : 1.);
    if (after_flow && !finish_half_step) apply_vbcs(param, var, *var.vel);
    var.l2_residual = calculate_residual_force(var, *var.force_residual);
}

static void run_physical_step_explicit(const Param &param, Variables &var,
                                       bool correct_motion_after_flow, array_t &wave_displacement)
{
    // A coupled wave interval starts from the last accepted force.
    // Advance the free velocities to the midpoint before straining the
    // skeleton and changing water storage. Finish with the new load.
    if (var.local_step.centers_velocity(param.control))
        update_velocity(param, var, *var.vel, .5);
    update_strain_rate(var, *var.strain_rate);
    compute_dvoldt(var, *var.ntmp, *var.etmp);
    compute_edvoldt(var, *var.ntmp, *var.edvoldt);
    if (hydraulic_strain_form(param)) {
        update_pore_pressure(param, var, *var.ppressure, *var.pending_pressure_drop,
            *var.ntmp, *var.tmp_result, *var.stress, *var.old_mean_stress);
        // The physical mass of partly saturated pores follows the
        // pressure that update_force() weighs by gravity.
        if (!param.control.is_quasi_static && var.mat->has_partial_saturation)
            compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass,
                         *var.tmass, *var.nodal_pressure_storage, *var.ymass, *var.tmp_result, false);
    }
    update_stress(param, var, *var.stress, *var.stressyy, *var.dpressure,
        *var.viscosity, *var.strain, *var.plstrain, *var.delta_plstrain,
        *var.strain_rate,
        *var.ppressure, *var.pending_pressure_drop, *var.vel,
        *var.dyn_fric_coeff, *var.state_variable);

    // With finite density, smooth the corrected stress after flow.
    if (param.control.is_using_mixed_stress && !correct_motion_after_flow)
        NMD_stress(var, *var.stress, *var.ntmp, *var.etmp,
                   param.mat.is_plane_strain ? var.stressyy : nullptr);

    // A centered step already has its drift velocity. Only the ordinary
    // moving-mesh update needs a separate predictor before pressure recovery.
    const bool predict_motion = param.control.has_moving_mesh && !var.local_step.has_waves();
    if (!correct_motion_after_flow || predict_motion)
        update_explicit_motion(param, var, wave_displacement, /*after_flow=*/false);
}

int main(int argc, const char* argv[])
{
#ifdef USEMPI
    // mpirun passes on each piece of a rank's output as it reads it, so a line that std::cerr
    // writes one << at a time can arrive cut. Line-buffered and without unitbuf (a flush per <<),
    // a line is one write. MPI_Abort flushes no stdio: end a line before it, as die() does.
    std::setvbuf(stderr, nullptr, _IOLBF, BUFSIZ);
    std::cerr.unsetf(std::ios_base::unitbuf);
#endif
    // Only main() can tell its own default from the operator's (omp_wait_policy_src).
    bool wait_policy_from_des = false;
#if defined(__APPLE__) && defined(_OPENMP)
    // macOS/LLVM libomp sets blocktime=0 on Apple Silicon (hybrid CPU detection),
    // causing threads to immediately yield between parallel regions. This hurts
    // throughput in tight time loops with many short parallel regions.
    // OMP_WAIT_POLICY=active restores spin-wait behavior. No-op if already set.
    if (!env_sets_wait_policy()) {
        setenv("OMP_WAIT_POLICY", "active", 1);   // 1: overwrite an empty export
        wait_policy_from_des = true;
        std::cout << "[OpenMP] macOS: OMP_WAIT_POLICY=active set to avoid libomp "
                     "zero-blocktime regression on Apple Silicon.\n"
                     "         Override: export OMP_WAIT_POLICY=passive | KMP_BLOCKTIME=<ms>\n";
    }
#endif

    //
    // read command line
    //
    if (argc != 2) {
        std::cout << "Usage: " << argv[0] << " config_file\n";
        std::cout << "       " << argv[0] << " -h or --help\n";
        std::cout << "       " << argv[0] << " --list-fields\n";
        return -1;
    }

    // The threads that MPI and the GPU start inherit this: only those of DES may get the signals,
    // as mmg_adapt() must hold them back from every thread.
    hold_stop_signals(true);
#if defined(USEMPI) && defined(ACC)
    mpi_select_device();
#endif
    Param param;
    RunRecords records;
#ifdef USEMPI
    // Every rank reads the input before MPI_Init; only the first reports
    // warnings. Errors stop every rank with the same message from rank 0.
    // An inheriting restart starts MPI first: rank 0 alone reads the frame
    // and sends the merged cfg to the others.
    std::optional<MpiSimulation> mpi;
    if (input_inherits_frame_cfg(argv[1])) mpi.emplace(param);
    const bool reads_frames = mpi ? mpi->is_root() : mpi_launcher_rank() == 0;
    std::streambuf* cout_buffer = std::cout.rdbuf();
    std::streambuf* cerr_buffer = std::cerr.rdbuf();
    if (!reads_frames) {
        std::cout.rdbuf(nullptr);
        std::cerr.rdbuf(nullptr);
    }
    get_input_parameters(argv[1], param, records, reads_frames,
                         mpi ? [&](const std::string& text) { return mpi->share_text(text); }
                             : std::function<std::string(const std::string&)>());
    std::cout.rdbuf(cout_buffer);
    std::cout.clear();
    std::cerr.rdbuf(cerr_buffer);
    std::cerr.clear();
    if (!mpi) mpi.emplace(param);
    if (!mpi->is_root()) return mpi->worker_loop();
#else
    get_input_parameters(argv[1], param, records);
#endif
    RunManifest run_manifest;   // outside the try block: the catch below ends in die(), which writes to it
    try {

    const BuildInfo build = probe_build_info();
    const CpuInfo cpu = probe_cpu_info(wait_policy_from_des);
    // Selects the offload device, so it must precede any compute.
    const DeviceInfo dev = init_offload_device();
    hold_stop_signals(false);
#ifdef USEMPI
    const Manifest manifest = compose_manifest(param, build, cpu, dev, &mpi->runtime_fields());
#else
    const Manifest manifest = compose_manifest(param, build, cpu, dev);
#endif
    if (param.sim.has_runtime_info_display)
        report_build_and_runtime_info(manifest);
    // An -acc=gpu binary cannot compute on the host (its managed allocations need a
    // device): stop here, not in the first Array2D with a bare exit 1.
    if (dev.acc_build && !dev.using_gpu) {
        std::cerr << "Error: this is an OpenACC (GPU) build and no usable device was "
                     "found; check CUDA_VISIBLE_DEVICES and ACC_DEVICE_TYPE, or run a "
                     "CPU build\n";
        die(EXIT_RUNTIME_RESOURCE);
    }

    //
    // run simulation
    //
#if defined(USEMPI) && defined(ACC)
    // Managed allocation must cover the container as well as its payloads:
    // OpenACC kernels access nested vectors and Array2D objects through var.
    static Variables& var = *new Variables{};
#else
    static Variables var; // declared as static to silence valgrind's memory leak detection
#endif
#ifdef USEMPI
    var.mpi = &*mpi;
#endif
    init_var(param, var);

    var.output = new Output(param, records, build, cpu, dev, var.func_time.start_time,
                  (param.sim.is_restarting) ? param.sim.restarting_from_frame : 0);

    MonitorCheckpoint monitor_checkpoint_state;  // filled by restart()
    std::cout << '\n';   // the start report above, "Initializing mesh and field data..." below
    if (! param.sim.is_restarting) {
        init(param, var);
        var.info_display_next_step = param.sim.info_display_step_interval;
    }
    else {
        // The serpentinization grid is not built here: restart() restores it
        // or leaves var.vtopo null (see the gate there).
        restart(param, var, monitor_checkpoint_state);
    }
    if (param.bc.vbc_z1 == 8)
        validate_platen_constraints(param, var);

    // The real run starts here. The setup above writes no file, so a failed one leaves the
    // output of an earlier run as it is.
    create_output_directory(param.sim.modelname);
    start_manifest(run_manifest, param, manifest, var);
    var.output->start_run();
    catch_stop_signals();
    EarlyStop stop;

    bool adjusted = false;
    if (! param.sim.is_restarting) {
        if (param.ic.isostasy_adjustment_time_in_yr > 0) {
            isostasy_adjustment(param, var, stop);
            if (!stop.stopped_by.empty()) end_in_adjustment(run_manifest, stop);
            adjusted = true;
        }

        // Option 13: record the inflow walls' columns (detect_side_profile) after mesh and markers
        // exist and before the initial checkpoint. A restart reads the checkpointed ones instead.
        if (param.mesh.remeshing_option == 13) {
            const double t_now = var.time / YEAR2SEC;
            uint bits = 0;
            for (int t = 0; t < NSIDEWALL; ++t)
                if (side_wall_vbc_is_inflow(param.bc, t, t_now)) bits |= SIDEWALL_FLAG[t];
            if (bits)
                detect_side_profile(param, var, bits);
        }

        // Build the serpentinization grid (mat.phase_change_option 3 with
        // mat.has_serpentinization) up front rather than at the first
        // phase_changes step.  Built after isostasy adjustment so the
        // bounding box sees the settled mesh.
        build_serpentinization_grid(param, var);
    }

#ifdef HAS_GOSPL_CPP_INTERFACE
    // Initialize GoSPL driver if surface process option is 11
    // This runs for both fresh starts and restarts
    if (param.control.surface_process_option == 11) {
        std::cout << "Initializing GoSPL driver for surface process option 11..." << std::endl;
        var.gospl_driver = new GoSPLDriver();
        
        // Step 1: Initialize Python/gospl_extensions (needed for generate_mesh)
        if (!var.gospl_driver->init_python()) {
            die(EXIT_RUNTIME_GOSPL, "failed to initialize Python for GoSPL");
        }
        
        // Step 2: Generate GoSPL mesh from DynEarthSol surface nodes (or reuse existing on restart)
        std::string mesh_file = "gospl_mesh.npz";
        bool reuse_mesh = false;
        
        if (param.sim.is_restarting) {
            // Only check for existing mesh when restarting
            std::ifstream mesh_check(mesh_file);
            reuse_mesh = mesh_check.good();
            mesh_check.close();
        }
        
        if (reuse_mesh) {
            std::cout << "Restarting: Found existing GoSPL mesh file: " << mesh_file << ". Reusing it." << std::endl;
        } else {
            std::cout << "Generating new GoSPL mesh..." << std::endl;
            std::vector<double> x_coords;
            std::vector<double> y_coords;
            
            for (int i = 0; i < var.nnode; ++i) {
                if ((*var.bcflag)[i] & BOUNDZ1) {  // Top surface nodes
                    x_coords.push_back((*var.coord)[i][0]);
#ifdef THREED
                    y_coords.push_back((*var.coord)[i][1]);
#else
                    y_coords.push_back(0.0);  // 2D case
#endif
                }
            }
            
            if (!x_coords.empty()) {
                var.gospl_driver->generate_mesh(x_coords, y_coords, mesh_file,
                                                param.control.gospl_mesh_resolution,
                                                param.control.gospl_mesh_perturbation,
                                                param.control.gospl_mesh_padding);
            }
        }
        
        // Step 3: Initialize GoSPL model (loads the mesh)
        if (var.gospl_driver->initialize(param.control.surface_process_gospl_config_file)) {
            std::cout << "GoSPL driver successfully initialized with config: " 
                      << param.control.surface_process_gospl_config_file << std::endl;
            // Suppress verbose output from GoSPL
            var.gospl_driver->set_verbose(false);
            // Set coupling frequency from config (default: 1 = every step)
            var.gospl_driver->coupling_by_time   = (param.control.gospl_coupling_mode == "time");
            var.gospl_driver->coupling_frequency = param.control.gospl_coupling_frequency;
            var.gospl_driver->coupling_interval_in_yr  = param.control.gospl_coupling_interval_in_yr;
            var.gospl_driver->velocity_coupling  = param.control.gospl_velocity_coupling;
            if (var.gospl_driver->coupling_by_time)
                std::cout << "GoSPL coupling mode: every " << var.gospl_driver->coupling_interval_in_yr << " yr"
                          << (var.gospl_driver->velocity_coupling ? " [velocity coupling enabled]" : "") << std::endl;
            else
                std::cout << "GoSPL coupling mode: every " << var.gospl_driver->coupling_frequency << " step(s)"
                          << (var.gospl_driver->velocity_coupling ? " [velocity coupling enabled]" : "") << std::endl;
        } else {
            die_error(EXIT_RUNTIME_GOSPL, "failed to initialize the GoSPL driver with config ",
                      param.control.surface_process_gospl_config_file);
        }
        catch_stop_signals();   // GoSPL starts PETSc, which with MPICH takes SIGTERM
    }
#endif

    // Publish and monitor the accepted initial state, not the pre-equilibrium
    // candidate. The first checkpoint therefore records initialization as done.
    if (param.bc.vbc_z1 == 8)
        apply_platen_velocity(param, var, *var.vel);
#ifdef USEMPI
    mpi->attach(var);
#endif
    if (param.ic.has_body_force_adjustment && !var.initial_equilibrium_done) {
        if (param.control.has_PT) {
            require_pt_convergence(param, var, run_initial_equilibrium_pt(param, var));
            var.last_step_dt = var.dt;
            adjusted = true;
        }
    }
    var.initial_equilibrium_done = true;
    param.ic.has_body_force_adjustment = false;

    if (!param.sim.is_restarting && param.control.fluid_mass_option == 1)
        initialize_fluid_content(param,var);

    int64_t init_time = get_nanoseconds() - var.func_time.start_time;
    // Initiate already holds the surface processes of an isostasy adjustment.
    var.func_time.surface_time = 0;
    var.nsurface = 0;

    // Before the first frame, so that its checkpoint, frame 0 included, holds the
    // damping state; a restart keeps the values it read.
    init_highpass_damping(param, var);

    // Before the frame: the frame holds the monitor point state.
    monitor_initialize(param, var, monitor_checkpoint_state);
    initialize_local_steps(param,var);
    if (adjusted) end_stage(run_manifest, "first_frame");
    else skip_stage(run_manifest, "first_frame");
    // A restart rewrites the frame it read.
    var.output->write_exact(var, var.checkpoint_stage);
    end_stage(run_manifest, "time_loop");

    if (!var.output_schedule_restored) {
        var.output_start_time = var.reference_frame_time;
        var.output_start_step = var.steps;
        var.output_next_regular_frame = 1;
    }
    // The disabled-time sentinel must not overflow into a PT checkpoint clock.
    const double reference_interval_in_yr = param.sim.output_time_interval_in_yr == std::numeric_limits<double>::max()
        ? 0 : param.sim.output_time_interval_in_yr;
    var.reference_frame_time = var.output_start_time + reference_interval_in_yr * YEAR2SEC;
    int next_regular_frame = var.output_next_regular_frame;
    if (!param.control.use_global_velocity_scaling)
        var.reference_frame_time = var.output_start_time +
            next_regular_frame * reference_interval_in_yr * YEAR2SEC;

    // The rest of a restart step at a quality check, in time-loop order: the remesh stage (which a
    // frame written after the remesh already holds), then the progress line's next step.
    if (param.sim.is_restarting && var.steps % param.mesh.quality_check_step_interval == 0) {
        if (var.steps > 0 && var.checkpoint_stage != checkpoint_after_remesh)
            remesh_if_needed(param, var, var.checkpoint_stage == checkpoint_before_remesh);
        if (var.steps >= var.info_display_next_step)
            var.info_display_next_step = var.steps + param.sim.info_display_step_interval;
    }

    const bool local_steps = local_mechanics_steps(param);
    array_t wave_displacement;
    const int first_step = var.steps;  // a restart resumes the step count
    ShearHeatReport heat_report;
    HydraulicStep hydraulic_step;
    const bool finite_density = param.control.fluid_mass_option == 1;

    std::cout << "Starting simulation...\n";
    std::cout << "  Showing model progress every "
              << param.sim.info_display_step_interval
              << " steps.\n";

    // A run ends at sim.max_steps or on the first step past sim.max_time_in_yr; with
    // sim.is_waiting_for_full_window, on the first step from there on where a frame may come.
    // A restart from a run's last frame runs no step. An early stop comes before all of them.
    const auto continues = [&param, &stop]() {
        if (!stop.stopped_by.empty()) return false;
        const bool within = var.steps < param.sim.max_steps &&
                            var.time <= param.sim.max_time_in_yr * YEAR2SEC;
        return within || (param.sim.is_waiting_for_full_window && !output_allowed(param, var));
    };
    StepClock clock = start_step_clock(var);
    while (continues()) {
        PROFILE_RANGE_DETAIL("dynearthsol");
#ifdef NPROF_DETAIL
        nvtxRangePush("kernel");
#endif
        mark_due(field_table::STEP, param, var);
        const double step_start_time = var.time;
        var.steps ++;
        var.time += var.dt;
        if (has_temperature_transport(param) && !finite_density)
            update_temperature(param, var, *var.temperature, *var.tmp_result);
        hydraulic_step.begin(param,var);
        const bool correct_motion_after_flow = finite_density && !param.control.has_PT;

        if (!finite_density && param.control.has_hydraulic_diffusion && hydraulic_mean_stress_source(param))
            update_old_mean_stress(param, var, *var.stress, *var.old_mean_stress);

        // Before the mechanics, whose update_stress() reads the eigenstrain, and after
        // refresh_materials(), whose shear moduli the band's moment report reads.
        if (param.source.slip_option != 0)
            prepare_prescribed_slip(param, var, step_start_time);

        if (param.control.has_PT) {
            require_pt_convergence(param, var, run_physical_step_pt(param, var, &hydraulic_step));
        } else {
            run_physical_step_explicit(param, var, correct_motion_after_flow,wave_displacement);
        }

        // One physical commit, after acceptance; PT trials never deposit energy.
        accumulate_shear_heat(var, heat_report);
        if (!heat_report.reported) heat_report.warn(var.steps);

        if (param.control.has_hydraulic_diffusion && !hydraulic_strain_form(param) && !finite_density)
            update_pore_pressure(param, var, *var.ppressure, *var.pending_pressure_drop, *var.ntmp, *var.tmp_result, *var.stress, *var.old_mean_stress);

        if (!finite_density)
            update_porosity(param,var);

        const bool slow_step = var.steps % slow_updates_interval == 0;
        // phase_changes() converts nothing with one material or option 0.
        const bool phase_change_step = slow_step && param.mat.nmat > 1 &&
                                       param.mat.phase_change_option != 0;
        if (phase_change_step) {
            // Before update_mesh(): its compute_mass() then sees the converted
            // composition, for the next step and for a restart from this step,
            // which rebuilds the masses from it.
            double_vec before;
            if (var.mat->has_partial_saturation) {
                before.resize(std::size_t(var.nelem) * var.mat->nmat);
                for (int e = 0; e < var.nelem; ++e)
                    for (int m = 0; m < var.mat->nmat; ++m)
                        before[std::size_t(e) * var.mat->nmat + m] = var.mat->material_weight(e, m);
            }
            phase_changes(param, var);
            if (var.mat->has_partial_saturation) check_saturation_phase_change(var, before);
#ifdef USEMPI
            if (!var.mpi || !var.mpi->distributed())
#endif
                refresh_materials(var);
        }

        // Objective rotation still belongs to the current physical step, even
        // if the update below selects var.dt for the next step.
        const double rotation_dt = var.dt;
        var.last_step_dt = var.dt;   // the frame's plastic strain rate divides by it
        const bool update_inertia = param.control.use_global_velocity_scaling ||
            (!param.control.has_moving_mesh && param.control.rsf_dtheta_max > 0.0);
        const bool centered_motion = var.local_step.centers_velocity(param.control);
        if (!param.control.has_PT && !centered_motion) apply_vbcs(param, var, *var.vel);
        // After the boundary conditions, so the mean relaxes toward the velocity the step keeps.
        if (!centered_motion) update_highpass_mean(var);
        if (!param.control.has_moving_mesh) var.motion_dt = 0.0;
        // Whether this step already chose the next dt from the accepted state.
        bool dt_chosen = false;
        MeshUpdate mesh_update = {};
        if (param.control.has_moving_mesh) {
            mesh_update = update_mesh(param, var, finite_density ? &hydraulic_step : nullptr, local_steps);
            dt_chosen = !finite_density && param.control.use_global_velocity_scaling;
        }
        else if (!finite_density) {
            // A fixed mesh has no update_mesh() to rebuild the masses. compute_dt() comes first: it
            // measures the velocity from which compute_mass() scales the GVS mass.
            const bool pores_changed = phase_change_step || var.pore_strain;
            if (update_inertia) {
                var.dt = compute_dt(param, var, nullptr, local_steps);
                dt_chosen = true;
            }
            if (update_inertia || pores_changed || masses_follow_state(param))
                compute_mass(param, var, var.max_vbc_val, *var.volume_n,
                             *var.mass, *var.tmass, *var.nodal_pressure_storage, *var.ymass,
                             *var.tmp_result, pores_changed);
        }
        if (var.pore_strain && !finite_density && !dt_chosen) {
            var.dt = compute_dt(param, var, nullptr, local_steps);
            dt_chosen = true;
        }
        if (finite_density) {
            if (!mesh_update.flow_advanced_before_surface_diffusion)
                hydraulic_step.advance(param,var);
            if (correct_motion_after_flow) {
                if (param.control.is_using_mixed_stress)
                    NMD_stress(var, *var.stress, *var.ntmp, *var.etmp,
                               param.mat.is_plane_strain ? var.stressyy : nullptr);
                update_explicit_motion(param, var, wave_displacement, /*after_flow=*/true);
                if (centered_motion) update_highpass_mean(var);
            }
            prepare_next_coupled_step(param, var, hydraulic_step, local_steps);
            dt_chosen = true;
        }

        // Rebuild the serpentinization grid at each quality check. Markers of
        // markersets[0] are added or removed only by the surface processes in
        // update_mesh() above, under this same step test, and by a remesh, which
        // builds the grid at its end. So the grid always indexes every marker,
        // and it does not go stale in a run that seldom remeshes. A checkpoint
        // holds the grid the run reads.
        if (var.steps % param.mesh.quality_check_step_interval == 0 && uses_serpentinization_grid(param)) {
            // The grid serves the phase changes; timed with them.
            ScopedTimer timer(var.func_time.phase_change_time);
#ifdef USEMPI
            if (var.mpi) var.mpi->collect(var);
#endif
            build_serpentinization_grid(param, var);
        }

        // elastic stress/strain are objective (frame-indifferent)
        if (param.mat.rheol_type & MatProps::rh_elastic)
            rotate_stress(var, *var.stress, *var.strain, rotation_dt);

        // Drain the async rotate_stress: the monitor and the slow-step updates below read
        // stress and strain on the host.
        #pragma acc wait
        monitor_write_if_due(param, var);

        const bool new_ti_limit = mesh_update.surface_material_changed && sediment_limits_dt(param);
        const bool refresh_local = needs_local_step_refresh(param, var);
        if ((slow_step || new_ti_limit || refresh_local) && !dt_chosen)
            var.dt = compute_dt(param, var, nullptr, local_steps);

        #pragma acc wait

#ifdef NPROF_DETAIL
        nvtxRangePop();
#endif

        if (param.sim.is_outputting_averaged_fields)
            var.output->average_fields(var);

        if (var.earthquake) update_earthquake_tracking(param, var);

        // Not on a run's own last step, which ends it as planned.
        if (continues()) check_early_stop(param, var, clock, stop);

        if (param.control.use_global_velocity_scaling) {
            handle_ats_output(param, var, *var.output, next_regular_frame);
        } else {
            if (regular_output_is_due(param, var, next_regular_frame, false)) {
                // A step frame held back past later targets (averaged output) counts them too.
                int following = next_regular_frame + 1;
                if (param.sim.output_step_interval != std::numeric_limits<int>::max())
                    following = std::max(following, static_cast<int>(
                        (var.steps - var.output_start_step) / param.sim.output_step_interval + 1));
                var.output_next_regular_frame = following;
                var.output->write(var);

                next_regular_frame = following;
                var.reference_frame_time = var.output_start_time +
                    next_regular_frame * reference_interval_in_yr * YEAR2SEC;

            }
        }
        // The last step's frame, before its remesh, off the schedule: the next regular frame
        // stays due for a restart with larger limits.
        if (!continues() && var.output->last_frame_step() != var.steps)
            var.output->write(var);
        // A restart from this frame does the remesh of the step.
        if (!stop.stopped_by.empty()) break;

        if (var.steps % param.mesh.quality_check_step_interval == 0) {
            double min_quality = remesh_if_needed(param, var);

            if (var.steps >= var.info_display_next_step) {
                heat_report.warn(var.steps);
                int64_t now_ns = get_nanoseconds();
                std::cout << "              Step = " << var.steps
                    << ", time = " << std::scientific << std::setprecision(5)
                    << var.time / YEAR2SEC << " yr"
                    << ", vmax = " << var.max_global_vel_mag << " m/s";
                if (param.control.has_moving_mesh && min_quality < 1.0)
                    std::cout << ", min_q = " << std::fixed << std::setprecision(4) << min_quality;
                std::cout << ", wt = ";
                print_time_ns(now_ns - var.func_time.start_time);
                std::cout << "\n";
#ifdef HAS_GOSPL_CPP_INTERFACE
                if (var.gospl_driver != nullptr)
                    var.gospl_driver->print_coupling_summary();
#endif


                var.info_display_next_step = var.steps + param.sim.info_display_step_interval;
            }
        }

    }

    end_stage(run_manifest, "");
    if (!stop.stopped_by.empty()) {
        stop.message = restart_obstacle(param, var);
        stop.code = stop.message.empty() ? EXIT_STOPPED_EARLY : EXIT_STOPPED_NO_RESTART;
        if (stop.code == EXIT_STOPPED_EARLY) stop.restart_frame = var.output->last_frame();
    }
    heat_report.warn(var.steps);

#ifdef HAS_GOSPL_CPP_INTERFACE
    // Report the coupling events since the last progress line, if any.
    if (var.gospl_driver != nullptr && var.gospl_driver->summary_events > 0)
        var.gospl_driver->print_coupling_summary();
#endif

    monitor_finalize();

    // Before end() deletes the Output that keeps the run's peak.
    const double peak_rss_gib = var.output->update_peak_rss_gib();

    // at end of code, clean up lost memory reported by valgrind
    end(var);

    std::cout << "Ending simulation.\n";
    int64_t duration_ns = get_nanoseconds() - var.func_time.start_time;
    int64_t computation_time = duration_ns - var.func_time.remesh_time - var.func_time.output_time
        - var.func_time.phase_change_time - var.func_time.surface_time - init_time;

    std::cout << "Time summary...\n  Execute : ";
    print_time_ns(duration_ns);
    std::cout << "\n  Initiate: ";
    print_time_ns(init_time);
    std::cout << " (" <<  std::setw(5) << std::fixed << std::setprecision(2) << std::setfill(' ')
        << 100.*init_time/duration_ns << "%)\n";
    std::cout << "  Compute : ";
    print_time_ns(computation_time);
    std::cout << " (" <<  std::setw(5) << std::fixed << std::setprecision(2) << std::setfill(' ')
        << 100.*computation_time/duration_ns << "%)";
    const int steps_taken = var.steps - first_step;
    if (steps_taken > 0)
        std::cout << "/ " << steps_taken << " = " << std::setprecision(6)
            << computation_time * 1.e-9 / steps_taken << " s/step";
    std::cout << "\n";
    if (var.nremesh > 0) {
        double remesh_time_avg = var.func_time.remesh_time * 1.e-9 / var.nremesh;
        std::cout << "  Remesh  : ";
        print_time_ns(var.func_time.remesh_time);
        std::cout << " (" <<  std::setw(5) << std::fixed << std::setprecision(2) << std::setfill(' ')
            << 100.*var.func_time.remesh_time/duration_ns << "%)/ " << var.nremesh
            << " = " << std::setprecision(2) << remesh_time_avg << " s/remesh\n";
    }
    // The serpentinization grid counts here even without a phase change.
    if (var.nphasechange > 0 || var.func_time.phase_change_time > 0) {
        std::cout << "  PhaseChg: ";
        print_time_ns(var.func_time.phase_change_time);
        std::cout << " (" <<  std::setw(5) << std::fixed << std::setprecision(2) << std::setfill(' ')
            << 100.*var.func_time.phase_change_time/duration_ns << "%)";
        if (var.nphasechange > 0) {
            double phase_change_time_avg = var.func_time.phase_change_time * 1.e-9 / var.nphasechange;
            std::cout << "/ " << var.nphasechange
                << " = " << std::setprecision(6) << phase_change_time_avg << " s/call";
        }
        std::cout << "\n";
    }
    if (var.nsurface > 0) {
        double surface_time_avg = var.func_time.surface_time * 1.e-9 / var.nsurface;
        std::cout << "  Surface : ";
        print_time_ns(var.func_time.surface_time);
        std::cout << " (" <<  std::setw(5) << std::fixed << std::setprecision(2) << std::setfill(' ')
            << 100.*var.func_time.surface_time/duration_ns << "%)/ " << var.nsurface
            << " = " << std::setprecision(6) << surface_time_avg << " s/call\n";
    }
    if (var.noutput > 0) {
        double output_time_avg = var.func_time.output_time * 1.e-9 / var.noutput;
        std::cout << "  Output  : ";
        print_time_ns(var.func_time.output_time);
        std::cout << " (" <<  std::setw(5) <<  std::fixed << std::setprecision(2) << std::setfill(' ')
            << 100.*var.func_time.output_time/duration_ns << "%)/ " << var.noutput
            << " = " << std::setprecision(2) << output_time_avg << " s/output\n";
#ifdef HAS_GOSPL_CPP_INTERFACE
        // Clean up GoSPL driver if it was created
        if (var.gospl_driver != nullptr) {
            std::cout << "Cleaning up GoSPL driver..." << std::endl;
            delete var.gospl_driver;
            var.gospl_driver = nullptr;
        }
#endif
    }

    write_manifest_end(run_manifest, param, stop, steps_taken,
                       duration_ns, init_time, computation_time, peak_rss_gib);
#ifdef USEMPI
    mpi->report();
#endif
    if (stop.code != EXIT_OK) {
        std::cout << std::flush;
        std::cerr << "[DES exit " << int(stop.code) << "] " << exit_category(stop.code) << ": " << stop.stopped_by
                  << ". ";
        if (stop.restart_frame >= 0) std::cerr << "Restart from frame " << stop.restart_frame << " to go on.\n";
        else std::cerr << stop.message << '\n';
    }
    return stop.code;
    } catch (const std::bad_alloc&) {
#ifdef USEMPI
        die(EXIT_RUNTIME_RESOURCE, "allocation failed on MPI rank zero");
#else
        die(EXIT_RUNTIME_RESOURCE, "allocation failed: the run needs more memory than it got");
#endif
#ifdef USEMPI
    } catch (const std::exception& error) {
        std::cerr << "MPI rank zero: " << error.what() << '\n';
        die(EXIT_INTERNAL_UNREACHABLE, "exception while MPI workers are active");
#endif
    }
}
