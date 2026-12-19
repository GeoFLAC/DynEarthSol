#include <algorithm>
#include <cassert>
#include <iostream>
#include <limits>
#include <memory>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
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
#include "compaction_flow.hpp"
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
    var.just_remeshed = false;
    var.mmg_size_trigger_last_n = -1;
    var.mmg_size_trigger_warned = false;
    var.mmg_metric_scale = 1.0;
    var.noutput = 0;
    var.nphasechange = 0;
    var.nsurface = 0;
    var.func_time.output_time = 0;
    var.func_time.remesh_time = 0;
    var.func_time.phase_change_time = 0;
    var.func_time.surface_time = 0;
    var.func_time.start_time = get_nanoseconds();
    var.init_elem_size_n = new double_vec(0);
    var.refined_elem_size_n = new double_vec(0);
    var.reference_frame_time = 0.0;
    var.output_start_time = 0.0;
    var.output_start_step = 0;
    var.output_next_regular_frame = 1;
    var.output_schedule_restored = false;
    var.checkpoint_stage = checkpoint_regular;
    // fixed_dt returns before compute_dt fills these diagnostics. Initialize
    // them explicitly for heap-backed GPU state as well as static CPU state.
    var.max_global_vel_mag = 0.0;
    var.global_dt_min = 0.0;
    var.dt_cf = std::numeric_limits<double>::max();   // set by compute_dt when compaction-flow is on
    var.dt_cf_diff = var.dt_cf_rate = var.dt_cf;
    var.mass_vel_mag = 0.0;   // set at every compute_mass call site (see parameters.hpp)
    var.dt_elastic_ref = 0.0;   // control.dt_collapse_factor: unchecked until an interval closes
    var.dt_elastic_win_min = std::numeric_limits<double>::max();
    // Background McKenzie compaction length delta_c (at phi0); depends only on param, so set it once
    // here (runs before both init() and restart()). Consumers: cf_delta_c_bg (compaction_flow.cxx).
    var.delta_c_bg = param.control.is_compaction_flow()
        ? background_compaction_length(param) : 0.0;
    // Bulk-yield guard echo (doc/dev/compaction-flow-yp-pair.md): Lambda_Y compares the
    // pore-collapse cap to the natural compaction-pressure scale Delta_rho*g*delta_c -- below ~1
    // the cap clips the background porosity-wave dynamics, not just localized pore collapse.
    if (param.mat.has_bulk_yield && param.mat.pore_collapse_yield > 0.0 && var.delta_c_bg > 0.0) {
        // |drho| so the three channeling diagnostics stay on one scale: a raw negative drho flips
        // lambda_y's sign and fires the warning below unconditionally.
        const double drho = std::abs(
              param.mat.rho0[param.mat.mattype_ref >= 0 ? param.mat.mattype_ref : 0]
            - cf_rho_f(param));
        const double lambda_y = param.mat.pore_collapse_yield
                              / (drho * param.control.gravity * var.delta_c_bg);
        std::printf("has_bulk_yield: Lambda_Y = Y_c/(drho*g*delta_c) = %.3g "
                    "(Y_c = %.3g Pa, delta_c = %.3g m)\n",
                    lambda_y, param.mat.pore_collapse_yield, var.delta_c_bg);
        // The pair owns the free-surface band (validate_parameters ties has_bulk_yield to
        // compaction_yp_pair), whose datum P_y0 = (1-phi)(ref_pressure - pf_hyd) is of order Y_c at
        // Lambda_Y ~ 1. With Y_c far below the tensile datum pe_lo = (1-phi)(tau_II - sigma_T), the
        // clamp's two branches tile the real line: it fires every substep and the datum chatters.
        // DEV(tried, 2026-07-30): cf-evp-2d.cfg at Lambda_Y = 0.027 chattered: an 8x rougher
        //   free surface (doc/dev/compaction-flow.md, bulk-yield-band-chatter).
        if (lambda_y < 1.0)
            std::fprintf(stderr, "Warning: mat.has_bulk_yield on the pair's free-surface band: "
                         "Lambda_Y = %.3g < 1 -- Y_c sits "
                         "far below the free-surface band's tensile datum, so the bulk-yield clamp "
                         "fires on every band element every substep and its datum chatters between "
                         "the two branches (measured: 2x the near-surface porosity roughness and an "
                         "8x rougher free surface). Set mat.pore_collapse_yield = 0, or raise it above "
                         "drho*g*delta_c = %.3g Pa.\n",
                         lambda_y, drho * param.control.gravity * var.delta_c_bg);
    }

    for (int i=0;i<nbdrytypes;++i)
        var.bfacets[i] = new int_pair_vec;
    for (int i=0;i<nbdrytypes;++i)
        var.bnodes[i] = new int_vec;
    var.bnormals = new array_t(nbdrytypes);

    if (param.control.characteristic_speed == 0)
        var.max_vbc_val = find_max_vbc(param.bc, param.control.vbc_fallback);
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


// Defined after init().
static void init_fields(const Param& param, Variables& var);
static void refine_initial_mesh_to_melt(const Param& param, Variables& var);


void init(const Param& param, Variables& var)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    std::cout << "Initializing mesh and field data...\n";

    gwb_build(param);   // ic options 936 query the world from meshing on
    create_new_mesh(param, var);
    create_boundary_flags(var);
    create_boundary_nodes(var);
    create_datum_columns(param, var);
    validate_stress_remap_boundaries(param, var);
    create_boundary_facets(var);
    create_support(var);
    if (param.control.is_compaction_flow())
        create_face_neighbors(var);
    // create_neighbor(var);
    create_elemmarkers(param, var);
    create_markers(param, var);

    allocate_variables(param, var);

    create_top_elems(var);
    create_surface_info(param,var,var.surfinfo);

    for(int i=0; i<var.nnode; i++)
        for(int d=0; d<NDIMS; d++)
            (*var.coord0)[i][d] = (*var.coord)[i][d];

    compute_volume(*var.coord, *var.connectivity, *var.volume);
    // consumers in init: initial_compaction_flow_state
    update_elem_centroid(var, *var.coord_e);

    #pragma acc wait

    *var.volume_old = *var.volume;
    // Seed of the NMD reference volume V_ref; the rule that moves it: the drift block in main().
    *var.vol_ref = *var.volume;
    // Must precede apply_vbcs: it is the only writer of edge_vec/edge_slot, which
    // apply_vbcs reads for any node on two boundaries at once.
    create_boundary_normals(param, var, *var.bnormals, var.edge_vec, var.edge_slot);
    if (param.control.is_compaction_flow()) {
        apply_vbcs(param, var, *var.vel_s);
        adjust_mixture_velocity(var, *var.vel);
    } else
        apply_vbcs(param, var, *var.vel); // Global-velocity scaling needs boundary conditions before compute_mass.
    // compute_dt and compute_mass run at the END of init_fields(): they read rho(e), a function of
    // var.temperature, elemmarkers and var.porosity, which the initial_* calls there are the
    // first to write.
    init_fields(param, var);

    // After compute_mass: it fills var.volume_n, which this divides by.
    initialize_elem_size_n(var, *var.init_elem_size_n);
    // No refinement reached yet; the wait covers initialize_elem_size_n's async node kernel.
    #pragma acc wait
    *var.refined_elem_size_n = *var.init_elem_size_n;
    if (param.mesh.mmg_remesh_phi_trigger)
        refine_initial_mesh_to_melt(param, var);   // its melt targets scale the size hint frozen above
    gwb_release();   // the initial fields are set: nothing queries the world after this
    snapshot_melt_excess(param, var);

    report_mesh_info(var, "initial");
}


// The field initial conditions on the current mesh, temperature through mass. Re-runnable: the initial melt
// refinement calls it again on the refined mesh at t = 0, so it first returns to the fresh allocation (a no-op
// there) every field the ICs read before writing or write only in part: temperature_option 0's diffusivity
// reads element 0's T and phi, the gravity lithostat writes only the normal stress and strain components,
// option 3 accumulates the radiogenic source, the weak zone writes plstrain only inside the zone, and the
// viscosity (and step 1's shear heating) reads the strain rate a remesh with output recomputes.
static void init_fields(const Param& param, Variables& var)
{
    std::fill(var.temperature->begin(), var.temperature->end(), 0.0);
    if (param.porosity_is_melt()) std::fill(var.porosity->begin(), var.porosity->end(), 0.0);
    std::fill_n(var.stress->data(), var.stress->num_elements(), 0.0);
    std::fill_n(var.strain->data(), var.strain->num_elements(), 0.0);
    std::fill(var.stressyy->begin(), var.stressyy->end(), 0.0);
    std::fill_n(var.strain_rate->data(), var.strain_rate->num_elements(), 0.0);
    std::fill(var.radiogenic_source->begin(), var.radiogenic_source->end(), 0.0);
    std::fill(var.plstrain->begin(), var.plstrain->end(), 0.0);

    // temperature should be init'd before stress and strain
    initial_temperature(param, var, *var.temperature, *var.radiogenic_source, var.bottom_temperature, *var.markersets[0], *var.elemmarkers, *var.markers_in_elem);
    validate_temperature_bcs(param, var, var.temperature);
    if (var.old_temperature) *var.old_temperature = *var.temperature;
    // Use the final initial material classification to seed the pore fraction.
    if (var.mat->refresh_elem_cache()) initialize_porosity(param, var);
    if (var.plastic_porosity)
        for (int e = 0; e < var.nelem; ++e) (*var.plastic_porosity)[e] = var.mat->phi0(e);
    validate_hydraulic_boundaries(param, var);
    {
        SurfaceReference surface;
        surface.build(param, var);
        update_ref_pressure_e(param, var, surface, *var.ref_pressure_e);
        // A free-normal side wall is supported by the reference the interior starts on, kept
        // under gravity whether or not a wall is free, as a restart may free one.
        if (param.control.gravity != 0) {
            delete var.side_reference;   // init_fields reruns after the initial melt refinement
            var.side_reference = new SurfaceReference(std::move(surface));
        }
    }
    // Optional Gaussian melt-fraction blob (circle/sphere) IC; self-gated on porosity_blob_amplitude.
    initial_porosity_blob(param, var, *var.porosity);
    initial_stress_state(param, var, *var.stress, *var.stressyy, *var.old_mean_stress, *var.strain, var.compensation_pressure);
    // initial_stress_state_1d_load(param, var, *var.stress, *var.stressyy, *var.old_mean_stress, *var.strain, var.compensation_pressure);
    if (param.control.has_hydraulic_diffusion) {
        initial_hydrostatic_state(param, var, *var.ppressure, *var.dppressure);
        if (param.mat.rheol_type == MatProps::rh_viscous) {
            // The viscous law reconstructs total mean stress as K*eps_v - alpha*p.
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
            for (int e = 0; e < var.nelem; ++e) {
                if (!hydraulic_element(*var.mat, e)) continue;
                const auto pressure = element_pressure<false>(var, e, *var.ppressure,
                                                              *var.dppressure, false, true);
                const double effective = (*var.old_mean_stress)[e] + var.mat->alpha_biot(e)*pressure.equivalent;
                const double normal_strain = effective / var.mat->bulkm(e) / NDIMS;
                for (int d = 0; d < NDIMS; ++d) (*var.strain)[e][d] = normal_strain;
            }
        }
    }
    if(param.control.is_compaction_flow()) {
        initial_compaction_flow_state(param, var, *var.fluid_pressure);
        // Fixed-stress rate coupling: seed the lagged trace from the initial (lithostatic)
        // stress so the first step's rate increment is exactly zero.
        #pragma omp parallel for default(none) shared(var)
        for (int e = 0; e < var.nelem; ++e)
            (*var.cf_ps_old)[e] = -trace((*var.stress)[e]) / NDIMS;
        // Sequential-coupling strength (Kim, Tchelepi & Juanes 2011, CMAME 200:2094-2116 and
        // 200:1591-1606): a drained-type split is stable only where tau_c = alpha^2*M/K_c <= 1,
        // independent of dt. Printed at alpha = 1 with the legacy storage
        // (M = 1/S_sigma, K_c = K + 4G/3).
        {
            double tc_min = 1e300, tc_max = 0.0, tc_sum = 0.0; long n_super = 0;
            for (int e = 0; e < var.nelem; ++e) {
                const double K_e = var.mat->bulkm(e), G_e = var.mat->shearm(e);
                const double M = 1.0 / cf_storage_legacy((*var.porosity)[e],
                                                          cf_beta_f(param),
                                                          var.mat->alpha_biot(e), K_e);
                const double tc = M / (K_e + 4.0 * G_e / 3.0);
                tc_min = std::min(tc_min, tc); tc_max = std::max(tc_max, tc);
                tc_sum += tc; if (tc > 1.0) ++n_super;
            }
            std::printf("compaction-flow coupling strength tau_c = M/(K+4G/3), LEGACY storage%s: "
                        "min %.3f  mean %.3f  max %.3f;  tau_c > 1 (drained-split "
                        "unstable) in %ld/%d elements\n",
                        param.control.compaction_yp_pair
                            ? " (diagnostic only -- this run is PAIR mode, whose implicit "
                              "exchange does not use this split; Tier-2 R2-15)" : "",
                        tc_min, tc_sum / var.nelem, tc_max, n_super, var.nelem);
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

    // init viscosity
    #pragma omp parallel for default(none) shared(var)
    for (int e=0; e<var.nelem; ++e)
        (*var.viscosity)[e] = var.mat->visc(e);

    initialize_fluid_content(param,var);
    // Assemble mass after initial_temperature() and refresh_elem_cache().
    // rho(e), rhocp_mix(e) and the element cache read the initialized nodal temperatures,
    // marker counts and melt fraction; run earlier, tmass would be built at T = 0 K and phi = 0.
    // Initial isostasy can rebuild mass on a fixed mesh because it calls
    // update_mesh() ungated before the loop.
    place_sources(param, var);
    // Mass assembly uses the initialized density and the velocity scale from compute_dt.
    var.dt = compute_dt(param, var);
    var.last_step_dt = var.dt;
    compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass, *var.hmass, *var.ymass, *var.tmp_result);
    var.mass_vel_mag = var.max_global_vel_mag;   // record the cache this mass was built from
}


// mesh.mmg_remesh_phi_trigger: start the run on the melt-refined mesh, so the trigger only has to follow melt
// CHANGES. Each pass remeshes (R9 splits every element larger than mmg_size_trigger_ratio x its melt target) and
// re-runs the field ICs on the new mesh: t = 0 has no history to carry, and the remesh copied the coarse melt
// into the split elements. The IC re-evaluated on finer elements can lift a rim element over the onset, hence
// more than one pass; 3 is a guess (the smoke needed one). A pass that does not make the size trigger's headway
// (REMESH_PROGRESS_FRAC) ends it: the target is locally unreachable.
static void refine_initial_mesh_to_melt(const Param& param, Variables& var)
{
    int n_last = 0;
    for (int pass = 1; pass <= 3; ++pass) {
        const int n = count_melt_oversized(param, var);
        if (n == 0 || (pass > 1 && n > REMESH_PROGRESS_FRAC * n_last)) break;
        std::cout << "Initial melt refinement, pass " << pass << ": " << n << " element(s) larger than "
                  << param.mesh.mmg_size_trigger_ratio << "x their melt target.\n";
        remesh(param, var, 5);
        #pragma acc wait
        init_fields(param, var);   // also re-takes the R2 baseline from the re-evaluated weak zone
        n_last = n;
    }
    var.just_remeshed = false;   // the ICs were re-run, not interpolated: step 1 as after a fresh start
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
    if (count <= 0 || count != expected) return count;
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

// Revisions 1 and 2 hold the compaction-flow records under their earlier names.
static const char *no_compaction_flow(const Param &param)
{
    return param.control.is_compaction_flow()
        ? "its compaction-flow records have the names before revision 3" : nullptr;
}

static const char *revision1_refusal(const Param &param)
{
    if (const char *why = no_free_normal_side_wall(param)) return why;
    return no_compaction_flow(param);
}

// The earlier restart revisions that a restart reads, each with what the run's keys must allow
// (the function returns why they do not, or nullptr). Others need utils/convert_checkpoint.py.
struct AcceptedRevision {
    int revision;
    const char *(*refusal)(const Param &param);
};
static const AcceptedRevision accepted_revisions[] = {
    {1, revision1_refusal},
};

// Dies unless a restart of this run reads the file path, of restart revision rev.
static void check_restart_revision(const Param &param, const std::string &path, int rev)
{
    if (rev == RESTART_REVISION) return;
    for (const AcceptedRevision &a : accepted_revisions) {
        if (a.revision != rev) continue;
        if (const char *why = a.refusal(param))
            die_error(EXIT_IO_RESTART, path, " is of restart revision ", rev, ", and ", why,
                      ". Convert it with utils/convert_checkpoint.py.");
        return;
    }
    die_error(EXIT_IO_RESTART, "mismatching revision in HDF5 file ", path, "\n  Expect: ", FILE_REVISION,
              ".", RESTART_REVISION, "  Got: ", FILE_REVISION, ".", rev,
              "\n  utils/convert_checkpoint.py converts the checkpoint of an earlier revision.");
}

void restart(const Param& param, Variables& var, MonitorCheckpoint& monitor)
{
    std::cout << "Initializing mesh and field data from a checkpoint frame...\n";

    const std::string filename_save = frame_filename(param.sim.restarting_from_modelname, "save",
                                                     param.sim.restarting_from_frame);
    HDF5Input bin(filename_save.c_str());
    check_restart_revision(param, filename_save, bin.restart_revision());
    std::cout << "  Reading " << filename_save << "...\n";

    // A restart begins as after a regular step: the one-shot post-remesh strain-rate
    // smoothing stays off. The checkpoint stage below turns it on for a frame written after a remesh.
    var.just_remeshed = false;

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

    // Stress-convention guard, checked FIRST so the refusal beats any format mismatch the reads
    // below would hit: a pair restart needs stress diagonals the pair wrote under the
    // intrinsic-solid convention (evolve_pore_pressure). Tag absent = P_t stored; tag 0 = a
    // pair-off compaction-flow run wrote it, and a mode-switching restart would carry its (1-phi) P_e bias in.
    // Non-pair restarts are unchecked: every version stores the same meaning there.
    if (param.control.is_compaction_flow() &&
        param.control.compaction_yp_pair) {
        bool pair_written = false;
        if (bin.has_array("compaction_stress_conv")) {
            double conv = 0.0;
            bin.read_scalar(conv, "compaction_stress_conv");
            pair_written = (conv == 1.0);
        }
        if (!pair_written) {
            die_error(EXIT_IO_RESTART, "restarting a compaction_yp_pair run from a checkpoint whose "
                      "compaction_stress_conv tag is absent or 0 -- its stress diagonals were not written by the "
                      "pair under the intrinsic-solid convention (pre-Stage-1 checkpoint, or a pair-off "
                      "compaction-flow run) and P_e would restart biased by (1-phi). Restart from a pair-mode "
                      "checkpoint written by a current binary, or re-run.");
        }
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

    create_boundary_flags(var);
    create_boundary_nodes(var);
    create_datum_columns(param, var);
    validate_stress_remap_boundaries(param, var);
    create_boundary_facets(var);
    create_support(var);
    if (param.control.is_compaction_flow())
        create_face_neighbors(var);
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

    if (param.has_porosity() && !param.control.hydraulic_porosity_evolves() && bin.has_array("porosity")) {
        var.porosity = new double_vec(var.nelem);
        bin.read_array(*var.porosity, "porosity");
        if (!std::all_of(var.porosity->begin(), var.porosity->end(),
                         [](double phi) { return phi >= 0 && phi <= 1; }))
            die(EXIT_IO_RESTART, "Invalid porosity in the restart frame.");
    }
    // Preserve the pore structure even through a stage with zero dilation angles.
    const bool saved_structure = param.control.porosity_evolution_option == 1 &&
                                 bin.has_array("structural porosity");
    allocate_variables(param, var, saved_structure);
    var.init_elem_size_n->resize(var.nnode);
    var.refined_elem_size_n->resize(var.nnode);

    create_top_elems(var);
    create_surface_info(param,var,var.surfinfo);

    bin.read_array(*var.coord0, "coord0");

    // Misc. items
    {
        bin.read_scalar(var.time, "time_sec");
        bin.read_scalar(var.info_display_next_step, "info_display_next_step");
        bin.read_scalar(var.compensation_pressure, "compensation_pressure");
        bin.read_scalar(var.bottom_temperature, "bottom_temperature");
        bin.read_scalar(var.dt, "dt");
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
            // A continuous run smooths the strain rate on the step after a remesh.
            var.just_remeshed = (var.checkpoint_stage == checkpoint_after_remesh);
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
        // support is then built below the checkpoint's own surface, as for a frame of an accepted
        // earlier revision without the record (accepted_revisions), to the same bits.
        if (param.control.gravity != 0) {
            const bool direct = !bin.has_array("side wall support reference");
            if (direct && bin.restart_revision() == RESTART_REVISION)
                die_error(EXIT_IO_RESTART, filename_save, " holds no \"side wall support reference\", "
                          "as its run had no gravity. utils/convert_checkpoint.py adds an empty one: the "
                          "support is then built below this frame's surface.");
            double_vec packed(direct ? 0 : bin.rows("side wall support reference"));
            var.side_reference = new SurfaceReference;
            if (packed.empty()) {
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
        // NMD sub-patch drift (control.nmd_stab_modulus): the lagged derived value, written to
        // the save frame when the penalty is on. Restored whenever the frame carries it so the
        // first step is bit-deterministic (the state itself, V_ref, is read after
        // compute_volume below); the knob check needs it in either case.
        if (bin.has_array("vol drift")) {
            bin.read_array(*var.vol_drift, "vol drift");
            // The drift is only meaningful with the knobs that PRICE it. Changing either
            // across a restart re-prices (or, with the modulus off, dumps) the held penalty
            // stress in one step. Warn, not die: modulus 0 is the documented way to reproduce
            // runs without the penalty, and the deadband/modulus ablations need the switch. A
            // frame without these scalars cannot be checked, so it is assumed unchanged.
            double k_old = param.control.nmd_stab_modulus;
            double e0_old = param.control.nmd_stab_deadband;
            if (bin.has_array("nmd_stab_modulus"))
                bin.read_scalar(k_old, "nmd_stab_modulus");
            if (bin.has_array("nmd_stab_deadband"))
                bin.read_scalar(e0_old, "nmd_stab_deadband");
            if (k_old != param.control.nmd_stab_modulus ||
                e0_old != param.control.nmd_stab_deadband) {
                double dmax = 0.0;
                for (int e = 0; e < var.nelem; ++e)
                    dmax = std::max(dmax, std::fabs((*var.vol_drift)[e]));
                const double e0_min = std::min(e0_old, param.control.nmd_stab_deadband);
                if (dmax > e0_min)
                    std::cerr << "Warning: restart changes the NMD penalty knobs against a "
                              << "live drift state (max|vol_drift| = " << dmax
                              << " > dead band " << e0_min << "). frame: modulus = " << k_old
                              << ", deadband = " << e0_old << "; cfg: modulus = "
                              << param.control.nmd_stab_modulus << ", deadband = "
                              << param.control.nmd_stab_deadband << ". The held penalty "
                              << "stress is re-priced in one step -- expect a velocity and "
                              << "dt transient. Keep both knobs to continue the run faithfully.\n";
            }
        }
        // a checkpoint from a run without the damping has none: the mean then starts from vel
        if (var.vel_highpass_mean && bin.has_array("high-pass mean velocity")) {
            bin.read_array(*var.vel_highpass_mean, "high-pass mean velocity");
            bin.read_scalar(var.highpass_rate, "high-pass damping rate");
            bin.read_scalar(var.highpass_averaging_time, "high-pass averaging time");
            var.vel_highpass_mean_from_chkpt = true;
        }
        read_prescribed_slip_checkpoint(param, var, bin);
        bin.read_array(*var.radiogenic_source, "radiogenic source");
        const bool heat_version = bin.has_array("shear heat version");
        const bool heat_pending = bin.has_array("pending shear heat");
        const bool heat_power = bin.has_array("shear heating");
        if (heat_version || heat_pending || heat_power) {
            if (!(heat_version && heat_pending && heat_power))
                die(EXIT_IO_RESTART, "Incomplete shear-heat checkpoint.");
            int version = 0;
            bin.read_scalar(version, "shear heat version");
            if (version != 1) die(EXIT_IO_RESTART, "Unsupported shear-heat checkpoint version.");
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
        bin.read_array(*var.ppressure, "pore pressure");
        if (!var.matrix_pressure && bin.has_array("matrix pressure"))
            die(EXIT_IO_RESTART, "Cannot disable matrix exchange on restart with saved matrix pressure.");
        if (param.control.has_hydraulic_diffusion) {
            if (!bin.has_array("pending pore pressure increment"))
                die(EXIT_IO_RESTART, "Hydraulic checkpoint lacks the pending pressure increment; exact continuation is not recoverable.");
            bin.read_array(*var.dppressure, "pending pore pressure increment");
            const auto finite = [](double value, int) { return std::isfinite(value); };
            if (var.matrix_pressure)
                read_required(bin, *var.matrix_pressure, "matrix pressure",
                              "Matrix exchange requires matrix pressure in the checkpoint.",
                              "Non-finite matrix pressure checkpoint.", finite);
            if (var.fluid_split) {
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
                read_required(bin, *var.fluid_split, "hydraulic split buffer", incomplete, invalid, finite);
                read_required(bin, *var.solid_mass, "solid mass", incomplete, invalid,
                              [](double mass, int) { return mass > 0 && std::isfinite(mass); });
                read_required(bin, *var.solid_capacity, "solid heat capacity", incomplete, invalid,
                              [](double capacity, int) { return capacity >= 0 && std::isfinite(capacity); });
                read_required(bin, *var.pending_temperature, "pending temperature increment",
                              incomplete, invalid, finite);
                if (bin.has_array("fluid mass balance"))
                    bin.read_array(*var.fluid_balance,"fluid mass balance");
                if (var.energy_balance && bin.has_array("sensible energy balance"))
                    bin.read_array(*var.energy_balance,"sensible energy balance");
                if (var.energy_balance && bin.has_array("fixed-stress energy balance"))
                    bin.read_array(var.split_energy_balance,"fixed-stress energy balance");
            } else if (bin.has_array("fluid balance"))
                bin.read_array(*var.fluid_balance, "fluid balance");
            const bool plastic_transport = param.control.porosity_evolution_option == 2;
            if (plastic_transport != bin.has_array("transport porosity model"))
                die(EXIT_IO_RESTART,"Incompatible transport porosity model.");
            if (plastic_transport || saved_structure) {
                // A separate storage field identifies frames with plastic history in "porosity".
                const bool plastic_field = plastic_transport && bin.has_array("storage porosity");
                read_required(bin,*var.plastic_porosity,plastic_field ? "porosity" : "structural porosity",
                              "Missing plastic porosity.", "Invalid plastic porosity.",
                              [](double x,int) { return x >= 0 && x < 1; });
            }
            if (var.created_pores) {
                read_required(bin,*var.created_pores,"created pore volume fractions","Missing created pore volumes.",
                              "Invalid created pore volumes.",[&var](double x,int i) {
                                  const double w = var.mat->pore_frame(i/NODES_PER_ELEM).weight;
                                  return x == 0 || (x > 0 && x < w);
                              });
                read_required(bin,*var.pore_fill,"created pore saturation","Missing created pore filling.",
                              "Invalid created pore filling.",[](double x,int) { return x >= 0 && x <= 1; });
            }
            if (var.pore_strain) {
                int version = 0;
                if (bin.has_array("pore closure version")) {
                    bin.read_scalar(version,"pore closure version");
                    if (version != 1) die(EXIT_IO_RESTART,"Unsupported pore closure version.");
                }
                read_required(bin, *var.pore_strain, "pore strain",
                              "Evolving porosity requires pore strain in the checkpoint.",
                              "Invalid porosity checkpoint state.", [&var,version](double strain, int e) {
                                  // Preserve the actual pore volume of a checkpoint
                                  // written with the unbounded Biot strain coordinate.
                                  if (version == 0 && strain < 0) {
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
            if (var.plastic_porosity && !plastic_transport && !saved_structure) {
                std::cerr << "Warning: no saved structural porosity. Initializing it from storage porosity.\n";
                for (int e = 0; e < var.nelem; ++e)
                    (*var.plastic_porosity)[e] = var.mat->phi(e);
            }
            if (var.pore_dilation) {
                const char *missing = "Pore recovery requires saved recoverable dilation; its plastic history cannot be reconstructed.";
                read_required(bin, *var.pore_dilation, "pore dilation", missing,
                              "Invalid recoverable pore dilation checkpoint.",
                              [](double value, int) { return value >= 0 && std::isfinite(value); });
                read_required(bin, *var.pore_plastic_increment, "plastic volume increment", missing,
                              "Invalid plastic pore volume checkpoint.", finite);
            }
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
        if (param.porosity_is_melt()) bin.read_array(*var.porosity, "melt fraction");
        // The previous step's volume, for the volumetric strain rate; a top element's also
        // holds its growth by the surface move.
        bin.read_array(*var.volume_old, "volume_old");

        bin.read_array(*var.surfinfo.edvacc_surf, "dv surface acc");
        // Surface extrusion accumulator (absent in older / flag-off checkpoints -> stays 0).
        const bool has_extr = param.bc.surface_extrusion && bin.has_array("dv surface extr");
        if (has_extr)
            bin.read_array(*var.surfinfo.edvacc_extr, "dv surface extr");
        {   // The entries follow the top-facet order of the run that wrote them; put each on its facet.
            // "dv surface extr" has the same order.
            const int_vec ids = top_facet_ids(var);
            double_vec& acc = *var.surfinfo.edvacc_surf;
            double_vec& extr = *var.surfinfo.edvacc_extr;
            if (bin.has_array("dv surface acc facets")) {
                int_vec written(ids.size());
                bin.read_array(written, "dv surface acc facets");
                std::vector<std::pair<int,int>> slot(ids.size());   // (facet, index here)
                for (std::size_t i = 0; i < ids.size(); ++i)
                    slot[i] = std::pair(ids[i], int(i));
                std::sort(slot.begin(), slot.end());
                const double_vec saved(acc);
                const double_vec saved_extr(extr);
                std::vector<bool> filled(ids.size(), false);
                for (std::size_t i = 0; i < written.size(); ++i) {
                    auto s = std::lower_bound(slot.begin(), slot.end(), std::pair(written[i], 0));
                    if (s == slot.end() || s->first != written[i] || filled[s->second])
                        die(EXIT_IO_RESTART, "The checkpoint's \"dv surface acc facets\" are not each top facet once.");
                    filled[s->second] = true;
                    acc[s->second] = saved[i];
                    if (has_extr) extr[s->second] = saved_extr[i];
                }
            } else {
                // A checkpoint that utils/convert_checkpoint.py converted from an earlier build.
                // An element's two top facets may hold each other's entries (ids are sorted by
                // element). Equal entries restart the same either way; different ones cannot.
                for (std::size_t i = 1; i < ids.size(); ++i)
                    if (ids[i] / FACETS_PER_ELEM == ids[i-1] / FACETS_PER_ELEM &&
                        (acc[i] != acc[i-1] || (has_extr && extr[i] != extr[i-1])))
                        die(EXIT_IO_RESTART, "The checkpoint does not record the top facet of each \"dv surface acc\" "
                            "entry, and an element with two top facets has different entries.");
            }
        }
        // for surface marker correction after surface processes
        bin.read_array(*var.surfinfo.dhacc, "dhacc");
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

        if (param.control.is_compaction_flow()) {
            // Output::_write writes the fluid pressure only under compaction flow: read it only here.
            bin.read_array(*var.fluid_pressure, "fluid pressure");
            bin.read_array(*var.compaction, "compaction pressure");
            bin.read_array(*var.divq, "divq");
            // Refilled within each step, but the restart step's remesh stage comes first: the
            // delta_c metric (mesh.mmg_dc_nodes) reads zeta, the frame written before that remesh
            // shows all three, and the remesh carries the heat rate to the frame after it.
            bin.read_array(*var.zeta, "compaction viscosity");
            bin.read_array(*var.pf_target, "fluid pressure target");
            bin.read_array(*var.cf_adv_heat_rate, "fluid heat advection");
            // dt_cf: lagged state, restored, not recomputed (its parameters.hpp field).
            bin.read_scalar(var.dt_cf, "dt_compaction");
            // control.compaction_cfl_factor guard state, lagged like dt_cf. A cfg that lowers the factor
            // shrinks the restored substep limit with it (conservative: the porosity caps shrink too).
            bin.read_scalar(var.cf_cfl_eff, "compaction_cfl_eff");
            bin.read_scalar(var.cf_pt_resid_win, "compaction_pt_resid_win");
            if (var.cf_cfl_eff > param.control.compaction_cfl_factor) {
                if (var.dt_cf < std::numeric_limits<double>::max())
                    var.dt_cf *= param.control.compaction_cfl_factor / var.cf_cfl_eff;
                var.cf_cfl_eff = param.control.compaction_cfl_factor;
            }
            var.cf_cfl_eff_min = var.cf_cfl_eff;
            // The two halves of dt_cf, lagged with it.
            bin.read_scalar(var.dt_cf_diff, "dt_compaction_diff");
            bin.read_scalar(var.dt_cf_rate, "dt_compaction_rate");
            // Segregation state consumed by the first restarted step BEFORE it is recomputed:
            // vel_s feeds update_strain_rate / update_coordinate (the solid-velocity split --
            // leaving it zero freezes the mesh and zeroes the strain rate for one step), and
            // phi_n feeds the bottom-reservoir Darcy influx. vel_d/darcy_flux complete the
            // split state so the re-emitted restart frame matches the original.
            bin.read_array(*var.vel_s, "velocity solid");
            bin.read_array(*var.vel_d, "velocity segregation");
            bin.read_array(*var.darcy_flux, "darcy flux");
            // Fixed-stress lagged trace: restore for bit-deterministic restart; fallback
            // (older saves) = refill from the restored stress -> zero first rate increment.
            if (param.control.compaction_fixed_stress > 0.0) {
                if (bin.has_array("fixed stress ps_old"))
                    bin.read_array(*var.cf_ps_old, "fixed stress ps_old");
                else {
                    #pragma omp parallel for default(none) shared(var)
                    for (int e = 0; e < var.nelem; ++e)
                        (*var.cf_ps_old)[e] = -trace((*var.stress)[e]) / NDIMS;
                }
            }
            // Cavitation void porosity: persistent state. A frame without it (the floor was off) starts
            // the floor here, with no void, which a run that had it all along would not.
            if (param.mat.cavitation) {
                if (bin.has_array("vapour porosity"))
                    bin.read_array(*var.cf_phi_vap, "vapour porosity");
                else
                    std::cerr << "Warning: the restart frame has no 'vapour porosity'; "
                              << "mat.cavitation starts its floor here with no void.\n";
            }
            // Plastic damage: persistent state. A frame without it (damage was off) starts the
            // damage history here, which a run that carried D all along would not.
            if (param.mat.damage_strain_scale > 0.0) {
                if (bin.has_array("damage"))
                    bin.read_array(*var.cf_damage, "damage");
                else
                    std::cerr << "Warning: the restart frame has no 'damage'; "
                              << "mat.damage_strain_scale starts from D = 0.\n";
            }
            bin.read_array(*var.phi_n, "phi_n");
            // Cumulative compaction-flow budget accumulators (see parameters.hpp).
            bin.read_scalar(var.cf_budget[LED_CLAMPED], "compaction_fluid_clamped");
            bin.read_scalar(var.cf_budget[LED_PINNED], "compaction_fluid_pinned");
            bin.read_scalar(var.cf_budget[LED_OUTFLUX], "compaction_fluid_outflux");
            bin.read_scalar(var.cf_budget[LED_VOLADV], "compaction_fluid_voladv");
            bin.read_scalar(var.cf_budget[LED_SOURCE], "compaction_fluid_source");
            bin.read_scalar(var.cf_budget[LED_CLIP], "compaction_fluid_clip");
            bin.read_scalar(var.cf_budget[LED_OUTFLUX_RAW], "compaction_fluid_outflux_raw");
            bin.read_scalar(var.cf_budget[LED_PINNED_TOP], "compaction_fluid_pinned_top");
            bin.read_scalar(var.cf_budget[LED_ROCK], "compaction_fluid_rock");
            // Written only while surface_extrusion is on: a restart that turns it on starts these at 0.
            if (param.bc.surface_extrusion && bin.has_array("compaction_fluid_extruded")) {
                bin.read_scalar(var.cf_melt_extruded, "compaction_fluid_extruded");
                bin.read_scalar(var.cf_depo_extruded, "compaction_deposit_extruded");
                bin.read_scalar(var.cf_heat_extruded, "compaction_heat_extruded");
            }
            // OUTSIDE the surface_extrusion guard above: update_temperature feeds these on any
            // compaction-flow run.
            bin.read_scalar(var.cf_heat_adv, "compaction_heat_adv");
            bin.read_scalar(var.cf_heat_rock, "compaction_heat_rock");
            {
                double n = 0.0;
                bin.read_scalar(n, "compaction_nsolid_markers");
                var.cf_nsolid_markers = static_cast<long>(n);
            }
            // Solidified melt not yet turned into a marker (rock melting): persistent element state.
            if (param.bc.melting_law == cf_melting_katz && param.mat.mattype_solidified_melt >= 0
                && bin.has_array("rock solid acc"))
                bin.read_array(*var.rock_solid_acc, "rock solid acc");
            // The step's melting caches, for the frame written before a remesh on the restart step.
            // A frame written with melting off has none: they stay zero, as in a fresh frame 0.
            if (param.bc.melting_law != cf_melting_off && bin.has_array("rock melt rate")) {
                bin.read_array(*var.rock_melt_phi_eq, "rock melt phi_eq");
                bin.read_array(*var.rock_melt_rate, "rock melt rate");
                bin.read_array(*var.rock_melt_depl, "rock melt depletion");
            }
        }
    }

    // The melt-change trigger baseline, restored whatever the trigger setting: a restart that turns the
    // trigger on must see the melt change since the last remesh, not since an earlier restart.
    bin.read_array(*var.phi_excess_remesh, "phi_excess_remesh");

    // Restored side-wall columns and wall shifts (remeshing_option 13, SideProfile); no record = no
    // column and no shift at the checkpoint. remesh()'s side-profile lifecycle handles a side that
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
    // Set by update_stress: the frame written before a remesh on the restart step shows it.
    bin.read_array(*var.deform_type, "deformation type");
    // The restarted frames of this step write the averaged fields the frame holds.
    var.output->read_averages(bin, var);
    var.output->resume_at(var.steps);

    compute_volume(*var.coord, *var.connectivity, *var.volume);
    // V_ref is the NMD drift's state (its rule: the drift block in main()); init()'s seed does not
    // run on a restart. Reseating V_ref to the restart geometry releases the whole held penalty
    // stress in one step, so a penalty-on frame with "vol drift" but no "vol ref" cannot restart
    // with the penalty on (set nmd_stab_modulus = 0 to continue it). A frame written with the
    // penalty off held nothing: the restart geometry is the reference, as init() would seed it.
    if (param.control.nmd_stab_modulus > 0) {
        if (bin.has_array("vol ref"))
            bin.read_array(*var.vol_ref, "vol ref");
        else if (bin.has_array("vol drift"))
            die(EXIT_CONFIG, "restart frame carries \"vol drift\" but no \"vol ref\" (a penalty-on "
                             "frame from before the NMD reference volume existed); it cannot "
                             "restart with nmd_stab_modulus > 0");
        else {
            #pragma acc wait
            *var.vol_ref = *var.volume;
        }
    }
    update_elem_centroid(var, *var.coord_e);
    // Source placement and the legacy inventory check read volumes on the host.
    const bool check_inventory = var.fluid_split && !bin.has_array("pore closure version") &&
                                 bin.has_array("fluid mass");
#ifdef ACC
    if (check_inventory || param.fluid_point_sources.enabled || param.heat_point_sources.enabled ||
        param.bc.num_wells > 0) {
        #pragma acc wait
    }
#endif
    // A legacy nodal pressure or temperature gradient may sample both
    // sides of the transition even if the mean pore volume is unchanged.
    if (check_inventory) {
        double_vec saved(var.nnode);
        bin.read_array(saved,"fluid mass");
        for (int n = 0; n < var.nnode; ++n) {
            const double mass = nodal_fluid_mass(param,var,n);
            if (!(std::fabs(saved[n]-mass) <= 1e-10*std::max(saved[n],mass)))
                die(EXIT_IO_RESTART,"Legacy pore closure would change the saved nodal water mass.");
        }
    }
    bool hydraulic_order_changed = false;
    if (param.control.has_hydraulic_diffusion) {
        const bool saved_strain_form = bin.has_array("physical hydraulic step");
        if (saved_strain_form) {
            int marker = 0;
            bin.read_scalar(marker, "physical hydraulic step");
            if (marker != 1) die(EXIT_IO_RESTART, "Invalid hydraulic step ordering in checkpoint.");
        }
        const bool initial = var.steps == 0 && std::all_of(var.dppressure->begin(),
            var.dppressure->end(), [](double dp) { return dp == 0; });
        hydraulic_order_changed = saved_strain_form != hydraulic_strain_form(param);
        if (hydraulic_order_changed && !initial)
            die(EXIT_IO_RESTART, "Hydraulic step ordering differs from this checkpoint; use its matching solver/formulation.");
    }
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
    // With compaction flow the conditions hold the solid velocity; they apply everywhere.
    if (param.control.is_compaction_flow()) {
        if (var.checkpoint_stage != checkpoint_after_remesh)
            apply_vbcs(param, var, *var.vel_s);
    }
    else if (!param.control.has_PT) {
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

    // Restore the RSF state variable when available, then rebuild the derived
    // dynamic friction coefficient from the restored state and current fields.
    if (param.mat.rheol_type & MatProps::rh_rsf) {
        bool restored_state_variable = false;
        if (bin.has_array("friction state variable")) {
            bin.read_array(*var.state_variable, "friction state variable");
            restored_state_variable = true;
        } else {
            initial_state_variable(param, var, *var.state_variable);
        }

        if (!restored_state_variable) {
            std::cout << "  RSF restart fallback applied for missing state variable dataset.\n";
        }
        if (param.control.rsf_slip_rate_projection_option ==
            rsf_slip_rate_projection_total_strain_rate) {
            update_strain_rate(param, var, *var.strain_rate);
            #pragma acc wait
        }
        refresh_rsf_friction(param, var, *var.dyn_fric_coeff, *var.state_variable);
    }

    bool dt_controls_changed = false;
    const int control_fields = bin.has_array("dt controls version") +
                               bin.has_array("dt controls");
    if (control_fields) {
        if (control_fields != 2)
            die(EXIT_IO_RESTART, "Incomplete timestep controls in checkpoint.");
        int version = 0;
        bin.read_scalar(version, "dt controls version");
        if (version != 1 && version != dt_controls_version)
            die(EXIT_IO_RESTART, "Unsupported timestep-controls checkpoint version.");
        const double_vec current = dt_controls(param);
        double_vec saved(version == 1 ? dt_controls_v1_size : current.size());
        bin.read_array(saved, "dt controls");
        saved.resize(current.size(), 0.0);
        if (std::any_of(saved.begin(), saved.end(), [](double v) { return !std::isfinite(v); }))
            die(EXIT_IO_RESTART, "Invalid timestep controls in checkpoint.");
        dt_controls_changed = saved != current;
    } else {
        // The old PT clock identifies PT checkpoints without saved dt controls.
        dt_controls_changed = (!param.control.has_PT && bin.has_array("PT output start time")) ||
            (param.control.fixed_dt != 0 && param.control.fixed_dt != var.dt);
    }
    int saved_ratio = 1;
    if (bin.has_array("hydraulic timestep ratio"))
        bin.read_scalar(saved_ratio, "hydraulic timestep ratio");
    if (saved_ratio < 1) die(EXIT_IO_RESTART, "Invalid hydraulic timestep ratio in checkpoint.");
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
    const bool dt_rebuilt = dt_controls_changed || velocity_boundary_changed || hydraulic_order_changed ||
        wave_limit_changed ||
        (param.control.use_global_velocity_scaling && !param.control.has_PT);
    if (dt_rebuilt) {
        var.dt = compute_dt(param, var);
    }
    else if (!has_saved_speed && param.control.fixed_dt == 0) {
        // The saved interval may have been selected with a different velocity scale.
        var.dt = std::min(var.dt, compute_dt(param, var));
    }
    // A kept interval keeps the mass of the checkpointed step. That LIVE mass was built from an
    // OLDER velocity cache than the checkpointed max_global_vel_mag (update_mesh rebuilds mass
    // BEFORE compute_dt's every-slow_updates_interval refresh in the same step). Rebuild from the
    // recorded mass_vel_mag, or fresh and restarted runs diverge whenever vmax evolves across that
    // phase gap. A checkpoint without the scalar falls back to the cache.
    {
        const double vel_cache = var.max_global_vel_mag;
        if (!dt_rebuilt && bin.has_array("mass_vel_mag"))
            bin.read_scalar(var.max_global_vel_mag, "mass_vel_mag");
        compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass,
                     *var.hmass, *var.ymass, *var.tmp_result);
        clear_inactive_pressure_nodes(var);
        var.mass_vel_mag = var.max_global_vel_mag;
        var.max_global_vel_mag = vel_cache;
    }

    // A restart with a smaller compaction_substep_max clamps the restored dt to the current bound:
    // that dt was legal under the checkpointed subcycle policy, and until the next compute_dt
    // refresh the first pf substeps would run at up to nsub_checkpointed x their legal size.
    // Inert on a same-cfg restart from a checkpoint with dt_cf (one compute_dt made the pair);
    // on the fallback path above it may fire.
    // The unit is the configured solver's substep bound (the main loop's count; under anderson also
    // compute_dt's ceiling): the Picard dt_cf would clamp a legal Anderson dt.
    const double dt_unit = param.control.is_compaction_flow() ? cf_substep_limit(param, var) : 0.0;
    if (param.control.is_compaction_flow() && param.control.compaction_substep_max != 0
        && dt_unit > 0.0 && dt_unit < std::numeric_limits<double>::max()) {
        const int nsub_max = std::max(param.control.compaction_substep_max, 1);
        const double dt_bound = nsub_max * dt_unit * param.control.dt_fraction;
        if (var.dt > dt_bound) {
            std::cout << "  restart dt clamped to the current subcycle policy: "
                      << var.dt << " -> " << dt_bound << " s (compaction_substep_max = "
                      << param.control.compaction_substep_max << ").\n";
            var.dt = dt_bound;
        }
    }

    if (param.monitor.enabled) {
        // A changed point set relocates the configured points.
        if (read_material_points(bin, "monitor", param.monitor.num_points, monitor.elements,
                                 monitor.weights, &monitor.positions) < 0)
            die(EXIT_IO_RESTART,"Invalid monitor checkpoint count.");
    }

    report_mesh_info(var, "restart");

}


void end(Variables& var) {
    delete var.output;
    delete var.material_fractions;

    for (size_t i=0; i<var.markersets.size(); i++)
        delete var.markersets[i];
}


static bool update_mesh(const Param& param, Variables& var, bool assemble_mass = true)
{
    PROFILE_RANGE(__FUNCTION__);

    var.motion_dt = var.dt;
    update_coordinate(param, var, *var.coord);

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

    update_element_volumes(var);

    // Surface marker maintenance, at a mesh check, and deposition into material
    // volume fractions, at each step, can change the element composition.
    bool material_changed = false;
    const bool deposits_fractions = var.material_fractions && param.control.surface_process_option != 0;
    if (var.steps != 0 && (deposits_fractions || var.steps % param.mesh.quality_check_step_interval == 0)) {
#ifdef USEMPI
        if (!var.mpi || !var.mpi->distributed())
#endif
            material_changed = var.mat->refresh_elem_cache(deposits_fractions ? var.top_elems : nullptr);
    }

    if (!surface_pores.empty()) restore_surface_porosity(var, surface_pores);

    if (assemble_mass) {
        if (param.control.use_global_velocity_scaling) var.dt = compute_dt(param, var);
        compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass,
                     *var.tmass, *var.hmass, *var.ymass, *var.tmp_result);
        var.mass_vel_mag = var.max_global_vel_mag;   // the cache this mass was built from
    }

    #pragma acc wait

    return material_changed;
}


void isostasy_adjustment(const Param &param, Variables &var)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    std::cout << "Adjusting isostasy for " << param.ic.isostasy_adjustment_time_in_yr << " yrs...\n";

    const int iso_steps = param.ic.isostasy_adjustment_time_in_yr*YEAR2SEC / var.dt;

    for (int n=0; n<iso_steps; n++) {
        update_strain_rate(param, var, *var.strain_rate);
        compute_dvoldt(var, *var.ntmp, *var.etmp);
        compute_edvoldt(var, *var.ntmp, *var.edvoldt);
        update_stress(param, var, *var.stress, *var.stressyy, *var.dpressure,
            *var.viscosity, *var.strain, *var.plstrain, *var.delta_plstrain,
            *var.strain_rate,
            *var.ppressure, *var.dppressure, *var.vel,
            *var.dyn_fric_coeff, *var.state_variable);
        var.last_step_dt = var.dt;

        update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
        update_velocity(var, *var.vel);
        apply_platen_velocity(param, var, *var.vel);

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

    }
    if (iso_steps > 0 && !param.control.use_global_velocity_scaling)
        var.dt = compute_dt(param, var);
    std::cout << "Adjusted isostasy for " << iso_steps << " steps.\n";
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
        // The fidelity triggers, metric-size (return code 4) then melt-change (5), are
        // consulted LAST: correctness triggers (quality/distortion/tiny) always win.
        if (!quality_is_bad && metric_size_trigger(param, var))
            quality_is_bad = 4;
        if (!quality_is_bad && phi_change_trigger(param, var))
            quality_is_bad = 5;
        if (quality_is_bad) {
            if (param.sim.has_output_during_remeshing && !resumes_before_remesh) {
                var.output->write_exact(var, checkpoint_before_remesh);
            }

            monitor_before_remesh(param, var);
            remesh(param, var, quality_is_bad);
            monitor_remesh_update(param, var);

            if (param.sim.has_output_during_remeshing) {
                var.output->write_exact(var, checkpoint_after_remesh);
            }
        } else if (param.ic.has_initial_remeshing &&
            var.steps == param.mesh.quality_check_step_interval)
        {
            printf("Optimizing mesh based on initial variables...\n");
            remesh(param, var, 0);
        }
    }
    return min_quality;
}

// control.compaction_checkerboard_warn / _stop, after an output wrote this step's .compaction row: the element-scale pressure
// checkerboard (res_cb_rms, output.cxx) warns once past the warning level; past the stop level this frame is the
// run's last (the manifest says stopped_by = compaction_checkerboard_stop).
static void check_cf_checkerboard(const Param& param, Variables& var)
{
    const double cb = var.output->cf_cb_rms();
    const double t_kyr = var.time / YEAR2SEC / 1e3;
    if (param.control.compaction_checkerboard_warn > 0.0 && cb > param.control.compaction_checkerboard_warn && !var.cf_cb_warned) {
        std::cerr << "Warning: the element-scale pressure checkerboard (.compaction res_cb_rms) is " << cb << " at t = "
                  << t_kyr << " kyr, above control.compaction_checkerboard_warn = " << param.control.compaction_checkerboard_warn
                  << ": element-scale pressures are no longer physical (see the parameter's help).\n";
        var.cf_cb_warned = true;
    }
    if (param.control.compaction_checkerboard_stop > 0.0 && cb > param.control.compaction_checkerboard_stop) {
        std::cerr << "Stopping at t = " << t_kyr << " kyr: res_cb_rms " << cb << " exceeds control.compaction_checkerboard_stop = "
                  << param.control.compaction_checkerboard_stop << "; this frame is the last.\n";
        var.cf_cb_stopped = true;
    }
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
        return -1;
    }

#if defined(USEMPI) && defined(ACC)
    mpi_select_device();
#endif
    Param param;
#ifdef USEMPI
    // Every rank reads the input before MPI_Init; only the first reports
    // warnings. Errors stop every rank with the same message from rank 0.
    std::streambuf* cout_buffer = std::cout.rdbuf();
    std::streambuf* cerr_buffer = std::cerr.rdbuf();
    if (mpi_launcher_rank() != 0) {
        std::cout.rdbuf(nullptr);
        std::cerr.rdbuf(nullptr);
    }
#endif
    get_input_parameters(argv[1], param);
#ifdef USEMPI
    std::cout.rdbuf(cout_buffer);
    std::cout.clear();
    std::cerr.rdbuf(cerr_buffer);
    std::cerr.clear();
#endif

#ifdef USEMPI
    MpiSimulation mpi(param);
    if (!mpi.is_root()) return mpi.worker_loop();
#endif
    try {

    const BuildInfo build = probe_build_info();
    const CpuInfo cpu = probe_cpu_info(wait_policy_from_des);
    // Selects the offload device, so it must precede any compute.
    const DeviceInfo dev = init_offload_device();
#ifdef USEMPI
    const Manifest manifest = compose_manifest(param, build, cpu, dev, &mpi.runtime_fields());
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
        write_manifest(param, manifest, true);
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
    var.mpi = &mpi;
#endif
    init_var(param, var);

    var.output = new Output(param, build, cpu, dev, manifest, var.func_time.start_time,
                  (param.sim.is_restarting) ? param.sim.restarting_from_frame : 0);

    MonitorCheckpoint monitor_checkpoint_state;  // filled by restart()
    if (! param.sim.is_restarting) {
        init(param, var);
        var.info_display_next_step = param.sim.info_display_step_interval;

        if (param.ic.isostasy_adjustment_time_in_yr > 0) {
            isostasy_adjustment(param, var);
            // Re-seat the NMD V_ref on the settled mesh (the rule: the drift block below).
            #pragma acc wait
            *var.vol_ref = *var.volume;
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
    else {
        // The serpentinization grid is not built here: restart() restores it
        // or leaves var.vtopo null (see the gate there).
        restart(param, var, monitor_checkpoint_state);
    }


#ifdef HAS_GOSPL_CPP_INTERFACE
    // Initialize GoSPL driver if surface process option is 11
    // This runs for both fresh starts and restarts
    if (param.control.surface_process_option == 11) {
        std::cout << "Initializing GoSPL driver for surface process option 11..." << std::endl;
        var.gospl_driver = new GoSPLDriver();
        
        // Step 1: Initialize Python/gospl_extensions (needed for generate_mesh)
        if (!var.gospl_driver->init_python()) {
            std::cerr << "Failed to initialize Python for GoSPL" << std::endl;
            delete var.gospl_driver;
            var.gospl_driver = nullptr;
            return -1;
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
            std::cerr << "Failed to initialize GoSPL driver with config: " 
                      << param.control.surface_process_gospl_config_file << std::endl;
            delete var.gospl_driver;
            var.gospl_driver = nullptr;
            return -1;
        }
    }
#endif

#ifdef USEMPI
    mpi.attach(var);
#endif
    // Publish and monitor the accepted initial state, not the pre-equilibrium
    // candidate. The first checkpoint therefore records initialization as done.
    if (param.bc.vbc_z1 == 8) {
        validate_platen_constraints(param, var);
        apply_platen_velocity(param, var, *var.vel);
    }
    if (param.ic.has_body_force_adjustment && !var.initial_equilibrium_done) {
        if (param.control.has_PT) {
            require_pt_convergence(param, var, run_initial_equilibrium_pt(param, var));
            var.last_step_dt = var.dt;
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
    // A restart rewrites the frame it read.
    var.output->write_exact(var, var.checkpoint_stage);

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

    const int first_step = var.steps;  // a restart resumes the step count
    EarthquakeState earthquake;
    ShearHeatReport heat_report;
    init_earthquake_state(param, earthquake);
    HydraulicStep hydraulic_step;
    const bool finite_density = param.control.fluid_mass_option == 1;

    int cf_nsub = 1;   // compaction-flow subcycle count this step (control.compaction_substep_max > 1)

    std::cout << "Starting simulation...\n";
    std::cout << "  Showing model progress every "
              << param.sim.info_display_step_interval
              << " steps.\n";

    // Open the first status-line window here, not at process start: the rate that feeds
    // sps and eta must measure stepping, not initialisation.
    info_display_window_reset(var, get_nanoseconds());

    // A run ends at sim.max_steps or on the first step past sim.max_time_in_yr; with
    // sim.is_waiting_for_full_window, on the first step from there on where a frame may come.
    // A restart from a run's last frame runs no step. A checkerboard stop
    // (control.compaction_checkerboard_stop) ends it at the frame that tripped it.
    const auto continues = [&param]() {
        if (var.cf_cb_stopped) return false;
        const bool within = var.steps < param.sim.max_steps &&
                            var.time <= param.sim.max_time_in_yr * YEAR2SEC;
        return within || (param.sim.is_waiting_for_full_window && !output_allowed(param, var));
    };
    while (continues()) {
        PROFILE_RANGE_DETAIL("dynearthsol");
#ifdef NPROF_DETAIL
        nvtxRangePush("kernel");
#endif
        const double step_start_time = var.time;
        var.steps ++;
        var.time += var.dt;
        // Pick up what the previous step's phase changes and remeshing moved.
#ifdef USEMPI
        if (!var.mpi || !var.mpi->distributed())
#endif
            var.mat->refresh_elem_cache();
        // Refresh the shared element centroids ONCE at the very beginning of the step
        // (the mesh only moves in update_mesh at the end of the step), so every loop
        // function can read var.coord_e instead of averaging nodal coords itself.
        update_elem_centroid(var, *var.coord_e);
        // The surface reference and reference pressure at the fresh centroids: only the compaction flow
        // kernels read them during a step. The mesh does not move within the step, so one
        // build serves this refresh and the subcycled compaction-flow kernels below.
        if (param.control.is_compaction_flow()) {
            var.surf_ref->build(param, var);
            update_ref_pressure_e(param, var, *var.surf_ref, *var.ref_pressure_e);
        }

        // Under compaction-flow without temperature transport this runs in ADVECTION-ONLY mode: melt-borne
        // transport is unconditional, conduction and the heat sources are not.
        if ((has_temperature_transport(param) ||
             param.control.is_compaction_flow()) && !finite_density) {
            // This step's applied heat per mechanism, for the .compaction energy ledgers. update_temperature
            // takes a const Variables&, so it hands them back and the accumulation happens here --
            // the same route pe_max takes.
            double heat_adv_dt = 0.0;
            // RUNNING max since the last output frame (reset by the .compaction writer): an
            // instantaneous per-frame sample would miss between-frame excursions, such as the
            // startup transient.
            var.cf_pe_max = std::max(var.cf_pe_max,
                                      update_temperature(param, var, *var.temperature,
                                                         *var.tmp_result,
                                                         heat_adv_dt));
            var.cf_heat_adv   += heat_adv_dt;
        }

        // Melting (fluid_source.melting_law = katz, through cf_melt_rate): the per-step rate cache
        // and its latent heat sit HERE, between the thermal step and the stress update, so the
        // corrected temperature is what viscosity and the thermal-stress increment see this step.
        // The melting pressure (Katz F) is the reference
        // lithostat refreshed at the top of this step. The cache is the frozen-rate increment over
        // the full step, rate*(1 - exp(-dt/tau))*tau/dt, exact for a frozen rate, so tau <= dt cannot
        // overshoot the equilibrium (katz: the true e-fold of the melt mass fraction is tau*M/rho_f,
        // since m_e moves rho_f/M per unit vacated volume); update_porosity integrates it in sub-dt pieces,
        // compute_dt bounds the same closed-form increment.
        if (param.bc.melting_law != cf_melting_off) {
            double_vec& rate = *var.rock_melt_rate;
            double_vec& peq  = *var.rock_melt_phi_eq;
            const double tau_m = param.bc.melt_time_in_yr * YEAR2SEC;
            const double tau_f = param.bc.freeze_time_in_yr * YEAR2SEC;         // = tau_m unless set
            double fm = -std::expm1(-var.dt / tau_m) * tau_m / var.dt;    // -> 1 as dt/tau -> 0
            double ff = -std::expm1(-var.dt / tau_f) * tau_f / var.dt;
            double_vec& depl = *var.rock_melt_depl;
            #ifndef ACC
            #pragma omp parallel for default(none) shared(param, var, rate, peq, depl, fm, ff)
            #endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int e = 0; e < var.nelem; ++e) {
                const double r = cf_melt_rate(param, var, e, peq[e], depl[e]);
                rate[e] = r * (r > 0.0 ? fm : ff);   // the raw rate already carries the branch's tau
            }
            // Latent heat (fluid_source.latent_heat > 0), debited from the same cached rate the
            // porosity update integrates later this step, so the energy matches the melt created
            // to round-off (var.dt is the full step throughout this section).
            if (param.bc.latent_heat > 0.0)
                var.cf_heat_rock += apply_rock_melt_latent_heat(param, var, *var.temperature);
            // The pair's pf rows read this copy, smoothed like the dvol they balance (edvoldt). The mesh
            // does not move before the subcycle, so this is the patch average those rows see.
            if (param.control.compaction_yp_pair) {
                double_vec& rate_nmd = *var.rock_melt_rate_nmd;
                #ifndef ACC
                #pragma omp parallel for default(none) shared(var, rate, rate_nmd)
                #endif
                #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
                for (int e = 0; e < var.nelem; ++e) rate_nmd[e] = rate[e];
                smooth_elem_field(var, rate_nmd, *var.ntmp, *var.etmp);
            }
        }

        hydraulic_step.begin(param,var);
        const bool current_pressure = finite_density && !param.control.has_PT;

        if (!finite_density && param.control.has_hydraulic_diffusion && hydraulic_mean_stress_source(param))
            update_old_mean_stress(param, var, *var.stress, *var.old_mean_stress);

        // NMD sub-patch drift (doc/dev/nmd-subpatch-stabilization.md): derived here, once per
        // real step, from the geometry the previous step left (lagged one step: volume was last
        // written at its end), BEFORE update_stress reads it through the penalty force.
        // Computed above the PT/explicit split: PT trials read it through update_force too, and
        // the geometry it reads does not move inside a PT solve.
        if (param.control.nmd_stab_modulus > 0) {
            // TOTAL form: d = ln(V/V_ref) - Pi[ln(V/V_ref)], where Pi is smooth_elem_field --
            // the SAME element->node->element operator compute_dvoldt/compute_edvoldt apply
            // to the rate. For a constant-strain simplex dV/dt = V*div(v), so ln(V/V_ref) IS
            // the integral of trace(strain_rate), without the secular error of integrating it
            // and evaluated on the CURRENT mesh (Hutter+2000, Joldes+2008 total hourglass
            // control).
            // V_ref RULE: reading geometry prices EVERY volume change since V_ref was seated, so
            // V_ref must follow every non-velocity mesh move: re-seated after the pre-loop
            // equilibrations, carried through a remesh as the intensive ratio, and scaled by
            // V_after/V_before at the surface_processes dh (bc.cxx). Left priced, the dh of the
            // free-surface corner feeds back through the diffusion stencil and grows exponentially.
            // DEV(open, 2026-09-11): PT-iteration mesh moves (has_PT + has_moving_mesh) are still
            //   priced: untested (commit "feat(nmd): carry the drift through a remesh; opt-in total drift form").
            update_nmd_drift(var, *var.vol_drift);
        }

        // Before the mechanics, whose update_stress() reads the eigenstrain, and after
        // refresh_elem_cache(), whose shear moduli the band's moment report reads.
        if (param.source.slip_option != 0)
            prepare_prescribed_slip(param, var, step_start_time);

        if (param.control.has_PT) {
            require_pt_convergence(param, var, run_physical_step_pt(param, var, &hydraulic_step));
        } else {
            update_strain_rate(param, var, *var.strain_rate);
            // On the first step after a remesh, the strain rate from the freshly
            // interpolated velocity can be noisy; under compaction flow, smooth it once before it
            // feeds the stress (a run without compaction flow keeps master's step).
            if (var.just_remeshed) {
                if (param.control.is_compaction_flow())
                    smooth_strain_rate(var, *var.strain_rate, *var.ntmp, *var.etmp);
                var.just_remeshed = false;
            }
            compute_dvoldt(var, *var.ntmp, *var.etmp);
            compute_edvoldt(var, *var.ntmp, *var.edvoldt);
            if (hydraulic_strain_form(param)) {
                update_pore_pressure(param, var, *var.ppressure, *var.dppressure,
                    *var.ntmp, *var.tmp_result, *var.stress, *var.old_mean_stress);
                // The physical mass of partly saturated pores follows the
                // pressure that update_force() weighs by gravity.
                if (!param.control.is_quasi_static && var.mat->has_partial_saturation)
                    compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass,
                                 *var.tmass, *var.hmass, *var.ymass, *var.tmp_result, false);
            }
            update_stress(param, var, *var.stress, *var.stressyy, *var.dpressure,
                *var.viscosity, *var.strain, *var.plstrain, *var.delta_plstrain,
                *var.strain_rate,
                *var.ppressure, *var.dppressure, *var.vel,
                *var.dyn_fric_coeff, *var.state_variable);

            // Nodal Mixed Discretization For Stress
            if (param.control.is_using_mixed_stress && !current_pressure)
                NMD_stress(param, var, *var.stress, *var.ntmp, *var.etmp,
                           param.mat.is_plane_strain ? var.stressyy : nullptr);

            // Compaction flow (McKenzie compaction) flow, after update_stress. Mutually exclusive with
            // the Biot has_hydraulic_diffusion path and with has_PT (input.cxx). Porosity: update_porosity
            // (transport, from the smoothed, surface-conservative var.divq) and, at the mesh move,
            // cf_scale_porosity_by_volume.
            // SUBCYCLING (cf_subcycle, compaction_flow.cxx): the explicit pf update is CFL-limited at
            // dt_cf, often far below the Maxwell dt. The solid state (stress -> P_s, edvoldt,
            // viscosity, mesh) is frozen and the compaction-flow chain (Darcy flux -> compaction -> div(q) ->
            // pf -> porosity) advances nsub times at dt/nsub <= dt_cf, pf and phi together as
            // porosity waves need. The cap: control.compaction_substep_max (see --help).
            // The solid melt eigenstrain dv_fluid = -divq*dt (rheology.cxx) consumes the subcycle
            // time-AVERAGED div(q), so divq*dt still equals the accumulated subcycle volume change
            // (of the pf row; under control.compaction_facet_gate phi moves by cf_divq_phi, which differs in
            // and next to gated elements).
            cf_nsub = 1;
            if (param.control.is_compaction_flow()) {
                // The compaction-flow chain is device kernels on the same queue as the stress/centroid/
                // edvoldt producers; its reductions are synchronous, so host reads of them are safe.
                // var.surf_ref was built at the top of this step (see update_ref_pressure_e there);
                // the kernels below are subcycled and the mesh does not move within the subcycles.
                // Per-step nodal reference-head cache for the (subcycled, swept) Darcy projection.
                build_cf_psi_ref(param, var, *var.cf_psi_ref_n);
                // Per-STEP cache of the prescribed conversion point source: var.time and the
                // centroids are frozen inside the step, so evolve_pore_pressure (per sweep) and
                // update_porosity (per substep) read this instead of re-evaluating the Gaussian.
                {
                    CfMeltSrc ms = cf_melt_src_setup(param, var.time);
                    double_vec& mse = *var.cf_msrc_e;
                    if (!ms.on) mse.assign(var.nelem, 0.0);
                    else
                    #ifndef ACC
                    #pragma omp parallel for default(none) shared(var, ms, mse)
                    #endif
                    // firstprivate: see apply_pf_top_bc (compaction_flow.cxx)
                    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ms)
                    for (int e = 0; e < var.nelem; ++e) {
                        double r2 = 0.0;
                        for (int i = 0; i < NDIMS; ++i) {
                            const double dx = (*var.coord_e)[e][i] - ms.xc[i];
                            r2 += dx * dx;
                        }
                        mse[e] = cf_melt_src(ms, r2);
                    }
                }
                // Per-STEP cache of the linear shape-function derivatives: the mesh is frozen
                // through the subcycle, so compute_darcy_flux and compute_divq read it every sweep.
                {
                    double_vec& shp = *var.cf_shpd;
                    #ifndef ACC
                    #pragma omp parallel for default(none) shared(var, shp)
                    #endif
                    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
                    for (int e = 0; e < var.nelem; ++e) {
                        ConstConnAccessor conn = (*var.connectivity)[e];
                        const std::size_t b = std::size_t(e) * NDIMS * NODES_PER_ELEM;
    #ifdef THREED
                        get_local_shape_fn(var, e, &shp[b], &shp[b+NODES_PER_ELEM], &shp[b+2*NODES_PER_ELEM]);
    #else
                        get_local_shape_fn(var, e, &shp[b], &shp[b+NODES_PER_ELEM]);
    #endif
                    }
                }
                // Plastic damage (mat.damage_strain_scale): this step's delta_plstrain with the MECHANICAL
                // dt, so before the subcycle divides var.dt; the transport chain reads it frozen.
                // The substep limits compute_dt stored are older than this damage: shorten them by the
                // largest rise of k_a^D, until compute_dt next refreshes them.
                {
                    const double gain = update_cf_damage(param, var);
                    var.dt_cf /= gain;
                    var.dt_cf_diff /= gain;
                }
                // Per-STEP cache of the plastic tension cutoff ten_max (MatProps::strength_here):
                // plstrain and elemmarkers are FROZEN through the whole subcycle, so its
                // 2 sin + 1 tan + 1 sqrt are not recomputed every substep and sweep.
                // Both consumers (the bulk-yield datum and the hydrofracture cap) sit behind
                // rh_plastic, so the cache stays zero otherwise -- assert rather than defend.
                assert(!param.mat.has_bulk_yield
                       || (param.mat.rheol_type & MatProps::rh_plastic) != 0);
                if ((param.mat.rheol_type & MatProps::rh_plastic) != 0) {
                    double_vec& tmx = *var.cf_ten_max;
                    #ifndef ACC
                    #pragma omp parallel for default(none) shared(var, tmx)
                    #endif
                    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
                    for (int e = 0; e < var.nelem; ++e) {
                        tmx[e] = var.mat->strength_here(e, (*var.plstrain)[e]).strength.ten_max;
                    }
                }
                // Fixed-stress RATE coupling (control.compaction_fixed_stress): reads this step's post-NMD
                // stress-trace CHANGE into pf with the stabilized storage. Once per mechanical
                // step, above the subcycle branch. See compaction_flow.hpp.
                apply_fixed_stress_rate(param, var, *var.fluid_pressure, *var.cf_ps_old);
                // Undrained split (control.compaction_undrained, mutually exclusive with the above): pf
                // co-updates with the mechanical volumetric strain at the full Biot modulus.
                apply_undrained_split(param, var, *var.fluid_pressure);
                // Substep count from the configured pf solver's bound (cf_substep_limit, compaction_flow.hpp):
                // the Picard sweeps' pointwise pf CFL, or the Anderson solve's porosity-rate cap.
                double dt_sub_lim = cf_substep_limit(param, var);
                cf_nsub = cf_substep_count(param, var, var.dt, dt_sub_lim);
                cf_subcycle(param, var, cf_nsub);
                var.cf_nsub = cf_nsub;   // diagnostics (modelname.compaction)
                // Katz melting: marker depletion / solidified-melt markers from the increment the
                // porosity update just integrated (var.dt is the full step again here).
                if (param.bc.melting_law == cf_melting_katz)
                    update_rock_melt_depletion(param, var);
                if (param.sim.has_compaction_probe) {
                    #pragma acc wait   // host CSV writer reads element fields the chain kernels produce
                    write_cf_probe(param, var);
                }
            }

            if (!current_pressure || param.control.has_moving_mesh) {
            update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
            // compaction_solid_vel_state: the integrated momentum state
            // is the SOLID velocity; the mixture vel is DERIVED at the end of the step by
            // adjust_mixture_velocity (vel = vel_s + phi_n*v_d, below). Between here and there
            // var.vel holds the previous step's value -- its only readers in that window are the
            // debug.dt diagnostic and the legacy compute_solid_velocity subtraction (the PT loop
            // and update_pore_pressure also sit in the window but compaction-flow excludes both by validation).
            const bool solid_state = param.control.is_compaction_flow()
                                  && param.control.compaction_solid_vel_state;
            update_velocity(var, solid_state ? *var.vel_s : *var.vel);
            apply_platen_velocity(param, var, solid_state ? *var.vel_s : *var.vel);

            // debug.dt: per-step vmax / max nodal acceleration and their nodes -- traces where and
            // how fast an instability grows.
            if (param.debug.dt) {
                double vmax2 = 0; int nmax = -1;
                for (int n=0; n<var.nnode; ++n) {
                    double v2 = 0;
                    for (int d=0; d<NDIMS; ++d) v2 += (*var.vel)[n][d]*(*var.vel)[n][d];
                    if (v2 > vmax2) { vmax2 = v2; nmax = n; }
                }
                double fmax2 = 0; int nfmax = -1;
                for (int n=0; n<var.nnode; ++n) {
                    double f2 = 0;
                    for (int d=0; d<NDIMS; ++d) f2 += (*var.force)[n][d]*(*var.force)[n][d];
                    double fm = f2 / ((*var.mass)[n]*(*var.mass)[n]);
                    if (fm > fmax2) { fmax2 = fm; nfmax = n; }
                }
                char buf[512];
                snprintf(buf, sizeof(buf), "DIAG step %d dt %.4e vmax %.4e @node %d (%.1f,%.1f,%.1f)"
                         " maxF/m %.4e @node %d mass %.4e\n",
                         var.steps, var.dt, std::sqrt(vmax2), nmax,
                         (*var.coord)[nmax][0], (*var.coord)[nmax][1],
                         (NDIMS==3) ? (*var.coord)[nmax][NDIMS-1] : 0.0,
                         std::sqrt(fmax2), nfmax, (*var.mass)[nfmax]);
                std::cout << buf;
            }

            // With compaction_solid_vel_state the subtraction is skipped: vel_s IS the state, and
            // deriving it from the mixture would re-inject the -div q copy the flag removes.
            if (param.control.is_compaction_flow() && !solid_state) {
                #pragma acc wait   // update_velocity is async; the split reads vel on the host
                compute_solid_velocity(param, var, *var.vel_s);
            }

                var.l2_residual = calculate_residual_force(var, *var.force_residual);
            }
        }

        // One physical commit, after acceptance; PT trials never deposit energy.
        accumulate_shear_heat(var, heat_report);
        if (!heat_report.reported) heat_report.warn(var.steps);

        if (param.control.has_hydraulic_diffusion && !hydraulic_strain_form(param) && !finite_density)
            update_pore_pressure(param, var, *var.ppressure, *var.dppressure, *var.ntmp, *var.tmp_result, *var.stress, *var.old_mean_stress);

        if (!finite_density)
            update_porosity(param,var);

        // The functions of a slow step are expensive and their inputs change
        // slowly, so they run every slow_updates_interval steps.
        const int slow_updates_interval = 10;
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
                var.mat->refresh_elem_cache();
        }

        // Objective rotation still belongs to the current physical step, even
        // if the update below selects var.dt for the next step.
        const double rotation_dt = var.dt;
        var.last_step_dt = var.dt;   // the frame's plastic strain rate divides by it
        const bool update_inertia = param.control.use_global_velocity_scaling ||
            (!param.control.has_moving_mesh && param.control.rsf_dtheta_max > 0.0);
        if (param.control.is_compaction_flow()) {
            apply_vbcs(param, var, *var.vel_s);
            adjust_mixture_velocity(var, *var.vel);
        } else if (!param.control.has_PT) {
            apply_vbcs(param, var, *var.vel);
        }
        // After the boundary conditions, so the mean relaxes toward the velocity the step keeps.
        update_highpass_mean(var);
        if (!param.control.has_moving_mesh) var.motion_dt = 0.0;
        // Whether this step already chose the next dt from the accepted state.
        bool dt_chosen = false;
        bool surface_material_changed = false;
        if (param.control.has_moving_mesh) {
            surface_material_changed = update_mesh(param, var, !finite_density);
            relax_base_datum(param, var);
            dt_chosen = !finite_density && param.control.use_global_velocity_scaling;
        }
        else if (!finite_density && update_inertia) {
            // A fixed mesh still needs the accepted velocity's GVS mass and
            // timestep together; changing only dt leaves stale inertia.
            var.dt = compute_dt(param, var);
            compute_mass(param, var, var.max_vbc_val, *var.volume_n,
                         *var.mass, *var.tmass, *var.hmass, *var.ymass,
                         *var.tmp_result, phase_change_step || var.pore_strain);
            var.mass_vel_mag = var.max_global_vel_mag;
            dt_chosen = true;
        }
        else if (!finite_density && (phase_change_step || var.pore_strain)) {
            // A fixed mesh has no update_mesh() to rebuild them.
            compute_mass(param, var, var.max_vbc_val, *var.volume_n,
                         *var.mass, *var.tmass, *var.hmass, *var.ymass,
                         *var.tmp_result);
        }
        if (var.pore_strain && !finite_density && !dt_chosen) {
            var.dt = compute_dt(param, var);
            dt_chosen = true;
        }
        if (finite_density) {
            hydraulic_step.advance(param,var);
            if (current_pressure) {
                if (param.control.is_using_mixed_stress)
                    NMD_stress(param, var, *var.stress, *var.ntmp, *var.etmp,
                               param.mat.is_plane_strain ? var.stressyy : nullptr);
                update_force(param,var,*var.force,*var.force_residual,*var.tmp_result);
                update_velocity(var,*var.vel);
                apply_platen_velocity(param,var,*var.vel);
                apply_vbcs(param,var,*var.vel);
                var.l2_residual = calculate_residual_force(var,*var.force_residual);
            }
            var.dt = compute_dt(param,var);
            compute_mass(param,var,var.max_vbc_val,*var.volume_n,*var.mass,*var.tmass,
                         *var.hmass,*var.ymass,*var.tmp_result);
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
        if (var.mat->rheol_type & MatProps::rh_elastic)
            rotate_stress(param, var, *var.stress, *var.strain, rotation_dt);

        // Drain the async rotate_stress: the monitor and the slow-step updates below read
        // stress and strain on the host.
        #pragma acc wait
        monitor_write_if_due(param, var);

        if (slow_step && param.control.is_compaction_flow())
            update_cf_cfl_guard(param, var);
        // Sediment can introduce a faster Maxwell mode between slow updates.
        const bool new_ti_limit = surface_material_changed && param.control.fixed_dt == 0 &&
            param.mat.rheol_type == MatProps::rh_maxwell &&
            (!param.mat.ti_stiffness.empty() || !param.mat.ti_viscosity_ratios.empty());
        if ((slow_step || new_ti_limit) && !dt_chosen) {
            var.dt = compute_dt(param, var);
        }

        #pragma acc wait

        info_display_accumulate(var);

#ifdef NPROF_DETAIL
        nvtxRangePop();
#endif

        if (param.sim.is_outputting_averaged_fields)
            var.output->average_fields(var);

        update_earthquake_tracking(param, var, earthquake);

        const int last_frame_before = var.output->last_frame();
        if (param.control.use_global_velocity_scaling) {
            handle_ats_output(param, var, *var.output, earthquake, next_regular_frame);
        } else {
            if (regular_output_is_due(param, var, next_regular_frame, false)) {
                // A step frame held back past later targets (averaged output) counts them too.
                int following = next_regular_frame + 1;
                if (param.sim.output_step_interval != std::numeric_limits<int>::max())
                    following = std::max(following, static_cast<int>(
                        (var.steps - var.output_start_step) / param.sim.output_step_interval + 1));
                var.output_next_regular_frame = following;
                var.output->write(var);
                // control.dt_collapse_factor: this interval's smallest dt_elastic is the next one's
                // reference (an interval without a compute_dt keeps the old one).
                if (var.dt_elastic_win_min < std::numeric_limits<double>::max())
                    var.dt_elastic_ref = var.dt_elastic_win_min;
                var.dt_elastic_win_min = std::numeric_limits<double>::max();

                next_regular_frame = following;
                var.reference_frame_time = var.output_start_time +
                    next_regular_frame * reference_interval_in_yr * YEAR2SEC;

            }
        }
        // Either output path: a frame written this step has a fresh .compaction row.
        if (param.control.is_compaction_flow() &&
            var.output->last_frame() != last_frame_before)
            check_cf_checkerboard(param, var);
        // The last step's frame, before its remesh, off the schedule: the next regular frame
        // stays due for a restart with larger limits.
        if (!continues() && var.output->last_frame_step() != var.steps)
            var.output->write(var);

        // A checkerboard stop ends the loop at its frame: no remesh (nor its frames) after it.
        if (!var.cf_cb_stopped && var.steps % param.mesh.quality_check_step_interval == 0) {
            double min_quality = remesh_if_needed(param, var);

            if (var.steps >= var.info_display_next_step) {
                heat_report.warn(var.steps);
                InfoDisplayContext ctx;
                ctx.min_quality = min_quality;
                ctx.frame = var.output->last_frame();
                info_display_line(param, var, ctx);
#ifdef HAS_GOSPL_CPP_INTERFACE
                if (var.gospl_driver != nullptr)
                    var.gospl_driver->print_coupling_summary();
#endif

                var.info_display_next_step = var.steps + param.sim.info_display_step_interval;
            }
        }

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
    // No per-step time when the run made no step (max_steps = 0).
    if (var.steps > 0)
        std::cout << "/ " << var.steps << " = " << std::setprecision(6)
            << computation_time * 1.e-9 / var.steps << " s/step";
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

    write_manifest_end(param, manifest, var, var.steps - first_step,
                       duration_ns, init_time, computation_time, peak_rss_gib);
#ifdef USEMPI
    mpi.report();
#endif
    return 0;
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
