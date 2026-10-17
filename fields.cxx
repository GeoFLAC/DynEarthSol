#include <cstdio>
#include <memory>
#include <iostream>
#include <limits>

#include "constants.hpp"
#include "parameters.hpp"
#include "bc.hpp"
#include "matprops.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "mpi_simulation.hpp"
#include "hydraulics.hpp"
#include "utils.hpp"
#include "compaction_flow.hpp"
#include "point_sources.hpp"

// Nodal point-source fields, sized to the current mesh.
static void allocate_source_fields(const Param &param, Variables &var)
{
    const int n = var.nnode;
    delete var.fluid_point_source;
    var.fluid_point_source = param.fluid_point_sources.enabled ? new double_vec(n,0) : nullptr;
    delete var.heat_source;
    var.heat_source = param.heat_point_sources.enabled ? new double_vec(n,0) : nullptr;
    delete var.injected_volume_rate;
    delete var.injected_heat_rate;
    var.injected_volume_rate = param.fluid_point_sources.temperature.empty() ? nullptr : new double_vec(n,0);
    var.injected_heat_rate = param.fluid_point_sources.temperature.empty() ? nullptr : new double_vec(n,0);
}

void allocate_variables(const Param &param, Variables& var, bool saved_structure)
{
    const int n = var.nnode;
    const int e = var.nelem;

    var.volume = new double_vec(e);
    var.volume_n = new double_vec(n);
    // element centroids, refreshed by update_elem_centroid() at the top of every step
    var.coord_e = new array_t(e, 0);
    // the per-step surface reference of the compaction-flow kernels (parameters.hpp)
    var.surf_ref = new SurfaceReference();

    var.mass = new double_vec(n);
    var.tmass = new double_vec(n);
    var.ymass = new double_vec(n);
    var.temperature_old = new double_vec(n);
    var.edvoldt = new double_vec(e);
    var.deform_type = new int_vec(e, -1);

    allocate_hydraulic_state(var);
    if (param.control.fluid_mass_option == 1) {
        var.fluid_reference_temperature = param.bc.surface_temperature;
        var.fluid_split = new double_vec(n,0);
        var.solid_mass = new double_vec(n,0);
        var.solid_capacity = new double_vec(n,0);
        var.pending_temperature = new double_vec(n,0);
        if (has_temperature_transport(param)) {
            var.energy_balance = new double_vec(6,0);
            var.split_energy_balance.assign(2,0);
        }
        var.fluid_balance->assign(6,0);
    }
    allocate_source_fields(param, var);
    // A restart reads the porosity from its frame before this call.
    if (!var.porosity) {
        var.porosity = new double_vec(e, 0.0);
        initialize_porosity(param, var);
    }
    if (std::any_of(param.mat.dual_porosity_exchange.begin(), param.mat.dual_porosity_exchange.end(),
                    [](double h) { return h > 0; }))
        var.matrix_pressure = new double_vec(e, 0);
    if (param.control.has_thermal_pressurization ||
        (param.control.hydraulic_porosity_evolves() && param.control.fluid_mass_option == 0 &&
         has_temperature_transport(param)))
        var.old_temperature = new double_vec(var.nnode);
    if (param.control.has_shear_heating) {
        var.shear_heating_rate = new double_vec(e, 0);
        var.pending_shear_heat = new double_vec(e, 0);
    }
    // Compaction-flow compaction flow (control.porosity_evolution_option = 3): element-centered pore
    // pressure. Allocated unconditionally (like ppressure); only used/initialized when
    // the flag is on, so flag-off runs are unaffected.
    var.fluid_pressure = new double_vec(e, 0.0);
    var.darcy_flux = new array_t(n, 0.0);   // nodal flux vector (element Darcy flux q projected volume-weighted onto the nodes), recomputed each step
    var.vel_d  = new array_t(n, 0.0);   // nodal segregation velocity
    var.phi_n      = new double_vec(n, 0.0); // nodal porosity (projected porosity)
    var.vel_s      = new array_t(n, 0.0);     // nodal solid velocity
    var.zeta       = new double_vec(e, 0.0); // compaction viscosity
    var.pf_target  = new double_vec(e, 0.0); // target pore pressure
    // Scratch for the compaction-flow subcycle-averaged div(q) (control.compaction_substep_max > 1); contents live only
    var.divq_avg = new double_vec(e, 0.0);
    // melt-borne advective heating rate [W/m^3]; rewritten every step by update_temperature and
    // NN-remapped at remesh (nn-interpolation.cxx), so it is not recreated in reallocate_variables
    var.cf_adv_heat_rate = new double_vec(e, 0.0);
    // compaction-flow budget accumulators (cumulative melt removed per mechanism, see parameters.hpp);
    // NOT mesh-sized, survives remeshing untouched, checkpointed (restart reads it if present).
    for (int i = 0; i < 10; ++i) var.cf_budget[i] = 0.0;
    var.cf_nsub = 1;
    var.cf_nsub_demand = 0;
    var.cf_nsub_cap_warned = false;
    var.cf_nyield = 0;
    var.cf_nhold  = 0;
    var.cf_ncavit = 0;
    var.cf_pe_max = 0.0;
    var.cf_lam_dil_max = 0.0;
    var.cf_melt_extruded = 0.0;
    var.cf_depo_extruded = 0.0;
    var.cf_heat_extruded = 0.0;
    var.cf_heat_adv = 0.0;
    var.cf_heat_rock = 0.0;
    var.cf_nsolid_markers = 0;
    var.cf_extr_warned = false;
    var.cf_pt_resid_pf = -1.0;   // -1 = no data (see parameters.hpp)
    var.cf_pt_resid_ps = -1.0;
    var.cf_cfl_eff = param.control.compaction_cfl_factor; // restart overwrites it from the checkpoint
    var.cf_pt_resid_win = 0.0;
    var.cf_cfl_eff_min = param.control.compaction_cfl_factor;
    var.cf_mu_rmax = -1.0;
    var.cf_nsweeps_max = 0;
    var.cf_aa_nfallback = 0;
    var.cf_aa_iters_total = 0;
    var.cf_aa_solves_total = 0;
    var.cf_aa_fallback_total = 0;
    var.cf_aa_fb_substeps_total = 0;
    var.cf_aa_iters_pending_max = 0;
    var.cf_nsolve_noconv = 0;    // decomp-solve non-convergence counter
    var.cf_nsolve_nonmono = 0;   // decomp-solve non-monotone-root counter
    // Lagged mean stress for the fixed-stress RATE coupling (control.compaction_fixed_stress). Allocated
    // unconditionally; NOT remesh-interpolated -- refilled from the remapped stress at the end
    // of every remesh (see remeshing.cxx) and reallocated in reset (below).
    var.cf_ps_old = new double_vec(e, 0.0);
    // PT-sweep scratch (control.compaction_pt_sweeps > 1): frozen substep-start pf/P_c.
    var.cf_pf_start = new double_vec(e, 0.0);
    var.cf_phi_vap       = new double_vec(e, 0.0);   // cavitation void porosity (persistent)
    var.cf_phi_vap_start = new double_vec(e, 0.0);
    var.cf_damage        = new double_vec(e, 0.0);   // plastic damage D (persistent, like plstrain)
    var.cf_pf_prev  = new double_vec(e, 0.0);  // pre-final-sweep iterates (PT-sweep residual)
    var.cf_ps_prev  = new double_vec(e, 0.0);
    const std::size_t eaa = (param.control.compaction_pressure_solver == cf_pf_anderson) ? std::size_t(e) : 0;
    var.cf_aa_hist  = new double_vec(2 * CF_AA_SLOTS * eaa, 0.0);   // Anderson scratch (one substep)
    var.cf_aa_x     = new double_vec(eaa, 0.0);
    var.cf_aa_pc0   = new double_vec(eaa, 0.0);
    var.cf_aa_phin0 = new double_vec(eaa ? std::size_t(n) : 0, 0.0);
    var.cf_psi_ref_n = new double_vec(n, 0.0);  // per-step nodal reference head cache
    var.cf_psi_n     = new double_vec(n, 0.0);  // per-chain Darcy scratch (see compaction_flow.cxx)
    var.cf_psi_e     = new double_vec(e, 0.0);
    // Sized only when compaction-flow is on: cf_shpd alone is NDIMS*NODES_PER_ELEM doubles/element
    // (96 B in 3-D, twice var.stress), and every remesh reallocates it.
    const std::size_t ecf = param.control.is_compaction_flow()
        ? std::size_t(e) : 0;
    var.cf_ten_max   = new double_vec(ecf, 0.0);
    var.cf_msrc_e    = new double_vec(ecf, 0.0);
    var.rock_melt_rate   = new double_vec(ecf, 0.0);
    // the pair's smoothed copy (dynearthsol.cxx, the melting section)
    const std::size_t enmd = (param.control.compaction_yp_pair && param.bc.melting_law != cf_melting_off) ? ecf : 0;
    var.rock_melt_rate_nmd = new double_vec(enmd, 0.0);
    var.rock_melt_phi_eq = new double_vec(ecf, 0.0);
    var.rock_melt_depl   = new double_vec(ecf, 0.0);
    var.rock_solid_acc   = new double_vec(e, 0.0);   // persistent: NN-remapped, not reset here
    var.cf_divq_raw  = new double_vec(ecf, 0.0);
    var.cf_divq_clip = new double_vec(ecf, 0.0);
    var.cf_divq_phi  = new double_vec(param.control.compaction_facet_gate ? ecf : 0, 0.0);
    var.cf_facet_F   = new double_vec(param.control.compaction_facet_gate ? ecf*NODES_PER_ELEM : 0, 0.0);
    var.cf_ev_flag   = new double_vec(ecf, 0.0);
    var.cf_ev_deps   = new double_vec(ecf, 0.0);
    var.cf_shpd      = new double_vec(ecf*NDIMS*NODES_PER_ELEM, 0.0);
    var.cf_q_e       = new array_t(e, 0.0);
    // Y&P pair: substep-start stress DIAGONALS (NDIMS per element) for the exact sweep restore.
    var.cf_stress_start = new double_vec(std::size_t(e)*NDIMS, 0.0);
    var.cf_solid_row    = new double_vec(std::size_t(e)*4, 0.0);
    var.cf_pj_it        = new double_vec(param.control.compaction_pressure_jump_rate > 0.0 ? e : 0, 0.0);
    var.cf_gate_e       = new double_vec(e, 0.0);   // facet-gate phi-row mask
    var.cf_dphi_pl_rate = new double_vec(e, 0.0); // C3 dilatancy demand rate (per-step derived)
    var.cf_dphi_pl_eff  = new double_vec(e, 0.0); // C3 effective rate = demand*g_fill (per-substep)
    if (param.control.hydraulic_porosity_evolves())
        var.pore_strain = new double_vec(e, 0);
    if (saved_structure || param.control.porosity_evolution_option == 2 || !param.mat.critical_state_porosity.empty())
        var.plastic_porosity = new double_vec(e,0);
    if (param.control.hydraulic_porosity_evolves() &&
        std::find(param.ic.porosity.begin(),param.ic.porosity.end(),0.) != param.ic.porosity.end()) {
        var.created_pores = new double_vec(e*NODES_PER_ELEM,0);
        var.pore_fill = new double_vec(n,0);
    }
    if (std::any_of(param.mat.pore_recovery_time.begin(), param.mat.pore_recovery_time.end(),
                    [](double t) { return t > 0; })) {
        var.pore_dilation = new double_vec(e,0);
        var.pore_recovery = new double_vec(e,0);
    }

    {
        // these fields are reallocated during remeshing interpolation
        var.stress = new tensor_t(e, 0);
        var.stressyy = new double_vec(e, 0);
        var.volume_old = new double_vec(e); // for dv remeshing interpolation
        var.temperature = new double_vec(n);
        var.coord0 = new array_t(n);
        var.plstrain = new double_vec(e);
        var.delta_plstrain = new double_vec(e);
        var.plstrain_remesh = new double_vec(e);
        var.phi_excess_remesh = new double_vec(e);
        var.vol_drift = new double_vec(e, 0.0); // NMD sub-patch volumetric drift, cumulative
        var.vol_ref = new double_vec(e, 0.0);   // NMD reference volume, seeded from volume in init
        var.vel = new array_t(n, 0);
        var.strain = new tensor_t(e, 0);
        var.radiogenic_source = new double_vec(e, 0);
        var.dyn_fric_coeff = new double_vec(e);
        var.state_variable = new double_vec(e);
        var.viscosity = new double_vec(e, param.mat.visc_max);

        var.compaction = new double_vec(e, 0.0); // compaction pressure P_c (Maxwell-relaxed)
        var.divq       = new double_vec(e, 0.0); // div(Darcy flux) for compaction flow

    }

    var.ntmp = new double_vec(n);
    var.dpressure = new double_vec(e, 0);
    var.ref_pressure_e = new double_vec(e, 0);

    var.force = new array_t(n, 0);
    var.force_residual = new array_t(n, 0);
    if (param.control.has_PT) var.PT_force_residual_valid = false;
    if (param.control.has_highpass_damping) var.vel_highpass_mean = new array_t(n, 0);

    var.strain_rate = new tensor_t(e, 0);

    if (var.pore_dilation || var.plastic_porosity || var.created_pores)
        var.pore_plastic_increment = new double_vec(e,0);
    var.mat = new MatProps(param, var);
    if (param.control.has_hydraulic_diffusion && param.control.has_poroelastic_pressure_feedback &&
        (param.mat.rheol_type & MatProps::rh_plastic) &&
        (!var.mat->has_partial_saturation || var.fluid_split)) {
        for (int m = 0; m < param.mat.nmat; ++m) {
            if (param.ic.porosity[m] > 0 && (param.mat.biot_coeff[m] != param.mat.failure_pressure_coeff[m] ||
                (!param.mat.frames.empty() && param.mat.frames[m].limit > 0))) {
                var.plastic_pore_content = new double_vec(e, 0);
                var.pending_plastic_pore_content = new double_vec(e, 0);
                break;
            }
        }
    }

    var.tmp_result = new elem_cache(e);
    var.etmp = new double_vec(e);
    var.etmp_int = new int_vec(e);
}


void reallocate_tmp(const Param& param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    renew(var.ntmp, n);

    renew(var.tmp_result, e);
    renew(var.etmp, e);
    renew(var.etmp_int, e);
}


void reallocate_variables(const Param& param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    if (var.fluid_split) {
        var.fluid_split->resize(n);
        var.solid_mass->resize(n);
        var.solid_capacity->resize(n);
        var.pending_temperature->resize(n);
    }

    renew(var.volume_n, n);

    // ContentRemap::transfer sizes and fills a hydraulic porosity; the element remap, a melt fraction.
    if (!param.has_porosity() && !param.porosity_is_melt()) var.porosity->assign(e, 0.0);

    renew(var.coord_e, e, 0);

    renew(var.mass, n);
    renew(var.tmass, n);

    reset_hydraulic_assembly(param, var);
    allocate_source_fields(param, var);
    renew(var.ymass, n);

    renew(var.temperature_old, n);

    renew(var.edvoldt, e);
    if (var.pore_recovery) var.pore_recovery->assign(e, 0.0);


    renew(var.dpressure, e, 0);
    renew(var.ref_pressure_e, e, 0);
    renew(var.viscosity, e,param.mat.visc_max);

    // barycentric_node_interpolation already sized force to n and filled it with the stress
    // projection's target (the pre-remesh residual density) -- keep it.
    if ((int)var.force->size() != n)
        die(EXIT_INTERNAL_ASSERT, "stress projection: var.force not resized by the nodal interpolation");

    renew(var.force_residual, n, 0);
    if (param.control.has_PT) var.PT_force_residual_valid = false;

    renew(var.strain_rate, e, 0);

    // The prescribed-slip band belongs to the old mesh; the next step that applies slip
    // selects it again on this one (prepare_prescribed_slip).
    delete var.slip_eigenstrain;
    var.slip_eigenstrain = nullptr;

    // var.stress and var.stressyy are NOT reallocated here: the NN interpolation
    // already swapped in remapped copies sized to the new mesh, which
    // spr_node_to_elem reads before overwriting with the SPR average.

    // var.fluid_pressure is NOT reallocated here: the NN interpolation already swapped in a
    // remapped copy (untouched elements verbatim), which spr_node_to_elem
    // reads before overwriting CHANGED elements with the SPR average.

    // var.vol_drift is NOT reallocated here: NN-remapped by nn_interpolate_elem_fields
    // (its only resize). Re-adding a reset here releases the held penalty stress.
    renew(var.darcy_flux, var.nnode, 0.0);

    renew(var.vel_d, var.nnode, 0.0);

    renew(var.phi_n, var.nnode, 0.0);

    renew(var.zeta, var.nelem, 0.0);

    renew(var.pf_target, var.nelem, 0.0);

    renew(var.divq_avg, e, 0.0);

    // Fixed-stress lagged trace: sized to the new mesh here, REFILLED from the remapped
    // stress at the end of the remesh flow (remeshing.cxx), so the first post-remesh
    // rate increment is exactly zero.
    renew(var.cf_ps_old, var.nelem, 0.0);

    // PT-sweep scratch: contents live only within one substep, plain resize.
    renew(var.cf_pf_start, var.nelem, 0.0);
    // var.cf_phi_vap is NOT reallocated here: NN-remapped like fluid_pressure (persistent state).
    renew(var.cf_phi_vap_start, var.nelem, 0.0);
    renew(var.cf_pf_prev, var.nelem, 0.0);
    renew(var.cf_ps_prev, var.nelem, 0.0);
    const std::size_t eaa = (param.control.compaction_pressure_solver == cf_pf_anderson) ? std::size_t(var.nelem) : 0;
    renew(var.cf_aa_hist, 2 * CF_AA_SLOTS * eaa, 0.0);
    renew(var.cf_aa_x, eaa, 0.0);
    renew(var.cf_aa_pc0, eaa, 0.0);
    renew(var.cf_aa_phin0, eaa ? std::size_t(var.nnode) : 0, 0.0);
    renew(var.cf_psi_ref_n, var.nnode, 0.0);
    renew(var.cf_psi_n, var.nnode, 0.0);
    renew(var.cf_psi_e, var.nelem, 0.0);
    const std::size_t ecf = param.control.is_compaction_flow()
        ? std::size_t(var.nelem) : 0;
    renew(var.cf_ten_max, ecf, 0.0);
    renew(var.cf_msrc_e, ecf, 0.0);
    renew(var.rock_melt_rate, ecf, 0.0);
    const std::size_t enmd = (param.control.compaction_yp_pair && param.bc.melting_law != cf_melting_off) ? ecf : 0;
    renew(var.rock_melt_rate_nmd, enmd, 0.0);
    renew(var.rock_melt_phi_eq, ecf, 0.0);
    renew(var.rock_melt_depl, ecf, 0.0);
    // var.rock_solid_acc is NOT reallocated here: NN-remapped like cf_phi_vap (persistent state).
    renew(var.cf_divq_raw, ecf, 0.0);
    renew(var.cf_divq_clip, ecf, 0.0);
    renew(var.cf_divq_phi, param.control.compaction_facet_gate ? ecf : 0, 0.0);
    renew(var.cf_facet_F, param.control.compaction_facet_gate ? ecf*NODES_PER_ELEM : 0, 0.0);
    renew(var.cf_ev_flag, ecf, 0.0);
    renew(var.cf_ev_deps, ecf, 0.0);
    renew(var.cf_shpd, ecf*NDIMS*NODES_PER_ELEM, 0.0);
    renew(var.cf_q_e, var.nelem, 0.0);
    renew(var.cf_stress_start, std::size_t(var.nelem)*NDIMS, 0.0);
    renew(var.cf_solid_row, std::size_t(var.nelem)*4, 0.0);
    renew(var.cf_pj_it, param.control.compaction_pressure_jump_rate > 0.0 ? var.nelem : 0, 0.0);
    renew(var.cf_gate_e, var.nelem, 0.0);
    delete var.cf_dphi_pl_rate;
    var.cf_dphi_pl_rate = new double_vec(var.nelem, 0.0);
    delete var.cf_dphi_pl_eff;
    var.cf_dphi_pl_eff = new double_vec(var.nelem, 0.0);

    // In every run, not only under hydraulic diffusion: an element field must match the current mesh
    // (the initial melt refinement re-runs the lithostat IC, which writes it, after a remesh).
    renew(var.old_mean_stress, var.nelem);

    // Must run AFTER remap_markers(), which deletes and recreates *var.elemmarkers:
    // MatProps binds it by REFERENCE and its constructor seeds the property-mean cache.
    // Called earlier the cache is built from empty counts -- wrong means, not a crash.
    // It also binds strain_rate, recreated above. remesh() freed it (null) when the old
    // mesh was moved out.
    renew(var.mat, param, var);

    renew(var.deform_type, e, -1);

}


namespace {
struct ThermalOperator {
    double row[NODES_PER_ELEM][NODES_PER_ELEM];
};

// Galerkin transport with symmetric graph diffusion for advection; rows sum
// to zero. Zero flow retains ordinary Galerkin conduction on obtuse elements.
#pragma acc routine seq
void thermal_transport_operator(const Param &param, const Variables &var, int e,
                                double a[NODES_PER_ELEM][NODES_PER_ELEM])
{
    double g[NDIMS][NODES_PER_ELEM];
    get_shape_gradients(var, e, g);
    double q[NDIMS];
    hydraulic_element_flux(param, var, e, q, g);
    const double kv = param.control.has_thermal_diffusion ? var.mat->k(e)*(*var.volume)[e] : 0;
    const double cv = var.mat->rho_fluid_reference(e)*var.mat->cp_fluid(e)*
        (*var.volume)[e]/NODES_PER_ELEM;
    const auto* shape = kv != 0 && var.mat->has_conductivity_shape
        ? &var.mat->conductivity_shape_at(e) : nullptr;
    const bool tensor = shape && shape->anisotropic;
    double c[NODES_PER_ELEM];  // lumped advection; the same for every test node
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        c[j] = 0;
        for (int d = 0; d < NDIMS; ++d) c[j] += cv*q[d]*g[d][j];
        double projected[NDIMS];
        if (tensor) {
            double gradient[NDIMS];
            for (int d = 0; d < NDIMS; ++d) gradient[d] = g[d][j];
            shape->apply(gradient, kv, projected);
        }
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            a[i][j] = c[j];
            for (int d = 0; d < NDIMS; ++d)
                a[i][j] += tensor ? g[d][i]*projected[d] : kv*g[d][i]*g[d][j];
        }
    }
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int j = i+1; j < NODES_PER_ELEM; ++j) {
            // Low-order graph diffusion (Kuzmin and Turek, 2002), limited to
            // the positive coupling added by advection.
            const double diffusion = std::max(0.0, std::min(std::max(a[i][j], a[j][i]),
                                                            std::max(c[i], c[j])));
            a[i][j] -= diffusion; a[j][i] -= diffusion;
            a[i][i] += diffusion; a[j][j] += diffusion;
        }
}
} // namespace

#pragma acc routine seq
static double temperature_boundary_at_node(const Param &param, const Variables &var, int side, int node)
{
    const double reference_temperature = thermal_boundary_value(param, side);
    if (!param.bc.tbc_adiabatic[side] || param.control.gravity == 0.) return reference_temperature;

    // A shared boundary node has one material adiabat across its incident fixed faces.
    uint face_flag = 0;
    for (int i = 0; i < nbdrytypes_hydro; ++i)
        if (param.bc.tbc[i] == 1 && param.bc.tbc_adiabatic[i]) face_flag |= 1u << i;
    face_flag &= (*var.bcflag)[node];
    const int count = var.support.size(node);
    const int *elements = var.support.patch(node);
    const int *corners = var.support.local(node);
    double measure = 0., gradient = 0.;
    // Use the exterior facets touching this node, with the same facet measure
    // as the lumped P1 boundary mass. A facet shared by two cells is interior
    // even when all its corners lie on a curved boundary.
    for (int k = 0; k < count; ++k) {
        const int e = elements[k];
        const auto cell = (*var.connectivity)[e];
        for (int f = 0; f < FACETS_PER_ELEM; ++f) {
            int nodes[NODES_PER_FACET];
            uint flags = face_flag;
            bool includes_node = false;
            for (int j = 0; j < NODES_PER_FACET; ++j) {
                const int corner = j + (j >= f); // facet f omits corner f
                includes_node |= corner == corners[k];
                nodes[j] = cell[corner];
                flags &= (*var.bcflag)[nodes[j]];
            }
            if (!includes_node || !flags) continue;
            bool exterior = true;
            for (int q = 0; q < count && exterior; ++q) {
                if (q == k) continue;
                const auto other = (*var.connectivity)[elements[q]];
                int common = 0;
                for (int j = 0; j < NODES_PER_FACET; ++j)
                    for (int i = 0; i < NODES_PER_ELEM; ++i)
                        common += other[i] == nodes[j];
                exterior = common != NODES_PER_FACET;
            }
            if (!exterior) continue;
            const double area = compute_facet_measure(var.coord->view_const(nodes));
            measure += area;
            gradient += area * adiabatic_gradient(var.mat->alpha_solid(e), param.control.gravity,
                                                   var.mat->specific_heat(e));
        }
    }
    return adiabatic_temperature(reference_temperature, param.bc.tbc_reference_depth[side],
                                 gradient / measure, (*var.coord)[node][NDIMS-1]);
}

#pragma acc routine seq
bool prescribed_temperature(const Param &param, const Variables &var, int n, double &value)
{
    if (!param.bc.has_nondefault_temperature_boundary && !param.control.has_thermal_diffusion &&
        !param.control.has_darcy_heat_advection) return false;
    const uint flags = (*var.bcflag)[n];
    for (int i = 0; i < nbdrytypes_hydro; ++i)
        if (param.bc.tbc[i] == 1 && (flags & (1u << i))) {
            value = temperature_boundary_at_node(param, var, i, n);
            return true;
        }
    return false;
}

void validate_temperature_bcs(const Param &param, const Variables &var, double_vec *temperature)
{
    if (!param.bc.has_nondefault_temperature_boundary) return;
    for (int n = 0; n < var.nnode; ++n) {
        const uint flags = (*var.bcflag)[n];
        bool fixed = false;
        double value = 0;
        for (int i = 0; i < nbdrytypes_hydro; ++i) {
            if (param.bc.tbc[i] != 1 || !(flags & (1u << i))) continue;
            const double next = temperature_boundary_at_node(param, var, i, n);
            if (!std::isfinite(next) || (fixed && std::abs(next-value) > 1e-12*std::max(1.0, std::abs(value))))
                die(EXIT_CONFIG_VALUE, "Intersecting temperature boundaries require equal finite values.");
            fixed = true; value = next;
        }
        if (fixed && temperature) (*temperature)[n] = value;
    }
}

// Stops when an assembled point source reaches a fixed-temperature node or,
// with check_capacity, a node without positive heat capacity. A point deposits
// only on the nodes of its owner element.
static void check_point_source_nodes(const Param &param, const Variables &var,
                                     const Injection &injection, const PointSourceOwners &owners,
                                     const double_vec &source, bool check_capacity, const char *message)
{
    for (int p = 0; p < injection.num_points; ++p) {
        const int e = mpi_local_element(var, owners.element[p]);
        if (e < 0) continue;
        ConstConnAccessor conn = (*var.connectivity)[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int n = conn[i];
            double prescribed = 0;
            if (source[n] != 0 &&
                (prescribed_temperature(param, var, n, prescribed) ||
                 (check_capacity && !((*var.tmass)[n] > 0 && std::isfinite((*var.tmass)[n])))))
                die(EXIT_RUNTIME_LOOKUP, message);
        }
    }
}

// Volumetric heat capacity of the injected fluid, from the reference material.
static double inflow_capacity(const Param &param)
{
    const int m = hydraulic_reference_material(param);
    return param.mat.fluid_rho0[m] * param.mat.fluid_heat_capacity[m];
}

// Fluid injected at a prescribed temperature over [start, stop]: the nodal
// injected volume rate Q_n and its temperature-weighted sum. Extraction leaves
// at the local temperature, which the advective transport already carries, so
// extracting points are left out.
static void assemble_inflow(const Param &param, const Variables &var, double start, double stop,
                            bool peak_rate = false)
{
    const Injection &source = param.fluid_point_sources;
    double_vec injecting(source.num_points);
    for (int p = 0; p < source.num_points; ++p) {
        injecting[p] = source.rate[p] > 0 ? 1.0 : 0.0;
    }
    assemble_point_sources(source, var.fluid_points, var, var.time, start, stop, *var.injected_volume_rate, nullptr, &injecting, peak_rate,
                           peak_rate ? nullptr : var.injected_heat_rate, peak_rate ? nullptr : &source.temperature);
}

static double temperature_step_limit(const Param &param, const Variables &var, elem_cache &work,
                                     ThermalOperator *prepared)
{
    // Absolute element rows bound the assembled lumped transport operator.
    // Half the forward-Euler spectral bound leaves a stability margin.
    // These kernels run off the async queue: let it finish with work and the
    // masses first.
    #pragma acc wait
    const int mpi_ee = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, work) firstprivate(mpi_ee, prepared)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ee) deviceptr(prepared)
    for (int e = 0; e < mpi_ee; ++e) {
        if (param.control.has_darcy_heat_advection) {
            double a[NODES_PER_ELEM][NODES_PER_ELEM];
            thermal_transport_operator(param, var, e, a);
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                double row = 0;
                for (int j = 0; j < NODES_PER_ELEM; ++j) {
                    row += std::abs(a[i][j]);
                    if (prepared) prepared[e].row[i][j] = a[i][j];
                }
                work[e][i] = row;
            }
            continue;
        }
        double g[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, g);
        const double kv = var.mat->k(e)*(*var.volume)[e];
        const auto& shape = var.mat->conductivity_shape_at(e);
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            work[e][i] = kv * shape.row_sum(g, i);
    }
    // Ghost elements take their rows from the ranks that own them.
    mpi_sync(var, work, MpiEntity::Element, NODES_PER_ELEM);
    // Injected fluid relaxes the node towards its temperature at rate rho_f c_f Q_n.
    const double capacity = var.injected_volume_rate ? inflow_capacity(param) : 0.0;
    return nodal_step_limit(var, work, *var.tmass, std::numeric_limits<double>::max(),
                            var.injected_volume_rate, capacity);
}

double nodal_step_limit(const Variables &var, const elem_cache &work, const double_vec &mass,
                        double limit, const double_vec *inflow, double capacity)
{
    const int mpi_ne = mpi_node_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, work, mass) firstprivate(inflow, capacity, mpi_ne) reduction(min:limit)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ne) reduction(min:limit)
    for (int n = 0; n < mpi_ne; ++n) {
        double row = 0;
        const int *patch = var.support.patch(n), *local = var.support.local(n);
        for (int k = 0; k < var.support.size(n); ++k) row += work[patch[k]][local[k]];
        if (inflow) row += capacity * (*inflow)[n];
        if (row > 0 && mass[n] > 0)
            limit = std::min(limit, mass[n] / row);
    }
    #pragma acc wait
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->minimum(&limit, 1);
#endif
    return limit;
}

static void temperature_step(const Param &param, const Variables &var,
                             double_vec &temperature, elem_cache &tmp_result,
                             double dt, double time, const ThermalOperator *prepared,
                             double &pe_max_out, double &heat_adv)
{
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);
    if (param.heat_point_sources.enabled) {
        assemble_point_sources(param.heat_point_sources, var.heat_points, var, var.time,
                               time - dt, time, *var.heat_source);
        check_point_source_nodes(param, var, param.heat_point_sources, var.heat_points, *var.heat_source, true,
                                 "A heat point source reaches a fixed-temperature node or nonpositive heat capacity.");
    }
    const double capacity = var.injected_volume_rate ? inflow_capacity(param) : 0.0;
    if (var.injected_volume_rate) {
        assemble_inflow(param, var, time-dt, time);
        check_point_source_nodes(param, var, param.fluid_point_sources, var.fluid_points, *var.injected_volume_rate, false,
                                 "Fluid injected at a temperature reaches a fixed-temperature node.");
    }
    PROFILE_RANGE(__FUNCTION__);
    // compaction-flow thermal advection (doc/dev/compaction-flow-thermal.md): the melt moves relative
    // to the Lagrangian mesh with the Darcy flux q and carries sensible heat the mesh frame
    // does not see -- the advection source -rho_f*cp_f*(q . grad T) is assembled below like
    // the other element sources, gated at the percolation floor and streamline-upwinded (see
    // the element loop). res_pe_fmax tracks the cell Peclet of the centered term (the advective
    // Courant number when conduction is off).
    // UNCONDITIONAL under compaction flow: has_thermal_diffusion does not gate
    // it -- with that flag off this function still runs and assembles the advection term ALONE
    // (cond == false below). What the flag still gates is conduction and every heat SOURCE
    // (radiogenic and the extrusion heat in bc.cxx); validate_parameters
    // rejects arming a source in that mode rather than dropping it silently.
    bool cf_adv = param.control.is_compaction_flow();
    bool cond = param.control.has_thermal_diffusion;
    double pe_max = 0.0;
    // Diagnostic energy ledgers (.compaction): the heat each term ACTUALLY applied this step, summed over
    // the domain. Power, not energy -- multiplied by dt after the region. Heating positive.
    double p_adv = 0.0;
#ifndef ACC
    #pragma omp parallel default(none) shared(param,var,temperature,tmp_result,cf_adv,cond,pe_max,p_adv) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,dt,capacity,prepared)
#endif
    {
#ifndef ACC
        #pragma omp for reduction(max:pe_max) reduction(+:p_adv)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(max:pe_max) reduction(+:p_adv) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne) deviceptr(prepared)
        for (int e=mpi_eb; e<mpi_ee;e++) {
            // diffusion matrix

            ConstConnAccessor conn = (*var.connectivity)[e];
            ElemCacheAccessor tr = tmp_result[e];
            const bool transport_heat = param.control.has_thermal_diffusion || param.control.has_darcy_heat_advection;
            // Without transport_heat, compaction flow assembles the melt-borne term alone.
            double rh = transport_heat ?
                (*var.radiogenic_source)[e] * (*var.volume)[e] * var.mat->rho(e) / NODES_PER_ELEM : 0;
            if (var.mat->use_saturated_heat_capacity) rh *= 1-var.mat->phi(e);
            // Integrate the previous accepted energy, not its old power times
            // this step's possibly different dt. Each substep consumes its share.
            if (var.pending_shear_heat) rh += (*var.pending_shear_heat)[e] / (NODES_PER_ELEM * var.dt);
            if (!transport_heat && !cf_adv) {
                for (int i = 0; i < NODES_PER_ELEM; ++i) tr[i] = -rh;
                continue;
            }
            double transport[NODES_PER_ELEM][NODES_PER_ELEM];
            if (param.control.has_darcy_heat_advection && !prepared)
                thermal_transport_operator(param, var, e, transport);
            // Advection-only mode (cond == false) sets kv to an artificial conductivity below.
            double kv = !param.control.has_darcy_heat_advection && param.control.has_thermal_diffusion
                ? var.mat->k(e)*(*var.volume)[e] : 0;
            const auto* shape = !param.control.has_darcy_heat_advection && var.mat->has_conductivity_shape
                ? &var.mat->conductivity_shape_at(e) : nullptr;
            if (shape && shape->anisotropic) {
                double g[NDIMS][NODES_PER_ELEM], gradient[NDIMS] = {}, flux[NDIMS];
                get_shape_gradients(var, e, g);
                const double t0 = temperature[conn[0]];
                for (int j = 1; j < NODES_PER_ELEM; ++j) {
                    const double delta = temperature[conn[j]] - t0;
                    for (int d = 0; d < NDIMS; ++d) gradient[d] += g[d][j]*delta;
                }
                shape->apply(gradient, kv, flux);
                for (int i = 0; i < NODES_PER_ELEM; ++i) {
                    double diffusion = 0;
                    for (int d = 0; d < NDIMS; ++d) diffusion += g[d][i]*flux[d];
                    tr[i] = diffusion - rh;
                }
                continue;
            }
#ifdef THREED
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            if (!param.control.has_darcy_heat_advection)
                get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            if (!param.control.has_darcy_heat_advection)
                get_local_shape_fn(var, e, shpdx, shpdz);
#endif

            // compaction-flow thermal advection: melt-borne heat, -rho_f*cp_f*(q_e . grad T).
            // q_e = nodal-average darcy_flux over the element (the SAME field the porosity
            // transport consumes, NMD-smooth, lagged one step); grad T from the linear
            // shape functions (constant per element). Sign: q.gradT > 0 (melt flowing
            // toward hot) locally cools => enters tr[] with +, matching the source
            // convention above (tr positive = cooling; T -= dt*tr/tmass).
            // Two rules on the centered term (doc/dev/compaction-flow-thermal.md):
            //  GATE -- an element at or below its percolation floor (cf_gate_floor, the transport's
            //  own one-way gate) holds disconnected melt with k = 0: no melt moves through it, and
            //  the nodal q it sees is its neighbours' projected flux, so it gets no melt-borne heat.
            //  Not handled: the sensible enthalpy of melt a sub-threshold element IMPORTS through the
            //  one-way gate -- transient for a lid that fills once (a few K), a standing loss where
            //  rock freezing holds an element at the floor against a steady import.
            //  STREAMLINE UPWIND (Brooks & Hughes 1982) -- the element's advective power is shared
            //  among its nodes as 1/N + su_i with su_i = tau (v . grad N_i), tau = xi h / (2|v|),
            //  xi = coth(a) - 1/a, a = |v| h / (2 kappa) the element Peclet, v = rhocf q / rhocp the
            //  thermal transport speed. rhocf/rhocp cancels: su_i = xi h (q . grad N_i) / (2|q|).
            //  Sum_i grad N_i = 0, so the shares still sum to the centered power (rate field and
            //  ledger unchanged); the shift to the downstream nodes is the streamline artificial
            //  diffusivity xi |v| h / 2, which holds the effective streamline Peclet near 2 where
            //  the centered scheme alone would disperse. h is the isotropic element size, not the
            //  length along q, so off-axis flow is over-diffused by up to the aspect ratio's root.
            //  No dt limit of its own: dt_tadv (compute_dt) also bounds this explicit diffusion
            //  as long as h <= 2 minh, i.e. element aspect ratio <~ 4.
            double adv_pw = 0.0;                 // rhocf * (q . grad T) * vol: advective power, cooling-positive
            double su[NODES_PER_ELEM] = {0.0};   // streamline-upwind shift of each node's share
            if (cf_adv) (*var.cf_adv_heat_rate)[e] = 0.0;   // else a stale rate survives wherever the term is off
            if (cf_adv && (*var.porosity)[e] > cf_gate_floor(param.mat.porosity_min,
                                                                    cf_phi_c(param),
                                                                    param.mat.percolation_threshold_damaged,
                                                                    (*var.cf_damage)[e])) {
                double gT[NDIMS] = {0.}, qe[NDIMS] = {0.};
                for (int j = 0; j < NODES_PER_ELEM; ++j) {
                    gT[0] += shpdx[j] * temperature[conn[j]];
#ifdef THREED
                    gT[1] += shpdy[j] * temperature[conn[j]];
#endif
                    gT[NDIMS-1] += shpdz[j] * temperature[conn[j]];
                    for (int d = 0; d < NDIMS; ++d)
                        qe[d] += (*var.darcy_flux)[conn[j]][d];
                }
                double qdT = 0, q2 = 0;
                for (int d = 0; d < NDIMS; ++d) {
                    qe[d] /= NODES_PER_ELEM;
                    qdT += qe[d] * gT[d];
                    q2  += qe[d] * qe[d];
                }
                const double rhocf = cf_rho_f(param) * cf_cp_f(param);
                adv_pw = rhocf * qdT * (*var.volume)[e];
                // Diagnostics. adv_pw enters tr with a PLUS and tr positive means cooling, so the
                // heating power density is -rhocf*qdT. Upward q on a downward-increasing T gives
                // qdT < 0, hence warming -- the sign is not free to choose, see parameters.hpp.
                (*var.cf_adv_heat_rate)[e] = -rhocf * qdT;
                // Same quantity as the rate field, times the volume. The rate field and this ledger
                // are the SAME expression by construction; keep them that way.
                p_adv += -adv_pw;
                // cell Peclet of the centered scheme: Pe_h = v_T*h/kappa_mix,
                // v_T = rhocf*|q|/rhocp_mix, kappa_mix = k_mix/rhocp_mix
                // => Pe_h = rhocf*|q|*h / k_mix (rhocp cancels).
#ifdef THREED
                const double h_e = std::cbrt(6.0 * (*var.volume)[e]);
#else
                const double h_e = std::sqrt(2.0 * (*var.volume)[e]);
#endif
                // k_eff: the conductivity the element Peclet is judged against -- the physical
                // mixture k, or in advection-only mode the artificial one set below (a = 1 exactly).
                double k_eff = cond ? var.mat->k(e) : 0.0;
                if (cond) {
                    const double pe = rhocf * std::sqrt(q2) * h_e / k_eff;
                    if (pe > pe_max) pe_max = pe;
                } else {
                    // ADVECTION-ONLY mode. Centered advection with forward Euler and no
                    // conduction operator is UNCONDITIONALLY unstable, not merely under-diffused:
                    // the 1-D amplification factor is |G|^2 = 1 + C^2 sin^2(kh) > 1 for every
                    // C > 0, so dt_tadv -- a Courant limit -- sets the growth rate but cannot
                    // bound it. Add the artificial diffusivity kappa_art = v_T*h/2, whose
                    // equivalent conductivity is exactly rhocf*|q|*h/2: that is the centered +
                    // kappa_art == first-order upwind equivalence, and it makes Pe_h == 2, the
                    // criterion the conduction-on path is judged against.
                    k_eff = rhocf * std::sqrt(q2) * h_e * 0.5;
                    kv = k_eff * (*var.volume)[e];
                    // res_pe_fmax would now read exactly 2 by construction. Report the advective
                    // COURANT number instead -- the quantity that governs accuracy once the
                    // scheme is upwind-equivalent. NOTE the column carries two different
                    // quantities: cell Peclet with conduction on, Courant with it off. The
                    // startup warning in validate_parameters names which.
                    const double c_adv = rhocf * std::sqrt(q2) / var.mat->rhocp_mix(e)
                                         * var.dt / h_e;
                    if (c_adv > pe_max) pe_max = c_adv;
                }
                if (q2 > 0.0) {
                    const double qn = std::sqrt(q2);
                    const double a = 0.5 * rhocf * qn * h_e / k_eff;
                    // coth(a) - 1/a; below 1e-3 the series' first term a/3 (truncation a^2/15 <= 7e-8
                    // relative), where the difference of two ~1/a terms loses ~3 digits
                    const double xi = (a < 1e-3) ? a / 3.0 : 1.0 / std::tanh(a) - 1.0 / a;
                    const double f = 0.5 * xi * h_e / qn;
                    for (int i = 0; i < NODES_PER_ELEM; ++i) {
                        double qdN = qe[0] * shpdx[i];
#ifdef THREED
                        qdN += qe[1] * shpdy[i];
#endif
                        qdN += qe[NDIMS-1] * shpdz[i];
                        su[i] = f * qdN;
                    }
                }
            }

            for (int i=0; i<NODES_PER_ELEM; ++i) {
                if (param.control.has_darcy_heat_advection) {
                    double value = -rh;
                    for (int j = 0; j < NODES_PER_ELEM; ++j) {
                        const double entry = prepared ? prepared[e].row[i][j] : transport[i][j];
                        value += entry*temperature[conn[j]];
                    }
                    tr[i] = value;
                    continue;
                }
                double diffusion = 0.;
                for (int j=0; j<NODES_PER_ELEM; ++j) {
#ifdef THREED
                    diffusion += (shpdx[i] * shpdx[j] + \
                                shpdy[i] * shpdy[j] + \
                                shpdz[i] * shpdz[j]) * temperature[conn[j]];
#else
                    diffusion += (shpdx[i] * shpdx[j] + \
                                shpdz[i] * shpdz[j]) * temperature[conn[j]];
#endif
                }
                tr[i] = diffusion * kv - rh
                        + adv_pw * (1.0 / NODES_PER_ELEM + su[i]);
            }
        }

#if !defined(ACC) && defined(USEMPI)
        #pragma omp master
#endif
        {
            mpi_begin_gather(var,tmp_result,NODES_PER_ELEM);
        }
#if !defined(ACC) && defined(USEMPI)
        #pragma omp barrier
#endif
        const int passes=mpi_gather_passes(var);
        for(int pass=0;pass<passes;++pass) {
            if(pass==1) {
#if !defined(ACC) && defined(USEMPI)
                #pragma omp master
#endif
                mpi_finish_gather(var);
#if !defined(ACC) && defined(USEMPI)
                #pragma omp barrier
#endif
            }
            const MpiNodeRows rows=mpi_gather_nodes(var,pass);
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(rows, dt, capacity)
            for(int row=0;row<rows.count;++row) {
                const int n=rows.ids?rows.ids[row]:row;
                double fixed_temperature = 0;
                if (prescribed_temperature(param, var, n, fixed_temperature))
                    temperature[n] = fixed_temperature;
                else if (((*var.bcflag)[n] & BOUNDZ0) &&
                         (param.bc.has_bottom_temperature_bc ||
                          param.bc.vbc_z0 == 1 || param.bc.vbc_z0 == 3))
                    temperature[n] = param.bc.has_bottom_temperature_bc
                                     ? param.bc.mantle_temperature
                                     : var.bottom_temperature;
                else {
                    double tdot = 0;

                    // Sum the element rows through the node's support patch (element, local index).
                    const int npatch = var.support.size(n);
                    const int* patch = var.support.patch(n);
                    const int* lpatch = var.support.local(n);
                    for (int k=0; k<npatch; ++k)
                        tdot += tmp_result[patch[k]][lpatch[k]];
                    if (param.heat_point_sources.enabled) tdot -= (*var.heat_source)[n];
                    // Injected enthalpy relative to the node: rho_f c_f (sum Q T_in - T sum Q).
                    if (var.injected_volume_rate)
                        tdot -= capacity * ((*var.injected_heat_rate)[n] - temperature[n] * (*var.injected_volume_rate)[n]);
                    temperature[n] -= dt * tdot / (*var.tmass)[n];
                }
            }
        }
    }
    // The async reductions write locals: drain before the host reads them.
    #pragma acc wait
    pe_max_out = std::max(pe_max_out, pe_max);
    // The reductions above are power [W]; dt turns them into this substep's energy.
    heat_adv   += p_adv * dt;
}

int explicit_substeps(double dt, double limit, const char *message)
{
    const double count = std::ceil(dt / limit);
    if (!std::isfinite(count) || count > std::numeric_limits<int>::max())
        die(EXIT_RUNTIME_RESOURCE, message);
    return std::max(1, static_cast<int>(count));
}

double update_temperature(const Param &param, const Variables &var,
                          double_vec &temperature, elem_cache &work,
                          double &heat_adv_dt)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Temperature, var, 0.0)) return 0.0;
#endif
    if (var.old_temperature) *var.old_temperature = temperature;
    int steps = 1;
    const bool advect_heat = param.control.has_darcy_heat_advection;
    const bool check_fixed_conduction = param.control.has_thermal_diffusion && param.control.fixed_dt > 0 &&
        (param.control.has_thermal_pressurization || var.pending_shear_heat || param.heat_point_sources.enabled ||
         param.bc.has_nondefault_temperature_boundary);
    const bool tensor_conduction = param.control.has_thermal_diffusion && var.mat->has_conductivity_shape;
    // With buoyancy off, the pressure and geometry fix the transport operator
    // for this entire thermal update.
    std::unique_ptr<ThermalOperator[]> operators;
    if (advect_heat && !hydraulic_buoyancy(param))
        operators.reset(new ThermalOperator[mpi_element_end(var)]);
    if (advect_heat || check_fixed_conduction || tensor_conduction) {
        // A short inflow pulse can be faster than its whole-step mean.
        if (var.injected_volume_rate) assemble_inflow(param, var, -var.dt, 0, true);
        if (advect_heat || var.mat->thermal_step_limit == 0)
            var.mat->thermal_step_limit = temperature_step_limit(param, var, work, operators.get());
        // Ordinary conduction uses the Euler stability bound. Fixed coupled
        // conduction uses half that bound to avoid reversing an eigenmode.
        const double dt_to_check = check_fixed_conduction ? var.dt : 0.5*var.dt;
        if (advect_heat || dt_to_check > var.mat->thermal_step_limit)
            steps = explicit_substeps(var.dt, var.mat->thermal_step_limit,
                                      "Thermal timestep needs too many explicit substeps.");
    }
    const double dt = var.dt / steps;
    // Energy ledgers (.compaction), handed back for the caller to accumulate (var is const here).
    double pe_max = 0.0;
    heat_adv_dt = 0.0;
    for (int i = 0; i < steps; ++i) {
        // Each substep reads its neighbours' ghost temperatures; the dispatcher exchanges the last.
        if (i > 0) mpi_sync(var, temperature, MpiEntity::Node);
        temperature_step(param, var, temperature, work, dt,
            -(steps-i-1)*dt, operators.get(), pe_max, heat_adv_dt);
    }
    if (operators || var.pending_shear_heat) {
        #pragma acc wait
    }
    if (var.pending_shear_heat) std::fill(var.pending_shear_heat->begin(), var.pending_shear_heat->end(), 0.0);

    const bool cf_adv = param.control.is_compaction_flow();
    // Centered-scheme health read-out (doc/dev/compaction-flow-thermal.md section 4): res_pe_fmax is the element Peclet of the
    // centered term BEFORE the streamline-upwind shares, i.e. the a the SU factor xi(a) is computed
    // from; past ~2 the SU redistribution is what holds the scheme monotone along the streamline,
    // and cross-stream it still rides on the physical conduction alone. The per-frame value goes to
    // the .compaction `res_pe_fmax` column (the DES idiom for a health metric -- see lim_hf_cap /
    // res_dc_h_min). stderr gets only a RARE nudge, one line per 100k steps: a vigorous run can
    // exceed the threshold for tens of thousands of consecutive steps, and a per-step warning
    // buries every other message. No static/global state -- var.steps is the clock.
    // pe_max is reduced by the async kernel above: drain before the host reads it (and before the
    // automatic goes out of scope at return).
    #pragma acc wait
    if (cf_adv && pe_max > 2.0 && var.steps % 100000 == 0)
        std::fprintf(stderr, "Warning: melt-borne-heat cell Peclet = %.2f > 2 at "
                     "step %d -- streamline upwinding is carrying the term; watch the res_pe_fmax "
                     "column in %s.compaction (this nudge prints at most every 100k steps).\n",
                     pe_max, var.steps, param.sim.modelname.c_str());

    return cf_adv ? pe_max : 0.0;
}

void project_elem_heat_to_nodes(const Param& param, const Variables& var,
                                const double_vec& dH, double_vec& temperature)
{
    // Reads only volumes, dH and tmass, none of which the loop writes (MatProps::rho reads the live
    // nodal T, so a heat capacity formed here would race with the updates).
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, dH, temperature)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        if (is_temperature_dirichlet(param, (*var.bcflag)[n])) continue;
        double heat = 0.0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) heat += dH[sup[i]] * (*var.volume)[sup[i]];
        temperature[n] += heat / (NODES_PER_ELEM * (*var.tmass)[n]);
    }
}


void ShearHeatReport::warn(int step)
{
    if (count == 0) return;
    std::fprintf(stderr, "Warning: through step %d, %zu element updates had negative plastic work "
                 "(minimum %.17g J/m^3, omitted energy %.17g %s).\n",
                 step, count, minimum, omitted_energy, NDIMS == 2 ? "J/m" : "J");
    *this = {};
    reported = true;
}

void accumulate_shear_heat(const Variables &var, ShearHeatReport &report)
{
    if (!var.pending_shear_heat) return;
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::ShearHeat, var)) {
        const auto step = var.mpi->shear_heat_report();
        report.count += step.count;
        report.minimum = std::min(report.minimum, step.minimum);
        report.omitted_energy += step.omitted_energy;
        return;
    }
#endif
    const int owned = mpi_element_end(var);
    #pragma acc wait
    int invalid = 0;
    int negative = 0;
    double minimum = 0, omitted_energy = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(owned) reduction(|:invalid) reduction(+:negative,omitted_energy) reduction(min:minimum)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned) reduction(|:invalid) reduction(+:negative,omitted_energy) reduction(min:minimum)
    for (int e = 0; e < owned; ++e) {
        const double power = (*var.shear_heating_rate)[e];
        const double density = power * var.dt;
        const double energy = density * (*var.volume)[e];
        if (power < 0) {
            ++negative;
            minimum = std::min(minimum, density);
            omitted_energy -= energy;
            (*var.shear_heating_rate)[e] = 0;
        }
        if (energy > 0) (*var.pending_shear_heat)[e] += energy;
        if (!(std::isfinite(energy) && std::isfinite((*var.pending_shear_heat)[e]))) invalid = 1;
    }
    if (invalid) die(EXIT_RUNTIME_NAN, "Non-finite accepted shear work or pending heat.");
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        negative = var.mpi->sum(negative);
        if (negative) {
            var.mpi->minimum(&minimum, 1);
            omitted_energy = var.mpi->sum(omitted_energy);
        }
    }
#endif
    report.count += negative;
    report.minimum = std::min(report.minimum, minimum);
    report.omitted_energy += omitted_energy;
}

void update_strain_rate(const Param& param, const Variables& var, tensor_t& strain_rate)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::StrainRate, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);

    array_t* vel = param.control.is_compaction_flow()
        ? var.vel_s : var.vel;

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel, strain_rate) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
#ifdef THREED
        double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
        double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdz);
#endif
        TensorAccessor s = strain_rate[e];
        
        ConstArrayIndirectAccessor v = vel->view_const((*var.connectivity)[e]);

        // XX component
        int n = 0;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += v[i][0] * shpdx[i];

#ifdef THREED
        // YY component
        n = 1;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += v[i][1] * shpdy[i];
#endif

        // ZZ component
#ifdef THREED
        n = 2;
#else
        n = 1;
#endif
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += v[i][NDIMS-1] * shpdz[i];

#ifdef THREED
        // XY component
        n = 3;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += 0.5 * (v[i][0] * shpdy[i] + v[i][1] * shpdx[i]);
#endif

        // XZ component
#ifdef THREED
        n = 4;
#else
        n = 2;
#endif
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += 0.5 * (v[i][0] * shpdz[i] + v[i][NDIMS-1] * shpdx[i]);

#ifdef THREED
        // YZ component
        n = 5;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += 0.5 * (v[i][1] * shpdz[i] + v[i][2] * shpdy[i]);
#endif
    }
}


void apply_damping(const Param& param, const Variables& var, array_t& force)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // flatten 2d arrays to simplify indexing
    const double small_vel = 1e-13;

    switch (param.control.damping_option) {
    case 0:
        // no damping, stress field can become very noisy
        break;
    case 1: {
        // damping when force and velocity are parallel
        // acclerating when force and velocity are anti-parallel
        // Sign source: the INTEGRATED momentum state -- var.vel by default, var.vel_s under
        // compaction_solid_vel_state. FLAC damping is a Lyapunov pairing with the state the force
        // actually advances: testing a field that is NOT the integrated state destabilizes.
        // DEV(tried, 2026-08-19): the standalone vel_s test (compaction_damp_solid_vel alone) grew the
        //   instability 2.4x faster (doc/dev/compaction-flow.md, damp-solid-vel).
        const bool cf_on = param.control.is_compaction_flow();
        const array_t& sv = (cf_on && (param.control.compaction_solid_vel_state
                                        || param.control.compaction_damp_solid_vel))
                          ? *var.vel_s : *var.vel;
#ifndef ACC
#ifdef GPP1X
        #pragma omp parallel for default(none) \
            shared(var, param, force, small_vel, sv)
#else
        #pragma omp parallel for default(none) \
            shared(var, param, force, sv)  firstprivate(small_vel)
#endif
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++)
                if (std::fabs(sv[i][j]) > small_vel) {
                    force[i][j] -= param.control.damping_factor * std::copysign(force[i][j], sv[i][j]);
                }
        }
        break;
    }
    case 2:
        // damping prop. to force
#ifndef ACC
        #pragma omp parallel for default(none) \
            shared(var, param, force)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++)
                force[i][j] -= param.control.damping_factor * force[i][j];
        }
        break;
    case 3:
        // damping when force and velocity are parallel
        // weakly acclerating when force and velocity are anti-parallel
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, param, force)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++) {
                if ((force[i][j]<0) == ((*var.vel)[i][j]<0)) {
                    // strong damping
                    force[i][j] -= param.control.damping_factor * force[i][j];
                }
                else {
                    // weak acceleration
                    force[i][j] += (1 - param.control.damping_factor) * force[i][j];
                }
            }
        }
        break;
    case 4:
        // rayleigh damping
#ifndef ACC
#ifdef GPP1X
        #pragma omp parallel for default(none) \
            shared(var, param, force, small_vel)
#else
        #pragma omp parallel for default(none) \
            shared(var, param, force)  firstprivate(small_vel)
#endif
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<var.nnode; ++i) {
            double mass = (*var.mass)[i];
            double young = (*var.ymass)[i];
            double critical_coeff = 2.0 * std::sqrt(mass * young);
            for (int j=0;j<NDIMS;j++)
                if (std::fabs((*var.vel)[i][j]) > small_vel) {
                    double f_C = param.control.damping_factor * std::copysign(force[i][j], (*var.vel)[i][j]);
                    double f_V = critical_coeff * (*var.vel)[i][j];
                    double f_damping = (std::fabs(f_C) < std::fabs(f_V)) ? f_V : f_C;
                    force[i][j] -= f_damping;
                }
        }
        break;
    default:
        if (mpi_reports(var))
            std::cerr << "Error: unknown damping_option: " << param.control.damping_option << '\n';
        die_together(EXIT_CONFIG_VALUE);
    }
}

// Mass-proportional damping of the fluctuating part of the velocity:
// f -= m (v - vbar) (1 - exp(-alpha dt)) / dt, the exact decay of the fluctuation over one step.
// Only reads var: vbar is advanced once per step by update_highpass_mean, so extra force
// evaluations (e.g. for output during remeshing) do not change the physics.
static void apply_highpass_damping(const Variables& var, array_t& force)
{
    if (!var.vel_highpass_mean) return;
    const double dt = var.dt;
    const double cf = -std::expm1(-var.highpass_rate * dt) / dt;
    const array_t& vm = *var.vel_highpass_mean;
    if ((int)vm.size() != var.nnode)
        die(EXIT_INTERNAL_ASSERT, "vel_highpass_mean is not sized to the mesh; remeshing must interpolate it.");
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force, vm) firstprivate(cf)
#endif
    for (int i=0; i<var.nnode; ++i) {
        const double m = (*var.mass)[i];
        for (int j=0; j<NDIMS; j++)
            force[i][j] -= cf * m * ((*var.vel)[i][j] - vm[i][j]);
    }
}


// Relax vbar toward v over control.highpass_averaging_time. Called once per time step,
// after update_velocity.
void update_highpass_mean(Variables& var)
{
    if (!var.vel_highpass_mean) return;
    const double w = -std::expm1(-var.dt / var.highpass_averaging_time);
    array_t& vm = *var.vel_highpass_mean;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vm) firstprivate(w)
#endif
    for (int i=0; i<var.nnode; ++i)
        for (int j=0; j<NDIMS; j++)
            vm[i][j] += w * ((*var.vel)[i][j] - vm[i][j]);
}


void init_highpass_damping(const Param& param, Variables& var)
{
    if (!var.vel_highpass_mean) return;
    double L = 0, H = std::numeric_limits<double>::max(), c = 0;
    if (!var.vel_highpass_mean_from_chkpt) {
        // derived values are fixed at the start of a run (a restart reads them back), so they
        // do not drift with the domain
        for (int d=0; d<NDIMS; d++) {
            double lo = (*var.coord)[0][d], hi = lo;
            for (int i=1; i<var.nnode; ++i) {
                lo = std::min(lo, (*var.coord)[i][d]);
                hi = std::max(hi, (*var.coord)[i][d]);
            }
            L = std::max(L, hi - lo);
            H = std::min(H, hi - lo);
        }
        c = var.max_vbc_val * param.control.inertial_scaling;  // find_max_vbc keeps it > 0
        var.highpass_rate = param.control.highpass_damping_rate > 0 ? param.control.highpass_damping_rate : 50 * c / L;
        var.highpass_averaging_time = param.control.highpass_averaging_time;  // required > 0
        for (int i=0; i<var.nnode; ++i)
            for (int j=0; j<NDIMS; j++)
                (*var.vel_highpass_mean)[i][j] = (*var.vel)[i][j];
        std::printf("  High-pass damping: alpha = %.3g 1/s, T_f = %.3g s (c = %.3g m/s, L = %.3g m, H = %.3g m,\n"
                    "  10 H / c = %.3g s). Motion slower than T_f, gravity-driven adjustment included,\n"
                    "  is slowed by sqrt(1 + alpha T_f) = %.3g.\n",
                    var.highpass_rate, var.highpass_averaging_time, c, L, H, 10 * H / c,
                    std::sqrt(1 + var.highpass_rate * var.highpass_averaging_time));
    }
    else
        std::printf("  High-pass damping: alpha = %.3g 1/s, T_f = %.3g s (from the checkpoint)\n",
                    var.highpass_rate, var.highpass_averaging_time);
    std::fflush(stdout);
}

/*
#pragma acc routine seq
static double rho(const conn_t &var_connectivity, \
    const double_vec &var_temperature, const int_vec2D &var_elemmarkers, \
    const double_vec &rho0, const double_vec &alpha, int nmat,  int e)
{
    const double celsius0 = 273;

    // average temperature of this element
    double T = 0;
    const int *conn = var_connectivity[e];
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        T += var_temperature[conn[i]];
    }
    T /= NODES_PER_ELEM;

    double TinCelsius = T - celsius0;
    double result = 0;
    int n = 0;
    for (int m=0; m<nmat; m++) {
        // TODO: compressibility
        result += rho0[m] * (1 - alpha[m] * TinCelsius) * var_elemmarkers[e][m];
        n += var_elemmarkers[e][m];
    }
    return result / n;
}
*/

void update_force(const Param& param, const Variables& var, array_t& force, array_t& force_residual,
                  elem_cache& tmp_result, array_t* force_undamped, double displacement_dt, bool damp_force,
                  array_t* node_force_magnitude)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Force, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);
    const bool partial = param.control.has_hydraulic_diffusion && var.mat->has_partial_saturation && !var.fluid_split;

    PROFILE_RANGE(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel default(none) shared(var,param,force,force_residual,tmp_result,node_force_magnitude) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,partial)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,partial)
        for (int e=mpi_eb; e<mpi_ee;e++) {
#ifdef THREED
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);
#endif
            TensorAccessor s = (*var.stress)[e];
            double vol = (*var.volume)[e];
            ElemCacheAccessor tr = tmp_result[e];

            const bool cflow = param.control.is_compaction_flow();

            // Body force from the effective density (MatProps::rho_eff, matprops.hpp).
            double buoy = 0;
            if (param.control.gravity != 0) {
                // Unsaturated pores carry only S of their water weight.
                const double density = partial ? partial_bulk_density(var, e)
                    : param.control.has_hydraulic_diffusion ? hydraulic_bulk_density(param, var, e)
                    : var.mat->rho_eff(e);
                buoy = density * param.control.gravity / NODES_PER_ELEM;
            }


            // Effective MIXTURE stress for the compaction-flow solid momentum (DES stress tension-positive,
            // fluid_pressure compression-positive): sigma_mix = (1-phi)*sigma - phi*Pf*I. The -phi*Pf term
            // on the normal components is how the pore fluid pushes back on the matrix. Without the
            // flag, sm == s so the momentum balance is unchanged.
            double sm[NSTR];
            for (int k = 0; k < NSTR; ++k) sm[k] = s[k];
            if (cflow) {
                // The melt fraction (var.porosity) is by definition the phi of the compaction flow
                // mixture stress; the static input porosity plays no role here.
                const double phi_e = (*var.porosity)[e];
                const double Pf = (*var.fluid_pressure)[e];
                for (int k = 0; k < NSTR; ++k) sm[k] = (1.0 - phi_e) * s[k];
                for (int k = 0; k < NDIMS; ++k) sm[k] -= phi_e * Pf;
                // The melt-migration drive is the dv_fluid eigenstrain in update_stress, applied to
                // the strain increment, not a term of this assembled stress.
                // Compaction (bulk-viscous) RESISTANCE: sigma_c = zeta*div(v_s) = -P_c
                // (var.compaction = P_c, Maxwell-relaxed for stability), added to the solid normal
                // stress so the volumetric response is viscous (not frozen by the stiff elastic K).
                // Without it the matrix volumetric law is the stiff elastic penalty K*trace(es); NMD_stress
                // smooths that out of the STRESS but not the STRAIN, so at the free surface (one-sided
                // nodal averaging) a residual K*trace(es) checkerboard force survives and -- amplified by
                // the large K -- pumps a volumetric checkerboard into the geometry until an element
                // collapses (mesh crash) or phi->NaN. Restoring the viscous zeta*div(v_s) term makes the
                // volumetric restoring stress proportional to the strain RATE (soft, viscously damped),
                // which damps that checkerboard at the surface.
                // compaction_yp_pair: no sigma_c -- the Y&P pair drains the mean stress inside var.stress
                // itself, on every element (the free-surface band included), and that bulk-viscous
                // resistance already reaches the momentum balance through (1-phi)*sigma above;
                // sigma_c too would double-damp the volumetric response. This gate and the pair's
                // must test the same flag: an element neither drains runs to NaN.
                if (!param.control.compaction_yp_pair) {
                    const double sigma_c = -(*var.compaction)[e];   // = zeta * div(v_s), tension-positive
                    for (int k = 0; k < NDIMS; ++k) sm[k] += (1.0 - phi_e) * sigma_c;
                }
            }

            // NMD sub-patch stabilization (doc/dev/nmd-subpatch-stabilization.md):
            // elastic penalty sigma = modulus * vol_drift on the volumetric strain the
            // anti-locking correction leaves stress-free. Force-only (never stored in
            // var.stress: the yield mapping and the compaction-flow pair must not see it); the dead
            // band keeps resolved volumetric transients unpenalized. Tension-positive
            // like sigma_c: a dilated element (vol_drift > 0) gets a tensile restoring
            // stress that pulls its nodes back. Deliberately NOT (1-phi)-weighted like
            // sigma_c: this prices a numerical null-space, not a mixture stress, and
            // weakening it where phi is high is where the drift is worst.
            if (param.control.nmd_stab_modulus > 0) {
                const double eh = (*var.vol_drift)[e];
                const double ex = std::fabs(eh) - param.control.nmd_stab_deadband;
                if (ex > 0) {
                    // Ratio mode (value < 1): per-element K_hg = ratio * bulkm(e), so the
                    // penalty tracks each material's own stiffness (multi-material runs, and
                    // a regime-portable default). bulkm(e) is the marker-averaged cache the
                    // rheology reads, so K_hg steps when an element's material flips at a
                    // phase change -- deliberate, not a bug to cache away.
                    const double k_hg = (param.control.nmd_stab_modulus < 1.0)
                        ? param.control.nmd_stab_modulus * var.mat->bulkm(e)
                        : param.control.nmd_stab_modulus;
                    const double sigma_hg = k_hg * (eh > 0 ? ex : -ex);
                    for (int k = 0; k < NDIMS; ++k) sm[k] += sigma_hg;
                }
            }

            for (int i=0; i<NODES_PER_ELEM; ++i) {
#ifdef THREED
                tr[i] = (sm[0]*shpdx[i] + sm[3]*shpdy[i] + sm[4]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM] = (sm[3]*shpdx[i] + sm[1]*shpdy[i] + sm[5]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM*2] = (sm[4]*shpdx[i] + sm[5]*shpdy[i] + sm[2]*shpdz[i] + buoy) * vol;
#else
                tr[i] = (sm[0]*shpdx[i] + sm[2]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM] = (sm[2]*shpdx[i] + sm[1]*shpdz[i] + buoy) * vol;
#endif
            }
        }

#if !defined(ACC) && defined(USEMPI)
        #pragma omp master
#endif
        {
            mpi_begin_gather(var,tmp_result,NODES_PER_ELEM*NDIMS);
        }
#if !defined(ACC) && defined(USEMPI)
        #pragma omp barrier
#endif
        const int passes=mpi_gather_passes(var);
        for(int pass=0;pass<passes;++pass) {
            if(pass==1) {
#if !defined(ACC) && defined(USEMPI)
                #pragma omp master
#endif
                mpi_finish_gather(var);
#if !defined(ACC) && defined(USEMPI)
                #pragma omp barrier
#endif
            }
            const MpiNodeRows rows=mpi_gather_nodes(var,pass);
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(rows)
            for(int row=0;row<rows.count;++row) {
                const int n=rows.ids?rows.ids[row]:row;
                double magnitude[NDIMS] = {};
                ArrayAccessor f = force[n];
                f = 0;
                ArrayAccessor f_residual = force_residual[n];
                f_residual = 0;
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                const int* lpatch = var.support.local(n);
                for (int k=0;k<npatch;++k) {
                    ConstElemCacheAccessor tr = tmp_result[patch[k]];
                    const int i = lpatch[k];
                    for (int j=0;j<NDIMS;j++)
                    {
                        if (node_force_magnitude) magnitude[j] += std::abs(tr[i+NODES_PER_ELEM*j]);
                        f[j] -= tr[i+NODES_PER_ELEM*j];
                        f_residual[j] = tr[i+NODES_PER_ELEM*j];
                    }
                }
                if (node_force_magnitude)
                    for (int d=0; d<NDIMS; ++d) (*node_force_magnitude)[n][d] = magnitude[d];
            }
        }
    }

    apply_stress_bcs(param, var, force, displacement_dt);

    if (!param.ic.has_body_force_adjustment) apply_stress_bcs_neumann(param, var, force);
    apply_platen_force(param, var, force);
    apply_platen_force(param, var, force_residual);
    if (force_undamped) {
        // Same accelerator queue as assembly and damping; the wait below makes
        // both outputs visible to the caller. Constraint projection is separate.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, force, force_undamped) firstprivate(mpi_ne)
#endif
        #pragma acc parallel loop gang vector async firstprivate(mpi_ne)
        for (int n=0; n<mpi_ne; ++n)
            for (int d=0; d<NDIMS; ++d)
                (*force_undamped)[n][d] = force[n][d];
    }
    if (damp_force) {
        remove_slant_wall_normal_force(param, var, force);
        apply_damping(param, var, force);
        apply_highpass_damping(var, force);
        apply_platen_force(param, var, force);
    }

    #pragma acc wait

}

double calculate_residual_force(const Variables& var, array_t& force_residual)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Residual, var, 0.0)) return var.mpi->result();
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    double l2 = 0.0;
    double num = var.nnode * NDIMS;
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) num = var.mpi->global_nodes() * NDIMS;
#endif

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force_residual, num) reduction(+:l2) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) reduction(+:l2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i)
        for (int j = 0; j < NDIMS; ++j)
            l2 += std::pow(force_residual[i][j], 2) / num;

    #pragma acc wait

#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) l2 = var.mpi->sum(l2);
#endif
    return std::sqrt(l2);
}


void update_velocity(const Variables& var, array_t& vel)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Velocity, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i)
        for (int j=0;j<NDIMS;j++)
            vel[i][j] += var.dt * (*var.force)[i][j] / (*var.mass)[i];

}

void update_coordinate(const Param& param, const Variables& var, array_t& coord)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Coordinate, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // double* x = var.coord->data();
    // const double* v = var.vel->data();

    // for gpu parallelization dt and bound need to be sent to 

    array_t* vel = param.control.is_compaction_flow()
        ? var.vel_s : var.vel;

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i) {
        for (int j=0 ; j<NDIMS; ++j){
            (*var.coord)[i][j] += (*vel)[i][j] * var.dt;
        }
        
    }
}


namespace {

#ifdef THREED
    #pragma acc routine seq
    void jaumann_rate_3d(TensorAccessor s, double dt, double w3, double w4, double w5)
    {
        double s_inc[NSTR];

        s_inc[0] =-2.0 * s[3] * w3 - 2.0 * s[4] * w4;
        s_inc[1] = 2.0 * s[3] * w3 - 2.0 * s[5] * w5;
        s_inc[2] = 2.0 * s[4] * w4 + 2.0 * s[5] * w5;
        s_inc[3] = s[0] * w3 - s[1] * w3 - s[4] * w5 - s[5] * w4;
        s_inc[4] = s[0] * w4 - s[2] * w4 + s[3] * w5 - s[5] * w3;
        s_inc[5] = s[1] * w5 - s[2] * w5 + s[3] * w4 + s[4] * w3;

        for(int i=0; i<NSTR; ++i)  {
            s[i] += dt * s_inc[i];
        }
    }

#else
    #pragma acc routine seq
    void jaumann_rate_2d(TensorAccessor s, double dt, double w2)
    {
        double s_inc[NSTR];

        s_inc[0] =-2.0 * s[2] * w2;
        s_inc[1] = 2.0 * s[2] * w2;
        s_inc[2] = s[0] * w2 - s[1] * w2;

        for(int i=0; i<NSTR; ++i)  {
            s[i] += dt * s_inc[i];
        }
    }

#endif

}


void rotate_stress(const Param &param, const Variables &var, tensor_t &stress, tensor_t &strain,
                   double dt)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Rotation, var, dt)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    // The tensor W and the Cauchy stress tensor, S, are
    //     [  0  w3  w4]     [s0 s3 s4]
    // W = [-w3   0  w5],  S=[s3 s1 s5],
    //     [-w4 -w5   0]     [s4 s5 s2]
    // with W_ij = (dv_j/dx_i - dv_i/dx_j) / 2, the transpose of the spin
    // tensor Omega_ij = (dv_i/dx_j - dv_j/dx_i) / 2. (2D: w2 = W_xz.)
    //
    // Stress (and strain) increment based on the Jaumann rate is
    // dt*(Omega*S-S*Omega) = dt*(S*W-W*S). S*W-W*S is also symmetric.
    // So, following the indexing of stress tensor,
    // we get
    // sj[0] = dt * ( -2 * s3 * w3 - 2 * s4 * w4)
    // sj[1] = dt * (  2 * s3 * w3 - 2 * s5 * w5)
    // sj[2] = dt * (  2 * s4 * w4 + 2 * s5 * w5)
    // sj[3] = dt * ( s0 * w3 - s1 * w3 - s4 * w5 - s5 * w4)
    // sj[4] = dt * ( s0 * w4 - s2 * w4 + s3 * w5 - s5 * w3)
    // sj[5] = dt * ( s1 * w5 - s2 * w5 + s3 * w4 + s4 * w3)

    // Compaction flow: the spin must come from the SOLID velocity, the same field
    // update_strain_rate and update_coordinate use -- D and W are the symmetric and
    // antisymmetric halves of ONE velocity gradient, and the mesh (= the stress's
    // material frame) moves with v_s. Spinning with the mixture velocity adds a
    // spurious skew(grad q) of the order of the physical solid spin.
    const array_t* velp = param.control.is_compaction_flow()
        ? var.vel_s : var.vel;

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, stress, strain, velp) \
        firstprivate(dt) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(dt) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];

#ifdef THREED

        double w3, w4, w5;
        {
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdy, shpdz);

            ConstArrayIndirectAccessor v = velp->view_const(conn);

            w3 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w3 += 0.5 * (v[i][1] * shpdx[i] - v[i][0] * shpdy[i]);

            w4 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w4 += 0.5 * (v[i][NDIMS-1] * shpdx[i] - v[i][0] * shpdz[i]);

            w5 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w5 += 0.5 * (v[i][NDIMS-1] * shpdy[i] - v[i][1] * shpdz[i]);
        }

        jaumann_rate_3d(stress[e], dt, w3, w4, w5);
        jaumann_rate_3d(strain[e], dt, w3, w4, w5);

#else

        double w2;
        {
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);

            ConstArrayIndirectAccessor v = velp->view_const(conn);

            w2 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w2 += 0.5 * (v[i][NDIMS-1] * shpdx[i] - v[i][0] * shpdz[i]);
        }

        jaumann_rate_2d(stress[e], dt, w2);
        jaumann_rate_2d(strain[e], dt, w2);

#endif
    }
}
