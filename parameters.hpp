#ifndef DYNEARTHSOL3D_PARAMETERS_HPP
#define DYNEARTHSOL3D_PARAMETERS_HPP

#include <algorithm>
#include <array>
#include <cstdlib>
#include <map>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include <unordered_map>

#include <nanoflann.hpp>
#include "profile_range.hpp"

#include "constants.hpp"
#include "array2d.hpp"
#ifdef ACC
#include "knn_bvh.hpp"
#endif

// Forward declarations
#ifdef HAS_GOSPL_CPP_INTERFACE
class GoSPLDriver;
#endif

using int_pair = std::pair<int,int>;
using double_pair = std::pair<double,double>;
using int_map = std::unordered_map<int,int>;
using int_map2D = std::vector<int_map>;

using double_vec = std::vector<double>;
using int_vec = std::vector<int>;
using int_vec2D = std::vector<int_vec>;
using double_vec2D = std::vector<double_vec>;
using uint_vec = std::vector<uint>;
using uchar_vec = std::vector<unsigned char>;
using size_t_vec = std::vector<size_t>;
using int_pair_vec = std::vector<int_pair>;

using array_t = Array2D<double,NDIMS>;
using tensor_t = Array2D<double,NSTR>;
using shapefn = Array2D<double,NODES_PER_ELEM>;
using regattr_t = Array2D<double,1>;
using elem_cache = Array2D<double,NODES_PER_ELEM*3>;

using conn_t = Array2D<int,NODES_PER_ELEM>;
using segment_t = Array2D<int,NDIMS>;
using segflag_t = Array2D<int,1>;
using regular_t = Array2D<int,NODES_PER_CELL>;
using KNNResultSet = nanoflann::KNNResultSet<double>;

using ArrayAccessor = array_t::Accessor;
using TensorAccessor = tensor_t::Accessor;
using ShapefnAccessor = shapefn::Accessor;
using ElemCacheAccessor = elem_cache::Accessor;

using ConnAccessor = conn_t::Accessor;
using SegmentAccessor = segment_t::Accessor;

using ConstArrayAccessor = array_t::ConstAccessor;
using ConstTensorAccessor = tensor_t::ConstAccessor;
using ConstShapefnAccessor = shapefn::ConstAccessor;
using ConstElemCacheAccessor = elem_cache::ConstAccessor;

using ConstConnAccessor = conn_t::ConstAccessor;
using ConstSegmentAccessor = segment_t::ConstAccessor;
using ConstRegularAccessor = regular_t::ConstAccessor;

using ConstArrayIndirectAccessor = array_t::ConstIndirectAccessor;

class Output;
struct SurfaceReference;
#ifdef USEMPI
class MpiSimulation;
#endif

#ifndef ACC
struct neighbor {
    int idx;
    double dist2;
    neighbor() : idx(-1), dist2(0.0) {}
    neighbor(int e, double a) : idx(e), dist2(a) {}
};
#endif

// Update markers in surface elements
struct MarkerUpdate {
    int m;
    int src_elem;
    int dst_elem;
    int inc; // 1=move, 0=remove
    MarkerUpdate() : m(-1), src_elem(-1), dst_elem(-1), inc(0) {}
    MarkerUpdate(int marker, int src, int dst, int increment)
        : m(marker), src_elem(src), dst_elem(dst), inc(increment) {}
};

// Define the struct to store marker data
struct AppendMarkerData {
    double eta[NODES_PER_ELEM];
    int elem;
    int mattype;
    double time;
    double depth;
    double distance;
    double slope;
    double fmelt;   // rock-melting depletion carried by the marker (0 = fertile)
    int genesis;
    AppendMarkerData() : elem(-1), mattype(-1), time(0.0), depth(0.0), distance(0.0), slope(0.0), fmelt(0.0), genesis(0) {
        for (int i = 0; i < NODES_PER_ELEM; i++) eta[i] = 0.0;
    }
    AppendMarkerData(ConstShapefnAccessor e, int el, int mt, double t, double d, double dis, double s, int g)
        : elem(el), mattype(mt), time(t), depth(d), distance(dis), slope(s), fmelt(0.0), genesis(g) {
        for (int i = 0; i < NODES_PER_ELEM; i++) eta[i] = e[i];
    }
    AppendMarkerData(ConstElemCacheAccessor e, int el, int mt, double t, double d, double dis, double s, int g)
        : elem(el), mattype(mt), time(t), depth(d), distance(dis), slope(s), fmelt(0.0), genesis(g) {
        for (int i = 0; i < NODES_PER_ELEM; i++) eta[i] = e[i];
    }
};

// Update markers in surface elements
struct ElemMarkerInfo {
    int nmarker;
    double coord[NDIMS];
    double value;
    ElemMarkerInfo() : nmarker(0), value(0.0) {
        for (int i = 0; i < NDIMS; i++) coord[i] = 0.0;
    }
    ElemMarkerInfo(const double c[NDIMS], int n, double v, int dst)
        : nmarker(n), value(v) {
        for (int i = 0; i < NDIMS; i++) coord[i] = c[i];
        }
};

using neighbor_vec = std::vector<neighbor>;
using MU_vec = std::vector<MarkerUpdate>;
using AMD_vec = std::vector<AppendMarkerData>;
using EMI_vec = std::vector<ElemMarkerInfo>;

//
// Structures for input parameters
//
// The groups of fields that sim.derived_fields selects, as bits of Sim::derived_fields.
enum DerivedField : unsigned {
    derived_initial_position = 1,
    derived_invariants = 2,
    derived_tensor_components = 4,
    derived_principal_stress = 8,
    derived_heat_flux = 16,
    derived_darcy_flux = 32,
    derived_reference_pressure = 64
};

struct Sim {
    double max_time_in_yr;
    double output_time_interval_in_yr;
    int max_steps;
    int output_step_interval;
    int restarting_from_frame;
    int hdf5_compression_level;
    int info_display_step_interval;
    bool has_runtime_info_display;
    std::vector<int> info_display_field_ids;  // sim.info_display_fields resolved to catalog
                                              // ids by info_display_parse(); print order
    bool is_outputting_averaged_fields;
    bool is_waiting_for_full_window;
    bool is_restarting;
    bool has_output_during_remeshing;
    bool has_marker_output;
    bool has_separate_marker_file;
    bool has_derived_fields;
    unsigned derived_fields;   // DerivedField bits of sim.derived_fields; 0 with the switch off
    int earthquake_output_step_interval;
    bool seismic_moment_calculate_output;
    double earthquake_start_factor;
    double earthquake_end_factor;

    bool has_compaction_probe;      // per-step CSV log <modelname>.probe of the compaction-flow state at one
    double compaction_probe_x;      // element: the centroid nearest (compaction_probe_x * xlength,
    double compaction_probe_z;      // -compaction_probe_z * zlength)

    std::string modelname;
    std::string restarting_from_modelname;
};

struct Mesh {
    int meshing_option;
    int meshing_elem_shape;
    int meshing_verbosity;
    int tetgen_optlevel;
    int quality_check_step_interval;

    double xlength, ylength, zlength;
    double resolution;
    double smallest_size;
    double largest_size;
    double min_angle;  // for 2D only
    double max_steiner_factor; // cap Triangle Steiner points at factor*npoints; <=0 unlimited (2D only)
    double min_tet_angle, max_ratio; // for 3D only
    double min_quality;
    double max_boundary_distortion;

    double_pair refined_zonex, refined_zoney, refined_zonez;
    std::string poly_filename;
    std::string exo_filename;

    int remeshing_option;
    bool conservative_plstrain_remap;
    bool conservative_radiogenic_remap;
    bool conservative_material_remap;
    bool conservative_temperature_remap;
    bool force_balanced_stress_remap;
    int remesh_bottom_material;
    double remesh_bottom_temperature;
    double remesh_bottom_reference_depth;

    // MMG freeze rules (FREEZE / REQUIRED POLICY, remeshing.cxx)
    double mmg_remesh_active_plstrain;
    double mmg_remesh_defensive_tiny_ratio;
    double mmg_remesh_defensive_quality_ratio;
    double mmg_remesh_size_recovery_ratio;

    // Metric-size remesh trigger (metric_size_trigger in remeshing.cxx); rules in --help
    double mmg_size_trigger_frac;    // oversized fraction of nelem that fires; 0 = off
    double mmg_size_trigger_ratio;   // oversized: esize > ratio x the nodal metric target
    double mmg_size_trigger_holdoff_yr; // minimum model time [yr] between any remesh and a fire
                                     // (see trigger_held_off, remeshing.cxx)

    // delta_c-legality refinement (compaction flow): the target rule (headroom, floor, budget) is
    // the header of dc_target_size / dc_target_ctx in remeshing.cxx
    double mmg_dc_nodes;             // target elements per delta_c; 0 = off
    double mmg_dc_min_size;          // floor [m] on the delta_c target size; 0 = none beyond 2*hmin
    double mmg_dc_max_nelem;         // element budget of the dc refinement; 0 = 3x the base
                                     // metric's predicted count

    // Deborah-number-weighted blend of NN-remapped vs SPR-recovered stress at remeshing
    double remesh_deborah_min;
    double remesh_deborah_max;

    // Parameters for mesh optimizer MMG
    int mmg_debug;
    int mmg_verbose;
    double mmg_hausd_factor;
    double mmg_init_coarsening_factor;
    double mmg_metric_refine_coeff;
    bool mmg_metric_refine_recover;
    bool mmg_metric_refine_phi;     // refine the metric by the melt fraction above phi_c (R9 splits, surface included)
    double mmg_metric_phi_coeff;    // its strength: target volume / (1 + coeff*max(phi - phi_c, 0))
    bool mmg_remesh_phi_trigger;    // remesh (code 5) when the melt excess moved > buffer since the last remesh;
                                    // a fresh start melt-refines the initial mesh (needs mmg_metric_refine_phi)
    double mmg_remesh_phi_buffer;   // its sensitivity: the change of max(phi - phi_c, 0) that fires (> 0)
    bool use_mmg_init;
    double mmg_aniso_wall_ratio;

    // virtual topology
    double vt_size;
};

// control.porosity_evolution_option. Compaction flow (compaction-flow melt transport): element pore
// pressure var.fluid_pressure, the Darcy segregation flux (compute_darcy_flux) and the mixture stress
// (1-phi)*sigma - phi*Pf plus the compaction resistance in update_force. It excludes the Biot
// has_hydraulic_diffusion path.
enum PorosityEvolutionOption {
    porosity_evolution_fixed = 0,
    porosity_evolution_biot = 1,
    porosity_evolution_plastic = 2,
    porosity_evolution_compaction_flow = 3
};

struct Control {
    double gravity;
    double characteristic_speed;
    double inertial_scaling;
    double strain_inert;  // strain-based inertial scaling: strain tolerance per step; 0 = disabled
    double xReyn;         // Reynolds limiter coefficient; 0 = disabled
    double vbc_fallback;  // floor [m/s] on max_vbc_val; keeps the pseudo mass
                          //   bounded when all velocity BCs are zero
    double strain_inert_vbc_fallback;  // per-step FLOOR [m/s] on the velocity that
                          //   sets the strain_inert pseudo speed; 0 = disabled.
                          //   Keeps rho_inert from exploding (freezing the
                          //   convection bootstrap) when the true velocity is tiny.
                          //   Scoped to strain_inert; distinct from vbc_fallback
    double dt_collapse_factor;  // strain_inert runaway guard: die when dt_elastic falls this many
                          //   times below the previous output interval's minimum; 0 = off
    double dt_fraction;
    double fixed_dt;
    double damping_factor;
    int damping_option;
    bool compaction_damp_solid_vel;  // damping_option 1 under compaction flow tests the sign of vel_s, not
                              // vel; valid only with compaction_solid_vel_state (see --help)
    bool compaction_solid_vel_state; // integrate the momentum in vel_s and derive vel = vel_s + phi_n*v_d
                              // no = legacy mixture state
    double nmd_stab_modulus;  // NMD sub-patch volumetric penalty K_hg (force only, not var.stress)
                              // (doc/dev/nmd-subpatch-stabilization.md): < 1 = ratio to
                              // bulkm(e), >= 1 = [Pa], 0 = off
    double nmd_stab_deadband; // |vol_drift| below this carries no penalty
    double remesh_projection_tol;    // post-remesh stress projection (remeshing.cxx, always on):
    int remesh_projection_max_iter;  //   PCG stop / cap
    bool has_highpass_damping;
    double highpass_damping_rate;
    double highpass_averaging_time;
    int ref_pressure_option;
    bool is_using_mixed_stress;
    int iterative_return_mapping_option;

    int surface_process_option;
    double surface_diffusivity;
    double surf_diff_ratio_terrig;
    double surf_diff_ratio_marine;
    double surf_base_level;
    std::string surface_process_gospl_config_file;
    int    gospl_coupling_frequency;  // Run GoSPL every N steps (default: 1)
    double gospl_coupling_interval_in_yr;   // Run GoSPL every T years (default: 1000)
    std::string gospl_coupling_mode;  // "steps" (default) or "time"
    bool gospl_velocity_coupling;  // Send all 3 DES velocity components to GoSPL (default: true)
    double gospl_mesh_resolution;  // GoSPL mesh spacing (default: -1 = auto)
    double gospl_mesh_perturbation;  // Grid perturbation factor 0-1 (default: 0, 0.3=moderate)
    double gospl_mesh_padding;       // Fractional padding beyond DES domain on each side (default: 0.1)
    double terrig_sediment_volume;
    double terrig_sediment_area;
    double terrig_sediment_diffusivity;
    double terrig_depth_coefficient;
    bool is_reporting_terrigenous_info;
    double hemipelagic_sedimentation_rate;
    double hemipelagic_width;
    double hemipelagic_max_depth;
    double pelagic_sedimentation_rate;
    double pelagic_increasing_width;

    bool is_quasi_static;
    bool has_thermal_diffusion;
                                   // DEV(open, 2026-12-14): fold into has_shear_heating or keep;
                                   //   undecided (doc/dev/compaction-flow.md, retired-options)
    bool has_darcy_heat_advection;
    bool has_darcy_thermal_buoyancy = false;
    bool has_hydraulic_diffusion;
    int fluid_mass_option = 0;
    int porosity_evolution_option = 0;
    // Compaction flow (porosity_evolution_option = 3); callable on the device.
    #pragma acc routine seq
    bool is_compaction_flow() const
    {
        return porosity_evolution_option == porosity_evolution_compaction_flow;
    }
    // The hydraulic porosity evolves (options 1 and 2); option 3, compaction flow, keeps its melt
    // fraction in var.porosity and none of the hydraulic pore state.
    bool hydraulic_porosity_evolves() const
    {
        return porosity_evolution_option == porosity_evolution_biot ||
               porosity_evolution_option == porosity_evolution_plastic;
    }
    int hydraulic_dt_multiplier = 1;
    bool has_poroelastic_pressure_feedback = true;
    bool has_thermal_pressurization;
    bool has_shear_heating = false;


    // Rock melting through the compaction-flow conversion socket (Stage B of
    // doc/dev/compaction-flow-melting.md): the melt mass fraction relaxes toward the Katz (2003)
    // equilibrium of the fertile rock at the element's reference lithostat and temperature,
    // Gamma_v = (F_e - m_e)*M/(rho_s*tau), solid volume vacated (melting > 0, consolidation < 0),
    // booked to budget slot 9
    // with the conjugate pf volume source. Requires porosity_evolution_option = 3.
    bool has_rock_melting;

    // Compaction flow (McKenzie compaction) flow: introduces the element-centered pore-pressure
    // field var.fluid_pressure (hydrostatic IC), the buoyancy-driven Darcy segregation flux
    // (compute_darcy_flux), and the mixture-stress momentum coupling
    // sigma_mix = (1-phi)*sigma - phi*Pf plus compaction resistance in update_force. Default
    // off → no effect on existing runs. Mutually exclusive with the Biot
    // has_hydraulic_diffusion path.

    bool has_PT;
    bool PT_use_running_scale;
    int PT_max_iter;
    double PT_relative_tolerance;
    double PT_absolute_tolerance;
    double PT_CFL, PT_Re;
    int PT_option;
    int PT_stagnation_window;

    bool has_moving_mesh;
    bool use_global_velocity_scaling;
    int mass_scaling_reference_speed;
    int rsf_slip_rate_projection_option;
    double rsf_dtheta_max;

    // compaction flow (porosity_evolution_option = 3)
    bool compaction_cavitation_finite_strain; // the void gains the solid fraction's dilation loss;
                                    // a defaulted flag is resolved in validate_parameters
    bool compaction_cavitation_nmd_exclude; // a voided or dry tension-cutoff element is out of the NMD average;
                                    // a defaulted flag is resolved in validate_parameters
    bool compaction_facet_gate;     // one-way gate on the facet fluxes of the nodal Darcy scheme
                                    // (var.cf_face_nb); doc/dev/compaction-flow-transport.md
    double compaction_weakened_viscosity_floor; // floor [Pa s] on the melt-weakened matrix shear viscosity; it
                                                // propagates into zeta and delta_c: physics, not a guard
    double compaction_pc_limit_ratio; // compaction-pressure limit: |P_c| <= compaction_pc_limit_ratio*max(|P_s|,compaction_pc_limit_floor)
    double compaction_pc_limit_floor; // floor [Pa] on |P_s| in the P_c clamp (0 = off)
                                      // resistance survives at the free surface where P_s->0 (0 = off)
    int    compaction_pt_sweeps_max; // adaptive sweeps: after compaction_pt_sweeps, keep sweeping while the
                                    // residual is >= compaction_pt_tol/4, up to this count. 0 = fixed count.
    int    compaction_pt_sweeps;    // damped fixed-point (pseudo-transient) sweeps of the coupled
                                    // {darcy flux -> compaction -> div q -> pf} sequence per compaction flow
                                    // (sub)step, iterating FROM the frozen substep-start pf/P_c so the
                                    // one-pass operator-split lag between the compaction/flux fields
                                    // and the pf update is closed within the step (Stage-3 prerequisite:
                                    // the Y&P effective-pressure pair is supercritical as a single-pass
                                    // IMEX and neutral only when the coupled pf step is converged --
                                    // see the gain analysis in the trace-stabilization PRD). 1 (default)
                                    // = the legacy single pass, bit-exact.
    double compaction_pt_relax;     // damping factor omega in (0, 1] for the sweep iterate:
                                    // pf^k = (1-omega)*pf^{k-1} + omega*F(pf^{k-1}). Default 1.0
                                    // (undamped since Tier-2 T2-S1; the first sweep is always
                                    // undamped regardless -- T2-S2).
    double compaction_pt_tol;       // PT-sweep residual WARNING threshold (Tier-2 T2-S4): the
                                    // .compaction pt_resid_pf column is the last-sweep fixed-point
                                    // residual ||pf^k - pf^{k-1}|| / ||pf^k - pf^0|| (max over
                                    // the substeps of a frame). When > tol the .compaction writer
                                    // prints ONE stderr line per frame (never per step -- the
                                    // Peclet/Lambda_dil flood lesson). Never changes the global
                                    // dt or the sweep count; also the compaction_cfl_factor guard's
                                    // trigger. 0 disables both. Default 0.05.
    bool   compaction_yp_pair;      // Yarushina-Podladchikov visco-elastic effective-pressure PAIR
                                    // FREE-SURFACE BAND (var.is_top_elem = the nodal support of
                                    // every BOUNDZ1 node, ~2 element rows): the pair owns it too,
                                    // unconditionally since the compaction_yp_pair_top flag was retired.
                                    // The band's hydrostatic pf pin (apply_pf_top_bc) IS the pair's
                                    // fluid-row Dirichlet constraint there, and its solid row
                                    // relaxes toward the DRAINED datum
                                    //   P_y0 = max(0, ref_pressure_e - pf_pin)
                                    // instead of the interior's P_e -> 0, so band and interior have
                                    // DIFFERENT attractors, differing by ~(1-phi)(ref - pf_pin):
                                    // (1-phi)(rho_s-rho_f)*g*z for the surface-hung pin.
                                    // The datum is load-bearing: at P_y0 = 0 the band's attractor is
                                    // P_t -> pf_pin (hydrostatic), i.e. it stops supporting its own
                                    // overburden and creeps at div(v_s) ~ -1.6e-14 /s, ~10 m of
                                    // spurious subsidence over 216 kyr. Both terms move with z, so
                                    // the attractor tracks uplift and the pin's +1e3 Pa/frame bias
                                    // cancels. Caveat: with melt_rho > rho0 the surface-hung
                                    // pf_pin sits ABOVE the lithostat at every depth, P_y0 floors at
                                    // 0 everywhere, and the band falls back to exactly that
                                    // unsupported attractor.
                                    // update_force MUST drop sigma_c wherever the pair owns the
                                    // trace (keeping both double-damps); one flag now makes the two
                                    // gates impossible to disagree.
                                    // CAUTION with has_bulk_yield: a pore_collapse_yield below the
                                    // band's own P_y0 clamps the whole surface row onto the
                                    // compression yield surface -- keep Lambda_Y >= 1 or
                                    // pore_collapse_yield = 0 (checked and echoed at init).
    double compaction_dphi_frac;    // porosity-rate cap dt_cf <= frac*phi0/|div q| (YPW-code
                                    // rule; subcycled, so not the mechanical dt); 0 = off
    double compaction_eigenstrain_max; // clamp on the per-step melt-migration eigenstrain |dv_fluid| =
                                       // |div(q)*dt| in update_stress (bounds boundary div(q) spikes)
                                       // DEV(open, 2026-07-03): its interaction with plasticity is
                                       //   unverified (commit "feat: .compaction budget log, cf-t0 gate,
                                       //   validated cfgs and fixes").
    int    compaction_substep_max;  // pf/porosity subcycles per mechanical step: 0 = uncapped auto,
                                    // 1 = legacy (dt_cf clamps the global dt), > 1 = capped auto
    double compaction_cfl_factor;   // multiplier on the pointwise pf-diffusion bound 0.5*h^2/D_h in the
                                    // substep limit dt_cf only; 1 = the pointwise bound
    int    compaction_pressure_solver; // control.compaction_pressure_solver: cf_pf_picard (default) or cf_pf_anderson
    double compaction_aa_max_cfl;   // anderson: cap the BE substep at this multiple of 0.5*h^2/D_h (0 = none)
    int    compaction_aa_maxit;     // anderson: iterations before the substep is redone by the Picard path
    bool   compaction_ps_from_ref;         // source of the solid pressure P_s the FLUID coupling reads (pf_target,
                                    // P_c clamp, hydrofracture cap): true = the K-free analytic reference
                                    // lithostat var.ref_pressure_e; false = the live element stress trace
                                    // -trace(stress)/NDIMS (arms the dt_cf_pe clamp in compute_dt).
                                    // DERIVED since 2026-07-29 (retirement audit): = !compaction_yp_pair, set in
                                    // input.cxx -- no cfg control (the deprecated option is a no-op stub).
                                    // Bit-exact for every validated cfg family; A/B on the one changing
                                    // family (archived viscous-trace): analysis script 44.
    bool   compaction_divq_smooth;         // NMD-smooth div(q) each pass; always true (retired option)
    double compaction_fixed_stress;        // FIXED-STRESS split coupling (Stage-1 of the trace-stabilization
                                    // PRD, doc/dev/compaction-flow-yp-pair.md). c > 0 turns on
                                    // (a) the stabilized storage S_eff = S_f + c*alpha^2/K in the pf
                                    //     mass balance (evolve_pore_pressure diffusion + relaxation tau,
                                    //     and the dt_cf CFL), and
                                    // (b) the RATE-form dynamic coupling: once per mechanical step
                                    //     dpf = (alpha/(K*S_eff)) * (P_s_trace - ps_old)  (alpha = 1),
                                    //     ps_old = lagged element trace (var.cf_ps_old).
                                    // The fluid never reads the stress-trace LEVEL (the static datum
                                    // stays on the ref-state plumbing / pf_target attractor), only its
                                    // RATE -- standing elastic imprints (dP_s/dt = 0) are invisible, and
                                    // the split is the unconditionally contractive fixed-stress scheme
                                    // (Kim, Tchelepi & Juanes 2011, Comput. Methods Appl. Mech. Eng.
                                    // 200:1591-1606; Mikelic & Wheeler 2013, Comput. Geosci.
                                    // 17:455-461): lambda =
                                    // (1-g/2)/(1+g/2) at all q and dt. c is the stabilizer multiplier
                                    // L = c*alpha^2/K; the contraction window is c >= 0.5, physical
                                    // choice c = 1 (recommended). 0 (default) = off, bit-exact.
    bool   compaction_undrained;           // UNDRAINED split (Stage-2 of the trace-stabilization PRD; the
                                    // explicit-FLAC architecture -- Itasca FLAC3D theory docs,
                                    // fluid-mechanical interaction; B-stability: Kim, Tchelepi &
                                    // Juanes 2011, Comput. Methods Appl. Mech. Eng. 200:2094-2116):
                                    // (a) pf co-updates with the mechanical volumetric strain once per
                                    //     step, dpf = -alpha*M*edvoldt*dt (M = 1/S_f = Biot modulus,
                                    //     alpha = 1): squeezing the frame pressurizes the pore fluid
                                    //     at the full undrained transfer, and
                                    // (b) the quasi-static pseudo-mass is built from the UNDRAINED
                                    //     modulus K_u = K + alpha^2*M instead of K (FLAC's apparent-
                                    //     modulus rule), so the explicit mechanics stays CFL-stable
                                    //     against the stiffened volumetric response.
                                    // Alternative canonical split to compaction_fixed_stress (both transfer
                                    // the mechanical strain into pf -- enabling both double-counts;
                                    // input.cxx enforces exclusivity). The flow substep keeps the
                                    // plain storage S_f. default false (off, bit-exact).
    bool   compaction_pair_fs_form;        // STAGING KNOB (run-3 Stage 2): the pair fluid row in its
                                    // FIXED-STRESS identity form -- algebraically the SAME row
                                    // (verified identity, max rel err 3.2e-19 over 2000 states):
                                    //   (S_f + a)(pf-pf0) = -dt*divq + a*(P_t - P_t0)
                                    //                       + (r_b/(g*K))(P_e_old - P_y),
                                    //   a = (1 + r_b/g)/K,
                                    // with P_t's pf taken from the PREVIOUS sweep iterate (exact
                                    // at sweep convergence; a classical fixed-stress split
                                    // between sweeps, stabilizer a -> Mikelic-Wheeler alpha^2/K
                                    // at r_b -> 0). The divq denominator becomes S_pair + a, so
                                    // the pf CFL relaxes by ~1 + 1/(K*S_pair) (41x at phi=0.01)
                                    // -- the Stage-2 subcycle-tax candidate. The paired dt_cf
                                    // bound switches WITH this knob (CFL-pairing rule).
                                    // RUN-3 STAGE-2 MEASURED VERDICT: production adoption at
                                    // n = 3 REFUTED by two instruments (Skempton B = 0.7216 on
                                    // T-A vs the 0.909 target; pt_resid_pf = 0.196 on the
                                    // kitchen pin) -- the split's per-sweep contraction is
                                    // c ~ 1/(1 + K*S_pair) (0.909 at the T-A point). Viable at
                                    // sweep counts sized to c: n = 24 reads B = 0.9036 (GREEN).
                                    // On active cfgs the subcycle relief is bounded by the
                                    // OTHER dt_cf limiters (porosity-rate): measured 1.24x on
                                    // the kitchen pin, not the 41x diffusion-only headline.
                                    // The Tier-1 rule-out's iteration-cost arithmetic stays
                                    // retracted (run-3 review section 3); its DIRECTION was
                                    // right. default false (off, bit-exact).
};

// One side's velocity and stress conditions, from the integer codes or the letters.
// Components are in the side's frame (n, t_h, t_v): n is the outward normal,
// t_h = up x n (+x on the top and bottom) and t_v = n x t_h. 2D keeps the in-plane
// pair: (n, t_v) on x walls and n boundaries, (n, t_h) on z walls. The other members
// reproduce how the codes behave.
struct SideBC {
    char type[NDIMS];            // 'v': velocity held at value; 't': traction; 'f': free
    double value[NDIMS];         // along the frame axis: m/s for 'v', Pa for 't' (outward positive)
    bool normal_follows_period;  // normal value times the period table (2D: and depth profile)
    bool taper;                  // 2D x0, code 3 or a held normal in letters: the normal value
                                 // tapers off over the bottom shear zone
    bool horizontal_normal;      // n boundaries 11, 13: n is the horizontal part of the normal
    bool support;                // a free normal ('f') carries the lithostatic, Winkler or water
                                 // load; a normal traction ('t') is the whole normal load
    double max_speed;            // the largest held value, which find_max_vbc takes
    double release_time;         // in s; the side is free after it (bc.vbc_val_z1_loading_period)
    static constexpr int facet_normal_stress = NDIMS;
    int stress_axis;             // stress_bc_*: global axis, facet_normal_stress, or -1 for none
    double stress_value;         // Pa
};

// The frame of each side wall and z side as signed global axes: +-(axis + 1), so -1 is -x.
// 2D global axes are x and z.
#ifdef THREED
const int side_frame[nbdrytypes_hydro][NDIMS] = {{-1, -2, 3}, {1, 2, 3}, {-2, 1, 3}, {2, -1, 3},
                                                 {-3, 1, -2}, {3, 1, 2}};
#else
const int side_frame[nbdrytypes_hydro][NDIMS] = {{-1, 2}, {1, 2}, {0, 0}, {0, 0}, {-2, 1}, {2, 1}};
#endif

// The global axis of component d of side i's frame, and its sign.
inline int frame_axis(int i, int d) { return std::abs(side_frame[i][d]) - 1; }
inline double frame_sign(int i, int d) { return side_frame[i][d] < 0 ? -1. : 1.; }

enum HydraulicBoundaryType {
    hbc_no_flow = 0,
    hbc_hold_initial_pressure = 1,
    hbc_prescribed_pressure = 2,
    hbc_outward_flux = 3
};

struct BC {
    double surface_temperature;
    double mantle_temperature;
    bool has_bottom_temperature_bc;
    bool hold_base_temperature;   // private: the base keeps its initial temperature
    int tbc[nbdrytypes_hydro] = {0, 0, 0, 0, 0, 1};
    double tbc_value[nbdrytypes_hydro] = {
        std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    double tbc_reference_depth[nbdrytypes_hydro] = {};
    bool tbc_adiabatic[nbdrytypes_hydro] = {};
    bool has_nondefault_temperature_boundary = false;

    double winkler_delta_rho;
    bool has_winkler_foundation;
    int datum_relax_steps;   // continuous datum reset: base nodes move 1/N of their deflection back
                             //   to -zlength every step (0 = off, the base only snaps at a remesh)
    double datum_relax_depth;   // thickness [m] of the re-zoning band; 0 = three element sizes
                                // DEV(provisional, 2026-09-14): the default rests on the
                                //   core-complex case only (commit "feat: continuous datum
                                //   reset of the Winkler base, bc.datum_relax_steps").

    double elastic_foundation_constant;
    bool has_elastic_foundation;

    bool has_water_loading;
    bool consistent_pressure_load = false;
    double sea_water_density;

    int vbc_x0;
    int vbc_x1;
    int vbc_y0;
    int vbc_y1;
    int vbc_z0;
    int vbc_z1;
    int vbc_n0;
    int vbc_n1;
    int vbc_n2;
    int vbc_n3;

    double vbc_val_x0;
    double vbc_val_x1;
    double vbc_val_y0;
    double vbc_val_y1;
    double vbc_val_x0_l;  // lateral shear value for x0 face (used with bc type 6)
    double vbc_val_x1_l;
    double vbc_val_y0_l;
    double vbc_val_y1_l;
    double vbc_val_z0;
    double vbc_val_z1;
    double vbc_val_n0;
    double vbc_val_n1;
    double vbc_val_n2;
    double vbc_val_n3;

    double bottom_shear_zone_thickness;

    double vbc_val_division_x0_min;
    double vbc_val_division_x0_max;
    double vbc_val_division_x1_min;
    double vbc_val_division_x1_max;

    double vbc_val_x0_ratio0;
    double vbc_val_x0_ratio1;
    double vbc_val_x0_ratio2;
    double vbc_val_x0_ratio3;
    double vbc_val_x1_ratio0;
    double vbc_val_x1_ratio1;
    double vbc_val_x1_ratio2;
    double vbc_val_x1_ratio3;

    int num_vbc_period_x0;
    int num_vbc_period_x1;
    int num_vbc_period_y0;
    int num_vbc_period_y1;

    double_vec vbc_period_x0_time_in_yr;
    double_vec vbc_period_x1_time_in_yr;
    double_vec vbc_period_y0_time_in_yr;
    double_vec vbc_period_y1_time_in_yr;

    double_vec vbc_period_x0_ratio;
    double_vec vbc_period_x1_ratio;
    double_vec vbc_period_y0_ratio;
    double_vec vbc_period_y1_ratio;

    double vbc_val_z1_loading_period;

    // General stress (Neumann) bcs 
    int stress_bc_x0;
    int stress_bc_x1;
    int stress_bc_y0;
    int stress_bc_y1;
    int stress_bc_z0;
    int stress_bc_z1;

    // Hydraulic boundary conditions in side_name order.
    int hbc_type[nbdrytypes_hydro] = {};
    double hbc_val[nbdrytypes_hydro] = {};
    double hbc_reference_depth[nbdrytypes_hydro] = {};
    uint hbc_hydrostatic = 0;
    int num_hbc_period[nbdrytypes_hydro];
    double_vec hbc_period_time[nbdrytypes_hydro], hbc_period_ratio[nbdrytypes_hydro]; // seconds

    // Vertical rate-controlled wells sharing one period table.
    int num_wells;
    int num_well_period;
    double_vec well_x;
    double_vec well_y;
    double_vec well_z_top;
    double_vec well_z_bottom;
    double_vec well_rate;
    double_vec well_period_time; // seconds
    double_vec well_period_ratio;

    double stress_val_x0;
    double stress_val_x1;
    double stress_val_y0;
    double stress_val_y1;
    double stress_val_z0;
    double stress_val_z1;

    // After parsing, vbc_text holds the letters of a component input. An empty string
    // selects the corresponding integer code and scalar value above.
    std::string vbc_text[nbdrytypes];
    double vbc_component_values[nbdrytypes][NDIMS];

    SideBC side[nbdrytypes];  // filled from the codes above by validate_parameters()

    // compaction flow (porosity_evolution_option = 3)
    bool surface_extrusion;     // erupted melt (surface Darcy outflux) becomes a solid surface deposit
                              // through the sediment chain (doc/dev/compaction-flow-boundaries.md)
    double gaussian_rate;           // prescribed solid<->fluid conversion POINT SOURCE (Stage A of
                                    // doc/dev/compaction-flow-melting.md; test harness, no
                                    // thermodynamics): peak volumetric conversion rate Gamma_v
                                    // [1/s] of a Gaussian ball (melting > 0, freezing < 0).
                                    // Two-sided by construction (see CfMeltSrc, compaction_flow.hpp):
                                    // porosity source Gamma_v (budget slot 5) + conjugate pf
                                    // source Gamma_v*(r_rho - 1)/S_f, r_rho = rho0[mattype_ref]/
                                    // melt_rho. Also caps dt through the compaction_dphi_frac limiter.
                                    // 0 (default) = off, bit-exact.
    double gaussian_x;              // source center x as a fraction of xlength [0,1]; default 0.5
    double gaussian_y;              // source center y as a fraction of ylength (3D); default 0.5
    double gaussian_z;              // source center z as a fraction of zlength FROM THE BOTTOM
                                    // (porosity_blob_z_center convention); default 0.5
    double gaussian_radius;         // Gaussian sigma as a fraction of zlength; default 0.05
    double gaussian_start_in_yr;    // source ON at model time t0 [yr]; default 0
    double gaussian_end_in_yr;      // source OFF at model time t1 [yr]; default 1e30 (never)
    double melt_time_in_yr;         // control.has_rock_melting: relaxation time of phi toward
                                    // the Katz equilibrium [yr] where phi_eq > phi (melting); default 1e4
    bool has_freezing;              // subsolidus melt freezes (consolidation branch); no = melting
                                    // only, the freezing knobs below are inert. Default yes.
    double freeze_time_in_yr;       // relaxation time where phi_eq < phi (freezing/consolidation)
                                    // [yr]; <= 0 (default) = same as melt_time_in_yr
    double melt_porosity_floor;     // subsolidus consolidation stops at this porosity (freezing
                                    // only -- NOT a transport clamp): keeps a frozen lid permeable
                                    // so melt below it is not dead-ended. Default 0.
    double melt_porosity_ceiling;   // melting stops at this porosity (the phase change's own limit,
                                    // NOT a transport clamp). Default 1 = the Katz equilibrium alone.
    double latent_heat;             // latent heat of rock fusion [J/kg]; 0 = no thermal
                                    // feedback (bit-exact off). Default 4e5 (basalt).
    bool   fix_bottom_porosity;     // reservoir base: pin BOUNDZ0 elements' phi to phi0 every
                                    // step and open the base Darcy BC to a one-way inflow valve
    bool   fix_top_porosity;        // pin the BOUNDZ1-touching elements (var.top_elems) to phi0
                                    // or the material background each (sub)step; booked in the
                                    // ledger slot LED_PINNED_TOP
};

// Each side's name and input fields, in side order: x0, x1, y0, y1, z0, z1, then n0 to n3.
// The lateral values cover the side walls, the stress codes and values the z sides too.
const char *const side_name[nbdrytypes] = {"x0", "x1", "y0", "y1", "z0", "z1", "n0", "n1", "n2", "n3"};
int BC::*const side_vbc_code[nbdrytypes] = {&BC::vbc_x0, &BC::vbc_x1, &BC::vbc_y0, &BC::vbc_y1,
                                             &BC::vbc_z0, &BC::vbc_z1, &BC::vbc_n0, &BC::vbc_n1,
                                             &BC::vbc_n2, &BC::vbc_n3};
double BC::*const side_vbc_value[nbdrytypes] = {&BC::vbc_val_x0, &BC::vbc_val_x1, &BC::vbc_val_y0,
                                                &BC::vbc_val_y1, &BC::vbc_val_z0, &BC::vbc_val_z1,
                                                &BC::vbc_val_n0, &BC::vbc_val_n1, &BC::vbc_val_n2,
                                                &BC::vbc_val_n3};
double BC::*const side_vbc_lateral[4] = {&BC::vbc_val_x0_l, &BC::vbc_val_x1_l, &BC::vbc_val_y0_l,
                                         &BC::vbc_val_y1_l};
int BC::*const side_stress_code[nbdrytypes_hydro] = {&BC::stress_bc_x0, &BC::stress_bc_x1,
                                                     &BC::stress_bc_y0, &BC::stress_bc_y1,
                                                     &BC::stress_bc_z0, &BC::stress_bc_z1};
double BC::*const side_stress_value[nbdrytypes_hydro] = {&BC::stress_val_x0, &BC::stress_val_x1,
                                                         &BC::stress_val_y0, &BC::stress_val_y1,
                                                         &BC::stress_val_z0, &BC::stress_val_z1};

struct IC {
    int mattype_option;
    int num_mattype_layers;
    int_vec layer_mattypes;
    double_vec mattype_layer_depths;
    bool has_initial_remeshing;

    int weakzone_option;
    bool is_restarting_weakzone;
    double weakzone_plstrain;
    double weakzone_azimuth;
    double weakzone_inclination;
    double weakzone_halfwidth;
    double weakzone_y_min;
    double weakzone_y_max;
    double weakzone_depth_min;
    double weakzone_depth_max;
    double weakzone_xcenter;
    double weakzone_ycenter;
    double weakzone_zcenter;
    double weakzone_xsemi_axis;
    double weakzone_ysemi_axis;
    double weakzone_zsemi_axis;
    double weakzone_standard_deviation;
    double weakzone_gaussian_amplitude; // x-shift amplitude for weakzone_option=4 (Gaussian_planar_zone)

    // multi-segment planar weak zone (weakzone_option == 5)
    int weakzone_num_segments;
    double_vec weakzone_segments_xcenter;
    double_vec weakzone_segments_ycenter;
    double_vec weakzone_segments_zcenter;
    double_vec weakzone_segments_azimuth;
    double_vec weakzone_segments_inclination;
    double_vec weakzone_segments_halfwidth;
    double_vec weakzone_segments_x_min;
    double_vec weakzone_segments_x_max;
    double_vec weakzone_segments_depth_min;
    double_vec weakzone_segments_depth_max;
    double_vec weakzone_segments_y_min;
    double_vec weakzone_segments_y_max;

    std::string gwb_filename;   // Geodynamic World Builder world (temperature/mattype/weakzone_option 936)
    bool gwb_fault_is_gaussian;   // weakzone_option 936: Gaussian across a fault, sigma weakzone_standard_deviation

    int temperature_option;
    double temperature_background, temperature_anomaly_amplitude;
    double temperature_anomaly_xcenter, temperature_anomaly_ycenter, temperature_anomaly_zcenter;
    double temperature_anomaly_xwidth, temperature_anomaly_ywidth, temperature_anomaly_zwidth;
    std::string Temp_filename;
    std::string Nodes_filename;
    std::string Connectivity_filename;
    double oceanic_plate_age_in_yr;
    double continental_plate_age_in_yr;
    double radiogenic_crustal_thickness;
    double radiogenic_folding_depth;
    double radiogenic_heating_of_crust;
    double lithospheric_thickness;
    double radiogenic_heat_dome_center_x;
    double radiogenic_heat_dome_center_y;
    double surface_heat_flux;
    double radiogenic_heat_dome_amplitude;
    double radiogenic_heat_dome_width;
    double radiogenic_heat_dome_width_y;
    double radiogenic_heat_dome_azimuth;
    int nhlayer;
    double_vec radiogenic_heat_boundry;
    int_vec radiogenic_heat_mat_in_layer;

    double isostasy_adjustment_time_in_yr;

    double undrained_uniaxial_load;
    int pore_pressure_option;
    double pore_pressure_value;
    double hydrostatic_head;
    double_vec porosity = {0.0};
    bool has_body_force_adjustment;
    int initial_stress_option;
    double_vec initial_stress;

    // Bottom temperature perturbation at initialization
    // 0 = none (default), 1 = Gaussian, 2 = rectangular box, 3 = both
    int bot_perturb_type;
    // Gaussian bottom temperature perturbation parameters (bot_perturb_type == 1 or 3)
    double bot_gauss_amplitude;     // K at Gaussian peak; default 0.0
    double bot_gauss_x_center;      // Gaussian x center as fraction of domain width; default 0.5
    double bot_gauss_x_width;       // Gaussian x sigma as fraction of domain width; default 0.1
    double bot_gauss_y_center;      // Gaussian y center as fraction of domain width (3D only); default 0.5
    double bot_gauss_y_width;       // Gaussian y sigma as fraction of domain width (3D only); default 0.1
    double bot_gauss_z_center;      // Gaussian z center as fraction from bottom; default 0.0
    double bot_gauss_z_width;       // Gaussian z sigma as fraction of domain depth; default 0.1
    // Rectangular box bottom temperature perturbation parameters (bot_perturb_type == 2 or 3)
    double bot_rect_amplitude;      // K step increase inside the box; default 0.0
    double bot_rect_x1;             // box x start as fraction of domain width [0,1]; default 0.48
    double bot_rect_x2;             // box x end as fraction of domain width [0,1]; default 0.52
    double bot_rect_y1;             // box y start as fraction of domain width [0,1] (3D only); default 0.48
    double bot_rect_y2;             // box y end as fraction of domain width [0,1] (3D only); default 0.52
    double bot_rect_z1;             // box z start as fraction from bottom [0,1]; default 0.0
    double bot_rect_z2;             // box z end as fraction from bottom [0,1]; default 0.5

    // Initial melt-fraction (porosity) blob: a Gaussian circle (2D) / sphere (3D),
    //   phi = background + amplitude*exp(-r^2/(2*sigma^2)),   r = full NDIMS distance to center.
    // Center and radius are fractions of the domain bounding box (computed from the mesh), so the
    // default values give a domain-centered blob that scales with any mesh. Overwrites the
    // melt-model phi where applied; intended to seed compaction-flow tests.
    bool has_porosity_blob;         // master switch; default false
    double porosity_blob_amplitude; // peak porosity at the center; default 0.1
    double porosity_blob_background; // uniform background porosity; default 0
    double_vec porosity_blob_background_mat; // per-material background (empty = the scalar); the
                                    // anomaly adds to it; the phi pins pull toward it
    double porosity_blob_x_center;  // center x as fraction of domain width [0,1]; default 0.5
    double porosity_blob_y_center;  // center y as fraction of domain width [0,1] (3D); default 0.5
    double porosity_blob_z_center;  // center z as fraction from the bottom [0,1]; default 0.5
    double porosity_blob_radius;    // Gaussian sigma as fraction of the vertical extent (Gaussian mode)
    double porosity_blob_eta_s;     // background matrix viscosity for the soliton compaction length;
                                    // <=0 => use mat.visc_min (correct only for isoviscous runs)
    bool porosity_blob_1d_column;   // true => horizontally-uniform 1-D column (vertical distance);
                                    // false (default) => localized radial blob (circle/sphere)
    double porosity_blob_perturb;   // lateral seed: modulates the 1-D column's anomaly by
                                    // (1 + eps*S(x)); 0 (default) => off. 1-D column only.
    int porosity_blob_perturb_modes; // number of horizontal sine modes in S (wavelengths L/1..L/N);
                                    // default 8. Read only when porosity_blob_perturb != 0.
    bool porosity_blob_gaussian;    // true => legacy Gaussian profile (sigma = porosity_blob_radius*height);
                                    // false (default) => finite-amplitude magma solitary-wave profile
    double pore_pressure_offset;    // uniform offset [Pa] on the pf IC (benchmark T1.5 step BC)
};

// Transversely isotropic stiffness in Love's (1927) notation, with the symmetry
// axis along local z: A = C11 = C22, C = C33, L = C44 = C55, N = C66,
// F = C13 = C23, all in Pa, and C12 = A - 2N.
struct TIStiffness {
    double a, c, l, n, f;

    // Reuss (1929) averages: the isotropic moduli of the mean compliance. The
    // bulk modulus is exact under hydrostatic stress.
    double reuss_bulk_modulus() const
    {
        return ((a - n)*c - f*f) / ((a - n) + c - 2*f);
    }

    double reuss_shear_modulus() const
    {
        return 15 / ((c + 4*(a - n) + 4*f) / ((a - n)*c - f*f) + 6/l + 6/n);
    }

    // Normal stiffness along a direction whose cosine with the axis is given.
    double uniaxial_modulus(double axis_projection) const
    {
        const double axial = axis_projection * axis_projection;
        const double plane = 1 - axial;
        return a * plane * plane + c * axial * axial + (2*f + 4*l) * plane * axial;
    }
};

// Spherical modified DEM, calibrated once from a drained measurement.
struct DrainedFrame {
    double bulk, shear, biot;
};

struct FrameCurve {
    double ks = 0, gs = 0, limit = 0;
    #pragma acc routine seq
    DrainedFrame at(double phi) const;
    #pragma acc routine seq
    bool quadratic() const { return gs == .75*ks; }
};

struct Mat {
    int rheol_type;
    int phase_change_option;
    int phase_change_pressure_option;
    int nmat;
    int mattype_ref;
    int mattype_mantle;
    int mattype_depleted_mantle;
    int mattype_partial_melting_mantle;
    int mattype_continental_crust;
    int mattype_sediment;
    int mattype_extrusive;          // material of the extruded surface deposit (-1 = mattype_sediment)
    double extrusion_spread;        // lateral spreading of the deposit: fraction smoothed per sweep
    int extrusion_spread_sweeps;    // number of smoothing sweeps per step
    double extrusion_temperature;   // temperature the deposit arrives at [K]; < 0 = the receiving
                                    // element's own T, which makes the sensible term identically 0
    double extrusion_latent_heat;   // latent heat released as the erupted melt crystallises [J/kg]
    int mattype_oceanic_crust;
    int mattype_serpentinite;
    int mattype_eclogite;
    int mattype_hydrous_mantle;
    int mattype_sediment_rock;
    int mattype_metasediment;
    int mattype_schist;
    int mattype_mor_extrusion;
    int mattype_asthenosphere;
    double convert_rate_oceanic_crust;
    double serpentinization_thickness;
    double serpentinization_wet_crust_margin;
    double serpentinization_max_depth;
    double wet_crust_fraction_threshold;

    // phase_change_option 3 process switches (subduction_phase_changes)
    bool has_serpentinization;
    bool has_eclogitization;
    bool has_hydrous_mantle_dehydration;
    bool has_sediment_metamorphism;

    bool is_plane_strain;
    double visc_min;
    double visc_max;
    double visc_cut;    // private: under it the Maxwell shear modulus scales with viscosity; 0 = off
    double tension_max;
    double therm_diff_max;

    double_vec rho0;
    double_vec alpha;

    // With ti_stiffness, the input reader sets both moduli to the Reuss
    // averages of each material's TI stiffness.
    double_vec bulk_modulus;
    double_vec shear_modulus;
    std::vector<FrameCurve> frames;
    // Transverse isotropy, empty for isotropic laws: one unit symmetry axis in
    // model x, y, z, one Love stiffness and three Maxwell viscosity ratios per
    // material.
    std::vector<std::array<double, FULL_NDIMS>> ti_axes;
    std::vector<TIStiffness> ti_stiffness;
    double_vec ti_viscosity_ratios;

    double_vec visc_exponent;
    double_vec visc_coefficient;
    double_vec visc_activation_energy;
    double_vec visc_activation_volume;

    double_vec visc_fixed;           // fixed viscosity (0 = use rheology calculation)

    double_vec heat_capacity;
    double_vec therm_cond;
    // Dimensionless factors of therm_cond per material in model coordinates,
    // [xx, yy, zz, xy, xz, yz]; empty for isotropic conduction.
    std::vector<double_vec> conductivity_shapes;
    double_vec radiogenic_heat_prod;

    // plastic parameters
    double_vec pls0, pls1;
    double_vec cohesion0, cohesion1;
    double_vec friction_angle0, friction_angle1;
    double_vec dilation_angle0, dilation_angle1;
    double_vec critical_state_porosity; // end of shear dilation, resolved per material
    // Duvaut-Lions regularization of the plastic return: set by the *-duvautlions
    // rheology types, with the per-material relaxation time in seconds.
    bool duvaut_lions = false;
    double_vec duvaut_lions_time;

    // hydraulic parameters
    int permeability_evolution_option;  // 0 fixed, 1 Kozeny-Carman, 2 power law; 3 compaction-flow k = k0*max(phi - phi_c, 0)^n
    // The hydraulic permeability follows the porosity (laws 1 and 2); law 3 is compaction flow's own.
    bool hydraulic_permeability_evolves() const
    { return permeability_evolution_option == 1 || permeability_evolution_option == 2; }
    double_vec permeability_exponent;   // n of the permeability law
    double_vec permeability_reference_porosity;
    double_vec pore_recovery_time, pore_recovery_temperature, pore_recovery_energy;
    double_vec hydraulic_perm;
    double compaction_perm0 = 0;  // compaction-flow k0 = hydraulic_perm/(phi_ref - phi_c)^n (validate_parameters)
    double_vec percolation_threshold;   // phi_c: at or below it the pore fluid is disconnected
    std::vector<double_vec> permeability_shapes; // Factors of hydraulic_perm, as conductivity_shapes.
    double_vec dual_porosity_storage, dual_porosity_exchange; // immobile reservoir capacity (1/Pa), exchange (1/Pa/s)
    // MatProps reads entry 0 of these two in every run (melt_rho, cf_cp_f); the initializers are
    // the input defaults, for a Param built without validate_parameters (the unit tests).
    double_vec fluid_rho0 = {1000.0};  // pore fluid density
    double_vec fluid_heat_capacity = {4180.0};
    double_vec fluid_alpha; // pore fluid thermal expansivity
    double_vec fluid_bulk_modulus;  // pore fluid bulk modulus
    double_vec fluid_visc;  // pore fluid dynamic viscosity
    double_vec biot_coeff;  // Biot-Willis coefficient
    double_vec failure_pressure_coeff = {1.0};
    // Inverse solid grain bulk modulus, in 1/Pa: one per material with hydraulic
    // diffusion (input.cxx), else this single zero, incompressible grains for all.
    double_vec grain_compressibility = {0.0};
    // Pore saturation law: 0 saturated, 1 van Genuchten-Mualem,
    // 2 Brooks-Corey-Burdine, 3 Gardner
    int_vec pore_saturation_option;
    double_vec pore_saturation_alpha;      // 1/Pa
    double_vec pore_saturation_n;          // van Genuchten n or Brooks-Corey index
    double_vec pore_saturation_residual;
    // Fluid storage of partly saturated pores: 0 keeps the saturated
    // phi0/K_f, 1 (experimental) weights it by the saturation S.
    int pore_saturation_storage_option = 0;

    double n_melt;                  // melt-fraction exponent (1 = closed-form)
    // Two-regime melt rheology (PDF §4) + effective density (PDF §5)
    double porosity_weakening;      // melt-weakening coefficient (framework branch)

    // Compaction flow (McKenzie compaction) flow material parameters (control.porosity_evolution_option = 3).
    // Mirror the 1-D prototype TwoPhaseFlowModel.py. Single-material scalars.
    bool cavitation;                // pf >= fluid_pressure_floor; the void goes to var.cf_phi_vap;
                                    // a defaulted flag is resolved in validate_parameters
    double fluid_pressure_floor;    // cavitation floor [Pa] (fluid vapour pressure)
    double damage_strain_scale;     // plastic-damage strain scale eps_D (0 = off): the healing field
                                    // var.cf_damage lowers phi_c in transport (cf_phi_c_eff)
    double damage_heal_time_in_yr;       // damage healing time tau_h [yr]
    double percolation_threshold_damaged; // percolation threshold at full damage, D = 1
    double compaction_viscosity_ratio; // bulk/shear viscosity ratio; zeta = r_zeta*eta_s*phi^-m_visc
    double compaction_viscosity_exponent; // compaction-viscosity porosity exponent m
    double porosity_min;            // porosity lower clamp for the evolution update
    double porosity_max;            // porosity upper clamp for the evolution update
    bool   has_bulk_yield;          // BULK YIELD / viscoplastic compaction cap on the Y&P pair
                                    // (Keller, May & Kaus 2013, GJI 195:1406, Eqs. 37-43; Stage C1 of
                                    // doc/dev/compaction-flow-yp-pair.md), implemented as the Bingham-
                                    // OVERSTRESS backward Euler: when the pair's trial P_e leaves
                                    // [tau_II - sigma_T, Y_c], only the EXCESS over the yield stress
                                    // P_y drives the volumetric viscous flow and the conjugate fluid
                                    // exchange --
                                    //   P_e = (X + r_b*P_y)/(1 + r_b),  dP_f += s_c*(P_e - P_y)
                                    // (equilibrium moves from P_e -> 0 to P_e -> P_y on the physical
                                    // tau_b; continuous at the yield surface; both conjugate terms
                                    // switch together). sigma_T = the element tensile strength
                                    // ten_max from MatProps::plastic_props (plastic-strain-weakened,
                                    // the SAME threshold as tensile plastic yield); Y_c =
                                    // pore_collapse_yield. The tensile branch is Keller's dyking
                                    // criterion = the mass-consistent hydrofracture: pf rises toward
                                    // P_t - P_y and the fracture porosity arrives via div q
                                    // (conserved transport). Supersedes the legacy pf cap on pair
                                    // elements (it would re-clip pf after the P_t writeback and
                                    // desynchronize the pair). NEGATIVE RESULT (2026-07-28, do not
                                    // retry): hard-projecting P_e and dumping the residual into
                                    // porosity + an in-step pf suction -dphi_pl/S_f detonates in
                                    // ~500 yr -- the 1/S_f storage amplifier turns the routed
                                    // residual into a supercritical grid-scale pf/P_t shock (loop
                                    // gain (1+r_b)(1-phi)/(S_f*K) ~ 50). Requires compaction_yp_pair +
                                    // rheology elasto-visco-plastic. default false (off, bit-exact).
    double pore_collapse_yield;     // compression-side bulk yield Y_c [Pa] (pore collapse) for
                                    // has_bulk_yield: P_e above Y_c is clipped and routed to plastic
                                    // COMPACTION (porosity destroyed). 0 (default) = no compression
                                    // cap (tensile/dyking branch only).
    double_vec frame_yield;         // per-material FRAME compaction yield Y_frame [Pa]
                                    // (doc/dev/compaction-flow-yp-pair.md, Perzyna cap after Jacquey
                                    // & Cacace 2020b): the pair's viscous compaction and its
                                    // conjugate fluid exchange run only on the excess <P_e - Y_frame>;
                                    // below it the element is poroelastic and HOLDS its drained
                                    // effective pressure. 0 (default) = McKenzie (P_e -> 0 at rest).
                                    // Pair only; Y_c must be >= max Y_frame when armed.
    double decompaction_weakening;  // DECOMPACTION WEAKENING factor R (Rass, Duretz & Podladchikov
                                    // 2019, GJI 218:1591, Eq. 8; Stage C2 of
                                    // doc/dev/compaction-flow-yp-pair.md) -- the channeling driver:
                                    //   zeta_eff = zeta * [1 + (1/2)(1/R - 1)(1 + tanh(-P_e/lam))]
                                    // the pair's compaction viscosity collapses by 1/R where the
                                    // matrix DECOMPACTS (P_e < -lam), asymmetric to compaction.
                                    // zeta_eff(P_e) makes the pair's closed form a scalar nonlinear
                                    // equation per element -- solved EXACTLY (bracketed Newton,
                                    // unique root: the sigmoid keeps f' >= 1) inside every sweep;
                                    // NEVER lagged one sweep behind (lag gain ~ ln(R)/2 gives a
                                    // bounded pf 2-cycle for R > ~40 -- PRD stability analysis).
                                    // RESOLUTION LAW: channels live on delta_eff = delta_c/sqrt(R);
                                    // >= 8 elements per local delta_c required or channels are
                                    // mesh-pinned (R_max = (delta_c/(4h))^2; watch the dc_h_min
                                    // column in modelname.compaction). Requires compaction_yp_pair and the
                                    // compaction_dphi_frac adaptive dt. 1 (default) = off, bit-exact.
    double decompaction_weakening_width; // regularization width lam of the zeta_eff sigmoid, as a
                                         // FRACTION of p* = (rho_s - rho_f)*g*delta_c_bg (Rass reference
                                         // value 0.01; >= ~0.03 at marginal resolution -- the smooth
                                         // switch IS the regularization, never a Heaviside).
                                         // Default 0.03.
    double dilatancy_porosity_coeff;         // PLASTIC DILATANCY porosity source D (Hegyi et al. 2026,
                                    // Seismica 5(1), Eq. 4; Stage C3 of the channeling PRD):
                                    // shear-yielding elements create pore space at
                                    //   dphi_pl/dt = 2 * D_eff * (delta_plstrain/dt) * (1 - phi),
                                    //   D_eff = D * max(0, 1 - phi/dilatancy_porosity_limit)
                                    // (critical-state ramp: dilation dies at the disaggregation
                                    // porosity). The conjugate pf suction of v2/v3 is SUPERSEDED
                                    // in pair mode by the v4 derivation (see the v4 note below:
                                    // it cancels identically against the conjugate exchange, so
                                    // only the supply GATE survives); non-pair keeps the v2
                                    // relaxation-factored suction. The source stays intrinsically
                                    // rate-bounded by the plastic strain increment (why it is
                                    // stable where C1's unbounded clip dump was not). Created
                                    // melt volume is
                                    // attributed in budget slot 3 (melt_plastic). Note Keller-style
                                    // TENSILE dilation already emerges from C1's cap through
                                    // div v_s -- this source is for SHEAR-driven dilation only
                                    // (reads delta_plstrain, the shear plastic increment).
                                    // Typical D ~ 0.01 (Hegyi D_cr ~ 0.012). Requires a plastic
                                    // rheology + compaction flow. 0 (default) = off, bit-exact.
                                    // *** v3 (2026-07-29): the suction lives INSIDE the pair's
                                    // implicit 2x2 (pair mode; PRD secs 6.2 + 8). The created
                                    // pore volume enters the SOLID row as non-elastic dilation
                                    // (X -> X + K*B*g, B = rate*dt) and the FLUID row as the
                                    // fill sink (-B*g/S_f), so with alpha = 1:
                                    //   P_e(g) = P_e0 + K*B*g/(1+r_b)   (elastic push-back)
                                    //   pf(g)  = C0 - (B/S_f)*g/(1+r_b) (drain-resisted pull)
                                    // -- the v2 pathology (pf and P_t kicked TOGETHER with P_e
                                    // untouched = an unresisted per-substep momentum kick,
                                    // growth time ~ 1/D on persistent-yield cfgs; diagnosed by
                                    // the 2026-07-29 effective-stress audit, script 42) is
                                    // structurally removed: P_e responds within the step and
                                    // the yield sees dilatancy HARDENING. g_fill still ramps to
                                    // 0 at the fluid hydrostatic head (near-hydrostatic safety
                                    // floor; closed-form piecewise root, bisected against the
                                    // exact decomp Newton when composed with C2), phi source
                                    // and fluid sink share g_fill exactly, top-row elements
                                    // stay EXCLUDED (their Dirichlet pin erased the v1 suction),
                                    // and the demand rate now also caps dt through the
                                    // compaction_dphi_frac limiter (geometry.cxx). Non-pair (legacy)
                                    // mode keeps the v2 relaxation-factored form. Historical
                                    // failed forms (do not retry): explicit per-substep suction
                                    // kick (v1); after-the-fact implicit suction outside the
                                    // pair (v2 -- momentum-channel runaway, ~1/D); step-start
                                    // supply gate; friction-0 test cfgs (they disable dilatancy
                                    // hardening by construction).
                                    // *** v4 (Stage-2 conjugate-exchange rederivation): the v3
                                    // in-pair suction cancels IDENTICALLY against the exchange
                                    // terms on the decompaction-OFF branch -- local pf is
                                    // unchanged by dilation within the substep, the implicit
                                    // 2x2 (dilat_pair_solve) is DELETED, and the supply limiter
                                    // degenerates to the gate g_fill = clip((pf-pf_f)/W, 0, 1).
                                    // phi still integrates the source; frame accommodation
                                    // reaches the fluid through momentum on later steps. Under
                                    // decompaction weakening (r > 1) the cancellation is only
                                    // first-order (g_eff-modified exchange) -- validation warns
                                    // (run-2 R2-9); D-ladder/Lambda_dil recalibration = Tier-2.
    double dilatancy_porosity_limit;   // critical-state / disaggregation porosity for the D_eff ramp
                                    // (Keller 2013 disaggregation range 0.25-0.35). Default 0.30.
    double rock_melt_freeze_dT;     // the melt's own solidus [K] below the dry Katz solidus Ts(P)
    double rock_melt_water_wt;      // bulk water content X_H2O [wt%] of the fertile rock; 0 = dry
    double rock_melt_cpx_modal;     // modal clinopyroxene M_cpx [-]; Katz default 0.15
    bool rock_melt_depletion;       // markers carry their depletion D (melt produced, mass fraction
                                    // of the original rock; < 0 = enriched); the EXTRACTED part
                                    // D - m_e lowers the residue's target (melting.cxx), so
                                    // drained rock melts less. Default yes; no = all fertile.
    int mattype_solidified_melt;    // material of the markers GENERATED where melt consolidates
                                    // (one per marker-share of solidified volume, genesis 5);
                                    // -1 (default) = none, the melt refreezes into the residue
    double rock_melt_solid_depletion; // D given to a solidified-melt marker and, with
                                    // rock_melt_depletion, to the extruded deposit's markers;
                                    // < 0 = enriched
                                    // source: (1 - D)x productivity above the solidus, nothing
                                    // below (default -1 = 2x)
    double fluid_conductivity;      // fluid thermal conductivity [W/m/K] (water 0.56; basaltic
                                    // melt ~1.5). Mixture k = (1-phi)k_s + phi k_f. Default 0.56.

    // rate-and-state friction parameters
    double_vec direct_a;
    double_vec evolution_b;
    double_vec characteristic_velocity;
    double_vec characteristic_distance;
    int state_var_model;
};

struct Time {
    int64_t remesh_time;
    int64_t output_time;
    int64_t start_time;
    int64_t phase_change_time;   // phase_changes(), every option; under MPI the whole op
    int64_t surface_time;        // surface_processes() in the time loop; under MPI the whole op
};

struct Markers {
    int init_marker_option;
    int markers_per_element;
    int min_num_markers_in_element;
    int replenishment_option;
    uint random_seed;
    double init_marker_spacing;
};

struct Debug {
    bool dt;
};

enum RSFSlipRateProjectionOption {
    rsf_slip_rate_projection_maximum_shear = 0,
    rsf_slip_rate_projection_total_strain_rate = 1
};

// Slots of Variables::cf_budget; each is one ledger column of the .compaction log.
enum CfLedger {
    LED_CLAMPED, LED_PINNED, LED_OUTFLUX, LED_PLASTIC, LED_VOLADV, LED_SOURCE, LED_CLIP,
    LED_OUTFLUX_RAW, LED_PINNED_TOP, LED_ROCK, N_CF_LEDGER
};

enum CfPfSolver {
    cf_pf_picard = 0,
    cf_pf_anderson = 1
};

enum MassScalingReferenceSpeed {
    mass_scaling_speed_shear = 0,
    mass_scaling_speed_bulk = 1
};

enum MonitorPointType {
    monitor_point_particle = 0,
    monitor_point_grid = 1
};

enum MonitorRemeshOutput {
    monitor_remesh_before = 0,
    monitor_remesh_both = 1
};

struct Monitor {
    bool enabled;
    int step_interval;
    int num_points;

    std::string points_unit;
    double points_scale_to_m;
    int point_type;
    int remesh_output;

    double_vec points_x;
    double_vec points_y;
    double_vec points_z;

    std::string output_prefix;
    bool write_header;

    bool output_coord;
    bool output_velocity;
    bool output_force;
    bool output_temperature;
    bool output_pore_pressure;
    bool output_bcflag;

    bool output_stress;
    bool output_strain;
    bool output_strain_rate;
    bool output_plastic_strain;
    bool output_plastic_strain_rate;

    bool output_radiogenic_source;
    bool output_density;
    bool output_mesh_quality;
    bool output_viscosity;
    bool output_material;

    bool output_dynamic_friction;
    bool output_state_variable;
};

// One rectangular patch (a segment in 2D, per unit strike length).
struct SlipPatch {
    double center[NDIMS];   // in m
    double strike, dip, rake;
    double length;          // along strike, in m; in 2D it only sizes a moment's slip
    double width;           // down dip, in m
    double slip;            // in m
    double moment;          // if > 0 (in N m), slip = moment / (band's mean shear modulus x length x width)
};

// Prescribed fault slip, applied as an eigenstrain in a band of elements around each
// patch (prescribed_slip.hpp). Coordinates: x east, y north, z up; angles in degrees.
struct Source {
    int slip_option;
    double slip_start_time_in_yr;
    double slip_duration_in_yr;
    // The two times above in s, each rounded once when the input is read, so that
    // a compiler cannot fuse the conversion into a later subtraction.
    double slip_start_time;
    double slip_duration;
    double band_halfwidth;      // in mesh.resolution

    // slip_option 1: one rectangular patch (a segment in 2D)
    double_vec patch_center;    // [x, y, z] (2D: [x, z]), in m
    double patch_strike;        // also the mechanism of slip_option 2
    double patch_dip;
    double patch_rake;
    double patch_length;        // along strike, in m; 3D only
    double patch_width;         // down dip, in m
    double patch_slip;          // in m

    // slip_option 2: the patch a magnitude implies, through a scaling relation
    double magnitude;           // moment magnitude Mw
    double_vec hypocenter;      // [x, y, z] (2D: [x, z]), in m
    int scaling_relation_option;

    // slip_option 3: a table of patches, e.g. from a finite-fault inversion
    std::string subfault_filename;
    std::vector<SlipPatch> subfaults;
};

struct PointCloud {
    const array_t &data;

    PointCloud(const array_t &_data)
        : data(_data) {}

    inline size_t kdtree_get_point_count() const { return data.size(); }

    inline double kdtree_get_pt(const size_t idx, const size_t d) const {
        return data[idx][d];
    }

    template <class BBOX>
    bool kdtree_get_bbox(BBOX&) const { return false; }
};

using NANOKDTree = nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<double, PointCloud>, PointCloud, NDIMS>;

struct Injection {
    bool enabled = false;
    int num_points = 0;
    double_vec points_x, points_y, points_z;
    double_vec rate, start_time, end_time;
    double_vec temperature;  // fluid sources only: injection temperature (K) per point; empty: none
};

struct Param {
    Injection fluid_point_sources, heat_point_sources;
    Sim sim;
    Monitor monitor;
    Mesh mesh;
    Control control;
    BC bc;
    IC ic;
    Mat mat;
    Markers markers;
    Debug debug;
    Source source;

    // var.porosity carries the hydraulic pore fraction: hydraulics reads it, or a material starts
    // with one. Then the frame field, the remesh projection and the MPI exchange handle it.
    bool has_porosity() const
    {
        return control.has_hydraulic_diffusion ||
               std::any_of(ic.porosity.begin(), ic.porosity.end(), [](double phi) { return phi != 0; });
    }
    // var.porosity is the melt fraction: compaction flow evolves it, or a melt blob stays frozen in
    // without compaction flow. Its owner is then the compaction-flow code (start state, remap,
    // frame fields); input.cxx stops a run that asks for both uses of the array.
    bool porosity_is_melt() const
    {
        return control.is_compaction_flow() || ic.has_porosity_blob;
    }
};

// The averaged fields of one step, as a frame writes them (Output), which a remesh carries to
// its new mesh.
struct AveragedFields {
    array_t velocity;
    tensor_t strain_rate;
    tensor_t stress;
    double_vec plastic_strain_rate;
};

//
// The column of a restored side wall (remeshing_option 13): detect_side_profile records it, and
// restore_side_fields and the side-wall marker replenishment re-impose it on the material that
// enters through the wall. 2D: a depth table along the wall line. 3D: the wall face, looked up on
// its triangulation in the (along-strike, depth) plane.
// Depths are recorded below the side's top point; lookups (side_profile_locate,
// side_profile_mattype_at, side_profile_mattypes_within) measure them below the column top, the
// wall's current top point less top_rise. Checkpointed.
//
struct SideProfile {
    // wall nodes, sorted top -> bottom
    double_vec node_reldepth;      // depth below the side's top point (ascending)
    double_vec node_coord0_z;      // recorded REFERENCE depth coordinate, var.coord0[NDIMS-1]
    double_vec node_temperature;   // nodal temperature when recorded
    double_vec node_init_elem_size; // var.init_elem_size_n (restore_side_fields re-pins it)
#ifdef THREED
    double_vec node_strike;        // along-strike coordinate (side_wall_strike)
#else
    // node -> element support, CSR: node i's local elements are
    // node_support_arr[node_support_idx[i] .. node_support_idx[i+1])
    int_vec    node_support_idx;
    int_vec    node_support_arr;
#endif
    // Elements: 2D every element with a node on the wall, 3D the owners of the wall's boundary
    // facets. Only the material and the radiogenic source are recorded (see restore_side_fields).
#ifndef THREED
    double_vec elem_reldepth;      // centroid depth below the side's top point
#endif
    int_vec    elem_mattype;       // dominant marker material (replenishment lookup)
    double_vec elem_radiogenic_source;
#ifdef THREED
    // the wall face's triangulation: NODES_PER_FACET local node indices per boundary facet, and
    // each facet's owning element (local index)
    int_vec    facet_node;
    int_vec    facet_elem;
    // Uniform grid over the face's (along-strike, depth) bounding box: grid_ns x grid_nr cells,
    // cell i + grid_ns * j lists the facets whose bounding box meets it, ascending (CSR over
    // grid_idx / grid_arr). Derived, not checkpointed; built by side_profile_index_elems.
    double  grid_s0 = 0., grid_s1 = 0., grid_r0 = 0., grid_r1 = 0., grid_ds = 0., grid_dr = 0.;
    int     grid_ns = 0, grid_nr = 0;
    int_vec grid_idx, grid_arr;
#else
    // local element indices sorted by (elem_reldepth, index): the inflow-band stray window
    // (side_profile_mattypes_within). Derived, not checkpointed; built by side_profile_index_elems.
    int_vec    elem_by_depth;
#endif

    // Sum of the shifts by which remeshes snap the drifted wall back to its plane while a column
    // is recorded (EVOLVING; lower-wall inflow < 0, upper > 0). Incoming nodes get coord0[axis] =
    // plane + wall_shift, a Lagrangian entry coordinate outside the domain. clear_column() keeps
    // it, so a wall that resumes receiving continues the same entry reference.
    double wall_shift = 0.;

    // Net rise of the wall's top point by surface processes since recording (EVOLVING; update_mesh
    // adds the change of side_wall_top_z across each surface_processes call, which moves only the
    // top nodes). Between the column top and the top point lies deposit (in_deposit). 3D: the top
    // point is the top edge's highest node; the column top is exact while the edge moves as one,
    // and deposit where the edge was lower than the top point when recorded is filled from the
    // profile. Temperatures stay the recorded column's, not re-conducted under the moved surface:
    // they are off by up to about the near-surface temperature gradient x top_rise.
    double top_rise = 0.;

    int nnode() const { return static_cast<int>(node_reldepth.size()); }
    int nelem() const { return static_cast<int>(elem_mattype.size()); }
#ifdef THREED
    int nfacet() const { return static_cast<int>(facet_elem.size()); }
#endif
    // no recorded column (nelem() == 0 too): the one emptiness test. A recorded one has >= 2 wall
    // nodes (detect_side_profile); the 2D side_profile_locate relies on it.
    bool empty() const { return node_reldepth.empty(); }
    // rel = depth below the column top. Above the wall's top point (rel < -top_rise: a band element
    // reaching higher inland ground) is not deposit; the lookups clamp it onto the profile top.
    // top_rise is net (a re-deposit after erosion counts as the original top layer).
    bool in_deposit(double rel) const { return rel < 0. && rel >= -top_rise; }
    // drop the recorded column (top_rise too: it is relative to the column), keep wall_shift
    void clear_column() { const double w = wall_shift; *this = SideProfile(); wall_shift = w; }
};

// Restored side walls of remeshing_option 13: x0, x1 in 2D; x0, x1, y0, y1 in 3D. Even entries are
// the lower plane (coordinate 0), odd entries the upper plane (xlength / ylength) of their axis.
// Variables::side_profile is indexed in this order.
#ifdef THREED
const int NSIDEWALL = 4;
const uint  SIDEWALL_FLAG[NSIDEWALL] = { BOUNDX0, BOUNDX1, BOUNDY0, BOUNDY1 };
const int   SIDEWALL_AXIS[NSIDEWALL] = { 0, 0, 1, 1 };
const int   SIDEWALL_BDRY[NSIDEWALL] = { iboundx0, iboundx1, iboundy0, iboundy1 };  // var.bfacets
const char* const SIDEWALL_NAME[NSIDEWALL] = { "x0", "x1", "y0", "y1" };
#else
const int NSIDEWALL = 2;
const uint  SIDEWALL_FLAG[NSIDEWALL] = { BOUNDX0, BOUNDX1 };
const int   SIDEWALL_AXIS[NSIDEWALL] = { 0, 0 };
const char* const SIDEWALL_NAME[NSIDEWALL] = { "x0", "x1" };
#endif
inline double side_wall_plane(const Mesh &mesh, int t)   // restored plane coordinate of wall t
{
    if (t % 2 == 0) return 0.0;
    return SIDEWALL_AXIS[t] == 0 ? mesh.xlength : mesh.ylength;
}

//
// Structures for surface processes
//
// Node-support graph in CSR: node n owns [idx[n], idx[n+1]) of arr and lidx.
// Owns the arrays and caches their pointers beside them, because .data() is not
// callable from device code -- rebind() after anything that resizes them.
struct Support {
    int_vec arr_data;   // element ids, one per (node, element) incidence
    int_vec idx_data;   // row-pointers, size nnode+1
    int_vec lidx_data;  // which local node of arr[i] the gather node is; may be
                        // left empty when only element ids are needed, and then
                        // local() must not be called

    const int* arr  = nullptr;
    const int* idx  = nullptr;
    const int* lidx = nullptr;

    void rebind() {
        arr  = arr_data.data();
        idx  = idx_data.data();
        lidx = lidx_data.empty() ? nullptr : lidx_data.data();
    }

    #pragma acc routine seq
    int size(int inode) const { return idx[inode+1] - idx[inode]; }

    #pragma acc routine seq
    const int* patch(int inode) const { return arr + idx[inode]; }

    #pragma acc routine seq
    const int* local(int inode) const { return lidx + idx[inode]; }
};

struct SurfaceInfo {

//    const double sec_year = 31556925.2;

    int efacet_top;
    int ntop;
    int etop;

    double base_level;
    double surf_diff;
    double diff_ratio_terrig;
    double diff_ratio_marine;
    double terrig_diffusivity;
    double terrig_dpeth_coeff;
    double ero_rate;
    double max_surf_vel;

    double_vec *dh;
    double_vec *spread_dv;    // mat.extrusion_spread: per top node, one sweep's deposit THICKNESS
                              // change [m] -- dv_n/A_n, not dv_n; per-step scratch, no remap and
                              // no checkpoint
    double_vec *spread_wf;    // per top facet (etop): the spreading weight base_f/NDIMS, refilled
                              // once per step before the sweeps (coord moves between steps, never
                              // inside them); same scratch contract as spread_dv
    double_vec *src_locs;

    double_vec *total_dx;
    double_vec *total_slope;

    int_vec *top_nodes;
    int_vec *top_facet_elems;

    int_vec *landform_map;
    double_vec *drainage;

    double_vec *dhacc;
    // variable allocate by remesh
    double_vec *edvacc_surf;
    double_vec *hmelt_extr;   // per NODE (nnode, like dhacc): melt height erupted this step through the
                              // surface valve, sum(q_out*dt) over the pf substeps, then the deposit
                              // thickness in place; consumed per step. control.compaction_facet_gate: melt
                              // VOLUME from cf_qtop; surface_processes makes it the height.
    double_vec *cf_qtop;     // per top facet (etop), control.compaction_facet_gate: the gated outward melt flux of
                              // the current substep (volume per time), written by compute_divq
    double_vec *edvacc_extr;  // per top facet (etop): accumulated EXTRUSIVE deposit volume awaiting a
                              // marker (twin of edvacc_surf, remapped/rescaled the same way)
    Support support_surf;  // surface node -> its top facets; no lidx needed
    segment_t *elem_and_nodes;

    int_map arctop_nodes;


    int ntops;
    int nbots;
    int_vec tops;
    int_vec coasts;
    int_vec bots;

    double_vec top_elev;
    double_vec bot_elev;

};


// Per-display-window accumulators for the status line (sim.info_display_fields). Reset
// every time a line prints, so a *_max / *_min field reports the interval that line covers
// -- NOT the .compaction running maxima, whose window is the output frame. Display-only: nothing
// here is checkpointed, so a restart simply starts a fresh window.
struct InfoDisplayWindow {
    int64_t wall_ns = 0;      // wall clock when this window opened
    int     step = 0;         // var.steps  when this window opened
    double  time = 0.0;       // var.time   when this window opened
    double  vmax_max = 0.0;
    double  dt_min = 0.0;
    int     cf_nsub_max = 0;
    int     cf_aa_iters_max = 0;     // longest Anderson solve in the window
    // the Anderson running totals when the window opened: its means and counts are differences
    int64_t aa_iters0 = 0, aa_solves0 = 0, aa_fallback0 = 0, aa_fb_substeps0 = 0;
};

// Structures for model variables
//
class MatProps;
class MarkerSet;
class VirtualTopology;
// Point sources fixed in the material, as monitor points are: the element of the
// whole mesh that holds each point and its barycentric weights there. They move
// with the mesh and are placed again by their positions after a remesh.
struct PointSourceOwners {
    int_vec element;      // per point
    double_vec weight;    // NODES_PER_ELEM per point
};

// Well screens fixed in the material: the screen in pieces, each a straight
// segment in one element of the whole mesh, in order from bottom to top. The
// barycentric coordinates of its ends, and their mean over it, which weights its
// nodal source, stay fixed while the mesh moves. length weights the prescribed
// rate and sums to the configured screen length over the active pieces.
struct WellPieces {
    int_vec well, element;
    double_vec start, end, mean;  // NODES_PER_ELEM per piece
    double_vec length;
};

// Where in its step the state of a checkpoint frame is. Only sim.has_output_during_remeshing
// writes the remesh stages.
enum CheckpointStage {
    checkpoint_regular = 0,
    checkpoint_before_remesh = 1,
    checkpoint_after_remesh = 2
};

struct Variables {
#ifdef USEMPI
    MpiSimulation *mpi = nullptr; // owned by main; null in ordinary serial builds
#endif
    double_vec *fluid_point_source = nullptr;
    double_vec *heat_source = nullptr;
    // Fluid injected at a prescribed temperature: injected volume rate and its
    // temperature-weighted sum per node, for the injected enthalpy.
    double_vec *injected_volume_rate = nullptr, *injected_heat_rate = nullptr;
    double time;
    double last_remesh_time; // Deborah-number timescale for the remesh stress blend
    double dt;
    double motion_dt = 0.0;   // dt of the previous mesh move, or zero after a fixed step
    double last_step_dt;      // dt of the step that made delta_plstrain; dt is the next step's
    double dt_cf;       // pf-diffusion substep limit [s] from compute_dt (compaction flow); sizes
                         // the compaction-flow subcycle count. LAGGED like dt: compute_dt refreshes it
                         // every slow_updates_interval steps and at each remesh, so a
                         // checkpoint restores it (never recomputed) for a bit-exact restart
    double dt_cf_diff;  // its halves: the pointwise diffusion bound min 0.5*h^2/D_h (unscaled) and the
    double dt_cf_rate;  // porosity-rate / rock-melt caps, dt_cf = min(factor*diff, rate); LAGGED like
                         // dt_cf (checkpointed). The Anderson path sizes its substeps from them.
    int cf_aa_nfallback; // Anderson substeps redone by the Picard path since the last .compaction frame
    // Anderson solver work as RUNNING TOTALS of this process (never reset, not checkpointed): the status
    // line and the .compaction each keep their own snapshot and report the difference over their own window.
    int64_t cf_aa_iters_total;        // map evaluations, all Anderson solves
    int64_t cf_aa_solves_total;       // Anderson solves (substeps attempted)
    int64_t cf_aa_fallback_total;     // of those, redone by the Picard path
    int64_t cf_aa_fb_substeps_total;  // Picard sub-substeps those redos ran
    int     cf_aa_iters_pending_max;  // longest solve since the status line last folded it in
    int cf_nsub;        // compaction-flow subcycle count of the last step (set in the main loop; .compaction)
    int cf_nsub_demand; // uncapped demand ceil(dt/(0.9*dt_cf)), running max since the last .compaction
                         // frame (reset by the writer); > nsub means compaction_substep_max truncated it
                         // and the pf row ran above its CFL. 0 under compaction_substep_max = 1
    bool cf_nsub_cap_warned; // the one-time stderr warning for the truncation has fired
    int cf_nyield;      // elements clamped by the bulk yield surface in the last pf update (last
                         // substep/sweep; set in evolve_pore_pressure; .compaction)
    int cf_nhold;       // pair elements held by the frame cap (P_e <= Y_frame) in the last pf
                         // update; .compaction lim_frame_hold
    int cf_ncavit;      // elements with vapour porosity > 0 after the last pf update (.compaction lim_cavit)
    double cf_pt_resid_pf;  // final-sweep PT residual ||pf^k - pf^{k-1}||_2 / ||pf^k - pf^0||_2,
                             // running max over the (sub)steps since the last .compaction frame (reset by
                             // the writer). -1 = no multi-sweep data (compaction_pt_sweeps <= 1): a
                             // sentinel, never 0, which is a plausible residual
    double cf_pt_resid_ps;  // same for the written-back stress trace P_s, pair mode only (a
                             // legitimate 0 on non-pair multi-sweep runs)
    double cf_cfl_eff;      // control.compaction_cfl_factor after the residual guard; LAGGED (checkpointed)
    double cf_pt_resid_win; // max PT-sweep residual since the last guard update; LAGGED (checkpointed)
    double cf_cfl_eff_min;  // min of cf_cfl_eff since the last .compaction frame (.compaction sol_cfl_eff_fmin)
    int    cf_nsweeps_max;   // most PT sweeps any substep took since the last .compaction frame (.compaction sol_sweeps_fmax;
                              // 0 on the legacy single pass)
    double cf_mu_rmax;      // PT-sweep contraction ||pf^k - pf^{k-1}|| / ||pf^{k-1} - pf^{k-2}|| of the
                             // final sweep AT the substep that set cf_pt_resid_pf this frame (a frame max
                             // of mu alone is dominated by near-converged substeps); -1 = no estimate
    int cf_nsolve_nonmono;  // decomp_pe_solve solves whose residual changes sign more than once
                             // on the bracket: max per-(sub)step count since the last .compaction
                             // frame; nonzero = the tensile datum drove the solve past its
                             // uniqueness bound
    int cf_nsolve_noconv;   // decomp_pe_solve exits without meeting ftol: max per-(sub)step count
                             // since the last .compaction frame (sol_noconv_fmax; reset by the writer)
    double cf_pe_max;   // running max since the last .compaction frame of the cell Peclet Pe_h =
                         // rho_f*cp_f*|q|*h/k_mix of the melt-borne heat term (beyond ~2 the
                         // centered Galerkin form is under-diffused); the advective Courant number
                         // with conduction off. .compaction column res_pe_fmax; reset by the writer, not
                         // checkpointed; 0 when off
    double cf_lam_dil_max;  // max over sourcing elements of the plastic-dilatancy demand
                         // measured against the compaction pressure scale (mat.dilatancy_porosity_coeff,
                         // Stage C3):
                         //   Lambda_dil = dphi_pl / (S_f * p*),  p* = (rho_s-rho_f)*g*delta_c
                         //   dphi_pl    = 2*D_eff*(1-phi)*delta_plstrain      (dt cancels)
                         // = one step's conjugate pf suction in units of p*. Written to the
                         // .compaction log as lam_dil_max. It replaced a per-step stderr warning on
                         // the bare delta_plstrain, which was blind to D (the parameter that
                         // decides the outcome) and flooded the log; see compute_dilatancy_source
                         // in compaction_flow.cxx for the measured justification. Telemetry only --
                         // the per-substep increment is ENFORCED through the mandatory
                         // control.compaction_dphi_frac cap in compute_dt, not through this number.
                         // MAX SINCE THE LAST FRAME: accumulated in the main loop, cleared by
                         // the .compaction writer. Derived fresh every step, so it needs no
                         // checkpointing. 0 when the flag is off.
    SurfaceReference *surf_ref = nullptr;   // the reference below the current surface, built at init,
                              // restart and the top of each compaction-flow step; shared by update_ref_pressure_e
                              // and the compaction-flow kernels, which read its rock surface. Not checkpointed
    // The three cumulative ledgers below are CHECKPOINTED accumulators (output.cxx writes them,
    // dynearthsol.cxx reads them back has_array-guarded); cf_extr_warned is NOT.
    double cf_melt_extruded;  // cumulative melt volume erupted through the surface and converted (.compaction)
    double cf_depo_extruded;  // cumulative solid deposit volume it became (.compaction)
    double cf_heat_extruded;  // cumulative eruption heat injected: latent + sensible [J] (.compaction)
    // The energy ledger below is the time+volume integral of the source update_temperature
    // ASSEMBLED, with its term's own gating (advection: porosity_evolution_option = 3). Heating
    // positive. Read the caveats in output.cxx's column note before using it as an energy
    // balance: it excludes the Dirichlet-adjacent share that never reaches the temperature field.
    double cf_heat_adv;       // cumulative melt-borne advective heat [J] -> .compaction heat_adv
    double cf_heat_rock;      // cumulative rock-melting latent heat applied [J] (melting
                               // negative) -> .compaction heat_rock; == L*rho_s*led_rock by construction
    long   cf_nsolid_markers; // cumulative solidified-melt markers generated -> .compaction mk_solid
    bool cf_extr_warned;      // the once-only warning (a top element with no node free to take
                               // the heat) fired; not checkpointed: it re-warns once per restart
    double l2_residual;
    double PT_initial_residual_max;
    bool PT_skip_scale_update;
    double reference_frame_time;
    // PT regular-output continuation; the checkpoint index refers to the next step.
    double output_start_time;
    int output_start_step;
    int output_next_regular_frame;
    bool output_schedule_restored;
    CheckpointStage checkpoint_stage;  // of the frame a restart read
    int steps;
    int nremesh;        // this run's remeshes, which the time summary and the manifest count
    int nremesh_prior;  // remeshes before this run (the checkpoint's "nremesh"), so the log's
                        // remesh #N continues across a restart
    bool just_remeshed;
    // Metric-size trigger progress guard (metric_size_trigger, remeshing.cxx): the oversized
    // count the last FIRED trigger saw (-1 = armed), and whether the suppression warning has
    // printed for the current episode. Derived state, never checkpointed -- a restart re-arms
    // the trigger (worth at most one extra remesh).
    int mmg_size_trigger_last_n;
    bool mmg_size_trigger_warned;
    // delta_c budget relaxation (>= 1) from compute_metric_field's element-budget pass, read by
    // dc_target_ctx (see dc_target_size). Not checkpointed: a restart resets it to 1 and the
    // first metric build restores it.
    double mmg_metric_scale;
    int noutput;
    int nphasechange;
    int nsurface;
    int info_display_next_step;
    InfoDisplayWindow info_display_window;
    Time func_time;
    Output *output = nullptr;

    int nnode;
    int nelem;
    int nseg;
    int ncontact;
    int nx, ny, nz, ncell;

    double max_vbc_val;
    double max_global_vel_mag;
    double mass_vel_mag;    // the max_global_vel_mag the current mass arrays were built from. The
                            // mass lags the velocity cache (update_mesh rebuilds it before
                            // compute_dt refreshes max_global_vel_mag), so it is checkpointed for
                            // restart() to rebuild the mass bit-exactly
    double dt_elastic_ref;      // control.dt_collapse_factor: the previous output interval's smallest
    double dt_elastic_win_min;  // dt_elastic (0 = none closed yet) and this interval's running minimum;
                                // not checkpointed, so the first interval after a restart is unchecked
    double global_dt_min;
    double compensation_pressure;
    double bottom_temperature;
    double delta_c_bg;   // background McKenzie compaction length [m] (compaction flow); set at init/restart,
                         // sizes the near-surface phi relaxation band (10*delta_c_bg)

    // These 5 arrays are allocated by external library
    array_t *coord = nullptr;
    conn_t *connectivity = nullptr;
    conn_t *connectivity_surface = nullptr;   // create_boundary_facets fills it
    segment_t *segment = nullptr;
    segflag_t *segflag = nullptr;
    regattr_t *regattr = nullptr;
    regular_t *cell = nullptr;

    uint_vec *bcflag = nullptr;
    int_vec *bnodes[nbdrytypes] = {};
    std::vector< std::pair<int,int> > *bfacets[nbdrytypes] = {};
    array_t *bnormals = nullptr;

    // the recorded column of each restored side wall, SIDEWALL_* order (SideProfile)
    SideProfile side_profile[NSIDEWALL];

    // Unit vector along the edge where two boundaries meet, NDIMS doubles per pair in
    // edge_vec. edge_slot[i*nbdrytypes + j] with i < j indexes it, and is -1 when that
    // pair shares no edge -- the state apply_vbcs has to test before dereferencing.
    // A dense nbdrytypes^2 table rather than a searchable list: 100 ints is smaller than
    // any index it could carry, so the device lookup is one load and needs no pointer.
    double_vec edge_vec;
    int edge_slot[nbdrytypes * nbdrytypes];
    double_vec vbc_vertical_div_x0;
    double_vec vbc_vertical_div_x1;
    double_vec vbc_vertical_ratio_x0;
    double_vec vbc_vertical_ratio_x1;

    int_vec *top_elems = nullptr;   // create_top_elems fills it
    int ntop_elems;
    int_vec *datum_base_node = nullptr;   // per node: the base (BOUNDZ0) node nearest in the horizontal -- the
                                //   column it belongs to for bc.datum_relax_steps (mesh.cxx
                                //   create_datum_columns, rebuilt at init/restart/remesh)
    int_vec *is_top_elem = nullptr;   // 0/1 flags, NOT std::vector<bool>: its bit-packed proxy is misread inside device kernels
    int_vec2D *markers_in_elem = nullptr;

    Support support;  // node-support graph; rebuilt by create_support()
    // control.compaction_facet_gate only (rebuilt after create_support): the element across facet i of e
    // (NODE_OF_FACET[i], opposite node i), -1 on a boundary, -2 - s on top facet s of
    // bfacets[iboundz1]; and that neighbour's local index of the facet (-1 on boundaries).
    conn_t *cf_face_nb = nullptr;
    conn_t *cf_face_loc = nullptr;
    conn_t *neighbor = nullptr; // neighboring elements for each element
    int_pair_vec *contact = nullptr; // contact elements for each element
    double_vec *ctmp = nullptr; // temporary array for contact elements

    // volume/volume_old - 1 is the last move's MECHANICAL volume increment: a top element's
    // volume_old carries its previous volume through the surface move (surface_processes)
    double_vec *volume = nullptr, *volume_old = nullptr, *volume_n = nullptr;
    // Element centroid coordinates (nelem x NDIMS). Updated ONCE per time step by
    // update_elem_centroid() at the very beginning of the main loop (and after remeshing),
    // so any function in the loop can read it instead of averaging nodal coords itself.
    // Valid until the mesh moves (update_mesh at the end of the step).
    array_t *coord_e = nullptr;
    double_vec *mass = nullptr, *tmass = nullptr;
    double_vec *hmass = nullptr;
    double_vec *ymass = nullptr; // Young's modulus for nodes
    double_vec *edvoldt = nullptr;
    double_vec *temperature = nullptr, *temperature_old = nullptr, *plstrain = nullptr, *delta_plstrain = nullptr;
    // R2 baseline (mark_quiet_required): plstrain minus its growth since the last remesh, so a
    // fossil band stays frozen. Includes the prescribed weak zone (init, restart re-seed).
    double_vec *plstrain_remesh = nullptr;
    // max(phi - phi_c_eff, 0) at the last remesh (and at init): the mesh.mmg_remesh_phi_trigger baseline.
    double_vec *phi_excess_remesh = nullptr;
    // Sub-patch volumetric drift, DERIVED every step as ln(V/V_ref) - Pi[ln(V/V_ref)];
    // feeds the control.nmd_stab_modulus penalty in update_force. Lagged by one step;
    // re-sized at a remesh by nn_interpolate_elem_fields, which is its only resize --
    // reallocate_variables does not touch it, so that call must stay unconditional.
    double_vec *vol_drift = nullptr;
    // The NMD state: the reference volume, checkpointed as "vol ref". It must follow every
    // non-velocity mesh move (see the NMD drift block in the main loop of dynearthsol.cxx).
    double_vec *vol_ref = nullptr;
    double_vec *stressyy = nullptr, *dpressure = nullptr, *viscosity = nullptr;
    double_vec *old_mean_stress = nullptr;
    double_vec *ntmp = nullptr;
    double_vec *init_elem_size_n = nullptr;   // frozen initial nodal element size for MMG metric
    // MMG only: each node's plastic-strain size-target record (KEPT REFINEMENT in
    // compute_metric_field). Only its ratio to init_elem_size_n counts: a writer that re-pins
    // init_elem_size_n must rescale it, as restore_side_fields does.
    double_vec *refined_elem_size_n = nullptr;
    double_vec *radiogenic_source = nullptr;
    // Porosity (per element): porosity = phi in [0,1].

    // Compaction flow (McKenzie compaction) flow, control.porosity_evolution_option = 3.
    // Element fluid pressure [Pa] (frame field "fluid pressure"), compression-positive
    // (= -rho_f*g*z at the IC); evolved in place each step by evolve_pore_pressure
    // (compaction_flow.cxx). It stays apart from master's nodal pore pressure var.ppressure by
    // design: compaction flow excludes control.has_hydraulic_diffusion, the two discretizations
    // differ (element pair P_f/P_e against a nodal Biot row), and the readers of var.ppressure
    // (the monitor, MPI exchange, checkpoint) never see fluid_pressure.
    double_vec *fluid_pressure = nullptr;
    double_vec *pf_n = nullptr;
    // Nodal Darcy flux q = -(k/eta_f) grad(P_f + rho_f g z) [m/s], NDIMS components: q_e from
    // compute_darcy_flux, volume-weighted to the nodes with the no-flux/base-inflow BC folded in.
    array_t *darcy_flux = nullptr;
    // Nodal segregation velocity v_d = q / phi [m/s], the pore fluid relative to the solid.
    array_t *vel_d = nullptr;
    // Nodal porosity (volume-weighted porosity) for the split v_s = vel - phi_n*v_d.
    double_vec *phi_n = nullptr;
    // Element div(q) [1/s], the melt-migration volume source: compute_divq (NMD-smoothed,
    // frozen during PT); read by evolve_pore_pressure (-div(q)/S_f) and update_stress
    // (dv_fluid = -div(q)*dt).
    double_vec *divq = nullptr;
    // Subcycle-time average of div(q) (compaction_substep_max > 1), so the eigenstrain divq*dt equals the
    // accumulated subcycle volume change of the pf row (under control.compaction_facet_gate phi moves by
    // cf_divq_phi). Not carried across a remesh.
    double_vec *divq_avg = nullptr;
    // Melt-borne advective source power density [W/m^3], heating positive: -rho_f*cp_f*(q.grad T)
    // as update_temperature assembles it (fields.cxx); not a local heating rate. Diagnostic, not
    // checkpointed; NN-remapped at a remesh because every e < nelem is written each step.
    double_vec *cf_adv_heat_rate = nullptr;
    // compaction-flow budget accumulators (length 9, checkpointed): CUMULATIVE melt volume [m^NDIMS] REMOVED
    // from the domain by each non-conserving mechanism (signed; negative = melt ADDED). Two slots
    // have been retired from the FRONT of this list (the bc.surface_drain_efficiency eruption drain, then the
    // mat.porosity_background_relax surface sponge), so these indices sit two lower than in any log or
    // comment written before those removals; the freed room is reused at the END by slot [8].
    //   [0] porosity clamps at porosity_min/max (transport stage; under rock melting also the phi >= 0
    //       floor of freezing, and an element the phase change moved outside the bounds is not pulled back)
    //   [1] bottom-reservoir phi pin (fix_bottom_porosity; negative when the reservoir feeds melt), and
    //       the remesh base re-seat (options 1/11/13): material refilled from below the restored base
    //   [2] net transport outflux dt*sum(divq*vol): melt leaving through the domain boundary --
    //       dominated by the top one-way Darcy valve passing the background segregation flux
    //       (~w0*phi0 per unit width from t=0); also carries the imposed reservoir base influx
    //       (negative contribution) and any residual div(q)-smoothing non-conservation.
    //   [3] plastic-dilatancy porosity source (mat.dilatancy_porosity_coeff, Stage C3): melt volume
    //       CREATED by shear-driven plastic dilation, with the REMOVED-sign convention
    //       (negative = melt added). Always 0 under C1/C2 alone (the bulk-yield overstress
    //       form is conservative -- fracture porosity arrives via div q, accounted in [2]).
    //   [4] advective-volume attribution -sum(phi*dvol) (C4 audit, 2026-07-29): the
    //       sum(phi*vol) change from matrix compaction/dilation that the stiff-matrix
    //       transport Dphi/Dt = -div(q) drops. ATTRIBUTION ONLY (phi untouched); noise-level
    //       in quiet runs, but the dominant closure term under vigorous drainage (the R=50
    //       chimney's -1.8% "drift" was 84% this term -- the matrix compacts by ~the erupted
    //       melt volume). Positive when compacting (removed-sign convention).
    //   [5] prescribed solid<->fluid conversion source (fluid_source.gaussian_rate, Stage A of the
    //       phase-change PRD): melt volume CREATED by the point source, REMOVED-sign
    //       convention (melting accumulates negative, freezing positive).
    //   [6] melt CREATED by the porosity-bound div(q) clip in compute_divq (Tier-1 review F8):
    //       dt*sum((divq_clipped - divq_raw)*vol), REMOVED-sign convention like [3]/[5]
    //       (clip-created melt accumulates negative). Splits the clip out of [2]: before this
    //       slot existed the clip was silently absorbed into "outflux" and closure was an
    //       algebraic identity in divq -- unable to detect the clip even in principle.
    //   [7] TRUE boundary transport outflux dt*sum(divq_raw*vol) (pre-clip; for continuous
    //       nodal q the interior facet contributions cancel exactly, so this IS the boundary
    //       flux integral). Identity: [2] == [7] + [6] (the NMD smoother is conservative);
    //       the honest closure uses [7] with [6] as its own ledger line. Under
    //       control.compaction_facet_gate the rules are conservative in the domain: [6] stays 0 and [7] is
    //       the gated (post-rule) boundary flux.
    //   [8] free-surface phi pin (bc.fix_top_porosity): melt the pin deleted from, or supplied
    //       to, the BOUNDZ1-touching band, removed-sign (positive = deleted). Counted on the
    //       heat_melt_debit side, NOT the boundary side -- the OPPOSITE of the bottom pin [1],
    //       and deliberately so: the base is a sealed wall, so [1] IS what the facet flux could
    //       not supply, whereas the top valve is unconditional and [7] has already integrated
    //       everything that crossed it, leaving the pin's overwrite an in-domain fabrication
    //       applied afterwards.
    // Closure: melt_total(t) + sum(budget) = melt_total(0) + residual, residual ~ remesh remap
    // drift. Written per output frame to modelname.compaction (Output::write_cf_budget).
    // Plain host array, NOT a managed vector: it is written on the host every pf substep, and a
    // managed 10-double object shares its page with device-touched objects, so every write
    // migrated that page off the device and the next kernel pulled it back (nsys, 2026-09-06).
    double cf_budget[10];
    // Per-element carriers from the pf chain to update_porosity's ONE reduction per (sub)step:
    // pre-smoothing div(q) raw and clipped (ledger slots LED_OUTFLUX_RAW and LED_CLIP; under control.compaction_facet_gate both hold the
    // applied divergence), and evolve_pore_pressure's health flags (CF_EV_* bits) and |deps_v^pl|.
    // A wait per producer kernel is what they replace.
    double_vec *cf_divq_raw = nullptr, *cf_divq_clip = nullptr;
    // The two below are zero-length unless control.compaction_facet_gate.
    double_vec *cf_divq_phi = nullptr;       // control.compaction_facet_gate: the phi row's div(q) this substep (the facet
                                    // divergence, smoothed among the elements cf_gate_e does not keep)
    double_vec *cf_facet_F = nullptr;        // control.compaction_facet_gate: flux out of e through facet i at e*NODES_PER_ELEM+i,
                                    // after valve/ceiling/gate, before the positivity limiter; written
                                    // by pass 0 for owned facets only, read via cf_facet_of; per-call scratch
    double_vec *cf_ev_flag = nullptr, *cf_ev_deps = nullptr;
    // Compaction-flow compaction (element-centered, recomputed each step in compaction_flow.cxx):
    //   zeta        = compaction (bulk) viscosity = r_zeta*eta*phi^-m_visc [Pa s]
    //   compaction  = compaction pressure P_c [Pa]; Maxwell-relaxed toward -zeta*edvoldt with bulk
    //                 modulus K (tau_b = zeta/K) so it can be added to the solid mean stress stably
    //   pf_target   = target pore pressure the relaxation drives P_f toward = P_s - P_c [Pa]
    double_vec *zeta = nullptr;
    double_vec *compaction = nullptr;
    double_vec *pf_target = nullptr;
    // Reference pressure at each element centroid (update_ref_pressure_e) on the mesh of the last
    // init, remesh or frame write; restart() recomputes it on the frame's mesh, so a restart holds
    // what the run held. Between those refreshes the mesh moves on. initial_stress_state reads it;
    // nothing reads it during a step yet. MPI: rank zero's full mesh only.
    double_vec *ref_pressure_e = nullptr;
    // Lagged element mean stress P_s = -tr(sigma)/NDIMS for the fixed-stress RATE coupling
    // (control.compaction_fixed_stress): dpf reads (P_s - ps_old) once per step, then ps_old := P_s.
    // NOT remesh-interpolated: refilled from the freshly remapped stress at the end of every
    // remesh (first post-remesh increment = 0 by construction); checkpointed when the flag is
    // on (restart fallback: refill from the restored stress, zero first increment).
    double_vec *cf_ps_old = nullptr;
    // Frozen substep-start pf for the PT sweeps (control.compaction_pt_sweeps > 1); lives one substep.
    double_vec *cf_pf_start = nullptr;
    double_vec *cf_phi_vap = nullptr;        // mat.cavitation: vapour (void) porosity per element -- the pore
                                    // volume the fluid could not fill at pf = fluid_pressure_floor. Persistent
                                    // state: NN-remapped like fluid_pressure, saved/restored with the frame.
    double_vec *cf_phi_vap_start = nullptr;  // frozen substep-start copy for the PT sweeps (like cf_pf_start)
    double_vec *cf_damage = nullptr;         // mat.damage_strain_scale: plastic damage D in [0, 1] per element,
                                    // written by update_cf_damage, read via cf_phi_c_eff by the
                                    // transport kernels. Persistent state: NN-remapped, zeroed and
                                    // diluted by deposition like plstrain, saved with the frame.
    // Pre-final-sweep iterates (pf^{k-1}, written-back P_s^{k-1}) for the PT residual; same
    // lifetime as cf_pf_start. Dedicated: etmp/tmp_result are clobbered by the chain.
    double_vec *cf_pf_prev = nullptr;
    double_vec *cf_ps_prev = nullptr;
    // Anderson solver scratch (control.compaction_pressure_solver = anderson; sized 0 otherwise), one substep's life:
    // the residual and damped-image rings (2*CF_AA_SLOTS element vectors), the current iterate, and the
    // substep-start var.compaction (compute_compaction advances it) and nodal var.phi_n (the base influx
    // reads it lagged) for a fallback to start over from.
    double_vec *cf_aa_hist = nullptr;
    double_vec *cf_aa_x = nullptr;
    double_vec *cf_aa_pc0 = nullptr;
    double_vec *cf_aa_phin0 = nullptr;
    // Per-step cached nodal reference head (build_cf_psi_ref) + per-chain Darcy scratch
    // hoisted out of compute_darcy_flux (the subcycled/swept path must not allocate).
    double_vec *cf_psi_ref_n = nullptr;
    double_vec *cf_psi_n = nullptr;
    double_vec *cf_psi_e = nullptr;
    // Per-STEP caches of quantities the compaction-flow subcycle freezes (mesh, plstrain, markers, time),
    // all built at the top of the porosity_evolution_option = 3 block in dynearthsol.cxx and sized 0 when
    // compaction-flow is off. cf_ten_max stays ZERO unless rheol_type & rh_plastic.
    double_vec *cf_ten_max = nullptr;   // MatProps::strength_here tension cutoff
    double_vec *cf_msrc_e = nullptr;    // Gaussian melt point source
    double_vec *rock_melt_rate = nullptr;   // control.has_rock_melting: Gamma_v [1/s] (cf_rock_melt_rate)
    double_vec *rock_melt_phi_eq = nullptr; // its equilibrium porosity target (diagnostic, output only)
    double_vec *rock_melt_depl = nullptr;   // element mean marker depletion D (diagnostic, output only)
    double_vec *rock_solid_acc = nullptr;   // solidified melt not yet turned into a marker, as a FRACTION of
                                  // the element volume (persistent: NN-remapped, checkpointed)
    double_vec *cf_shpd = nullptr;      // get_local_shape_fn (NDIMS*NODES_PER_ELEM per elem)
    array_t    *cf_q_e = nullptr;
    // Substep-start total pressure P_t = -tr(sigma)/NDIMS for the Y&P pair under PT sweeps:
    // each re-sweep restores the stress trace to this value so the pair's implicit exchange
    // refines the same substep instead of compounding (control.compaction_yp_pair && compaction_pt_sweeps > 1).
    double_vec *cf_stress_start = nullptr;   // pair: substep-start stress diagonals, NDIMS per element
    double_vec *cf_solid_row = nullptr;      // pair: substep-invariant solid row {P_e, g_eff, P_y, held}/element
                                    // (held: 1 = frame cap hold)
    double_vec *cf_gate_e = nullptr;         // 1 = kept out of the phi-row smoother under control.compaction_facet_gate
                                    // (phi <= phi_c)
    // Plastic-dilatancy porosity source (mat.dilatancy_porosity_coeff, Stage C3 v2), two fields:
    //   cf_dphi_pl_rate -- the DEMAND rate [1/s], built once per MECHANICAL step from this
    //     step's delta_plstrain (compute_dilatancy_source, compaction-flow block top, after update_stress);
    //   cf_dphi_pl_eff  -- the EFFECTIVE rate = demand * g_fill, written by every pf (sub)step
    //     from the IMPLICIT self-limiting suction solve (pf = C - A*g_fill(pf), g_fill ramping
    //     to 0 at the fluid hydrostatic head) and consumed by update_porosity in the SAME
    //     substep -- the phi source and the pf suction share g_fill exactly.
    // Both are derived per-step/substep state: recomputed before use on the first restarted
    // step from restored fields -- never checkpointed, never remesh-interpolated.
    double_vec *cf_dphi_pl_rate = nullptr;
    double_vec *cf_dphi_pl_eff = nullptr;
    // The support of a side wall with a free normal (apply_stress_bcs): the reference pressure
    // below the initial surface, built at init when gravity is on and fixed for the run. In the
    // checkpoint, as a restart's mesh no longer holds the initial surface. MPI: rank zero's
    // compute copy shares rank zero's; the metadata rebuilds it on the other ranks.
    SurfaceReference *side_reference = nullptr;

    // For hydraulic processes
    double_vec *porosity = nullptr; // pore volume fraction in each element; Param::has_porosity() and porosity_is_melt() name its use
    double_vec *ppressure = nullptr; // pore pressure
    double_vec *dppressure = nullptr; // delta pore pressure
    double_vec *plastic_pore_content = nullptr; // integrated excess fluid content per bulk volume
    double_vec *pending_plastic_pore_content = nullptr; // accepted contribution awaiting the pressure step
    double_vec *matrix_pressure = nullptr; // immobile reservoir pressure per element
    double_vec *old_temperature = nullptr; // physical-step baseline, never a PT history
    double_vec *shear_heating_rate = nullptr; // accepted nonelastic power density (W/m^3)
    double_vec *pending_shear_heat = nullptr; // undeposited physical energy per element (J; J/m in 2D)
    double_vec *plastic_porosity = nullptr; // structural porosity at fixed elastic strain
    double_vec *created_pores = nullptr; // pore volume / bulk volume at each simplex corner
    double_vec *pore_fill = nullptr; // nodal liquid fraction of newly formed pore space
    double_vec *pore_strain = nullptr; // porosity history; physical steps only
    double_vec *pore_dilation = nullptr; // remaining recoverable plastic volume strain
    // Signed plastic volume strain for opening and recovery. Phase transfer
    // changes the solid and fluid masses without adding plastic strain.
    double_vec *pore_plastic_increment = nullptr;
    double_vec *pore_recovery = nullptr; // frozen closure strain for this physical step
    double_vec *fluid_split = nullptr; // extensive numerical fixed-stress buffer, never water
    bool fluid_pressure_consumed = false; // raw pressure increment already applied to stress
    double_vec *solid_mass = nullptr; // material mass carried by nodes (kg; kg/m in 2D)
    double_vec *solid_capacity = nullptr; // material heat capacity carried by nodes (J/K; J/m/K)
    double_vec *pending_temperature = nullptr; // accepted increment awaiting mechanical consumption
    double_vec *energy_balance = nullptr; // sensible energy change, sources, carried heat, boundary reactions, error
    double_vec split_energy_balance; // change and boundary reset of the fixed-stress energy buffer
    double fluid_reference_temperature = 0; // EOS reference, preserved when temperature boundaries change
    double_vec *fluid_source = nullptr; // signed nodal well supply rate at period ratio 1 (m^3/s; m^2/s in 2D)
    PointSourceOwners fluid_points, heat_points;
    WellPieces well_pieces;
    double_vec *fluid_balance = nullptr; // storage, mechanical/thermal source, net extraction, boundary, error

    // For rate-and-state friction
    double_vec *dyn_fric_coeff = nullptr;
    double_vec *state_variable = nullptr;
    
    // For surface processes
    SurfaceInfo surfinfo{};
    int_vec melt_markers;

#ifdef HAS_GOSPL_CPP_INTERFACE
    // GoSPL driver for landscape evolution modeling
    GoSPLDriver* gospl_driver = nullptr;
#endif

    array_t *vel = nullptr, *force = nullptr, *coord0 = nullptr;
    array_t *vel_s = nullptr;
    array_t *vel_highpass_mean = nullptr;  // running mean of vel for control.has_highpass_damping; null when off
    bool vel_highpass_mean_from_chkpt = false;  // restored at a restart: do not reset it to vel
    double highpass_rate = 0, highpass_averaging_time = 0;  // values in use (given or derived)
    array_t *force_residual = nullptr;
    // Valid only after an accepted PT solve and until remeshing.
    bool PT_force_residual_valid = false;
    tensor_t *strain_rate = nullptr, *strain = nullptr, *stress = nullptr;
    // Total eigenstrain of the prescribed slip, per element, selected from the cfg and the
    // mesh of the ramp's first step. Null outside the ramp and after a remesh, then rebuilt
    // by prepare_prescribed_slip() at the next step that applies slip; checkpointed while
    // the ramp runs, so a restart continues with the same band.
    tensor_t *slip_eigenstrain = nullptr;
    double slip_step_increment = 0;  // fraction of the prescribed slip in the current physical step
    elem_cache *tmp_result = nullptr;
    double_vec *etmp = nullptr;
    int_vec *etmp_int = nullptr;

    MatProps *mat = nullptr;

    std::vector<MarkerSet*> markersets;

    int_vec2D *elemmarkers = nullptr; // for markersets[0] (mattype markers)
    double_vec2D *material_fractions = nullptr; // conservative composition between remeshes

    bool initial_equilibrium_done = false;
    // Cached marker-cell index (when uses_serpentinization_grid(), see
    // VirtualTopology in mesh.hpp). Owned; rebuilt eagerly after init(), at
    // each quality check and at the end of remeshing, and lazily by
    // subduction_phase_changes() when a restart left none it can use (see
    // phasechanges.hpp). Checkpointed (serialize()/deserialize()) so a restart
    // carries the identical lagged state the continuous run had at that step.
    VirtualTopology *vtopo = nullptr;

    Variables()
    {
        cf_face_nb = nullptr;
        cf_face_loc = nullptr;
        vtopo = nullptr;
        vbc_vertical_div_x0.resize(4);
        vbc_vertical_div_x1.resize(4);
        vbc_vertical_ratio_x0.resize(4);
        vbc_vertical_ratio_x1.resize(4);
#ifdef HAS_GOSPL_CPP_INTERFACE
        gospl_driver = nullptr;
#endif
    }

    int_vec *deform_type = nullptr; // per element: 0 elastic, 1 viscous, 2 shear failure, 3 tensile failure
                          // (set in update_stress; -1 after remesh)

    double_vec *log_table = nullptr; // for log(x) lookup table
    double_vec *tan_table = nullptr; // for tan(x) lookup table
    double_vec *sin_table = nullptr; // for sin(x) lookup table

};

#endif
