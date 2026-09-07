#ifndef DYNEARTHSOL3D_MATPROPS_HPP
#define DYNEARTHSOL3D_MATPROPS_HPP

#include <cmath>
#include "parameters.hpp"
#include "unsaturated.hpp"

// Eulerian Biot porosity: eps is the accumulated volume/grain-pressure strain.
#pragma acc routine seq
inline double biot_porosity(double phi0, double alpha, double eps)
{
    return alpha == phi0 ? phi0 : phi0 - (alpha - phi0) * std::expm1(-eps);
}

// Bound d(log phi)/d eps by the initial fractional pore-volume response
// alpha/phi0. At the crossover the Biot and exponential tangents agree.
#pragma acc routine seq
inline double pore_transition(double phi0, double alpha)
{
    return phi0 > 0 ? phi0*(alpha/(phi0+alpha)) : 0;
}

#pragma acc routine seq
inline double pore_coupling(double phi0, double alpha, double phi)
{
    if (phi >= phi0 || phi0 == 0 || alpha <= phi0) return alpha;
    return std::min(alpha, phi + alpha*(phi/phi0));
}

// Advance from any point of the same curve, including a reversal in its
// exponential tail. An initially empty pore can still open by dilation.
#pragma acc routine seq
inline double advance_porosity(double phi0, double alpha, double phi, double eps)
{
    if (phi0 == 0 || alpha <= phi0 || (eps >= 0 && phi >= phi0))
        return biot_porosity(phi,alpha,eps);
    const double join = pore_transition(phi0,alpha);
    if (phi < join) {
        if (eps <= 0) return phi*std::exp(eps*(alpha/phi0));
        const double to_join = std::log(join/phi)*(phi0/alpha);
        if (eps <= to_join) return phi*std::exp(eps*(alpha/phi0));
        return biot_porosity(join,alpha,eps-to_join);
    }
    const double next = biot_porosity(phi,alpha,eps);
    if (next >= join || !std::isfinite(eps)) return next;
    const double tail = eps+std::log1p((phi-join)/(alpha-phi));
    return join*std::exp(tail*(alpha/phi0));
}

// Recoverable pore fraction. Keep small changes accurate on each side.
#pragma acc routine seq
inline double recovered_porosity(double ref, double alpha, double phi, double strain)
{
    if (strain == 0 || phi == 0) return 0;
    const double loss = (alpha-phi)*std::expm1(strain);
    if (ref == 0 || alpha <= ref) return loss;
    const double join = pore_transition(ref,alpha);
    if (phi <= join) return -phi*std::expm1(-strain*(alpha/ref));
    if (phi-loss >= join) return loss;
    return phi-advance_porosity(ref,alpha,phi,-strain);
}

#pragma acc routine seq
inline double biot_pore_strain(double phi0, double alpha, double phi)
{
    if (phi < phi0 && alpha > phi0) {
        const double join = pore_transition(phi0,alpha);
        if (phi < join)
            return -std::log1p((phi0-join)/(alpha-phi0)) + std::log(phi/join)*(phi0/alpha);
    }
    const double reference_gap = alpha-phi0;
    const double change = (phi0-phi)/reference_gap;
    return change > -.5 ? -std::log1p(change) : std::log(reference_gap/(alpha-phi));
}

#pragma acc routine seq
inline double kozeny_carman(double k0, double phi0, double phi)
{
    const double pore = phi / phi0;
    const double solid = (1 - phi0) / (1 - phi);
    return k0 * pore * pore * pore * solid * solid;
}

// Depth of the last row of the PREM tables behind control.ref_pressure_option 1 and 2;
// ref_pressure() extrapolates their last segment below it.
constexpr double prem_max_depth = 2891e3;

#pragma acc routine seq
double ref_pressure(const Param& param, double z);
// The weight of the water above a surface at height z_surf, rho_w g max(sea level - z_surf, 0),
// with bc.has_water_loading; else 0.
#pragma acc routine seq
double loading_water_pressure(const Param& param, double z_surf);
double initial_porosity(const IC &ic, const int_vec &marker_counts);
double initial_porosity(const IC &ic, const double_vec &fractions);
void initialize_porosity(const Param &param, Variables &var);

// Cartesian shape of a Darcy or Fourier conductivity: the element's scalar
// material coefficient times this symmetric positive-definite matrix.
struct DiffusionShape {
    DiffusionShape();
    explicit DiffusionShape(const double_vec &components);
    bool is_positive_definite() const;
    void update_bound();

    double matrix[NDIMS][NDIMS] = {};
    double bound = 1;  // Largest absolute row sum, which bounds the eigenvalues.
    bool anisotropic = false;

    #pragma acc routine seq
    void apply(const double *gradient, double scale, double *flux) const
    {
        for (int d = 0; d < NDIMS; ++d) {
            if (!anisotropic) {
                flux[d] = scale * gradient[d];
            } else {
                double sum = 0;
                for (int k = 0; k < NDIMS; ++k) sum += matrix[d][k] * gradient[k];
                flux[d] = scale * sum;
            }
        }
    }

    #pragma acc routine seq
    double row_sum(const double g[NDIMS][NODES_PER_ELEM], int i) const
    {
        double gradient[NDIMS], projected[NDIMS];
        for (int d = 0; d < NDIMS; ++d) gradient[d] = g[d][i];
        apply(gradient, 1, projected);
        double row = 0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double a = 0;
            for (int d = 0; d < NDIMS; ++d) a += projected[d] * g[d][j];
            row += std::abs(a);
        }
        return row;
    }
};

// True if two of the Cartesian shapes [xx, yy, zz, xy, xz, yz] differ in the
// modeled dimensions; in 2D only the x-z plane counts.
bool shapes_differ(const std::vector<double_vec> &shapes);

using KelvinVector = std::array<double, KELVIN_DIM>;
// TI rheology and transport shapes that differ between materials, on the host.
struct MaterialAnisotropy;

class MatProps
{
public:
    MatProps(const Param& param, const Variables& var);
    MatProps(const MatProps&) = delete;
    MatProps& operator=(const MatProps&) = delete;
    ~MatProps();

    const int rheol_type;
    const int nmat;
    // Transport shape shared by all elements; conductivity_shape_at() and
    // permeability_shape_at() give each element's own.
    const DiffusionShape permeability_shape, conductivity_shape;
    const bool has_conductivity_shape;
    const int permeability_evolution_option;
    // Laws 1 and 2 only; law 3 (compaction flow) keeps the fixed hydraulic_perm here.
    #pragma acc routine seq
    bool hydraulic_permeability_evolves() const
    { return permeability_evolution_option == 1 || permeability_evolution_option == 2; }
    double hydro_step_limit = 0; // rebuilt after storage/mesh changes, not checkpointed
    double thermal_step_limit = 0; // rebuilt after capacity/mesh changes, not checkpointed

    #pragma acc routine seq
    const DiffusionShape& permeability_shape_at(int e) const;
    #pragma acc routine seq
    const DiffusionShape& conductivity_shape_at(int e) const;

    #pragma acc routine seq
    double bulkm(int e) const;
    #pragma acc routine seq
    double shearm(int e) const;
    #pragma acc routine seq
    double visc(int e) const;

    // TI rheology on the host. The stiffness bound is a row-sum norm of the
    // element's stiffness on the Kelvin basis; the minimum viscosity ratio is
    // over the modes of the element's materials.
    double ti_stiffness_bound(int e) const;
    double ti_min_viscosity_ratio(int e) const;
    // Viscous work, when requested, is per unit volume over dt.
    KelvinVector ti_stress_increment(int e, const KelvinVector& strain, const KelvinVector& stress,
                                     double dt, double pressure_shift, double& viscosity,
                                     double* viscous_work) const;

    #pragma acc routine seq
    double rho(int e) const;
    // Effective density for the force/mass/BC balance, the single source for update_force, the
    // Winkler BC, compute_mass and the IC: rho(e) (already the mixture when melt is present); with
    // has_hydraulic_diffusion and without compaction flow, the saturated hydraulic_bulk_density.
    #pragma acc routine seq
    double rho_eff(int e) const;
    #pragma acc routine seq
    double alpha(int e) const;   // thermal expansivity [1/K], arithmetic mean across markers
    #pragma acc routine seq
    double cp(int e) const;
    #pragma acc routine seq
    double specific_heat(int e) const { return arithmetic_property(heat_capacity, e); }
    #pragma acc routine seq
    double cp_fluid(int e) const;
    #pragma acc routine seq
    double vol_heat_capacity(int e) const;
    #pragma acc routine seq
    double k(int e) const;
    #pragma acc routine seq
    double rhocp_mix(int e) const;   // mixture volumetric heat capacity [J/m^3/K]; vol_heat_capacity without compaction-flow advection

    // hydraulic parameter function
    #pragma acc routine seq
    double phi(int e) const;
    #pragma acc routine seq
    double transport_porosity(int e) const;
    #pragma acc routine seq
    double existing_porosity(int e) const;
    #pragma acc routine seq
    double existing_biot(int e) const;
    #pragma acc routine seq
    double host_coupling(int e) const;
    struct StoragePoint { double phi, coupling; };
    #pragma acc routine seq
    StoragePoint host_state(int e, double strain) const;
    #pragma acc routine seq
    StoragePoint material_state(int m, double strain) const;
    #pragma acc routine seq
    bool mixed_frame(int e) const { return !frames.empty() && nmat > 1 && sole_material[e] < 0; }
    #pragma acc routine seq
    double pore_coordinate(int e, double phi) const;
    #pragma acc routine seq
    double strain_at(int e) const { return pore_strain ? (*pore_strain)[e] : 0; }
    #pragma acc routine seq
    bool evolving_frame() const { return !frames.empty(); }
    #pragma acc routine seq
    double opened_biot(int e, double pore) const;
    #pragma acc routine seq
    StoragePoint opened_state(int e, double pore, double dx) const;
    // Frame evaluation is element-local. The caller supplies pressure effects
    // through pore strain and opening, independent of the pressure discretization.
    #pragma acc routine seq
    DrainedFrame drained_frame(int e) const;
    // Shear slope is dG/dphi at fixed plastic history.
    struct ElasticFrame { double bulk, shear, shear_slope, coupling, phi; };
    #pragma acc routine seq
    ElasticFrame elastic_frame(int e, double strain, double opened, bool derivative=true) const;
    #pragma acc routine seq
    void elastic_moduli(int e, double &bulk, double &shear) const
    {
        if (evolving_frame()) {
            const auto f = drained_frame(e);
            bulk = f.bulk;
            shear = f.shear;
        } else {
            bulk = bulkm(e);
            shear = shearm(e);
        }
    }
    #pragma acc routine seq
    bool frame_valid(int e) const;
    #pragma acc routine seq
    double compaction_factor(int e) const;
    #pragma acc routine seq
    double dilation_capacity(int e, double trial) const;
    #pragma acc routine seq
    bool has_dilation_limit() const { return !critical_state_porosity.empty(); }

    // Volume-weighted properties of the initially intact constituents.
    struct PoreFrame {
        double weight = 0, plastic = 0, beta = 0;
    };
    #pragma acc routine seq
    PoreFrame pore_frame(int e) const { return has_opening_material ? pore_frames[e] : PoreFrame{}; }
    #pragma acc routine seq
    bool can_open(int e) const { return has_opening_material && pore_frames[e].weight > 0; }
    bool has_opening_material = false;
    #pragma acc routine seq
    double created_porosity(int e) const;
    #pragma acc routine seq
    double phi0(int e) const;
    #pragma acc routine seq
    double perm(int e) const;
    #pragma acc routine seq
    double alpha_fluid(int e) const;
    #pragma acc routine seq
    double alpha_solid(int e) const;
    #pragma acc routine seq
    double matrix_capacity(int e) const;
    #pragma acc routine seq
    double exchange(int e) const;
    #pragma acc routine seq
    double pore_recovery_rate(int e) const;
    #pragma acc routine seq
    double beta_fluid(int e) const;
    // Constant material reference density for Darcy gravity and mixture weight.
    #pragma acc routine seq
    double rho_fluid_reference(int e) const;
    #pragma acc routine seq
    static double rho_fluid_reference(const double_vec &density, const int_vec &marker_counts,
                                      const double_vec *porosity);
    #pragma acc routine seq
    double mu_fluid(int e) const;
    #pragma acc routine seq
    double alpha_biot(int e) const;
    #pragma acc routine seq
    double failure_pressure_coeff(int e) const;
    #pragma acc routine seq
    double beta_mineral(int e) const;
    // Frame compaction yield Y_frame [Pa] (doc/dev/compaction-flow-yp-pair.md): the pair's
    // viscous compaction runs only on the excess <P_e - Y_frame>; 0 = McKenzie (off).
    #pragma acc routine seq
    double frame_yield(int e) const;
    bool has_nonporous_material = false;
    #pragma acc routine seq
    bool porous_material(int m) const { return porosity0[m] > 0; }
    #pragma acc routine seq
    int fluid_material(int e) const { return nmat == 1 ? 0 : sole_material[e]; }
    #pragma acc routine seq
    double reference_biot(int m) const { return biot_coeff[m]; }
    // Unnormalized share of host pores. A common factor cancels for a single material.
    #pragma acc routine seq
    double pore_weight(int e, int m) const
    {
        const double w = material_weight(e,m);
        if (!w || !porosity0[m]) return 0;
        return w*(mixed_frame(e) ? material_state(m,strain_at(e)).phi : porosity0[m]);
    }
    // Intrinsic permeability of material m (m^2).
    #pragma acc routine seq
    double material_permeability(int m, double pore) const;
    // Saturation law of material m; has_partial_saturation when any law is unsaturated.
    #pragma acc routine seq
    const SaturationLaw &saturation_law(int m) const { return saturation_laws[m]; }
    #pragma acc routine seq
    double retention_pressure(int m, double p) const
    {
        return equivalent_pressure(saturation_laws[m],p,retention_integrals.empty() ?
                                   nullptr : &retention_integrals[m]);
    }
    const bool has_partial_saturation;
    // Communication and pressure assembly use the same active laws on every rank.
    bool active_retention = false;
    const bool use_saturated_heat_capacity;
    // Partly saturated pores store fluid compressibility only in their water.
    const bool saturation_weighted_storage;

    // rate-and-state friction parameters
    #pragma acc routine seq
    double d_a(int e) const;
    #pragma acc routine seq
    double e_b(int e) const;
    #pragma acc routine seq
    double c_v(int e) const;
    #pragma acc routine seq
    double d_c(int e) const;
    // Duvaut-Lions relaxation time (mat.duvaut_lions_time) of the material mixture
    #pragma acc routine seq
    double tau_dl(int e) const;

    // The Mohr-Coulomb strength: amc = 2 c sqrt(N_phi), N_phi = (1+sin phi)/(1-sin phi), N_psi
    // likewise for the dilation angle, and the tension cutoff.
    struct Strength {
        double amc, anphi, anpsi, ten_max;
    };
    // The strength and hardn, the change of cohesion per unit plastic strain.
    struct PlasticProps {
        Strength strength;
        double hardn;
    };

    // Factors of the strength that depend only on the friction and dilation
    // angles, so that a strength with fixed angles needs no trigonometry.
    struct AngleFactors {
        double anphi, anpsi, sqrt_anphi, tan_phi;
        bool zero_friction;
    };
    // One linear piece of an element's weakening law, starting at plastic
    // strain pls: the cohesion and the friction and dilation angles at pls,
    // their change per unit plastic strain, and the plastic strain where the
    // piece ends (the next pls0 or pls1 of the element's materials, or the
    // largest double). A rate-and-state piece also keeps this step's rate and
    // state terms, which stay fixed along it.
    struct StrengthPiece {
        double pls, end;
        double cohesion, friction, dilation;
        double dcohesion, dfriction, ddilation;
        int element;
        int rsf;              // 0: none; 1: rate and state; 2: frozen friction
        double rsf_terms[2];  // added to tan(friction), in this order
        AngleFactors factors;               // at pls
        Strength strength;                  // at pls
        bool has_slopes;                    // dfriction, ddilation and end are set

        // Whether the friction or dilation angle changes along the piece.
        #pragma acc routine seq
        bool angles_change() const
        {
            return (rsf != 2 && dfriction != 0) || ddilation != 0;
        }
    };
    #pragma acc routine seq
    StrengthPiece strength_piece(int e, double pls) const;
    // The strength at pls only, for every element; complete_piece adds the
    // angle slopes and the end once the element yields.
    #pragma acc routine seq
    StrengthPiece strength_here(int e, double pls) const;
    #pragma acc routine seq
    void complete_piece(int e, StrengthPiece& piece) const;
    // Without frozen_history, advances state_variable by dt and sets dyn_fric_coeff from the
    // rate and state. With it, an element with markers takes its friction angle from the stored
    // dyn_fric_coeff and changes neither. An element without markers gets dyn_fric_coeff 0.
    #pragma acc routine seq
    PlasticProps plastic_props_rsf(int e, double pls, double slip_rate,
                                   double& dyn_fric_coeff, double& state_variable,
                                   double dt, int state_model, bool frozen_history = false) const;
    // The rate-and-state piece at pls with this step's rate and state held
    // fixed: no state update and no change to the stored friction coefficient.
    #pragma acc routine seq
    StrengthPiece rsf_strength_piece(int e, double pls, double slip_rate, double state_variable,
                                     double dyn_fric_coeff, int state_model,
                                     bool frozen_history) const;
    // Strength at plastic strain piece.pls + offset, within the piece.
    #pragma acc routine seq
    Strength piece_strength(const StrengthPiece& piece, double offset) const;
    // The strength of a piece over the offsets from x to y, for a cohesion that is not
    // negative: the lowest and highest amc, anphi and ten_max, and bounds of the size of
    // their second derivatives per unit plastic strain (for ten_max, of cohesion/tan_phi
    // before the cap at tension_max; -1 where not known) and of the error of the lookup
    // tables in them.
    struct StrengthRange {
        double amc[2], anphi[2], ten_max[2];
        double curvature_amc, curvature_anphi, curvature_ten;
        double error_amc, error_anphi, error_ten;
    };
    #pragma acc routine seq
    StrengthRange piece_strength_range(const StrengthPiece& piece, double x, double y) const;
    #pragma acc routine seq
    void rsf_friction_from_state(int e, double pls, double slip_rate,
                                 double state_variable, double& dyn_fric_coeff,
                                 int state_model) const;

    // Refresh the property means before reading changed material weights. A supplied
    // element list must contain every element whose weights could have changed.
    bool refresh_elem_cache(const int_vec *elements = nullptr);

    const bool finite_density;
    const bool plastic_transport;
    const bool is_plane_strain;
    const double visc_min;
    const double visc_max;
    // mat.visc_cut; 0 = off. Under it the Maxwell
    // update and dt_maxwell both use rmu_eff = shearm * (viscosity / visc_cut). At dt = dt_maxwell,
    // tmp = rmu_eff*dt/(2*eta) = 0.25*max(1, visc_min/visc_cut) for any eta below the cut.
    const double visc_cut;
    const double tension_max;
    const double therm_diff_max;

    // rheol_type is a sum of these bits; the combinations are the cases of the stress update.
    static constexpr int rh_elastic = 1 << 0;                   // 1
    static constexpr int rh_viscous = 1 << 1;                   // 2
    static constexpr int rh_plastic = 1 << 2;                   // 4
    static constexpr int rh_plastic2d = rh_plastic | 1 << 3;    // 12
    static constexpr int rh_rsf = 1 << 4;                       // 16
    static constexpr int rh_maxwell = rh_elastic | rh_viscous;  // 3
    static constexpr int rh_ep = rh_elastic | rh_plastic;       // 5
    static constexpr int rh_evp = rh_elastic | rh_viscous | rh_plastic;           // 7
    static constexpr int rh_ep_rsf = rh_elastic | rh_plastic | rh_rsf;            // 21
    static constexpr int rh_evp_rsf = rh_elastic | rh_viscous | rh_plastic | rh_rsf;  // 23

    // Weight of a material in element e: its volume fraction when the
    // conservative material remap keeps fractions, else its marker count.
    #pragma acc routine seq
    double material_weight(int e, int material) const;
    // The fractions table the means weight by, fixed at construction; null while
    // they weight by marker counts.
    const double_vec2D* fractions() const { return material_fractions; }

private:

    // alias to field variables in var
    // ie. var.mat.temperature == var.temperature
    const array_t &coord;
    const conn_t &connectivity;
    const double_vec &temperature;
    const tensor_t &stress;
    const double_vec *stressyy;   // the out-of-plane stress in plane strain, else nullptr
    const tensor_t &strain_rate;
    const int_vec2D &elemmarkers;
    const double_vec2D *material_fractions;

    // A porosity table excludes nonporous materials from fluid property means.
    #pragma acc routine seq
    int single_value(const double_vec &values, int e, const double_vec *porosity) const;
    #pragma acc routine seq
    double arithmetic_property(const double_vec &values, int e,
                               const double_vec *porosity = nullptr) const;
    #pragma acc routine seq
    double harmonic_property(const double_vec &values, int e,
                             const double_vec *porosity = nullptr) const;

    double_vec rho0, expansivity;
    double_vec bulk_modulus, shear_modulus;
    MaterialAnisotropy *anisotropy = nullptr;  // null without TI rheology or per-material shapes
    double material_weight_sum(int e) const;
    void refresh_anisotropy(int nelem);
    struct CreepState { double temperature, pressure, rate; };
    #pragma acc routine seq
    CreepState creep_state(int e) const;
    #pragma acc routine seq
    double material_visc(int m, CreepState state) const;
    // Material mixture of the TI fluidities of element e, on the host.
    template <class Add, class Scale>
    double mix_fluidity(int e, Add add, Scale scale) const;
    double_vec visc_exponent, visc_coefficient, visc_activation_energy;
    double_vec visc_activation_volume;

    // Material-only terms of the Chen & Morgan creep law, built by the constructor.
    // Pure function of visc_exponent / visc_coefficient, never mutated.
    double_vec visc_pow_edot, visc_coef_term, visc_nR;

    // refresh_elem_cache() updates these material means from the material weights.
    // Density and viscosity also depend on evolving fields.
    static constexpr int MP_STRIDE = 8;  // One 64-byte stride per element.
    enum CacheSlot : int { MPC_BULKM = 0, MPC_SHEARM, MPC_ALPHA_BIOT,
                           MPC_CP, MPC_K, MPC_BETA_FLUID, MPC_FAILURE_PRESSURE, MPC_PHI0 };
    double_vec cache_props;
    std::vector<PoreFrame> pore_frames;
    std::vector<FrameCurve> frames;
    struct PoreSample { double x, phi, slope, curvature, bulk, shear; };
    std::vector<PoreSample> samples;
    int_vec offsets;
    void prepare_storage();
    #pragma acc routine seq
    StoragePoint curve_state(int m, double strain, int *interval=nullptr) const;
    #pragma acc routine seq
    DrainedFrame sample_frame(int m, int interval, const StoragePoint &state) const;
    #pragma acc routine seq
    double curve_coordinate(int m, double phi) const;
    #pragma acc routine seq
    PoreFrame intact_frame(int e) const;

    // Flat copy of elemmarkers, or of the material volume fractions, kept ONLY to
    // detect that it moved. A version counter bumped by each mutation site would go
    // stale the first time one is added.
    int_vec cache_markers;
    double_vec visc_fixed;           // fixed viscosity (0 = use rheology calculation)
    // A single constituent needs no averaging in the transport substeps.
    int_vec sole_material;
    double_vec cache_fractions;
    double_vec heat_capacity, therm_cond;
    double_vec fluid_heat_capacity;
    double_vec pls0, pls1;
    double_vec cohesion0, cohesion1;
    double_vec friction_angle0, friction_angle1;
    double_vec dilation_angle0, dilation_angle1, critical_state_porosity;
    double_vec duvaut_lions_time;
    // Change of cohesion and friction and dilation angles per unit plastic
    // strain on each material's weakening segment, built by the constructor.
    double_vec cohesion_slope, friction_slope, dilation_slope;

    const double_vec &log_table;
    const double_vec &tan_table;
    const double_vec &sin_table;

    const double_vec *porosity;
    double_vec porosity0, hydraulic_perm, fluid_rho0;
    double_vec dual_porosity_storage, dual_porosity_exchange;
    double_vec permeability_exponent, permeability_reference_porosity;
    double_vec pore_recovery_time, pore_recovery_temperature, pore_recovery_energy;
    const double_vec *pore_strain, *plastic_porosity, *created_pores;
    double_vec fluid_alpha, fluid_bulk_modulus, fluid_visc;
    double_vec biot_coeff, grain_compressibility, failure_pressure_coefficients;
    double_vec bulk_modulus_s;   // compaction flow only: beta_mineral is their inverse harmonic mean
    std::vector<SaturationLaw> saturation_laws;
    double_vec frame_yield_by_mat;  // per-material frame compaction yield [Pa]

    bool compaction_flow;
    bool melt_porosity;   // Param::porosity_is_melt(): var.porosity is the melt fraction
    bool has_hydraulic_diffusion;   // rho_eff() is the saturated hydraulic_bulk_density

    double porosity_weakening;      // melt weakening exp(-alpha_phi * phi) of the matrix
    double compaction_weakened_viscosity_floor;
    // melt_rho and cf_cp_f below: the fluid of compaction flow, cf_rho_f and cf_cp_f (compaction_flow.hpp)
    double melt_rho;

    // compaction-flow thermal advection (doc/dev/compaction-flow-thermal.md): fluid properties of the phi-weighted
    // mixture that k(e) and rhocp_mix(e) return under compaction_flow (melt-borne transport
    // is unconditional there); the mixture reduces to rho(e)*cp(e) exactly when there is no melt.
    double cf_cp_f, fluid_conductivity;
    std::vector<VanGenuchtenIntegral> retention_integrals;

    // rate-and-state friction
    double_vec direct_a, evolution_b, characteristic_velocity, characteristic_distance;
    // double_vec static_friction_coefficient;

    // Material means at pls: cohesion, friction and dilation angles in degrees,
    // and the cohesion slope.
    struct Weakening {
        double cohesion, friction, dilation, hardening;
        double weight;
    };
    #pragma acc routine seq
    Weakening weakening_means(int e, double pls) const;

    // The means with the friction angle of rate and state; sets dyn_fric_coeff unless
    // frozen_history, which takes the angle from it.
    #pragma acc routine seq
    Weakening plastic_weakening_rsf(int e, double pls, double slip_rate,
                                    double& dyn_fric_coeff, double state_variable,
                                    int state_model, bool frozen_history = false) const;
    #pragma acc routine seq
    void update_state_variable(int e, double slip_rate, double& state_variable,
                               double dt, int state_model) const;
    // The rate and state terms added to tan(static friction).
    #pragma acc routine seq
    void rsf_terms(int e, double slip_rate, double state_variable, int state_model,
                   double terms[2]) const;
    // rsf selects the library trigonometry of rate-and-state instead of the
    // tables of Mohr-Coulomb.
    #pragma acc routine seq
    AngleFactors angle_factors(int e, double phi, double psi, bool rsf) const;
    // The angle factors of the piece at friction angle phi and dilation angle
    // psi; a piece with rate-and-state terms (rsf 1) adds them to tan(phi).
    #pragma acc routine seq
    AngleFactors piece_factors(const StrengthPiece& piece, double phi, double psi) const;
    // The cohesion and angle factors at plastic strain piece.pls + offset.
    struct PiecePoint {
        double cohesion;
        AngleFactors factors;
    };
    #pragma acc routine seq
    PiecePoint piece_point(const StrengthPiece& piece, double offset) const;
    #pragma acc routine seq
    Strength strength_from(double cohesion, const AngleFactors& factors) const;
    #pragma acc routine seq
    void finish_piece(StrengthPiece& piece) const;
    #pragma acc routine seq
    double dilation_factor(int e) const;
};


#endif
