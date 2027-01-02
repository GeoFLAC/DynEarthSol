#ifndef DYNEARTHSOL3D_HYDRAULICS_HPP
#define DYNEARTHSOL3D_HYDRAULICS_HPP

#include <cmath>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

#include "parameters.hpp"
#include "matprops.hpp"
#include "fields.hpp"
#include "hydraulic_response.hpp"

// Constant-compressibility fluid density; rho0 is referenced to p=0 and T0.
#pragma acc routine seq
inline double fluid_density(double rho0, double beta, double alpha, double p, double t, double t0)
{
    return rho0*portable::exp(beta*p-alpha*(t-t0));
}

#pragma acc routine seq
inline double fluid_density(const MatProps &mat, double p, double t, double t0)
{
    return fluid_density(mat.rho_fluid_reference(),mat.beta_fluid(),mat.alpha_fluid(),p,t,t0);
}

// phi*fluid + (alpha - phi)*solid: a fluid and a grain property weighted by
// the pore fraction and the rest of the Biot coefficient.
#pragma acc routine seq
inline double pore_weighted(double phi, double alpha, double fluid, double solid)
{
    return phi*fluid+(alpha-phi)*solid;
}

// Effective saturation Se of an element's materials at pressure p; sat, if
// given, receives their saturation S = Sr + (1-Sr)*Se. Each material weighs
// its composition weight times its initial porosity, its share of the pores, so
// that phi(e)*S is the water volume fraction of the mixture. Linear storage
// uses Bishop's chi = Se. Both saturations equal 1 on the saturated branch.
#pragma acc routine seq
inline double element_effective_saturation(const MatProps &mat, int e, double p,
                                            double *sat = nullptr, double *dsat = nullptr,
                                            double *load = nullptr, double *dse = nullptr)
{
    double se = 0, s = 0, ds = 0, pores = 0, integral = 0, effective_slope = 0;
    for (int m = 0; m < mat.nmat; ++m) {
        const double w = mat.pore_weight(e,m);
        if (w == 0) continue;
        const SaturationLaw &r = mat.saturation_law(m);
        double derivative = 0.;
        const double se_m = effective_saturation(r, p, dsat || dse ? &derivative : nullptr);
        if (dse) effective_slope += w * derivative;
        if (load) integral += w*mat.retention_pressure(m,p);
        se += w * se_m;
        s += w * saturation_of_effective(r, se_m);
        if (dsat) ds += w * (1 - r.sr) * derivative;
        pores += w;
    }
    if (load) *load = pores > 0 ? integral/pores : p;
    if (sat) *sat = pores > 0 ? s / pores : 1;
    if (dsat) *dsat = pores > 0 ? ds / pores : 0;
    if (dse) *dse = pores > 0 ? effective_slope / pores : 0;
    return pores > 0 ? se / pores : 1;
}

// The finite-density skeleton has one strain coordinate per element.
// A single host pressure potential needs the same saturation weights
// in its pressure derivative and water inventory. Hold the reference
// pore shares fixed during a reversible path. Openings have separate fill.
#pragma acc routine seq
inline double storage_pressure(const MatProps &mat, int e, double p, double *slope = nullptr)
{
    if (slope) *slope = 1;
    if (!mat.active_retention || p >= 0) return p;
    const int only = mat.fluid_material(e);
    if (only >= 0) {
        const auto &law = mat.saturation_law(only);
        if (slope) *slope = saturation(law,p);
        return mat.retention_pressure(only,p);
    }
    double load = 0, tangent = 0, total = 0;
    for (int m = 0; m < mat.nmat; ++m) {
        const double w = mat.pore_weight(e,m);
        if (w == 0) continue;
        const auto &law = mat.saturation_law(m);
        total += w;
        load += w*mat.retention_pressure(m,p);
        if (slope) tangent += w*saturation(law,p);
    }
    if (total == 0) return p;
    if (slope) *slope = tangent/total;
    return load/total;
}

struct RetentionPoint {
    double load, effective, saturation, derivative;
};

#pragma acc routine seq
inline RetentionPoint retention_point(const MatProps &mat, int m, double p)
{
    const auto &law = mat.saturation_law(m);
    double derivative;
    const double se = effective_saturation(law,p,&derivative);
    return {mat.retention_pressure(m,p),se,saturation_of_effective(law,se),(1-law.sr)*derivative};
}

struct FluidState {
    double porosity, density, water_fraction; // host porosity, water density and total liquid fraction
    double pressure_slope, temperature_slope; // derivatives of mass per bulk volume
    double opened_water = 0; // occupied fraction of bulk volume in newly created pores
    double host_effective = 1; // effective saturation of the pre-existing pores
};

// Range of the Eulerian Biot porosity law.
#pragma acc routine seq
inline bool biot_porosity_valid(const MatProps &mat, int e, double phi)
{
    return phi > 0 && phi < 1 && phi <= mat.alpha_biot(e);
}

// On a fixed grid the water inventory uses the deformed volume.
#pragma acc routine seq
inline double fixed_mesh_fluid_volume(const Variables &var, int e)
{
    double dilation = 0;
    for (int d=0; d<NDIMS; ++d) dilation += (*var.strain)[e][d];
    return (*var.volume)[e]*portable::exp(dilation);
}

#pragma acc routine seq
inline double effective_fluid_volume(const Param &param, const Variables &var, int e)
{
    return param.control.has_moving_mesh ? (*var.volume)[e] : fixed_mesh_fluid_volume(var,e);
}

// The saved porosity is anchored at the mean equivalent pressure. The
// nodal mass uses the liquid pressure for density and saturation.
#pragma acc routine seq
inline FluidState fluid_state_at_density(const MatProps &mat, int e, double p, double t, double density,
                              double phi, double reference_p, double reference_t,
                              double volume_strain, double recovery, double reference_strain,
                              const RetentionPoint *shared = nullptr)
{
    const double alpha = mat.existing_biot(e);
    const double beta_s = mat.beta_mineral(e), beta_f = mat.beta_fluid();
    const double alpha_s = mat.alpha_solid(e), alpha_f = mat.alpha_fluid();
    // A pure cell needs one retention evaluation for both the load
    // derivative and the water content, even inside a mass inverse.
    double load_p = p, dload = 1, sat = 1, derivative = 0, effective = 1;
    if (mat.active_retention && p < 0) {
        const int m = mat.fluid_material(e);
        if (m >= 0) {
            const auto point = shared ? *shared : retention_point(mat,m,p);
            effective = point.effective;
            derivative = point.derivative;
            sat = dload = point.saturation;
            load_p = point.load;
        } else {
            effective = element_effective_saturation(mat,e,p,&sat,&derivative,
                                                     beta_s != 0 ? &load_p : nullptr);
            dload = sat;
        }
    }
    const double increment = -volume_strain-beta_s*(load_p-reference_p)+
                             alpha_s*(t-reference_t)+recovery;
    double next = 0, coupling = 0;
    if (alpha != 0) {
        if (mat.evolving_frame()) {
            const auto s = mat.host_state(e,reference_strain-increment);
            next = s.phi;
            coupling = s.coupling;
        } else {
            next = advance_porosity(mat.phi0(e),alpha,phi,-increment);
            coupling = pore_coupling(mat.phi0(e),alpha,next);
        }
    }
    FluidState state = {next,density,next,density*pore_weighted(next,coupling,beta_f,beta_s*dload),
                                       -density*pore_weighted(next,coupling,alpha_f,alpha_s)};
    if (mat.active_retention && p < 0) {
        state.host_effective = effective;
        state.water_fraction *= sat;
        state.pressure_slope = sat*state.pressure_slope + density*next*derivative;
        state.temperature_slope *= sat;
    }
    return state;
}

// At the current element means, the saved strain anchors every evolving
// frame. Only a transport trial needs to supply an earlier strain.
#pragma acc routine seq
inline FluidState fluid_state(const MatProps &mat, int e, double p, double t, double t0,
                              double phi, double reference_p, double reference_t,
                              double volume_strain = 0, double recovery = 0)
{
    const double density = fluid_density(mat,p,t,t0);
    return fluid_state_at_density(mat,e,p,t,density,phi,reference_p,reference_t,volume_strain,recovery,mat.strain_at(e));
}

// Compliance for the recorded mean total stress: in-plane mean in 2D,
// three-dimensional mean in 3D. Both relate that mean to volumetric strain.
#pragma acc routine seq
inline double hydraulic_mean_stress_compliance(const MatProps &mat, int e)
{
    if (NDIMS == 3) return 1.0 / mat.bulkm(e);
    double bulk, shear;
    mat.elastic_moduli(e,bulk,shear);
    return 1.0 / (bulk + shear / 3.0);
}

#pragma acc routine seq
inline bool hydraulic_element(const MatProps &mat, int e)
{
    return mat.phi0(e) > 0 || mat.created_porosity(e) > 0;
}

inline int hydraulic_reference_material(const Param &param)
{
    const int ref = param.mat.mattype_ref;
    if (param.ic.porosity[ref] > 0) return ref;
    for (int m = 0; m < param.mat.nmat; ++m)
        if (param.ic.porosity[m] > 0) return m;
    return ref;
}

// Biot fluid content is zeta = alpha*eps_v + p/M, with tension-positive strain,
// and 1/M = phi/K_f + (alpha - phi)/K_s at porosity phi. The linear Biot model
// passes the reference porosity phi0(e) of the same material mixture as alpha,
// so that phi <= alpha holds after a remesh changes phi(e); at alpha = 1 the
// grain term is zero for any phi.
#pragma acc routine seq
inline double hydraulic_inverse_biot_modulus(const MatProps &mat, int e, double phi)
{
    if (mat.evolving_frame()) phi = mat.existing_porosity(e);
    const double base = pore_weighted(phi,mat.host_coupling(e),mat.beta_fluid(),mat.beta_mineral(e));
    const double open = mat.created_porosity(e);
    if (!open) return base;
    const auto frame = mat.pore_frame(e);
    return base+pore_weighted(open,mat.opened_biot(e,open),mat.beta_fluid(),frame.beta);
}

// Fluid part phi/K_f of the inverse Biot modulus. With
// MatProps::saturation_weighted_storage, partly saturated pores keep only
// S times it.
#pragma acc routine seq
inline double hydraulic_fluid_storage(const MatProps &mat, int e, double phi)
{
    return phi * mat.beta_fluid();
}

// Temperature baseline belongs to the physical step, not to constitutive trials.
#pragma acc routine seq
inline double hydraulic_temperature_change(const Variables &var, int e)
{
    if (!var.old_temperature && !var.pending_temperature) return 0;
    double change = 0;
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = (*var.connectivity)[e][i];
        change += (var.pending_temperature ? (*var.pending_temperature)[n] :
                   (*var.temperature)[n]-(*var.old_temperature)[n])/NODES_PER_ELEM;
    }
    return change;
}

// Temperature changes the fluid weight when heat is transported.
#pragma acc routine seq
inline bool hydraulic_buoyancy(const Param &param)
{
    return param.control.has_darcy_thermal_buoyancy;
}

struct HydraulicHead {
    double weight, buoy, slope, departure;
    bool buoyant;
};

// The prescribed conduction profile is a potential. The departure from that
// profile supplies the remaining Boussinesq drive.
#pragma acc routine seq
inline HydraulicHead hydraulic_head(const Param &param, const Variables &var, int e)
{
    HydraulicHead head{};
    head.weight = var.mat->rho_fluid_reference() * param.control.gravity;
    if (!hydraulic_buoyancy(param) || head.weight == 0) return head;
    const double alpha = var.mat->alpha_fluid();
    if (alpha == 0) return head;
    head.buoyant = true;
    head.buoy = alpha * head.weight;
    if (param.bc.tbc[iboundz0] == 1 && param.bc.tbc[iboundz1] == 1)
        head.slope = (thermal_boundary_value(param, iboundz0) - thermal_boundary_value(param, iboundz1)) /
                     param.mesh.zlength;
    double excess = 0;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = (*var.connectivity)[e][j];
        const double z = (*var.coord)[n][NDIMS-1];
        excess += (*var.temperature)[n] - (param.bc.surface_temperature - head.slope*z);
    }
    head.departure = head.buoy * excess / NODES_PER_ELEM;
    return head;
}

// The P1 shape gradients sum to zero, so only potential differences drive flow.
#pragma acc routine seq
inline void hydraulic_drive(const Variables &var, const double_vec &pressure, int e,
                            const double grad[NDIMS][NODES_PER_ELEM], const HydraulicHead &head,
                            double drive[NDIMS])
{
    const ConstConnAccessor conn = (*var.connectivity)[e];
    const double p0 = pressure[conn[0]];
    const double z0 = (*var.coord)[conn[0]][NDIMS-1];
    for (int d = 0; d < NDIMS; ++d) drive[d] = 0;
    for (int j = 1; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        const double z = (*var.coord)[n][NDIMS-1];
        double difference = (pressure[n] - p0) + head.weight*(z - z0);
        if (head.buoyant) difference += 0.5*head.buoy*head.slope*(z - z0)*(z + z0);
        for (int d = 0; d < NDIMS; ++d) drive[d] += grad[d][j] * difference;
    }
    if (head.buoyant) drive[NDIMS-1] -= head.departure;
}

// Additional fixed-stress storage, in 1/Pa.
#pragma acc routine seq
inline double hydraulic_fixed_stress_lag(const MatProps &mat, int e)
{
    const double alpha = mat.alpha_biot(e);
    return alpha * alpha * hydraulic_mean_stress_compliance(mat, e);
}

// Advance pressure before stress in physical-inertia or coupled explicit steps.
// PT and the reduced quasistatic flow model advance pressure after mechanics.
#pragma acc routine seq
inline bool hydraulic_explicit_coupling(const Param &param)
{
    return param.control.has_hydraulic_diffusion && !param.control.has_PT &&
           (!param.control.is_quasi_static ||
            param.control.has_poroelastic_pressure_feedback);
}

// In the predictor's nodal_pressure_storage scratch, zero is a free corner at first
// opening. A fixed reservoir has zero response even for a filled pore.
constexpr double fixed_pressure_storage = -1.;

// Between the strain-rate update and transport, these two predictor
// quantities reuse element and node scratch owned by the linear solve.
#pragma acc routine seq
inline double& post_yield_fraction(const Variables &var, int e)
{
    return (*var.edvoldt)[e];
}

#pragma acc routine seq
inline double& predictor_storage(const Variables &var, int n)
{
    return (*var.nodal_pressure_storage)[n];
}

#pragma acc routine seq
inline bool hydraulic_dilation_predictor(const Param &param, const Variables &var)
{
    return var.new_porosity_at_vertex && param.control.fluid_mass_option == 1 &&
           (param.mat.rheol_type & MatProps::rh_plastic) && hydraulic_explicit_coupling(param);
}

// Only reduce the additional time allowed for subcycling.
#pragma acc routine seq
inline bool hydraulic_adaptive_step(const Param &param, const Variables &var)
{
    return param.control.has_local_time_stepping && param.control.hydraulic_dt_multiplier != 1 &&
           !param.control.fixed_dt &&
           var.fixed_stress_buffer && hydraulic_explicit_coupling(param);
}

inline bool hydraulic_coupling_control(const Param &param, const Variables &var)
{
    return param.control.hydraulic_dt_multiplier == 0 && hydraulic_adaptive_step(param,var);
}

#pragma acc routine seq
inline bool hydraulic_strain_form(const Param &param)
{
    return param.control.fluid_mass_option == 0 && hydraulic_explicit_coupling(param);
}

// This step exchanges sediment with the water inventory after Darcy flow.
inline bool has_surface_exchange(const Param &param)
{
    return param.control.fluid_mass_option == 1 && param.control.surface_process_option == 1;
}

inline bool hydraulic_uses_drained_wave_limit(const Param &param)
{
    // Pure viscosity also has an explicit momentum diffusion limit.
    return param.control.fixed_dt == 0 && hydraulic_strain_form(param) &&
           !param.control.has_poroelastic_pressure_feedback &&
           (param.mat.rheol_type & MatProps::rh_elastic);
}

// An unmixed elastic stress increment gives the local volumetric strain.
#pragma acc routine seq
inline bool hydraulic_mean_stress_source(const Param &param)
{
    return param.control.has_poroelastic_pressure_feedback && !hydraulic_strain_form(param) &&
           param.mat.rheol_type == MatProps::rh_elastic && !param.control.is_using_mixed_stress;
}

#pragma acc routine seq
inline double hydraulic_storage(const Param &param, const MatProps &mat, int e, double inverse_biot)
{
    // Without mechanical feedback, use the reduced fixed-stress capacity
    // at either inertia setting.
    return hydraulic_explicit_coupling(param) && param.control.has_poroelastic_pressure_feedback
        ? inverse_biot : inverse_biot + hydraulic_fixed_stress_lag(mat, e);
}

#pragma acc routine seq
inline double hydraulic_storage(const Param &param, const MatProps &mat, int e)
{
    return hydraulic_storage(param, mat, e, hydraulic_inverse_biot_modulus(mat, e, mat.phi0(e)));
}

#pragma acc routine seq
inline double hydraulic_mobility(const MatProps &mat, int e)
{
    return mat.perm(e) / mat.mu_fluid();
}

// Apply retention at the corners before averaging the skeleton load.
#pragma acc routine seq
inline void fluid_means(const Variables &var, int e, double &p, double &t)
{
    p = t = 0;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = (*var.connectivity)[e][j];
        p += storage_pressure(*var.mat,e,(*var.ppressure)[n])/NODES_PER_ELEM;
        t += (*var.temperature)[n]/NODES_PER_ELEM;
    }
}

// fluid_state of element e at node n's pressure and temperature, about the
// element means p, t (fluid_means) and the saved porosity.
#pragma acc routine seq
inline FluidState nodal_fluid_state(const Variables &var, int e, int n, double p, double t)
{
    // Evolving frames recover porosity from strain at the trial pressure.
    const double phi = var.mat->evolving_frame() ? 0 : var.mat->existing_porosity(e);
    auto state = fluid_state(*var.mat,e,(*var.ppressure)[n],(*var.temperature)[n],
                             var.fluid_reference_temperature,phi,p,t);
    if (var.mat->has_opening_material_fraction(e)) {
        const auto frame = var.mat->pore_frame(e);
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            if ((*var.connectivity)[e][i] != n) continue;
            const double pore = (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i];
            state.opened_water = pore*(*var.water_saturation_in_new_pores)[n];
            state.water_fraction += state.opened_water;
            const double coupling = var.mat->opened_biot(e,pore);
            state.pressure_slope += state.density*pore_weighted(pore,coupling,var.mat->beta_fluid(),frame.beta);
            state.temperature_slope -= state.density*(*var.water_saturation_in_new_pores)[n]*
                pore_weighted(pore,coupling,var.mat->alpha_fluid(),var.mat->alpha_solid(e));
        }
    }
    return state;
}

// Bound the undrained increment alpha_e * max_j(alpha_j / S_j).
// Each corner's pressure response uses its own coupling and storage. After
// remeshing both can vanish together while the element coupling stays finite.
#pragma acc routine seq
inline double hydraulic_wave_increment(const Variables &var, int e, double inverse_biot)
{
    const double alpha = var.mat->alpha_biot(e);
    if (!var.fixed_stress_buffer || !(var.fluid_reference_temperature > 0))
        return alpha*alpha/inverse_biot;
    const auto conn = (*var.connectivity)[e];
    double p, t;
    fluid_means(var, e, p, t);
    double increment = alpha*alpha/inverse_biot;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const auto state = nodal_fluid_state(var,e,conn[j],p,t);
        double coupling = alpha;
        if (var.mat->has_opening_material_fraction(e)) {
            const double pore = (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j];
            coupling = var.mat->host_coupling(e)+var.mat->opened_biot(e,pore);
            if (coupling == 0) continue;
        }
        const double storage = state.pressure_slope/state.density;
        increment = std::max(increment,alpha*coupling/storage);
    }
    return increment;
}

#pragma acc routine seq
inline double hydraulic_diffusivity(const Param &param, const MatProps &mat, int e)
{
    return hydraulic_element(mat, e)
        ? mat.permeability_shape_at(e).bound * hydraulic_mobility(mat, e) / hydraulic_storage(param, mat, e) : 0;
}

// Bulk density with the pores filled to saturation sat. Gravity and the
// physical mass pass the element saturation, the wave-speed limit the residual
// saturation. phi*sat is formed first, so full pores give the operands of the
// saturated density and the same result where the sum is fused into a
// multiply-add.
#pragma acc routine seq
inline double hydraulic_bulk_density(const MatProps &mat, int e, double sat = 1)
{
    const double phi = mat.phi(e);
    return mat.rho(e) * (1 - phi) + mat.rho_fluid_reference() * (phi * sat);
}

// Owned nodal solid mass and actual fluid content determine physical weight.
// volume_n is the sum of patch volumes (without simplex lumping).
#pragma acc routine seq
inline double hydraulic_bulk_density(const Param &param, const Variables &var, int e, double sat = 1,
                                     double *water_sat = nullptr, double *effective = nullptr)
{
    if (!var.fixed_stress_buffer) return hydraulic_bulk_density(*var.mat,e,sat);
    double p, t, strain = 0, density = 0, capacity = 0, water = 0, mobile = 0;
    for (int d = 0; d < NDIMS; ++d) strain += (*var.strain)[e][d];
    const double ratio = param.control.has_moving_mesh ? 1 : portable::exp(strain);
    const auto conn = (*var.connectivity)[e];
    fluid_means(var, e, p, t);
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        const auto state = nodal_fluid_state(var,e,n,p,t);
        density += (*var.solid_mass)[n]/(*var.volume_n)[n]+
                   ratio*state.density*state.water_fraction/NODES_PER_ELEM;
        // Use the corner volumes of the mass balance for both saturations.
        // Created space has zero residual water and no capillary entry pressure.
        if (water_sat && (var.mat->has_opening_material_fraction(e) || var.mat->mixed_frame(e))) {
            capacity += state.porosity + (var.new_porosity_at_vertex ? (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] : 0);
            water += state.water_fraction;
            mobile += state.porosity*state.host_effective + state.opened_water;
        }
    }
    if (water_sat && (var.mat->has_opening_material_fraction(e) || var.mat->mixed_frame(e))) {
        *water_sat = capacity > 0 ? water/capacity : 0;
        if (effective) *effective = capacity > 0 ? mobile/capacity : 0;
    }
    return density;
}

// Relative permeability kr_m of material m at node n and, when se is given,
// its effective saturation Se_m, from the nodal pressure.
struct PressureLaws {
    const double_vec &p;
    #pragma acc routine seq
    double operator()(int n, int, const SaturationLaw &r, double *se) const
    {
        return relative_permeability(r, p[n], se);
    }
};

// The same values from a table of every material at every node, row n*nmat
// + m: kr, and Se when the table holds it.
struct TableLaws {
    const double *kr, *se;
    int nmat;
    #pragma acc routine seq
    double operator()(int n, int m, const SaturationLaw &, double *s) const
    {
        if (s) *s = se[n * nmat + m];
        return kr[n * nmat + m];
    }
};

// Relative permeability of an element's materials at node n, with laws
// giving each material's kr_m and Se_m there. A mixed element takes the
// composition-weighted harmonic mean of k_m*kr_m over that of k_m, the mean
// MatProps::perm() takes, so its materials pass water in series as they do
// when saturated; the ratio is exactly 1 where every law is saturated.
// effective and sat, if given, receive the pore-volume means of
// element_effective_saturation().
#pragma acc routine seq
template <class Laws>
inline double element_relative_permeability(const MatProps &mat, int e, const Laws &laws,
                                            int n, double *effective = nullptr, double *sat = nullptr)
{
    if (mat.nmat == 1 && mat.porous_material(0) && !effective && !sat)
        return laws(n, 0, mat.saturation_law(0), nullptr);
    double kr = 0, se = 0, s = 0, pores = 0;
    // Sums of w_m/(k_m*kr_m) and w_m/k_m over the present permeable materials.
    const double pore = mat.nmat > 1 && mat.permeability_evolution_option ? mat.transport_porosity(e) : 0;
    double resistance = 0, saturated_resistance = 0;
    for (int m = 0; m < mat.nmat; ++m) {
        const double amount = mat.material_weight(e, m);
        if (amount == 0) continue;
        const bool porous = mat.porous_material(m);
        const SaturationLaw &r = mat.saturation_law(m);
        double se_m = 1;
        const double kr_m = porous ? laws(n, m, r, effective || sat ? &se_m : nullptr) : 1;
        if (mat.nmat == 1) {
            kr = kr_m;
        } else {
            const double k = mat.material_permeability(m,pore);
            if (k > 0) {
                resistance += amount / (k * kr_m);
                saturated_resistance += amount / k;
            }
        }
        if (!porous) continue;
        const double w = mat.pore_weight(e, m);
        if (effective) se += w * se_m;
        if (sat) s += w * saturation_of_effective(r, se_m);
        pores += w;
    }
    if (pores == 0) {
        if (effective) *effective = 1;
        if (sat) *sat = 1;
        // Gas vents from created space without capillary entry resistance.
        // The donor inventory limits outflow even when the receiver is empty.
        return mat.created_porosity(e) > 0 ? 1 : 0;
    }
    if (effective) *effective = se / pores;
    if (sat) *sat = s / pores;
    if (mat.nmat == 1) return kr;
    return resistance > 0 ? saturated_resistance / resistance : 0;
}

// Lowest saturation an element's materials reach, with the weights of
// element_effective_saturation(): Sr for an unsaturated law, 1 for a
// saturated one.
#pragma acc routine seq
inline double element_residual_saturation(const MatProps &mat, int e)
{
    double s = 0, pores = 0;
    for (int m = 0; m < mat.nmat; ++m) {
        const double w = mat.pore_weight(e, m);
        if (w == 0) continue;
        const SaturationLaw &r = mat.saturation_law(m);
        s += w * (r.model == saturation_full ? 1.0 : r.sr);
        pores += w;
    }
    return pores > 0 ? s / pores : 1;
}

// Smallest storage of element e over all saturations, relative to its
// saturated storage: 1 unless MatProps::saturation_weighted_storage, which
// removes the fluid storage of the pores left empty at residual saturation.
#pragma acc routine seq
inline double hydraulic_storage_floor_ratio(const Param &param, const MatProps &mat, int e)
{
    if (!mat.saturation_weighted_storage) return 1;
    const double storage = hydraulic_storage(param, mat, e);
    return 1 - hydraulic_fluid_storage(mat, e, mat.phi0(e)) * (1 - element_residual_saturation(mat, e)) / storage;
}

// Element means of the nodal saturation S and effective saturation Se
// (Bishop's chi), and of the relative permeability kr: one averaging rule for
// the body force, the Darcy flux, the pressure step and the output.
#pragma acc routine seq
inline double element_mean_saturation(const MatProps &mat, int e,
                                      ConstConnAccessor conn, const double_vec &p)
{
    double s = 0;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        double sat;
        element_effective_saturation(mat, e, p[conn[j]], &sat);
        s += sat;
    }
    return s / NODES_PER_ELEM;
}

#pragma acc routine seq
template <class Laws>
inline double element_mean_relative_permeability(const MatProps &mat, int e,
                              ConstConnAccessor conn, const Laws &laws,
                              double *se_mean = nullptr, double *sat_mean = nullptr)
{
    double kr = 0, se = 0, s = 0;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        double se_j, s_j;
        kr += element_relative_permeability(mat, e, laws, conn[j], se_mean ? &se_j : nullptr,
                         sat_mean ? &s_j : nullptr);
        if (se_mean) se += se_j;
        if (sat_mean) s += s_j;
    }
    if (se_mean) *se_mean = se / NODES_PER_ELEM;
    if (sat_mean) *sat_mean = s / NODES_PER_ELEM;
    return kr / NODES_PER_ELEM;
}

#pragma acc routine seq
inline double hydrostatic_pore_pressure(double weight, double z, double head)
{
    return weight == 0 ? 0 : -weight * (z - head);
}

// Element means of the nodal pressure terms. increment is the pending raw
// change dp and equivalent_increment the matching change of the equivalent
// pore pressure, equal to it while saturated. equivalent is
// the equivalent pore pressure at the current level, so equivalent +
// equivalent_increment is its value at the mechanical time level.
struct ElementPressure {
    double increment, equivalent_increment, equivalent;
};

// At each corner linear storage uses Se*p and finite-density water
// uses the integral of S. Keep the saturated path small enough to inline.
#pragma acc routine seq
ElementPressure partial_element_pressure(const Variables &var, int e, const double_vec &p,
                                         const double_vec &dp, bool increment, bool equivalent,
                                         bool residual);

// Bulk density of element e with its pores filled to the element mean
// saturation, for gravity and the inertial mass. Defined out of line, so that
// the saturated density stays inline in the element loops.
#pragma acc routine seq
double partial_bulk_density(const Variables &var, int e);

// Body forces and density-based remeshing use the same physical mass per
// volume. Keep the saturation choice outside the element loop.
#pragma acc routine seq
inline double element_bulk_density(const Param &param, const Variables &var, int e, bool partial)
{
    if (!param.control.has_hydraulic_diffusion) return var.mat->rho(e);
    if (partial) return partial_bulk_density(var, e);
    return hydraulic_bulk_density(param, var, e);
}

// The hydraulic residual and constitutive increment use opposite signs.
// Keep each subtraction order, including the saturated raw-pressure path.
#pragma acc routine seq
template <bool residual>
inline ElementPressure element_pressure(const Variables &var, int e,
                                        const double_vec &p, const double_vec &dp,
                                        bool increment, bool equivalent)
{
    if (var.mat->active_retention)
        return partial_element_pressure(var, e, p, dp, increment, equivalent, residual);
    ConstConnAccessor conn = (*var.connectivity)[e];
    ElementPressure value = {0, 0, 0};
    #pragma acc loop seq
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        if (increment) {
            if constexpr (residual) value.increment -= dp[n] / NODES_PER_ELEM;
            else value.increment += dp[n] / double(NODES_PER_ELEM);
        }
        if (equivalent) value.equivalent += p[n] / NODES_PER_ELEM;
    }
    value.equivalent_increment = value.increment;
    return value;
}

// Pressure fields remain allocated for advection/output when transport is off.
void allocate_hydraulic_state(Variables &var);
void clear_inactive_pressure_nodes(const Variables &var);
void validate_hydraulic_boundaries(const Param &param, const Variables &var);
// After nodal remapping, reset derived assembly data without replacing the
// transferred pressure or pending increment.
void reset_hydraulic_assembly(const Param &param, Variables &var);
// Write the physical Darcy volume flux (m/s) and return the mobility
// including relative permeability. Reuse the gradients and densities
// of this evaluation for the local pressure response.
#pragma acc routine seq
double hydraulic_element_flux(const Param &param, const Variables &var, int e, double *q,
                            const double (*gradient)[NODES_PER_ELEM] = nullptr,
                            double *corner_density = nullptr);

#pragma acc routine seq
inline double corner_conductance(const MatProps &mat, int e, double mobility,
                                 const double g[NDIMS][NODES_PER_ELEM], int i)
{
    double grad[NDIMS], projected[NDIMS];
    for (int d = 0; d < NDIMS; ++d) grad[d] = g[d][i];
    mat.permeability_shape_at(e).apply(grad,mobility,projected);
    double diagonal = 0;
    for (int d = 0; d < NDIMS; ++d) diagonal += grad[d]*projected[d];
    return NODES_PER_ELEM*diagonal;
}

// P1 transfer into i from j, divided by V/N and the receiver density.
// Use the same upstream density for incipient and established flow.
#pragma acc routine seq
inline double corner_inflow(const double g[NDIMS][NODES_PER_ELEM], const double q[NDIMS],
                            const double rho[NODES_PER_ELEM], int i, int j)
{
    double flux = 0;
    for (int d = 0; d < NDIMS; ++d) flux += (g[d][i]-g[d][j])*q[d];
    return flux > 0 ? flux*rho[j]/rho[i] : flux;
}

// Fix the well screens in the material of the whole mesh (var.well_pieces): the
// configured vertical screens, or, after a remesh, the previous pieces from the
// positions of their ends (2*NDIMS per piece, see well_screen_positions).
void place_well_screens(const Param &param, Variables &var, const double_vec *ends = nullptr);
void well_screen_positions(const Variables &var, double_vec &ends);
// Nodal well supply at period ratio 1, var.fluid_source: each screen's
// rate integrated exactly against the linear shape functions along its pieces.
// The pieces move with the mesh, so it changes only when they are placed.
void assemble_well_source(const Param &param, const Variables &var);
// Advance only accepted physical strain and pressure increments; etmp is scratch.
void update_porosity(const Param &param, const Variables &var);
// Encode a transferred host pore fraction. Return any unrepresentable roundoff.
double restore_host_porosity(const Variables &var, int e, double phi);
double nodal_fluid_mass(const Param &param, const Variables &var, int n);
void restore_checkpoint_water_mass(const Param &param, Variables &var, const double_vec &saved);
// Lump the solid mass and heat capacity of the present mesh and materials onto the nodes.
// Under MPI each rank lumps them for its own nodes from the fields it holds.
void initialize_fluid_content(const Param &param, Variables &var);
double_vec hydraulic_reference(const Param &param);

// Reused physical-step workspace. The generating dt is captured before mesh
// motion can select the following step's dt; PT trials never advance it.
class HydraulicStep {
public:
    void begin(const Param &param, const Variables &var);
    void project_trial(const Param &param, Variables &var);
    void advance(const Param &param, Variables &var);
    void surface_exchange(const Param &param, Variables &var);
    // Accepted explicit step only, consumed before remeshing.
    const array_t &start_velocity() const { return initial_velocity; }
    double correction_peak = 0, normal_scale = 0;
private:
    // Host only. Graph labels depend on the nonzero pattern, whereas
    // a block response also depends on every entry of C, K and its clock.
    struct PressureCache {
        std::vector<std::array<int,2>> edges;
        std::vector<int_vec> partitions;
        int_vec widths;
        double duration = 0;
        double_vec packed, response;
        PressureModes modes;
    };
    std::unique_ptr<PressureCache> pressure_cache;
    struct Subcycle;
    struct Substep;
    void capture_elements(const Param &param, const Variables &var, bool use_frame);
    void capture_inventory(const Param &param, const Variables &var, int owned_nodes);
#ifdef USEMPI
    void exchange_transport_state(const Param &param, Variables &var, Subcycle &run, bool frame);
#endif
    void prepare_transport_heat(const Param &param, const Variables &var, const Subcycle &run);
    void initialize_subcycling(const Param &param, const Variables &var, Subcycle &run);
    void prepare_transport(const Param &param, Variables &var, Subcycle &run);
    void resize_flux_history(int nelem);
    void compute_transport_geometry(const Param &param, const Variables &var);
    void compute_prescribed_flux_rates(const Param &param, const Variables &var, const Subcycle &run);

    struct StageFluxAssembler;
    struct HydraulicNodeLimits;
    StageFluxAssembler prepare_stage_fluxes(const Subcycle &run, Substep &pass) const;
    HydraulicNodeLimits prepare_node_limits(const Param &param, const Variables &var,
                                            const Subcycle &run, bool refresh) const;
    void assemble_flux_rates(const Param &param, Variables &var, Subcycle &run, Substep &pass);
    double boundary_flux_limit(const Param &param, const Variables &var, int owned_nodes,
                               double time, double limit) const;
    void compute_fluxes_and_dt(const Param &param, Variables &var, Subcycle &run, Substep &pass);
    bool collect_equilibrium_cells(const Variables &var, const Subcycle &run, const int_vec &nodes, int_vec &cells) const;
    void exclude_unresolved_pores(const Variables &var, int owned_nodes, int_vec &cells);
    void route_equilibrium_residual(const Variables &var, Subcycle &run, const int_vec &cells,
                                    const std::vector<int_vec> &layers, bool halo);
    struct PoreBalance;
    void solve_equilibrium_pressure(const Param &param, const Variables &var, Subcycle &run,
                                    const int_vec &nodes, const int_vec &cells, bool halo,
                                    PoreBalance &work);
    void compute_equilibrium_fluxes(const Param &param, const Variables &var, Subcycle &run,
                                    const int_vec &nodes, const std::vector<int_vec> &layers);
    void find_fast_pores(const Variables &var, const Subcycle &run, double quasi_steady_dt_limit, int_vec &pending);
    void exclude_unsafe_pores(const Variables &var, double tol, int_vec &pending);
    void group_connected_pores(const Variables &var, Subcycle &run, int_vec &pending,
                               std::vector<int_vec> &layers, int_vec &coupled);
    void defer_pore_fluxes(const Variables &var, Subcycle &run);
    enum class FluxAssembly { keep, recompute };
    FluxAssembly select_quasi_steady_pores(const Param &param, const Variables &var, Subcycle &run, const Substep &pass);
    FluxAssembly select_transport_method(const Param &param, const Variables &var, Subcycle &run, const Substep &pass);
    struct ResponsePlan;
    bool prepare_pressure_response(const Variables &var, Subcycle &run, double limit);
    void select_cycles_after_short_start(Subcycle &run, const Substep &pass) const;
    void group_smooth_rkl_cycles(Subcycle &run, const Substep &pass) const;
    void set_rkl_cycle_end(Subcycle &run, double drift_limit) const;
    void plan_rkl_cycle(Subcycle &run, const Substep &pass) const;
    bool compute_integration_stage_dt(Subcycle &run, Substep &pass) const;
    void select_active_nodes_and_elements(const Param &param, const Variables &var, Subcycle &run, Substep &pass);
    #pragma acc routine seq
    void predict_slow_flux(const Param &param, const Variables &var, int e, double half);
    struct LevelCounts;
    void classify_elements(const Param &param, const Variables &var, const Subcycle &run,
                           bool midpoint, bool predict, LevelCounts &counts);
    int classify_nodes(const Variables &var, const Subcycle &run, bool midpoint,
                       LevelCounts &counts);
    void pack_active_rows(const Variables &var, Subcycle &run, int slow, bool changed);
    void classify_transport(const Param &param, const Variables &var, Subcycle &run, const Substep &pass);

    struct StageTrial;
    void prepare_forcing(const Variables &var, Subcycle &run);
    void compute_integration_stage_sources(const Param &param, const Variables &var, const Subcycle &run,
                               const StageTrial &trial, double time, double stop);
    int advance_nodes(const Param &param, Variables &var, const Subcycle &run, const Substep &pass,
                      StageTrial trial, double &boundary_mass);
    bool advance_stage(const Param &param, Variables &var, Subcycle &run, Substep &pass);
    void set_hydraulic_retry_limits(const Variables &var, Subcycle &run, const Substep &pass) const;
    void restore_initial_fluid_state(Variables &var, Subcycle &run);
    void commit_euler(const Param &param, Variables &var, Subcycle &run, const Substep &pass);
    static void advance_hydraulic_time(Subcycle &run, const Substep &pass, double interval);
    void synchronize_transport(const Param &param, Variables &var, Subcycle &run, const Substep &pass);
    void relax_pores(const Param &param, Variables &var, Subcycle &run);
    void update_pore_saturation(Variables &var);
    void update_pore_history(Variables &var);
    void report_transport(const Param &param, const Variables &var, const Subcycle &run) const;
    void check_sensible_heat_balance(Variables &var, Subcycle &run) const;
    void check_fluid_mass_balance(Variables &var, Subcycle &run, double stored, double buffer,
                                  double reset, double scale) const;
    void update_fluid_state(const Param &param, Variables &var, Subcycle &run);

    #pragma acc routine seq
    bool solve_shear_pore_correction(const Param &param, const Variables &var, int e, bool trial,
                                     MatProps::ElasticFrame &end);
    double prepare_motion(const Param &param, Variables &var, bool trial);
    void correct_mechanics(const Param &param, Variables &var);
    #pragma acc routine seq
    double correct_elastic_frame(const Param &param, Variables &var, int e,
                                 const MatProps::ElasticFrame *trial);
    #pragma acc routine seq
    double correct_element_stress(const Param &param, Variables &var, int e, const MatProps::ElasticFrame *trial);
    double interval = 0;
    double trial_deformation = 0;
    struct TransportGeometry {
        double grad[NDIMS][NODES_PER_ELEM];
        double row[NODES_PER_ELEM];
        double mobility, drift, exponential_drift, frozen_pressure_weight;
    };
    std::vector<TransportGeometry> geometry;
    std::vector<std::array<double,NODES_PER_ELEM*(NODES_PER_ELEM-1)/2>> conduction, edge_flux;
    struct FluxHistory {
        double initial, last, older;
        #pragma acc routine seq
        void constrain(double flux, double dc, bool first);
    };
    std::vector<FluxHistory> flux_history;
    elem_cache reference, transport, aux_transport;
    uint_vec pressure_tags;
    double_vec initial_pressure, temperature, initial_mass, initial_split;
    double_vec mass, target, target_roundoff, fixed_stress_mass_per_pressure, rate, storage_slope, outgoing;
    // The source-free multirate path reuses the source buffer for the
    // pressure predictor and the local equilibrium iteration.
    double_vec boundary_rate, source_rate;
    // Before Euler trials, reuse trial_pressure for pore layers and
    // response columns. RKL2 uses it for the active halo mask.
    double_vec trial_pressure, candidate_mass, candidate_fill;
    double_vec local_limit, saved_slope;
    std::vector<int> fine_element, fine_node;
    struct OpeningStep {
        double pore, pressure;
    };
    std::vector<OpeningStep> opening;
    std::vector<MatProps::OpeningCoordinate> opening_origin;
    struct ElasticStep {
        MatProps::ElasticFrame start;
        double shear_norm, mean_shear_load, initial_shear;
        double trial_shear, trial_increment;
    };
    std::vector<ElasticStep> elastic;
    double_vec energy, initial_energy, energy_rate, heat_source, source_heat, boundary_heat;
    double_vec candidate_temperature, candidate_energy, internal_heat;
    array_t initial_velocity;
    double content(const Param &param, const Variables &var, int n, double p, double t,
                   double fraction, double &slope, double *thermal_slope = nullptr) const;
};

struct CellOverlap;

// Exact overlap transfers fluid to pressure correction patches and pending shear energy to cells.
class ContentRemap {
public:
    ContentRemap(const Param &param, const Variables &var);
    // The reconstructed interface partitions the same overlap for solid,
    // existing pores and created pores. Each group has its own water inventory.
    enum PoreGroup { host_pores, opening_pores };
    using PoreVolumes = std::array<double,2>;
    struct PoreOverlap {
        PoreVolumes volume = {};
        bool reconstructed = false;
    };
    struct CellBudget {
        double target[2] = {}, magnitude[2] = {}, difference[2] = {};
        double dilatation = 0;
        bool changed = true;
    };
    struct DualPorosityOverlap {
        double matrix_fluid_volume = 0;
        double uncovered_volume = 0;
    };
    static PoreGroup pore_group(const Param &param, int m) {
        return param.ic.porosity[m] > 0 ? host_pores : opening_pores;
    }
    double_vec2D bulk_fractions(const Param &param, const double_vec2D &solid);
    double pore_fraction(int donor, PoreGroup group) const;
    using CellTransfer = std::function<std::optional<double>(
        int cell, const std::vector<CellOverlap> &overlaps, double covered_volume,
        double uncovered_volume, const double_vec &old_porosity, std::vector<PoreOverlap> &pores)>;
    // Other transfers can share the overlap pass, including the shape products if needed.
    // The callback can supply porosity when pore and solid volumes are transferred together.
    void transfer(const Param &param, Variables &var, const array_t &old_coordinate,
                  const conn_t &old_connectivity, bool integrate_first_moments = false,
                  const CellTransfer &transfer_cells = {}, const int_vec *nearest_old_cell = nullptr);
    void restore_pore_volume(const Variables &var) const;
    void prepare_inlet(Variables &var, double_vec &inlet_pressure) const;
    void restore(const Param &param, Variables &var, double_vec &pressure_change, const double_vec &inlet_pressure);
private:
    bool fluid, nonlinear;
    elem_cache old_content;
    uchar_vec old_porous;
    double_vec old_volumetric_strain;
    shapefn outside;
    std::vector<CellBudget> budget;
    double total = 0.0;
    double mapped = 0.0;
    double_vec old_dual_porosity_matrix_content;
    std::vector<DualPorosityOverlap> dual_porosity_overlap;
    double total_matrix_fluid_volume = 0;
    // The projected node carries both the physical inventory and the
    // numerical corrections needed to resume the split solve.
    enum NodeInventory {
        water_mass_index, buffer_mass_index, solid_mass_index, solid_heat_capacity_index,
        sensible_heat_index, previous_temperature_index, buffer_heat_index, inventory_channels
    };
    // Only the physical inventory is redistributed over the cell overlap.
    enum CellInventory {
        overlap_water_mass, overlap_solid_mass, overlap_solid_heat_capacity,
        overlap_sensible_heat, overlap_field_count
    };
    Array2D<double,inventory_channels*NODES_PER_ELEM> inventory;
    Array2D<double,inventory_channels> projected;
    Array2D<double,overlap_field_count> cell_overlap_inventory;
    double_vec old_pore_fraction;
    std::vector<PoreVolumes> old_pore_support;
    struct CreatedInventory {
        double pore = 0, occupied = 0, water = 0, heat = 0;
        std::array<double,NODES_PER_ELEM> water_at, heat_at;
    };
    std::vector<CreatedInventory> old_created;
    double_vec mapped_capacity;
    Array2D<double,2> overlap_pore_and_bulk_volume; // pore and bulk volumes of each rebuilt cell's overlap
    double inventory_total[inventory_channels] = {};
    double_vec heat_density, mapped_heat;
    double heat_total = 0;

    struct DonorFields;
    struct CellPores;
    bool prepare_overlap_transfer(const Param &param, Variables &var, const CellTransfer &transfer_cells,
                                  DonorFields &donors);
    std::optional<double> project_porosity(const Param &param, Variables &var, const DonorFields &donors,
                                           const CellTransfer &transfer_cells, int e, const std::vector<CellOverlap> &overlaps,
                                           double covered_volume, double uncovered, std::vector<PoreOverlap> &pores) const;
    void copy_cell_inventory(Variables &var, const DonorFields &donors, int e, int repeated,
                             const int *match, double volume);
    void project_donor(const Variables &var, DonorFields &donors, int e, const CellOverlap &cell_overlap,
                       const PoreOverlap *cut_pores, bool porous, bool add_porosity, bool rebuilt_inventory,
                       CellPores &openings);
    void project_open_pores(Variables &var, int e, double volume, uint constrained, CellPores &openings);
    void project_cell(const Param &param, Variables &var, DonorFields &donors, const CellTransfer &transfer_cells,
                      int e, const std::vector<CellOverlap> &overlaps, double covered_volume, std::vector<PoreOverlap> &pores);
    void transfer_content_to_porous_cells(const DonorFields &donors);

    struct InventoryBalance;
    struct RecoveredFields;
    using NodalInventory = Array2D<double,inventory_channels>;
    void project_cell_inventory(const Param &param, const Variables &var, const double_vec &inlet_pressure,
                                NodalInventory &target, InventoryBalance &balance) const;
    void apply_inventory_boundaries(const Param &param, Variables &var, const NodalInventory &target,
                                    const double_vec &volume, RecoveredFields &recovered, InventoryBalance &balance) const;
    void recover_pressure_and_temperature(const Param &param, Variables &var, const NodalInventory &target,
                                          RecoveredFields &recovered, InventoryBalance &balance) const;
    static double check_remap_conservation(const Param &param, const Variables &var, const NodalInventory &target,
                                           const RecoveredFields &recovered, InventoryBalance &balance);
    static void commit_inventory(const Param &param, Variables &var, const NodalInventory &target,
                                 const double_vec &volume, const RecoveredFields &recovered,
                                 double remaining_mass, double mass_tolerance);
    void report_remap_balance(const InventoryBalance &balance) const;
    void restore_inventory(const Param &param, Variables &var, const double_vec &inlet_pressure) const;
};

// Hydraulic state changes belong to initialization or accepted physical steps;
// PT constitutive trials must not advance transport or its stress reference.
void initial_hydrostatic_state(const Param &param, const Variables &var,
                              double_vec &ppressure, double_vec &pending_pressure_drop);
// Stops a conversion between materials that hold different saturations at
// the same pressure. Before stores the material weights by element.
void check_saturation_phase_change(const Variables &var, const double_vec &before);
void update_old_mean_stress(const Param &param, const Variables &var,
                           const tensor_t& stress, double_vec &old_mean_stress);

// pending_pressure_drop is the negative pressure change across one physical interval.
// hydraulic_strain_form selects the pressure order. tdot and tmp_result
// are assembly scratch.
void update_pore_pressure(const Param &param, const Variables &var,
                         double_vec &ppressure, double_vec &pending_pressure_drop,
                         double_vec &tdot, elem_cache &tmp_result,
                         const tensor_t &stress, const double_vec &old_mean_stress);

#endif
