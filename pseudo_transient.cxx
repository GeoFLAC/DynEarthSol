#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>

#include "pseudo_transient.hpp"
#include "bc.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "hydraulics.hpp"
#include "matprops.hpp"
#include "rheology.hpp"
#include "utils.hpp"
#include "mpi_simulation.hpp"

double pt_residual_rms(const Variables& var, const VelocityConstraints& constraints,
                       const array_t& force)
{
    const int nn = mpi_node_end(var);
    double scale = 0;
    long long rank = 0;
    int bad = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, constraints, force) firstprivate(nn) reduction(max:scale) reduction(+:rank) reduction(|:bad)
#endif
    #pragma acc parallel loop gang vector firstprivate(nn) reduction(max:scale) reduction(+:rank) reduction(|:bad)
    // Flatten components so every reduction update belongs to the parallel loop.
    for (long long k=0; k<static_cast<long long>(nn)*NDIMS; ++k) {
        const int n = k/NDIMS, d = k%NDIMS;
        if (d == 0) rank += constraints.free_rank[n];
        const double f = force[n][d];
        bad |= !std::isfinite(f) || !std::isfinite((*var.vel)[n][d]);
        scale = std::max(scale, std::abs(f));
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        double maxima[] = {scale, static_cast<double>(bad)};
        var.mpi->maximum(maxima, 2);
        scale = maxima[0]; bad = maxima[1] != 0;
    }
#endif
    if (bad) return std::numeric_limits<double>::quiet_NaN();
    if (scale == 0) return 0;
    // Scale before squaring: large forces must not overflow and tiny imbalances
    // must not underflow to an artificial zero residual.
    const int blocks = sum_blocks(nn), size = sum_block(nn);
    double *const terms = var.ntmp->data();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force) firstprivate(scale, nn, blocks, size, terms)
#endif
    #pragma acc parallel loop gang vector async firstprivate(nn, blocks, size) deviceptr(terms)
    for (int b=0; b<blocks; ++b) {
        double square = 0;
        #pragma acc loop seq
        for (int n=b*size; n<std::min(nn, (b+1)*size); ++n)
            for (int d=0; d<NDIMS; ++d) {
                const double f = force[n][d]/scale;
                square += f*f;
            }
        terms[b] = square;
    }
    ReproducibleSum totals[] = {0, static_cast<double>(rank)};
    add_terms(totals, 1, terms, blocks);
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->sum(totals, 2);
#endif
    return totals[1] ? scale*std::sqrt(totals[0]/totals[1]) : 0;
}

void MechanicalState::capture(const Variables& var)
{
    const int ee = mpi_element_end(var);
    #pragma acc wait
    nnode = var.nnode;
    physical_dt = var.dt;
    physical_time = var.time;
    connectivity = var.connectivity;
    if (var.shear_heating_rate) shear_heating_rate.resize(var.nelem);
    if (var.pending_plastic_pore_content) pending_plastic_pore_content.resize(var.nelem);
    if (var.plastic_volume_strain_increment) plastic_volume_strain_increment.resize(var.nelem);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(ee)
#endif
    #pragma acc parallel loop gang vector firstprivate(ee)
    for (int e=0; e<ee; ++e) {
        for (int d=0; d<NSTR; ++d) {
            stress[e][d] = (*var.stress)[e][d];
            strain[e][d] = (*var.strain)[e][d];
        }
        stressyy[e] = (*var.stressyy)[e];
        dpressure[e] = (*var.dpressure)[e];
        viscosity[e] = (*var.viscosity)[e];
        plstrain[e] = (*var.plstrain)[e];
        delta_plstrain[e] = (*var.delta_plstrain)[e];
        dyn_fric_coeff[e] = (*var.dyn_fric_coeff)[e];
        state_variable[e] = (*var.state_variable)[e];
        if (var.shear_heating_rate) shear_heating_rate[e] = (*var.shear_heating_rate)[e];
        if (var.pending_plastic_pore_content)
            pending_plastic_pore_content[e] = (*var.pending_plastic_pore_content)[e];
        if (var.plastic_volume_strain_increment) plastic_volume_strain_increment[e] = (*var.plastic_volume_strain_increment)[e];
    }
}

void MechanicalState::restore(Variables& var) const
{
    const int ee = mpi_element_end(var);
    if (var.nelem != static_cast<int>(stress.size()) || var.nnode != nnode ||
        var.connectivity != connectivity || var.dt != physical_dt || var.time != physical_time)
        die(EXIT_INTERNAL_ASSERT, "Mechanical baseline requires fixed topology and physical dt.");
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(ee)
#endif
    #pragma acc parallel loop gang vector firstprivate(ee) async
    for (int e=0; e<ee; ++e) {
        for (int d=0; d<NSTR; ++d) {
            (*var.stress)[e][d] = stress[e][d];
            (*var.strain)[e][d] = strain[e][d];
        }
        (*var.stressyy)[e] = stressyy[e];
        (*var.dpressure)[e] = dpressure[e];
        (*var.viscosity)[e] = viscosity[e];
        (*var.plstrain)[e] = plstrain[e];
        (*var.delta_plstrain)[e] = delta_plstrain[e];
        (*var.dyn_fric_coeff)[e] = dyn_fric_coeff[e];
        (*var.state_variable)[e] = state_variable[e];
        if (var.shear_heating_rate) (*var.shear_heating_rate)[e] = shear_heating_rate[e];
        if (var.pending_plastic_pore_content)
            (*var.pending_plastic_pore_content)[e] = pending_plastic_pore_content[e];
        if (var.plastic_volume_strain_increment) (*var.plastic_volume_strain_increment)[e] = plastic_volume_strain_increment[e];
    }
    #pragma acc wait
}

namespace {

struct PTWorkspace {
    HydraulicStep *water = nullptr;
    MechanicalState start;
    VelocityConstraints constraints;
    tensor_t lagged_stress;
    array_t old_velocity, undamped;
    // Node sums of |element force| from the first trial. update_force writes it through a
    // pointer in device code, so it is here on the heap and not a local of solve_pt.
    array_t magnitude;
    double_vec stress_fraction, mobility, height, effective_viscosity;
    // Adaptive dynamic relaxation only (PT_option=1); empty otherwise.
    double_vec mass_rows, secant_terms;
    array_t mass, momentum, previous_force;

    PTWorkspace(int nelem, int nnode, bool adaptive)
        : start(nelem), constraints(nnode), lagged_stress(adaptive ? 0 : nelem),
          old_velocity(nnode), undamped(nnode), magnitude(nnode),
          stress_fraction(adaptive ? 0 : nelem), mobility(adaptive ? 0 : nnode),
          height(adaptive ? 0 : nelem), effective_viscosity(nelem),
          mass_rows(adaptive ? static_cast<std::size_t>(nelem)*NODES_PER_ELEM*NDIMS : 0),
          secant_terms(adaptive ? static_cast<std::size_t>(sum_blocks(nnode))*3 : 0),
          mass(adaptive ? nnode : 0), momentum(adaptive ? nnode : 0),
          previous_force(adaptive ? nnode : 0) {}
};

// One adaptive dynamic relaxation update (Underwood 1983; Papadrakakis 1981).
// The Gershgorin mass bounds the linear reference operator, not the full
// nonlinear response. Estimate a low mode with a Rayleigh quotient along
// the latest increment, F_prev - F = K dv. Momentum is dropped when it opposes
// the current force (kinetic damping; gradient restart, O'Donoghue & Candes 2015).
// It shapes only the route to equilibrium; acceptance uses the physical residual.
void update_adaptive_dr(const Variables& var, PTWorkspace& w, int iteration, double& lowest)
{
    const int nn = mpi_node_end(var);
    double num = 0, den = 0, drive = 0;
    if (iteration > 0) {
        const int blocks = sum_blocks(nn), size = sum_block(nn);
        double *const terms = w.secant_terms.data();
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, w) firstprivate(nn, blocks, size, terms)
#endif
        #pragma acc parallel loop gang vector async firstprivate(nn, blocks, size) deviceptr(terms)
        for (int b=0; b<blocks; ++b) {
            double block_num = 0, block_den = 0, block_drive = 0;
            #pragma acc loop seq
            for (int n=b*size; n<std::min(nn, (b+1)*size); ++n)
                for (int d=0; d<NDIMS; ++d) {
                    const double dv = w.momentum[n][d];
                    block_num += dv*(w.previous_force[n][d] - w.undamped[n][d]);
                    block_den += w.mass[n][d]*dv*dv;
                    block_drive += dv*w.undamped[n][d];
                }
            terms[b] = block_num;
            terms[blocks+b] = block_den;
            terms[2*blocks+b] = block_drive;
        }
        ReproducibleSum totals[3];
        add_terms(totals, 3, terms, blocks);
#ifdef USEMPI
        if (var.mpi && var.mpi->in_kernel()) var.mpi->sum(totals, 3);
#endif
        num = totals[0]; den = totals[1]; drive = totals[2];
        if (num > 0 && den > 0)
            lowest = std::max(1e-12, std::min(1.0, num/den));
    }
    const double s = std::sqrt(lowest);
    const double alpha = 4/((1+s)*(1+s));
    const double beta = (iteration > 0 && drive >= 0) ? ((1-s)/(1+s))*((1-s)/(1+s)) : 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, w) firstprivate(alpha, beta, nn)
#endif
    #pragma acc parallel loop gang vector firstprivate(nn)
    for (int n=0; n<nn; ++n)
        for (int d=0; d<NDIMS; ++d) {
            w.momentum[n][d] = (beta > 0 ? beta*w.momentum[n][d] : 0.0) +
                alpha*w.undamped[n][d]/w.mass[n][d];
            w.previous_force[n][d] = w.undamped[n][d];
        }
    project_free_vectors(var, w.constraints, w.momentum);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, w) firstprivate(nn)
#endif
    #pragma acc parallel loop gang vector firstprivate(nn)
    for (int n=0; n<nn; ++n)
        for (int d=0; d<NDIMS; ++d) (*var.vel)[n][d] += w.momentum[n][d];
}

// Upper magnitude estimate in the free subspace, from the already assembled
// element contributions captured before boundary assembly reuses its scratch.
// Absolute projector coefficients avoid cancellation in oblique
// constraints. This is a roundoff scale, not a physical error bound.
double absolute_force_rms(const Variables& var, const VelocityConstraints& constraints,
                          array_t& magnitude)
{
    // magnitude holds the node sums recorded by update_force; boundary
    // assembly has since reused tmp_result, so it is not read again here.
    const int nn = mpi_node_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, constraints, magnitude) firstprivate(nn)
#endif
    #pragma acc parallel loop gang vector firstprivate(nn)
    for (int n=0; n<nn; ++n) {
        double assembled[NDIMS];
        for (int d=0; d<NDIMS; ++d) assembled[d] = magnitude[n][d];
        for (int i=0; i<NDIMS; ++i) {
            double value = 0;
            for (int j=0; j<NDIMS; ++j)
                value += std::abs(constraints.projector[n][i*NDIMS+j])*assembled[j];
            magnitude[n][i] = value;
        }
    }
    return pt_residual_rms(var, constraints, magnitude);
}

bool is_finite_candidate(const Variables& var)
{
    const int ee = mpi_element_end(var);
    int bad = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(ee) reduction(|:bad)
#endif
    #pragma acc parallel loop gang vector firstprivate(ee) reduction(|:bad)
    for (int e=0; e<ee; ++e) {
        for (int d=0; d<NSTR; ++d)
            bad |= !std::isfinite((*var.stress)[e][d]) || !std::isfinite((*var.strain)[e][d]);
        bad |= !std::isfinite((*var.stressyy)[e]) || !std::isfinite((*var.plstrain)[e]) ||
               !std::isfinite((*var.delta_plstrain)[e]) || !std::isfinite((*var.viscosity)[e]) ||
               !std::isfinite((*var.dpressure)[e]) ||
               !std::isfinite((*var.state_variable)[e]) || !std::isfinite((*var.dyn_fric_coeff)[e]);
        if (var.shear_heating_rate) bad |= !std::isfinite((*var.shear_heating_rate)[e]);
        if (var.plastic_volume_strain_increment) bad |= !std::isfinite((*var.plastic_volume_strain_increment)[e]);
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->maximum(&bad, 1);
#endif
    return !bad;
}

double evaluate_mechanical_trial(const Param& param, Variables& var,
                                 PTWorkspace& w, bool initial_equilibrium,
                                 double displacement_dt, array_t* magnitude = nullptr)
{
    mpi_sync(var, *var.vel, MpiEntity::Node);
    w.start.restore(var);
    update_strain_rate(var, *var.strain_rate);
    compute_dvoldt(var, *var.ntmp, *var.etmp);
    mpi_sync(var, *var.ntmp, MpiEntity::Node);
    compute_edvoldt(var, *var.ntmp, *var.edvoldt);
    update_stress(param, var, *var.stress, *var.stressyy, *var.dpressure,
                  *var.viscosity, *var.strain, *var.plstrain, *var.delta_plstrain,
                  *var.strain_rate, *var.ppressure, *var.pending_pressure_drop, *var.vel,
                  *var.dyn_fric_coeff, *var.state_variable, true, initial_equilibrium);
    if (w.water) w.water->project_trial(param,var);
    if (param.control.is_using_mixed_stress)
        NMD_stress(var, *var.stress, *var.ntmp, *var.etmp,
                   param.mat.is_plane_strain ? var.stressyy : nullptr);
    #pragma acc wait
    update_force(param, var, *var.force, *var.force_residual, *var.tmp_result,
                 &w.undamped, displacement_dt, false, magnitude);
    project_free_vectors(var, w.constraints, w.undamped);
    return pt_residual_rms(var, w.constraints, w.undamped);
}

const char* pt_status_name(PTStatus status)
{
    switch (status) {
    case PTStatus::converged: return "converged";
    case PTStatus::max_iterations: return "max_iterations";
    case PTStatus::nonfinite: return "nonfinite";
    }
    return "unknown";
}

PTResult solve_pt(const Param& param, Variables& var, bool initial, HydraulicStep *water=nullptr)
{
    const int nn = mpi_node_end(var), ee = mpi_element_end(var);
    #pragma acc wait
    // Heap ownership also keeps the workspace's nested arrays available to the
    // managed-memory accelerator path. No snapshot survives mesh motion/remesh.
    const bool adaptive = param.control.PT_option == 1;
    std::unique_ptr<PTWorkspace> owner(new PTWorkspace(var.nelem, var.nnode, adaptive));
    PTWorkspace& w = *owner;
    w.water = water;
    var.PT_force_residual_valid = false;
    w.start.capture(var);
    for (int n=0; n<nn; ++n)
        for (int d=0; d<NDIMS; ++d) w.old_velocity[n][d] = (*var.vel)[n][d];
    build_velocity_constraints(param, var, w.constraints, initial);
    if (initial)
        for (int n=0; n<nn; ++n)
            for (int d=0; d<NDIMS; ++d) (*var.vel)[n][d] = 0;

    // Physical transport uses this same dt once after convergence. Initial
    // equilibrium and deliberately fixed-grid runs retain reference loads.
    const double displacement_dt = !initial && param.control.has_moving_mesh ? var.dt : 0;
    const bool running_scale = !initial && param.control.PT_use_running_scale;
    double trial_reference = running_scale ? var.PT_initial_residual_max : 0;
    double roundoff_floor = 0;
    PTResult result;
    double best = std::numeric_limits<double>::infinity();
    int last_improvement = 0;
    bool stagnation_reported = false;
    double lowest_mode = 1;
    for (int iteration=0; iteration<param.control.PT_max_iter; ++iteration) {
        project_free_vectors(var, w.constraints, *var.vel, true);
        apply_platen_velocity(param, var, *var.vel);
        result.iterations = iteration+1;
        ++result.evaluations;
        result.residual = evaluate_mechanical_trial(param, var, w, initial, displacement_dt,
                                                    iteration == 0 ? &w.magnitude : nullptr);
        var.l2_residual = result.residual;
        if (iteration == 0) {
            result.initial_residual = result.residual;
            result.warm_initial_residual = result.residual;
            // Neither criterion can ask for a residual below the rounding of
            // the assembled forces: a step that starts or ends near
            // equilibrium would otherwise never converge.
            roundoff_floor = 1000*std::numeric_limits<double>::epsilon()*
                absolute_force_rms(var, w.constraints, w.magnitude);
            result.threshold = std::max(param.control.PT_absolute_tolerance +
                param.control.PT_relative_tolerance*result.warm_initial_residual, roundoff_floor);
            if (running_scale) {
                if (!var.PT_skip_scale_update)
                    trial_reference = std::max(trial_reference, result.warm_initial_residual);
                result.threshold = std::max(1e-6*trial_reference, roundoff_floor);
            }
        }
        if (!std::isfinite(result.residual) || !std::isfinite(roundoff_floor) || !is_finite_candidate(var)) {
            result.status = PTStatus::nonfinite;
            break;
        }
        if (iteration == 0 && !initial && result.residual > result.threshold) {
            // The previous rate can replay a completed load increment. Compare
            // it with zero free motion using the full physical-dt constitutive
            // trial: viscous relaxation, pressure and aging must still occur.
            int free_motion = 0;
#ifndef ACC
            #pragma omp parallel for default(none) shared(var, w) firstprivate(nn, ee) reduction(|:free_motion)
#endif
            #pragma acc parallel loop gang vector firstprivate(nn, ee) reduction(|:free_motion)
            for (long long k=0; k<static_cast<long long>(nn)*NDIMS; ++k) {
                const int n = k/NDIMS, d = k%NDIMS;
                free_motion |= (*var.vel)[n][d] != w.constraints.prescribed[n][d];
            }
#ifdef USEMPI
            if (var.mpi && var.mpi->in_kernel()) var.mpi->maximum(&free_motion, 1);
#endif
            if (free_motion) {
                const double warm_residual = result.residual;
#ifndef ACC
                #pragma omp parallel for default(none) shared(var, w) firstprivate(nn, ee)
#endif
                #pragma acc parallel loop gang vector firstprivate(nn, ee) async
                for (int n=0; n<nn; ++n)
                    for (int d=0; d<NDIMS; ++d)
                        (*var.vel)[n][d] = w.constraints.prescribed[n][d];
                ++result.evaluations;
                const double stationary_residual =
                    evaluate_mechanical_trial(param, var, w, false, displacement_dt);
                if (std::isfinite(stationary_residual) && is_finite_candidate(var) &&
                    stationary_residual < warm_residual) {
                    result.residual = stationary_residual;
                } else {
#ifndef ACC
                    #pragma omp parallel for default(none) shared(var, w) firstprivate(nn, ee)
#endif
                    #pragma acc parallel loop gang vector firstprivate(nn, ee) async
                    for (int n=0; n<nn; ++n)
                        for (int d=0; d<NDIMS; ++d)
                            (*var.vel)[n][d] = w.old_velocity[n][d];
                    project_free_vectors(var, w.constraints, *var.vel, true);
                    apply_platen_velocity(param, var, *var.vel);
                    ++result.evaluations;
                    result.residual = evaluate_mechanical_trial(param, var, w, false, displacement_dt);
                    if (!std::isfinite(result.residual) || !is_finite_candidate(var)) {
                        result.initial_residual = result.residual;
                        result.status = PTStatus::nonfinite;
                        break;
                    }
                }
                var.l2_residual = result.residual;
            }
        }
        if (iteration == 0) result.initial_residual = result.residual;
        if (result.residual <= result.threshold) {
            result.status = PTStatus::converged;
            if (running_scale) {
                var.PT_initial_residual_max = trial_reference;
                var.PT_skip_scale_update = false;
            }
            // The accepted stress is the constitutive/NMD candidate, never the
            // solver's lagged stress. No second constitutive update follows.
            for (int n=0; n<nn; ++n)
                for (int d=0; d<NDIMS; ++d) (*var.force_residual)[n][d] = w.undamped[n][d];
            var.PT_force_residual_valid = true;
            // var.force holds the accepted state's force, damped once per solve.
            apply_damping(param, var, *var.force);
            apply_platen_force(param, var, *var.force);
            #pragma acc wait
            if (initial) {
                for (int n=0; n<nn; ++n)
                    for (int d=0; d<NDIMS; ++d) (*var.vel)[n][d] = w.old_velocity[n][d];
                // The correction velocity is numerical. Initial output and
                // physical transport must see rates from the restored velocity.
                mpi_sync(var, *var.vel, MpiEntity::Node);
                update_strain_rate(var, *var.strain_rate);
                compute_dvoldt(var, *var.ntmp, *var.etmp);
                mpi_sync(var, *var.ntmp, MpiEntity::Node);
                compute_edvoldt(var, *var.ntmp, *var.edvoldt);
                #pragma acc wait
            }
            // Trial evaluation synchronized the accepted velocity; initial
            // equilibrium resynchronized it above after restoring old rates.
            return result;
        }
        if (result.residual < best*(1-1e-12)) {
            best = result.residual;
            last_improvement = iteration;
        } else if (!stagnation_reported && param.control.PT_stagnation_window > 0 &&
                   iteration-last_improvement >= param.control.PT_stagnation_window) {
#ifdef USEMPI
            if (!var.mpi || var.mpi->is_root())
#endif
            std::fprintf(stderr, "Warning: PT step=%d has not improved its best residual for %d iterations; "
                         "continuing (residual=%.17g, best=%.17g, threshold=%.17g).\n",
                         var.steps, param.control.PT_stagnation_window, result.residual, best, result.threshold);
            stagnation_reported = true;
        }
        if (iteration+1 == param.control.PT_max_iter) break;
        // Geometry, physical dt and elastic moduli are fixed during this solve.
        // Only a viscous rheology adds candidate-dependent viscosity to factors.
        if (iteration == 0 || (param.mat.rheol_type & MatProps::rh_viscous)) {
            if (iteration == 0 && !adaptive)
                for (int e=0; e<ee; ++e)
                    for (int d=0; d<NSTR; ++d) w.lagged_stress[e][d] = (*var.stress)[e][d];
            compute_pt_factors(param, var, w.stress_fraction, w.mobility,
                               w.height, w.effective_viscosity);
            if (adaptive)
                compute_pt_mass(var, w.effective_viscosity, w.mass_rows, w.mass);
        }
        if (adaptive) {
            update_adaptive_dr(var, w, iteration, lowest_mode);
            continue;
        }
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, w) firstprivate(nn, ee)
#endif
        #pragma acc parallel loop gang vector firstprivate(nn, ee) async
        for (int e=0; e<ee; ++e)
            for (int d=0; d<NSTR; ++d) {
                w.lagged_stress[e][d] += w.stress_fraction[e]*((*var.stress)[e][d]-w.lagged_stress[e][d]);
                (*var.stress)[e][d] = w.lagged_stress[e][d];
            }
        // update_force assembles the physical loads on the lagged solver stress;
        // artificial damping is excluded from the update.
        update_force(param, var, *var.force, *var.force_residual, *var.tmp_result, &w.undamped, displacement_dt, false);
        project_free_vectors(var, w.constraints, w.undamped);
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, w) firstprivate(nn, ee)
#endif
        #pragma acc parallel loop gang vector firstprivate(nn, ee) async
        for (int n=0; n<nn; ++n)
            for (int d=0; d<NDIMS; ++d)
                (*var.vel)[n][d] += w.mobility[n]*w.undamped[n][d];
        #pragma acc wait
    }
    // Failed candidates cannot become physical history. The caller stops before
    // transport, mesh motion, output or a new physical time step can consume them.
    w.start.restore(var);
    for (int n=0; n<nn; ++n)
        for (int d=0; d<NDIMS; ++d) (*var.vel)[n][d] = w.old_velocity[n][d];
    mpi_sync(var, *var.vel, MpiEntity::Node);
    update_strain_rate(var, *var.strain_rate);
    compute_dvoldt(var, *var.ntmp, *var.etmp);
    mpi_sync(var, *var.ntmp, MpiEntity::Node);
    compute_edvoldt(var, *var.ntmp, *var.edvoldt);
    update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
    return result;
}

} // anonymous namespace


PTResult run_physical_step_pt(const Param& param, Variables& var, HydraulicStep *water)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PhysicalPT, var, var.slip_step_increment))
        return var.mpi->pt_result();
#endif
    return solve_pt(param, var, false, water);
}

PTResult run_initial_equilibrium_pt(const Param& param, Variables& var)
{
    // Instantaneous limit: no viscous relaxation and no RSF aging. Plastic
    // correction remains part of the skeleton's initial equilibrium state.
    // Checked before the dispatch, so that only rank zero reports it.
    if (!(param.mat.rheol_type & MatProps::rh_elastic))
        die(EXIT_CONFIG_VALUE, "Initial instantaneous PT equilibrium requires an elastic skeleton; use a physical-time process for pure viscous material.");
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::InitialPT, var)) return var.mpi->pt_result();
#endif
    std::unique_ptr<Param> initial_owner(new Param(param));
    Param& initial = *initial_owner;
    // Keep the physical load definition: the hydraulic option also controls
    // sidewall support pressure. This solve never advances fluid transport;
    // update_stress uses initial_equilibrium to leave pending pressure alone.
    initial.mat.rheol_type &= ~MatProps::rh_viscous;
    if (initial.mat.rheol_type & MatProps::rh_rsf) {
        update_strain_rate(var, *var.strain_rate);
        #pragma acc wait
        refresh_rsf_friction(initial, var, *var.dyn_fric_coeff, *var.state_variable);
        #pragma acc wait
    }
    return solve_pt(initial, var, true);
}


void require_pt_convergence(const Param& param, const Variables& var, const PTResult& result)
{
    // Keep failures visible even between ordinary progress reports.
    if (result.status != PTStatus::converged || var.steps == 0 ||
        (var.steps >= var.info_display_next_step &&
         var.steps % param.mesh.quality_check_step_interval == 0))
        std::fprintf(result.status == PTStatus::converged ? stdout : stderr,
                     "PT step=%d status=%s iterations=%d residual=%.17g initial=%.17g threshold=%.17g "
                     "warm_initial=%.17g evaluations=%d stage=before_physical_updates\n",
                     var.steps, pt_status_name(result.status), result.iterations,
                     result.residual, result.initial_residual, result.threshold,
                     result.warm_initial_residual, result.evaluations);
    if (result.status != PTStatus::converged) {
        die(result.status == PTStatus::nonfinite ? EXIT_RUNTIME_NAN : EXIT_RUNTIME_NONCONVERGENCE,
            "PT mechanical equilibrium failed; physical-start mechanical history restored.");
    }
}
