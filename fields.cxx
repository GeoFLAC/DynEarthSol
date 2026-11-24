#include <iostream>

#include "constants.hpp"
#include "parameters.hpp"
#include "bc.hpp"
#include "matprops.hpp"
#include "fields.hpp"
#include "mpi_simulation.hpp"
#include "geometry.hpp"
#include "utils.hpp"

void allocate_variables(const Param &param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    var.volume = new double_vec(e);
    var.volume_n = new double_vec(n);

    var.mass = new double_vec(n);
    var.tmass = new double_vec(n);
    var.hmass = new double_vec(n);
    var.ymass = new double_vec(n);
    var.edvoldt = new double_vec(e);

    var.old_mean_stress = new double_vec(e, 0);

    {
        // these fields are reallocated during remeshing interpolation
        var.stress = new tensor_t(e, 0);
        var.stressyy = new double_vec(e, 0);
        var.volume_old = new double_vec(e); // for dv remeshing interpolation
        var.temperature = new double_vec(n);
        var.ppressure = new double_vec(n);
        var.dppressure = new double_vec(n);
        var.coord0 = new array_t(n);
        var.plstrain = new double_vec(e);
        var.delta_plstrain = new double_vec(e);
        var.plstrain_remesh = new double_vec(e);
        var.vel = new array_t(n, 0);
        var.strain = new tensor_t(e, 0);
        // var.stress_old = new tensor_t(e, 0);
        var.radiogenic_source = new double_vec(e, 0);
        var.dyn_fric_coeff = new double_vec(e);
        var.state_variable = new double_vec(e);

//         // these fields are from Denis' code
//         var.MAX_shear = new double_vec(e);
//         var.MAX_shear_0 = new double_vec(e);
//         var.CL = new double_vec(e);
//         var.dl_min = new double_vec(e);
//         var.maxv = new double_vec(e);
//         var.strain_energy = new double_vec(e);
//         var.kinetic_energy = new double_vec(e);
// #ifdef RS
//         var.state1 = new double_vec(e);
//         var.slip_velocity = new double_vec(e);
//         var.friction_coefficient = new double_vec(e);
//         var.RS_shear = new double_vec(e);
//         var.Failure_mode = new double_vec(e);
// #endif
    }

    var.ntmp = new double_vec(n);
    var.dpressure = new double_vec(e, 0);

    var.viscosity = new double_vec(e,param.mat.visc_max);

    var.force = new array_t(n, 0);
    var.force_residual = new array_t(n, 0);
    if (param.control.has_PT) var.PT_force_residual_valid = false;

    var.strain_rate = new tensor_t(e, 0);

    var.mat = new MatProps(param, var);

    var.tmp_result = new elem_cache(e);
    var.etmp = new double_vec(e);
    var.etmp_int = new int_vec(e);
}


void reallocate_tmp(const Param& param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    delete var.ntmp;
    var.ntmp = new double_vec(n);

    delete var.tmp_result;
    var.tmp_result = new elem_cache(e);
    delete var.etmp;
    var.etmp = new double_vec(e);
    delete var.etmp_int;
    var.etmp_int = new int_vec(e);
}


void reallocate_variables(const Param& param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    delete var.volume;
    delete var.volume_n;
    var.volume = new double_vec(e);
    var.volume_n = new double_vec(n);

    delete var.mass;
    delete var.tmass;
    var.mass = new double_vec(n);
    var.tmass = new double_vec(n);

    delete var.hmass;
    var.hmass = new double_vec(n);
    delete var.ymass;
    var.ymass = new double_vec(n);
  
    delete var.edvoldt;
    var.edvoldt = new double_vec(e);


    delete var.dpressure;
    var.dpressure = new double_vec(e, 0);
    delete var.viscosity;
    var.viscosity = new double_vec(e,param.mat.visc_max);
    delete var.force;
    var.force = new array_t(n, 0);

    delete var.force_residual;
    var.force_residual = new array_t(n, 0);
    if (param.control.has_PT) var.PT_force_residual_valid = false;

    delete var.strain_rate;
    var.strain_rate = new tensor_t(e, 0);

    // var.stress and var.stressyy are NOT reallocated here: the NN interpolation
    // already swapped in remapped copies sized to the new mesh, which
    // spr_node_to_elem reads before overwriting with the SPR average.

    if (param.control.has_hydraulic_diffusion) {
        delete var.old_mean_stress;
        var.old_mean_stress = new double_vec(var.nelem);
    }

    // Must run AFTER remap_markers(), which deletes and recreates *var.elemmarkers:
    // MatProps binds it by REFERENCE and its constructor seeds the property-mean cache.
    // Called earlier the cache is built from empty counts -- wrong means, not a crash.
    // It also binds strain_rate, recreated above. remesh() freed it (null) when the old
    // mesh was moved out.
    delete var.mat;
    var.mat = new MatProps(param, var);

}


void update_temperature(const Param &param, const Variables &var,
                        double_vec &temperature, elem_cache &tmp_result)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Temperature, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif
#ifndef ACC
    #pragma omp parallel default(none) shared(param,var,temperature,tmp_result) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
        for (int e=mpi_eb; e<mpi_ee;e++) {
            // diffusion matrix

            ConstConnAccessor conn = (*var.connectivity)[e];
            ElemCacheAccessor tr = tmp_result[e];
            double kv = var.mat->k(e) *  (*var.volume)[e]; // thermal conductivity * volume
            double rh = (*var.radiogenic_source)[e] * (*var.volume)[e] * var.mat->rho(e) / NODES_PER_ELEM;
#ifdef THREED
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);
#endif
            for (int i=0; i<NODES_PER_ELEM; ++i) {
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
                tr[i] = diffusion * kv - rh;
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
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(rows)
            for(int row=0;row<rows.count;++row) {
                const int n=rows.ids?rows.ids[row]:row;
                if ((*var.bcflag)[n] & BOUNDZ1)
                    temperature[n] = param.bc.surface_temperature;
                else if (param.bc.has_bottom_temperature && ((*var.bcflag)[n] & BOUNDZ0))
                    temperature[n] = param.bc.mantle_temperature;
                else {
                    double tdot = 0;

                    // Same element order, so bit-identical; saves ~100 probes/node in 3D.
                    const int npatch = var.support.size(n);
                    const int* patch = var.support.patch(n);
                    const int* lpatch = var.support.local(n);
                    for (int k=0; k<npatch; ++k)
                        tdot += tmp_result[patch[k]][lpatch[k]];
                    // Combining temperature update and bc in the same loop for efficiency,
                    // since only the top boundary (and the bottom, if bc.has_bottom_temperature)
                    // has Dirichlet bc, and all the other boundaries have no heat flux bc.
                    temperature[n] -= var.dt * tdot / (*var.tmass)[n];
                }
            }
        }
    }

    // Combining temperature update and bc in the same loop for efficiency,
    // since only the top boundary has Dirichlet bc, and all the other boundaries
    // have no heat flux bc.
//    #pragma omp parallel for default(none) shared(var, param, tdot, temperature)
//    for (int n=0; n<var.nnode; ++n) {
//        if ((*var.bcflag)[n] & BOUNDZ1)
//            temperature[n] = param.bc.surface_temperature;
//        else
//            temperature[n] -= tdot[n] * var.dt / (*var.tmass)[n];
//    }
#ifdef NPROF
    nvtxRangePop();
#endif
}

// Function to check if a node is a boundary node
inline bool is_boundary_node_for_pp(const int n, const Variables &var) {
    int boundary_types[6] = {BOUNDX0, BOUNDX1, BOUNDY0, BOUNDY1, BOUNDZ0, BOUNDZ1};
    for (int i = 0; i < 6; ++i) {
        if (((*var.bcflag)[n] & boundary_types[i]) && (var.hbc_types[i] == 1)) {
            return true;
        }
    }
    return false;
}


void update_pore_pressure(const Param &param, const Variables &var,
                          double_vec &ppressure, double_vec &dppressure, double_vec &tdot, elem_cache &tmp_result, tensor_t& stress, double_vec& old_mean_stress)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PorePressure, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif

    // Initialize diff_max_local for reduction
    double diff_max_local = 1.0e-38;

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ppressure, tmp_result, stress, old_mean_stress, param) \
        reduction(max:diff_max_local) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(max:diff_max_local) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; e++) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ElemCacheAccessor tr = tmp_result[e];
        double current_mean_stress = trace(stress[e])/NDIMS;
        double mean_stress_change = current_mean_stress - old_mean_stress[e];

        // Retrieve hydraulic properties for the element
        double perm_e = var.mat->perm(e);                // Intrinsic permeability 
        double mu_e = var.mat->mu_fluid(e);              // Fluid dynamic viscosity
        double alpha_b = var.mat->alpha_biot(e);         // Biot coefficient
        double rho_f = var.mat->rho_fluid(e);            // Fluid density
        double phi_e = var.mat->phi(e);        // Element porosity
        double comp_fluid = var.mat->beta_fluid(e);        // fluid comporessibility
        double bulkm = var.mat->bulkm(e);
        double shearm = var.mat->shearm(e);
        double matrix_comp = 1.0 / (bulkm +4.0*shearm/3.0);

        double bulk_comp = 1.0/(*var.mat).bulkm(e); // lambda + 2G/3
        if(NDIMS == 2) bulk_comp = 1.0/((*var.mat).bulkm(e) + (*var.mat).shearm(e)/3.0); // lambda + G 

        rho_f = 1000.0; 
        double gamma_w = rho_f * param.control.gravity; // specific weight
        
        // Pressure-form Darcy mobility remains well-defined when gravity is zero.
        // This is algebraically equivalent to the former head-form expression:
        //   (k * gamma_w / mu) * grad(p / gamma_w + z).
        const double mobility = perm_e / mu_e;
        const double kv_pressure = mobility * (*var.volume)[e];
        const double kv_gravity = mobility * gamma_w * (*var.volume)[e];

        // Compute element diffusivity and update max using reduction
        const double diff_e = mobility / (phi_e * comp_fluid + alpha_b * matrix_comp);
        diff_max_local = std::max(diff_max_local, diff_e);

        // volume term (poroelastic effect)
        double pe = alpha_b * mean_stress_change * bulk_comp * (*var.volume)[e] / NODES_PER_ELEM  / var.dt;
#ifdef THREED
        double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
        double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdz);
#endif

        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            double pressure_diffusion = 0.0;
            double gravity_drive = 0.0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
#ifdef THREED
                const double grad_dot = shpdx[i] * shpdx[j] +
                                        shpdy[i] * shpdy[j] +
                                        shpdz[i] * shpdz[j];
#else
                const double grad_dot = shpdx[i] * shpdx[j] +
                                        shpdz[i] * shpdz[j];
#endif
                pressure_diffusion += grad_dot * ppressure[conn[j]];
                gravity_drive += grad_dot * (*var.coord)[conn[j]][NDIMS-1];
            }

            // Add diffusion, compressibility, poroelastic effects, and source term
            tr[i] = kv_pressure * pressure_diffusion + kv_gravity * gravity_drive + pe;
        }
    }

    mpi_sync(var, tmp_result, MpiEntity::Element, NODES_PER_ELEM);

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, tdot, ppressure, dppressure, tmp_result) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int n=mpi_nb; n<mpi_ne; n++) {
        tdot[n] = 0.0;
        {
            const int npatch = var.support.size(n);
            const int* patch = var.support.patch(n);
            const int* lpatch = var.support.local(n);
            for (int k = 0; k < npatch; ++k)
                tdot[n] += tmp_result[patch[k]][lpatch[k]];
        }

        // Update pore pressure for non-boundary nodes
        if (!is_boundary_node_for_pp(n, var)) {
            // Ensure mass is non-zero before division
            if ((*var.hmass)[n] > 0.0) {
                ppressure[n] -= tdot[n] * var.dt / (*var.hmass)[n]; // Update pore pressure
                dppressure[n] = tdot[n] * var.dt / (*var.hmass)[n]; // Update pressure change
            }
        }

        // if ((*var.bcflag)[n] & BOUNDZ1) {
        //     ppressure[n] = 0.0; 
        //     dppressure[n] = 0.0;
        // }
            
    }

    #pragma acc wait
    // Update global hydro_diff_max after the loop
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) diff_max_local = var.mpi->maximum(diff_max_local);
#endif
    var.mat->hydro_diff_max = diff_max_local;
#ifdef NPROF
    nvtxRangePop();
#endif
}

void update_strain_rate(const Variables& var, tensor_t& strain_rate)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::StrainRate, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, strain_rate) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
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
        
        ConstArrayIndirectAccessor v = var.vel->view_const((*var.connectivity)[e]);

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
#ifdef NPROF
    nvtxRangePop();
#endif
}


void apply_damping(const Param& param, const Variables& var, array_t& force)
{
#ifdef NPROF_DETAIL
    nvtxRangePush(__FUNCTION__);
#endif
    // flatten 2d arrays to simplify indexing
    const double small_vel = 1e-13;

    switch (param.control.damping_option) {
    case 0:
        // no damping, stress field can become very noisy
        break;
    case 1:
        // damping when force and velocity are parallel
        // acclerating when force and velocity are anti-parallel
#ifndef ACC
#ifdef GPP1X
        #pragma omp parallel for default(none) \
            shared(var, param, force, small_vel)
#else
        #pragma omp parallel for default(none) \
            shared(var, param, force)  firstprivate(small_vel)
#endif
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++)
                if (std::fabs((*var.vel)[i][j]) > small_vel) {
                    force[i][j] -= param.control.damping_factor * std::copysign(force[i][j], (*var.vel)[i][j]);
                }
        }
        break;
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
#ifdef NPROF_DETAIL
    nvtxRangePop();
#endif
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

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif

#ifndef ACC
    #pragma omp parallel default(none) shared(var,param,force,force_residual,tmp_result,node_force_magnitude) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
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

            double buoy = 0;
            if (param.control.gravity != 0) {
                // Calculate buoyancy based on the gravity and element properties
                // buoy = var.mat->rho(e) * param.control.gravity / NODES_PER_ELEM;
                buoy = (var.mat->rho(e) * (1 - var.mat->phi(e)) + 1000.0 * var.mat->phi(e)) * param.control.gravity / NODES_PER_ELEM;
            }
            // The body force points against up. In a box up is +z and buoy goes to the last
            // row alone, as the expressions below have always had it; with geometry_option 1
            // up is radial at the element centroid (the one quadrature point).
            double buoy_up[NDIMS] = {};
            buoy_up[NDIMS-1] = buoy;
            if (param.mesh.geometry_option != 0 && buoy != 0) {
                ConstArrayIndirectAccessor x = var.coord->view_const((*var.connectivity)[e]);
                double c[NDIMS] = {}, up[NDIMS];
                for (int i=0; i<NODES_PER_ELEM; ++i)
                    for (int d=0; d<NDIMS; ++d) c[d] += x[i][d] / NODES_PER_ELEM;
                up_direction(param, c, up);
                for (int d=0; d<NDIMS; ++d) buoy_up[d] = buoy * up[d];
            }

            for (int i=0; i<NODES_PER_ELEM; ++i) {
#ifdef THREED
                tr[i] = (s[0]*shpdx[i] + s[3]*shpdy[i] + s[4]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM] = (s[3]*shpdx[i] + s[1]*shpdy[i] + s[5]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM*2] = (s[4]*shpdx[i] + s[5]*shpdy[i] + s[2]*shpdz[i] + buoy_up[2]) * vol;
#else
                tr[i] = (s[0]*shpdx[i] + s[2]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM] = (s[2]*shpdx[i] + s[1]*shpdz[i] + buoy_up[1]) * vol;
#endif
                // Horizontal rows: only geometry_option 1 has a nonzero component there, and
                // adding it here leaves the box arithmetic untouched.
                if (param.mesh.geometry_option != 0)
                    for (int d=0; d<NDIMS-1; ++d)
                        tr[i+NODES_PER_ELEM*d] += buoy_up[d] * vol;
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
    }

    #pragma acc wait

#ifdef NPROF
    nvtxRangePop();
#endif
}

double calculate_residual_force(const Variables& var, array_t& force_residual)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Residual, var, 0.0)) return var.mpi->result();
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif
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

#ifdef NPROF
    nvtxRangePop();
#endif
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

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i)
        for (int j=0;j<NDIMS;j++)
            vel[i][j] += var.dt * (*var.force)[i][j] / (*var.mass)[i];

#ifdef NPROF
    nvtxRangePop();
#endif
}

void update_coordinate(const Variables& var, array_t& coord)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Coordinate, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

#ifdef NPROF_DETAIL
    nvtxRangePush(__FUNCTION__);
#endif
    // double* x = var.coord->data();
    // const double* v = var.vel->data();

    // for gpu parallelization dt and bound need to be sent to 

#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i) {
        for (int j=0 ; j<NDIMS; ++j){
            (*var.coord)[i][j] += (*var.vel)[i][j] * var.dt;
        }
        
    }
#ifdef NPROF_DETAIL
    nvtxRangePop();
#endif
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


void rotate_stress(const Variables &var, tensor_t &stress, tensor_t &strain,
                   double dt)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Rotation, var, dt)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif
    // The spin rate tensor, W, and the Cauchy stress tensor, S, are
    //     [  0  w3  w4]     [s0 s3 s4]
    // W = [-w3   0  w5],  S=[s3 s1 s5].
    //     [-w4 -w5   0]     [s4 s5 s2]
    //
    // Stress (and strain) increment based on the Jaumann rate is
    // dt*(S*W-W*S). S*W-W*S is also symmetric.
    // So, following the indexing of stress tensor,
    // we get
    // sj[0] = dt * ( -2 * s3 * w3 - 2 * s4 * w4)
    // sj[1] = dt * (  2 * s3 * w3 - 2 * s5 * w5)
    // sj[2] = dt * (  2 * s4 * w4 + 2 * s5 * w5)
    // sj[3] = dt * ( s0 * w3 - s1 * w3 - s4 * w5 - s5 * w4)
    // sj[4] = dt * ( s0 * w4 - s2 * w4 + s3 * w5 - s5 * w3)
    // sj[5] = dt * ( s1 * w5 - s2 * w5 + s3 * w4 + s4 * w3)

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, stress, strain) \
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

            ConstArrayIndirectAccessor v = var.vel->view_const(conn);

            w3 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w3 += 0.5 * (v[i][0] * shpdy[i] - v[i][1] * shpdx[i]);

            w4 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w4 += 0.5 * (v[i][0] * shpdz[i] - v[i][NDIMS-1] * shpdx[i]);

            w5 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w5 += 0.5 * (v[i][1] * shpdz[i] - v[i][NDIMS-1] * shpdy[i]);
        }

        jaumann_rate_3d(stress[e], dt, w3, w4, w5);
        jaumann_rate_3d(strain[e], dt, w3, w4, w5);

#else

        double w2;
        {
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);

            ConstArrayIndirectAccessor v = var.vel->view_const(conn);

            w2 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w2 += 0.5 * (v[i][NDIMS-1] * shpdx[i] - v[i][0] * shpdz[i]);
        }

        jaumann_rate_2d(stress[e], dt, w2);
        jaumann_rate_2d(strain[e], dt, w2);

#endif
    }
#ifdef NPROF
    nvtxRangePop();
#endif
}
