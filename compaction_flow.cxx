#include <cmath>

#include "constants.hpp"
#include "parameters.hpp"
#include "matprops.hpp"
#include "utils.hpp"
#include "geometry.hpp"
#include "fields.hpp"
#include "compaction_flow.hpp"

#ifdef NPROF
#include <nvToolsExt.h>
#endif

// No-flux (impermeable) boundary condition for a nodal segregation field (Darcy velocity or the
// projected flux): zero the boundary-normal component at domain boundary nodes (axis-aligned
// faces). Without it the pore fluid is unconstrained at the free surface / side walls, so the
// lumped nodal projection blows up at corners (huge spurious v_d). No-flux keeps fluid from
// draining through or piling up at the domain boundary and is stable (unlike a hard pf pin, which
// caused a surface-corner velocity explosion).
//
// The TOP free surface (BOUNDZ1) is a one-way (drainage) valve instead of full no-flux: melt that
// reaches the surface may escape UPWARD (v_z >= 0; z increases upward in DES), but any DOWNWARD
// component is clamped to zero so the surface never draws fluid back into the domain. The side
// walls (BOUNDX*/BOUNDY*) and the base (BOUNDZ0) keep the strict no-flux (zero normal) condition.
void apply_darcy_noflux_bc(const Variables& var, array_t& vec_n)
{
    #pragma omp parallel for default(none) shared(var, vec_n)
    for (int n = 0; n < var.nnode; ++n) {
        const uint flag = (*var.bcflag)[n];
        if (!(flag & BOUND_ANY)) continue;
        ArrayAccessor v = vec_n[n];
        if (flag & (BOUNDX0 | BOUNDX1)) v[0] = 0.0;
#ifdef THREED
        if (flag & (BOUNDY0 | BOUNDY1)) v[1] = 0.0;
#endif
        if (flag & BOUNDZ0) v[NDIMS-1] = 0.0;
        // Top surface: upward (outflow) only — block any downward (inflow) Darcy component.
        if ((flag & BOUNDZ1) && v[NDIMS-1] < 0.0) v[NDIMS-1] = 0.0;
    }
}

CfDatum cf_datum_setup(const Param& param, const Variables& var)
{
    CfDatum d;
    d.rho_f_g = cf_rho_f(param) * param.control.gravity;
    return d;
}

// Dirichlet pore-pressure BC on the TOP-surface elements: hold them at the fluid reference column
// cf_pf_datum (unpinned, pf runs away from the stress-singularity-fed pf_target on the 1/S_f
// amplifier). The base and side walls stay unpinned: a hydrostatic pin against the evolved interior
// pf makes a spurious normal gradient and boundary flux, while the no-flux BC (q.n = 0) gives
// d(psi)/dn = 0, so the wall pf follows the interior (the prototype's q_bot = 0). Called at the
// end of evolve_pore_pressure and after remeshing (SPR rebuild).
void apply_pf_top_bc(const Param& param, const Variables& var, double_vec& fluid_pressure)
{
    CfDatum datum = cf_datum_setup(param, var);   // non-const: gcc 8 rejects const in shared()
    #pragma omp parallel for default(none) shared(var, fluid_pressure, datum)
    for (int ti = 0; ti < var.ntop_elems; ++ti) {
        const int e = (*var.top_elems)[ti];
        ConstArrayIndirectAccessor d = var.coord->view_const((*var.connectivity)[e]);
        double zc = 0.0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            zc += d[i][NDIMS-1];
        fluid_pressure[e] = cf_pf_datum(datum, zc / NODES_PER_ELEM);
    }
}

// Buoyancy-driven Darcy segregation flux on the staggered grid.
//
// Per the 1-D prototype (TwoPhaseFlowModel.py:288):
//     q = -(k/eta_f) * (dP_f/dz + rho_f * g)            [z up; q == 0 at hydrostatic]
// Generalised to NDIMS via the head form psi = P_f + rho_f*g*z (rho_f constant), so
//     q = -(k/eta_f) * grad(psi),     k(phi) = perm0 * phi^n_perm.
//
// Staggered discretisation:
//   (1) form the flux potential psi = pf + rho_f g z ON ELEMENTS (so the hydrostatic background
//       psi == 0 exactly), then project psi -> nodal psi_n (lumped support average),
//   (2) per element, grad(psi) from the linear shape functions of psi_n -> element flux q_e.
// Building psi on elements BEFORE projection (rather than projecting pf and adding rho_f g z at
// nodes) keeps the steep hydrostatic gradient out of the lumped projection, so q == 0 to machine
// precision at the hydrostatic IC. Projecting pf directly leaves a spurious projection residual
// (worst at one-sided boundary patches) — the same centering issue fixed in the SPR pf path.
// The vertical component q_z is written to darcy_flux[e].
void compute_darcy_flux(const Param& param, const Variables& var,
                        const double_vec& fluid_pressure, const double_vec& porosity,
                        array_t& darcy_flux, array_t& darcy_vel)
{
    PROFILE_RANGE(__FUNCTION__);
    const double g      = param.control.gravity;
    const double perm0  = cf_perm0(param);
    const double n_perm = cf_n_perm(param);
    const double eta_f  = cf_eta_f(param);
    const double rho_f  = cf_rho_f(param);

    // (1a) flux potential on elements: psi_e = fluid_pressure + rho_f g z_centroid (hydrostatic -> 0).
    double_vec psi_e(var.nelem, 0.0);
    #pragma omp parallel for default(none) shared(var, fluid_pressure, psi_e, g, rho_f)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double zc = 0.0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            zc += (*var.coord)[conn[i]][NDIMS-1];
        zc /= NODES_PER_ELEM;
        psi_e[e] = fluid_pressure[e] + rho_f * g * zc;
    }

    // (1b) project psi to nodes (lumped average over the element support).
    double_vec psi_n(var.nnode, 0.0);
    #pragma omp parallel for default(none) shared(var, psi_e, psi_n)
    for (int n = 0; n < var.nnode; ++n) {
        double s = 0.0; int cnt = 0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            s += psi_e[sup[i]];
            ++cnt;
        }
        psi_n[n] = (cnt > 0) ? s / cnt : 0.0;
    }

    const double phi_c = 0.00; // Percolation threshold
    *var.etmp = porosity;

    #pragma omp parallel for default(none) \
        shared(var, psi_n, porosity, darcy_flux, perm0, n_perm, eta_f, phi_c)
    for (int ti = 0; ti < var.ntop_elems; ++ti) {
        const int e = (*var.top_elems)[ti];
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double vol = (*var.volume)[e];

        double phi = porosity[e];
        double nsum = 0.0; int ncnt = 0;
        // update_porosity holds top-row porosity at a low background value every step (the
        // free-drainage proxy: erupted melt isn't stored there). Using that raw reset value for k(phi)
        // chokes the membrane. But snapping straight to phi_max (tried first) creates a hard
        // permeability DISCONTINUITY against the un-reset subsurface row -- k ~ phi^n_perm turns a
        // 0.03->0.5 jump into a >1000x conductivity step at the boundary, which the gradient-based
        // Darcy flux amplifies into spiky/fingering artifacts (the "abnormal darcy flux" seen at the
        // top surface). Instead blend the top row with its actual node-connected neighbors below: this
        // tracks whatever porosity is really arriving from below (no artificial ceiling), so k stays
        // continuous with the subsurface and the membrane only opens as far as the real flux warrants.
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int nsup = var.support.size(conn[i]);
            const int* sup = var.support.patch(conn[i]);
            for (int k = 0; k < nsup; ++k) {
                if (sup[k] == e) continue;
                nsum += porosity[sup[k]];
                ++ncnt;
            }
        }
        if (ncnt > 0) {
            const double phi_nbr = nsum / ncnt;
            if (phi_nbr > phi) phi = phi_nbr;
        }
        (*var.etmp)[e] = phi;
    }

    // (2) element Darcy flux VECTOR q = -(k/eta_f) grad(psi). The full gradient is taken, so q
    // responds to both the lateral (q_x, q_y) and vertical (q_z) pore-pressure gradient + buoyancy.
    // The Darcy (segregation) velocity v_d = q / phi (prototype vel_d) is formed in the same loop.
    const double phi_eps = 1.0e-8;   // porosity floor for the q/phi division
    #pragma omp parallel for default(none) \
        shared(var, psi_n, porosity, darcy_flux, darcy_vel, perm0, n_perm, eta_f, phi_eps, phi_c)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double vol = (*var.volume)[e];
        const double phi = (*var.etmp)[e];

        double effective_phi = phi - phi_c;
        if (effective_phi < 0.0) effective_phi = 0.0;

        const double kmu = perm0 * std::pow(effective_phi, n_perm) / eta_f;

        ArrayAccessor q = darcy_flux[e];
#ifdef THREED
        double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
        double gPx = 0.0, gPy = 0.0, gPz = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double p = psi_n[conn[j]];
            gPx += shpdx[j] * p;
            gPy += shpdy[j] * p;
            gPz += shpdz[j] * p;
        }
        q[0] = -kmu * gPx;
        q[1] = -kmu * gPy;
        q[2] = -kmu * gPz;
#else
        double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdz);
        double gPx = 0.0, gPz = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double p = psi_n[conn[j]];
            gPx += shpdx[j] * p;
            gPz += shpdz[j] * p;
        }
        q[0] = -kmu * gPx;
        q[1] = -kmu * gPz;
#endif
        // Darcy (segregation) velocity v_d = q / phi (intrinsic pore-fluid velocity). Where phi
        // is ~0 the flux is ~0 too (k ~ phi^n), so the floored division gives v_d -> 0.
        ElemCacheAccessor vd = (*var.tmp_result)[e];
        const double phi_safe = (phi > phi_eps) ? phi : phi_eps;
        for (int d = 0; d < NDIMS; ++d)
            vd[d] = q[d] / phi_safe;
    }

    // (3) Project Darcy velocity AND porosity from elements to nodes (Volume-weighted average).
    // phi_n is the nodal porosity used by the solid/mixture velocity split (prototype phin).
    #pragma omp parallel for default(none) shared(var, darcy_vel, porosity)
    for (int n = 0; n < var.nnode; ++n) {
        double vd_sum[NDIMS] = {0.0};
        double phi_sum = 0.0;

        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            int elem = sup[i];
            ConstElemCacheAccessor vd_elem = (*var.tmp_result)[elem];
            for (int d = 0; d < NDIMS; ++d)
                vd_sum[d] += vd_elem[d] * (*var.volume)[elem];
            phi_sum += porosity[elem] * (*var.volume)[elem];
        }

        ArrayAccessor vd_node = darcy_vel[n];
        for (int d = 0; d < NDIMS; ++d)
            vd_node[d] = vd_sum[d] / (*var.volume_n)[n];
        (*var.phi_n)[n] = phi_sum / (*var.volume_n)[n];
    }

    // No-flux at domain boundaries: removes the unconstrained free-surface / side-wall flux that
    // otherwise blows up the nodal Darcy velocity at corners (and corrupts the derived v_s).
    apply_darcy_noflux_bc(var, darcy_vel);
}

void compute_compaction(const Param& param, const Variables& var,
                        const double_vec& porosity, const tensor_t& stress,
                        const double_vec& edvoldt,
                        double_vec& zeta, double_vec& compaction, double_vec& pf_target)
{
    PROFILE_RANGE(__FUNCTION__);
    const double r_zeta   = param.mat.compaction_viscosity_ratio;
    const double m_visc   = param.mat.compaction_viscosity_exponent;
    const double pc_ratio = param.control.compaction_pc_limit_ratio; // |P_c| limit as a multiple of |P_s|
    const double phi_eps  = 1.0e-8;   // porosity floor for phi^-m_visc
    const double dt       = var.dt;

    #pragma omp parallel for default(none) \
        shared(var, porosity, stress, edvoldt, zeta, compaction, pf_target, \
               r_zeta, m_visc, pc_ratio, phi_eps, dt)
    for (int e = 0; e < var.nelem; ++e) {
        double phi = porosity[e];
        const double phi_safe = (phi > phi_eps) ? phi : phi_eps;

        // compaction (bulk) viscosity zeta = r_zeta * eta * phi^-m_visc
        const double eta_e  = (*var.viscosity)[e];
        const double zeta_e = r_zeta * eta_e * std::pow(phi_safe, -m_visc);

        // solid pressure P_s = -trace(stress)/NDIMS (DES stress tension-positive => P_s compression-pos)
        const double P_s = -trace(stress[e]) / NDIMS;

        // Compaction pressure P_c, MAXWELL-relaxed toward -zeta*edvoldt with bulk modulus K
        // (relaxation time tau_b = zeta/K), so the per-step momentum response is ~K*dt (stable) while
        // the steady state is the viscous -zeta*div(v_s). Frozen P_c_old (start of step) is re-relaxed
        // each PT iteration with the current edvoldt (iterative coupling, like pf).
        const double K_b   = var.mat->bulkm(e);
        const double Pc_old = (*var.compaction)[e];
        double P_c = (Pc_old - K_b * dt * edvoldt[e]) / (1.0 + K_b * dt / zeta_e);

        // Compaction-pressure clamp: |P_c| <= pc_ratio * |P_s|. Physically the matrix cannot sustain a
        // compaction over-pressure larger than (a multiple of) the local solid pressure -- and the FREE
        // SURFACE is the critical case: there P_s -> 0, so without this clamp the stiff-K_b accumulation
        // P_c = Pc_old - K_b*dt*edvoldt is free to checkerboard up to +-GPa on the surface elements
        // (K_b=50e9 amplifies the volumetric-strain-rate hourglass mode). That garbage propagates into
        // pf_target = P_s - P_c and, once the porosity wave reaches the surface, detonates it. Clamping
        // P_c to the local |P_s| forces the surface compaction pressure to ~0, killing the instability.
        // (compaction_pc_limit_ratio was already a documented input but had never been applied here.)
        const double Pc_limit = pc_ratio * std::abs(P_s);
        if (P_c >  Pc_limit) P_c =  Pc_limit;
        if (P_c < -Pc_limit) P_c = -Pc_limit;

        zeta[e]       = zeta_e;
        compaction[e] = P_c;
        pf_target[e]  = P_s - P_c;
    }

    #pragma omp parallel for default(none) shared(var, compaction, pf_target)
    for (int ti = 0; ti < var.ntop_elems; ++ti) {
        const int e = (*var.top_elems)[ti];
        compaction[e] = 0.0;
        pf_target[e]  = 0.0;
    }
}


void evolve_pore_pressure(const Param& param, const Variables& var,
                          double_vec& fluid_pressure, tensor_t& stress, const array_t& darcy_flux,
                          const double_vec& porosity, const double_vec& zeta,
                          const double_vec& pf_target)
{
#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif
    const double beta_f  = cf_beta_f(param);
    const double beta_s  = param.mat.solid_compressibility;
    const double dt      = var.dt;
    const double tau_min = 1.0e-30;
    const double phi_min = param.mat.porosity_min;
    const double phi_max = param.mat.porosity_max;

    // (1) project the element Darcy flux q to nodes (volume-weighted), so its divergence can be
    // recovered from the linear shape functions (matches the darcy_vel projection above).
    array_t q_n(var.nnode, 0.0);
    #pragma omp parallel for default(none) shared(var, darcy_flux, q_n)
    for (int n = 0; n < var.nnode; ++n) {
        double qsum[NDIMS] = {0.0};
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            int elem = sup[i];
            ConstArrayAccessor qe = darcy_flux[elem];
            for (int d = 0; d < NDIMS; ++d)
                qsum[d] += qe[d] * (*var.volume)[elem];
        }
        ArrayAccessor qn = q_n[n];
        for (int d = 0; d < NDIMS; ++d)
            qn[d] = qsum[d] / (*var.volume_n)[n];
    }
    // No-flux at domain boundaries (q.n = 0): consistent with the Darcy-velocity BC, so the pore
    // fluid neither drains through nor accumulates at the surface / walls during the pf evolution.
    apply_darcy_noflux_bc(var, q_n);

    // (2) element divergence of q (Pass A): div(q) = grad . q from the linear shape functions, with
    // the porosity-bound flux limiter applied. Stored into var.divq so it can be NMD-smoothed below.
    #pragma omp parallel for default(none) \
        shared(var, q_n, porosity, phi_min, phi_max)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double vol = (*var.volume)[e];

#ifdef THREED
        double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
        double divq = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            ConstArrayAccessor qn = q_n[conn[j]];
            divq += shpdx[j]*qn[0] + shpdy[j]*qn[1] + shpdz[j]*qn[2];
        }
#else
        double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdz);
        double divq = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            ConstArrayAccessor qn = q_n[conn[j]];
            divq += shpdx[j]*qn[0] + shpdz[j]*qn[1];
        }
#endif
        double phi = porosity[e];
        if (phi < 0.0) phi = 0.0;
        if (phi > 1.0) phi = 1.0;

        // Porosity-bound flux limiter (prototype TwoPhaseFlowModel.py:300-305). Since
        // dphi/dt = (1-phi)*div(v_s) = -(1-phi)*div(q), a cell already at a porosity bound must not
        // be driven further out of [phi_min, phi_max]: a SATURATED cell (phi>=phi_max) admits only
        // div(q)>=0 (melt may leave, not pile up) and a DEPLETED cell (phi<=phi_min) only div(q)<=0.
        if (phi >= phi_max && divq < 0.0) divq = 0.0;
        if (phi <= phi_min && divq > 0.0) divq = 0.0;

        (*var.divq)[e] = divq;
    }

    // (2b) NMD-smooth div(q) (element->node->element average, like compute_edvoldt). div(q) is the
    // volumetric SOURCE for BOTH the pf diffusion term -div(q)/S_f below (1/S_f ~ 1e14 amplifier) and
    // the solid eigenstrain dv_fluid = -div(q)*dt in update_stress. Computed as a raw element gradient
    // it carries the volumetric-strain checkerboard (hourglass) that the solver smooths out of the
    // solid response (edvoldt is already NMD-averaged); leaving div(q) un-smoothed re-injects that
    // mode and, once the porosity wave reaches the free surface (P_s->0, no confinement), detonates the
    // surface effective stress. Smoothing only removes high-wavenumber content, so it cannot violate
    // the dt_cf diffusion CFL. It does NOT touch porosity (porosity), only the divergence source.
    smooth_elem_field(var, *var.divq, *var.ntmp, *var.etmp);

    // Top surface: the top-row solid must NOT receive the melt-migration eigenstrain dv_fluid =
    // -div(q)*dt (rheology.cxx). A nonzero div(q) at the free top expands the solid (positive
    // volumetric eigenstrain) with no confining stress to resist it, so the surface row inflates step
    // after step and detonates the surface stress. The previous fix simply zeroed div(q) on the top
    // row, but that DESTROYS melt: with the no-flux Darcy BC div(q) integrates to ~0 over the domain
    // (a pure redistribution of solid volume change), so dropping the top elements' melt-accumulating
    // share breaks sum(div(q)*vol)=0 and leaks a spurious net volume source -- the dominant melt-
    // conservation sink. Instead REDISTRIBUTE the removed divergence over the interior elements
    // (volume-weighted), preserving sum(div(q)*vol) exactly: the surface melt is pushed back into the
    // column rather than vanishing, conserving melt while keeping the quiet (zero-eigenstrain) top.
    double_vec is_top(var.nelem, 0.0);
    #pragma omp parallel for default(none) shared(var, is_top)
    for (int i = 0; i < var.ntop_elems; ++i)
        is_top[(*var.top_elems)[i]] = 1.0;

    double divq_removed = 0.0, vol_top = 0.0, vol_all = 0.0;
    #pragma omp parallel for default(none) shared(var, is_top) \
        reduction(+:divq_removed, vol_top, vol_all)
    for (int e = 0; e < var.nelem; ++e) {
        const double vol = (*var.volume)[e];
        vol_all += vol;
        if (is_top[e] > 0.0) {
            divq_removed += (*var.divq)[e] * vol;
            vol_top += vol;
            (*var.divq)[e] = 0.0;
        }
    }
    const double vol_int  = vol_all - vol_top;
    const double divq_corr = (vol_int > 0.0) ? divq_removed / vol_int : 0.0;
    #pragma omp parallel for default(none) shared(var, is_top, divq_corr)
    for (int e = 0; e < var.nelem; ++e)
        if (is_top[e] == 0.0) (*var.divq)[e] += divq_corr;

    // (2c) forward-Euler pore-pressure update (Pass B) using the smoothed div(q):
    //   dP_f/dt = -div(q)/S_f + (Pf_target - P_f)/tau
    #pragma omp parallel for default(none) \
        shared(var, fluid_pressure, stress, porosity, zeta, pf_target, \
               beta_f, beta_s, dt, tau_min)
    for (int e = 0; e < var.nelem; ++e) {
        double phi = porosity[e];
        if (phi < 0.0) phi = 0.0;
        if (phi > 1.0) phi = 1.0;

        const double divq = (*var.divq)[e];   // smoothed melt-migration source (also used by rheology)
        const double S_f = phi * beta_f + (1.0 - phi) * beta_s;   // fluid storage
        double tau = S_f * zeta[e];                               // relaxation time
        if (tau < tau_min) tau = tau_min;

        // The DIFFUSION term -div(q)/S_f stays explicit (bounded by the dt_cf CFL in compute_dt). The
        // RELAXATION term is treated IMPLICITLY:
        //   P_f^new = [ P_f + dt*(-div(q)/S_f) + (dt/tau)*Pf_target ] / (1 + dt/tau)
        // This is unconditionally stable. It matters because tau = S_f*zeta and zeta = r_zeta*eta_s
        // uses the MELT-WEAKENED matrix viscosity (var.viscosity): in melt-rich surface elements eta_s
        // collapses toward the suspension/fluid limit, so tau can fall to ~1e-4 s, far below dt (~1e5 s).
        // An explicit (Pf_target-P_f)*dt/tau term then overshoots by ~1e9 and detonates P_f the moment a
        // porosity wave reaches the surface. Implicit relaxation gives P_f^new -> Pf_target as tau->0
        // (instant local equilibration, no overshoot) and the explicit limit as tau->inf.
        const double r = dt / tau;
        fluid_pressure[e] = (fluid_pressure[e] + dt * (-divq / S_f) + r * pf_target[e]) / (1.0 + r);

        // Hydrofracture cap: the pore fluid cannot sustainably over-pressure beyond the solid
        // (lithostatic) pressure P_s = -trace(sigma)/NDIMS. Once pf reaches P_s the effective stress
        // is zero and the matrix fractures / dilates, buffering pf at ~P_s; without this cap the now-
        // active compaction drives pf tens of MPa above P_s across the whole domain, turning the
        // effective stress tensile everywhere -> runaway tensile plastic failure (crash). Capping pf
        // (not pf_target) keeps the compaction physics but removes the unphysical tensile over-pressure.
        const double P_s = -trace(stress[e]) / NDIMS;
        if (fluid_pressure[e] > P_s) fluid_pressure[e] = P_s;
    }

    // Dirichlet pf on the TOP-surface elements (pinned to the hydrostatic reference). Factored into
    // apply_pf_top_bc so it can also be re-imposed after remeshing (which rebuilds fluid_pressure via SPR).
    apply_pf_top_bc(param, var, fluid_pressure);

#ifdef NPROF
    nvtxRangePop();
#endif
}


void update_porosity(const Param& param, const Variables& var,
                     double_vec& porosity, const double_vec& edvoldt)
{
    PROFILE_RANGE(__FUNCTION__);
    const double phi_min  = param.mat.porosity_min;
    const double phi_max  = param.mat.porosity_max;
    const double dt       = var.dt;

    // Conservative MELT transport Dphi/Dt = -div(q) (see per-element note below). var.divq is the
    // smoothed, surface-conservative div(q) from evolve_pore_pressure (already run this step); edvoldt
    // (solid div(v_s)) is no longer used by the porosity update but kept in the signature for callers.
    #pragma omp parallel for default(none) \
        shared(var, porosity, phi_min, phi_max, dt)
    for (int e = 0; e < var.nelem; ++e) {
        // ConstConnAccessor conn = (*var.connectivity)[e];
        // bool freeze_porosity = false;
        // bool on_top = false;

        // for (int i = 0; i < NODES_PER_ELEM; ++i) {
        //     uint flag = (*var.bcflag)[conn[i]];
        //     if (flag & (BOUND_ANY)) {
        //         freeze_porosity = true;
        //         break;
        //     }
        //     if (flag & BOUNDZ1) on_top = true;
        // }

        // if (freeze_porosity) continue;

        const double phi_old = porosity[e];
        // Melt transport in the stiff-matrix limit: Dphi/Dt = -div(q) (standard magma-dynamics
        // porosity-wave form). The DES Lagrangian mesh moves nearly incompressibly (div(v_mix) ~ 0, so
        // the per-element volume barely changes -- mesh motion advects ~0 net melt), and the matrix
        // compaction is already carried by div(q) through the compaction/pore-pressure coupling. The
        // melt content then evolves purely by the Darcy-flux divergence. Because the surface treatment
        // in evolve_pore_pressure makes sum(div(q)*vol) = 0 (no-flux box), this conserves total melt
        // exactly: sum(vol*Dphi) = -dt*sum(div(q)*vol) = 0. The older solid-dilation form
        // (1-phi)*div(v_s) and the naive flux form -phi*div(v_s)-div(q) both leaked here, because the
        // div(v_s) weighting they add is NOT cancelled by an (absent) advective volume change.
        double phi = phi_old - dt * (*var.divq)[e];

        // // Free-surface melt OUTFLOW (eruption / drainage): the upward Darcy flux carries melt out
        // // through the top face, so the surface element loses that melt (q_z>=0 guaranteed by the
        // // one-way Darcy valve). Prevents the buoyant background melt piling at the surface.
        // if (on_top) {
        //     const double qz = (*var.darcy_flux)[e][NDIMS-1];
        //     double zmn = 1e30, zmx = -1e30;
        //     for (int i = 0; i < NODES_PER_ELEM; ++i) {
        //         const double z = (*var.coord)[conn[i]][NDIMS-1];
        //         if (z < zmn) zmn = z;
        //         if (z > zmx) zmx = z;
        //     }
        //     const double dz = zmx - zmn;
        //     if (qz > 0.0 && dz > 0.0) phi -= dt * qz / dz;
        // }

        if (phi < phi_min) phi = phi_min;
        if (phi > phi_max) phi = phi_max;
        porosity[e] = phi;
    }
}


void compute_solid_velocity(const Param& param, const Variables& var, array_t& vel_s)
{
    PROFILE_RANGE(__FUNCTION__);
    #pragma omp parallel for default(none) shared(var, vel_s)
    for (int n = 0; n < var.nnode; ++n) {
        ArrayAccessor vs = vel_s[n];
        ConstArrayAccessor v = (*var.vel)[n];
        ConstArrayAccessor vd = (*var.darcy_vel)[n];
        const double phi = (*var.phi_n)[n];   // NODAL porosity (not element porosity by node)
        for (int d = 0; d < NDIMS; ++d)
            vs[d] = v[d] - phi * vd[d];
    }
}

void adjust_mixture_velocity(const Variables& var, array_t& vel)
{
    PROFILE_RANGE(__FUNCTION__);
    #pragma omp parallel for default(none) shared(var, vel)
    for (int i=0; i<var.nnode; ++i) {
        ArrayAccessor v = vel[i];
        ConstArrayAccessor vs = (*var.vel_s)[i];
        ConstArrayAccessor vd = (*var.darcy_vel)[i];
        const double phi = (*var.phi_n)[i];
        for (int d=0; d<NDIMS; ++d)
            v[d] = vs[d] + phi*vd[d];
    }
}