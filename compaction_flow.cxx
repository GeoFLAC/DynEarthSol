#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>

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

// No-flux (impermeable) boundary condition for a nodal segregation field (segregation velocity or the
// projected flux): zero the boundary-normal component at domain boundary nodes (axis-aligned
// faces). Without it the pore fluid is unconstrained at the free surface / side walls, so the
// lumped nodal projection blows up at corners (huge spurious v_d). No-flux keeps fluid from
// draining through or piling up at the domain boundary and is stable (unlike a hard pf pin, which
// caused a surface-corner velocity explosion).
//
// The TOP free surface (BOUNDZ1) is a one-way (drainage) valve instead of full no-flux: melt that
// reaches the surface may escape UPWARD (v_z >= 0; z increases upward in DES), but any DOWNWARD
// component is clamped to zero so the surface never draws fluid back into the domain. The side
// walls (BOUNDX*/BOUNDY*) always keep the strict no-flux (zero normal) condition, and so does the
// base (BOUNDZ0) UNLESS a fixed-porosity reservoir base is active -- the base no-flux clamp is
// load-bearing numerically (without it the lumped nodal projection blows up at the base/corner
// nodes). A fixed-porosity reservoir base (fix_bottom_porosity) turns the base into a one-way INFLOW
// valve (see the BOUNDZ0 branch below): the downward/out-of-domain normal component is zeroed but
// the upward/into-domain component survives, and via base_inflow this valve is applied to BOTH the
// projected flux and vel_d. So in the reservoir case v_d is NOT held to 0 at the base -- an upward
// segregation velocity survives, and the SOLID split vel_s = vel_total - phi*v_d picks up a nonzero
// base contribution. Separately, that reservoir base also imposes the Darcy-law influx q_bot
// directly on the FLUX field only (NOT on vel_d) in compute_darcy_flux (see there).
// Per-node kernel of the nodal projection loops in
// compute_darcy_flux (which fold the BC into their own parallel region -- the compaction-flow pass is
// subcycled, so avoiding two extra whole-mesh parallel regions per pass matters).
static inline void darcy_flux_bc_node(uint flag, bool base_inflow, ArrayAccessor v)
{
    if (!(flag & BOUND_ANY)) return;
    if (flag & (BOUNDX0 | BOUNDX1)) v[0] = 0.0;
#ifdef THREED
    if (flag & (BOUNDY0 | BOUNDY1)) v[1] = 0.0;
#endif
    // Base: a one-way inflow valve for the reservoir base, strict no-flux otherwise.
    if (flag & BOUNDZ0) {
        if (!base_inflow || v[NDIMS-1] < 0.0) v[NDIMS-1] = 0.0;
    }
    // Top surface: upward (outflow) only — block any downward (inflow) Darcy component.
    if ((flag & BOUNDZ1) && v[NDIMS-1] < 0.0) v[NDIMS-1] = 0.0;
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
void apply_pf_top_bc(const Param& param, const Variables& var, double_vec& fluid_pressure,
                     const SurfaceTopo* topo_cached)
{
    CfDatum datum = cf_datum_setup(param, var);   // non-const: gcc 8 rejects const in shared()
    // has_topo_ref_pressure: hydrostatic head below the CURRENT surface, not the fixed datum
    // (a raised surface element otherwise gets pinned to a NEGATIVE head). Inside the compaction flow
    // block the caller passes the per-step var.surf_topo (mesh frozen within subcycles);
    // the post-remesh call passes nullptr (var.surf_topo is stale there) and a LOCAL
    // elev_only build is done instead -- a fluid-column head never needs the
    // topo_ref_attenuation table.
    SurfaceTopo topo_local;
    if (!topo_cached) {
        topo_local.build(param, var, /*elev_only=*/true);
        topo_cached = &topo_local;
    }
    const SurfaceTopo& topo = *topo_cached;
    #pragma omp parallel for default(none) shared(var, fluid_pressure, datum, topo)
    for (int ti = 0; ti < var.ntop_elems; ++ti) {
        const int e = (*var.top_elems)[ti];
        fluid_pressure[e] = cf_pf_datum(datum, (*var.coord_e)[e][NDIMS-1], topo.elev((*var.coord_e)[e]));
    }
}

// Background McKenzie compaction length delta_c = sqrt(zeta*k/eta_f) at the background porosity
// phi0 = ic.porosity_blob_background. Matches the value DES prints at startup (input.cxx validate). Computed
// once at init/restart into var.delta_c_bg and used to size the near-surface relaxation band (5*delta_c).
double background_compaction_length(const Param& param)
{
    const int mref = (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat)
                   ? param.mat.mattype_ref : 0;
    double eta_s = param.mat.visc_fixed[mref];
    if (eta_s <= 0.0) eta_s = param.mat.visc_min;   // visc_fixed=0 means "use the normal rheology"
    const double phi0 = param.ic.porosity_blob_background;
    if (phi0 <= 0.0 || cf_perm0(param) <= 0.0 || cf_eta_f(param) <= 0.0) return 0.0;
    const double zeta = param.mat.compaction_viscosity_ratio * eta_s * std::pow(phi0, -param.mat.compaction_viscosity_exponent);
    const double perm = cf_perm0(param)  * std::pow(phi0,  cf_n_perm(param));
    return std::sqrt(zeta * perm / cf_eta_f(param));
}

// Buoyancy-driven Darcy segregation flux on the staggered grid.
//
// Per the 1-D prototype (TwoPhaseFlowModel.py:288):
//     q = -(k/eta_f) * (dP_f/dz + rho_f * g)            [z up; q == 0 at hydrostatic]
// Generalised to NDIMS via the head form psi = P_f + rho_f*g*z (rho_f constant), so
//     q = -(k/eta_f) * grad(psi),     k(phi) = perm0 * phi^n_perm.
//
// Staggered discretisation (see the detailed (1a)/(1b)/(2)/(3) comments in the body):
//   (1) form the flux-potential RESIDUAL psi_e = fluid_pressure - ref_pressure_e ON ELEMENTS
//       (ref_pressure_e = the analytic lithostat evaluated at topo.zeff(centroid)), so only the
//       small residual passes through the non-consistent lumped projection,
//   (1b) project the residual to nodes (lumped support average) and add the analytic reference
//        psi_ref = var.surf_ref->pressure(node) + rho_f g z back EXACTLY at each node,
//   (2) per element, grad(psi) from the linear shape functions of psi_n -> element flux VECTOR q_e,
//   (3) project q_e (volume-weighted) to the NODAL darcy_flux, where div(q) is read, plus vel_d =
//       q/phi (the intrinsic pore-fluid velocity) and phi_n.
// Centering on the lithostatic ATTRACTOR (pf_target = P_s), not the hydrostatic state, makes the
// attractor's div(q) vanish to machine precision. This SUPERSEDES the earlier "psi = pf + rho_f g z
// on elements, project raw" (hydrostatic-centered) trick, which left a spurious projection residual
// (worst at one-sided boundary patches) -- the same centering issue also fixed in the SPR pf path.
// The full Darcy flux VECTOR (all NDIMS components) is projected volume-weighted to the NODAL field
// darcy_flux[n], which is where the divergence source for pf/porosity transport is read.
void compute_darcy_flux(const Param& param, const Variables& var,
                        array_t& darcy_flux, array_t& vel_d, elem_cache& vd_elem)
{
    PROFILE_RANGE(__FUNCTION__);
    const double g      = param.control.gravity;
    const double perm0  = cf_perm0(param);
    const double n_perm = cf_n_perm(param);
    const double eta_f  = cf_eta_f(param);
    const double rho_f  = cf_rho_f(param);

    // Coefficient smoothing (compaction_coeff_smooth): evaluate the phi-dependent flux coefficient k(phi) from a
    // GLOBALLY NMD-smoothed copy of phi, not the raw element field. Raw phi in k(phi) (and S_f(phi) in
    // evolve_pore_pressure) is the GENERATOR that re-injects the grid-scale (checkerboard) mode into the
    // Darcy flux every step; smoothing div(q) or band-smoothing phi only filters the symptom. Smoothing the
    // COEFFICIENT (global, no depth band -> cannot relocate) removes the generator while leaving the
    // transported/conserved porosity untouched (no wave diffusion, no melt-budget drift). var.phi_coeff
    // is recomputed here and reused by evolve_pore_pressure for S_f(phi) this step.
    // (Runs FIRST so the fused psi/perm loop below can read phi_coeff.)
    // phi_coeff is refreshed ONCE per (sub)step by cf_coupled_sweeps (phi only changes in
    // update_porosity, so re-smoothing it per sweep was pure waste under compaction_pt_sweeps > 1).
    const bool coeff_smooth = param.control.compaction_coeff_smooth;

    // (1a) flux potential on elements psi_e = fluid_pressure + rho_f g z_centroid, CENTERED on the
    // analytic lithostatic reference ref_pressure(z): psi_e' = psi_e - psi_ref(z_c) with
    // psi_ref(z) = ref_pressure(z) + rho_f g z. The lumped support-average projection below is not
    // linearly consistent on an unstructured mesh (the mean of the adjacent CENTROID values != the
    // value AT the node), so projecting a large smooth field leaves a static O(h*grad) element-scale
    // error. The background pf ATTRACTOR is the LITHOSTAT (pf_target = P_s, so psi_bg ~ delta_rho*g*|z|
    // ~ 1e7 Pa, gradient ~4.6e3 Pa/m): projecting it raw put a permanent mesh-tied ripple into
    // grad(psi) -> div(q), which dphi/dt = -div(q) integrated into LINEARLY GROWING background phi
    // noise (~3e-5/kyr std on the cf-visco run) that no amount of div(q)/coefficient smoothing could
    // remove (they filter the checkerboard, not this broadband projection error). Projecting only the
    // RESIDUAL and adding psi_ref back exactly at the nodes (1b) makes the attractor's div(q) vanish to
    // machine precision -- same centering idea as the hydrostatic psi-on-elements trick (which this
    // supersedes) and the SPR pressure-centering in remeshing.
    // FUSED with the flux coefficient k(phi)/eta_f (independent element-wise work; one parallel
    // region instead of two -- the compaction-flow pass is subcycled, so per-region overhead is hot).
    // has_topo_ref_pressure: the centering lithostat (and the attractor it matches, see
    // compute_compaction) is evaluated below the CURRENT surface via topo.zeff -- columnar
    // z - z_surf(x), or kernel-attenuated with topo_ref_attenuation (SOLID reference: must
    // stay exactly consistent with compute_compaction's P_s or the attractor's div(q) is
    // nonzero). The rho_f g z head term stays at the ABSOLUTE z -- it is the true
    // gravitational head, and only its gradient matters. A laterally varying z_surf(x) then
    // puts the (supported part of the) topographic load gradient into grad(psi): Darcy flow
    // is driven from under highs toward lows (physical). sref = var.surf_ref, built once
    // per step in the compaction-flow block (this kernel is subcycled).
    double_vec& psi_e = *var.cf_psi_e;   // per-chain scratch (fully overwritten below)
    #pragma omp parallel for default(none) \
        shared(param, var, psi_e, g, rho_f, perm0, n_perm, eta_f, coeff_smooth)
    for (int e = 0; e < var.nelem; ++e) {
        // residual = psi_e - psi_ref = (pf + rho_f g z) - (ref_pressure(z) + rho_f g z):
        // the rho_f g z parts cancel EXACTLY -- both belong to the analytic part added back in (1b).
        // var.ref_pressure_e[e] = ref_pressure(topo.zeff(centroid)), prebuilt at the top of the step
        // (bit-identical to the per-element call it replaces; the node add-back below still uses topo).
        psi_e[e] = (*var.fluid_pressure)[e] - (*var.ref_pressure_e)[e];
    }

    // (1b) project the psi RESIDUAL to nodes (lumped average over the element support), then add the
    // analytic psi_ref back AT the node coordinate -- exact for the (linear) reference, so only the
    // small residual passes through the non-consistent lumped projection (see (1a)).
    double_vec& psi_n = *var.cf_psi_n;   // per-chain scratch (fully overwritten below)
    // psi_ref_n = ref_pressure(topo.zeff(node)) + rho_f g z_n is FROZEN within the step (mesh
    // and topo do not move inside the subcycles) -- read the per-step cache built by
    // build_cf_psi_ref instead of re-evaluating zeff + ref_pressure per node per chain.
    #pragma omp parallel for default(none) shared(var, psi_e, psi_n, rho_f, g)
    for (int n = 0; n < var.nnode; ++n) {
        double s = 0.0; int cnt = 0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            s += psi_e[sup[i]];
            ++cnt;
        }
        const double zn = (*var.coord)[n][NDIMS-1];
        // Addition order fixed for bit-exactness: the cached ref_pressure part, then the live
        // rho_f g z head.
        psi_n[n] = ((cnt > 0) ? s / cnt : 0.0)
                 + (*var.cf_psi_ref_n)[n]
                 + rho_f * g * zn;
    }

    array_t& q_e = *var.cf_q_e;          // per-chain scratch (fully overwritten below)
    // (2) element Darcy flux VECTOR q = -(k/eta_f) grad(psi). The full gradient is taken, so q
    // responds to both the lateral (q_x, q_y) and vertical (q_z) pore-pressure gradient + buoyancy.
    // The Darcy (segregation) velocity v_d = q / phi (prototype vel_d) is formed in the same loop.
    #pragma omp parallel for default(none) \
        shared(var, psi_n, q_e, vel_d, vd_elem, perm0, coeff_smooth, eta_f, n_perm)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double vol = (*var.volume)[e];
        const double phi = (*var.porosity)[e];

        const double phi_smooth = coeff_smooth ? (*var.phi_coeff)[e] : (*var.porosity)[e];
        const double kmu = cf_permeability(phi_smooth, perm0, n_perm) / eta_f;

        ArrayAccessor q = q_e[e];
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
        ElemCacheAccessor vd = vd_elem[e];
        const double phi_safe = (phi > CF_PHI_EPS) ? phi : +CF_PHI_EPS;
        for (int d = 0; d < NDIMS; ++d)
            vd[d] = q[d] / phi_safe;
    }

    // (1) project the element Darcy flux q to nodes (volume-weighted), so its divergence can be
    // recovered from the linear shape functions (matches the vel_d projection above).
    // No-flux at domain boundaries (q.n = 0) folded into the same pass (per-node kernel): the pore
    // fluid neither drains through nor accumulates at the surface / walls during the pf evolution.
    const bool base_inflow = param.bc.fix_bottom_porosity;
    #pragma omp parallel for default(none) shared(var, darcy_flux, q_e, base_inflow)
    for (int n = 0; n < var.nnode; ++n) {
        double qsum[NDIMS] = {0.0};
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            int elem = sup[i];
            ConstArrayAccessor qe = q_e[elem];
            for (int d = 0; d < NDIMS; ++d)
                qsum[d] += qe[d] * (*var.volume)[elem];
        }
        ArrayAccessor qn = darcy_flux[n];
        for (int d = 0; d < NDIMS; ++d)
            qn[d] = qsum[d] / (*var.volume_n)[n];
        darcy_flux_bc_node((*var.bcflag)[n], base_inflow, qn);
    }

    // Reservoir base INFLOW (fix_bottom_porosity): impose the Darcy-law influx
    //     q_bot = (k(phi)/eta_f) * delta_rho * g        (~q0, since the base row phi is pinned)
    // on the FLUX field's base nodes -- the 1-D prototype's steady q_bot inflow BC, which DES
    // otherwise lacks. The bottom-row phi pin alone is NOT a reservoir: with a strict no-flux base
    // the background segregation drains a depletion layer upward from the base (observed: phi 0.030
    // -> 0.026 over 3.2 kyr in the bottom 2 km); a one-way valve on the projected flux is not enough
    // either (the one-sided nodal projection under-delivers, leaving a thin residual layer). The
    // influx is imposed ONLY on darcy_flux (feeding div(q) -> porosity/pf transport), NOT on vel_d:
    // vel_d enters the solid split vel_s = vel_total - phi*v_d, and a nonzero base v_d would push
    // the base mesh nodes downward through the fixed bottom.
    if (param.bc.fix_bottom_porosity) {
        const double drho_g = (param.mat.rho0[param.mat.mattype_ref] - rho_f) * g;
        #pragma omp parallel for default(none) \
            shared(param, var, darcy_flux, perm0, n_perm, eta_f, drho_g)
        for (int n = 0; n < var.nnode; ++n) {
            if (!((*var.bcflag)[n] & BOUNDZ0)) continue;
            const double phin = (*var.phi_n)[n];
            const double eff  = (phin > 0.0) ? phin : 0.0;
            darcy_flux[n][NDIMS-1] = (perm0 / eta_f) * std::pow(eff, n_perm) * drho_g;
        }
    }

    // (3) Project segregation velocity AND porosity from elements to nodes (Volume-weighted average).
    // phi_n is the nodal porosity used by the solid/mixture velocity split (prototype phin).
    // No-flux at domain boundaries folded into the same pass: removes the unconstrained
    // free-surface / side-wall flux that otherwise blows up the nodal Darcy velocity at corners
    // (and corrupts the derived v_s).
    #pragma omp parallel for default(none) shared(var, vel_d, vd_elem, base_inflow)
    for (int n = 0; n < var.nnode; ++n) {
        double vd_sum[NDIMS] = {0.0};
        double phi_sum = 0.0;

        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            int elem = sup[i];
            ConstElemCacheAccessor vd = vd_elem[elem];
            for (int d = 0; d < NDIMS; ++d)
                vd_sum[d] += vd[d] * (*var.volume)[elem];
            phi_sum += (*var.porosity)[elem] * (*var.volume)[elem];
        }

        ArrayAccessor vd_node = vel_d[n];
        for (int d = 0; d < NDIMS; ++d)
            vd_node[d] = vd_sum[d] / (*var.volume_n)[n];
        (*var.phi_n)[n] = phi_sum / (*var.volume_n)[n];
        darcy_flux_bc_node((*var.bcflag)[n], base_inflow, vd_node);
// Per element: the compaction (bulk) viscosity zeta = r_zeta*eta*phi^-m_visc, the compaction
// pressure P_c (relaxed toward -zeta*edvoldt) and the pf attractor pf_target = P_s - P_c
// (compression-positive; the 1-D prototype's Pf_target = szz - zeta*edot_zz with edot_zz =
// -edvoldt). P_c feeds the momentum balance (update_force: sm += (1-phi)*(-P_c)).
    }
}

// Per element: the compaction (bulk) viscosity zeta = r_zeta*eta*phi^-m_visc, the compaction
// pressure P_c (relaxed toward -zeta*edvoldt) and the pf attractor pf_target = P_s - P_c
// (compression-positive; the 1-D prototype's Pf_target = szz - zeta*edot_zz with edot_zz =
// -edvoldt). P_c feeds the momentum balance (update_force: sm += (1-phi)*(-P_c)).
void compute_compaction(const Param& param, const Variables& var,
                        double_vec& zeta, double_vec& compaction, double_vec& pf_target)
{
    PROFILE_RANGE(__FUNCTION__);
    double r_zeta   = param.mat.compaction_viscosity_ratio;
    double m_visc   = param.mat.compaction_viscosity_exponent;
    double pc_ratio = param.control.compaction_pc_limit_ratio; // |P_c| limit as a multiple of max(|P_s|,pc_floor)
    double pc_floor = param.control.compaction_pc_limit_floor; // floor on |P_s| so P_c survives where P_s->0
    double dt       = var.dt;
    // P_s source of the FLUID coupling (pf_target, the P_c clamp, the hydrofracture cap):
    // the pair owns the trace; the relaxation path reads the K-free lithostat, the equilibrium intrinsic
    // P_s under a hydrostatic pf. The element mean stress is unusable there: viscous, K-amplified
    // penalty noise (below); maxwell, a PERMANENT elastic memory that closes two loops (fast:
    // divq -> eigenstrain*K -> P_s -> pf; slow: wave imprints -> standing P_s holes -> melt traps).
    // The effective-stress yield shift and the fault-valve path (edvoldt -> P_c) do not need the
    // trace. For pf to follow dynamic mean-stress changes (topography), use the pair.
    // DEV(tried, 2026-07-03): relaxing the maxwell memory instead (bulk_relax) removed the pf
    //   anchor and stalled the magmon (doc/dev/compaction-flow.md, maxwell-trace-anchor).
    bool ps_from_ref = param.control.compaction_ps_from_ref;
    // The reference lithostat P_s (hence the attractor pf_target) carries the CURRENT
    // depth-attenuated topographic load. Read from var.ref_pressure_e (update_ref_pressure_e,
    // prebuilt at the top of the step), so no per-element SurfaceTopo lookup is needed here.

    #pragma omp parallel for default(none) \
        shared(param, var, zeta, compaction, pf_target, \
               r_zeta, m_visc, pc_ratio, pc_floor, dt, ps_from_ref)
    for (int e = 0; e < var.nelem; ++e) {
        // compaction (bulk) viscosity zeta = r_zeta * eta * phi^-m_visc
        const double zeta_e = cf_compaction_viscosity((*var.porosity)[e], (*var.viscosity)[e],
                                                       r_zeta, m_visc);

        // Solid pressure for the FLUID coupling. ps_from_ref: the REFERENCE lithostat at the
        // current centroid (it tracks topography to first order), NOT -trace(stress)/NDIMS: a
        // viscous element's mean stress is the penalty K*tr(es), whose grid-scale noise toward the
        // incompressible limit (bulk_modulus >~ 1e13) reaches ~1e8 Pa at the free surface, far
        // above the ~1e5 Pa the fluid feels, and no smoothing removes it. The compaction dynamics
        // keep their full stress coupling through edvoldt/P_c. The pair reads the trace.
        double P_s = ps_from_ref
                   ? (*var.ref_pressure_e)[e]
                   : -trace((*var.stress)[e]) / NDIMS;

        // Compaction pressure P_c, MAXWELL-relaxed toward -zeta*edvoldt with bulk modulus K
        // (relaxation time tau_b = zeta/K), so the per-step momentum response is ~K*dt (stable) while
        // the steady state is the viscous -zeta*div(v_s). Frozen P_c_old (start of step) is re-relaxed
        // each PT iteration with the current edvoldt (iterative coupling, like pf).
        const double K_b   = var.mat->bulkm(e);
        const double Pc_old = (*var.compaction)[e];
        double P_c = (Pc_old - K_b * dt * (*var.edvoldt)[e]) / (1.0 + K_b * dt / zeta_e);

        // Compaction-pressure clamp: |P_c| <= pc_ratio * |P_s|. The matrix cannot sustain a
        // compaction over-pressure larger than (a multiple of) the local solid pressure. At the
        // FREE SURFACE P_s -> 0, and without the clamp the stiff-K_b accumulation checkerboards to
        // +-GPa (K_b amplifies the volumetric hourglass mode), which pf_target = P_s - P_c carries
        // into a detonation once the porosity wave arrives.
        // FLOOR (compaction_pc_limit_floor ~ the viscous scale zeta*div(v_s)): the clamp alone also removes the
        // viscous compaction resistance sigma_c = -P_c (update_force) exactly at the surface, where
        // the checkerboard grows; the floor keeps that damping. pc_floor = 0: the plain clamp.
        const double Pc_limit = pc_ratio * std::max(std::abs(P_s), pc_floor);
        if (P_c >  Pc_limit) P_c =  Pc_limit;
        if (P_c < -Pc_limit) P_c = -Pc_limit;

        zeta[e]       = zeta_e;
        compaction[e] = P_c;
        pf_target[e]  = P_s - P_c;
    }
}

void compute_divq(const Param& param, const Variables& var, double_vec& divq)
{
    PROFILE_RANGE(__FUNCTION__);
    const double phi_min = param.mat.porosity_min;
    const double phi_max = param.mat.porosity_max;


    // (2) element divergence of q (Pass A): div(q) = grad . q from the linear shape functions, with
    // the porosity-bound flux limiter applied. Stored into var.divq so it can be NMD-smoothed below.
    #pragma omp parallel for default(none) shared(var, phi_min, phi_max)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double vol = (*var.volume)[e];
        ConstArrayIndirectAccessor qn = var.darcy_flux->view_const(conn);

#ifdef THREED
        double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
        double divq = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            divq += shpdx[j]*qn[j][0] + shpdy[j]*qn[j][1] + shpdz[j]*qn[j][2];
        }
#else
        double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdz);
        double divq = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            divq += shpdx[j]*qn[j][0] + shpdz[j]*qn[j][1];
        }
#endif
        double phi = (*var.porosity)[e];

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
    // ACCURACY COST (control.compaction_divq_smooth, default on): smearing the per-step increment adds numerical
    // diffusion D_num ~ c*h^2/dt_sub, a fixed fraction of D_h at the pf CFL -- measured +8% L2 against
    // the erf solution on the T1.5 diffusion column. Keep ON for wave/surface runs; OFF for quiet
    // analytic diffusion tests.
    if (param.control.compaction_divq_smooth)
        smooth_elem_field(var, *var.divq, *var.ntmp, *var.etmp);

    // Top-surface handling history: zeroing top-row div(q) here (to protect the unconfined surface
    // solid from the eigenstrain) breaks sum(div(q)*vol)=0 and leaks melt; a volume-weighted
    // redistribution of the removed divergence conserved melt but was superseded by the current
    // design -- rheology.cxx skips the eigenstrain on the top row and update_porosity STAGE 1b
    // extracts the arriving melt through the surface (bc.surface_drain_efficiency).
}


void build_cf_psi_ref(const Param& param, const Variables& var, double_vec& psi_ref_n)
{
    // Per-STEP cache of the analytic nodal reference used by the Darcy projection:
    //   psi_ref_n = var.surf_ref->pressure(node), the same SurfaceReference::pressure as
    //   update_ref_pressure_e (the water load included), so the element and nodal centerings of
    //   compute_darcy_flux match; compute_darcy_flux adds rho_f*g*z_n live.
    // The mesh and var.surf_ref are frozen within the compaction-flow subcycles. Called once per mechanical
    // step, right after var.surf_ref->build.
    const SurfaceReference& sref = *var.surf_ref;
    #pragma omp parallel for default(none) shared(param, var, psi_ref_n, sref)
    for (int n = 0; n < var.nnode; ++n) {
        double c[NDIMS];
        for (int d = 0; d < NDIMS; ++d) c[d] = (*var.coord)[n][d];
        psi_ref_n[n] = sref.pressure(param, c);
    }
}


void cf_coupled_sweeps(const Param& param, const Variables& var)
{
    // phi_coeff refresh (compaction_coeff_smooth): phi only changes in update_porosity, i.e. once per
    // (sub)step -- smooth the flux coefficients ONCE here instead of per compute_darcy_flux
    // call (under compaction_pt_sweeps > 1 the per-call smoothing repeated identical work each sweep).
    if (param.control.compaction_coeff_smooth) {
        *var.phi_coeff = *var.porosity;
        smooth_elem_field(var, *var.phi_coeff, *var.ntmp, *var.etmp);
    }
    // One compaction flow (sub)step of the coupled {darcy flux -> compaction -> div q -> pf} sequence,
    // optionally refined by damped fixed-point sweeps (control.compaction_pt_sweeps > 1; see compaction_flow.hpp).
    // Each sweep re-evaluates the coupled fields at the latest pf iterate but always advances
    // pf FROM the frozen substep-start state (evolve_pore_pressure's pf_base), and P_c is
    // re-relaxed from the frozen substep-start P_c -- so n sweeps converge the same time step
    // instead of advancing time n times. update_porosity is NOT called here: the caller
    // advances phi once, with the converged div q.
    const int nsweeps = param.control.compaction_pt_sweeps;
    if (nsweeps <= 1) {   // legacy single pass, bit-exact
        compute_darcy_flux(param, var, *var.darcy_flux, *var.vel_d, *var.tmp_result);
        compute_compaction(param, var, *var.zeta, *var.compaction, *var.pf_target);
        compute_divq(param, var, *var.divq);
        evolve_pore_pressure(param, var, *var.fluid_pressure);
        return;
    }
    PROFILE_RANGE(__FUNCTION__);
    const double omega = param.control.compaction_pt_relax;
    double_vec& pf       = *var.fluid_pressure;
    double_vec& pf_start = *var.cf_pf_start;
    double_vec& pc_start = *var.cf_pc_start;
    double_vec& pf_prev  = *var.cf_pf_prev;
    pf_start = pf;                     // frozen substep-start state
    pc_start = *var.compaction;
    // Y&P pair: evolve_pore_pressure also advances the stress TRACE; freeze the substep-start
    // total pressure so each re-sweep refines the same step (restore below).
    const bool yp_pair = param.control.compaction_yp_pair;
    if (yp_pair) {
        double_vec& pt_start = *var.cf_ptot_start;
        #pragma omp parallel for default(none) shared(var, pt_start)
        for (int e = 0; e < var.nelem; ++e)
            pt_start[e] = -trace((*var.stress)[e]) / NDIMS;
    }
    for (int k = 0; k < nsweeps; ++k) {
        if (k > 0) {
            *var.compaction = pc_start;   // re-relax P_c from the same old value each sweep
            if (yp_pair) {
                double_vec& pt_start = *var.cf_ptot_start;
                #pragma omp parallel for default(none) shared(var, pt_start)
                for (int e = 0; e < var.nelem; ++e) {
                    TensorAccessor s = (*var.stress)[e];
                    const double ds = (-pt_start[e]) - trace(s) / NDIMS;
                    for (int d = 0; d < NDIMS; ++d) s[d] += ds;
                }
            }
        }
        pf_prev = pf;                     // iterate k-1, for the damping blend
        compute_darcy_flux(param, var, *var.darcy_flux, *var.vel_d, *var.tmp_result);
        compute_compaction(param, var, *var.zeta, *var.compaction, *var.pf_target);
        compute_divq(param, var, *var.divq);
        evolve_pore_pressure(param, var, pf, &pf_start);
        // Damped iterate: pf^k = (1-omega)*pf^{k-1} + omega*F(pf^{k-1}). (The top-row Dirichlet
        // pin is identical in both terms, so the blend preserves it.)
        #pragma omp parallel for default(none) shared(var, pf, pf_prev, omega)
        for (int e = 0; e < var.nelem; ++e)
            pf[e] = (1.0 - omega) * pf_prev[e] + omega * pf[e];
    }
}


void apply_undrained_split(const Param& param, const Variables& var, double_vec& fluid_pressure)
{
    // Undrained-split pf co-update (control.compaction_undrained;
    // doc/dev/compaction-flow-yp-pair.md): once per MECHANICAL step, full dt, above the
    // compaction-flow subcycle branch:
    //   dpf = -alpha * M * edvoldt * dt,   M = 1/S_f (Biot modulus),  alpha = 1.
    // The fluid content is frozen during the mechanics substep, so any mechanical volumetric
    // strain transfers to pf at the full undrained modulus (squeeze -> pressurize) -- the FLAC
    // co-update Delta_p = -alpha*M*Delta_eps_v (Itasca FLAC3D theory documentation, fluid-
    // mechanical interaction), B-stable per Kim, Tchelepi & Juanes (2011, Comput. Methods Appl.
    // Mech. Eng. 200:2094-2116). The
    // companion piece is the UNDRAINED pseudo-mass K_u = K + alpha^2*M in compute_mass
    // (geometry.cxx), which keeps the explicit mechanics CFL-stable against the stiffened
    // volumetric response. The source is edvoldt = div(v_s) -- the mesh deformation, never the
    // stress trace -- so the melt eigenstrain's elastic imprints cannot enter pf here.
    // Excludes apply_fixed_stress_rate (input.cxx). Top row skipped: the Dirichlet pf pin owns it.
    if (!param.control.compaction_undrained) return;
    PROFILE_RANGE(__FUNCTION__);
    const double beta_f = cf_beta_f(param);
    const bool coeff_smooth = param.control.compaction_coeff_smooth;
    const double dt = var.dt;
    #pragma omp parallel for default(none) shared(param, var, fluid_pressure, beta_f, coeff_smooth, dt)
    for (int e = 0; e < var.nelem; ++e) {
        if ((*var.is_top_elem)[e]) continue;
        const double phi = coeff_smooth ? (*var.phi_coeff)[e] : (*var.porosity)[e];
        const double M_e = 1.0 / cf_storage(phi, beta_f, var.mat->bulkm(e));
        fluid_pressure[e] += -M_e * (*var.edvoldt)[e] * dt;
    }
}


void apply_fixed_stress_rate(const Param& param, const Variables& var,
                             double_vec& fluid_pressure, double_vec& ps_old)
{
    // Fixed-stress RATE-form coupling (control.compaction_fixed_stress = c > 0;
    // doc/dev/compaction-flow-yp-pair.md). Once per MECHANICAL step, full dt:
    //   dpf = (alpha/(K*S_eff)) * (P_s - ps_old),   S_eff = S_f + c*alpha^2/K,  alpha = 1,
    // then ps_old := P_s. The fluid sees only the CHANGE of the mean stress -- genuine dynamic
    // loading (topography, tides, the wave's own pressure) passes through; standing elastic
    // imprints (dP_s/dt = 0 once formed) are invisible; and with the S_eff stabilization the
    // split is the unconditionally contractive fixed-stress scheme (lambda = (1-g/2)/(1+g/2)).
    // Reads the post-NMD stress of THIS step (the compaction-flow block runs after update_stress/NMD).
    // Top row skipped: the Dirichlet pf pin owns it (consistent with the other kicks).
    const double c_fs = param.control.compaction_fixed_stress;
    if (c_fs <= 0.0) return;
    PROFILE_RANGE(__FUNCTION__);
    const double beta_f = cf_beta_f(param);
    const bool coeff_smooth = param.control.compaction_coeff_smooth;
    #pragma omp parallel for default(none) shared(param, var, fluid_pressure, ps_old, c_fs, beta_f, coeff_smooth)
    for (int e = 0; e < var.nelem; ++e) {
        const double P_s = -trace((*var.stress)[e]) / NDIMS;
        if ((*var.is_top_elem)[e]) { ps_old[e] = P_s; continue; }
        const double K_e = var.mat->bulkm(e);
        const double phi = coeff_smooth ? (*var.phi_coeff)[e] : (*var.porosity)[e];
        const double S_eff = cf_storage(phi, beta_f, K_e) + c_fs / K_e;
        fluid_pressure[e] += (P_s - ps_old[e]) / (K_e * S_eff);
        ps_old[e] = P_s;
    }
}


void evolve_pore_pressure(const Param& param, const Variables& var, double_vec& fluid_pressure,
                          const double_vec* pf_base)
{
#ifdef NPROF
    nvtxRangePush(__FUNCTION__);
#endif
    const double beta_f  = cf_beta_f(param);
    const double dt      = var.dt;
    const double tau_min = 1.0e-30;
    CfDatum datum = cf_datum_setup(param, var);   // fluid reference column; non-const: gcc 8 rejects const in shared()
    // Use the coefficient-smoothed phi for S_f(phi) (see compute_darcy_flux): the raw-phi S_f is part of
    // the checkerboard generator. var.phi_coeff was computed this step in compute_darcy_flux.
    const bool coeff_smooth = param.control.compaction_coeff_smooth;
    // K-free P_s basis (see compute_compaction; runtime-selected by control.compaction_ps_from_ref).
    const bool ps_from_ref = param.control.compaction_ps_from_ref;
    // Y&P pair (control.compaction_yp_pair): the pf update becomes the backward-Euler pair: a closed-form
    // solid row for P_e, then the fluid row explicit in P_e (doc/dev/compaction-flow-yp-pair.md section 3).
    const bool yp_pair = param.control.compaction_yp_pair;
    // Hydrofracture is TENSILE FAILURE, so the pf cap below only applies when the rheology has a
    // plastic (brittle) component. Pure viscous / maxwell matrices have no failure mode -- their
    // overpressure regulator is the compaction response (P_c), which must stay unclipped: the cap
    // historically only produced artifacts there (surface pf ratchet; solitary-wave flank noise when
    // the zero-margin cap sat on the McKenzie background attractor pf = lithostat), while the runaway
    // it guards against (pf -> tensile plastic yield -> plastic strain blow-up) needs plasticity.
    const bool has_plastic = (param.mat.rheol_type & MatProps::rh_plastic) != 0;
    // has_topo_ref_pressure: cap references below the CURRENT surface (see compute_compaction)
    // -- a fixed-datum cap under uplifted topography clips too early, under subsided topography
    // too late. P_s is a SOLID reference (zeff: attenuated with topo_ref_attenuation); pf_hyd
    // is a FLUID-COLUMN head (elev: always columnar -- a fluid column does not attenuate).
    const SurfaceTopo& topo = var.surf_ref->rock;

    // (2c) forward-Euler pore-pressure update (Pass B) using the smoothed div(q):
    //   dP_f/dt = -div(q)/S_f + (Pf_target - P_f)/tau
    #pragma omp parallel for default(none) \
        shared(param, var, fluid_pressure, pf_base, beta_f, dt, tau_min, datum, coeff_smooth, ps_from_ref, \
               yp_pair, has_plastic, topo)
    for (int e = 0; e < var.nelem; ++e) {
        double phi = coeff_smooth ? (*var.phi_coeff)[e] : (*var.porosity)[e];
        // if (phi < 0.0) phi = 0.0;
        // if (phi > 1.0) phi = 1.0;

        const double divq = (*var.divq)[e];   // smoothed melt-migration source (also used by rheology)
        // Fluid storage; with the fixed-stress split (control.compaction_fixed_stress = c > 0) the mass
        // balance carries the STABILIZED storage S_eff = S_f + c*alpha^2/K (alpha = 1) -- the
        // element-local Schur-complement approximation that makes the sequential coupling
        // contractive (see apply_fixed_stress_rate / the Stage-1 PRD). Both the diffusion term
        // and the relaxation tau derive from the same storage, so both use S_eff.
        double S_f = cf_storage(phi, beta_f, var.mat->bulkm(e));
        if (param.control.compaction_fixed_stress > 0.0)
            S_f += param.control.compaction_fixed_stress / var.mat->bulkm(e);
        double tau = S_f * (*var.zeta)[e];                               // relaxation time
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
        // pf_base (PT sweeps, control.compaction_pt_sweeps > 1): the update always advances FROM the frozen
        // substep-start pf, so re-sweeping refines the same time step instead of advancing time.
        const double pf0 = pf_base ? (*pf_base)[e] : fluid_pressure[e];
        if (yp_pair && !(*var.is_top_elem)[e]) {
            // Y&P visco-elastic effective-pressure PAIR (control.compaction_yp_pair; PRD section 8):
            // per-element IMPLICIT 2x2 in (P_t, P_f), compression-positive, alpha = 1:
            //   P_t = P_t0 - K*dvol + (P_f - pf0) - r_b*(P_t - P_f),  r_b = K*dt/((1-phi)*zeta)
            //   P_f = pf0 - dt*divq/S_f            + s_c*(P_t - P_f),  s_c = dt/(S_f*(1-phi)*zeta)
            // Antisymmetric conjugate exchange (energy-decaying); the pair REPLACES the
            // pf_target attractor (equilibrium is P_e -> 0 with P_t anchored by momentum) and
            // owns the full volumetric law (update_stress passes dv = 0; the eigenstrain is
            // retired; update_force drops sigma_c -- the bulk-viscous resistance lives in the
            // stress trace now). With alpha = 1 the determinant is simply 1 + r_b.
            // P_t0 is the CURRENT trace: under PT sweeps cf_coupled_sweeps restores the trace
            // to the substep start before each re-sweep, so this always advances the same step.
            TensorAccessor s = (*var.stress)[e];
            const double P_t0  = -trace(s) / NDIMS;
            const double K_e   = var.mat->bulkm(e);
            const double zeta1 = (1.0 - phi) * (*var.zeta)[e];
            const double r_b   = (zeta1 > 0.0) ? K_e * dt / zeta1 : 0.0;
            const double s_c   = (zeta1 > 0.0) ? dt / (S_f * zeta1) : 0.0;
            const double dvol  = (*var.edvoldt)[e] * dt;
            // With alpha = 1 the solid row collapses to a closed form for the EFFECTIVE pressure
            // (P_t = P_f + P_e drops P_f out of the solid equation entirely):
            //   P_e  = (P_t0 - K*dvol - pf0) / (1 + r_b)      -- elastic loading, viscously drained
            //   P_f  = [pf0 - dt*divq/S_f] + s_c * P_e         -- diffusion + conjugate exchange
            //   P_t  = P_f + P_e
            const double P_e = (P_t0 - K_e * dvol - pf0) / (1.0 + r_b);
            const double pf_new = pf0 + dt * (-divq / S_f) + s_c * P_e;
            const double P_t = pf_new + P_e;
            fluid_pressure[e] = pf_new;
            // Write the new total pressure back into the stress diagonals (deviatoric untouched;
            // plane-strain syy is outside the NDIMS trace convention and stays as-is).
            const double ds_mean = (-P_t) - trace(s) / NDIMS;
            for (int d = 0; d < NDIMS; ++d) s[d] += ds_mean;
        } else {
        fluid_pressure[e] = (pf0 + dt * (-divq / S_f) + r * (*var.pf_target)[e]) / (1.0 + r);
        }

        // Hydrofracture cap (PLASTIC rheologies only, see has_plastic above): the pore fluid cannot
        // sustainably over-pressure beyond the solid (lithostatic) pressure. Once pf reaches P_s the
        // effective stress is zero and the matrix fractures / dilates, buffering pf at ~P_s; without
        // this cap the now-active compaction drives pf tens of MPa above P_s across the whole domain,
        // turning the effective stress tensile everywhere -> runaway tensile plastic failure (crash).
        // Capping pf (not pf_target) keeps the compaction physics but removes the tensile over-pressure.
        //
        // Three noise-hardening choices (the first two essential toward the incompressible-viscous
        // limit, where the viscous element mean stress carries a K-amplified surface ripple):
        // (1) Under ps_from_ref P_s is the K-FREE reference lithostat, NOT -tr(sigma)/NDIMS (see
        //     compute_compaction). A one-way clip against the raw noisy trace is a RATCHET: every
        //     downward P_s spike drags pf down, recovery is only via the slow pf_target relaxation,
        //     so surface pf accumulates the running MINIMUM of the stress noise, whose
        //     psi-gradients drive a spurious Darcy circulation and a growing surface phi
        //     oscillation.
        // (2) The cap is FLOORED at the fluid reference column pf_hyd = cf_pf_datum (the top-pin
        //     value): hydrofracture DRAINS overpressure, it cannot suck the pore fluid below its
        //     own reference column -- once the matrix cracks the fluid re-equilibrates at ~pf_hyd.
        // (3) The cap carries the MATERIAL tensile strength as margin: the T_0 in the hydrofracture
        //     criterion pf > sigma_3 + T_0, taken from the SAME tension cutoff the plastic solver uses,
        //     ten_max = min(tension_max, cohesion/tan(friction)) via MatProps::plastic_props (per
        //     element, plastic-strain-weakened) -- so hydrofracture and tensile plastic yield engage at
        //     one consistent threshold. A ZERO margin is fatally wrong: the cap then sits EXACTLY on
        //     the McKenzie background attractor pf_target = P_s (uniform-phi column => P_c ~ 0 => the
        //     relaxation parks pf on the lithostat = the cap): the one-sided clip rectifies pf noise
        //     over the whole column, and a porosity wave's dilational lobe -- which needs
        //     pf ~ P_s + |P_c|, ~(rho_s-rho_f)*g*delta_c above the lithostat -- is clipped, killing the
        //     compaction-pressure regularization on the wave's upper flank (grid-scale phi noise grows
        //     there). Tune the margin through the material inputs (cohesion0/friction_angle0 or
        //     mat.max_tension), not a separate compaction-flow knob.
        if (has_plastic) {
            const double zc = (*var.coord_e)[e][NDIMS-1];
            double P_s = ps_from_ref
                       ? (*var.ref_pressure_e)[e]   // = ref_pressure(topo.zeff(centroid)), prebuilt
                       : -trace((*var.stress)[e]) / NDIMS;
            const double pf_hyd = cf_pf_datum(datum, zc, topo.elev((*var.coord_e)[e]));   // the top-pin value
            const double ten_max = var.mat->strength_here(e, (*var.plstrain)[e]).strength.ten_max;
            const double pf_cap = std::max(P_s, pf_hyd) + ten_max;
            if (fluid_pressure[e] > pf_cap) fluid_pressure[e] = pf_cap;
        }
    }

    // Dirichlet pf on the TOP-surface elements (pinned to the hydrostatic reference). Factored into
    // apply_pf_top_bc so it can also be re-imposed after remeshing (which rebuilds fluid_pressure via SPR).
    apply_pf_top_bc(param, var, fluid_pressure, &topo);   // per-step var.surf_topo (fresh here)

#ifdef NPROF
    nvtxRangePop();
#endif
}


// Extreme nodal z of the current mesh: the free-surface top (top=true) or the base (top=false).
// Used by relax_phi_band to anchor the relaxation band.
static double mesh_extreme_z(const Variables& var, bool top)
{
    double z_top = -1.0e30, z_bot = 1.0e30;
    #pragma omp parallel for default(none) shared(var) reduction(max:z_top) reduction(min:z_bot)
    for (int n = 0; n < var.nnode; ++n) {
        const double z = (*var.coord)[n][NDIMS-1];
        if (z > z_top) z_top = z;
        if (z < z_bot) z_bot = z;
    }
    return top ? z_top : z_bot;
}

// Boundary-band porosity RELAXATION toward the background phi0 (porosity_background_relax
// [1/s]), applied within `band` (= 5*delta_c_bg, five background McKenzie compaction lengths
// computed once at init) of the surface (from_surface=true) or the base (from_surface=false):
//
//   dphi/dt = -bg_relax * taper^2 * (phi - phi0),   taper = 1 at the boundary -> 0 at the band edge
//
// The per-step fraction scales with var.dt (bg_relax is a RATE), so the relaxation timescale is
// dt-INDEPENDENT; the taper keeps it continuous (no kink) and the deep solitary wave untouched.
// The fraction is clamped to 1 so a large dt cannot overshoot past phi0 (stays a monotone pull).
//
// SURFACE band: a boundary-layer drain/exchange sink (non-conserving).
// BASE band (fix_bottom_porosity): the mirror -- a reservoir SOURCE. Buoyant melt segregates upward
// and would deplete the near-base phi (the base row is pinned to phi0, but the rows just above
// drain below phi0); where phi < phi0 this ADDS melt (reservoir supply), where above it removes
// it. The no-flux Darcy base is kept (opening it to the nodal flux is numerically unstable --
// corner blow-up); this is a bounded volumetric source, not a flux BC.
static void relax_phi_band(const Variables& var, double_vec& porosity,
                           double phi_bg, double bg_relax, double band, bool from_surface,
                           const SurfaceTopo& topo)
{
    const double z_ref = mesh_extreme_z(var, from_surface);
    double removed = 0.0;   // budget: net melt removed by this (non-conserving) relaxation
    #pragma omp parallel for default(none) \
        shared(var, porosity, phi_bg, bg_relax, band, from_surface, z_ref, topo) \
        reduction(+:removed)
    for (int e = 0; e < var.nelem; ++e) {
        const double zc = (*var.coord_e)[e][NDIMS-1];
        // has_topo_ref_pressure: the SURFACE band follows the local surface z_surf(x), not the
        // global max z (which under-reaches everywhere except the highest point once topography
        // grows). The BASE band keeps the global min (bottom boundary, normally flat).
        const double dist = from_surface
                          ? ((topo.on ? topo.elev((*var.coord_e)[e]) : z_ref) - zc)
                          : (zc - z_ref);
        if (dist >= band) continue;                 // outside the band: left untouched
        const double taper = 1.0 - dist / band;     // 1 at the boundary -> 0 at the band edge
        double frac = var.dt * bg_relax * taper * taper;
        if (frac > 1.0) frac = 1.0;
        const double dphi = frac * (porosity[e] - phi_bg);
        removed += dphi * (*var.volume)[e];
        porosity[e] -= dphi;
    }
    (*var.cf_budget)[LED_BANDRELAX] += removed;
}

// Advance the element melt fraction phi. Called after the PT loop (see the caller in
// dynearthsol.cxx): once per step in the single-pass path, and under compaction-flow subcycling the
// PHI_TRANSPORT pass runs once per subcycle while PHI_REGULARIZE runs once per mechanical step.
// The old solid-dilation form (1-phi)*edvoldt is retained only as the commented-out reference on
// the phi line below (edvoldt is no longer a parameter of this function).
void update_porosity(const Param& param, const Variables& var, double_vec& porosity,
                     int stages)
{
    PROFILE_RANGE(__FUNCTION__);
    const double phi_min    = param.mat.porosity_min;
    const double phi_max    = param.mat.porosity_max;
    const double phi_bg     = param.ic.porosity_blob_background;
    const bool   fix_bottom = param.bc.fix_bottom_porosity;   // pin bottom-boundary phi to phi0
    const double bg_relax   = param.mat.porosity_background_relax;
    const double band       = 5.0 * var.delta_c_bg;   // relaxation band = 5 compaction lengths
    const double kappa      = param.mat.porosity_hyperdiffusion;
    const double drain      = param.bc.surface_drain_efficiency;   // free-surface extraction efficiency [0..1]

    // STAGE 1 -- conservative melt transport in the stiff-matrix limit:
    //     Dphi/Dt = -div(q)          (standard magma-dynamics porosity-wave form)
    // The DES Lagrangian mesh moves nearly incompressibly (div(v_mix) ~ 0, so the per-element volume
    // barely changes -- mesh motion advects ~0 net melt), and the matrix compaction is already carried
    // by div(q) through the compaction/pore-pressure coupling. The melt content then evolves purely by
    // the Darcy-flux divergence. var.divq is the smoothed, surface-conservative div(q) from
    // compute_divq (already run this step); because its surface treatment makes
    // sum(div(q)*vol) = 0 (no-flux box), this conserves total melt exactly:
    // sum(vol*Dphi) = -dt*sum(div(q)*vol) = 0. The older solid-dilation form (1-phi)*div(v_s) and the
    // naive flux form -phi*div(v_s)-div(q) both leaked here, because the div(v_s) weighting they add
    // is NOT cancelled by an (absent) advective volume change.
    //
    // STAGE 1b -- free-surface melt EXTRACTION (eruption drain) folded into the same
    // update: TOP-row elements (var.is_top_elem) are a ONE-WAY drain -- any net melt INFLOW
    // (div(q) < 0, converging flux with nowhere to go: the surface is the domain lid) is extracted
    // through the surface (erupted) instead of accumulating, scaled by the efficiency (1 = full
    // extraction, 0 = old pile-up). Melt LEAVING a top element (div(q) > 0) is untouched. This is the
    // safe form of surface drainage: a hard phi pin makes a top-row/2nd-row discontinuity that itself
    // drives a div(q) spike, and band-relaxation toward phi0 OVER-drains (surface denser than the
    // melt-rich row below -> Rayleigh-Taylor overturn); the one-way drain removes exactly what
    // arrives, never more. Consistent with rheology.cxx, where the top row is already excluded from
    // the melt eigenstrain (the extracted melt must not expand the surface solid). The extraction is
    // a genuine sink: total melt decreases by the erupted amount (intended non-conservation).
    if (stages & PHI_TRANSPORT) {
        double drained = 0.0;   // melt volume erupted through the surface drain this (sub)step
        double clamped = 0.0;   // net melt removed by the phi bounds (negative = created at phi_min)
        double outflux = 0.0;   // net transport outflux dt*sum(divq*vol): boundary melt loss
        #pragma omp parallel for default(none) shared(var, porosity, phi_min, phi_max, drain) \
            reduction(+:drained, clamped, outflux)
        for (int e = 0; e < var.nelem; ++e) {
            double dphi = -var.dt * (*var.divq)[e];
            outflux -= dphi * (*var.volume)[e];
            if (dphi > 0.0 && (*var.is_top_elem)[e]) {
                drained += dphi * drain * (*var.volume)[e];
                dphi *= 1.0 - drain;
            }
            double phi = porosity[e] + dphi;
            // double phi = porosity[e] + var.dt * (1.0 - porosity[e]) * (*var.edvoldt)[e];
            if (phi < phi_min) { clamped -= (phi_min - phi) * (*var.volume)[e]; phi = phi_min; }
            if (phi > phi_max) { clamped += (phi - phi_max) * (*var.volume)[e]; phi = phi_max; }
            porosity[e] = phi;
        }
        // Cumulative budget (modelname.compaction); var.dt is the SUB-step dt when subcycled, so the
        // accumulation integrates correctly across subcycles.
        (*var.cf_budget)[LED_DRAINED] += drained;
        (*var.cf_budget)[LED_CLAMPED] += clamped;
        (*var.cf_budget)[LED_OUTFLUX] += outflux;

        // STAGE 2 -- Dirichlet BOTTOM porosity BC (fix_bottom_porosity): hold the bottom-boundary
        // elements at the background phi0 (a fixed-porosity reservoir/inflow condition), so melt
        // entering from below does not accumulate/deplete at the base. Overwrites whatever STAGE 1
        // transported there.
        if (fix_bottom) {
            double pinned = 0.0;   // budget: net melt removed by the pin (negative = reservoir feed)
            #pragma omp parallel for default(none) shared(var, porosity, phi_bg) \
                reduction(+:pinned)
            for (int e = 0; e < var.nelem; ++e) {
                ConstConnAccessor conn = (*var.connectivity)[e];
                for (int i = 0; i < NODES_PER_ELEM; ++i)
                    if ((*var.bcflag)[conn[i]] & BOUNDZ0) {
                        pinned += (porosity[e] - phi_bg) * (*var.volume)[e];
                        porosity[e] = phi_bg;
                        break;
                    }
            }
            (*var.cf_budget)[LED_PINNED] += pinned;
        }
    }

    // Rate-based regularization stages (3+4): their per-step effect scales with var.dt, so the
    // subcycled caller (dynearthsol.cxx) applies them ONCE per mechanical step with the full dt
    // instead of every subcycle -- equivalent to O(dt^2) and saves the parallel regions.
    if (!(stages & PHI_REGULARIZE)) {
        return;
    }

    // STAGE 3 -- boundary-band relaxation toward phi0 (see relax_phi_band above):
    // surface drain always; base reservoir source only with the fixed-porosity base.
    if (bg_relax > 0.0 && band > 0.0) {
        const SurfaceTopo& topo = var.surf_ref->rock;   // per-step instance (geometric elev only)
        relax_phi_band(var, porosity, phi_bg, bg_relax, band, true, topo);       // surface drain
        if (fix_bottom)
            relax_phi_band(var, porosity, phi_bg, bg_relax, band, false, topo);  // base reservoir
    }

    // STAGE 4 -- GLOBAL phi DIFFUSION (porosity_hyperdiffusion [1/s]): a REAL Laplacian diffusion of phi
    // among elements. The phi transport Dphi/Dt=-div(q) has no dissipation, so residual grid-scale
    // content accumulates. S = one NMD pass (element->node volume-weighted lump, then node->element
    // average), which couples node-sharing neighbors; (S(phi)-phi) is the discrete Laplacian
    // (neighbor-average minus local). Advance
    //   dphi/dt = kappa*(S-I)phi   ->   phi += kappa*dt*(S(phi)-phi)
    // a genuine conservative diffusion (redistributes phi between neighboring elements) whose per-step
    // change SCALES WITH var.dt (kappa is a RATE [1/s], so the diffusion timescale ~1/kappa is
    // dt-independent). GLOBAL (no band), skips the pinned top row; a volume-weighted uniform shift
    // makes it conserve total melt exactly. Explicit-diffusion weight kappa*dt clamped to 1 for
    // stability. NOTE: this is a 2nd-order diffusion (less scale-selective than the old biharmonic),
    // so it also smooths the ~3-cell wave a little -- keep kappa small (long diffusion time) so the
    // wave is preserved.
    if (kappa > 0.0) {
        double_vec s1(porosity);
        smooth_elem_field(var, s1, *var.ntmp, *var.etmp);   // s1 = S(phi) (neighbor average)
        double r = kappa * var.dt;                          // dt-scaled diffusion weight
        if (r > 1.0) r = 1.0;                               // explicit-diffusion stability
        double dM = 0.0, Vsum = 0.0;
        #pragma omp parallel for default(none) \
            shared(var, porosity, s1, r, phi_min, phi_max) reduction(+:dM, Vsum)
        for (int e = 0; e < var.nelem; ++e) {
            if ((*var.is_top_elem)[e]) continue;            // keep the top-row pin
            const double vol = (*var.volume)[e];
            double newphi = porosity[e] + r * (s1[e] - porosity[e]);  // += kappa*dt*(S-I)phi
            if (newphi < phi_min) newphi = phi_min;
            if (newphi > phi_max) newphi = phi_max;
            dM   += (newphi - porosity[e]) * vol;
            Vsum += vol;
            porosity[e] = newphi;
        }
        if (Vsum > 0.0) {                                   // exact melt conservation
            const double shift = -dM / Vsum;
            #pragma omp parallel for default(none) shared(var, porosity, shift)
            for (int e = 0; e < var.nelem; ++e)
                if (!(*var.is_top_elem)[e]) porosity[e] += shift;
        }
    }
}


// Per-step probe-element CSV logger (sim.has_compaction_probe): one line per mechanical step to
// <modelname>.probe for the element whose centroid is nearest (sim.compaction_probe_x, sim.compaction_probe_z),
// re-found each step (correct across remeshing). It resolves fast compaction-flow transients the frame cadence
// undersamples (the P_c relaxation tau_b = zeta/K). No restart truncation: for short runs.
void write_cf_probe(const Param& param, const Variables& var)
{
    // target coordinates from fractional domain position (x measured from x=0, z from the top)
    const double xt = param.sim.compaction_probe_x * param.mesh.xlength;
    const double zt = -param.sim.compaction_probe_z * param.mesh.zlength;
    // P_s_ref column: var.ref_pressure_e (= ref_pressure(topo.zeff(centroid)), prebuilt at the top
    // of the step) is consistent with the kernel's has_topo_ref_pressure rule.

    int best = 0;
    double best_d2 = std::numeric_limits<double>::max();
    for (int e = 0; e < var.nelem; ++e) {
        const double dx = (*var.coord_e)[e][0] - xt;
        const double dz = (*var.coord_e)[e][NDIMS-1] - zt;
        const double d2 = dx*dx + dz*dz;
        if (d2 < best_d2) { best_d2 = d2; best = e; }
    }
    const int e = best;

    const std::string filename(param.sim.modelname + ".probe");
    std::FILE* f;
    if (var.steps <= 1) {
        f = std::fopen(filename.c_str(), "w");
        if (f)
            std::fputs("# step\ttime[s]\tdt[s]\telem\tx[m]\tz[m]\tphi\tpf[Pa]\tpf_target[Pa]"
                       "\tP_c[Pa]\tzeta[Pa.s]\tbulkm[Pa]\tedvoldt[1/s]\tP_s_ref[Pa]\n", f);
    }
    else
        f = std::fopen(filename.c_str(), "a");
    if (f == nullptr) {
        die_error(EXIT_IO_OPEN, "cannot open file '", filename, "' for writing");
    }
    std::fprintf(f, "%d\t%.10e\t%.6e\t%d\t%.2f\t%.2f\t%.8e\t%.8e\t%.8e\t%.8e\t%.6e\t%.6e"
                    "\t%.8e\t%.8e\n",
                 var.steps, var.time, var.dt, e,
                 (*var.coord_e)[e][0], (*var.coord_e)[e][NDIMS-1],
                 (*var.porosity)[e], (*var.fluid_pressure)[e], (*var.pf_target)[e],
                 (*var.compaction)[e], (*var.zeta)[e], var.mat->bulkm(e),
                 (*var.edvoldt)[e],
                 (*var.ref_pressure_e)[e]);
    std::fclose(f);
}


void compute_solid_velocity(const Param& param, const Variables& var, array_t& vel_s)
{
    PROFILE_RANGE(__FUNCTION__);
    #pragma omp parallel for default(none) shared(var, vel_s)
    for (int n = 0; n < var.nnode; ++n) {
        ArrayAccessor vs = vel_s[n];
        ConstArrayAccessor v = (*var.vel)[n];
        ConstArrayAccessor vd = (*var.vel_d)[n];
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
        ConstArrayAccessor vd = (*var.vel_d)[i];
        const double phi = (*var.phi_n)[i];
        for (int d=0; d<NDIMS; ++d)
            v[d] = vs[d] + phi*vd[d];
    }
}