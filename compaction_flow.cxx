#include <algorithm>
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
#include "output.hpp"
#include "compaction_flow.hpp"

// Element-field copy as a kernel: a std::vector assignment in the chain is a HOST copy, which on
// the device build migrates both arrays to the host and back every (sub)step.
static void copy_elem_field(const Variables& var, const double_vec& src, double_vec& dst)
{
    // Sizes are nelem by allocation (fields.cxx); no host read of the vector headers here --
    // it would migrate the device-resident header page every call.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, src, dst)
#endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) dst[e] = src[e];
}

// The nodal twin of copy_elem_field.
static void copy_node_field(const Variables& var, const double_vec& src, double_vec& dst)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, src, dst)
#endif
    #pragma acc parallel loop gang vector async
    for (int n = 0; n < var.nnode; ++n) dst[n] = src[n];
}

// The base (BOUNDZ0) Darcy condition: sealed, or the reservoir's one-way inflow (fix_bottom_porosity).
enum CfBase { cf_base_sealed, cf_base_inflow };

static CfBase cf_base_mode(const Param& param)
{
    return param.bc.fix_bottom_porosity ? cf_base_inflow : cf_base_sealed;
}

// No-flux BC for a nodal segregation field (the projected flux or vel_d) on the axis-aligned
// boundary faces: zero the normal component. Without it the lumped nodal projection blows up at
// the corners (huge spurious v_d). Side walls: strict no-flux. Top (BOUNDZ1): a one-way drainage
// valve, outflow only (v_z >= 0, z up). Base (BOUNDZ0): strict no-flux, except the reservoir
// base (fix_bottom_porosity): a one-way INFLOW valve, so an upward v_d survives and
// vel_s = vel_total - phi*v_d gets a base contribution; compute_darcy_flux also imposes the
// Darcy influx q_bot on the flux only.
// Per-node kernel, folded into compute_darcy_flux's projection loops (one parallel region each).
// A hard pf pin on the boundary instead blows up the surface-corner velocity.
#pragma acc routine seq
static inline void darcy_flux_bc_node(uint flag, CfBase base, ArrayAccessor v)
{
    if (!(flag & BOUND_ANY)) return;
    if (flag & (BOUNDX0 | BOUNDX1)) v[0] = 0.0;
#ifdef THREED
    if (flag & (BOUNDY0 | BOUNDY1)) v[1] = 0.0;
#endif
    // Base: a one-way inflow valve for the reservoir base, strict no-flux otherwise.
    if (flag & BOUNDZ0) {
        if (base != cf_base_inflow || v[NDIMS-1] < 0.0) v[NDIMS-1] = 0.0;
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
    // has_topo_ref_pressure: the head below the CURRENT surface (a raised element otherwise gets a
    // NEGATIVE head). topo_cached = the per-step var.surf_topo inside the compaction-flow block; nullptr after
    // a remesh (surf_topo is stale there on non-rock runs) builds a local elev_only one -- a fluid
    // column never needs the topo_ref_attenuation table.
    SurfaceTopo topo_local;
    const bool local = !topo_cached;
    if (local) {
        topo_local.build(param, var, /*elev_only=*/true);
        topo_cached = &topo_local;
    }
    const SurfaceTopo& topo = *topo_cached;
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, fluid_pressure, datum, topo)
    #endif
    // firstprivate: an aggregate defaults to copy, and its async copy-back would land after the
    // variable's lifetime ends, in whatever then holds its stack slot.
    #pragma acc parallel loop gang vector async firstprivate(datum)
    for (int ti = 0; ti < var.ntop_elems; ++ti) {
        const int e = (*var.top_elems)[ti];
        fluid_pressure[e] = cf_pf_datum(datum, (*var.coord_e)[e][NDIMS-1], topo.elev((*var.coord_e)[e]));
    }
    if (local) {
        #pragma acc wait   // the async kernel reads the local tables: drain before they die
    }
}

// Background McKenzie compaction length delta_c = sqrt(zeta*k/eta_f) at the background porosity
// phi0 = ic.porosity_blob_background, with zeta = (r_zeta*phi0^-m_visc + C_dev)*eta_bg. THE delta_c
// formula: the seeder (ic.cxx), the startup banner (input.cxx) and background_compaction_length
// (var.delta_c_bg, which sets the decompaction sigmoid width dw_lam) all read it. The per-element
// dc metric uses cf_delta_c instead (bulk only). eta_s_resolved comes from cf_background_eta_s.
CfDeltaCBg cf_delta_c_bg(const Param& param, double eta_s_resolved)
{
    CfDeltaCBg out;
    const double phi0 = param.ic.porosity_blob_background;
    // mech-floor saturation, mirroring MatProps::visc exactly -- the solver clamps
    // the weakened viscosity to min(max(eta, compaction_weakened_viscosity_floor), visc_max), so an
    // unclamped eta_bg would understate delta_c by sqrt(floor/eta_bg) wherever the
    // BACKGROUND weakened viscosity sits under the floor. visc_max
    // must stay in the clamp: it WINS over the floor when visc_max < floor.
    out.aphi0  = param.mat.porosity_weakening * phi0;
    out.eta_bg = std::min(std::max(eta_s_resolved * std::exp(-out.aphi0),
                                   param.control.compaction_weakened_viscosity_floor),
                          param.mat.visc_max);
    out.c_dev  = 2.0 * (NDIMS - 1.0) / NDIMS;
    out.rz_m   = param.mat.compaction_viscosity_ratio * std::pow(phi0, -param.mat.compaction_viscosity_exponent);
    if (phi0 <= 0.0 || cf_perm0(param) <= 0.0 || cf_eta_f(param) <= 0.0) {
        out.perm = 0.0;
        out.delta_c = 0.0;
        return out;
    }
    const double zeta = (out.rz_m + out.c_dev) * out.eta_bg;
    // Same law as cf_permeability (percolation threshold included), kept on std::pow: the
    // helper's n_perm = 3 fast path differs from pow(phi, 3.0) by 1 ulp at some phi0, and this
    // value seeds the RK4 solitary wave, which amplifies that ulp to ~1e-12 in velocity (no
    // bit-identity). Startup only. A TWIN of cf_permeability and of the reservoir-base influx in
    // compute_darcy_flux: change the law in all three or none.
    out.perm = cf_perm0(param)
             * std::pow(std::max(phi0 - cf_phi_c(param), 0.0),
                        cf_n_perm(param));
    out.delta_c = std::sqrt(zeta * out.perm / cf_eta_f(param));
    return out;
}

// var.delta_c_bg (init/restart): cf_delta_c_bg at the resolved background eta_s of mattype_ref.
double background_compaction_length(const Param& param)
{
    const int mref = (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat)
                   ? param.mat.mattype_ref : 0;
    // single-source priority rule -- must match the seeder and the banner
    const double eta_s = cf_background_eta_s(param.ic.porosity_blob_eta_s,
                                              param.mat.visc_fixed[mref],
                                              param.mat.visc_min);
    return cf_delta_c_bg(param, eta_s).delta_c;
}

// Buoyancy-driven Darcy segregation flux on the staggered grid.
//
// Per the 1-D prototype (TwoPhaseFlowModel.py:288):
//     q = -(k/eta_f) * (dP_f/dz + rho_f * g)            [z up; q == 0 at hydrostatic]
// Generalised to NDIMS via the head form psi = P_f + rho_f*g*z (rho_f constant), so
//     q = -(k/eta_f) * grad(psi),     k(phi) = perm0 * max(phi - phi_c, 0)^n_perm.
//
// The head form is exact for linear elements (rho_f constant) and gives q == 0 at the hydrostatic
// IC. Staggered discretisation (the (1a)/(1b)/(2)/(3) comments in the body):
//   (1a) form the flux-potential RESIDUAL psi_e = fluid_pressure - ref_pressure_e ON ELEMENTS
//        (ref_pressure_e = var.surf_ref->pressure(centroid), water included), so only the
//        small residual passes through the non-consistent lumped projection,
//   (1b) project the residual to nodes (lumped support average) and add the analytic reference
//        psi_ref = var.surf_ref->pressure(node) + rho_f g z back EXACTLY at each node,
//   (2) per element, grad(psi) from the linear shape functions of psi_n -> element flux VECTOR q_e,
//   (3) project q_e (volume-weighted) to the NODAL darcy_flux, where div(q) is read, plus vel_d =
//       q/phi (the intrinsic pore-fluid velocity) and phi_n.
// Centering on the lithostatic ATTRACTOR (pf_target = P_s), not the hydrostatic state, makes the
// attractor's div(q) vanish to machine precision; a hydrostatic centering leaves a projection
// residual, worst at one-sided boundary patches.
// Outputs darcy_flux, vel_d and phi_n only; the compaction-flow flag still changes the mechanics, through
// update_force's mixture stress and the vel_s split (compute_solid_velocity).
void compute_darcy_flux(const Param& param, const Variables& var,
                        array_t& darcy_flux, array_t& vel_d)
{
    PROFILE_RANGE(__FUNCTION__);
    double g      = param.control.gravity;
    double perm0  = cf_perm0(param);
    double n_perm = cf_n_perm(param);
    double phi_c  = cf_phi_c(param);
    double phi_cd = param.mat.percolation_threshold_damaged;
    double eta_f  = cf_eta_f(param);
    double rho_f  = cf_rho_f(param);

    // k(phi) and S_f(phi) are evaluated at the RAW transported porosity.
    // DEV(tried, 2026-09-09): evaluating them on an NMD-smoothed phi was not load-bearing and left
    //   phi rougher (doc/dev/compaction-flow.md, coeff-smooth).

    // (1a) flux potential on elements psi_e = fluid_pressure + rho_f g z_centroid, CENTERED on the
    // analytic lithostatic reference: psi_e' = psi_e - psi_ref(z_c), psi_ref(z) = ref_pressure(z)
    // + rho_f g z. The lumped support-average projection is not linearly consistent on an
    // unstructured mesh (the mean of the adjacent centroid values != the value AT the node), so a
    // large smooth field leaves a static O(h*grad) element-scale error. Projected raw, the
    // lithostatic attractor (psi_bg ~ delta_rho*g*|z| ~ 1e7 Pa) puts a mesh-tied ripple into
    // div(q), which dphi/dt = -div(q) integrates into LINEARLY GROWING background phi noise that no
    // div(q)/coefficient smoothing removes. The same centering is used by the SPR pf path.
    // The centering lithostat is evaluated below the CURRENT surface (var.surf_ref, built per step,
    // the loading water included) and must match compute_compaction's P_s exactly, or the
    // attractor's div(q) is nonzero. The rho_f g z head stays at the ABSOLUTE z (only its gradient
    // matters), so a laterally varying z_surf(x) drives Darcy flow from under highs toward lows
    // (physical).
    double_vec& psi_e = *var.cf_psi_e;   // per-chain scratch (fully overwritten below)
    // Only var and psi_e: the residual reads the PREBUILT var.ref_pressure_e.
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, psi_e)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        // residual = (pf + rho_f g z) - (ref_pressure(z) + rho_f g z): the rho_f g z parts cancel
        // EXACTLY. var.ref_pressure_e[e] = var.surf_ref->pressure(centroid), prebuilt per step.
        psi_e[e] = (*var.fluid_pressure)[e] - (*var.ref_pressure_e)[e];
    }

    // (1b) project the psi RESIDUAL to nodes (lumped average over the element support), then add the
    // analytic psi_ref back AT the node coordinate -- exact for the (linear) reference, so only the
    // small residual passes through the non-consistent lumped projection (see (1a)).
    double_vec& psi_n = *var.cf_psi_n;   // per-chain scratch (fully overwritten below)
    // var.surf_ref->pressure(node) is frozen within the step (mesh and surf_ref do not move inside
    // the subcycles): read the per-step cache var.cf_psi_ref_n (build_cf_psi_ref).
    CfDatum datum = cf_datum_setup(param, var);   // non-const: gcc 8 rejects const in shared()
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, psi_e, psi_n, rho_f, g, datum)
    #endif
    #pragma acc parallel loop gang vector async firstprivate(datum)   // firstprivate: see apply_pf_top_bc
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
    // The segregation velocity v_d = q/phi is formed in the fused nodal pass below.
    #ifndef ACC
    #pragma omp parallel for default(none) \
        shared(var, psi_n, q_e, perm0, eta_f, n_perm, phi_c, phi_cd)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double kmu = cf_permeability((*var.porosity)[e], perm0, n_perm,
                                            cf_phi_c_eff(phi_c, phi_cd, (*var.cf_damage)[e])) / eta_f;

        ArrayAccessor q = q_e[e];
        const std::size_t sb = std::size_t(e) * NDIMS * NODES_PER_ELEM;
        const double* shp = &(*var.cf_shpd)[sb];   // per-step cache (mesh frozen)
#ifdef THREED
        const double* shpdx = shp;
        const double* shpdy = shp + NODES_PER_ELEM;
        const double* shpdz = shp + 2*NODES_PER_ELEM;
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
        const double* shpdx = shp;
        const double* shpdz = shp + NODES_PER_ELEM;
        double gPx = 0.0, gPz = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double p = psi_n[conn[j]];
            gPx += shpdx[j] * p;
            gPz += shpdz[j] * p;
        }
        q[0] = -kmu * gPx;
        q[1] = -kmu * gPz;
#endif
    }

    // (3) ONE fused nodal pass over each node's support: the volume-weighted projection of q (its
    // divergence then comes from the linear shape functions), the reservoir-base influx override,
    // and the projection of vel_d = q/phi and of phi_n (the nodal porosity of the vel_s split,
    // prototype phin). darcy_flux_bc_node folds in the boundary valves. phi_n[n] is read for the
    // base override BEFORE it is rewritten here: the previous chain's value.
    //
    // Reservoir base INFLOW (fix_bottom_porosity): impose the Darcy-law influx
    //     q_bot = (k(phi)/eta_f) * delta_rho * g        (~q0, since the base row phi is pinned)
    // on the FLUX field's base nodes -- the 1-D prototype's steady q_bot inflow BC. The base phi
    // pin alone is no reservoir: under a no-flux base the background segregation drains a depletion
    // layer upward from the base, and a one-way valve alone under-delivers (one-sided nodal
    // projection). Imposed on darcy_flux only (div(q) -> porosity/pf), NOT on vel_d, which enters
    // vel_s = vel_total - phi*v_d (the velocity BCs then hold vel_s).
    CfBase base = cf_base_mode(param);
    bool base_inflow = base == cf_base_inflow;
    double drho_g_fb = base_inflow
        ? (param.mat.rho0[param.mat.mattype_ref] - rho_f) * g : 0.0;
    double phi_eps = CF_PHI_EPS;   // hoisted: gcc's default(none) does not predetermine a constexpr global
    #ifndef ACC
    #pragma omp parallel for default(none) \
        shared(var, darcy_flux, vel_d, q_e, base, base_inflow, drho_g_fb, perm0, n_perm, phi_c, phi_cd, \
               eta_f, phi_eps)
    #endif
    #pragma acc parallel loop gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        double qsum[NDIMS] = {0.0};
        double vd_sum[NDIMS] = {0.0};
        double phi_sum = 0.0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            int elem = sup[i];
            ConstArrayAccessor qe = q_e[elem];
            const double v = (*var.volume)[elem];
            const double phe = (*var.porosity)[elem];
            const double phi_safe = (phe > phi_eps) ? phe : phi_eps;
            for (int d = 0; d < NDIMS; ++d) {
                qsum[d]   += qe[d] * v;
                vd_sum[d] += (qe[d] / phi_safe) * v;
            }
            phi_sum += phe * v;
        }
        ArrayAccessor qn = darcy_flux[n];
        for (int d = 0; d < NDIMS; ++d)
            qn[d] = qsum[d] / (*var.volume_n)[n];
        darcy_flux_bc_node((*var.bcflag)[n], base, qn);
        // Reservoir base INFLOW (fix_bottom_porosity) -- see the note above the loop.
        if (base_inflow && ((*var.bcflag)[n] & BOUNDZ0)) {
            const double phin = (*var.phi_n)[n];          // pre-update value
            const double eff  = (phin > 0.0) ? phin : 0.0;
            // The support's damaged threshold (D volume-averaged like phi_n), so a yielding
            // base supplies the flux its elements conduct instead of leaving it to the phi pin.
            double dmg_v = 0.0;
            for (int i = 0; i < nsup; ++i) dmg_v += (*var.cf_damage)[sup[i]] * (*var.volume)[sup[i]];
            const double phi_cn = cf_phi_c_eff(phi_c, phi_cd, dmg_v / (*var.volume_n)[n]);
            // Same law as cf_permeability, kept on std::pow as in cf_delta_c_bg (1 ulp at
            // n_perm = 3; this BC is an absolute flux, not a residual). Boundary nodes only.
            // The SECOND twin of the law -- change it in all three places or none.
            qn[NDIMS-1] = (perm0 / eta_f)
                        * std::pow(std::max(eff - phi_cn, 0.0), n_perm) * drho_g_fb;
        }
        ArrayAccessor vd_node = vel_d[n];
        for (int d = 0; d < NDIMS; ++d)
            vd_node[d] = vd_sum[d] / (*var.volume_n)[n];
        (*var.phi_n)[n] = phi_sum / (*var.volume_n)[n];
        darcy_flux_bc_node((*var.bcflag)[n], base, vd_node);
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

    #ifndef ACC
    #pragma omp parallel for default(none) \
        shared(param, var, zeta, compaction, pf_target, \
               r_zeta, m_visc, pc_ratio, pc_floor, dt, ps_from_ref)
    #endif
    #pragma acc parallel loop gang vector async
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

// ROUTED lower clip (always on): the nodal Darcy projection can give a gated element
// (phi <= cf_gate_floor) raw div(q) > 0; the plain clip keeps that melt while the
// neighbours still import it, creating melt (.compaction led_clip). Charge each gated element's
// cancelled corner outflow to the ungated elements sharing that node, by volume, before the
// ceiling limiter and the smoother. The trap stays soft: the smoother hands part of it back.
static void route_lower_clip(const Variables& var, double phi_min, double phi_c, double phi_cd,
                             double phi_max)
{
    double_vec& frac = *var.etmp;     // gated exporter: share of each exporting corner cancelled
    double_vec& rate_n = *var.ntmp;   // node: routed outflow / ungated support volume [1/s]

    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, frac, phi_min, phi_c, phi_cd)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        const double raw = (*var.cf_divq_raw)[e];
        double f = 0.0;
        if ((*var.porosity)[e] <= cf_gate_floor(phi_min, phi_c, phi_cd, (*var.cf_damage)[e])
            && raw > 0.0) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            ConstArrayIndirectAccessor qn = var.darcy_flux->view_const(conn);
            const double* shp = &(*var.cf_shpd)[std::size_t(e) * NDIMS * NODES_PER_ELEM];
            double pos = 0.0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                double t = 0.0;
                for (int d = 0; d < NDIMS; ++d) t += shp[d*NODES_PER_ELEM + j] * qn[j][d];
                if (t > 0.0) pos += t;
            }
            f = raw / pos;   // pos >= raw > 0
        }
        frac[e] = f;
    }

    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, frac, rate_n, phi_min, phi_c, phi_cd)
    #endif
    #pragma acc parallel loop gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        ConstArrayAccessor qi = (*var.darcy_flux)[n];
        double routed = 0.0, vol_ungated = 0.0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        const int* lsup = var.support.local(n);   // n's local index in each support element
        for (int s = 0; s < nsup; ++s) {
            const int e = sup[s];
            const double vol = (*var.volume)[e];
            if ((*var.porosity)[e] > cf_gate_floor(phi_min, phi_c, phi_cd, (*var.cf_damage)[e]))
                vol_ungated += vol;
            if (frac[e] == 0.0) continue;
            const int j = lsup[s];
            const double* shp = &(*var.cf_shpd)[std::size_t(e) * NDIMS * NODES_PER_ELEM];
            double t = 0.0;
            for (int d = 0; d < NDIMS; ++d) t += shp[d*NODES_PER_ELEM + j] * qi[d];
            if (t > 0.0) routed += frac[e] * vol * t;
        }
        rate_n[n] = (vol_ungated > 0.0) ? routed / vol_ungated : 0.0;
    }

    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, rate_n, phi_min, phi_c, phi_cd, phi_max)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        const double phi = (*var.porosity)[e];
        if (phi > cf_gate_floor(phi_min, phi_c, phi_cd, (*var.cf_damage)[e])) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double corr = 0.0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) corr += rate_n[conn[j]];
            if (corr > 0.0) {
                double divq = (*var.cf_divq_raw)[e] + corr;
                if (phi >= phi_max && divq < 0.0) divq = 0.0;   // ceiling, on the corrected raw
                (*var.cf_divq_clip)[e] = divq;
                (*var.divq)[e] = divq;
            }
        }
    }
}


// Facet gate (control.compaction_facet_gate; doc/dev/compaction-flow-transport.md). The P1 divergence of the
// nodal Darcy flux is exactly a sum of conservative facet fluxes: facet i of e (opposite node i)
// carries F = A_i n_i . mean(q_n on the facet) = -V grad N_i . (Q - q_i), Q = sum of e's nodal q.
// Evaluated once, by the facet's owner e (the lower id, or the only side on a boundary); the other
// side reads the exact negation (cf_facet_of). Returns the flux out of e after the one-way surface
// valve, the ceiling (no import into phi >= phi_max) and the gate (no export from an element at or
// below its floor max(phi_min, phi_ce)). Every rule of the gate keys on that floor, never on the
// intact phi_c: an element with phi_ce < phi <= phi_c has k > 0 and must drain like any other.
#pragma acc routine seq
static inline double cf_facet_flux(const Variables& var, int e, int i, const double* Q,
                                    double phi_min, double phi_c, double phi_cd, double phi_max)
{
    const int code = (*var.cf_face_nb)[e][i];
    ConstConnAccessor conn = (*var.connectivity)[e];
    const double* shp = &(*var.cf_shpd)[std::size_t(e) * NDIMS * NODES_PER_ELEM];
    const double ve = (*var.volume)[e];
    double F = 0.0;
    for (int d = 0; d < NDIMS; ++d)
        F -= shp[d * NODES_PER_ELEM + i] * (Q[d] - (*var.darcy_flux)[conn[i]][d]);
    F *= ve;
    if (code <= -2 && F < 0.0) F = 0.0;             // one-way surface valve, per facet
    if (F == 0.0) return 0.0;
    const int x = (F > 0.0) ? e : code;             // exporter; < 0 = inflow through a boundary
    const int y = (F > 0.0) ? code : e;             // importer; < 0 = outflow through a boundary
    if (y >= 0 && (*var.porosity)[y] >= phi_max) return 0.0;
    if (x < 0) return F;
    const double phx = (*var.porosity)[x];
    if (phx <= cf_gate_floor(phi_min, phi_c, phi_cd, (*var.cf_damage)[x])) return 0.0;
    return F;
}

// The flux out of e through its facet i, from the owner's stored value.
#pragma acc routine seq
static inline double cf_facet_of(const Variables& var, const double_vec& Ff, int e, int i)
{
    const int code = (*var.cf_face_nb)[e][i];
    if (code >= 0 && code < e)
        return -Ff[std::size_t(code) * NODES_PER_ELEM + (*var.cf_face_loc)[e][i]];
    return Ff[std::size_t(e) * NODES_PER_ELEM + i];
}

// compute_divq with the facet gate: exact one-way gate on the facets, then two rows. The pf row
// keeps the plain smoother (it couples undrained cells to their neighbours); the phi row is smoothed
// among ungated, unlimited elements only, so gated and limited elements keep their facet divergence.
// The ceiling is the facet rule (no facet flux into an element at phi_max) plus the phi_max clamp,
// which removes what transport pushes past it (an importer's overshoot, the smoother's lift). Limiting
// a near-full element's imports instead cuts flux the Darcy field still drives.
// DEV(tried, 2026-09-23): that import limiter let a melt-fed pond at phi_max run away (commit
//   "feat: facet gate on by default; sealed barrier and limiter retired").
static void compute_divq_facet(const Param& param, const Variables& var, double_vec& divq)
{
    double phi_min = param.mat.porosity_min;  // non-const: named in shared() (gcc-8)
    double phi_max = param.mat.porosity_max;
    double phi_c   = cf_phi_c(param);
    double phi_cd  = param.mat.percolation_threshold_damaged;
    double dt      = var.dt;
    double_vec& alpha = *var.etmp;
    double_vec& Ff = *var.cf_facet_F;

    // Pass 0: every facet's flux once, by its owner; the element's nodal q sum serves all its facets.
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, Ff, phi_min, phi_max, phi_c, phi_cd)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double Q[NDIMS];
        for (int d = 0; d < NDIMS; ++d) {
            Q[d] = 0.0;
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                Q[d] += (*var.darcy_flux)[conn[j]][d];
        }
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int code = (*var.cf_face_nb)[e][i];
            if (code >= 0 && code < e) continue;              // the neighbour owns it
            Ff[std::size_t(e) * NODES_PER_ELEM + i] =
                cf_facet_flux(var, e, i, Q, phi_min, phi_c, phi_cd, phi_max);
        }
    }

    // Pass 1, positivity: an ungated element exports at most its melt above phi_min (the
    // update_porosity clamp) this (sub)step; its outgoing facets are scaled by one factor
    // (Skamarock 2006 outflow scaling), which keeps every facet flux shared and the transport
    // conservative. a = 1 where it does not bind, so it cannot throttle a conduit; draining below
    // the gate floor in one step only gates the element next step. A limiter band keyed on any
    // threshold <= the floor is empty. The phi-row mask is set here too: gated, or limited (the
    // smoother would undo the limit and drain the element past phi_min). Known limit: an unlimited
    // element near phi_min can still take a smoothed row that drains it past the clamp (cf-t0 19).
    // DEV(tried, 2026-11-26): room above the gate floor (not phi_min) moved intact cf-t0 cases
    //   (commit "fix: key every facet-gate rule on the damaged gate floor").
    double_vec& mask = *var.cf_gate_e;
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, alpha, mask, Ff, phi_min, phi_c, phi_cd, dt)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        const double phi = (*var.porosity)[e];
        const double fl = cf_gate_floor(phi_min, phi_c, phi_cd, (*var.cf_damage)[e]);
        double a = 1.0;
        if (phi > fl) {
            double out = 0.0;
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                const double F = cf_facet_of(var, Ff, e, i);
                if (F > 0.0) out += F;
            }
            const double room = (phi - phi_min) * (*var.volume)[e];
            if (out * dt > room) a = room / (out * dt);
        }
        alpha[e] = a;
        mask[e] = (phi <= fl || a < 1.0) ? 1.0 : 0.0;
    }

    // Pass 2: the gated divergence, both rows, and the top-facet outflux for the extrusion.
    double_vec& qtop = *var.surfinfo.cf_qtop;
    double_vec& phi_row = *var.cf_divq_phi;
    #ifndef ACC
    #pragma omp parallel for default(none) \
        shared(var, alpha, Ff, qtop, phi_row, divq)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        double s = 0.0;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            double F = cf_facet_of(var, Ff, e, i);
            const int code = (*var.cf_face_nb)[e][i];
            if (F > 0.0) F *= alpha[e];
            else if (F < 0.0 && code >= 0) F *= alpha[code];
            if (code <= -2) qtop[-2 - code] = F;
            s += F;
        }
        const double inv = 1.0 / (*var.volume)[e];
        // ledger: interior facet changes cancel pairwise, so the rules create no melt in the
        // domain -- led_clip stays 0 and led_outflux_raw is the gated boundary flux
        (*var.cf_divq_raw)[e]  = s * inv;
        (*var.cf_divq_clip)[e] = s * inv;
        divq[e] = s * inv;
        phi_row[e] = s * inv;
    }
    smooth_elem_field(var, divq, *var.ntmp, *var.etmp);
    smooth_elem_field_masked(var, phi_row, *var.ntmp, *var.etmp, mask);
}


// The element divergence of the nodal Darcy flux (the pf source), with the porosity-bound clip, the
// routed lower clip and the NMD smoother; under control.compaction_facet_gate, compute_divq_facet. The plain
// path writes var.divq itself (every caller passes divq = var.divq). Both paths borrow var.etmp and
// var.ntmp, so divq must alias neither.
void compute_divq(const Param& param, const Variables& var, double_vec& divq)
{
    PROFILE_RANGE(__FUNCTION__);
    if (param.control.compaction_facet_gate) {
        compute_divq_facet(param, var, divq);
        return;
    }
    double phi_min = param.mat.porosity_min;  // non-const: named in shared() (gcc-8)
    double phi_max = param.mat.porosity_max;
    // ONE-WAY (percolation) gate, folded into the same lower clip as the phi_min bound: an
    // element at or below the percolation threshold holds DISCONNECTED melt, so it may only
    // GAIN melt, never release it. k(phi) already returns 0 there, which stops it DRIVING any
    // flux; this stops a percolating NEIGHBOUR's projected nodal flux from draining it (the
    // lumped q projection spreads a neighbour's gradient across the shared nodes, so div(q) > 0
    // is reachable in an element whose own k is 0). Both halves are needed for "in, not out".
    // Per element: cf_gate_floor = max(phi_min, phi_ce), phi_ce the damage-lowered threshold.
    double phi_c  = cf_phi_c(param);
    double phi_cd = param.mat.percolation_threshold_damaged;


    // (2) element divergence of q (Pass A): div(q) = grad . q from the linear shape functions, with
    // the porosity-bound flux limiter applied. Stored into var.divq so it can be NMD-smoothed below.
    // Ledger split: sum(divq_raw*vol) is the TRUE boundary flux integral (interior facets cancel
    // for the continuous nodal q), and the clip's removal from it is a domain source/sink. Both
    // go to ledger slots LED_OUTFLUX_RAW and LED_CLIP (summed in update_porosity).
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, phi_min, phi_c, phi_cd, phi_max)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ConstArrayIndirectAccessor qn = var.darcy_flux->view_const(conn);

        const std::size_t sb = std::size_t(e) * NDIMS * NODES_PER_ELEM;
        const double* shp = &(*var.cf_shpd)[sb];   // per-step cache (mesh frozen)
#ifdef THREED
        const double* shpdx = shp;
        const double* shpdy = shp + NODES_PER_ELEM;
        const double* shpdz = shp + 2*NODES_PER_ELEM;
        double divq = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            divq += shpdx[j]*qn[j][0] + shpdy[j]*qn[j][1] + shpdz[j]*qn[j][2];
        }
#else
        const double* shpdx = shp;
        const double* shpdz = shp + NODES_PER_ELEM;
        double divq = 0.0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            divq += shpdx[j]*qn[j][0] + shpdz[j]*qn[j][1];
        }
#endif
        double phi = (*var.porosity)[e];

        const double divq_raw = divq;
        // Porosity-bound flux limiter (prototype TwoPhaseFlowModel.py:300-305). Since
        // dphi/dt = (1-phi)*div(v_s) = -(1-phi)*div(q), a cell already at a porosity bound must not
        // be driven further out of [phi_min, phi_max]: a SATURATED cell (phi>=phi_max) admits only
        // div(q)>=0 (melt may leave, not pile up) and a DEPLETED cell (phi <= the gate floor) only
        // div(q)<=0. The depleted floor is max(phi_min, phi_ce) -- see the percolation note above.
        if (phi >= phi_max && divq < 0.0) divq = 0.0;
        if (phi <= cf_gate_floor(phi_min, phi_c, phi_cd, (*var.cf_damage)[e]) && divq > 0.0)
            divq = 0.0;

        // Pre-smoothing values for update_porosity's ledger sums (LED_CLIP and LED_OUTFLUX_RAW): summed there, in
        // its one reduction per substep, instead of a reduction + wait here on every sweep.
        (*var.cf_divq_raw)[e]  = divq_raw;
        (*var.cf_divq_clip)[e] = divq;

        (*var.divq)[e] = divq;
    }

    // (2a) ROUTED lower clip: charge the gate's cancelled outflow to the ungated neighbours.
    route_lower_clip(var, phi_min, phi_c, phi_cd, phi_max);

    // (2b) NMD-smooth div(q) (element->node->element average, like compute_edvoldt). div(q) is the
    // volumetric SOURCE for BOTH the pf diffusion term -div(q)/S_f below (1/S_f ~ 1e14 amplifier) and
    // the solid eigenstrain dv_fluid = -div(q)*dt in update_stress. Computed as a raw element gradient
    // it carries the volumetric-strain checkerboard (hourglass) that the solver smooths out of the
    // solid response (edvoldt is already NMD-averaged); un-smoothed it re-injects that mode and,
    // once the porosity wave reaches the free surface (P_s->0), detonates the surface effective
    // stress. It touches only the divergence source, not porosity. Always on: a row-stochastic
    // PSD averaging operator, volume-conservative with its spectrum in
    // [0, 1], so it only REMOVES diffusivity (it cannot violate the dt_cf CFL) and improves the
    // analytic-column accuracy; its cost is the source attenuation at the compaction length when
    // under-resolved.
    // DEV(tried, 2026-07-29): with it off every EVP + pair gate case ran to NaN (doc/dev/compaction-flow.md,
    //   divq-smooth).
    if (param.control.compaction_divq_smooth)
        smooth_elem_field(var, *var.divq, *var.ntmp, *var.etmp);

    // The one-way (percolation) clip acts on the RAW field only (its cancelled outflow routed to
    // the neighbours, route_lower_clip), so the trap is SOFT: the smoother undoes most of it; only
    // k = 0 (no driving) is exact. Never re-clip the SMOOTHED field: an element-wise clip after the
    // smoother re-injects the divergence discontinuity at the 1/S_f amplifier and seeds a pf
    // checkerboard nothing damps.
    // DEV(tried, 2026-09-04): that re-clip ran b2d-evp-frame-demo to NaN at 40.7 kyr (commit "feat:
    //   sealed barrier, Perzyna frame cap, relief valve"; analysis/examples/160-161).

    // Top row: rheology.cxx skips the eigenstrain there and the one-way surface valve
    // (compute_darcy_flux) carries the arriving flux out. Zeroing top-row div(q) here instead
    // breaks sum(div(q)*vol) = 0 and leaks melt.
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
    #ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, psi_ref_n, sref)
    #endif
    #pragma acc parallel loop gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        double c[NDIMS];
        for (int d = 0; d < NDIMS; ++d) c[d] = (*var.coord)[n][d];
        psi_ref_n[n] = sref.pressure(param, c);
    }
}


void update_cf_cfl_guard(const Param& param, Variables& var)
{
    // Outside the band [tol*CF_PT_TOL_GROW, tol], move the factor in use to where the window's
    // worst residual would sit at tol/2: r ~ factor^(n-1), so f_new = f (tol/2 / r)^(1/(n-1)), n the
    // sweep cap (the worst substep ran to it whenever r > tol). At most 2x per refresh, within [1, factor].
    const double r = var.cf_pt_resid_win;
    var.cf_pt_resid_win = 0.0;
    const double f = param.control.compaction_cfl_factor, tol = param.control.compaction_pt_tol;
    if (f <= 1.0 || param.control.compaction_pt_sweeps < 2 || tol <= 0.0) return;
    if (r > tol || (r > 0.0 && r < CF_PT_TOL_GROW * tol)) {
        const int n = std::max(param.control.compaction_pt_sweeps_max, param.control.compaction_pt_sweeps);
        double g = std::pow(0.5 * tol / r, 1.0 / (n - 1));
        g = std::min(2.0, std::max(0.5, g));
        var.cf_cfl_eff = std::min(f, std::max(1.0, g * var.cf_cfl_eff));
    }
    var.cf_cfl_eff_min = std::min(var.cf_cfl_eff_min, var.cf_cfl_eff);
}


// Freeze the substep start the sweeps advance from: pf, the cavitation void, and under the Y&P pair the
// stress DIAGONALS. evolve_pore_pressure advances the stress TRACE, so the substep-start stress is
// restored before each re-sweep (restore_stress_diagonals), letting every sweep refine the SAME
// step. The NDIMS DIAGONALS are saved (not just their mean) so the restore is a plain
// assignment: adding back a correction ds = target - trace(s)/NDIMS returns to the target only
// up to rounding, which reaches P_e through X = P_e_old - K*dvol and breaks the bit-exact
// sweep invariance of the solid row (evolve_pore_pressure's reuse_solid). Only the pair's
// uniform diagonal shift writes stress inside the loop, so the deviator is untouched.
// compute_compaction is SUBSTEP-invariant, so it runs once here instead of once per sweep:
// zeta reads the frozen viscosity and porosity, the P_c relaxation reads the frozen
// edvoldt and bulkm from the same Pc_old, and the P_s it reads is the substep-start trace
// that the restore reproduces exactly.
static void freeze_substep_start(const Param& param, const Variables& var)
{
    copy_elem_field(var, *var.fluid_pressure, *var.cf_pf_start);
    if (param.mat.cavitation)
        copy_elem_field(var, *var.cf_phi_vap, *var.cf_phi_vap_start);   // same freezing rule for the void state
    compute_compaction(param, var, *var.zeta, *var.compaction, *var.pf_target);
    if (param.control.compaction_yp_pair) {
        double_vec& sd_start = *var.cf_stress_start;
        #ifndef ACC
        #pragma omp parallel for default(none) shared(var, sd_start)
        #endif
        #pragma acc parallel loop gang vector async
        for (int e = 0; e < var.nelem; ++e) {
            ConstTensorAccessor s = (*var.stress)[e];
            for (int d = 0; d < NDIMS; ++d) sd_start[e*NDIMS + d] = s[d];
        }
    }
}

// The pair's stress diagonals back to the substep start (see freeze_substep_start).
static void restore_stress_diagonals(const Variables& var)
{
    const double_vec& sd_start = *var.cf_stress_start;
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, sd_start)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        TensorAccessor s = (*var.stress)[e];
        for (int d = 0; d < NDIMS; ++d) s[d] = sd_start[e*NDIMS + d];
    }
}

// ||pf^k - pf^{k-1}||^2 and ||pf^k - pf^0||^2 over the elements; with_ps adds the pair's
// written-back trace P_s against its snapshot (taken before every sweep it is needed for).
static void sweep_residual_sums(const Variables& var, const double_vec& pf, const double_vec& pf_start,
                                bool with_ps, double& num_pf, double& den_pf,
                                double& num_ps, double& den_ps)
{
    const double_vec& pfp = *var.cf_pf_prev;
    const double_vec& psp = *var.cf_ps_prev;
    const double_vec& sd0 = *var.cf_stress_start;   // substep-start diagonals
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, pf, pf_start, pfp, psp, sd0, with_ps) \
        reduction(+:num_pf, den_pf, num_ps, den_ps)
    #endif
    #pragma acc parallel loop gang vector reduction(+:num_pf, den_pf, num_ps, den_ps) async
    for (int e = 0; e < var.nelem; ++e) {
        const double dpf1 = pf[e] - pfp[e],      dpf0 = pf[e] - pf_start[e];
        num_pf += dpf1 * dpf1;  den_pf += dpf0 * dpf0;
        if (with_ps) {
            const double ps_k = -trace((*var.stress)[e]) / NDIMS;
            double tr0 = 0.0;
            for (int d = 0; d < NDIMS; ++d) tr0 += sd0[e*NDIMS + d];
            const double ps_0 = -tr0 / NDIMS;
            const double dps1 = ps_k - psp[e],   dps0 = ps_k - ps_0;
            num_ps += dps1 * dps1;  den_ps += dps0 * dps0;
        }
    }
    #pragma acc wait   // reduction result is read on the host next
}

void cf_coupled_sweeps(const Param& param, const Variables& var)
{
    // One compaction flow (sub)step of the coupled {darcy flux -> compaction -> div q -> pf} sequence,
    // optionally refined by damped fixed-point sweeps (control.compaction_pt_sweeps > 1, omega =
    // control.compaction_pt_relax): the damped pseudo-transient iteration of Rass, Duretz & Podladchikov
    // (2019, GJI 218:1591-1616) at a fixed sweep count. Each sweep re-evaluates the coupled
    // fields at the latest pf iterate but always advances pf FROM the frozen substep-start state
    // (evolve_pore_pressure's pf_base), with P_c from the substep start -- so n sweeps converge
    // the same time step instead of advancing time n times. The pair is supercritical as a
    // one-pass IMEX and needs the converged coupling. update_porosity is NOT called here: the
    // caller advances phi once, with the converged div q.
    const int nsweeps = param.control.compaction_pt_sweeps;
    if (nsweeps <= 1) {   // legacy single pass, bit-exact
        compute_darcy_flux(param, var, *var.darcy_flux, *var.vel_d);
        compute_compaction(param, var, *var.zeta, *var.compaction, *var.pf_target);
        compute_divq(param, var, *var.divq);
        evolve_pore_pressure(param, var, *var.fluid_pressure);
        return;
    }
    PROFILE_RANGE(__FUNCTION__);
    const double omega = param.control.compaction_pt_relax;
    double_vec& pf       = *var.fluid_pressure;
    double_vec& pf_start = *var.cf_pf_start;
    freeze_substep_start(param, var);
    bool yp_pair = param.control.compaction_yp_pair;
    // Residuals: pf^{k-1} is snapshotted before every sweep k >= 1, so the contraction
    // ratio d_k/d_{k-1} of the final two sweeps (sol_mu) comes with the last-sweep residual. The
    // second residual is on the WRITTEN-BACK trace P_s^{k-1} (P_c is frozen for the substep, not
    // part of the iterated fixed point), snapshotted before the final sweep -- before every sweep
    // when that sweep is not known in advance (adaptive).
    // control.compaction_pt_sweeps_max: sweep past nsweeps while the residual is >= the guard's growth band
    // CF_PT_TOL_GROW * compaction_pt_tol, so a stiff substep converges and a quiet one pays nothing extra.
    const int nmax = std::max(param.control.compaction_pt_sweeps_max, nsweeps);
    const bool adaptive = nmax > nsweeps;
    const double r_stop = CF_PT_TOL_GROW * param.control.compaction_pt_tol;
    double d_prev = 0.0, d_cur = 0.0, r_pf = 0.0, r_ps = 0.0;
    int ndone = 0;
    for (int k = 0; k < nmax; ++k) {
        if (k >= 1) {
            copy_elem_field(var, pf, *var.cf_pf_prev);
            if (yp_pair && (adaptive || k == nmax - 1)) {
                double_vec& ps_prev = *var.cf_ps_prev;
                #ifndef ACC
                #pragma omp parallel for default(none) shared(var, ps_prev)
                #endif
                #pragma acc parallel loop gang vector async
                for (int e = 0; e < var.nelem; ++e)
                    ps_prev[e] = -trace((*var.stress)[e]) / NDIMS;
            }
        }
        if (k > 0 && yp_pair)
            restore_stress_diagonals(var);
        compute_darcy_flux(param, var, *var.darcy_flux, *var.vel_d);
        compute_divq(param, var, *var.divq);
        // The damping blend pf^k = (1-omega)*pf^{k-1} + omega*F(pf^{k-1}) lives INSIDE the
        // kernel, so the pair's trace writeback and the stored pf agree (evolve_pore_pressure).
        // The top-row pin is preserved (both terms identical there). The FIRST sweep is
        // undamped: damping k = 0 blends toward the PREVIOUS substep's value and starts behind
        // the single pass; undamped, sweep 0 lands on the single pass and the rest refine it.
        // reuse_solid from the second sweep on: the solid row is substep-invariant (see
        // the note at its guard), so only sweep 0 runs the Newton and the bulk-yield clamp.
        evolve_pore_pressure(param, var, pf, &pf_start, (k == 0) ? 1.0 : omega, /*reuse_solid=*/k > 0);
        if (k >= 1) {
            const bool fixed_last = (k == nmax - 1);
            double num_pf = 0.0, den_pf = 0.0, num_ps = 0.0, den_ps = 0.0;
            sweep_residual_sums(var, pf, pf_start, yp_pair && (adaptive || fixed_last),
                                num_pf, den_pf, num_ps, den_ps);
            d_prev = d_cur;  d_cur = num_pf;
            // r = ||x^k - x^{k-1}|| / ||x^k - x^0||; denominator == 0 reports 0 (no pair: no P_s)
            const double rk_pf = (den_pf > 0.0) ? std::sqrt(num_pf / den_pf) : 0.0;
            const double rk_ps = (den_ps > 0.0) ? std::sqrt(num_ps / den_ps) : 0.0;
            const bool converged = adaptive && k + 1 >= nsweeps && std::max(rk_pf, rk_ps) < r_stop;
            if (fixed_last || converged) {
                r_pf = rk_pf;  r_ps = rk_ps;  ndone = k + 1;
                if (converged) break;
            }
        }
    }
    // Running MAX since the last .compaction frame (the writer resets; const_cast is its precedent).
    Variables& mvar = const_cast<Variables&>(var);
    mvar.cf_nsweeps_max = std::max(var.cf_nsweeps_max, ndone);
    if (r_pf > var.cf_pt_resid_pf)   // the contraction ratio of the frame's worst substep
        mvar.cf_mu_rmax = (ndone >= 3 && d_prev > 0.0) ? std::sqrt(d_cur / d_prev) : -1.0;
    mvar.cf_pt_resid_pf = std::max(var.cf_pt_resid_pf, r_pf);
    mvar.cf_pt_resid_ps = std::max(var.cf_pt_resid_ps, r_ps);
    mvar.cf_pt_resid_win = std::max({var.cf_pt_resid_win, r_pf, r_ps});
}


// Anderson weights over the history ord[0..nv-1] (ring slots, oldest first; ord[nv-1] = the newest
// iterate): gamma minimizes ||f_k - sum_a gamma_a (f_{a+1} - f_a)|| (Walker & Ni 2011), through the
// normal equations of the differences built from the raw residual Gram G, by Cholesky with the NEWEST
// difference first. The first pivot below CF_AA_DROP of its diagonal drops that column and every
// older one (a near-collinear history). alpha (per history entry, summing to 1) gives
// x_{k+1} = sum_i alpha_i g_i.
static void anderson_weights(const double G[][CF_AA_SLOTS], const int ord[], int nv, double alpha[])
{
    const int nd = nv - 1, k = ord[nd];
    double A[CF_AA_DEPTH][CF_AA_DEPTH], R[CF_AA_DEPTH][CF_AA_DEPTH], y[CF_AA_DEPTH];
    for (int p = 0; p < nd; ++p) {   // column p = the difference f_{a+1} - f_a, a = nd-1-p
        const int p0 = ord[nd - 1 - p], p1 = ord[nd - p];
        y[p] = G[p1][k] - G[p0][k];
        for (int q = 0; q < nd; ++q) {
            const int q0 = ord[nd - 1 - q], q1 = ord[nd - q];
            A[p][q] = G[p1][q1] - G[p1][q0] - G[p0][q1] + G[p0][q0];
        }
    }
    int keep = nd;
    for (int p = 0; p < nd; ++p) {
        double v = A[p][p];
        for (int i = 0; i < p; ++i) v -= R[i][p] * R[i][p];
        if (!(v > CF_AA_DROP * A[p][p])) { keep = p; break; }
        R[p][p] = std::sqrt(v);
        for (int q = p + 1; q < nd; ++q) {
            double w = A[p][q];
            for (int i = 0; i < p; ++i) w -= R[i][p] * R[i][q];
            R[p][q] = w / R[p][p];
        }
    }
    for (int p = 0; p < keep; ++p) {         // R^T z = y, in place
        for (int i = 0; i < p; ++i) y[p] -= R[i][p] * y[i];
        y[p] /= R[p][p];
    }
    for (int p = keep - 1; p >= 0; --p) {    // R gamma = z, in place
        for (int q = p + 1; q < keep; ++q) y[p] -= R[p][q] * y[q];
        y[p] /= R[p][p];
    }
    // gamma_a = y[nd-1-a] where kept, else 0; the coefficient of g_i is [i == nd] + gamma_i - gamma_{i-1}.
    for (int i = 0; i <= nd; ++i) {
        const double g_i  = (i < nd && nd - 1 - i < keep) ? y[nd - 1 - i] : 0.0;
        const double g_im = (i > 0 && nd - i < keep) ? y[nd - i] : 0.0;
        alpha[i] = (i == nd ? 1.0 : 0.0) + g_i - g_im;
    }
}

// ONE backward-Euler substep of the pair's pf row (control.compaction_pressure_solver = anderson): Anderson acceleration
// of the sweep map F(x) = pf after {darcy flux -> div q -> evolve} at the iterate x, from the frozen
// substep start -- the map the Picard sweeps iterate. F is evaluated UNDAMPED, so the accepted state is
// a plain sweep image (pf, trace writeback, void and flags consistent); the mixing beta = 1/(1 + dt/
// dt_diff) damps the update instead (the pointwise bound over-estimates the spectral radius, so the
// damped map contracts; analysis/examples/289). Stops at ||F(x_k) - x_k|| < compaction_pt_tol/4 of
// ||F(x_k) - pf_start||, k >= 1. After control.compaction_aa_maxit evaluations, or on a non-finite residual, the
// substep start is restored (pf, void, stress diagonals, compaction) and false is returned.
static bool cf_anderson_sweeps(const Param& param, const Variables& var)
{
    PROFILE_RANGE(__FUNCTION__);
    double_vec& pf = *var.fluid_pressure;
    const double_vec& pf_start = *var.cf_pf_start;
    double_vec& xk = *var.cf_aa_x;
    double_vec& hist = *var.cf_aa_hist;   // f slots 0..CF_AA_SLOTS-1, then the damped images g = x + beta*f
    copy_elem_field(var, *var.compaction, *var.cf_aa_pc0);   // compute_compaction advances it
    copy_node_field(var, *var.phi_n, *var.cf_aa_phin0);      // every darcy pass rewrites it
    freeze_substep_start(param, var);
    const double dt_diff = var.dt_cf_diff;
    double beta = (dt_diff < std::numeric_limits<double>::max()) ? 1.0 / (1.0 + var.dt / dt_diff) : 1.0;
    const double r_stop = CF_PT_TOL_GROW * param.control.compaction_pt_tol;
    const int maxit = param.control.compaction_aa_maxit;
    std::size_t ne = var.nelem;                         // non-const: named in shared() (gcc 8)
    std::size_t gofs = std::size_t(CF_AA_SLOTS) * ne;  // first g slot
    double gram[CF_AA_SLOTS][CF_AA_SLOTS], alpha[CF_AA_SLOTS], wslot[CF_AA_SLOTS];
    int ord[CF_AA_SLOTS];
    double r = 0.0;
    bool ok = false;
    int k = 0;
    for (; k < maxit; ++k) {
        int s = k % CF_AA_SLOTS, nv = std::min(k + 1, CF_AA_SLOTS);
        if (k > 0)
            restore_stress_diagonals(var);
        compute_darcy_flux(param, var, *var.darcy_flux, *var.vel_d);
        compute_divq(param, var, *var.divq);
        evolve_pore_pressure(param, var, pf, &pf_start, 1.0, /*reuse_solid=*/k > 0);
        // f_k = F(x_k) - x_k into slot s and g_k into its image slot; the Gram row <f_k, f_j> over the
        // nv filled slots (named scalars: device reductions); dz = ||F(x_k) - pf_start||^2.
        const double_vec& x = (k == 0) ? pf_start : xk;
        static_assert(CF_AA_SLOTS == 11, "the Gram row below names one reduction per slot");
#ifdef ACC
        double d0 = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0, d4 = 0.0, d5 = 0.0, d6 = 0.0, d7 = 0.0,
               d8 = 0.0, d9 = 0.0, d10 = 0.0, dz = 0.0;
        #pragma acc parallel loop gang vector reduction(+:d0, d1, d2, d3, d4, d5, d6, d7, d8, d9, d10, dz) async
        for (std::size_t e = 0; e < ne; ++e) {
            const double fe = pf[e] - x[e];
            hist[s*ne + e] = fe;
            hist[gofs + s*ne + e] = x[e] + beta * fe;
            const double dze = pf[e] - pf_start[e];
            dz += dze * dze;
            d0 += fe * hist[e];
            if (nv > 1) d1 += fe * hist[ne + e];
            if (nv > 2) d2 += fe * hist[2*ne + e];
            if (nv > 3) d3 += fe * hist[3*ne + e];
            if (nv > 4) d4 += fe * hist[4*ne + e];
            if (nv > 5) d5 += fe * hist[5*ne + e];
            if (nv > 6) d6 += fe * hist[6*ne + e];
            if (nv > 7) d7 += fe * hist[7*ne + e];
            if (nv > 8) d8 += fe * hist[8*ne + e];
            if (nv > 9) d9 += fe * hist[9*ne + e];
            if (nv > 10) d10 += fe * hist[10*ne + e];
        }
        #pragma acc wait   // the Gram row is read on the host next
        const double drow[CF_AA_SLOTS] = {d0, d1, d2, d3, d4, d5, d6, d7, d8, d9, d10};
#else
        // Host: fixed element blocks, each summed in element order, then the block sums in block order,
        // so the row has the same bits at any thread count and under any OpenMP runtime. A reduction
        // clause leaves the combine order to the runtime (libgomp adds the thread partials in arrival
        // order), and through the weights the row sets the next iterate. The block body is the device
        // loop's, line for line (named scalars stay in registers): keep the two in step.
        double part[CF_AA_NBLK][CF_AA_SLOTS + 1];
        #pragma omp parallel for default(none) shared(pf, pf_start, x, hist, s, nv, ne, gofs, beta, part)
        for (int b = 0; b < CF_AA_NBLK; ++b) {
            const std::size_t e0 = ne * b / CF_AA_NBLK, e1 = ne * (b + 1) / CF_AA_NBLK;
            double d0 = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0, d4 = 0.0, d5 = 0.0, d6 = 0.0, d7 = 0.0,
                   d8 = 0.0, d9 = 0.0, d10 = 0.0, dz = 0.0;
            for (std::size_t e = e0; e < e1; ++e) {
                const double fe = pf[e] - x[e];
                hist[s*ne + e] = fe;
                hist[gofs + s*ne + e] = x[e] + beta * fe;
                const double dze = pf[e] - pf_start[e];
                dz += dze * dze;
                d0 += fe * hist[e];
                if (nv > 1) d1 += fe * hist[ne + e];
                if (nv > 2) d2 += fe * hist[2*ne + e];
                if (nv > 3) d3 += fe * hist[3*ne + e];
                if (nv > 4) d4 += fe * hist[4*ne + e];
                if (nv > 5) d5 += fe * hist[5*ne + e];
                if (nv > 6) d6 += fe * hist[6*ne + e];
                if (nv > 7) d7 += fe * hist[7*ne + e];
                if (nv > 8) d8 += fe * hist[8*ne + e];
                if (nv > 9) d9 += fe * hist[9*ne + e];
                if (nv > 10) d10 += fe * hist[10*ne + e];
            }
            const double sum[CF_AA_SLOTS + 1] = {d0, d1, d2, d3, d4, d5, d6, d7, d8, d9, d10, dz};
            for (int j = 0; j <= CF_AA_SLOTS; ++j) part[b][j] = sum[j];
        }
        double drow[CF_AA_SLOTS + 1] = {};   // the Gram row, then dz
        for (int b = 0; b < CF_AA_NBLK; ++b) {
            for (int j = 0; j <= CF_AA_SLOTS; ++j) drow[j] += part[b][j];
        }
        const double dz = drow[CF_AA_SLOTS];
#endif
        for (int j = 0; j < nv; ++j) gram[s][j] = gram[j][s] = drow[j];
        if (!std::isfinite(gram[s][s]) || !std::isfinite(dz)) break;   // a non-finite map value
        r = (dz > 0.0) ? std::sqrt(gram[s][s] / dz) : 0.0;
        if (k >= 1 && r < r_stop) { ok = true; break; }
        if (k + 1 == maxit) break;
        for (int i = 0; i < nv; ++i) ord[i] = (s - nv + 1 + i + CF_AA_SLOTS) % CF_AA_SLOTS;
        anderson_weights(gram, ord, nv, alpha);
        for (int j = 0; j < CF_AA_SLOTS; ++j) wslot[j] = 0.0;
        for (int i = 0; i < nv; ++i) wslot[ord[i]] = alpha[i];
        // x_{k+1} = sum_j w_j g_j: the next iterate, in pf (read by the next map evaluation) and xk.
        #ifndef ACC
        #pragma omp parallel for default(none) shared(pf, xk, hist, wslot, nv, ne, gofs)
        #endif
        #pragma acc parallel loop gang vector async copyin(wslot[0:CF_AA_SLOTS])
        for (std::size_t e = 0; e < ne; ++e) {
            double xe = 0.0;
            #pragma acc loop seq
            for (int j = 0; j < nv; ++j) xe += wslot[j] * hist[gofs + j*ne + e];
            pf[e] = xe;
            xk[e] = xe;
        }
    }
    // Running MAX since the last .compaction frame (the writer resets; const_cast is its precedent).
    Variables& mvar = const_cast<Variables&>(var);
    mvar.cf_nsweeps_max = std::max(var.cf_nsweeps_max, k + 1);   // map evaluations
    // The work totals (never reset) and the status line's max (it folds and clears it).
    mvar.cf_aa_iters_total += k + 1;
    ++mvar.cf_aa_solves_total;
    mvar.cf_aa_iters_pending_max = std::max(var.cf_aa_iters_pending_max, k + 1);
    if (ok && r > var.cf_pt_resid_pf) {
        mvar.cf_pt_resid_pf = r;
        mvar.cf_mu_rmax = -1.0;   // no sweep contraction ratio on this path
    }
    if (!ok) {
        copy_elem_field(var, pf_start, pf);
        if (param.mat.cavitation)
            copy_elem_field(var, *var.cf_phi_vap_start, *var.cf_phi_vap);
        restore_stress_diagonals(var);
        copy_elem_field(var, *var.cf_aa_pc0, *var.compaction);
        copy_node_field(var, *var.cf_aa_phin0, *var.phi_n);
    }
    return ok;
}

// Substeps that keep each one 10% under the bound dt_lim: ceil(dt/(0.9 dt_lim)), 1 without a bound.
static int cf_substep_need(double dt, double dt_lim)
{
    if (!(dt_lim > 0.0 && dt_lim < std::numeric_limits<double>::max())) return 1;
    const double n = std::ceil(dt / (0.9 * dt_lim));
    // The int conversion is undefined past INT_MAX. Dies even under compaction_substep_max > 1 (chosen: such a
    // demand is ~1e6x any cap, a configuration error rather than a step to truncate).
    if (!(n <= std::numeric_limits<int>::max())) {
        die_error(EXIT_RUNTIME_RESOURCE, "the compaction-flow subcycle needs ", n, " substeps (dt ", dt,
                  " s against a substep bound of ", dt_lim, " s): check control.compaction_dphi_frac x the background "
                  "porosity and the pf CFL.");
    }
    return n < 1 ? 1 : static_cast<int>(n);
}

// The main loop's substep count: cf_substep_need, 1 under control.compaction_substep_max = 1, capped by
// compaction_substep_max > 1.
int cf_substep_count(const Param& param, Variables& var, double dt, double dt_lim)
{
    if (param.control.compaction_substep_max == 1)
        return 1;
    int nsub = cf_substep_need(dt, dt_lim);
    // Cap truncation must be OBSERVABLE: a pinned nsub silently runs the pf row above its
    // own bound. Log the uncapped demand (.compaction sol_nsub_demand_fmax column) and warn once.
    if (nsub > var.cf_nsub_demand) var.cf_nsub_demand = nsub;
    if (param.control.compaction_substep_max > 1 && nsub > param.control.compaction_substep_max) {
        if (!var.cf_nsub_cap_warned) {
            std::cerr << "Warning: compaction_substep_max = " << param.control.compaction_substep_max
                      << " truncates the compaction-flow subcycle (demand " << nsub << " at step " << var.steps
                      << ") -- each substep now exceeds its bound (the pf CFL or porosity rate). Watch the "
                      << ".compaction sol_nsub_demand_fmax column; raise control.compaction_substep_max to honor it.\n";
            var.cf_nsub_cap_warned = true;
        }
        nsub = param.control.compaction_substep_max;
    }
    return nsub;
}

// The compaction flow (sub)cycle of one mechanical step: nsub substeps of {pf solve, porosity transport}, the
// regularization once at the full dt, div q averaged over the substeps. The pf solve is the Picard
// sweeps (cf_coupled_sweeps) or one Anderson solve.
void cf_subcycle(const Param& param, Variables& var, int nsub)
{
    const bool aa = param.control.compaction_pressure_solver == cf_pf_anderson;
    if (!aa && nsub == 1) {
        // Single-pass path (legacy, bit-identical): one sweep, then the full-dt porosity update.
        // cf_coupled_sweeps = the {flux -> compaction -> divq -> pf} sequence, with
        // damped fixed-point refinement when control.compaction_pt_sweeps > 1.
        cf_coupled_sweeps(param, var);
        update_porosity(param, var, *var.porosity);
        return;
    }
    const double dt_full = var.dt;
    double_vec& divq_avg = *var.divq_avg;
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, divq_avg)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) divq_avg[e] = 0.0;
    for (int s = 0; s < nsub; ++s) {
        var.dt = dt_full / nsub;   // every compaction-flow kernel reads var.dt internally
        // Anderson: one backward-Euler solve; a substep it cannot converge is redone by the sweeps
        // in m sub-substeps at their own bound, each weighted 1/m in the average. m is not capped by
        // compaction_substep_max (that cap is tied to the Picard dt only through compute_dt's ceiling);
        // it is <= ceil(compaction_aa_max_cfl) when the cap is set.
        const bool solved = aa && cf_anderson_sweeps(param, var);
        int m = 1;
        if (aa && !solved) {
            ++var.cf_aa_nfallback;
            m = cf_substep_need(var.dt, var.dt_cf);
            var.dt /= m;
            ++var.cf_aa_fallback_total;
            var.cf_aa_fb_substeps_total += m;
        }
        double w = 1.0 / m;   // 1 exactly on the Picard path: the sum stays bit-identical
        for (int j = 0; j < m; ++j) {
            if (!solved)
                cf_coupled_sweeps(param, var);   // last substep wins
            // Transport stages only; the once-per-mechanical-step stage (advective-
            // volume attribution) runs below with the full dt.
            update_porosity(param, var, *var.porosity, PHI_TRANSPORT);
            #ifndef ACC
            #pragma omp parallel for default(none) shared(var, divq_avg, w)
            #endif
            #pragma acc parallel loop gang vector async
            for (int e = 0; e < var.nelem; ++e)
                divq_avg[e] += w * (*var.divq)[e];
        }
    }
    var.dt = dt_full;
    update_porosity(param, var, *var.porosity, PHI_REGULARIZE);
    double inv_nsub = 1.0 / nsub;
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, divq_avg, inv_nsub)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e)
        (*var.divq)[e] = divq_avg[e] * inv_nsub;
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
    double beta_f = cf_beta_f(param);
    double dt = var.dt;
    double phi_st = cf_storage_phi_floor(param, CF_PHI_EPS);   // non-const: named in shared() (gcc-8)
    #ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, fluid_pressure, beta_f, dt, phi_st)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        if ((*var.is_top_elem)[e]) continue;
        // M is the PHYSICAL Biot modulus = 1/(constant-strain storage); an alpha^2/K term does
        // not belong in M. Raw phi, pair storage, floored by cf_storage_phi_floor -- the same
        // convention as compute_mass's K_u companion.
        const double phi = std::max((*var.porosity)[e], phi_st);
        const double M_e = 1.0 / cf_storage_pair(phi, beta_f,
                                                  var.mat->alpha_biot(e),
                                                  var.mat->beta_mineral(e));
        fluid_pressure[e] += -M_e * (*var.edvoldt)[e] * dt;
    }
}


void apply_fixed_stress_rate(const Param& param, const Variables& var,
                             double_vec& fluid_pressure, double_vec& ps_old)
{
    // Fixed-stress RATE-form coupling (control.compaction_fixed_stress = c > 0;
    // doc/dev/compaction-flow-yp-pair.md). Once per MECHANICAL step, full dt:
    //   dpf = (alpha/(K*S_eff)) * (P_s - ps_old),   S_eff = S_f + c*alpha^2/K,  alpha = 1,
    // then ps_old := P_s. The classic fixed-stress split (Kim, Tchelepi & Juanes 2011, CMAME
    // 200:1591-1606; contraction for c >= 1/2: Mikelic & Wheeler 2013, Comput. Geosci. 17:455-461).
    // The fluid sees only the CHANGE of the mean stress -- genuine dynamic loading (topography,
    // tides, the wave's own pressure) passes through; standing elastic imprints are invisible; the
    // split is unconditionally contractive (lambda = (1-g/2)/(1+g/2)). evolve_pore_pressure and the
    // dt_cf CFL (geometry.cxx) use the same S_eff. Reads the post-NMD stress of THIS step; ps_old
    // is checkpointed, and refilled at init, after every remesh and on a restart whose frame
    // lacks it. Top row skipped: the pf pin owns it.
    double c_fs = param.control.compaction_fixed_stress;
    if (c_fs <= 0.0) return;
    PROFILE_RANGE(__FUNCTION__);
    double beta_f = cf_beta_f(param);
    #ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, fluid_pressure, ps_old, c_fs, beta_f)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        const double P_s = -trace((*var.stress)[e]) / NDIMS;
        if ((*var.is_top_elem)[e]) { ps_old[e] = P_s; continue; }
        const double K_e = var.mat->bulkm(e);
        const double phi = (*var.porosity)[e];
        // Constant-strain storage + ONE stabilizer (the 1/K-class term once).
        const double S_eff = cf_storage_fixed_stress(phi, beta_f, var.mat->alpha_biot(e),
                                                      var.mat->beta_mineral(e), K_e, c_fs);
        fluid_pressure[e] += (P_s - ps_old[e]) / (K_e * S_eff);
        ps_old[e] = P_s;
    }
}


// Plastic-dilatancy porosity source RATE (mat.dilatancy_porosity_coeff; Stage C3 of
// doc/dev/compaction-flow-yp-pair.md -- Hegyi et al. 2026, Seismica 5(1), Eq. 4):
//   rate = 2 * D_eff * (delta_plstrain/dt) * (1 - phi)   [1/s],
//   D_eff = D * max(0, 1 - phi/phi_lim)                   (critical-state ramp)
// Built ONCE per mechanical step, after update_stress wrote this step's delta_plstrain and
// BEFORE the compaction flow (sub)steps consume it: update_porosity integrates rate*dt_sub into phi and
// evolve_pore_pressure applies the conjugate suction -rate*dt_sub/S_f in the SAME substeps
// (mass consistency: the created pore volume decompresses the fluid that fills it; the
// suction is also the stabilizing feedback). The source is intrinsically rate-bounded by
// the plastic strain increment -- the property that makes it stable where C1's unbounded
// clip-residual dump was not (see the negative result in the pair kernel below).
//
// HEALTH METRIC (returned; the caller accumulates it into var.cf_lam_dil_max for the .compaction
// lam_dil_max column). Per element, one step's demand measured against the compaction
// pressure scale p* = (rho_s - rho_f)*g*delta_c:
//   Lambda_dil = dphi_pl / (S_f * p*),   dphi_pl = rate*dt = 2*D_eff*(1-phi)*delta_plstrain
// -- i.e. the conjugate pf suction this step would inject, in units of p*. dt cancels out of
// dphi_pl, so this is a property of the step's yielding, not of the step length.
// This REPLACES a stderr warning on the bare delta_plstrain against the PRD's ~1e-5/step
// line (doc/dev/compaction-flow-yp-pair.md). Two reasons it had to go:
//   - Blind to D. dphi_pl scales as D*delta_plstrain, and D spans 1e-4..1e-2 across the
//     acceptance ladder. The two v2 failures sat at the SAME delta_plstrain (1.08e-4 and
//     1.01e-4, early-window p99) yet died 4x apart (16.9 vs 4.0 kyr), while the survivor was
//     only 7x lower -- the bare increment carries no ordering. In Lambda_dil the same three
//     runs read 5.8e-4 / 4.4e-2 / 4.1e-1: monotone in severity, with the survivor two decades
//     clear (analysis/examples/52_c3_dilatancy_guard_metric.py).
//   - It flooded. ~240k lines across 20 benchmark logs, one per mechanical step, exactly the
//     failure mode already fixed for the melt-advection Peclet. Health metrics belong in the
//     .compaction log beside n_bulk_yield / dc_h_min / pe_max.
// The per-substep increment is BOUNDED ELSEWHERE and enforced, not advised: compute_dt folds
// this demand rate into the control.compaction_dphi_frac porosity-rate cap (geometry.cxx), which
// input.cxx makes mandatory whenever dilatancy_porosity_coeff > 0. Lambda_dil is therefore telemetry
// for a bound that already holds, not the bound itself. Note it is the UNDAMPED scale: the
// realized kick is further reduced by the pair's 1/(1+r_b) and by the supply fraction g_fill.
double compute_dilatancy_source(const Param& param, const Variables& var, double_vec& rate)
{
    double D = param.mat.dilatancy_porosity_coeff;
    if (D <= 0.0) return 0.0;
    PROFILE_RANGE(__FUNCTION__);
    double phi_lim = param.mat.dilatancy_porosity_limit;
    double dt = var.dt;   // the MECHANICAL dt (called before the subcycle divides it)
    // Compaction pressure scale p* for the Lambda_dil metric -- the SAME reference-material
    // expression the C1 Lambda_Y echo (dynearthsol.cxx) and the C2 sigmoid width use, so the
    // three channeling diagnostics are on one scale. 0 when delta_c is unavailable, which
    // switches the metric off (reported as 0) rather than dividing by zero.
    const int mref = (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat)
                   ? param.mat.mattype_ref : 0;
    // |drho| for the same reason as dw_lam (run-3 R3A-3): p* is a pressure SCALE.
    const double p_star = std::abs(param.mat.rho0[mref] - cf_rho_f(param))
                        * param.control.gravity * var.delta_c_bg;
    double inv_p_star = (p_star > 0.0) ? 1.0 / p_star : 0.0;
    double beta_f = cf_beta_f(param);
    bool yp_pair = param.control.compaction_yp_pair; // run-3 A3: Lambda_dil's storage per MODE
    double phi_st = cf_storage_phi_floor(param, 0.0);   // raw phi unless rock melting; shared() (gcc-8)
    // This builds the UNGATED demand rate; the SUPPLY limit is applied IMPLICITLY inside
    // the pf update (evolve_pore_pressure): pf = C - A*g_fill(pf) with g_fill ramping to 0
    // at the fluid hydrostatic head, solved in closed form per element -- the suction can
    // never pull pf below the head no matter how large the demand, and the phi source uses
    // the SAME g_fill (var.cf_dphi_pl_eff), so the bookkeeping stays exactly two-sided.
    // (C3 v2, 2026-07-28: the v1 explicit per-substep kick + step-start gate detonated --
    // see the negative-result notes in parameters.hpp.)
    // TOP ROW EXCLUDED (v1 BUG): apply_pf_top_bc re-pins the surface pf after every update,
    // erasing the suction there while the phi source persisted -- one-sided fluid creation
    // exactly where the effective-stress shift makes the pinned surface row tensile-yield
    // every step at low cohesion. Consistent with the pair/eigenstrain/drain top-row rules.
    double lam_max = 0.0;
    #ifndef ACC
    #pragma omp parallel for default(none) \
        shared(param, var, rate, phi_lim, dt, D, inv_p_star, beta_f, yp_pair, phi_st) \
        reduction(max:lam_max)
    #endif
    #pragma acc parallel loop gang vector reduction(max:lam_max) async
    for (int e = 0; e < var.nelem; ++e) {
        if ((*var.is_top_elem)[e]) { rate[e] = 0.0; continue; }
        const double dgamma = (*var.delta_plstrain)[e];
        if (dgamma <= 0.0) { rate[e] = 0.0; continue; }
        const double phi = (*var.porosity)[e];
        const double ramp = 1.0 - phi / phi_lim;
        if (ramp <= 0.0) { rate[e] = 0.0; continue; }
        rate[e] = 2.0 * D * ramp * (dgamma / dt) * (1.0 - phi);
        // dphi_pl = rate*dt with dt cancelled; S_f on the element's OWN raw phi, the same phi
        // the rate above uses (floored under rock melting, as in the row).
        const double dphi_pl = 2.0 * D * ramp * (1.0 - phi) * dgamma;
        // Run-3 A3: the storage must follow the MODE the pf row will actually use
        // (Lambda_dil measures the suction this dphi would inject through 1/S_f), or the
        // metric misreports legacy runs by 1 + 1/(K*phi*beta_f). Mirrors the kernel's
        // per-mode selection in evolve_pore_pressure.
        const double S_dil = yp_pair
            ? cf_storage_pair(std::max(phi, phi_st), beta_f, var.mat->alpha_biot(e),
                               var.mat->beta_mineral(e))
            : cf_storage_legacy(phi, beta_f, var.mat->alpha_biot(e),
                                 var.mat->bulkm(e));
        const double lam = dphi_pl * inv_p_star / S_dil;
        if (lam > lam_max) lam_max = lam;
    }
    #pragma acc wait   // reduction result is read on the host next
    return lam_max;
}


// Plastic damage D (mat.damage_strain_scale; doc/dev/compaction-flow-transport.md):
//   D <- 1 - (1 - D * exp(-dt/tau_h)) * exp(-delta_plstrain/eps_D)
// heals over tau_h, then grows with this step's plastic strain increment. Each factor is exact,
// so D stays in [0, 1] at any dt, and D <= 1 - exp(-plstrain/eps_D) except on surface elements,
// where surface_plstrain_diffusion decays plstrain on its own half-life (deposition dilutes both).
void update_cf_damage(const Param& param, const Variables& var)
{
    if (param.mat.damage_strain_scale <= 0.0) return;
    double heal = std::exp(-var.dt / (param.mat.damage_heal_time_in_yr * YEAR2SEC));
    double inv_eps = 1.0 / param.mat.damage_strain_scale;
    double_vec& dmg = *var.cf_damage;
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, dmg, heal, inv_eps)
    #endif
    #pragma acc parallel loop gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        dmg[e] = 1.0 - (1.0 - dmg[e] * heal) * std::exp(-(*var.delta_plstrain)[e] * inv_eps);
    }
}


// Resolve the prescribed solid<->fluid conversion point source (fluid_source.gaussian_*; Stage A
// of doc/dev/compaction-flow-melting.md) to absolute geometry plus the model-time gate. Every
// consumer -- the porosity source (update_porosity), the conjugate pf source
// (evolve_pore_pressure) and the compaction_dphi_frac dt cap (compute_dt) -- builds through this
// ONE function so all three evaluate the same field. Fractions follow the porosity_blob /
// weakzone conventions: x/y as fractions of the mesh lengths, z measured from the BOTTOM.
// The center is Eulerian (fixed in space): the source models a stationary heat anomaly,
// not a material blob.
CfMeltSrc cf_melt_src_setup(const Param& param, double time)
{
    CfMeltSrc s;
    const double rate = param.bc.gaussian_rate;
    if (rate == 0.0) return s;
    if (time < param.bc.gaussian_start_in_yr * YEAR2SEC ||
        time >= param.bc.gaussian_end_in_yr * YEAR2SEC) return s;
    const double sigma = param.bc.gaussian_radius * param.mesh.zlength;
    s.on = true;
    s.rate = rate;
    s.inv_2r2 = 1.0 / (2.0 * sigma * sigma);
    s.xc[0] = param.bc.gaussian_x * param.mesh.xlength;
#ifdef THREED
    s.xc[1] = param.bc.gaussian_y * param.mesh.ylength;
#endif
    s.xc[NDIMS-1] = (param.bc.gaussian_z - 1.0) * param.mesh.zlength;
    return s;
}




// Exact per-element solve of the pair's effective pressure under decompaction weakening
// (the sigmoid g itself is cf_decomp_g in compaction_flow.hpp, shared with the .compaction writer).
// (doc/dev/compaction-flow-yp-pair.md). With zeta_eff = zeta*g(P_e) the pair's
// closed form becomes the scalar equation
//   f(P) = P + (r0/g(P))*(P - P_y) - X = 0,     r0 = K*dt/((1-phi)*zeta)
// (P_y = 0 unclamped; the bulk-yield overstress datum when clamped). At datum P_y = 0,
// f is strictly increasing: the g' term is bounded by max_x x*sech^2(x) = 0.4477 (at
// x = 0.7717) times a factor < 1, so it never overcomes the +1. With a NEGATIVE datum the
// bound grows linearly in |P_y|/lam (sup ~ 0.79 at -0.5*lam, ~ 1.2 at -lam, ~ 2.8 at
// -2.75*lam): monotonicity -- hence root UNIQUENESS -- is only guaranteed for P_y >~ -0.7*lam.
// The band's datum is floored at 0; the bulk-yield tensile datum can go below. The bracketed
// bisection safeguard still converges to A root inside [P_strong, P_weak]. Bracketed Newton,
// deterministic strong-zeta seed (no warm-start state, so restarts stay deterministic). Solved
// fresh inside every sweep: never lag g one sweep behind (lag gain ~ ln(R)/2 gives a bounded pf
// 2-cycle for R > ~40; with fixed sweeps, not PT loops to tolerance, the solve must be exact).
// DEV(open, 2026-08-09): no repair yet for a bulk-yield tensile datum below ~-0.7*lam; the
//   CF_EV_NONMONO counter only reports it (commit "fix: review run 2, R1-R5: pair mass, delta_c,
//   convention tag").
#pragma acc routine seq
static double decomp_pe_solve(double X, double r0, double P_y, double invR, double lam,
                              bool* conv = nullptr, bool* monotone = nullptr)
{
    const double P_strong = (X + r0 * P_y) / (1.0 + r0);            // g = 1
    const double P_weak   = (X + (r0/invR) * P_y) / (1.0 + r0/invR); // g = 1/R
    double lo = std::min(P_strong, P_weak), hi = std::max(P_strong, P_weak);
    // The Newton loop NARROWS lo/hi; the multi-rootness scan below must use the ORIGINAL
    // bracket (scanning the tightened one would only ever see the single root it closed on).
    const double lo0 = lo, hi0 = hi;
    double P = P_strong;
    const double ftol = 1.0e-12 * (std::fabs(X) + lam);
    // Report convergence: ok = the residual test passed; a stagnation exit (Pn == P) without
    // it counts as NOT converged (x-stagnation can sit on the non-monotone side's flat spot
    // when the datum is below ~-0.7*lam; see the header note).
    bool ok = false;
    for (int it = 0; it < 40; ++it) {
        const double t  = std::tanh(-P / lam);
        const double g  = 1.0 + 0.5 * (invR - 1.0) * (1.0 + t);
        const double rg = r0 / g;
        const double f  = P + rg * (P - P_y) - X;
        if (std::fabs(f) <= ftol) { ok = true; break; }
        if (f > 0.0) hi = P; else lo = P;
        const double gp = (1.0 - invR) * (1.0 - t * t) / (2.0 * lam);
        const double fp = 1.0 + rg - (P - P_y) * r0 * gp / (g * g);
        double Pn = P - f / fp;
        if (!(Pn > lo && Pn < hi)) Pn = 0.5 * (lo + hi);   // bisection safeguard
        if (Pn == P) break;
        P = Pn;
    }
    if (conv) *conv = ok;
    // Non-uniqueness test. f' at the RETURNED root cannot detect it: the bracketed Newton with
    // the sign-update safeguard always converges to an OUTER root of the S-curve, where f' > 0 by
    // construction (the middle root, the only one with f' < 0, repels). Count the sign changes of
    // f on the bracket instead: ONE for a unique root, three for three. NSCAN is small (per
    // element per (sub)step, after ~40 Newton evaluations), so close root pairs can be missed:
    // a CONSERVATIVE detector (false negatives possible, false positives not).
    if (monotone) {
        // EXACT short-circuit: for a NON-NEGATIVE datum f'(P) > 0 everywhere (for P < P_y the
        // -(P-P_y)*r0*g'/g^2 term is positive; for P > P_y >= 0 it is bounded by the P_y = 0 case,
        // whose sup is 0.4477*r0*(1-invR)/(2 g^2) < 1 + r0/g), so f is strictly increasing and the
        // scan below can count at most ONE sign change. Skipping it is bit-identical, including
        // the health counter.
        if (P_y >= 0.0) { *monotone = true; }
        else {
        const int NSCAN = 12;
        int changes = 0;
        double f_prev = 0.0;
        for (int i = 0; i <= NSCAN; ++i) {
            const double Pi = lo0 + (hi0 - lo0) * (double(i) / NSCAN);
            const double ti = std::tanh(-Pi / lam);
            const double gi = 1.0 + 0.5 * (invR - 1.0) * (1.0 + ti);
            const double fi = Pi + (r0 / gi) * (Pi - P_y) - X;
            if (i > 0 && ((fi > 0.0) != (f_prev > 0.0))) ++changes;
            f_prev = fi;
        }
        *monotone = (changes <= 1);
        }
    }
    return P;
}


// Pore-pressure step (prototype PORE PRESSURE EVOLUTION block), in place on fluid_pressure. Legacy row:
//   dP_f/dt = -div(q)/S_f + (Pf_target - P_f)/tau,   tau = S_f*zeta,
// div(q) explicit (dt_cf CFL), the relaxation backward Euler. Pair (control.compaction_yp_pair): the Y&P
// solid row and fluid row with the conjugate exchange, and the stress-trace writeback (the
// convention note in the pair branch). pf_base: advance FROM this frozen state (PT sweeps) instead
// of fluid_pressure. omega: the sweep damping, applied INSIDE the kernel so the writeback and the stored
// pf are the same value. reuse_solid: reload the substep-invariant solid row. Health flags go to
// var.cf_ev_flag (CF_EV_*), counted by update_porosity.
//
// Not inlined, so the NVTX range of evolve_pore_pressure stays out of the host function that holds
// this kernel. With an NVTX call there, nvc++ 26.5 gives the kernel extra arguments and other
// device code, and two nprof runs of the same binary then differ.
// DEV(open, 2026-12-03): the cause inside nvc++ is not located (an async read of the host frame
//   is ruled out); commit "refactor(compaction): open the compaction-flow NVTX ranges with PROFILE_RANGE".
__attribute__((noinline))
static void evolve_pore_pressure_body(const Param& param, const Variables& var, double_vec& fluid_pressure,
                                      const double_vec* pf_base, double omega, bool reuse_solid)
{
    double beta_f  = cf_beta_f(param);
    bool fs_form = param.control.compaction_pair_fs_form;   // the pair fluid row's fixed-stress identity form
    double dt      = var.dt;
    double tau_min = 1.0e-30;
    CfDatum datum = cf_datum_setup(param, var);   // fluid reference column; non-const: gcc 8 rejects const in shared()
    // K-free P_s basis (see compute_compaction; runtime-selected by control.compaction_ps_from_ref).
    bool ps_from_ref = param.control.compaction_ps_from_ref;
    // Y&P pair (control.compaction_yp_pair): the pf update becomes the backward-Euler pair: a closed-form
    // solid row for P_e, then the fluid row explicit in P_e (doc/dev/compaction-flow-yp-pair.md section 3).
    bool yp_pair = param.control.compaction_yp_pair;
    // Hydrofracture is TENSILE FAILURE, so the pf cap below only applies when the rheology has a
    // plastic (brittle) component. Pure viscous / maxwell matrices have no failure mode -- their
    // overpressure regulator is the compaction response (P_c), which must stay unclipped: there the
    // cap only makes artifacts (a surface pf ratchet; solitary-wave flank noise), while the runaway
    // it guards against (pf -> tensile plastic yield -> plastic strain blow-up) needs plasticity.
    bool has_plastic = (param.mat.rheol_type & MatProps::rh_plastic) != 0;
    // has_topo_ref_pressure: cap references below the CURRENT surface (see compute_compaction)
    // -- a fixed-datum cap under uplifted topography clips too early, under subsided topography
    // too late. P_s is a SOLID reference (zeff: attenuated with topo_ref_attenuation); pf_hyd
    // is a FLUID-COLUMN head (elev: always columnar -- a fluid column does not attenuate).
    const SurfaceTopo& topo = var.surf_ref->rock;
    // Bulk yield / viscoplastic compaction cap on the pair (mat.has_bulk_yield; Stage C1 of
    // doc/dev/compaction-flow-yp-pair.md). Its |deps_v^pl| guard is in update_porosity.
    bool bulk_yield = param.mat.has_bulk_yield;
    double Y_c = param.mat.pore_collapse_yield; // 0 = no compression cap
    // CAVITATION FLOOR (mat.cavitation): the fluid row cannot take pf below pf_floor (its
    // vapour pressure). The fluid volume the row asked for but the liquid cannot supply is
    // booked as vapour porosity phi_vap = S_f*(pf_floor - pf_unclamped), which must close
    // again before pf can rise above the floor on recompression. The solid row is NOT
    // touched: P_e stays the frame's strain response, so the writeback lowers the total
    // pressure by the suction the vapour cannot transmit and the momentum balance loads
    // the frame over the following steps (drained limit reached by strain, never by a
    // pressure transfer). Cures the 1/(phi beta_f) suction of a sealed dilating element
    // (-45 MPa without it; Neuzil & Pollock 1983 unloading underpressure, Brantut 2020
    // vaporisation cap).
    bool cavit = param.mat.cavitation;
    bool vfs = param.control.compaction_cavitation_finite_strain; // finite-strain void (pair branch only, validated)
    double pf_floor = param.mat.fluid_pressure_floor;
    double_vec& phi_vap = *var.cf_phi_vap;
    const double_vec& vap_start = pf_base ? *var.cf_phi_vap_start : *var.cf_phi_vap;
    // Health counters (lim_cavit, bulk-yield clamps, frame holds, decomp solve failures, max
    // |deps_v^pl|) leave this kernel as per-element flags in var.cf_ev_flag / cf_ev_deps and
    // are counted by update_porosity's reduction, so this kernel needs no wait per sweep.
    // Decompaction weakening (mat.decompaction_weakening > 1; doc/dev/compaction-flow-yp-pair.md):
    // zeta_eff = zeta*g(P_e) with the Rass sigmoid, lam = decompaction_weakening_width * p*,
    // p* = |rho_s - rho_f|*g*delta_c_bg.
    bool decomp = param.mat.decompaction_weakening > 1.0;
    double dw_invR = 1.0 / param.mat.decompaction_weakening;
    double dw_lam = 0.0;
    if (decomp) {
        const int mref = (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat)
                       ? param.mat.mattype_ref : 0;
        // lam is a WIDTH (the tanh regularization scale), so it must be POSITIVE whichever
        // phase is denser: with a signed drho, a fluid denser than the solid
        // flips the sigmoid's argument and g -> 1/R weakens under COMPRESSION
        // instead of decompaction. drho == 0 is rejected at validation (lam = 0: a Heaviside).
        const double drho = std::abs(param.mat.rho0[mref] - cf_rho_f(param));
        dw_lam = param.mat.decompaction_weakening_width
               * drho * param.control.gravity * var.delta_c_bg;
    }
    // Plastic-dilatancy source (mat.dilatancy_porosity_coeff; Stage C3). PAIR mode = v4 (Stage-2
    // rederivation, plan Stage-2 note): the solid row sees the created pore volume as
    // non-elastic dilation (X -> X + K*B*g, B = rate*dt) and the fluid row's fill sink
    // -B*g/S_f is repaid IDENTICALLY by the conjugate exchange terms' response to the
    // elastic push-back -- local pf is unchanged by dilation, and the supply limiter is
    // the GATE g = clip((pf - pf_hyd)/W, 0, 1) (fault-valve supply cut kept; the v3
    // suction spiral and its dilat_pair_solve bisection are retired). LEGACY branch keeps
    // the v3-form closed-form suction (no exchange there, so nothing cancels). The
    // EFFECTIVE rate rate*g_fill is stored in var.cf_dphi_pl_eff for update_porosity:
    // the phi source and the fluid bookkeeping share g_fill exactly. Re-derived from the
    // frozen pf0 every PT sweep; the demand rate also caps dt through the compaction_dphi_frac
    // limiter (geometry.cxx).
    bool dilat = param.mat.dilatancy_porosity_coeff > 0.0;
    // |drho| (run-3 Stage-4 reviewer MINOR): the 1 kPa floor prevents an inversion, but
    // without abs the delta_c scaling silently COLLAPSES to that floor when the fluid is
    // denser -- the supply gate loses its physical width exactly in the R3A-3 regime.
    double dil_W = std::max(1.0e3,
        0.03 * std::abs((param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat
                         ? param.mat.rho0[param.mat.mattype_ref] : param.mat.rho0[0])
                        - cf_rho_f(param)) * param.control.gravity * var.delta_c_bg);

    // Prescribed conversion point source (fluid_source.gaussian_rate; Stage A of the phase-change
    // PRD): the conjugate FLUID-ROW volume source. Melting rate Gamma_v creates fluid volume
    // r_rho*Gamma_v (r_rho = rho_s/rho_f) into pore space opening at Gamma_v (the porosity
    // side, update_porosity), so the net pressure forcing is Gamma_v*(r_rho - 1) -- folded
    // into the same slot as -div(q) below, which routes it through ALL pf forms at once
    // (plain, pair fluid row, dilatancy closure) and leaves the flag-off path bit-exact.
    // r_rho < 1 (a fluid denser than the solid): melting -> suction, freezing -> pressurization. NO solid-row term:
    // with alpha = 1 the pair's exchange already carries dP_f into P_t, and the standard
    // compaction-flow forms have no stress-free strain for phase change (an extra K*Gamma_v*dt
    // would double-count). rho_s is the REFERENCE density rho0[mattype_ref] -- a prescribed
    // test knob, deliberately not the local mixture rho.
    CfMeltSrc msrc = cf_melt_src_setup(param, var.time);
    // Rock melting (fluid_source.melting_law) rides the same slot from its own per-step cache.
    bool rock = param.bc.melting_law != cf_melting_off;        // non-const: gcc 8 rejects const in shared()
    // The pair reads the cache smoothed over the NMD patch, like the other volume terms of its rows: its two
    // exchange terms sum to exactly -dvol/S_f, so pf is mass balance against edvoldt (a patch average) and
    // div q (smoothed), and a per-element source excites element-scale pf they cannot balance. The legacy row
    // keeps the element's rate: its relaxation toward pf_target damps such deviations. This stops melting from
    // creating the mode; it does not damp one already present (a restart of an older run keeps it).
    const double_vec& rock_rate = yp_pair ? *var.rock_melt_rate_nmd : *var.rock_melt_rate;
    double src_fac = (msrc.on || rock)
        ? (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat
           ? param.mat.rho0[param.mat.mattype_ref] : param.mat.rho0[0])
          / cf_rho_f(param) - 1.0
        : 0.0;
    double phi_st = cf_storage_phi_floor(param, 0.0);   // raw phi unless rock melting; non-const for shared()
    // Pressure-jump stabilization (control.compaction_pressure_jump_rate): each facet reads its neighbour's increment at the
    // sweep's incoming pf (Jacobi; exact at convergence) against pf_base, which every pair call passes (the pair
    // requires compaction_pt_sweeps >= 2); validation adds the Anderson solver, without which the coupling stays
    // unconverged. Non-const: gcc 8 rejects const in shared().
    double rate_pj = yp_pair ? param.control.compaction_pressure_jump_rate : 0.0;
    assert(rate_pj == 0.0 || pf_base);
    if (rate_pj > 0.0) copy_elem_field(var, fluid_pressure, *var.cf_pj_it);

    // (2c) forward-Euler pore-pressure update (Pass B) using the smoothed div(q):
    //   dP_f/dt = -div(q)/S_f + (Pf_target - P_f)/tau
    // schedule(dynamic): per-element cost here varies by an order of magnitude and the
    // expensive elements are SPATIALLY CLUSTERED (yield/dilation patches), so the default
    // static split hands one thread a chunk of Newton solves while the others idle at the
    // closing barrier -- measured as the dominant barrier wait of the whole step. The cheap
    // path is a closed form; the expensive one is decomp_pe_solve (Newton, <=40 its)
    // and plastic_props (tan/sin). Bit-exact: the only reductions are an int count and a max,
    // both order-independent, and every other write is per-element.
    #ifndef ACC
    #pragma omp parallel for schedule(dynamic, 128) default(none) \
        shared(param, var, fluid_pressure, pf_base, omega, reuse_solid, beta_f, dt, tau_min, datum, ps_from_ref, \
               yp_pair, has_plastic, topo, bulk_yield, Y_c, decomp, dw_invR, dw_lam, \
               dilat, dil_W, msrc, rock, src_fac, fs_form, cavit, vfs, pf_floor, phi_vap, vap_start, phi_st, \
               rock_rate, rate_pj)
    #endif
    #pragma acc parallel loop gang vector async firstprivate(datum)   // firstprivate: see apply_pf_top_bc
    for (int e = 0; e < var.nelem; ++e) {
        bool ev_clamped = false, ev_held = false, ev_cavit = false;   // this element's flags
        double ev_deps = 0.0;
        bool dc_ok = true;   // ALL decomp_pe_solve calls on this element converged (&=: an
                             // early non-converged solve is a failure even when the final
                             // clamp re-solve succeeds)
        bool dc_ok_i = true, dc_mono_i = true;   // per-call scratch
        bool dc_mono = true;                     // ALL solves on this element monotone
        double phi = (*var.porosity)[e];

        double divq = (*var.divq)[e];   // local copy of the smoothed melt-migration source
                                        // (rheology reads the var.divq ARRAY, which stays
                                        // unmodified -- only this local carries the source)
        // Conversion-source volume mismatch rides the -div(q) slot (see src_fac above), so every
        // pf form below (plain, pair fluid row, dilatancy closure) sees it without duplication.
        if (msrc.on)
            divq -= src_fac * (*var.cf_msrc_e)[e];   // per-step cache
        if (rock)
            divq -= src_fac * rock_rate[e];
        // Fluid storage is per mode (cf_storage_pair / _legacy / _fixed_stress), computed inside
        // each branch below.
        // pf_base (PT sweeps, control.compaction_pt_sweeps > 1): the update always advances FROM the frozen
        // substep-start pf, so re-sweeping refines the same time step instead of advancing time.
        // pf_it = the PREVIOUS SWEEP's iterate, for the omega damping blend; with pf_base null the
        // two coincide.
        const double pf_it = fluid_pressure[e];
        const double pf0 = pf_base ? (*pf_base)[e] : fluid_pressure[e];
        // The pair, when armed, owns every element; PINNEDNESS is per element: a free-surface-band
        // element's fluid row is the hydrostatic Dirichlet pin instead of the diffusion+exchange
        // update, and it carries the drained exchange datum P_y0 below.
        const bool is_top_e = (*var.is_top_elem)[e];
        const bool pinned_e = yp_pair && is_top_e;
        if (yp_pair) {
            // Y&P visco-elastic effective-pressure PAIR (control.compaction_yp_pair;
            // Y&P 2015 eqs. 9/10 at alpha = 1, backward Euler -- derivation recorded in
            // doc/dev/compaction-flow-yp-pair.md section 3), compression-positive:
            //   solid: dvol = -(1/K)(P_e - P_e_old) - dt*(P_e - P_y)/zeta1
            //          => P_e*(1 + r_b) = X + r_b*P_y,   X = P_e_old - K*dvol
            //   fluid: S_f*(P_f - pf0) = -dt*divq + (1/K)(P_e - P_e_old) + dt*(P_e - P_y)/zeta1
            //          => P_f = pf0 + dt*(-divq/S_f) + (P_e - P_e_old)/(K*S_f) + s_c*(P_e - P_y)
            // with S_f = 1/M (= phi*beta_f at alpha = 1) and the CONJUGATE
            // ELASTIC EXCHANGE (P_e - P_e_old)/(K*S_f) -- Y&P's (1/K)dPe/dt, mirrored with
            // opposite sign in the solid row; without it the Skempton coefficient is wrong (it
            // must be B = 1/(1 + K*phi*beta_f)). The rows sum to mass conservation
            // div v_s + div q = -phi*beta_f*dPf/dt. P_e is pf-independent at alpha = 1, so
            // the closed form survives, the fluid row stays explicit-in-P_e, and the
            // cross-substep loop cancels exactly (P_e_old' = P_e regardless of pf).
            // The pair REPLACES the pf_target attractor (equilibrium is P_e -> 0 with P_t
            // anchored by momentum) and owns the full volumetric law: update_stress passes
            // dv = 0 (no melt eigenstrain) and update_force drops sigma_c -- the bulk-viscous
            // resistance lives in the stress trace.
            //
            // STRESS CONVENTION (the owner; compaction_flow.hpp and rheology.cxx point here): var.stress
            // is the INTRINSIC SOLID stress EVERYWHERE, compaction-flow on or off, pair or legacy -- what
            // update_force's partial-stress split sigma_mix = (1-phi)*sigma - phi*Pf*I, the
            // effective-stress yield shift and the legacy P_c path assume. Mixture quantities
            // are derived at the consumer:
            //   P_t = (1-phi)*P_s + phi*P_f,   P_e = P_t - P_f = (1-phi)*(P_s - P_f).
            // Under a hydrostatic P_f the equilibrium intrinsic P_s is exactly the solid-density
            // lithostat rho_s*g*z = ref_pressure, the anchor of every P_s consumer. The pair
            // kernel works internally in (P_t, P_e); the conversion lives ONLY at this boundary:
            //   read:  P_t0 = (1-phi)*P_s0 + phi*pf0,  P_s0 = -trace(s)/NDIMS
            //   write: P_s  = P_f + P_e/(1-phi)        (below, at the writeback)
            // Round trip across steps is exact: (1-phi)*P_s_new + phi*pf_new = pf_new + P_e.
            // The conversion phi MUST be the raw porosity update_force uses, or the momentum
            // balance receives P_f + (1-phi)*P_e instead of P_f + P_e (analysis/examples/67).
            // P_s0 is the CURRENT trace: under PT sweeps the trace is restored to the substep
            // start before each re-sweep (restore_stress_diagonals): it advances the same step.
            TensorAccessor s = (*var.stress)[e];
            const double phi_pt = (*var.porosity)[e];
            const double P_s0  = -trace(s) / NDIMS;
            const double P_t0  = (1.0 - phi_pt) * P_s0 + phi_pt * pf0;
            const double K_e   = var.mat->bulkm(e);
            // Pair storage (constant-strain 1/M; = phi*beta_f at alpha = 1).
            // The storage phi follows the closure convention (raw porosity, like
            // zeta1/s_c; floored under rock melting); only the P_t/P_s conversion requires phi_pt.
            // beta_s is dead when alpha >= 1 (cf_storage_pair drops it; input.cxx requires
            // biot_coeff == 1.0 in a compaction-flow run), so beta_mineral is not evaluated then.
            const double alpha_e = var.mat->alpha_biot(e);
            const double S_f   = cf_storage_pair(std::max(phi, phi_st), beta_f, alpha_e,
                                                  (alpha_e >= 1.0) ? 0.0
                                                                   : var.mat->beta_mineral(e));
            const double zeta1 = (1.0 - phi) * (*var.zeta)[e];
            const double r_b   = (zeta1 > 0.0) ? K_e * dt / zeta1 : 0.0;
            const double s_c   = (zeta1 > 0.0) ? dt / (S_f * zeta1) : 0.0;
            const double dvol  = (*var.edvoldt)[e] * dt;
            // Solid row closed form (P_e is pf-independent at alpha = 1):
            //   P_e = (X + r_b*P_y)/(1 + r_b),   X = P_e_old - K*dvol,  P_e_old = P_t0 - pf0
            const double P_e_old = P_t0 - pf0;
            const double X = P_e_old - K_e * dvol;   // elastic loading of the pair
            // Conjugate elastic-exchange coefficient 1/(K*S_f) for the fluid row (and the
            // dilatancy closure, which reconstructs pf internally and must carry the same
            // term).
            const double inv_KSf = 1.0 / (K_e * S_f);
            // DRAINED DATUM for the pinned free-surface band. The interior's
            // exchange datum is 0 (equilibrium P_e -> 0, P_t anchored by momentum), but a band
            // element's fluid row is prescribed at the hydrostatic head, so a zero datum would pull
            // its total pressure to P_t -> pf_pin: the surface row would stop supporting its own
            // overburden and creep downward (doc/dev/compaction-flow.md, pair-band). The supported effective
            // pressure there is lithostat minus the fluid column, at the P_e LEVEL (the convention
            // note above): P_y0 = (1-phi)*(ref_pressure_e - pf_pin), ref_pressure_e the SOLID
            // lithostat. Both terms are evaluated at the CURRENT centroid, so the attractor tracks
            // uplift exactly. Floored at 0 so the datum can never go tensile and
            // drag decomp_pe_solve onto its non-monotone side (a datum below about -0.7*lam,
            // its header).
            double pf_pin = 0.0, P_y0 = 0.0;
            if (pinned_e) {
                // Same helper as apply_pf_top_bc, so that call stays a bit-exact no-op here.
                pf_pin = cf_pf_datum(datum, (*var.coord_e)[e][NDIMS-1], topo.elev((*var.coord_e)[e]));
                P_y0 = (1.0 - phi_pt) * ((*var.ref_pressure_e)[e] - pf_pin);
                if (P_y0 < 0.0) P_y0 = 0.0;
            }
            // Decompaction weakening: zeta_eff(P_e) turns the closed form into a
            // scalar nonlinear equation. g_eff carries the weakening into BOTH conjugate
            // terms (r_b and s_c divide by the same g -- mandatory).
            //
            // SOLID ROW, SUBSTEP-INVARIANT. Every input below is frozen for the whole
            // substep -- X, r_b, s_c and S_f come from the frozen edvoldt/viscosity/phi and
            // the substep-start trace (restored exactly, freeze_substep_start), and P_e is
            // pf-independent at alpha = 1 (which a compaction-flow run is forced to be). So sweeps after the
            // first reload the result instead of re-running the Newton and the bulk-yield clamp,
            // bit-identically. The counters are accumulated on the computing sweep only.
            // FRAME CAP (mat.frame_yield; doc/dev/compaction-flow-yp-pair.md). One-sided
            // Perzyna overstress on the volumetric branch (Jacquey & Cacace 2020b compaction
            // cap; Shahin et al. 2019 <f> form): the viscous drain and its CONJUGATE fluid
            // exchange act only on the excess <P_e - Y_f>. Trial X at or below Y_f => the
            // element is poroelastic this substep: P_e = X, r_b_eff = 0, no exchange -- the
            // frame carries the load and the drained effective pressure is HELD. Above Y_f
            // the datum moves from 0 to Y_f (relaxation toward Y_f, never below it). This is
            // deliberately NOT the two-sided reuse of the closed form with P_y = Y_f: below
            // the threshold that would DILATE the matrix toward Y_f and suck fluid in. The
            // pinned free-surface band keeps its own drained datum P_y0 (two-sided by its
            // design); Y_f = 0 (default) reproduces the McKenzie interior bit-exactly.
            const double Y_f = var.mat->frame_yield(e);
            const bool frame_on = !pinned_e && Y_f > 0.0;
            const double P_yd = pinned_e ? P_y0 : Y_f;   // datum the viscous branch relaxes to
            bool held = false;
            double P_e, g_eff = 1.0, P_y = P_y0;
            double_vec& srow = *var.cf_solid_row;
            if (reuse_solid) {
                P_e   = srow[4*e + 0];
                g_eff = srow[4*e + 1];
                P_y   = srow[4*e + 2];
                held  = srow[4*e + 3] == 1.0;
            } else {
            if (frame_on && X <= Y_f) {
                held = true;
                P_e  = X;
                P_y  = Y_f;
            } else if (decomp) {
                P_e = decomp_pe_solve(X, r_b, P_yd, dw_invR, dw_lam, &dc_ok_i, &dc_mono_i);
                dc_ok &= dc_ok_i;  dc_mono &= dc_mono_i;
                g_eff = cf_decomp_g(P_e, dw_invR, dw_lam);
                if (frame_on) P_y = Y_f;
            } else {
                // The two forms are algebraically identical at P_y0 = 0; kept as separate
                // expressions so an INTERIOR element (neither pinned nor frame-capped) takes the
                // plain quotient with no +0.0 round-trip.
                P_e = (pinned_e || frame_on) ? (X + r_b * P_yd) / (1.0 + r_b)
                                             : X / (1.0 + r_b);
                if (frame_on) P_y = Y_f;
            }
            // Bulk yield (mat.has_bulk_yield): Bingham-OVERSTRESS backward Euler on the pair.
            // When the trial P_e leaves [(1-phi)(tau_II - sigma_T), Y_c], the volumetric viscous
            // flow is driven by the EXCESS over the yield stress P_y only (Bingham element), so the
            // solid row's drain term becomes r_b*(P_e - P_y) and the closed form
            //   P_e = (X + r_b*P_y) / (1 + r_b)        (-> P_y on the physical tau_b = zeta1/K)
            // with the CONJUGATE fluid exchange s_c*(P_e - P_y) below (both conjugate terms
            // switch together -- mandatory; equilibrium moves from P_e -> 0 to P_e -> P_y and
            // the exchange stays bounded by the pair's own timescale). Continuous at the yield
            // surface (trial = P_y gives P_e = P_y). Tensile branch = Keller's dyking criterion
            // P_e >= (1-phi)(tau_II - sigma_T) enforced by collapsing the compaction resistance
            // (Keller, May & Kaus 2013 Eqs. 37-43) = the mass-consistent hydrofracture: pf rises
            // toward P_t - P_y and the fracture porosity arrives via div q (conserved transport),
            // NOT via an explicit dphi dump.
            // Never route the clipped residual into porosity with a -dphi/S_f suction: it makes a
            // grid-scale pf shock on the 1/S_f amplifier; weaken the viscosity instead
            // (Keller et al. 2013).
            // DEV(tried, 2026-07-28): the first C1 attempt did this; it detonated in ~500 yr
            //   (doc/dev/compaction-flow.md, c1-mass-dump).
            // Under PT sweeps everything derives from the frozen (pf0, P_t0) state, so
            // re-sweeping re-solves the SAME step (clamp inside every sweep).
            // Exchange datum: 0 = the pair's native attractor (interior); P_y0 = the drained
            // datum on a pinned free-surface-band element, nonzero on the band of EVERY pair run:
            // the band and the interior relax toward DIFFERENT attractors, differing by
            // ~(1-phi)(ref_pressure - pf_pin) = (1-phi)(rho_s-rho_f)*g*z for the surface-hung pin.
            // That discontinuity is the physics of owning the band, not a side effect.
            if (bulk_yield) {
                // Level consistency: P_e is the MIXTURE effective pressure (the convention note
                // above), while s and ten_max are the INTRINSIC solid deviator and strength.
                // The fluid carries no deviator, so the mixture-level Keller dyking datum
                // (Keller, May & Kaus 2013 Eq. 38) is (1-phi) times the intrinsic one:
                //   pe_lo = (1-phi)*(tau_II - sigma_T),  phi_pt as in the boundary conversion.
                // ten_max comes from the per-step cache (plstrain and markers are frozen, so
                // it is exactly invariant). tau_II is recomputed here instead: the pair shifts
                // the stress DIAGONALS every substep, and while that leaves the deviator
                // unchanged in exact arithmetic, fl(a+d)-fl(b+d) != a-b across a binade, so a
                // cached tau_II would differ at round-off.
                const double pe_lo = (1.0 - phi_pt)
                                   * (second_invariant(s) - (*var.cf_ten_max)[e]);
                double yield = 0.0;
                bool clamped = false;
                // The tensile (hydrofracture) branch overrides a frame hold: held = false
                // re-arms the viscous drain and the exchange with the yield datum.
                if (P_e < pe_lo)               { yield = pe_lo; clamped = true; held = false; }
                else if (Y_c > 0.0 && P_e > Y_c) { yield = Y_c;  clamped = true; }
                if (clamped) {
                    // Composed with decompaction weakening: re-solve the overstress return
                    // with the yield datum under the SAME zeta_eff(P_e) nonlinearity.
                    if (decomp) {
                        P_e = decomp_pe_solve(X, r_b, yield, dw_invR, dw_lam, &dc_ok_i,
                                              &dc_mono_i);
                        dc_ok &= dc_ok_i;  dc_mono &= dc_mono_i;
                        g_eff = cf_decomp_g(P_e, dw_invR, dw_lam);
                    } else {
                        P_e = (X + r_b * yield) / (1.0 + r_b);
                    }
                    P_y = yield;
                    ev_clamped = true;
                    // Viscoplastic volumetric strain increment this substep (guard/diagnostic):
                    // dt*(P_e - P_y)/((1-phi)*zeta_eff) = (r_b/g_eff)*(P_e - P_y)/K.
                    const double a = std::abs((r_b / g_eff) * (P_e - P_y) / K_e);
                    ev_deps = a;
                }
            }
            srow[4*e + 0] = P_e;
            srow[4*e + 1] = g_eff;
            srow[4*e + 2] = P_y;
            srow[4*e + 3] = held ? 1.0 : 0.0;
            }   // end solid row
            ev_held = held;
            // Held element: no viscous drain this substep, so the conjugate exchange and the
            // r_b-carrying terms of the fluid row vanish too (single-state rule: both rows
            // switch together). The elastic exchange inv_KSf*(P_e - P_e_old) stays -- that is
            // the poroelastic (undrained) response of the held frame.
            const double r_b_eff = held ? 0.0 : r_b;
            const double s_c_eff = held ? 0.0 : (decomp ? s_c / g_eff : s_c);
            // FLUID ROW. On a pinned band element the hydrostatic pin IS the row: pf is
            // prescribed, so the diffusion + conjugate-exchange update is replaced outright. So
            // the later apply_pf_top_bc call is a bit-exact no-op on these elements (identical
            // expression), and the pin does not desynchronize the pair -- the solid row above
            // solved against this same pf, so (P_t, P_f) leave the element consistent.
            double pf_new;
            if (pinned_e) {
                pf_new = pf_pin;
            } else if (fs_form) {
                // FIXED-STRESS identity form (control.compaction_pair_fs_form). Algebraically the SAME row:
                // adding a*(pf_new - pf0) to both sides of the standard form with
                // a = (1 + r_b/g_eff)/K_e collapses the exchange terms into
                // a*(P_t - P_t0) + (r_b/(g*K))*(P_e_old - P_y) exactly (the a-difference
                // (a - 1/K)(P_e - P_e_old) cancels s_c_eff's (P_e - P_e_old) shift). P_t's pf is
                // the PREVIOUS SWEEP's iterate pf_it -- exact at sweep convergence, a classical
                // fixed-stress split between sweeps. The payoff is the denominator: divq divides by
                // S_f + a, so the explicit-diffusion CFL relaxes by 1 + a/S_f
                // (~1 + 1/(K*S_pair) = 41x at phi = 0.01); the paired dt_cf bound in
                // geometry.cxx switches with this knob.
                const double a = (1.0 + r_b_eff / g_eff) / K_e;
                pf_new = pf0 + (-dt * divq
                                + a * ((P_e + pf_it) - P_t0)
                                + (r_b_eff / (g_eff * K_e)) * (P_e_old - P_y))
                             / (S_f + a);
            } else {
                pf_new = pf0 + dt * (-divq / S_f)
                       + inv_KSf * (P_e - P_e_old)
                       + s_c_eff * (P_e - P_y);
            }
            double S_row = S_f;   // the row's implicit storage, which the void below books against
            if (rate_pj > 0.0 && !pinned_e) {
                // PRESSURE-JUMP stabilization, RATE form (control.compaction_pressure_jump_rate;
                // doc/dev/compaction-flow-cavitation.md): S_f*(pf - pf0) + sum_f (W_f/V_e)*((pf - pf0)_e - (x_n - pf0_n)) =
                // S_f*(row - pf0), the element implicit and its neighbours' increments at the sweep's incoming
                // iterate x. W_f = M |E_f| h_f^2 tau*_f / d_f, tau* = 9/(32(lambda + 4G)) the elastic compliance,
                // is the same from both sides of the facet, so at convergence the exchange conserves the mixture
                // volume -- at a void too, which books against S_row = S_f + sum_f W_f/V_e. It vanishes in a
                // steady state and drains nothing; a level form (a jump of pf itself) drains sealed
                // elements and damages the cold lid.
                const double* shp = &(*var.cf_shpd)[std::size_t(e) * NDIMS * NODES_PER_ELEM];
                const double h2_e = std::pow((*var.volume)[e], 2.0 / NDIMS);
                const double t_e = 9.0 / (32.0 * (K_e + 10.0 * var.mat->shearm(e) / 3.0));   // lambda + 4G
                double rsum = 0.0, rjsum = 0.0;
                for (int i = 0; i < NODES_PER_ELEM; ++i) {
                    const int n = (*var.cf_face_nb)[e][i];
                    if (n < 0 || (*var.is_top_elem)[n]) continue;   // the domain boundary, or the pinned band
                    double g2 = 0.0, d2 = 0.0;
                    for (int d = 0; d < NDIMS; ++d) {
                        const double gd = shp[d * NODES_PER_ELEM + i];
                        const double dx = (*var.coord_e)[n][d] - (*var.coord_e)[e][d];
                        g2 += gd * gd;
                        d2 += dx * dx;
                    }
                    const double h2 = 0.5 * (h2_e + std::pow((*var.volume)[n], 2.0 / NDIMS));
                    const double t_n = 9.0 / (32.0 * (var.mat->bulkm(n) + 10.0 * var.mat->shearm(n) / 3.0));
                    // W_f/V_e, with |E_f|/V_e = NDIMS*|grad N_i| (the facet opposite node i)
                    const double w = rate_pj * NDIMS * std::sqrt(g2) * h2 * (2.0 * t_e * t_n / (t_e + t_n))
                                   / std::sqrt(d2);
                    rsum += w;
                    rjsum += w * ((*var.cf_pj_it)[n] - (*pf_base)[n]);
                }
                S_row = S_f + rsum;
                pf_new = (S_f * pf_new + rjsum + rsum * pf0) / S_row;
            }
            if (dilat) {
                // NOTE (run-3 Stage-2 reviewer): the v4 cancellation below is derived
                // against the STANDARD row's coefficients; within one sweep of the
                // fs-form (control.compaction_pair_fs_form) the exchange responds at a/(S_f+a),
                // not a/S_f, so the omission is exact only at sweep convergence -- the
                // same order as the split error itself. Revisit if fs_form graduates.
                // C3 v4 (Stage-2 rederivation; plan Stage-2 note). With the conjugate
                // elastic exchange in the fluid row, the C3-v3 in-pair suction cancels
                // IDENTICALLY: the dilation fluid source -B*g/S_f is repaid exactly by the
                // exchange terms' response to the elastic push-back dP_e = K*B*g/(1+r_b)
                // (inv_KSf and s_c contributions sum to +B*g/S_f). Local pf is UNCHANGED by
                // dilation this substep -- the frame accommodation reaches the fluid through
                // momentum on later steps -- so the supply limiter degenerates to a GATE on
                // the ambient overpressure: g_fill = clip((pf - pf_f)/W, 0, 1). The
                // fault-valve supply cut survives; the suction spiral does not. The
                // net-zero pf terms are omitted BY DERIVATION, not ad hoc; C3-v3's
                // dilat_pair_solve bisection is retired with the suction it solved for.
                // With decompaction the cancellation is first-order (fixed g_eff): P_e is
                // re-solved once at the dilated loading, the O(dg_eff) pf cross-term is
                // accepted (documented in the plan; C3's D-ladder recalibrates in Tier-2).
                const double B = (*var.cf_dphi_pl_rate)[e] * dt;   // demand pore volume
                double g_fill = 0.0;
                if (B > 0.0) {
                    const double zc_d = (*var.coord_e)[e][NDIMS-1];
                    const double pf_f = cf_pf_datum(datum, zc_d, topo.elev((*var.coord_e)[e]));
                    g_fill = (pf_new - pf_f) / dil_W;
                    if (g_fill > 1.0) g_fill = 1.0;
                    if (g_fill < 0.0) g_fill = 0.0;
                    // A HELD element takes the pure elastic push-back (r_b_eff = 0): the
                    // decomp re-solve below would relax it two-sidedly toward Y_f with the
                    // full r_b after the fluid row was formed with s_c_eff = 0 (reviewer MAJOR).
                    if (!decomp || held) {
                        P_e += K_e * B * g_fill / (1.0 + r_b_eff);  // elastic push-back
                    } else {
                        P_e = decomp_pe_solve(X + K_e * B * g_fill, r_b, P_y,
                                              dw_invR, dw_lam, &dc_ok_i, &dc_mono_i);
                        dc_ok &= dc_ok_i;  dc_mono &= dc_mono_i;
                        g_eff = cf_decomp_g(P_e, dw_invR, dw_lam);
                    }
                }
                (*var.cf_dphi_pl_eff)[e] = (*var.cf_dphi_pl_rate)[e] * g_fill;
            }
            // omega damping blend BEFORE the writeback: the trace and the stored pf must be
            // the SAME value or the round-trip identity breaks by (1-phi)*(1-omega)*dpf per
            // substep (measured +22.6% spurious P_e on the T-D pair arm). The dilatancy gate
            // above reads the raw row value (heuristic supply gate; pre-blend by choice).
            // Cavitation floor (see the header note): the void opens by the fluid volume the row
            // could not supply and must close before pf leaves the floor. Applied to the RAW row value, before the
            // omega blend, so a damped sweep books the full void. P_e is left alone --
            // the total pressure drops with the fluid and the mechanics reload the frame.
            if (cavit && !pinned_e) {
                const double pf_unc = pf_new;
                const double head = pf_unc - pf_floor;               // >0: fluid above the floor
                const double vap0 = vap_start[e];
                double vap = vap0 - S_row * head;                    // void after this substep (fs_form rejected by validation)
                if (vfs && vap0 > 0.0) {
                    // Finite strain: an open void gains what the solid fraction loses to the dilation, (1 - phi
                    // - vap0)*dvol/(1 + dvol), not dvol, so phi + vap < 1 (update_porosity checks). An opening substep
                    // books the small-strain void (pf continuous); corr = 0 gives the flag-off expressions exactly.
                    const double corr = dvol * (phi + vap0 + dvol) / (1.0 + dvol);
                    vap -= corr;
                    if (vap > 0.0) pf_new = pf_floor;
                    else { vap = 0.0; pf_new = pf_unc - (vap0 - corr) / S_row; }
                }
                else if (vap > 0.0) pf_new = pf_floor;               // void open: liquid at vapour pressure
                else { vap = 0.0; pf_new = pf_unc - vap0 / S_row; }  // void closed: the rest pressurises
                phi_vap[e] = vap;
                ev_cavit = vap > 0.0;
            }
            if (omega < 1.0)
                pf_new = (1.0 - omega) * pf_it + omega * pf_new;
            fluid_pressure[e] = pf_new;
            // Write the new INTRINSIC SOLID pressure back into the stress diagonals
            // (deviatoric untouched; plane-strain syy is outside the NDIMS trace convention
            // and stays as-is): P_s = P_f + P_e/(1-phi), the partial-stress identity
            // P_e = P_t - P_f = (1-phi)*(P_s - P_f) inverted (the convention note above).
            // update_force's mixture split then delivers exactly -tr(sigma_mix)/NDIMS = P_f + P_e
            // to the momentum balance; storing P_t here would deliver P_f + (1-phi)*P_e.
            const double P_s_new = pf_new + P_e / (1.0 - phi_pt);
            const double ds_mean = (-P_s_new) - trace(s) / NDIMS;
            // An explicit sigma_c-style damping on pair elements violates its own stability
            // bound, which shrinks as 1/zeta.
            // DEV(tried, 2026-08-10): under-relaxing this writeback left the accumulator's
            //   growth unchanged; sigma_c damping made it worse
            //   (doc/dev/compaction-flow.md, pair-writeback-relax).
            for (int d = 0; d < NDIMS; ++d) s[d] += ds_mean;
        } else {
        // LEGACY relaxation path: constant-total-stress storage S_sigma (cf_storage_legacy); under
        // the fixed-stress split (apply_fixed_stress_rate) the stabilized storage, constant-strain
        // + one stabilizer, REPLACES it -- the element-local Schur-complement approximation that
        // makes the sequential coupling contractive. The diffusion term and tau use the same S_f.
        // The RELAXATION term is IMPLICIT: tau = S_f*zeta uses the MELT-WEAKENED matrix viscosity,
        // so in melt-rich surface elements tau can fall to ~1e-4 s << dt, where an explicit term
        // would overshoot ~1e9x and detonate pf; the implicit form gives pf -> pf_target as
        // tau -> 0 and the explicit limit as tau -> inf.
        double S_f = (param.control.compaction_fixed_stress > 0.0)
                   ? cf_storage_fixed_stress(phi, beta_f, var.mat->alpha_biot(e),
                                              var.mat->beta_mineral(e), var.mat->bulkm(e),
                                              param.control.compaction_fixed_stress)
                   : cf_storage_legacy(phi, beta_f, var.mat->alpha_biot(e),
                                        var.mat->bulkm(e));
        double tau = S_f * (*var.zeta)[e];                               // relaxation time
        if (tau < tau_min) tau = tau_min;
        const double r = dt / tau;
        fluid_pressure[e] = (pf0 + dt * (-divq / S_f) + r * (*var.pf_target)[e]) / (1.0 + r);
        if (dilat) {
            // Implicit self-limiting suction, legacy branch: pf = C' - A'*g_fill(pf) with
            // the relaxation factored into C' and A' (same closed-form branches).
            const double A1 = ((*var.cf_dphi_pl_rate)[e] * dt / S_f) / (1.0 + r);
            double g_fill = 0.0;
            if (A1 > 0.0) {
                const double C_pf = fluid_pressure[e];
                const double zc_d = (*var.coord_e)[e][NDIMS-1];
                const double pf_f = cf_pf_datum(datum, zc_d, topo.elev((*var.coord_e)[e]));
                double pfn = C_pf - A1;
                g_fill = 1.0;
                if (pfn < pf_f + dil_W) {
                    pfn = (C_pf + A1 * pf_f / dil_W) / (1.0 + A1 / dil_W);
                    if (pfn > pf_f) {
                        g_fill = (pfn - pf_f) / dil_W;
                    } else {
                        pfn = C_pf;
                        g_fill = 0.0;
                    }
                }
                fluid_pressure[e] = pfn;
            }
            (*var.cf_dphi_pl_eff)[e] = (*var.cf_dphi_pl_rate)[e] * g_fill;
        }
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
        //     ten_max = min(tension_max, cohesion/tan(friction)) of MatProps::plastic_props (per
        //     element, plastic-strain-weakened, cached per step in var.cf_ten_max) -- so
        //     hydrofracture and tensile plastic yield engage at
        //     one consistent threshold. A ZERO margin is fatally wrong: the cap then sits EXACTLY on
        //     the McKenzie background attractor pf_target = P_s (uniform-phi column => P_c ~ 0 => the
        //     relaxation parks pf on the lithostat = the cap): the one-sided clip rectifies pf noise
        //     over the whole column, and a porosity wave's dilational lobe -- which needs
        //     pf ~ P_s + |P_c|, ~(rho_s-rho_f)*g*delta_c above the lithostat -- is clipped, killing the
        //     compaction-pressure regularization on the wave's upper flank (grid-scale phi noise grows
        //     there). Tune the margin through the material inputs (cohesion0/friction_angle0 or
        //     mat.max_tension), not a separate compaction-flow knob.
        // has_bulk_yield SUPERSEDES this cap on pair runs: the tensile branch of the clamp IS
        // the hydrofracture -- pf relaxes toward
        // P_t - (1-phi)(tau_II - ten_max) on the pair's own timescale, bound to the LIVE total
        // pressure, shear-assisted, and mass-consistent (the fracture porosity arrives via
        // div q). Re-clipping pf here after the P_t writeback would desynchronize the pair
        // (single-state rule). The cap still owns every non-pair configuration; on the pinned
        // free-surface band it cannot bind, because pf_cap = max(P_s, pf_hyd) + ten_max is built
        // from the same expression as the pin itself with ten_max >= 0.
        // Known limit: on pair elements WITHOUT has_bulk_yield this cap clips pf AFTER the trace
        // writeback (a single-state desync), and the pair's exchange makes pf rise under
        // compression.
        // DEV(open, 2026-08-07): re-sync the trace after this clip, or reject the combination
        //   (commit "fix: per-mode Biot storage, intrinsic solid stress, honest melt ledger").
        if (has_plastic && !(bulk_yield && yp_pair)) {
            const double zc = (*var.coord_e)[e][NDIMS-1];
            double P_s = ps_from_ref
                       ? (*var.ref_pressure_e)[e]   // = ref_pressure(topo.zeff(centroid)), prebuilt
                       : -trace((*var.stress)[e]) / NDIMS;
            const double pf_hyd = cf_pf_datum(datum, zc, topo.elev((*var.coord_e)[e]));   // the top-pin value
            const double ten_max = (*var.cf_ten_max)[e];   // per-step cache
            const double pf_cap = std::max(P_s, pf_hyd) + ten_max;
            if (fluid_pressure[e] > pf_cap) fluid_pressure[e] = pf_cap;
        }
        // Cavitation floor on the legacy row (no solid writeback here; the effective stress
        // follows through rheology's sigma + pf). Same void bookkeeping as the pair branch,
        // on the raw row value before the omega blend.
        // Top-row elements are Dirichlet-pinned by apply_pf_top_bc below and never cavitate
        // (clamping them would grow a fake void against the pin every substep). Under
        // compaction_fixed_stress the row divides by the stabilized storage; the physical storage is
        // used for the void level, the increment part is split-damped and converges over steps.
        if (cavit && !yp_pair && !is_top_e) {
            const double S_l = cf_storage_legacy(phi, beta_f, var.mat->alpha_biot(e), var.mat->bulkm(e));
            const double head = fluid_pressure[e] - pf_floor;
            const double vap0 = vap_start[e];
            double vap = vap0 - S_l * head;
            if (vap > 0.0)      fluid_pressure[e] = pf_floor;
            else { vap = 0.0; fluid_pressure[e] -= vap0 / S_l; }
            phi_vap[e] = vap;
            ev_cavit = vap > 0.0;
        }
        // omega damping blend, LEGACY elements, in the order row -> cap -> cavitation -> blend.
        // Pair elements blended before their writeback above.
        if (!yp_pair && omega < 1.0)
            fluid_pressure[e] = (1.0 - omega) * pf_it + omega * fluid_pressure[e];
        {   // health flags for update_porosity (see CF_EV_* in compaction_flow.hpp)
            double_vec& evf = *var.cf_ev_flag;
            int fl = reuse_solid ? ((int)evf[e] & (CF_EV_CLAMPED | CF_EV_NOCONV | CF_EV_NONMONO)) : 0;
            if (!reuse_solid) {
                if (ev_clamped) fl |= CF_EV_CLAMPED;
                if (!dc_ok)     fl |= CF_EV_NOCONV;    // once per element
                if (!dc_mono)   fl |= CF_EV_NONMONO;   // a non-unique root
                (*var.cf_ev_deps)[e] = ev_deps;
            }
            if (ev_held)  fl |= CF_EV_HELD;
            if (ev_cavit) fl |= CF_EV_CAVIT;
            evf[e] = fl;
        }
    }

    // Dirichlet pf on the TOP-surface elements (apply_pf_top_bc; remeshing calls it too). Skipped
    // when the pair runs undamped: its pinned fluid row already wrote exactly this expression.
    // Under omega < 1 it re-imposes the pin after the blend (a no-op to <= 1 ulp there).
    if (!(yp_pair && omega >= 1.0))
        apply_pf_top_bc(param, var, fluid_pressure, &topo);   // per-step var.surf_topo (fresh here)
}

void evolve_pore_pressure(const Param& param, const Variables& var, double_vec& fluid_pressure,
                          const double_vec* pf_base, double omega, bool reuse_solid)
{
    PROFILE_RANGE(__FUNCTION__);
    evolve_pore_pressure_body(param, var, fluid_pressure, pf_base, omega, reuse_solid);
}


// Advance the element melt fraction phi, after evolve_pore_pressure (it needs the current div(q)).
// PHI_TRANSPORT (stage 1 transport, stage 2 base pin, stage 3 surface pin) advances with pf every
// (sub)step; PHI_REGULARIZE (stage 2b, the advective-volume attribution) runs once per mechanical
// step with the FULL dt (cf_subcycle).
void update_porosity(const Param& param, const Variables& var, double_vec& porosity,
                     int stages)
{
    double* budget = const_cast<Variables&>(var).cf_budget;   // host-resident accumulators
    PROFILE_RANGE(__FUNCTION__);
    double phi_min    = param.mat.porosity_min;
    double phi_max    = param.mat.porosity_max;
    double phi_bg     = param.ic.porosity_blob_background;
    const double_vec& bg_mat = param.ic.porosity_blob_background_mat; // per-material background (empty = phi_bg)
    const bool   fix_bottom = param.bc.fix_bottom_porosity;   // pin bottom-boundary phi to the background
    const bool   fix_top    = param.bc.fix_top_porosity;      // pin the free-surface band phi likewise

    // STAGE 1 -- conservative melt transport in the stiff-matrix limit:
    //     Dphi/Dt = -div(q)          (standard magma-dynamics porosity-wave form)
    // The DES Lagrangian mesh moves nearly incompressibly (div(v_mix) ~ 0, so the per-element volume
    // barely changes -- mesh motion advects ~0 net melt), and the matrix compaction is already carried
    // by div(q) through the compaction/pore-pressure coupling. The melt content then evolves purely by
    // the Darcy-flux divergence. var.divq is the smoothed, surface-conservative div(q) from
    // compute_divq (the facet gate's phi row instead under control.compaction_facet_gate), so total melt
    // changes only by the boundary flux: sum(vol*Dphi) = -dt*sum(div(q)*vol), 0 in a no-flux box.
    // A solid-dilation form (1-phi)*div(v_s) or -phi*div(v_s)-div(q) leaks here: its div(v_s)
    // weighting is NOT cancelled by an (absent) advective volume change.
    //
    // Surface handling: melt arriving at the top row leaves through the one-way Darcy valve in
    // compute_darcy_flux (counted in the boundary outflux slots), and bc.surface_extrusion
    // books it as a solid deposit. Nothing intercepts it HERE any more: bc.surface_drain_efficiency deleted a
    // fraction of the net top-row inflow and mat.porosity_background_relax then relaxed the same rows toward
    // phi0 -- both retired as non-conservative scaffolding. The optional bc.fix_top_porosity pin
    // (STAGE 3, default OFF) is the only survivor of that family, and it INHERITS their failure
    // modes rather than escaping them: holding the band flat is itself a one-cell step at the
    // band's inner edge (the sponge at least tapered), under bc.surface_extrusion it
    // re-manufactures the melt the melt-free deposit's dilution removed, and a pin target
    // at or below the element's threshold (cf_phi_c_eff) gives k = 0 and seals the surface
    // valve. It is a boundary condition someone opts into, not a default correction -- read the
    // melt_pinned_top ledger column, not the flag, and do not make any of this unconditional again.
    // (Sixth consequence of the band being pair-owned, recorded here because nothing gates it:
    // on a pinned element pf_new IS pf_pin and the dilatancy supply gate builds pf_f from the
    // identical expression, so g_fill is exactly 0 -- mat.dilatancy_porosity_coeff is structurally inert
    // on the band. Self-consistent for a Dirichlet-hydrostatic row, but do not chase it.)
    if (stages & PHI_TRANSPORT) {
        // Plastic-dilatancy porosity source (mat.dilatancy_porosity_coeff; Stage C3): integrate the
        // per-step rate (compute_dilatancy_source) with the CURRENT dt -- the sub-dt when
        // subcycled, so the full-step increment accumulates across the subcycle in lockstep
        // with the conjugate pf suction applied in evolve_pore_pressure. Attributed to
        // budget slot 3 (melt_plastic) with the REMOVED-sign convention (created = negative).
        bool dilat = param.mat.dilatancy_porosity_coeff > 0.0;
        // Prescribed conversion point source (fluid_source.gaussian_rate): the POROSITY side,
        // Dphi/Dt += Gamma_v (the volume the consumed solid vacates).
        // The conjugate fluid-volume mismatch Gamma_v*(r_rho - 1) lives in evolve_pore_pressure
        // (never one-sided). Applied per (sub)step with the current dt, like the dilatancy
        // source.
        CfMeltSrc msrc = cf_melt_src_setup(param, var.time);
        // Rock melting (fluid_source.melting_law): the same porosity-side insertion from the
        // per-step cache var.rock_melt_rate, booked to its own slot LED_ROCK (led_rock).
        bool rock = param.bc.melting_law != cf_melting_off;        // non-const: gcc 8 rejects const in shared()
        double clamped = 0.0;   // net melt removed by the phi bounds (negative = created); of the phase change only the phi >= 0 floor
        double outflux = 0.0;   // net transport outflux dt*sum(divq*vol): boundary melt loss
        double dilated = 0.0;   // net melt CREATED by plastic dilation (stored negated)
        double srced   = 0.0;   // net melt CREATED by the conversion source (stored negated)
        double rocked  = 0.0;   // net melt CREATED by rock melting (stored negated)
        // From the pf chain's per-element carriers (see parameters.hpp): the pre-smoothing div(q)
        // budget sums and evolve_pore_pressure's health counters, so those kernels need no wait.
        double divq_raw_sum = 0.0, divq_clip_sum = 0.0, deps_max = 0.0, fill_max = 0.0;
        int ny_clamp = 0, n_noconv = 0, n_nonmono = 0, n_hold = 0, n_cavit = 0, n_overfull = 0;
        bool vfs = param.control.compaction_cavitation_finite_strain; // checks phi + vap <= 1; non-const: gcc 8 rejects const in shared()
        // the facet gate's phi row (compute_divq_facet); otherwise the one smoothed divergence
        const double_vec& drow = param.control.compaction_facet_gate ? *var.cf_divq_phi : *var.divq;
        #ifndef ACC
        #pragma omp parallel for default(none) \
            shared(var, porosity, phi_min, phi_max, dilat, msrc, drow, rock, vfs) \
            reduction(+:clamped, outflux, dilated, srced, rocked, divq_raw_sum, divq_clip_sum) \
            reduction(+:ny_clamp, n_noconv, n_nonmono, n_hold, n_cavit, n_overfull) reduction(max:deps_max, fill_max)
        #endif
        #pragma acc parallel loop gang vector reduction(+:clamped, outflux, dilated, srced, rocked, divq_raw_sum, divq_clip_sum) \
            reduction(+:ny_clamp, n_noconv, n_nonmono, n_hold, n_cavit, n_overfull) reduction(max:deps_max, fill_max) async
        for (int e = 0; e < var.nelem; ++e) {
            {
                const double vol = (*var.volume)[e];
                const double raw = (*var.cf_divq_raw)[e];
                divq_raw_sum  += raw * vol;
                divq_clip_sum += ((*var.cf_divq_clip)[e] - raw) * vol;
                const int fl = (int)(*var.cf_ev_flag)[e];
                ny_clamp  += (fl & CF_EV_CLAMPED) != 0;
                n_noconv  += (fl & CF_EV_NOCONV) != 0;
                n_nonmono += (fl & CF_EV_NONMONO) != 0;
                n_hold    += (fl & CF_EV_HELD) != 0;
                n_cavit   += (fl & CF_EV_CAVIT) != 0;
                const double dv = (*var.cf_ev_deps)[e];
                if (dv > deps_max) deps_max = dv;
            }
            double dphi = -var.dt * drow[e];
            outflux -= dphi * (*var.volume)[e];
            if (msrc.on) {
                const double dsrc = (*var.cf_msrc_e)[e] * var.dt;   // per-step cache
                dphi  += dsrc;
                srced -= dsrc * (*var.volume)[e];
            }
            double drk = 0.0;   // this (sub)step's rock melting (+) or freezing (-)
            if (rock) {
                drk = (*var.rock_melt_rate)[e] * var.dt;
                dphi   += drk;
                rocked -= drk * (*var.volume)[e];
            }
            if (dilat) {
                // C3 v2: the EFFECTIVE rate (demand * g_fill from the implicit suction solve
                // in evolve_pore_pressure this substep) -- phi and pf share g_fill exactly.
                const double dpl = (*var.cf_dphi_pl_eff)[e] * var.dt;
                dphi += dpl;
                dilated -= dpl * (*var.volume)[e];
            }
            double phi = porosity[e] + dphi;
            // double phi = porosity[e] + var.dt * (1.0 - porosity[e]) * (*var.edvoldt)[e];
            // The phi bounds clamp TRANSPORT: under rock melting they widen to include phi0 + drk, where
            // melting or freezing alone would take the element, so transport may not push phi past it;
            // phi >= 0 is the one hard floor (a stale freezing rate after transport drained the element).
            const double phi_pc = porosity[e] + drk;
            const double lo = rock ? std::max(std::min(phi_min, phi_pc), 0.0) : phi_min;
            const double hi = rock ? std::max(phi_max, phi_pc) : phi_max;
            if (phi < lo) { clamped -= (lo - phi) * (*var.volume)[e]; phi = lo; }
            if (phi > hi) { clamped += (phi - hi) * (*var.volume)[e]; phi = hi; }
            porosity[e] = phi;
            if (vfs) {
                const double fill = phi + (*var.cf_phi_vap)[e];
                if (fill > 1.0 + 1e-12) ++n_overfull;   // 1e-12: round-off slack
                if (fill > fill_max) fill_max = fill;
            }
        }
        // Cumulative budget (modelname.compaction); var.dt is the SUB-step dt when subcycled, so the
        // accumulation integrates correctly across subcycles.
        #pragma acc wait   // reduction result is read on the host next
        if (n_overfull > 0) {
            int ew = 0;   // serial argmax: this path ends the run
            for (int e = 1; e < var.nelem; ++e)
                if (porosity[e] + (*var.cf_phi_vap)[e] > porosity[ew] + (*var.cf_phi_vap)[ew]) ew = e;
            std::cerr << "Error: melt fraction + vapour porosity exceeds 1 in " << n_overfull << " element(s) at step "
                      << var.steps << " (t = " << var.time / YEAR2SEC << " yr) with control.compaction_cavitation_finite_strain"
                      << " = yes; the worst, element " << ew << " at (";
            for (int d = 0; d < NDIMS; ++d)
                std::cerr << (*var.coord_e)[ew][d] << (d + 1 < NDIMS ? ", " : "");
            std::cerr << "), has phi " << porosity[ew] << " and vap " << (*var.cf_phi_vap)[ew] << ".\n"
                      << "  The finite-strain void keeps the sum below 1, so another phi or void source broke it: the "
                      << "facet gate moves phi and the void with different div(q) rows, the phi_min clamp, void-unaware "
                      << "melting, or a restart from a flag-off state already above 1 (continue such a run with "
                      << "control.compaction_cavitation_finite_strain = no). Writing the current state.\n";
            var.output->write_exact_error(var);
            die(EXIT_INTERNAL_ASSERT);
        }
        // Surface extrusion (bc.surface_extrusion): the melt height leaving through
        // the free surface this substep, per top node -- the nodal Darcy flux after the one-way
        // valve (upward only), vertical component (flat-surface approximation).
        // surface_processes converts it to a solid deposit thickness at the end of the step.
        // Sits after the acc wait above: darcy_flux is written by an async kernel.
        if (param.bc.surface_extrusion && param.control.compaction_facet_gate) {
            // Facet gate: melt VOLUME per top node, a 1/NDIMS share of each adjacent top facet's
            // gated outflux -- exactly what the transport released. surface_processes converts
            // it to a height with the node's horizontal share, the base its ledger reads.
            double_vec& hm = *var.surfinfo.hmelt_extr;
            const double_vec& qtop = *var.surfinfo.cf_qtop;
            double sdt = var.dt;
#ifndef ACC
            #pragma omp parallel for default(none) shared(var, hm, qtop, sdt)
#endif
            #pragma acc parallel loop gang vector async
            for (int i = 0; i < var.surfinfo.ntop; ++i) {
                const int nsup = var.surfinfo.support_surf.size(i);
                const int* sup = var.surfinfo.support_surf.patch(i);
                double s = 0.0;
                for (int k = 0; k < nsup; ++k)
                    s += qtop[sup[k]];
                hm[(*var.surfinfo.top_nodes)[i]] += sdt * s / NDIMS;
            }
        }
        else if (param.bc.surface_extrusion) {
            double_vec& hm = *var.surfinfo.hmelt_extr;
            double sdt = var.dt;
#ifndef ACC
            #pragma omp parallel for default(none) shared(var, hm, sdt)
#endif
            #pragma acc parallel loop gang vector async
            for (int i = 0; i < var.surfinfo.ntop; ++i) {
                const int nt = (*var.surfinfo.top_nodes)[i];
                const double qz = (*var.darcy_flux)[nt][NDIMS-1];
                if (qz > 0.0) hm[nt] += qz * sdt;
            }
        }
        budget[LED_CLAMPED] += clamped;
        budget[LED_OUTFLUX] += outflux;
        budget[LED_PLASTIC] += dilated;
        budget[LED_SOURCE] += srced;
        budget[LED_ROCK] += rocked;
        // Ledger split of [2] (Tier-1 review F8): the clip's domain source/sink [6] and the
        // pre-clip TRUE boundary outflux [7], from the sums compute_divq captured this
        // (sub)step. [2] stays the phi-update-consistent term (smoothed divq; the smoother is
        // conservative, so [2] == [7] + [6] up to round-off -- a live consistency check).
        budget[LED_CLIP] += var.dt * divq_clip_sum;
        budget[LED_OUTFLUX_RAW] += var.dt * divq_raw_sum;

        // evolve_pore_pressure's health counters (last sweep's flags; the solid-row bits are
        // the computing sweep's -- see CF_EV_* in compaction_flow.hpp).
        {
            Variables& mvar = const_cast<Variables&>(var);
            mvar.cf_nyield = ny_clamp;
            if (n_noconv > mvar.cf_nsolve_noconv) mvar.cf_nsolve_noconv = n_noconv;
            if (n_nonmono > mvar.cf_nsolve_nonmono) mvar.cf_nsolve_nonmono = n_nonmono;
            mvar.cf_nhold = n_hold;    // last (sub)step wins, like cf_nyield
            mvar.cf_ncavit = n_cavit;
            // Bulk-yield guard: beyond 1e-3 per step the backward-Euler return strains faster
            // than the elastic state can track.
            if (param.mat.has_bulk_yield && deps_max > 1.0e-3)
                std::fprintf(stderr, "Warning: has_bulk_yield max |deps_v^pl| = %.3e > 1e-3 per step "
                             "(%d elements on yield) -- reduce dt.\n", deps_max, ny_clamp);
        }

        // STAGE 2 -- Dirichlet BOTTOM porosity BC (fix_bottom_porosity): hold the bottom-boundary
        // elements at their background porosity (a fixed-porosity reservoir/inflow condition), so melt
        // entering from below does not accumulate/deplete at the base. Overwrites whatever STAGE 1
        // transported there.
        if (fix_bottom) {
            double pinned = 0.0;   // budget: net melt removed by the pin (negative = reservoir feed)
            #ifndef ACC
            #pragma omp parallel for default(none) shared(var, porosity, bg_mat, phi_bg) \
                reduction(+:pinned)
            #endif
            #pragma acc parallel loop gang vector reduction(+:pinned) async
            for (int e = 0; e < var.nelem; ++e) {
                ConstConnAccessor conn = (*var.connectivity)[e];
                for (int i = 0; i < NODES_PER_ELEM; ++i)
                    if ((*var.bcflag)[conn[i]] & BOUNDZ0) {
                        const double phi_e = cf_bg_phi_elem(var, bg_mat, phi_bg, e);
                        pinned += (porosity[e] - phi_e) * (*var.volume)[e];
                        porosity[e] = phi_e;
                        break;
                    }
            }
            #pragma acc wait   // reduction result is read on the host next
            budget[LED_PINNED] += pinned;
        }

        // STAGE 3 -- Dirichlet TOP porosity BC (bc.fix_top_porosity): hold the free-surface band
        // (BOUNDZ1-touching elements, = var.is_top_elem) at its background porosity. Mirror of the
        // bottom pin above without its inflow: the top face is a one-way OUTFLOW valve already.
        // Runs per subcycle so the next substep's k(phi), S_f(phi) and zeta(phi) see the pinned
        // band -- that makes it a BC, not a per-step correction. AFTER the extrusion hmelt
        // accumulation above (which reads darcy_flux, not phi), so the pin never rewrites what was
        // already booked as erupted.
        if (fix_top) {
            double pinned_top = 0.0;   // removed-sign: positive = deleted, negative = manufactured
            #ifndef ACC
            #pragma omp parallel for default(none) shared(var, porosity, bg_mat, phi_bg) \
                reduction(+:pinned_top)
            #endif
            #pragma acc parallel loop gang vector reduction(+:pinned_top) async
            for (int e = 0; e < var.nelem; ++e) {
                ConstConnAccessor conn = (*var.connectivity)[e];
                for (int i = 0; i < NODES_PER_ELEM; ++i)
                    if ((*var.bcflag)[conn[i]] & BOUNDZ1) {
                        const double phi_e = cf_bg_phi_elem(var, bg_mat, phi_bg, e);
                        pinned_top += (porosity[e] - phi_e) * (*var.volume)[e];
                        porosity[e] = phi_e;
                        break;
                    }
            }
            #pragma acc wait   // reduction result is read on the host next
            budget[LED_PINNED_TOP] += pinned_top;
        }
    }

    // Once-per-mechanical-step stages, run by the subcycled caller (dynearthsol.cxx) with the
    // FULL dt: the advective-volume attribution only. The split is MANDATORY for it: it
    // differences var.volume against var.volume_old, which only advance per mechanical step, so a
    // per-subcycle pass would multiply-count ledger slot LED_VOLADV. It writes no porosity.
    if (!(stages & PHI_REGULARIZE)) {
        return;
    }

    // STAGE 2b -- advective-volume ATTRIBUTION (diagnostic only, once per mechanical step):
    // led_total = sum(phi*vol) also changes by sum(phi*dvol) when the matrix compacts or
    // dilates -- the term the stiff-matrix transport Dphi/Dt = -div(q) deliberately drops
    // (STAGE 1 header). In quiet runs it is hourglass noise, but under vigorous drainage the
    // matrix compacts by ~the erupted melt volume and the closure ledger drifts by ~phi*dV/M0
    // (-1.8% on the R=50 chimney, most of it this term). Attribute it to ledger slot LED_VOLADV
    // with the REMOVED-sign convention so the closure gate stays meaningful in vigorous regimes.
    // Bookkeeping only -- phi is NOT modified. Remesh steps rebuild volume/volume_old, so the tick
    // across a remesh is meaningless (remap already breaks exact closure; remesh books the base
    // re-seat in LED_PINNED). Top elements are skipped: correct_surface_element books their whole
    // change in the step of the move.
    {
        double voladv = 0.0;
        #ifndef ACC
        #pragma omp parallel for default(none) shared(var, porosity) reduction(+:voladv)
        #endif
        #pragma acc parallel loop gang vector reduction(+:voladv) async
        for (int e = 0; e < var.nelem; ++e)
            if (!(*var.is_top_elem)[e])
                voladv -= porosity[e] * ((*var.volume)[e] - (*var.volume_old)[e]);
        #pragma acc wait   // reduction result is read on the host next
        budget[LED_VOLADV] += voladv;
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
            // mstress[Pa]: the RAW stored mean stress -trace(stress)/NDIMS, compression-positive,
            // = P_s (the intrinsic-solid convention, evolve_pore_pressure); consumers rebuild P_t
            // and P_e from the phi and pf columns. Columns are only ever appended (as in .compaction).
            std::fputs("# step\ttime[s]\tdt[s]\telem\tx[m]\tz[m]\tphi\tpf[Pa]\tpf_target[Pa]"
                       "\tP_c[Pa]\tzeta[Pa.s]\tbulkm[Pa]\tedvoldt[1/s]\tP_s_ref[Pa]"
                       "\tmstress[Pa]\n", f);
    }
    else
        f = std::fopen(filename.c_str(), "a");
    if (f == nullptr) {
        die_error(EXIT_IO_OPEN, "cannot open file '", filename, "' for writing");
    }
    std::fprintf(f, "%d\t%.10e\t%.6e\t%d\t%.2f\t%.2f\t%.8e\t%.8e\t%.8e\t%.8e\t%.6e\t%.6e"
                    "\t%.8e\t%.8e\t%.8e\n",
                 var.steps, var.time, var.dt, e,
                 (*var.coord_e)[e][0], (*var.coord_e)[e][NDIMS-1],
                 (*var.porosity)[e], (*var.fluid_pressure)[e], (*var.pf_target)[e],
                 (*var.compaction)[e], (*var.zeta)[e], var.mat->bulkm(e),
                 (*var.edvoldt)[e],
                 (*var.ref_pressure_e)[e],
                 -trace((*var.stress)[e]) / NDIMS);
    std::fclose(f);
}


void compute_solid_velocity(const Param& param, const Variables& var, array_t& vel_s)
{
    PROFILE_RANGE(__FUNCTION__);
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel_s)
    #endif
    #pragma acc parallel loop gang vector async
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
    #ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel)
    #endif
    #pragma acc parallel loop gang vector async
    for (int i=0; i<var.nnode; ++i) {
        ArrayAccessor v = vel[i];
        ConstArrayAccessor vs = (*var.vel_s)[i];
        ConstArrayAccessor vd = (*var.vel_d)[i];
        const double phi = (*var.phi_n)[i];
        for (int d=0; d<NDIMS; ++d)
            v[d] = vs[d] + phi*vd[d];
    }
}