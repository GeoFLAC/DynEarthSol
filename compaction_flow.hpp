#ifndef DYNEARTHSOL3D_COMPACTION_FLOW_HPP
#define DYNEARTHSOL3D_COMPACTION_FLOW_HPP

#include <cmath>

// ---- compaction-flow constitutive closures (single source) --------------------------------------------
// STRESS CONVENTION (Tier-1 Stage 1): var.stress is the INTRINSIC SOLID stress everywhere,
// compaction-flow on or off, pair or legacy. Mixture quantities are derived at the consumer:
// update_force's split sigma_mix = (1-phi)*sigma - phi*Pf*I delivers the total stress to
// momentum; P_t = (1-phi)*P_s + phi*P_f and P_e = P_t - P_f = (1-phi)*(P_s - P_f). The Y&P
// pair kernel works internally in (P_t, P_e) and converts at its read/writeback boundary
// (evolve_pore_pressure). Under a hydrostatic P_f the equilibrium intrinsic solid pressure
// is EXACTLY the solid-density lithostat rho_s*g*z = ref_pressure -- the identity that makes
// the analytic reference the right anchor for P_s consumers.
//
// Phi-EXPLICIT compaction flow (McKenzie) closure kernels, in the melting.hpp free-function style.
// They take phi as an argument (not an element index) because the call sites choose WHICH phi
// to evaluate: the raw transported porosity (compute_dt, compute_compaction) or the
// NMD-smoothed phi_coeff (compute_darcy_flux, evolve_pore_pressure with compaction_coeff_smooth), and
// two callers (input.cxx validation, background_compaction_length) run where only Param exists.
// Element-indexed EFFECTIVE properties (mixture rho, melt-weakened visc) live in MatProps.

// Percolation threshold phi_c for the permeability law (single definition; was duplicated in
// compute_darcy_flux and compute_dt with "must match" comments).
constexpr double CF_PHI_PERCOLATION = 0.0;

// Source of the solid pressure P_s that the FLUID coupling reads (pf_target, P_c clamp,
// hydrofracture cap threshold): the analytic ref_pressure LITHOSTAT vs -tr(sigma)/NDIMS.
// NO LONGER A USER KNOB (2026-07-29 retirement; Tier-1 Stage 5 doc fix): input.cxx DERIVES
// ps_from_ref := !compaction_yp_pair -- the pair owns the trace, every other mode uses the ref
// anchor. The consumer sites (compute_compaction, evolve_pore_pressure, write_cf_budget)
// all read the same derived flag; the old dt_cf_pe gate for the raw non-pair trace read is
// retired with the combination that needed it. Under the Stage-1 intrinsic-solid convention
// the ref lithostat rho_s*g*z IS the equilibrium P_s (see the convention note above). Why
// the ref anchor is right for every non-pair rheology:
//  - rh_viscous: the element mean stress is the elastic penalty K*tr(es) -- K-amplified grid
//    noise (see compute_compaction).
//  - rh_maxwell (and the maxwell sub-branch of rh_evp): the incremental mean stress is a
//    PERMANENT elastic memory; reading it (false) closes two loops (fast: divq -> eigenstrain*K ->
//    P_s -> pf -> divq, bounded only by dt_cf_pe at heavy dt cost; slow: wave-passage
//    imprints -> standing P_s holes -> melt traps). Relaxing the memory instead (maxwell
//    bulk_relax) removes the pf ANCHOR and stalls the magmon (2026-07-03: both attractors
//    failed). Diagnosed & gated: De->0 recovery passed at 0.18% with the ref anchor.
//  - rh_ep / rh_evp (+_rsf, Stage 2): the effective-stress YIELD shift (sigma' = sigma + pf,
//    rheology.cxx) and the fault-valve path (shear-band edvoldt -> P_c -> pf_target) are
//    INDEPENDENT of the P_s source and stay fully active -- the pf-into-yield physics does
//    not require the fluid to read the stress trace. What IS lost (for all rheologies with
//    the default) is pf responding to genuine dynamic mean-stress changes (topographic growth,
//    surface loading): use control.compaction_fixed_stress (the RATE-form fixed-stress coupling below), which
//    supplies exactly that response without reading the trace LEVEL (the maxwell campaign showed
//    the level-read is anchor-critical and unstable). (The raw trace-LEVEL read is no longer
//    representable -- the retired combination lives in git history and analysis/examples/37.)
// Porosity floor for phi^-m_visc and q/phi divisions.
// In an OpenMP default(none) loop write +CF_PHI_EPS where a reference would bind to it (std::max,
// ?:): gcc does not predetermine a constexpr global there.
constexpr double CF_PHI_EPS = 1.0e-8;

// The compaction-flow fluid: master's per-material lists, one value for all materials under compaction flow
// (validate_parameters checks it), so each reader takes entry 0 and keeps its scalar
// arithmetic. Per-element reads come with one porosity field (#157 step 5).
#pragma acc routine seq
inline double cf_rho_f(const Param& p)  { return p.mat.fluid_rho0[0]; }
#pragma acc routine seq
inline double cf_beta_f(const Param& p) { return 1.0 / p.mat.fluid_bulk_modulus[0]; }
#pragma acc routine seq
inline double cf_eta_f(const Param& p)  { return p.mat.fluid_visc[0]; }
#pragma acc routine seq
inline double cf_cp_f(const Param& p)   { return p.mat.fluid_heat_capacity[0]; }
#pragma acc routine seq
inline double cf_perm0(const Param& p)  { return p.mat.hydraulic_perm[0]; }
#pragma acc routine seq
inline double cf_n_perm(const Param& p) { return p.mat.permeability_exponent[0]; }

// Permeability k(phi) = perm0 * max(phi - phi_c, 0)^n_perm. Cubic fast path: n_perm = 3 is the
// standard (and hot) case; pow with a double exponent is ~20x the cost of two multiplies and
// this runs per element per (sub)step. Returns 0 at/below the percolation threshold.
#pragma acc routine seq
inline double cf_permeability(double phi, double perm0, double n_perm)
{
    double eff_phi = phi - CF_PHI_PERCOLATION;
    if (eff_phi <= 0.0) return 0.0;
    const double kphi = (n_perm == 3.0) ? eff_phi * eff_phi * eff_phi
                                        : std::pow(eff_phi, n_perm);
    return perm0 * kphi;
}

// Fluid storage, PER FLUID-EQUATION MODE (Tier-1 Stage 2; Y&P 2015 eqs. 9-13, review F1/F2).
// The pre-Stage-2 single form phi*beta_f + (1-phi)/K_drained matched NEITHER mode's law
// (its comment called K_drained the grain modulus); the review's ALPHA-1/ALPHA-2 pair showed
// the honest coefficient is mode-dependent:
//
//  - PAIR (compaction_yp_pair): the true Biot CONSTANT-STRAIN storage 1/M = phi*beta_f +
//    (alpha - phi)*beta_s, with alpha = mat.biot_coeff and beta_s = 1/mat.bulk_modulus_s
//    (MatProps::beta_mineral). alpha = 1 DECLARES incompressible grains, so the grain term
//    is dropped identically there (beta_s is irrelevant by definition of the limit --
//    passing the registered 37 GPa grain default through (1-phi)*beta_s would contradict
//    the declared alpha and dominate phi*beta_f). Frame elasticity reaches the fluid row
//    ONLY through the conjugate (1/K)dPe/dt exchange in evolve_pore_pressure -- never
//    through storage (Y&P eq. 10; the missing term was review F2).
//  - LEGACY relaxation path: the CONSTANT-TOTAL-STRESS storage S_sigma = phi*beta_f +
//    alpha^2/K_drained, at G << K the Terzaghi consolidation storage: the right coefficient for a
//    pf equation with no explicit solid-coupling term.
#pragma acc routine seq
inline double cf_storage_pair(double phi, double beta_f, double alpha, double beta_s)
{
    return (alpha >= 1.0) ? phi * beta_f
                          : phi * beta_f + (alpha - phi) * beta_s;
}

#pragma acc routine seq
inline double cf_storage_legacy(double phi, double beta_f, double alpha, double bulkm_e)
{
    return phi * beta_f + alpha * alpha / bulkm_e;
}

// Fixed-stress stabilized storage: the CONSTANT-STRAIN Biot storage plus exactly ONE stabilizer
// c*alpha^2/K_d (Mikelic & Wheeler's beta_FS). Not cf_storage_legacy + c/K: S_sigma already holds
// an alpha^2/K term, and a second one overdamps the split's pf response by (1+c)/c.
#pragma acc routine seq
inline double cf_storage_fixed_stress(double phi, double beta_f, double alpha,
                                       double beta_s, double bulkm_e, double c_fs)
{
    return cf_storage_pair(phi, beta_f, alpha, beta_s)
           + c_fs * alpha * alpha / bulkm_e;
}

// Background matrix shear viscosity eta_s for delta_c estimates and the RK4 magmon seeder, the one
// priority rule: eta_override (ic.porosity_blob_eta_s) when > 0, else visc_fixed[mattype_ref] when > 0,
// else visc_min. Arguments, as validate_parameters calls it before p.mat.visc_fixed fills.
inline double cf_background_eta_s(double eta_override, double visc_fixed_ref, double visc_min)
{
    if (eta_override > 0.0) return eta_override;
    if (visc_fixed_ref > 0.0) return visc_fixed_ref;
    return visc_min;
}

// Background compaction-length bundle at phi0, the one formula of the seeder, the banner and
// background_compaction_length (cf_delta_c_bg in compaction_flow.cxx).
struct CfDeltaCBg {
    double delta_c;   // sqrt((rz_m + c_dev)*eta_bg*perm/eta_f); 0 when phi0/perm0/eta_f unset
    double eta_bg;    // eta_s*exp(-aphi0), clamped to [compaction_weakened_viscosity_floor, visc_max] as MatProps::visc
    double aphi0;     // porosity_weakening*phi0
    double rz_m;      // r_zeta*phi0^-m_visc share of the bulk compaction resistance
    double c_dev;     // 2*(NDIMS-1)/NDIMS deviatoric share (the classic "+ 4/3 eta" term)
    double perm;      // perm0*phi0^n_perm (background permeability; 0 when phi0 unset)
};
CfDeltaCBg cf_delta_c_bg(const Param& param, double eta_s_resolved);

// Compaction (bulk) viscosity zeta = r_zeta * eta_s * max(phi, CF_PHI_EPS)^-m_visc, with the
// m_visc = 0 (porosity-independent) fast path skipping the per-element pow entirely.
#pragma acc routine seq
inline double cf_compaction_viscosity(double phi, double eta_s, double r_zeta, double m_visc)
{
    if (m_visc == 0.0) return r_zeta * eta_s;
    const double phi_safe = (phi > CF_PHI_EPS) ? phi : CF_PHI_EPS;
    return r_zeta * eta_s * std::pow(phi_safe, -m_visc);
}

// Decompaction-weakening sigmoid g = zeta_eff/zeta in [1/R, 1] (Rass, Duretz & Podladchikov
// 2019, GJI 218:1591, Eq. 8; mat.decompaction_weakening): the compaction viscosity drops by 1/R where
// the matrix DECOMPACTS (P_e < -lam), smoothly: the tanh width lam is the regularization, never a
// Heaviside. The pair kernel (evolve_pore_pressure) and the .compaction writer both call it.
#pragma acc routine seq
inline double cf_decomp_g(double P_e, double invR, double lam)
{
    return 1.0 + 0.5 * (invR - 1.0) * (1.0 + std::tanh(-P_e / lam));
}

// LOCAL compaction length delta_c = sqrt(k * zeta_eff / eta_f), zeta_eff = zeta * g_eff
// (g_eff from cf_decomp_g under decompaction weakening, 1 otherwise; k from
// cf_permeability). SINGLE SOURCE for the delta_c formula: shared by the .compaction dc_h_min
// resolution monitor (Output::write_cf_budget) and the delta_c-legality mesh-refinement
// metric (doc/dev/compaction-flow-mesh-refinement.md) -- consumers that disagree are the bug
// (the cf_pair_owns precedent). Callers gate on k > 0 && zeta > 0 (percolating elements);
// below the percolation threshold the length is undefined, NOT zero -- a drained band at
// k = 0 still needs a resolution constraint (PRD open question 1), so never fold the gate
// into this function.
//
// Two conventions on purpose, as they measure different lengths. This BULK-only length is the
// scale of the pf/compaction diffusion operator that the monitor and the mesh metric resolve; the
// mmg_dc_nodes = 6 band is calibrated on it (doc/dev/compaction-flow-mesh-refinement.md). cf_delta_c_bg
// (banner, seeder) adds the deviatoric share C_dev = 2*(NDIMS-1)/NDIMS: the momentum balance also
// resists 1-D compaction with 2*eta*(dv/dz - div v/NDIMS), so a travelling wave's width follows
// the total resistance (without C_dev the seeded wave is ~35 % too narrow, ic.cxx). The ratio is
// sqrt((rz_m + C_dev)/rz_m), 1.41x at r_zeta = 1 in 2-D and 1.53x in 3-D: unifying the two changes
// every dc-armed mesh by that factor; undecided (doc/dev/compaction-flow-mesh-refinement.md, section 1).
// Both are printed, named, at startup.
#pragma acc routine seq
inline double cf_delta_c(double k, double zeta, double g_eff, double eta_f)
{
    return std::sqrt(k * zeta * g_eff / eta_f);
}

// The element size h of every dc/h ratio: 2-D sqrt(2A) (right-isosceles legs), 3-D cbrt(6V)
// (unit-simplex edges). The metric machinery's equilateral h (1.075x / 1.12x larger) and
// compute_dt's altitude 2A/L_max differ: every delta_c-legality consumer (the .compaction column, the
// metric target, the trigger) uses this one, so the log column is the acceptance metric, and the
// target's headroom factor absorbs the offset to the metric machinery.
#pragma acc routine seq
inline double cf_dc_elem_size(double vol)
{
#ifdef THREED
    return std::cbrt(6.0 * vol);
#else
    return std::sqrt(2.0 * vol);
#endif
}

// Does the Y&P visco-elastic pair OWN this element's volumetric law? (control.compaction_yp_pair,
// control.compaction_yp_pair_top.) The pair historically skipped the free-surface band -- var.is_top_elem,
// which is the nodal SUPPORT of every BOUNDZ1 node, i.e. ~2 element rows, not one -- leaving those
// elements on the legacy pre-pair stack (pf_target relaxation, hydrofracture cap, Maxwell P_c,
// sigma_c in momentum, full elastic dv). That band's volumetric leak rate is EXACTLY ZERO while the
// interior's is r_b = K*dt/((1-phi)*zeta) ~ 0.36 per step, so one element edge separates a bounded
// operator from an unbounded one, and a mean-stress excursion in the band has nothing to decay it:
// measured +1.755e5 Pa coherent offset in P_t - ref_pressure_e, and a one-frame 3-4-element
// dilational blister (P_t -> 9x the local lithostat) that killed a 216-kyr run (2026-07-30
// investigation; benchmarks-cores/benchmark-evp). compaction_yp_pair_top hands the band to the pair too,
// with the hydrostatic pf pin becoming the pair's fluid-row Dirichlet constraint instead of a
// post-hoc overwrite.
//
// EVERY consumer of "does the pair own this element" must ask through THIS predicate. They
// disagreed once -- update_force applied its gate globally while the kernel's was per-element --
// and that gap was itself the bug (fixed by keeping sigma_c on the band). With pair_top = false
// this returns literally the historical `yp_pair && !is_top`, so flag-off runs are bit-exact.
#pragma acc routine seq
inline bool cf_pair_owns(bool yp_pair, bool pair_top, bool is_top)
{
    return yp_pair && (pair_top || !is_top);
}

// Prescribed solid<->fluid conversion point source (doc/dev/compaction-flow-melting.md):
// a Gaussian ball of volumetric conversion rate Gamma_v [1/s] (melting > 0, freezing < 0),
// gated in model time -- the TEST harness for the mass-conserving phase-change plumbing, no
// thermodynamics. The conversion is two-sided (the labyrinth hard rule -- never one-sided):
//   update_porosity:        Dphi/Dt      += Gamma_v            (vacated-solid volume, slot 7)
//   evolve_pore_pressure:   S_f dP_f/dt  += Gamma_v*(r_rho-1)  (created-fluid vs vacated-solid
//                                            volume mismatch, r_rho = rho_s/rho_f)
// r_rho < 1 (a fluid denser than its solid): melting CONTRACTS (pf suction), freezing expands.
// r_rho > 1 (rock): melting expands, pf rises. No solid-row eigenstrain: at alpha = 1 the pair's
// (P_f - pf0) exchange already carries the fluid-row change into P_t, and the magma-dynamics forms
// have no stress-free phase-change strain, so one would double-count. The porosity source, the pf
// source and compute_dt's limiter evaluate the SAME field: build the struct once per caller with
// cf_melt_src_setup and evaluate per element with cf_melt_src.
struct CfMeltSrc {
    bool   on = false;       // rate != 0 and var.time inside [t0, t1)
    double rate = 0.0;       // peak Gamma_v [1/s] (melting > 0, freezing < 0)
    double inv_2r2 = 0.0;    // 1 / (2 sigma^2)
    double xc[NDIMS] = {};   // absolute (Eulerian, fixed) center
};
CfMeltSrc cf_melt_src_setup(const Param& param, double time);

// r2 = squared distance from the element centroid to s.xc, from the caller (the centroid
// accessor type differs between the plain and SYCL builds). Early-out beyond ~26 sigma (exp
// argument < -700): this runs domain-wide per substep per PT sweep in evolve_pore_pressure.
#pragma acc routine seq
inline double cf_melt_src(const CfMeltSrc& s, double r2)
{
    const double a = r2 * s.inv_2r2;
    if (a > 700.0) return 0.0;
    return s.rate * std::exp(-a);
}

// Magma solitary-wave (magmon) phase-speed EIGENVALUE, in units of the background separation
// velocity w0 = q0/phi0 (q0 = k(phi0)*delta_rho_eff*g/eta_f). For the 1-D compaction equation
//   phi~_t + (phi~^n)_z = [phi~^n (zeta~(phi~) phi~_t)_z]_z     (phi~ = phi/phi0, z in delta_c)
// a traveling wave connecting the background phi~=1 to the peak A exists only at
//   c = int_1^A zeta~(s)(1 - s^-n) ds  /  int_1^A zeta~(s)(s-1) s^-n ds ,
// where zeta~(f) = zeta(phi0*f)/zeta(phi0) is the NORMALIZED compaction-viscosity profile.
// The TOTAL compaction resistance in DES is zeta_dyn(phi) = eta(phi)*(r_zeta*phi^-m_visc + C),
// where C = 2*(NDIMS-1)/NDIMS is the deviatoric viscous contribution the momentum solver adds
// to 1-D compaction (the classic "zeta + 4/3 eta"; C = 1 in 2-D from the NDIMS-trace
// deviator convention -- true plane strain would give 4/3) and the
// melt-weakened matrix viscosity is eta(phi) = eta_s*exp(-porosity_weakening*phi) (MatProps::visc,
// framework branch). Normalized:
//   zeta~(f) = exp(-aphi0*(f-1)) * (rz_frac*f^-m_visc + 1 - rz_frac),
//   aphi0 = porosity_weakening*phi0,  rz_frac = r_zeta*phi0^-m / (r_zeta*phi0^-m + C).
// For m_visc = 0 and aphi0 = 0 this reduces to the classic c = 2A+1 (n = 3), for ANY rz_frac.
// NOTE the melt weakening SLOWS the wave: e.g. n=3, A=3, aphi0=0.75 gives c = 6.05 vs the
// unweakened 7. Composite-Simpson quadrature; shared by the ic.cxx magmon seeder and the
// input.cxx diagnostics so the printed theoretical speed matches what is actually seeded.
inline double cf_magmon_speed(double A, double n_perm, double m_visc, double aphi0,
                               double rz_frac = 1.0)
{
    if (A <= 1.0 + 1.0e-12) return n_perm;   // infinitesimal-amplitude kinematic-wave limit
    const int NQ = 2000;
    const double hq = (A - 1.0) / NQ;
    double I1 = 0.0, I2 = 0.0;
    for (int i = 0; i <= NQ; ++i) {
        const double s = 1.0 + i * hq;
        const double w = (i == 0 || i == NQ) ? 1.0 : (i % 2 ? 4.0 : 2.0);
        const double sn = std::pow(s, -n_perm);
        const double zt = (rz_frac * std::pow(s, -m_visc) + 1.0 - rz_frac)
                        * std::exp(-aphi0 * (s - 1.0));
        I1 += w * zt * (s - 1.0) * sn;
        I2 += w * zt * (1.0 - sn);
    }
    return I2 / I1;
}

// YPC15 finite-phi0 eigenvalue for the PAIR coupling (Yarushina, Podladchikov & Connolly 2015,
// JGR 120:4843, Eqs. 17-18 -- the exact wave-frame system with every (1-phi) retained --
// separated under the same zeta~(f) weight as above; derivation in
// doc/dev/compaction-flow-yp-pair.md, section 8):
//   omega_bary = [ int zt dx - (1-phi0)^2 int zt x^-n (1-phi0 x)^-2 dx ]
//              / [ int zt (x-1) x^-n (1-phi0 x)^-2 dx ],   x in [1, A].
// Reduces EXACTLY to cf_magmon_speed as phi0 -> 0. omega_bary is BARYCENTRIC (zero net volume
// flux -- the frame the shape ODE lives in); DES pins the far-field solid, so the LAB speed the
// banner prints and the xcorr gates measure is omega_bary + phi0*(1-phi0). The LEGACY coupling
// must keep cf_magmon_speed: its pf_target anchors to the constant-density reference lithostat,
// handing the fluid the small-phi buoyancy by construction (measured: legacy 96.9% of 2A+1,
// pair 96-99% of THIS law at A = 2-3, phi0 = 0.03: 4.518/6.174/7.777 vs 5/7/9).
// The zeta~(f) weighting at finite phi0 extends the note's constant-zeta derivation by
// analogy (self-consistent with the seeded shape ODE); unmeasured against the weakened
// pair continuum -- score a porosity_weakening > 0 pair magmon arm when one next runs.
inline double cf_magmon_speed_pair_bary(double A, double n_perm, double m_visc, double aphi0,
                                         double phi0, double rz_frac = 1.0)
{
    const double om = 1.0 - phi0;
    // infinitesimal-amplitude limit of the quadrature ratio (-> n_perm as phi0 -> 0)
    if (A <= 1.0 + 1.0e-12) return n_perm * om * om - 2.0 * phi0 * om;
    const int NQ = 2000;   // converged < 1e-9 over the legal domain; mirrors cf_magmon_speed
    const double hq = (A - 1.0) / NQ;
    double I1 = 0.0, Ia = 0.0, Ib = 0.0;
    for (int i = 0; i <= NQ; ++i) {
        const double x = 1.0 + i * hq;
        const double w = (i == 0 || i == NQ) ? 1.0 : (i % 2 ? 4.0 : 2.0);
        const double zt = (rz_frac * std::pow(x, -m_visc) + 1.0 - rz_frac)
                        * std::exp(-aphi0 * (x - 1.0));
        const double xn = std::pow(x, -n_perm);
        const double u  = 1.0 - phi0 * x;
        Ia += w * zt;
        Ib += w * zt * xn / (u * u);
        I1 += w * zt * (x - 1.0) * xn / (u * u);
    }
    return (Ia - om * om * Ib) / I1;
}

// Lab-frame (far-field-solid-at-rest) pair speed: what DES's instruments measure.
inline double cf_magmon_speed_pair(double A, double n_perm, double m_visc, double aphi0,
                                    double phi0, double rz_frac = 1.0)
{
    return cf_magmon_speed_pair_bary(A, n_perm, m_visc, aphi0, phi0, rz_frac)
         + phi0 * (1.0 - phi0);
}
// --------------------------------------------------------------------------------------------

// Compaction flow (McKenzie compaction) flow.
//
// Step 2: the Darcy segregation flux only. Given the element-centered pore pressure
// (var.fluid_pressure) and porosity phi (= var.porosity), compute the buoyancy-driven
// Darcy flux on a staggered grid (pf on elements, projected to nodes; flux back on
// elements), matching the 1-D prototype TwoPhaseFlowModel.py:
//
//     q = -(k/eta_f) * (grad(P_f) + rho_f * g * z_hat)        (prototype line 288)
//
// implemented in the equivalent head form q = -(k/eta_f) * grad(psi), psi = P_f + rho_f*g*z,
// which is exact for linear elements (rho_f constant) and gives q == 0 at the hydrostatic IC.
// k(phi) = hydraulic_perm * phi^permeability_exponent (prototype get_permeability). q is a VECTOR (NDIMS
// components) driven by both the lateral and vertical pore-pressure gradient plus buoyancy;
// the full nodal vector is stored in darcy_flux. The Darcy (segregation) velocity
// vel_d = q / phi (intrinsic pore-fluid velocity, prototype vel_d) is also produced.
//
// compute_darcy_flux itself is read-only w.r.t. the mechanical solver (it writes only the
// diagnostic segregation fields darcy_flux/vel_d). But the compaction flow-flow flag as a whole DOES
// change the momentum balance: with porosity_evolution_option = 3 enabled, update_force (fields.cxx)
// assembles the effective mixture stress sm = (1-phi)*sigma - phi*Pf*I plus the (1-phi)*
// compaction-resistance term, and the solver advances the solid velocity vel_s (see
// compute_solid_velocity / adjust_mixture_velocity). The porosity evolution, pore-pressure
// relaxation, mixture-stress coupling and velocity split once deferred to "later steps" are now
// all implemented (evolve_pore_pressure, update_porosity, compute_solid_velocity,
// adjust_mixture_velocity below). Flag-off and flag-on mechanics are therefore NOT identical.
void compute_darcy_flux(const Param& param, const Variables& var,
                        array_t& darcy_flux, array_t& vel_d);
// Per element: the compaction viscosity zeta, the Maxwell-relaxed compaction pressure P_c (which
// update_force reads outside the pair) and the attractor pf_target = P_s - P_c, P_s the
// reference lithostat off the pair.
void compute_compaction(const Param& param, const Variables& var,
                        double_vec& zeta, double_vec& compaction, double_vec& pf_target);

void compute_divq(const Param& param, const Variables& var, double_vec& divq);


// Fixed-stress RATE-form coupling (control.compaction_fixed_stress; Kim, Tchelepi & Juanes 2011; Mikelic &
// Wheeler 2013): its S_eff must match evolve_pore_pressure's and the dt_cf CFL's. Call once per
// mechanical step, full dt, above the compaction-flow subcycle, after update_stress/NMD. ps_old is
// checkpointed; it refills at init, after a remesh, and on a restart whose frame lacks it.
void apply_fixed_stress_rate(const Param& param, const Variables& var,
                             double_vec& fluid_pressure, double_vec& ps_old);

// Undrained-split pf co-update (control.compaction_undrained, exclusive with compaction_fixed_stress):
// dpf = -M*edvoldt*dt. Call once per mechanical step, full dt, above the compaction-flow subcycle branch.
void apply_undrained_split(const Param& param, const Variables& var, double_vec& fluid_pressure);



// Pore-pressure evolution (prototype PORE PRESSURE EVOLUTION block): semi-implicit (IMEX) step for
//   dP_f/dt = -div(q)/S_f + (Pf_target - P_f)/tau,   tau = S_f*zeta
// with the PER-MODE storage S_f (cf_storage_pair / cf_storage_legacy above); the pair
// branch replaces the relaxation with the Y&P row + conjugate elastic exchange.
// The diffusion term -div(q)/S_f is explicit (CFL-bounded by dt_cf); the relaxation term is treated
// implicitly (backward Euler, unconditionally stable): P_f^new = [P_f + dt*(-div(q)/S_f) +
// (dt/tau)*Pf_target] / (1 + dt/tau).
// where div(q) is the FEM divergence of the element Darcy flux (projected to nodes, then
// differentiated). Updates fluid_pressure in place. Run after compute_darcy_flux + compute_compaction.
// pf_base (optional): advance FROM this frozen state instead of fluid_pressure itself -- the PT-sweep
// hook (cf_coupled_sweeps), so repeated calls refine the same time step. nullptr = legacy.
// Returns the number of elements clamped by the bulk yield surface (mat.has_bulk_yield;
// 0 when the flag is off) -- the main loop stores it in var.cf_nyield for modelname.compaction.
// omega: the PT-sweep damping factor (control.compaction_pt_relax), applied INSIDE the kernel so the
// pair's trace writeback uses the SAME blended pf that is stored -- blending outside (the
// pre-Stage-2 scheme) desynchronized (P_s, pf) by (1-phi)*(1-omega)*(F - pf_prev) per
// substep, a pf-drift-proportional spurious P_e driver (measured +22.6% on the T-D pair
// arm once the Stage-2 exchange made pf move). omega = 1 (default) is the undamped
// single-pass path, bit-exact with the pre-Stage-2 kernel there.
int evolve_pore_pressure(const Param& param, const Variables& var, double_vec& fluid_pressure,
                         const double_vec* pf_base = nullptr, double omega = 1.0);

// One coupled compaction flow (sub)step {darcy flux -> compaction -> div q -> pf}, refined by damped
// fixed-point sweeps when control.compaction_pt_sweeps > 1 (omega = control.compaction_pt_relax) -- the damped
// pseudo-transient iteration of Rass, Duretz & Podladchikov (2019, Geophys. J. Int.
// 218:1591-1616; accelerated variant: Rass et al. 2022, Geosci. Model Dev. 15:5757-5786)
// specialized to a fixed sweep count: each sweep
// re-evaluates flux/compaction/divq at the latest pf iterate but advances pf and P_c from the
// FROZEN substep-start state, closing the single-pass operator-split lag within the step.
// Stage-3 prerequisite (doc/dev/compaction-flow-yp-pair.md): the viscoelastic
// effective-pressure pair is supercritical as a one-pass IMEX and needs the converged coupling.
// The caller advances porosity once afterwards, with the converged div q. sweeps = 1 is
// bit-exact legacy behavior. Returns the LAST pf pass's bulk-yield clamp count (see
// evolve_pore_pressure).
int cf_coupled_sweeps(const Param& param, const Variables& var);

// Plastic-dilatancy porosity source rate (mat.dilatancy_porosity_coeff; Stage C3): fills
// var.cf_dphi_pl_rate from this step's delta_plstrain. Call ONCE per mechanical step at
// the top of the compaction-flow block (with the mechanical dt, before any subcycle division); no-op
// when the flag is off. update_porosity and evolve_pore_pressure consume the rate.
// RETURNS the step's max Lambda_dil = dphi_pl/(S_f*p*) -- one step's conjugate pf suction in
// units of the compaction pressure scale (0 when the flag is off). The caller accumulates it
// into var.cf_lam_dil_max for the .compaction lam_dil_max health column; see the definition in
// compaction_flow.cxx for why this replaced the per-step delta_plstrain stderr warning.
double compute_dilatancy_source(const Param& param, const Variables& var, double_vec& rate);

// Porosity (conservative MELT transport, stiff-matrix / magma-dynamics limit):
//   Dphi/Dt = -div(q)   (+ Gamma/rho_s once melt production is added)
// With var.divq = div(q):  porosity[e] -= dt*divq[e], clamped to [porosity_min, porosity_max].
// The DES mesh moves nearly incompressibly (div(v_mix) ~ 0), so melt content evolves purely by the
// Darcy-flux divergence. With sum(div(q)*vol)=0 (no-flux box, conservative surface treatment in
// evolve_pore_pressure) this conserves total melt exactly. The solid-dilation form (1-phi)*div(v_s)
// and the naive flux form -phi*div(v_s)-div(q) both leaked, because their div(v_s) weighting is not
// cancelled by an (absent) advective volume change. Must run AFTER evolve_pore_pressure (needs the
// current, surface-conservative div(q)). The solid dilation div(v_s) (formerly passed as edvoldt)
// is no longer consumed and was removed from the signature (commit acc8fc0). Run once per real step
// (or once per compaction-flow subcycle when control.compaction_substep_max > 1, see dynearthsol.cxx).
//
// Stage selection (compaction-flow subcycling): PHI_TRANSPORT = the CFL-coupled melt transport (stage 1
// divq update + surface drain, stage 2 bottom reservoir pin) that must advance with pf every
// subcycle; PHI_REGULARIZE = the rate-based, dt-scaled corrections (stage 3 boundary-band
// relaxation, stage 4 global phi diffusion) whose per-step effect scales with dt, so the
// subcycled caller applies them ONCE per mechanical step with the full dt instead of nsub times
// with dt/nsub (equivalent to O(dt^2), and saves ~5 parallel regions per subcycle). PHI_ALL = legacy.
enum PhiUpdateStages { PHI_TRANSPORT = 1, PHI_REGULARIZE = 2, PHI_ALL = 3 };
void update_porosity(const Param& param, const Variables& var, double_vec& porosity,
                     int stages = PHI_ALL);

void compute_solid_velocity(const Param& param, const Variables& var, array_t& vel_s);
void adjust_mixture_velocity(const Variables& var, array_t& vel);

// Background McKenzie compaction length delta_c = sqrt(zeta*k/eta_f), evaluated at the background
// porosity phi0 = ic.porosity_blob_background (zeta = r_zeta*eta_s*phi0^-m_visc, k = perm0*phi0^n_perm,
// eta_s = visc_fixed[mattype_ref], falling back to visc_min if that is <=0). Same value DES reports at
// startup. Computed once and stored in var.delta_c_bg (init/restart); sets the near-surface relaxation band.
double background_compaction_length(const Param& param);

// The FLUID REFERENCE column (compression-positive pf) at height z. Every site that needs the
// hydrostatic pore pressure calls this one function, so the sites stay bit-equal. Hung from the
// surface elev. Build the struct once per caller with cf_datum_setup.
struct CfDatum {
    double rho_f_g = 0.0;    // rho_f * gravity
};
CfDatum cf_datum_setup(const Param& param, const Variables& var);

#pragma acc routine seq
inline double cf_pf_datum(const CfDatum& d, double z, double elev)
{
    return -d.rho_f_g * (z - elev);
}

// Compaction-flow boundary conditions, factored out (like apply_vbcs / apply_stress_bcs) so they can be
// re-applied wherever the fields are rebuilt -- notably AFTER REMESHING, which reconstructs fluid_pressure
// via SPR and zeroes the nodal segregation fields without re-imposing these conditions.
//
// apply_pf_top_bc: Dirichlet pore pressure on the TOP-surface elements only, pinned to the
//   hydrostatic reference pf = -rho_f*g*z_c. The interior / side walls / base are left unpinned (the
//   no-flux BC keeps them hydrostatic with zero flux). Called at the end of evolve_pore_pressure.
// topo_cached: pass the per-step var.surf_topo inside the compaction-flow block (mesh frozen within
// subcycles); nullptr (post-remesh, stale surf_topo) does a local elev_only build.
struct SurfaceTopo;
void apply_pf_top_bc(const Param& param, const Variables& var, double_vec& fluid_pressure,
                     const SurfaceTopo* topo_cached = nullptr);

// Per-STEP cache of the nodal reference head psi_ref_n = var.surf_ref->pressure(node)
// (rock and loading water, as ref_pressure_e), consumed by compute_darcy_flux's projection (frozen within the subcycles).
// Call once per mechanical step, right after var.surf_ref->build.
void build_cf_psi_ref(const Param& param, const Variables& var, double_vec& psi_ref_n);

// Per-step probe CSV (sim.has_compaction_probe): one line per mechanical step to <modelname>.probe for
// the element nearest the fractional position (sim.compaction_probe_x, sim.compaction_probe_z), for transients
// the frame cadence undersamples (e.g. tau_b = zeta/K). No restart truncation: short runs only.
void write_cf_probe(const Param& param, const Variables& var);
#endif
