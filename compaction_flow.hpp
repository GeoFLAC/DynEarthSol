#ifndef DYNEARTHSOL3D_COMPACTION_FLOW_HPP
#define DYNEARTHSOL3D_COMPACTION_FLOW_HPP

#include <algorithm>
#include <cmath>
#include <limits>

// ---- compaction-flow constitutive closures (single source) --------------------------------------------
// var.stress is the intrinsic solid stress, compaction-flow on or off: the pair converts to its (P_t, P_e)
// only at its read/write-back in evolve_pore_pressure (compaction_flow.cxx), where the convention lives.
//
// Phi-explicit compaction flow (McKenzie) closure kernels, as free functions. They
// take phi, not an element index, because input.cxx validation and background_compaction_length
// run where only Param exists. Every kernel passes the raw transported porosity.
// Element-indexed EFFECTIVE properties (mixture rho, melt-weakened visc) live in MatProps.

// The solid pressure P_s the fluid coupling reads (the stress trace under the pair, the reference
// lithostat off it): see compute_compaction.

// Porosity floor for phi^-m_visc and q/phi divisions.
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
inline double cf_perm0(const Param& p)  { return p.mat.compaction_perm0; }  // k0 of k = k0*max(phi - phi_c, 0)^n
#pragma acc routine seq
inline double cf_n_perm(const Param& p) { return p.mat.permeability_exponent[0]; }
#pragma acc routine seq
inline double cf_phi_c(const Param& p)  { return p.mat.percolation_threshold[0]; }

// Permeability k(phi) = perm0 * max(phi - phi_c, 0)^n_perm, phi_c = mat.percolation_threshold: 0 at
// or below the threshold, where the melt is disconnected (compute_divq holds the one-way gate).
// The n_perm = 3 fast path saves a pow (~20x two multiplies) in this per-element, per-substep call.
// Two twins keep std::pow for bit-identity with the pre-threshold baselines (1 ulp apart):
// cf_delta_c_bg (intact phi_c) and the base-inflow BC in compute_darcy_flux. Change all three.
#pragma acc routine seq
inline double cf_permeability(double phi, double perm0, double n_perm, double phi_c)
{
    double eff_phi = phi - phi_c;
    if (eff_phi <= 0.0) return 0.0;
    const double kphi = (n_perm == 3.0) ? eff_phi * eff_phi * eff_phi
                                        : std::pow(eff_phi, n_perm);
    return perm0 * kphi;
}

// Damage-lowered percolation threshold phi_ce = phi_c - (phi_c - phi_cd) * D, with D the plastic
// damage var.cf_damage (mat.damage_strain_scale). Every TRANSPORT reader of phi_c goes through it:
// Darcy k, the base-inflow twin (support-averaged D), the one-way gate and routed clip, dt_cf
// and the delta_c metrics. D = 0 returns phi_c bit for bit, so undamaged elements and damage-off
// runs keep the intact threshold.
#pragma acc routine seq
inline double cf_phi_c_eff(double phi_c, double phi_cd, double damage)
{
    return phi_c - (phi_c - phi_cd) * damage;
}

// One-way gate floor max(phi_min, phi_ce): at or below it an element may only GAIN melt
// (compute_divq and its routed clip, which must agree element by element).
#pragma acc routine seq
inline double cf_gate_floor(double phi_min, double phi_c, double phi_cd, double damage)
{
    const double c = cf_phi_c_eff(phi_c, phi_cd, damage);
    return (c > phi_min) ? c : phi_min;
}

// The phi a storage phi*beta_f reads: freezing takes phi below mat.porosity_min, even to 0, so under
// fluid_source.melting_law every storage site floors at max(porosity_min, CF_PHI_EPS); otherwise each
// site keeps its own site_floor (the pair row is unfloored by design; see input.cxx).
inline double cf_storage_phi_floor(const Param& param, double site_floor)
{
    return (param.bc.melting_law != cf_melting_off)
        ? std::max(param.mat.porosity_min, CF_PHI_EPS) : site_floor;
}

// Background porosity of element e: the per-material value (ic.porosity_blob_background_mat, by
// dominant marker material, the rule initial_porosity_blob seeds with) or the scalar phi0.
#pragma acc routine seq
inline double cf_bg_phi_elem(const Variables& var, const double_vec& bg_mat, double phi0, int e)
{
    if (bg_mat.empty()) return phi0;
    const int_vec& cnt = (*var.elemmarkers)[e];
    int best = 0;   // first maximum, as std::max_element (device-callable loop form)
    for (std::size_t m = 1; m < cnt.size(); ++m)
        if (cnt[m] > cnt[best]) best = (int)m;
    return bg_mat[best];
}

// Fluid storage per fluid-equation mode (Yarushina & Podladchikov 2015, eqs. 9-13):
//  - PAIR (compaction_yp_pair): the Biot CONSTANT-STRAIN storage 1/M, hydraulic_inverse_biot_modulus.
//    Compaction flow requires alpha = 1 and keeps the single zero grain_compressibility, so
//    1/M = phi*beta_f. Frame elasticity reaches the fluid row only through the conjugate
//    (1/K) dP_e/dt exchange (evolve_pore_pressure).
//  - LEGACY relaxation path: the CONSTANT-TOTAL-STRESS storage S_sigma = 1/M + alpha^2/K_drained,
//    at G << K the Terzaghi consolidation storage: the right coefficient for a pf equation with
//    no explicit solid-coupling term.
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

// LOCAL compaction length delta_c = sqrt(k * zeta * g_eff / eta_f) (g_eff from cf_decomp_g, else
// 1; k from cf_permeability), for the .compaction res_dc_h_min monitor (Output::write_cf_budget) and the
// delta_c-legality mesh metric. Callers gate on k > 0 && zeta > 0: below the percolation threshold
// the length is undefined, not zero (a drained band still needs a resolution constraint,
// doc/dev/compaction-flow-mesh-refinement.md), so never fold the gate into this function.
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

// FREE-SURFACE BAND, for the pair (control.compaction_yp_pair): the pair owns EVERY element it is armed on,
// the band included. It historically skipped var.is_top_elem -- the nodal support of every BOUNDZ1
// node, ~2 element rows -- which left a volumetric leak rate of EXACTLY ZERO one element edge from
// the interior's r_b = K*dt/((1-phi)*zeta) ~ 0.36/step: measured +1.755e5 Pa coherent offset in
// P_t - ref_pressure_e and a one-frame dilational blister at 9x the local lithostat that killed a
// 216-kyr run (2026-07-30, benchmarks-cores/benchmark-evp). Ownership is no longer a per-element
// question, so the predicate that answered it is gone; what remains per-element is PINNEDNESS (the
// band's fluid row is the hydrostatic Dirichlet pin, and its solid row relaxes toward the drained
// datum P_y0 rather than the interior's zero) -- see evolve_pore_pressure and parameters.hpp.

// Prescribed solid<->fluid conversion point source (doc/dev/compaction-flow-melting.md):
// a Gaussian ball of volumetric conversion rate Gamma_v [1/s] (melting > 0, freezing < 0),
// gated in model time: a test harness for the phase-change plumbing, no thermodynamics. The
// conversion is two-sided, never one-sided (the socket every melting law rides):
//   update_porosity:        Dphi/Dt      += Gamma_v            (vacated-solid volume, slot LED_SOURCE)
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

// Rock melting (fluid_source.melting_law; doc/dev/compaction-flow-melting.md): the
// non-equilibrium rate Gamma_v = (F_e - m_e)*M/(rho_s*tau) [1/s] -- the SOLID VOLUME vacated per
// unit volume and time (the socket convention) as the melt mass fraction m_e relaxes toward the
// Katz (2003) equilibrium F_e of the element's fertile rock at its reference lithostat
// (var.ref_pressure_e, control.ref_pressure_option) and this step's temperature
// (melting.hpp; M = mixture mass per volume). Consolidation is Gamma_v < 0 (off with
// fluid_source.has_freezing = no), only where the fertile rock is subsolidus (F = 0) and only down to
// fluid_source.melt_porosity_floor (a lid drained to k = 0 is a dead end); melt in transit above the
// solidus passes. Rides the SAME two-sided socket
// as the point source above (porosity slot 9 melt_rock + the conjugate pf term). It keeps no
// lagged state of its own (P is the step-top ref_pressure_e), so compute_dt evaluates it fresh for the
// compaction_dphi_frac cap while the per-step cache var.rock_melt_rate feeds the pf/porosity kernels.
#pragma acc routine seq
double cf_rock_melt_rate(const Param& param, const Variables& var, int e, double& phi_eq,
                          double& depl);

// The socket's rate under fluid_source.melting_law (katz): the ONE entry
// of the per-step cache (dynearthsol.cxx) and compute_dt's compaction_dphi_frac cap.
#pragma acc routine seq
double cf_melt_rate(const Param& param, const Variables& var, int e, double& phi_eq, double& depl);

// Marker-carried depletion (mat.rock_melt_depletion), once per step after the porosity update:
// melting depletes the meltable markers, consolidation appends mat.mattype_solidified_melt markers,
// counted into var.cf_nsolid_markers (.compaction mk_solid).
void update_rock_melt_depletion(const Param& param, Variables& var);

// Latent heat of this step's melting (fluid_source.latent_heat): element correction
// dT_e = -L*rho_s*Gamma_v*dt/(rho c)_mix
// from the SAME cached rate update_porosity integrates later in the step, projected
// volume-weighted onto the nodes (project_elem_dT_to_nodes, so a pinned row keeps its value). Returns
// the heat applied [J], heating positive (melting < 0) -> var.cf_heat_rock / .compaction heat_rock.
double apply_rock_melt_latent_heat(const Param& param, const Variables& var, double_vec& temperature);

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
// flux, the frame of the shape ODE); DES pins the far-field solid, so the LAB speed the banner
// prints and the xcorr gates measure is omega_bary + phi0*(1-phi0). The LEGACY coupling keeps
// cf_magmon_speed: its pf_target anchors to the constant-density reference lithostat, which
// hands the fluid the small-phi buoyancy by construction.
// Known limit: the zeta~(f) weight at finite phi0 extends the constant-zeta derivation by analogy;
// at alpha*phi0 = 0.75 it over-predicts the measured speed by ~5 % (ab-mx-pair, ab-evp-pair).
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

// The Darcy segregation flux q = -(k/eta_f) * grad(P_f + rho_f*g*z) at the nodes (darcy_flux) and
// the segregation velocity vel_d = q/phi. Writes these two fields and var.phi_n (the nodal phi
// that the vel_s split reads).
void compute_darcy_flux(const Param& param, const Variables& var,
                        array_t& darcy_flux, array_t& vel_d);
// Per element: the compaction viscosity zeta, the Maxwell-relaxed compaction pressure P_c (which
// update_force reads outside the pair) and the attractor pf_target = P_s - P_c, P_s the
// reference lithostat off the pair.
void compute_compaction(const Param& param, const Variables& var,
                        double_vec& zeta, double_vec& compaction, double_vec& pf_target);

// Element div(q) with the one-way percolation gate. Both paths borrow var.etmp and var.ntmp, so
// divq must not alias either. Under control.compaction_facet_gate it also writes cf_divq_phi (the phi
// row), cf_divq_raw/clip (the applied divergence), surfinfo.cf_qtop and cf_gate_e.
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



// Pore-pressure step, in place on fluid_pressure, after compute_darcy_flux and compute_compaction: the
// legacy IMEX relaxation dP_f/dt = -div(q)/S_f + (pf_target - P_f)/tau, tau = S_f*zeta, or the
// pair's Y&P row. pf_base: advance from this frozen state (the PT sweeps); nullptr = fluid_pressure.
// omega: the sweep damping (control.compaction_pt_relax), applied INSIDE the kernel so the pair's trace
// write-back uses the stored blended pf (blended outside, (P_s, pf) drift apart by
// (1-phi)*(1-omega)*(F - pf_prev) per substep, a spurious P_e driver).
// reuse_solid: keep the solid row of the previous sweep (it is substep-invariant).
// Per-element health flags go to var.cf_ev_flag, which update_porosity counts (the bulk-yield
// clamps into var.cf_nyield). Solid-row bits are the computing sweep's; HELD/CAVIT refresh every
// sweep.
enum { CF_EV_CLAMPED = 1, CF_EV_NOCONV = 2, CF_EV_NONMONO = 4, CF_EV_HELD = 8, CF_EV_CAVIT = 16 };
void evolve_pore_pressure(const Param& param, const Variables& var, double_vec& fluid_pressure,
                          const double_vec* pf_base = nullptr, double omega = 1.0,
                          bool reuse_solid = false);

// One coupled compaction flow (sub)step {darcy flux -> compaction -> div q -> pf}, refined by damped
// fixed-point sweeps when control.compaction_pt_sweeps > 1: the pseudo-transient iteration of Rass, Duretz &
// Podladchikov (2019, GJI 218:1591) at a fixed sweep count. The caller then advances porosity.
void cf_coupled_sweeps(const Param& param, const Variables& var);
// control.compaction_cfl_factor residual guard: adjusts var.cf_cfl_eff from the PT-sweep residual since the
// last call. Called only at the main loop's compute_dt refresh (restart and remesh must not advance it).
void update_cf_cfl_guard(const Param& param, Variables& var);
// The guard's growth band and the adaptive sweeps' stop, as a fraction of control.compaction_pt_tol: one number,
// because the stop must land inside the band or the guard would halve a converged substep's factor.
constexpr double CF_PT_TOL_GROW = 0.25;

// control.compaction_pressure_solver = anderson: each substep is ONE backward-Euler step of the pf row, solved by
// Anderson acceleration (Walker & Ni 2011) of the same sweep map the Picard path iterates, so the
// pointwise diffusion CFL no longer sizes the substeps. Each history slot is one named reduction.
// Drop ratio: the pivot is sin^2 of a column's angle to the newer ones, so 1e-10 keeps
// cond(A) <= ~1e10. The iteration cap is control.compaction_aa_maxit.
// DEV(provisional, 2026-10-01): depth 10 and drop 1e-10 rest on the analysis/examples/289
//   prototype on four saved frames only (doc/dev/compaction-flow.md, anderson-depth).
constexpr int    CF_AA_DEPTH = 10;
constexpr int    CF_AA_SLOTS = CF_AA_DEPTH + 1;
constexpr double CF_AA_DROP  = 1.0e-10;
// The host sums the Gram row over this many fixed element blocks in a fixed order, which pins its bits
// (another count moves the result at round-off). A count, not a size, so the partial sums fit a stack
// array; 256 leaves >= 4 blocks per thread up to 64 threads (static-schedule imbalance <= one block in 4).
constexpr int    CF_AA_NBLK  = 256;
// The Anderson substep bound: the porosity-rate / rock-melt caps, and control.compaction_aa_max_cfl times the
// pointwise diffusion bound when that is set (compute_dt's two halves, var.dt_cf_diff/_rate).
inline double cf_aa_dt_limit(const Param& param, double dt_diff, double dt_rate)
{
    return (param.control.compaction_aa_max_cfl > 0.0) ? std::min(dt_rate, param.control.compaction_aa_max_cfl * dt_diff)
                                            : dt_rate;
}
// The per-substep bound of the configured pf solver: the Picard sweeps' var.dt_cf, or the Anderson
// bound. One owner for the subcycle count and the restart dt clamp.
inline double cf_substep_limit(const Param& param, const Variables& var)
{
    return (param.control.compaction_pressure_solver == cf_pf_anderson)
         ? cf_aa_dt_limit(param, var.dt_cf_diff, var.dt_cf_rate) : var.dt_cf;
}
// Substeps that keep each one 10% under the bound dt_lim: ceil(dt/(0.9 dt_lim)), 1 without a bound.
inline int cf_substep_need(double dt, double dt_lim)
{
    if (!(dt_lim > 0.0 && dt_lim < std::numeric_limits<double>::max())) return 1;
    const int n = (int) std::ceil(dt / (0.9 * dt_lim));
    return n < 1 ? 1 : n;
}
// The main loop's substep count: cf_substep_need, 1 under control.compaction_substep_max = 1, capped by
// compaction_substep_max > 1 with the uncapped demand logged (.compaction sol_nsub_demand_fmax) and one warning.
int cf_substep_count(const Param& param, Variables& var, double dt, double dt_lim);
// The compaction flow (sub)cycle of one mechanical step: nsub substeps of {pf solve, porosity transport}, the
// regularization once at the full dt, div q averaged over the substeps. The pf solve is the Picard sweeps
// (cf_coupled_sweeps; nsub = 1 is the single pass) or one Anderson solve; a substep that does not
// converge is redone by the sweeps at var.dt_cf (.compaction sol_aa_fallback_fcount).
void cf_subcycle(const Param& param, Variables& var, int nsub);

// Plastic-dilatancy porosity source rate (mat.dilatancy_porosity_coeff; Stage C3): fills
// var.cf_dphi_pl_rate from this step's delta_plstrain. Call ONCE per mechanical step at
// the top of the compaction-flow block (with the mechanical dt, before any subcycle division); no-op
// when the flag is off. update_porosity and evolve_pore_pressure consume the rate.
// RETURNS the step's max Lambda_dil = dphi_pl/(S_f*p*) -- one step's conjugate pf suction in
// units of the compaction pressure scale (0 when the flag is off). The caller accumulates it
// into var.cf_lam_dil_max for the .compaction lam_dil_max health column; see the definition in
// compaction_flow.cxx for why this replaced the per-step delta_plstrain stderr warning.
double compute_dilatancy_source(const Param& param, const Variables& var, double_vec& rate);

// Plastic damage D (mat.damage_strain_scale): once per mechanical step, from this step's
// delta_plstrain and the mechanical dt. No-op when off.
void update_cf_damage(const Param& param, const Variables& var);

// Porosity (conservative melt transport, stiff-matrix limit): Dphi/Dt = -div(q) + Gamma_v, clamped
// to [porosity_min, porosity_max] (under control.compaction_facet_gate the phi row cf_divq_phi). Run after
// evolve_pore_pressure, whose div(q) it reads.
//
// Stages: PHI_TRANSPORT advances with pf every subcycle; PHI_REGULARIZE runs once per mechanical
// step with the FULL dt, and must: its stage 2b differences var.volume against var.volume_old,
// which advance per mechanical step only, so per subcycle it would multiply-count LED_VOLADV.
// PHI_ALL = both, the single-pass path.
enum PhiUpdateStages { PHI_TRANSPORT = 1, PHI_REGULARIZE = 2, PHI_ALL = 3 };
void update_porosity(const Param& param, const Variables& var, double_vec& porosity,
                     int stages = PHI_ALL);

void compute_solid_velocity(const Param& param, const Variables& var, array_t& vel_s);
void adjust_mixture_velocity(const Variables& var, array_t& vel);

// cf_delta_c_bg's delta_c at the cf_background_eta_s viscosity, the value the banner prints;
// stored in var.delta_c_bg at init and restart.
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
