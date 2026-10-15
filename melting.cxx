#include <algorithm>
#include <cmath>
#include "constants.hpp"
#include "parameters.hpp"
#include "matprops.hpp"
#include "markerset.hpp"
#include "utils.hpp"
#include "fields.hpp"
#include "compaction_flow.hpp"
#include "melting.hpp"

// Melting through the compaction-flow conversion socket (fluid_source.melting_law; Stage B of
// doc/dev/compaction-flow-melting.md): the Katz equilibrium rate (katz),
// its dispatch, the latent heat, and the Katz marker-carried depletion. The porosity/pf plumbing
// they feed lives in compaction_flow.cxx.

// Katz rock melting (doc/dev/compaction-flow-melting.md): the RAW non-equilibrium rate
// Gamma_v = (F_e - m_e)*M/(rho_s*tau) [1/s], the solid volume vacated per unit volume and time (the
// CfMeltSrc socket, slot LED_ROCK) as the melt mass fraction m_e relaxes toward the Katz (2003)
// equilibrium F_e over tau (M = mixture mass per volume); the per-step cache applies the exact
// frozen-target factor (dynearthsol.cxx). Consolidation (Gamma_v < 0) is in the body. P is the
// element's reference lithostat (ref_pressure_e, control.ref_pressure_option, refreshed each step;
// in GPa for Katz), T the nodal mean; with no lagged state, compute_dt can evaluate it fresh.
// Per marker the equilibrium is that of its OWN rock, with D the marker's depletion
// (mat.rock_melt_depletion) = melt PRODUCED from it (mass fraction of the original rock). Only melt
// that has LEFT depletes the residue's target, so the extracted part is D_x = max(D - m_e, 0) with
// m_e the element's present melt (mass fraction): melt kept in place gives back the batch target
// F, drained melt lowers it.
//   D >= 0 (residue):          F_eff = clip((F - D_x)/(1 - D_x))  -- fraction of the residue that
//                              still melts; nothing once D_x reaches F
//   D <  0 (solidified melt):  F_eff = clip(F*(1 - D))            -- an ENRICHED source: the same
//                              solidus, (1 - D)x the productivity above it (D = -1: 2x; a basalt
//                              is ~20x in the 1100-1200 C window), and NOTHING below it
// Both vanish where F = 0 and meet at D = 0. Melt that arrived from OTHER elements is booked as
// local melt here (composition is not tracked). The element target is the marker mean
// (non-meltable markers count 0), so the fertile share enters naturally. Katz F is a MASS
// fraction; the porosity conversion uses rho0[mattype_ref] and mat.fluid_rho0, the density pair of the
// conjugate pf term's r_rho.
double cf_rock_melt_rate(const Param& param, const Variables& var, int e, double& phi_eq,
                          double& depl)
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    double T = 0.0;
    for (int i = 0; i < NODES_PER_ELEM; ++i) T += (*var.temperature)[conn[i]];
    T /= NODES_PER_ELEM;
    // Not the stress-trace LEVEL: its volumetric part carries an element-scale strain mode the
    // smoothed force balance never damps.
    // DEV(tried, 2026-09-23): the trace read gave a 700 MPa spread in a 1-Myr viscous sill (commit
    //   "fix: rock-melt conventions, clamps, Katz at the lithostat; deposits").
    const double P_GPa = std::max(0.0, (*var.ref_pressure_e)[e]) * 1.0e-9;
    const double F = katz::melt_fraction(P_GPa, T, 0.01 * param.mat.rock_melt_water_wt,   // wt% -> mass fraction
                                         param.mat.rock_melt_cpx_modal);
    // front(), not [0]: in device code nvc++ 26.5 reads operator[] of a vector of pointers as the
    // buffer's own address (25.7 is right).
    const MarkerSet& ms = *var.markersets.front();
    const int_vec& mk = (*var.markers_in_elem)[e];
    const int mt_fert = param.mat.mattype_meltable;
    const int mt_sol  = param.mat.mattype_solidified_melt;
    const double rho_s = param.mat.rho0[param.mat.mattype_ref], rho_f = cf_rho_f(param);
    const double phi = (*var.porosity)[e];
    const double M = (1.0 - phi) * rho_s + phi * rho_f;   // mixture mass per unit volume
    const double m_e = phi * rho_f / M;                    // present melt, mass fraction
    double feff_sum = 0.0, dsum = 0.0;
    int nmelt = 0;
    for (std::size_t i = 0; i < mk.size(); ++i) {
        const int mt = ms.get_mattype(mk[i]);
        if (mt != mt_fert && mt != mt_sol) continue;
        const double D = param.mat.rock_melt_depletion ? ms.get_fmelt(mk[i]) : 0.0;
        double feff;
        if (D >= 0.0) {
            const double Dx = std::max(D - m_e, 0.0);
            feff = (F - Dx) / (1.0 - Dx);
        } else
            feff = F * (1.0 - D);
        feff_sum += std::max(0.0, std::min(1.0, feff));
        dsum += D;
        ++nmelt;
    }
    depl = nmelt ? dsum / nmelt : 0.0;
    const double F_e = mk.empty() ? 0.0 : feff_sum / mk.size();
    phi_eq = mass_to_volume_fraction(F_e, rho_s, rho_f);   // diagnostic (rock melt phi_eq)
    // The relaxation is on the melt MASS fraction, F_e - m_e: the mass to convert is (F_e - m_e)*M
    // per unit volume, and the socket's rate is the SOLID VOLUME it vacates, /rho_s (the pf
    // conjugate and the latent heat both read it in that convention). Relaxing the porosity to
    // its volume-fraction target instead over-melts the solid by rho_s/rho_f wherever the matrix
    // does not accommodate the melt's expansion.
    const double conv = M / rho_s;   // mass fraction -> solid volume fraction vacated
    // Melting stops at fluid_source.melt_porosity_ceiling (default 1 = the Katz equilibrium alone), the phase
    // change's own limit, independent of the transport bounds; phi_eq stays the Katz value.
    const double F_t = std::min(F_e, volume_to_mass_fraction(param.bc.melt_porosity_ceiling, rho_s, rho_f));
    if (F_t >= m_e)   // melting: the residue is below its own equilibrium (capped at the ceiling)
        return conv * (F_t - m_e) / (param.bc.melt_time_in_yr * YEAR2SEC);
    if (!param.bc.has_freezing) return 0.0;       // melting only: the melt never consolidates
    // Consolidation happens only where the rock is SUBSOLIDUS (fertile F = 0). Above the solidus
    // the excess over the residue's target is melt in transit, a liquid phase the residue's F_eff
    // says nothing about, and it passes: frozen, it would become enriched markers that raise the
    // target, re-melt and freeze again. Subsolidus, the melt freezes down to
    // fluid_source.melt_porosity_floor, not to zero: a lid drained to k = 0 admits no melt, and the last
    // element below it becomes a dead end that fills until it breaks. The floor acts on THIS sink
    // only, not through the transport clamp porosity_min. The supply the lid can pass, ~q(floor),
    // is what the source must be sized against.
    // DEV(tried, 2026-09-23): freezing above the solidus ran away; a zero floor dead-ended; the
    //   porosity_min floor made an unlimited base reservoir
    //   (doc/dev/compaction-flow.md, rock-freeze-subsolidus).
    // The melt's own solidus is mat.rock_melt_freeze_dT below the dry Katz one (a basalt freezes
    // colder than the peridotite it left starts to melt): between the two it stays liquid too.
    if (F > 0.0) return 0.0;
    if (T >= katz::solidus(P_GPa) + 273.15 - param.mat.rock_melt_freeze_dT) return 0.0;
    // F = 0 here, so F_e = 0 and the floor is the target (as a melt mass fraction).
    const double m_t = volume_to_mass_fraction(param.bc.melt_porosity_floor, rho_s, rho_f);
    if (m_e <= m_t) return 0.0;
    return conv * (m_t - m_e) / (param.bc.freeze_time_in_yr * YEAR2SEC);
}


// See compaction_flow.hpp. The per-step cache var.rock_melt_rate feeds the porosity kernel and the legacy
// pf row; the pair's pf row reads its NMD-smoothed copy var.rock_melt_rate_nmd (same integral).
double cf_melt_rate(const Param& param, const Variables& var, int e, double& phi_eq, double& depl)
{
    return cf_rock_melt_rate(param, var, e, phi_eq, depl);
}


// See compaction_flow.hpp. Element heat density dH = -L*rho_s*Gamma_v*dt , from the cached
// rate update_porosity integrates later in
// the step. Runs once per mechanical step right after update_temperature (before the stress
// update), with var.dt the FULL step, so rate*dt equals the phi increment the subcycle will sum
// in nsub pieces, to round-off. var.etmp is the element scratch.
// Non-const locals: gcc 8 rejects const in shared().
double apply_rock_melt_latent_heat(const Param& param, const Variables& var, double_vec& temperature)
{
    double L = param.bc.latent_heat;
    double rho_s = param.mat.rho0[param.mat.mattype_ref];
    double dt = var.dt;
    double_vec& dH = *var.etmp;   // the latent heat as a heat density [J/m^3]
    double heat = 0.0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, dH, L, rho_s, dt) reduction(+:heat)
#endif
    #pragma acc parallel loop gang vector reduction(+:heat) async
    for (int e = 0; e < var.nelem; ++e) {
        const double dm = rho_s * (*var.rock_melt_rate)[e] * dt;   // solid mass melted [kg/m^3]
        dH[e] = -L * dm;
        heat -= L * dm * (*var.volume)[e];
    }
    // Under katz a pinned row's share never reaches the field (same caveat as
    // heat_adv).
    project_elem_heat_to_nodes(param, var, dH, temperature);
    #pragma acc wait   // the reduction is read on the host
    return heat;
}


// See compaction_flow.hpp. Runs once per mechanical step after the porosity update (var.dt = full
// step), from the same cached rate. Melting (dphi > 0) depletes every meltable marker of the
// element: dphi is the SOLID volume vacated (the socket convention), i.e. the fraction
// dphi/(1 - phi) of the present residue, which is (1 - D) of the marker's original rock -- so
// dD_m = dphi/(1 - phi)*(1 - D_m), the unit F_eff consumes.
// Consolidation (dphi < 0)
// does not re-fertilise the residue: the solidified volume accumulates per element
// (var.rock_solid_acc, a fraction of the element volume) and every full marker-share of it
// becomes a NEW marker of mat.mattype_solidified_melt (genesis 5) carrying
// mat.rock_melt_solid_depletion, the enriched source a solidified melt is (see the F_eff rule
// above). With mattype_solidified_melt = -1 the melt refreezes into the residue instead (D
// decreases, floored at that same enrichment).
void update_rock_melt_depletion(const Param& param, Variables& var)
{
    if (!param.mat.rock_melt_depletion) return;
    #pragma acc wait   // host sweep: the cached rate and phi come from async device kernels
    MarkerSet& ms = *var.markersets[0];
    int_vec2D& mie = *var.markers_in_elem;
    int_vec2D& em  = *var.elemmarkers;
    const double_vec& rate = *var.rock_melt_rate;
    const double_vec& phi  = *var.porosity;
    double_vec& acc = *var.rock_solid_acc;
    int_vec& nnew = *var.etmp_int;   // markers to append per element (scratch)
    int mt_fert = param.mat.mattype_meltable;
    int mt_sol  = param.mat.mattype_solidified_melt;
    double D_sol = param.mat.rock_melt_solid_depletion;
    double dt = var.dt;
    long created = 0;
    // Marker writes are per element (a marker belongs to one element), so the element loop is
    // race-free; the appends below are serial. Host-only marker sweep, hence no acc twin.
    #pragma omp parallel for default(none) shared(var, ms, mie, rate, phi, acc, nnew, mt_fert, mt_sol, D_sol, dt) \
        reduction(+:created)
    for (int e = 0; e < var.nelem; ++e) {
        nnew[e] = 0;
        const double dphi = rate[e] * dt;
        if (dphi == 0.0) continue;
        const int_vec& mk = mie[e];
        if (mk.empty()) continue;
        // fraction of the PRESENT residue converted; phi < 1 (transport stays below porosity_max < 1,
        // validated under fluid_source.melting_law; melting below the Katz equilibrium short of the liquidus),
        // so the 1e-6 floor only guards the division
        const double dres = dphi / std::max(1.0 - phi[e], 1.0e-6);
        if (dphi > 0.0) {
            for (std::size_t i = 0; i < mk.size(); ++i) {
                const int mt = ms.get_mattype(mk[i]);
                if (mt != mt_fert && mt != mt_sol) continue;
                const double Dm = ms.get_fmelt(mk[i]);
                // cap keeps 1 - D >= 1e-3 so (F - D_x)/(1 - D_x) stays finite; the [0,1] clip on
                // F_eff bounds the result anyway
                ms.set_fmelt(mk[i], std::min(Dm + dres * (1.0 - Dm), 0.999));
            }
        } else if (mt_sol >= 0) {
            acc[e] -= dphi;                       // solidified volume, as a fraction of the element
            const double share = 1.0 / mk.size();  // one marker's worth
            const int k = static_cast<int>(std::floor(acc[e] / share));
            if (k > 0) { nnew[e] = k; acc[e] -= k * share; created += k; }
        } else {
            for (std::size_t i = 0; i < mk.size(); ++i) {
                const int mt = ms.get_mattype(mk[i]);
                if (mt != mt_fert && mt != mt_sol) continue;
                const double Dm = ms.get_fmelt(mk[i]);
                ms.set_fmelt(mk[i], std::max(Dm + dres * (1.0 - Dm), D_sol));   // dres < 0: refreeze
            }
        }
    }
    if (created > 0) {
        const double t_yr = var.time / YEAR2SEC;
        for (int e = 0; e < var.nelem; ++e)
            for (int i = 0; i < nnew[e]; ++i) {
                // Seeded like the remesh replenishers: the unseeded RNG would place the marker
                // differently in a fresh run and a restarted one, so the seed is a pure function
                // of the step.
                ms.append_random_marker_in_elem(e, mt_sol, 5, e + i + var.steps);
                const int m = ms.get_nmarkers() - 1;
                ms.set_time(m, t_yr);
                ms.set_fmelt(m, D_sol);
                ++em[e][mt_sol];
                mie[e].push_back(m);
            }
        var.cf_nsolid_markers += created;
    }
}
