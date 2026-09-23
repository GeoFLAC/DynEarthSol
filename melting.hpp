#ifndef DYNEARTHSOL3D_MELTING_HPP
#define DYNEARTHSOL3D_MELTING_HPP

#include <cmath>
#include <algorithm>

// Katz, Spiegelman & Langmuir (2003, G3) hydrous mantle-melting parameterization: the
// equilibrium (batch) melt fraction F(P, T, X_H2O, M_cpx). Equation numbers are theirs.
// Pressure in GPa, temperature in Kelvin at the interface (Celsius inside, as the paper),
// bulk water X as a MASS FRACTION (the paper's wt% / 100; eq. 17 below is in that unit and
// eq. 16 re-scales to wt% where it is applied).
// F is a MASS fraction; mass_to_volume_fraction() converts it to the compaction-flow porosity.
// Header-only and device-callable ; the hydrous inversion is a bracketed
// bisection (see solve_hydrous).

namespace katz {

// Anhydrous solidus, lherzolite (cpx-in) liquidus and true liquidus [degC], eqs. 4, 5, 10.
// The solidus carries the unrounded fit (Table 2 prints 132.9, -5.1).
#pragma acc routine seq
inline double solidus(double P)         { return 1085.7 + 132.899 * P - 5.104 * P * P; }
#pragma acc routine seq
inline double lherz_liquidus(double P)  { return 1475.0 + 80.0 * P - 3.2 * P * P; }
#pragma acc routine seq
inline double liquidus(double P)        { return 1780.0 + 45.0 * P - 2.0 * P * P; }

// Melt fraction at cpx exhaustion, eqs. 6-7: F_cpx-out = M_cpx / R_cpx(P).
#pragma acc routine seq
inline double f_cpx_out(double P, double Mcpx) { return Mcpx / (0.5 + 0.08 * P); }

// Water-induced solidus depression [degC], eqs. 15-18: the melt water content X_melt follows
// batch partitioning with D_H2O = 0.01 and saturates at X_sat(P). X, xm, xsat are mass
// fractions (eq. 17 is 12 P^0.6 + 1 P in wt%); eq. 16 takes wt%, hence the *100.
#pragma acc routine seq
inline double dT_water(double X, double P, double F)
{
    const double xsat = 0.12 * std::pow(P, 0.6) + 0.01 * P;
    double xm = X / (0.01 + F * (1.0 - 0.01));
    if (xm > xsat) xm = xsat;
    return 43.0 * std::pow(xm * 100.0, 0.75);
}

// F on the cpx-present branch, eq. 2: F = ((T - Ts)/(T_lherz - Ts))^1.5, Ts shifted by dT.
#pragma acc routine seq
inline double f_cpx_branch(double T, double Ts, double Tl_lherz, double dT)
{
    const double x = (T - (Ts - dT)) / (Tl_lherz - Ts);
    return x <= 0.0 ? 0.0 : x * std::sqrt(x);
}

// F on the cpx-free branch, eq. 8.
#pragma acc routine seq
inline double f_opx_branch(double T, double Tcpx, double Tliq, double Fcpx, double dT)
{
    const double x = (T - (Tcpx - dT)) / (Tliq - Tcpx);
    return x <= 0.0 ? Fcpx : Fcpx + (1.0 - Fcpx) * x * std::sqrt(x);
}

// Hydrous inversion. F and the water depression dT(F) are mutually dependent:
//   cpx branch: F = ((T-(Ts-dT(F)))/(Tl-Ts))^1.5               on [0, 1]
//   opx branch: F = Fcpx + (1-Fcpx)((T-(Tcpx-dT(F)))/(Tliq-Tcpx))^1.5   on [Fcpx, 1]
// dT(F) is non-increasing (melt dilutes the water) and the branch formula increasing, so
// g(F) = F - branch(dT(F)) is monotone and the root unique; bracketed bisection finds it in
// ~40 halvings. A damped fixed point does not converge over a wide (P, T, X)
// region.
#pragma acc routine seq
inline double solve_hydrous(double T, double P, double X, double Tbase, double Tspan_hi,
                            double Fcpx, bool cpx_branch)
{
    double lo = cpx_branch ? 0.0 : Fcpx, hi = 1.0;
    for (int n = 0; n < 60 && hi - lo > 1.0e-12; ++n) {
        const double mid = 0.5 * (lo + hi);
        const double dT = dT_water(X, P, mid);
        const double f = cpx_branch ? f_cpx_branch(T, Tbase, Tspan_hi, dT)
                                    : f_opx_branch(T, Tbase, Tspan_hi, Fcpx, dT);
        if (mid < f) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Equilibrium melt MASS fraction F in [0, 1] at pressure P [GPa], temperature T [K], bulk
// water X_H2O [wt%] and modal clinopyroxene Mcpx [-].
#pragma acc routine seq
inline double melt_fraction(double P, double T_K, double X, double Mcpx)
{
    const double T = T_K - 273.15;
    const double Ts = solidus(P), Tl = lherz_liquidus(P), Tliq = liquidus(P);
    const double Fcpx = f_cpx_out(P, Mcpx);
    const double Tcpx = std::cbrt(Fcpx * Fcpx) * (Tl - Ts) + Ts;   // eq. 9: F^(2/3)

    // Branch boundaries, water-depressed (eqs. 11-13); dry X = 0 leaves them unshifted.
    const double Tws = Ts   - (X > 0.0 ? dT_water(X, P, 0.0)  : 0.0);
    const double Twc = Tcpx - (X > 0.0 ? dT_water(X, P, Fcpx) : 0.0);
    const double Twl = Tliq - (X > 0.0 ? dT_water(X, P, 1.0)  : 0.0);

    double F;
    if (T < Tws)       F = 0.0;
    else if (T < Twc)  F = (X > 0.0) ? solve_hydrous(T, P, X, Ts, Tl, Fcpx, true)
                                     : f_cpx_branch(T, Ts, Tl, 0.0);
    else if (T <= Twl) F = (X > 0.0) ? solve_hydrous(T, P, X, Tcpx, Tliq, Fcpx, false)
                                     : f_opx_branch(T, Tcpx, Tliq, Fcpx, 0.0);
    else               F = 1.0;
    return std::max(0.0, std::min(1.0, F));
}

} // namespace katz

// Melt MASS fraction F -> melt VOLUME fraction (porosity) for constituent densities rho_s, rho_f:
//   phi = (F/rho_f) / (F/rho_f + (1-F)/rho_s).
#pragma acc routine seq
inline double mass_to_volume_fraction(double F, double rho_s, double rho_f)
{
    const double vf = F / rho_f, vs = (1.0 - F) / rho_s;
    return vf / (vf + vs);
}

// The inverse, porosity -> melt MASS fraction: F = phi*rho_f / ((1-phi)*rho_s + phi*rho_f).
#pragma acc routine seq
inline double volume_to_mass_fraction(double phi, double rho_s, double rho_f)
{
    return phi * rho_f / ((1.0 - phi) * rho_s + phi * rho_f);
}

#endif
