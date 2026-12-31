#ifndef DYNEARTHSOL3D_UNSATURATED_HPP
#define DYNEARTHSOL3D_UNSATURATED_HPP

// Pore saturation laws, the equivalent pore pressure and the pointwise nodal
// content update.
// Pore pressure p is compression positive, suction is -p; alpha is in 1/Pa.
// The nonlinear step is one bracketed scalar root per node.

#include <algorithm>
#include <cfloat>
#include <cmath>

#include "portable_math.hpp"

// Model 0 uses linear saturated storage.
enum SaturationModel { saturation_full = 0, saturation_van_genuchten = 1,
                      saturation_brooks_corey = 2, saturation_gardner = 3 };

// n is the van Genuchten n (> 1) or the Brooks-Corey pore-size index (> 0).
// sr is the residual saturation.
struct SaturationLaw
{
    int model;
    double alpha, n, sr;
};

// Pressure at and above which the material is saturated.
#pragma acc routine seq
inline double air_entry_pressure(const SaturationLaw &r)
{
    return r.model == saturation_brooks_corey ? -1 / r.alpha : 0.0;
}

#pragma acc routine seq
inline bool is_saturated(const SaturationLaw &r, double p)
{
    return r.model == saturation_full || p >= air_entry_pressure(r);
}

// Effective saturation Se and, if requested, dSe/dp >= 0, from one evaluation.
// On the unsaturated branch x = alpha*suction > 0 (> 1 for Brooks-Corey).
#pragma acc routine seq
inline double effective_saturation(const SaturationLaw &r, double p, double *dse = nullptr)
{
    if (is_saturated(r, p)) {
        if (dse) *dse = 0;
        return 1.0;
    }
    const double x = -r.alpha * p;
    double se;
    switch (r.model) {
    case saturation_van_genuchten: {
        const double y = portable::pow(x, r.n);
        se = portable::pow(1 + y, 1 / r.n - 1);
        if (dse) {
            const double rate = x < 1 ? portable::pow(x,r.n-1)/(1+y) : (1-1/(1+y))/x;
            *dse = r.alpha*((r.n-1)*se*rate);
        }
        break;
    }
    case saturation_brooks_corey:
        se = portable::pow(x, -r.n);
        if (dse) *dse = r.alpha*(r.n * se / x);
        break;
    default:
        se = portable::exp(-x);
        if (dse) *dse = r.alpha*se;
    }
    return se;
}

// Saturation S = Sr + (1-Sr)*Se from the effective saturation se.
#pragma acc routine seq
inline double saturation_of_effective(const SaturationLaw &r, double se)
{
    return r.sr + (1 - r.sr) * se;
}

#pragma acc routine seq
inline double saturation(const SaturationLaw &r, double p)
{
    return saturation_of_effective(r, effective_saturation(r, p));
}

// Integral of (1+x^n)^(1/n-1) from 0 to x. With a=1/n, b=1-2a,
// z=x^n/(1+x^n), this is a B_z(a,b) (DLMF 8.17). Expand the
// integrand only on [0,1/2]. Above 1/2 integrate the complementary
// series from 1-z to 1/2, which also works for b <= 0.
// Cache both binomial series per law. At arguments <= 1/2 the
// geometric tail beyond DBL_MANT_DIG+1 terms is below roundoff.
struct VanGenuchtenIntegral {
    static constexpr int order = DBL_MANT_DIG + 1;
    double low[order], high[order], base, half_power;

    #pragma acc routine seq
    static double polynomial(const double *c, double z)
    {
        // Three independent Horner chains shorten the dependency path
        // without approximating the integral or changing its series order.
        static_assert(order % 3 == 0);
        const double cube = z*z*z;
        double a = c[order-3], b = c[order-2], d = c[order-1];
        for (int i = order-6; i >= 0; i -= 3) {
            a = c[i]+cube*a;
            b = c[i+1]+cube*b;
            d = c[i+2]+cube*d;
        }
        return a+z*(b+z*d);
    }

    void initialize(double n)
    {
        const double a = 1/n, b = 1-2*a;
        double c = 1, d = 1;
        for (int i = 0; i < order; ++i) {
            low[i] = a*c/(a+i);
            c *= (i+1-b)/(i+1);
            d *= (i+1-a)/(i+1);
            high[i] = a*d/(b+i+1);
        }
        half_power = portable::pow(2, -b);
        base = portable::pow(2, -a)*polynomial(low,.5)+.5*half_power*polynomial(high,.5);
    }

    #pragma acc routine seq
    double integral(double x, double n) const
    {
        const double a = 1/n, b = 1-2*a;
        const double y = portable::pow(x,n);
        if (x <= 1) return x*portable::pow(1+y,-a)*polynomial(low,y/(1+y));
        const double t = 1/(1+y);
        // Separate the leading complementary term. Its exponent
        // tends to zero as n approaches the asinh case.
        const double log_t = t > 0 ? portable::log(t) : -n*portable::log(x);
        const double exponent = b*(log_t+portable::log(2.));
        const double leading = -a*half_power*portable::expm1(exponent)/b;
        return base+leading-portable::exp((b+1)*log_t)*polynomial(high,t);
    }
};

// Equivalent pressure for a vented gas at zero gauge pressure.
// dPi/dp = S includes residual water. The liquid EOS and Darcy
// gradient still use p. Integrate across the air-entry point exactly.
#pragma acc routine seq
inline double equivalent_pressure(const SaturationLaw &r, double p, const VanGenuchtenIntegral *vg)
{
    if (is_saturated(r,p)) return p;
    const double x = -r.alpha*p;
    double integral;
    if (r.model == saturation_van_genuchten)
        integral = r.n == 2 ? portable::asinh(x) : vg->integral(x,r.n);
    else if (r.model == saturation_brooks_corey)
        integral = 1+(r.n == 1 ? portable::log(x) : portable::expm1((1-r.n)*portable::log(x))/(1-r.n));
    else
        integral = -portable::expm1(-x);
    return r.sr*p-(1-r.sr)*integral/r.alpha;
}

// Mualem (van Genuchten), Burdine (Brooks-Corey) or exponential (Gardner).
#pragma acc routine seq
inline double relative_permeability(const SaturationLaw &r, double p, double *effective = nullptr)
{
    if (is_saturated(r, p)) {
        if (effective) *effective = 1.0;
        return 1.0;
    }
    if (r.model == saturation_van_genuchten) {
        // Se^(1/m) = 1/(1+y), so 1 - (1 - Se^(1/m))^m = -expm1(-m*log1p(1/y)),
        // accurate both near saturation and in the dry tail.
        const double y = portable::pow(-r.alpha * p, r.n), m = 1 - 1 / r.n;
        if (effective) *effective = portable::pow(1 + y, 1 / r.n - 1);
        const double inner = -portable::expm1(-m * portable::log1p(1 / y));
        return portable::pow(1 + y, -0.5 * m) * inner * inner;
    }
    const double se = effective_saturation(r, p);
    if (effective) *effective = se;
    return r.model == saturation_brooks_corey ? portable::pow(se, 3 + 2 / r.n) : se;
}

// Unsaturated-branch inverse of Se, for 0 < se < 1.
#pragma acc routine seq
inline double pressure_of_effective_saturation(const SaturationLaw &r, double se)
{
    switch (r.model) {
    case saturation_van_genuchten:
        return -portable::pow(portable::expm1(-portable::log(se) / (1 - 1 / r.n)), 1 / r.n) / r.alpha;
    case saturation_brooks_corey:
        return -portable::pow(se, -1 / r.n) / r.alpha;
    default:
        return portable::log(se) / r.alpha;
    }
}

// A node's lumped content is
//     M(p) = linear_storage*p + sum_k w_k*S_k(p) - sum_k f_k*(1 - S_k(p))*p.
// Entry k is one (patch element, material) pair: w_k = f*V*phi/NODES_PER_ELEM
// with f the material's share of the element's pores, and S_k is that
// material's law. f_k = f*V*phi0/(K_f*NODES_PER_ELEM) is the part of linear_storage
// that stores the fluid compressibility of those pores; it is nonzero only
// when that storage is weighted by S (pore_saturation_storage_option = 1),
// and M stays increasing while p > -K_f*phi/phi0. Patch provides size(),
// law(k), weight(k) and fluid(k); entries with w_k = 0 (absent materials) are
// skipped, so they never set the saturation threshold.

// Pore content sum_k [w_k*(1 - Sr_k)*Se_k(x) - f_k*(1 - S_k(x))*x] and,
// optionally, its x-derivative. law(k) returns a reference that stays valid
// for the call; consecutive entries of one law share its Se(x) evaluation.
// noinline for nvc++ 26.5, as for table_relative_permeability() in hydraulics.cxx: with nofma=1 a kernel
// crashes otherwise. Callers in kernels pass no slope.
#pragma acc routine seq
template <class Patch>
__attribute__((noinline)) double pore_content(const Patch &patch, double x, double *slope = nullptr)
{
    double c = 0, dc = 0;
    const SaturationLaw *last = nullptr;
    double se = 0, dse = 0;
    for (int k = 0; k < patch.size(); ++k) {
        const SaturationLaw &r = patch.law(k);
        if (r.model == saturation_full) continue;
        const double weight = patch.weight(k);
        if (weight == 0) continue;
        const double w = weight * (1 - r.sr);
        if (&r != last) {
            se = effective_saturation(r, x, slope ? &dse : nullptr);
            last = &r;
        }
        c += w * se;
        if (slope) dc += w * dse;
        const double fluid = patch.fluid(k);
        if (fluid != 0) {
            // 1 - S = (1 - Sr)*(1 - Se), the empty fraction of the pores.
            const double empty = (1 - r.sr) * (1 - se);
            c -= fluid * empty * x;
            if (slope) dc -= fluid * (empty - x * (1 - r.sr) * dse);
        }
    }
    if (slope) *slope = dc;
    return c;
}

// Highest saturation threshold among the patch's present unsaturated laws, or
// -HUGE_VAL when there is none: p and x at or above it are saturated for every
// entry, where the update is linear.
#pragma acc routine seq
template <class Patch>
inline double patch_p_sat(const Patch &patch)
{
    double p_sat = -HUGE_VAL;
    for (int k = 0; k < patch.size(); ++k) {
        const SaturationLaw &r = patch.law(k);
        if (r.model != saturation_full && patch.weight(k) != 0)
            p_sat = std::max(p_sat, air_entry_pressure(r));
    }
    return p_sat;
}

// Content change M(x) - M(p), for the fluid balance.
#pragma acc routine seq
template <class Patch>
inline double content_change(const Patch &patch, double linear_storage, double p, double x)
{
    return linear_storage * (x - p) + (pore_content(patch, x) - pore_content(patch, p));
}

// Pressure x with M(x) - M(p) = dm (linear_storage > 0), with p_sat = patch_p_sat(patch).
// If p and trial = p + dm/linear_storage are saturated, return trial. Otherwise the
// slope of M is at least linear_storage less the fluid storage f_k*(1 - Sr_k) of the
// pores empty at residual saturation, so p and p + dm over that floor
// bracket the root, which safeguarded Newton finds with bisection as
// fallback. Sets (never clears) invalid for nonfinite input, a floor that is
// not positive, or a residual that does not reach round-off.
#pragma acc routine seq
template <class Patch>
inline double advance_content(const Patch &patch, double linear_storage, double p, double dm, int &invalid,
                              double p_sat)
{
    const double trial = p + dm / linear_storage;
    if (!(linear_storage > 0 && std::isfinite(linear_storage) && std::isfinite(p) && std::isfinite(trial))) {
        invalid = 1;
        return p;
    }
    if (p >= p_sat && trial >= p_sat) return trial;
    double pores = 0, widest = 0, empty_storage = 0;
    int guide = 0;
    for (int k = 0; k < patch.size(); ++k) {
        const SaturationLaw &r = patch.law(k);
        if (r.model == saturation_full) continue;
        const double weight = patch.weight(k);
        if (weight == 0) continue;
        const double w = weight * (1 - r.sr);
        pores += w;
        empty_storage += patch.fluid(k) * (1 - r.sr);
        if (w > widest) { widest = w; guide = k; }
    }
    const double floor = linear_storage - empty_storage;
    const double reach = empty_storage == 0 ? trial : p + dm / floor;
    if (!(floor > 0 && std::isfinite(reach))) {
        invalid = 1;
        return p;
    }

    const double c0 = pore_content(patch, p);
    // g is a difference of contents of size ~pores, so its round-off floor is
    // ~eps*pores; stopping there is what the fluid balance can resolve.
    const double tol = 4 * DBL_EPSILON * (std::fabs(dm) + pores);
    double lo = std::min(p, reach), hi = std::max(p, reach);
    // First guess: the dominant element's inverse with storage neglected.
    double x = 0.5*lo + 0.5*hi;
    {
        const SaturationLaw &r = patch.law(guide);
        const double se = effective_saturation(r, p) + dm / pores;
        if (se > 0 && se < 1) x = std::min(std::max(pressure_of_effective_saturation(r, se), lo), hi);
    }
    for (int it = 0; it < 100; ++it) {
        double slope;
        const double g = linear_storage * (x - p) + (pore_content(patch, x, &slope) - c0) - dm;
        if (!std::isfinite(g)) {
            invalid = 1;
            return x;
        }
        double next = x - g / (linear_storage + slope);
        // At the floor, the free Newton correction removes the one-sided
        // residual that would otherwise accumulate in the fluid balance.
        if (std::fabs(g) <= tol) return std::min(std::max(next, lo), hi);
        if (g < 0) lo = x; else hi = x;
        if (!(next > lo && next < hi)) {
            next = 0.5*lo + 0.5*hi;
            if (next == lo || next == hi) {
                const double other = x == lo ? hi : lo;
                const double residual = linear_storage * (other - p) + (pore_content(patch, other) - c0) - dm;
                const bool take_other = std::fabs(residual) < std::fabs(g);
                // The bracket end can round just inside the true bound.
                const double resolution = DBL_EPSILON * std::fabs(reach) * linear_storage;
                if (!std::isfinite(residual) ||
                    ((g < 0) == (residual < 0) && std::fabs(take_other ? residual : g) > tol + resolution))
                    invalid = 1;
                return take_other ? other : x;
            }
        }
        x = next;
    }
    invalid = 1;
    return x;
}

#endif
