#ifndef DYNEARTHSOL3D_PORTABLE_MATH_HPP
#define DYNEARTHSOL3D_PORTABLE_MATH_HPP

// Elementary functions for all computations that change the fields of a model. By default they are those of
// std::. With PORTABLE_MATH, which nofma=1 defines, they give the same bits on every host and GPU, so that a GPU
// run can be compared with a CPU run: the math libraries of g++, of nvc++ and of a GPU round the last digit
// differently. They then use only +, -, *, / and sqrt(), which IEEE 754 rounds in one way, if the compiler forms no
// fused multiply-add. They are slower, and their errors are at most about 2 units in the last place; for pow() they
// grow with |y log(x)|.
//
// expm1, log, log1p, asinh, sin, cos, atan, cbrt and erf follow fdlibm:
// ====================================================
// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
// Developed at SunPro, a Sun Microsystems, Inc. business.
// Permission to use, copy, modify, and distribute this software is freely granted, provided that this
// notice is preserved.
// ====================================================

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#ifndef PORTABLE_MATH

namespace portable {
using std::exp; using std::expm1; using std::log; using std::log1p; using std::log10; using std::asinh;
using std::pow; using std::cbrt; using std::sin; using std::cos; using std::tan;
using std::atan; using std::atan2; using std::acos; using std::erf; using std::hypot;
}

#else

namespace portable {

#pragma acc routine seq
inline std::uint64_t to_bits(double x)
{
    std::uint64_t bits;
    std::memcpy(&bits, &x, sizeof bits);
    return bits;
}

#pragma acc routine seq
inline double from_bits(std::uint64_t bits)
{
    double x;
    std::memcpy(&x, &bits, sizeof x);
    return x;
}

// 2^k for a normal result
#pragma acc routine seq
inline double power_of_two(int k) { return from_bits(std::uint64_t(k + 1023) << 52); }

// y 2^k, rounded once also where the result is subnormal
#pragma acc routine seq
inline double scale(double y, int k)
{
    if (k > 1023) return y*power_of_two(1023)*power_of_two(k - 1023);
    if (k >= -1021) return y*power_of_two(k);
    return y*power_of_two(k + 1000)*power_of_two(-1000);
}

// Where a check of the bits suffices, exp(), log() and pow() use it: a GPU has few double units.
#pragma acc routine seq
inline double exp(double x)
{
    const double ln2_hi = 6.93147180369123816490e-01, ln2_lo = 1.90821492927058770002e-10;
    const bool extreme = (to_bits(x) & 0x7fffffffffffffffULL) > 0x4086200000000000ULL;   // |x| > 708
    if (extreme) {
        if (!(x == x)) return x;
        if (x > 7.09782712893383973096e+02) return std::numeric_limits<double>::infinity();
        if (x < -7.45133219101941108420e+02) return 0;
    }
    const int k = int(1.44269504088896338700e+00*x + std::copysign(0.5, x));
    const double r = (x - k*ln2_hi) - k*ln2_lo;
    // (exp(r) - 1 - r)/r^2 for |r| < 0.35, to 3e-19 of exp(r)
    const double q = 0.5 + r*(0.1666666666666667 + r*(0.04166666666666667 + r*(0.008333333333326112 +
                     r*(0.001388888888888373 + r*(0.0001984126987490126 + r*(2.4801587325605368e-05 +
                     r*(2.7557255297969626e-06 + r*(2.755727357005426e-07 + r*(2.5105259538456094e-08 +
                     r*2.0914717359414225e-09)))))))));
    const double value = 1 + (r + r*r*q);
    return extreme ? scale(value, k) : from_bits(to_bits(value) + (std::uint64_t(k) << 52));
}

#pragma acc routine seq
inline double expm1(double x)
{
    const double ln2_hi = 6.93147180369123816490e-01, ln2_lo = 1.90821492927058770002e-10;
    if (!(x == x)) return x;
    if (x > 7.09782712893383973096e+02) return std::numeric_limits<double>::infinity();
    if (x < -40) return -1;
    if (x < 1e-17 && x > -1e-17) return x;
    const int k = x > -0.34657359027997264 && x < 0.34657359027997264 ? 0 :
                  int(1.44269504088896338700e+00*x + (x < 0 ? -0.5 : 0.5));
    const double hi = x - k*ln2_hi, lo = k*ln2_lo, r = hi - lo, c = (hi - r) - lo;
    const double half = 0.5*r, hxs = r*half;
    const double r1 = 1 + hxs*(-3.33333333333331316428e-02 + hxs*(1.58730158725481460165e-03 +
                      hxs*(-7.93650757867487942473e-05 + hxs*(4.00821782732936239552e-06 +
                      hxs*-2.01099218183624371326e-07))));
    double t = 3 - r1*half;
    double e = hxs*((r1 - t)/(6 - r*t));
    if (k == 0) return r - (r*e - hxs);
    e = (r*(e - c) - c) - hxs;
    if (k == -1) return 0.5*(r - e) - 0.5;
    if (k == 1) return r < -0.25 ? -2*(e - (r + 0.5)) : 1 + 2*(r - e);
    if (k <= -2 || k > 56) return scale(1 - (e - r), k) - 1;
    if (k < 20) return scale((1 - power_of_two(-k)) - (e - r), k);
    return scale((r - (e + power_of_two(-k))) + 1, k);
}

// log((1 + f) 2^k + correction), for 1 + f in about [sqrt(1/2), sqrt(2)]
#pragma acc routine seq
inline double log_reduced(double f, int k, double correction)
{
    const double ln2_hi = 6.93147180369123816490e-01, ln2_lo = 1.90821492927058770002e-10;
    const double half = 0.5*f*f, s = f/(2 + f), z = s*s;
    const double r = z*(6.666666666666735130e-01 + z*(3.999999999940941908e-01 + z*(2.857142874366239149e-01 +
                     z*(2.222219843214978396e-01 + z*(1.818357216161805012e-01 + z*(1.531383769920937332e-01 +
                     z*1.479819860511658591e-01))))));
    if (k == 0) return f - (half - s*(half + r));
    return k*ln2_hi - ((half - (s*(half + r) + (k*ln2_lo + correction))) - f);
}

// x = m 2^k with m in [sqrt(1/2), sqrt(2)), for a positive finite x. Returns k.
#pragma acc routine seq
inline int split(double x, double &m)
{
    int k = 0;
    std::uint64_t bits = to_bits(x);
    if (bits < 0x0010000000000000ULL) {   // subnormal
        bits = to_bits(x*power_of_two(54));
        k = -54;
    }
    const std::uint64_t above = bits - 0x3fe6a09e667f3bcdULL;   // from the bits of sqrt(1/2)
    m = from_bits(bits - (above & 0xfff0000000000000ULL));
    return k + int(std::int64_t(above) >> 52);
}

#pragma acc routine seq
inline double log(double x)
{
    if (to_bits(x) - 1 >= 0x7fefffffffffffffULL) {   // not positive and finite
        if (x == 0) return -std::numeric_limits<double>::infinity();
        return x > 0 ? x : std::numeric_limits<double>::quiet_NaN();
    }
    double m;
    const int k = split(x, m);
    return log_reduced(m - 1, k, 0);
}

#pragma acc routine seq
inline double log1p(double x)
{
    if (x > -0.29289321881345243 && x < 0.41421356237309503) return log_reduced(x, 0, 0);
    if (!(x > -1 && x <= std::numeric_limits<double>::max())) return log(1 + x);
    const double u = 1 + x;
    double m;
    const int k = split(u, m);
    // What the sum 1 + x lost, relative to it
    const double lost = (x > 1 ? 1 - (u - x) : x - (u - 1))/u;
    return k == 0 ? log_reduced(m - 1, 0, 0) + lost : log_reduced(m - 1, k, lost);
}

#pragma acc routine seq
inline double log10(double x) { return log(x)*4.34294481903251816668e-01; }

#pragma acc routine seq
inline double asinh(double x)
{
    const double a = std::fabs(x), t = a*a;
    if (!(a >= 1e-8)) return x;
    const double value = a > 1e8 ? log(a) + 6.93147180559945286227e-01 :
                         a > 2 ? log(2*a + 1/(std::sqrt(1 + t) + a)) : log1p(a + t/(1 + std::sqrt(1 + t)));
    return x < 0 ? -value : value;
}

// Real powers of a base that is not negative
#pragma acc routine seq
inline double pow(double x, double y)
{
    if (to_bits(y) << 16 == 0) {   // y has no more than five binary digits
        if (y == 0) return 1;
        if (y == 1) return x;
        if (y == 2) return x*x;
        if (y == 3) return x*x*x;
        if (y == 0.5) return std::sqrt(x);
    }
    return exp(y*log(x));
}

#pragma acc routine seq
inline double cbrt(double x)
{
    if (x == 0 || !(x == x) || std::fabs(x) > std::numeric_limits<double>::max()) return x;
    double a = std::fabs(x), unit = 1;
    if (a < std::numeric_limits<double>::min()) {
        a *= power_of_two(54);
        unit = power_of_two(-18);
    }
    // A third of the exponent gives 5 bits, a rational step 23 bits, a Newton step the rest.
    double t = from_bits((std::uint64_t(std::uint32_t(to_bits(a) >> 32)/3 + 715094163) << 32));
    const double r = t*t/a, s = 5.42857142857142815906e-01 + r*t;
    t *= 3.57142857142857150787e-01 + 1.60714285714285720630e+00/(s + 1.41428571428571436819e+00 +
                                                                  -7.05306122448979611050e-01/s);
    t = from_bits((to_bits(t) & 0xffffffff00000000ULL) + 0x100000000ULL);   // so that t*t is exact
    const double q = a/(t*t);
    t = (t + t*((q - t)/(t + t + q)))*unit;
    return x < 0 ? -t : t;
}

// sin and cos of r + tail, for |r| below pi/4
#pragma acc routine seq
inline double sin_reduced(double r, double tail)
{
    const double z = r*r, v = z*r;
    const double p = 8.33333333332248946124e-03 + z*(-1.98412698298579493134e-04 +
                     z*(2.75573137070700676789e-06 + z*(-2.50507602534068634195e-08 +
                     z*1.58969099521155010221e-10)));
    return r - ((z*(0.5*tail - v*p) - tail) - v*-1.66666666666666324348e-01);
}

#pragma acc routine seq
inline double cos_reduced(double r, double tail)
{
    const double z = r*r;
    const double p = z*(4.16666666666666019037e-02 + z*(-1.38888888888741095749e-03 +
                     z*(2.48015872894767294178e-05 + z*(-2.75573143513906633035e-07 +
                     z*(2.08757232129817482790e-09 + z*-1.13596475577881948265e-11)))));
    const double half = 0.5*z, w = 1 - half;
    return w + (((1 - w) - half) + (z*p - r*tail));
}

// x = quadrant pi/2 + r + tail. For angles up to about 1e5; the tail loses digits beyond.
#pragma acc routine seq
inline int reduce_angle(double x, double &r, double &tail)
{
    const double turns = x*6.36619772367581382433e-01;
    const long long quadrant = (long long)(turns + (x < 0 ? -0.5 : 0.5));
    const double n = double(quadrant);
    // pi/2 in three parts, the first two of 33 bits
    const double first = x - n*1.57079632673412561417e+00, w = n*6.07710050630396597660e-11;
    const double second = first - w;
    const double rest = n*2.02226624879595063154e-21 - ((first - second) - w);
    r = second - rest;
    tail = (second - r) - rest;
    return int(quadrant & 3);
}

#pragma acc routine seq
inline double sin(double x)
{
    double r, tail;
    const int quadrant = reduce_angle(x, r, tail);
    const double value = quadrant & 1 ? cos_reduced(r, tail) : sin_reduced(r, tail);
    return quadrant & 2 ? -value : value;
}

#pragma acc routine seq
inline double cos(double x)
{
    double r, tail;
    const int quadrant = reduce_angle(x, r, tail);
    const double value = quadrant & 1 ? sin_reduced(r, tail) : cos_reduced(r, tail);
    return quadrant == 1 || quadrant == 2 ? -value : value;
}

#pragma acc routine seq
inline double tan(double x)
{
    double r, tail;
    const int quadrant = reduce_angle(x, r, tail);
    const double s = sin_reduced(r, tail), c = cos_reduced(r, tail);
    return quadrant & 1 ? -c/s : s/c;
}

#pragma acc routine seq
inline double atan(double x)
{
    const double a = std::fabs(x);
    if (!(a < 1e18)) return !(x == x) ? x : x > 0 ? 1.57079632679489655800e+00 : -1.57079632679489655800e+00;
    // atan(a) = hi + lo + atan(t)
    double t = a, hi = 0, lo = 0;
    if (a >= 2.4375) {
        t = -1/a;
        hi = 1.57079632679489655800e+00;
        lo = 6.12323399573676603587e-17;
    } else if (a >= 1.1875) {
        t = (a - 1.5)/(1 + 1.5*a);
        hi = 9.82793723247329054082e-01;
        lo = 1.39033110312309984516e-17;
    } else if (a >= 0.6875) {
        t = (a - 1)/(a + 1);
        hi = 7.85398163397448278999e-01;
        lo = 3.06161699786838301793e-17;
    } else if (a >= 0.4375) {
        t = (2*a - 1)/(2 + a);
        hi = 4.63647609000806093515e-01;
        lo = 2.26987774529616870924e-17;
    }
    const double z = t*t, w = z*z;
    const double odd = z*(3.33333333333329318027e-01 + w*(1.42857142725034663711e-01 + w*(9.09088713343650656196e-02 +
                       w*(6.66107313738753120669e-02 + w*(4.97687799461593236017e-02 + w*1.62858201153657823623e-02)))));
    const double even = w*(-1.99999999998764832476e-01 + w*(-1.11111104054623557880e-01 +
                        w*(-7.69187620504482999495e-02 + w*(-5.83357013379057348645e-02 +
                        w*-3.65315727442169155270e-02))));
    const double value = hi == 0 ? t - t*(odd + even) : hi - ((t*(odd + even) - lo) - t);
    return x < 0 ? -value : value;
}

#pragma acc routine seq
inline double atan2(double y, double x)
{
    const double pi = 3.14159265358979311600e+00, pi_lo = 1.22464679914735317720e-16;
    if (!(x == x && y == y)) return x + y;
    if (y == 0) return x > 0 || (x == 0 && !std::signbit(x)) ? y : std::signbit(y) ? -pi : pi;
    if (x == 0) return y > 0 ? 0.5*pi : -0.5*pi;
    const double angle = atan(std::fabs(y/x));
    const double value = x > 0 ? angle : pi - (angle - pi_lo);
    return y < 0 ? -value : value;
}

#pragma acc routine seq
inline double acos(double x) { return atan2(std::sqrt((1 - x)*(1 + x)), x); }

#pragma acc routine seq
inline double erf(double x)
{
    const double a = std::fabs(x);
    if (!(a < 6)) return x == x ? (x < 0 ? -1. : 1.) : x;
    if (a < 0.84375) {
        const double z = x*x;
        const double r = 1.28379167095512558561e-01 + z*(-3.25042107247001499370e-01 + z*(-2.84817495755985104766e-02 +
                         z*(-5.77027029648944159157e-03 + z*-2.37630166566501626084e-05)));
        const double s = 1 + z*(3.97917223959155352819e-01 + z*(6.50222499887672944485e-02 +
                         z*(5.08130628187576562776e-03 + z*(1.32494738004321644526e-04 +
                         z*-3.96022827877536812320e-06))));
        return x + x*(r/s);
    }
    double value;
    if (a < 1.25) {
        const double t = a - 1;
        const double p = -2.36211856075265944077e-03 + t*(4.14856118683748331666e-01 + t*(-3.72207876035701323847e-01 +
                         t*(3.18346619901161753674e-01 + t*(-1.10894694282396677476e-01 +
                         t*(3.54783043256182359371e-02 + t*-2.16637559486879084300e-03)))));
        const double q = 1 + t*(1.06420880400844228286e-01 + t*(5.40397917702171048937e-01 +
                         t*(7.18286544141962662868e-02 + t*(1.26171219808761642112e-01 +
                         t*(1.36370839120290507362e-02 + t*1.19844998467991074170e-02)))));
        value = 8.45062911510467529297e-01 + p/q;
    } else {
        const double t = 1/(a*a);
        double r, s;
        if (a < 1/0.35) {
            r = -9.86494403484714822705e-03 + t*(-6.93858572707181764372e-01 + t*(-1.05586262253232909814e+01 +
                t*(-6.23753324503260060396e+01 + t*(-1.62396669462573470355e+02 + t*(-1.84605092906711035994e+02 +
                t*(-8.12874355063065934246e+01 + t*-9.81432934416914548592e+00))))));
            s = 1 + t*(1.96512716674392571292e+01 + t*(1.37657754143519042600e+02 + t*(4.34565877475229228821e+02 +
                t*(6.45387271733267880336e+02 + t*(4.29008140027567833386e+02 + t*(1.08635005541779435134e+02 +
                t*(6.57024977031928170135e+00 + t*-6.04244152148580987438e-02)))))));
        } else {
            r = -9.86494292470009928597e-03 + t*(-7.99283237680523006574e-01 + t*(-1.77579549177547519889e+01 +
                t*(-1.60636384855821916062e+02 + t*(-6.37566443368389627722e+02 + t*(-1.02509513161107724954e+03 +
                t*-4.83519191608651397019e+02)))));
            s = 1 + t*(3.03380607434824582924e+01 + t*(3.25792512996573918826e+02 + t*(1.53672958608443695994e+03 +
                t*(3.19985821950859553908e+03 + t*(2.55305040643316442583e+03 + t*(4.74528541206955367215e+02 +
                t*-2.24409524465858183362e+01))))));
        }
        const double head = from_bits(to_bits(a) & 0xffffffff00000000ULL);   // its square is exact
        value = 1 - exp(-head*head - 0.5625)*exp((head - a)*(head + a) + r/s)/a;
    }
    return x < 0 ? -value : value;
}

#pragma acc routine seq
inline double hypot(double x, double y, double z = 0)
{
    x = std::fabs(x);
    y = std::fabs(y);
    z = std::fabs(z);
    const double largest = std::fmax(x, std::fmax(y, z));
    if (!(largest > 0)) return x + y + z;
    x /= largest;   // no square overflows
    y /= largest;
    z /= largest;
    return largest*std::sqrt(x*x + y*y + z*z);
}

} // namespace portable

#ifdef PORTABLE_MATH_FOR_C
// For the C files of 3x3-C, which are compiled with this header included first. The standard headers that
// they include come before the macros.
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#define sin portable::sin
#define cos portable::cos
#define atan2 portable::atan2
#endif

#endif // PORTABLE_MATH

#endif // DYNEARTHSOL3D_PORTABLE_MATH_HPP
