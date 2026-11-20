#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

#include "constants.hpp"
#include "parameters.hpp"
#include "matprops.hpp"
#include "prescribed_slip.hpp"
#include "utils.hpp"

namespace {

std::vector<SlipPatch> slip_patches(const Param& param)
{
    std::vector<SlipPatch> patches;
    const Source& src = param.source;
    if (src.slip_option == 1) {
        SlipPatch p;
        for (int d=0; d<NDIMS; ++d)
            p.center[d] = src.patch_center[d];
        p.strike = src.patch_strike;
        p.dip = src.patch_dip;
        p.rake = src.patch_rake;
        p.length = src.patch_length;
        p.width = src.patch_width;
        p.slip = src.patch_slip;
        patches.push_back(p);
    }
    return patches;
}


// (east, north, up) -> model components; 2D keeps east and up
void to_model(const double v3[3], double v[NDIMS])
{
#ifdef THREED
    for (int d=0; d<3; ++d) v[d] = v3[d];
#else
    v[0] = v3[0];
    v[1] = v3[2];
#endif
}


// sym(a (x) b) in the storage order of tensor_t
void sym_outer(const double a[NDIMS], const double b[NDIMS], double t[NSTR])
{
#ifdef THREED
    t[0] = a[0]*b[0];
    t[1] = a[1]*b[1];
    t[2] = a[2]*b[2];
    t[3] = 0.5 * (a[0]*b[1] + a[1]*b[0]);
    t[4] = 0.5 * (a[0]*b[2] + a[2]*b[0]);
    t[5] = 0.5 * (a[1]*b[2] + a[2]*b[1]);
#else
    t[0] = a[0]*b[0];
    t[1] = a[1]*b[1];
    t[2] = 0.5 * (a[0]*b[1] + a[1]*b[0]);
#endif
}


// Frobenius norm of a symmetric tensor_t entry; the shear components count twice
double frobenius(const double t[NSTR])
{
    double sum = 0;
    for (int i=0; i<NDIMS; ++i) sum += t[i]*t[i];
    for (int i=NDIMS; i<NSTR; ++i) sum += 2*t[i]*t[i];
    return std::sqrt(sum);
}


double dot(const double a[NDIMS], const double b[NDIMS])
{
    double s = 0;
    for (int d=0; d<NDIMS; ++d) s += a[d]*b[d];
    return s;
}


void build_slip_eigenstrain(const Param& param, Variables& var)
{
    const std::vector<SlipPatch> patches = slip_patches(param);
    const double halfwidth = param.source.band_halfwidth * param.mesh.resolution;

    var.slip_eigenstrain = new tensor_t(var.nelem, 0);
    tensor_t& eps = *var.slip_eigenstrain;
    std::vector<char> in_band(var.nelem);

    std::cout << "  Prescribed slip: eigenstrain band of half-width " << std::lround(halfwidth)
              << " m on " << patches.size() << " patch(es), " << var.nelem << " elements\n";

    for (std::size_t p=0; p<patches.size(); ++p) {
        const SlipPatch& sp = patches[p];
        double as3[3], ad3[3], n3[3], d3[3];
        slip_patch_frame(sp.strike, sp.dip, sp.rake, as3, ad3, n3, d3);
        double as[NDIMS], ad[NDIMS], n[NDIMS], d[NDIMS];
        to_model(as3, as);
        to_model(ad3, ad);
        to_model(n3, n);
        to_model(d3, d);

        double s[NDIMS];
        for (int i=0; i<NDIMS; ++i) s[i] = sp.slip * d[i];
        double sn[NSTR];
        sym_outer(s, n, sn);

#ifdef THREED
        const double area = sp.length * sp.width;
#else
        const double area = sp.width;  // per unit length out of the plane
#endif

        int count = 0;
        double band_volume = 0;
        for (int e=0; e<var.nelem; ++e) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double r[NDIMS] = {0};
            for (int k=0; k<NODES_PER_ELEM; ++k)
                for (int i=0; i<NDIMS; ++i)
                    r[i] += (*var.coord)[conn[k]][i] / NODES_PER_ELEM;
            for (int i=0; i<NDIMS; ++i) r[i] -= sp.center[i];

            bool in = std::fabs(dot(r, ad)) <= 0.5 * sp.width &&
                      std::fabs(dot(r, n)) <= halfwidth;
#ifdef THREED
            in = in && std::fabs(dot(r, as)) <= 0.5 * sp.length;
#endif
            in_band[e] = in;
            if (in) {
                ++count;
                band_volume += (*var.volume)[e];
            }
        }
        if (count == 0) {
            die_error(EXIT_CONFIG_VALUE, "prescribed slip patch ", p,
                      " contains no element centroid; ",
                      "widen source.band_halfwidth or check the patch position.");
        }

        // potency A sym(s (x) n) spread over the band's actual volume
        const double scale = area / band_volume;
        double mu_volume = 0;
        for (int e=0; e<var.nelem; ++e) {
            if (!in_band[e]) continue;
            for (int i=0; i<NSTR; ++i)
                eps[e][i] += scale * sn[i];
            mu_volume += var.mat->shearm(e) * (*var.volume)[e];
        }
        const double mu = mu_volume / band_volume;
        // sym(s (x) n) has Frobenius norm |s|/sqrt(2) when s lies in the plane, so this
        // equals mu A |s| unless the frame is wrong
        double scaled[NSTR];
        for (int i=0; i<NSTR; ++i) scaled[i] = scale * sn[i];
        const double moment_band = std::sqrt(2.0) * frobenius(scaled) * mu_volume;
        const double moment = mu * area * sp.slip;

        const std::ios::fmtflags flags = std::cout.flags();
        const std::streamsize precision = std::cout.precision();
        std::cout << std::scientific << std::setprecision(4)
                  << "    patch " << p << ": " << count << " elements, effective width "
                  << band_volume / area << " m, mean shear modulus " << mu << " Pa, M0 "
                  << moment << (NDIMS == 3 ? " N m" : " N m/m") << " (band sum " << moment_band << ")";
#ifdef THREED
        std::cout << std::fixed << std::setprecision(2)
                  << ", Mw " << (2.0 / 3.0) * (std::log10(moment) - 9.1);
#endif
        std::cout << '\n';
        std::cout.flags(flags);
        std::cout.precision(precision);
    }
}

} // namespace


void slip_patch_frame(double strike, double dip, double rake,
                      double along_strike[3], double down_dip[3],
                      double normal[3], double slip_dir[3])
{
    const double phi = strike * DEG2RAD;
    const double delta = dip * DEG2RAD;
    const double lambda = rake * DEG2RAD;

    along_strike[0] = std::sin(phi);
    along_strike[1] = std::cos(phi);
    along_strike[2] = 0;

    down_dip[0] = std::cos(delta) * std::cos(phi);
    down_dip[1] = -std::cos(delta) * std::sin(phi);
    down_dip[2] = -std::sin(delta);

    normal[0] = std::sin(delta) * std::cos(phi);
    normal[1] = -std::sin(delta) * std::sin(phi);
    normal[2] = std::cos(delta);

    // rake 90 (thrust) moves the hanging wall up dip
    for (int i=0; i<3; ++i)
        slip_dir[i] = std::cos(lambda) * along_strike[i] - std::sin(lambda) * down_dip[i];
}


double slip_ramp_fraction(const Param& param, double time)
{
    const double t0 = param.source.slip_start_time_in_yr * YEAR2SEC;
    const double duration = param.source.slip_duration_in_yr * YEAR2SEC;
    if (time <= t0) return 0;
    if (time >= t0 + duration) return 1;
    return (time - t0) / duration;
}


void prepare_prescribed_slip(const Param& param, Variables& var)
{
    if (slip_ramp_increment(param, var.time, var.dt) > 0) {
        if (! var.slip_eigenstrain)
            build_slip_eigenstrain(param, var);
        return;
    }

    const double t_end = (param.source.slip_start_time_in_yr +
                          param.source.slip_duration_in_yr) * YEAR2SEC;
    if (var.slip_eigenstrain && var.time - var.dt >= t_end) {
        #pragma acc wait
        delete var.slip_eigenstrain;
        var.slip_eigenstrain = nullptr;
    }
}
