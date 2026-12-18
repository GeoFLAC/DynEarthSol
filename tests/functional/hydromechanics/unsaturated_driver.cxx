// Command driver for check_unsaturated_header.py; reads stdin, one command
// per line, and prints results with 17 significant digits.
//   eval model alpha n sr p        -> se dse sat kr bishop
//   load model alpha n sr p        -> integral of S dp
//   pinv model alpha n sr se       -> p
//   advance hmass p dm count {model alpha n sr weight}*count -> x change(x) invalid
//   weighted hmass p dm count {model alpha n sr weight fluid}*count -> x change(x) invalid
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "unsaturated.hpp"

namespace {

struct Patch
{
    std::vector<SaturationLaw> laws;
    std::vector<double> weights, fluids;
    int size() const { return static_cast<int>(laws.size()); }
    const SaturationLaw &law(int k) const { return laws[k]; }
    double weight(int k) const { return weights[k]; }
    double fluid(int k) const { return fluids.empty() ? 0 : fluids[k]; }
};

// strtod also accepts nan and inf, which operator>> rejects.
double num(std::istream &in)
{
    std::string s;
    in >> s;
    return std::strtod(s.c_str(), nullptr);
}

SaturationLaw read_law(std::istream &in)
{
    SaturationLaw r;
    r.model = static_cast<int>(num(in));
    r.alpha = num(in);
    r.n = num(in);
    r.sr = num(in);
    return r;
}

} // namespace

int main()
{
    std::string cmd;
    while (std::cin >> cmd) {
        if (cmd == "eval") {
            const SaturationLaw r = read_law(std::cin);
            const double p = num(std::cin);
            double dse;
            const double se = effective_saturation(r, p, &dse);
            std::printf("%.17g %.17g %.17g %.17g %.17g\n", se, dse,
                        saturation(r, p), relative_permeability(r, p), se * p);
        } else if (cmd == "load") {
            const SaturationLaw r = read_law(std::cin);
            VanGenuchtenIntegral vg;
            if (r.model == saturation_van_genuchten && r.n != 2) vg.initialize(r.n);
            std::printf("%.17g\n", equivalent_pressure(r,num(std::cin),&vg));
        } else if (cmd == "pinv") {
            const SaturationLaw r = read_law(std::cin);
            std::printf("%.17g\n", pressure_of_effective_saturation(r, num(std::cin)));
        } else if (cmd == "advance" || cmd == "weighted") {
            const double hmass = num(std::cin), p = num(std::cin), dm = num(std::cin);
            const int count = static_cast<int>(num(std::cin));
            Patch patch;
            for (int k = 0; k < count; ++k) {
                patch.laws.push_back(read_law(std::cin));
                patch.weights.push_back(num(std::cin));
                if (cmd == "weighted") patch.fluids.push_back(num(std::cin));
            }
            int invalid = 0;
            const double x = advance_content(patch, hmass, p, dm, invalid, patch_p_sat(patch));
            std::printf("%.17g %.17g %d\n", x, content_change(patch, hmass, p, x), invalid);
        } else {
            std::fprintf(stderr, "unknown command %s\n", cmd.c_str());
            return 1;
        }
    }
    return 0;
}
