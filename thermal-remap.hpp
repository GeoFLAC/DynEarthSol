#ifndef DYNEARTHSOL3D_THERMAL_REMAP_HPP
#define DYNEARTHSOL3D_THERMAL_REMAP_HPP

#include <algorithm>
#include <array>
#include <limits>

#include "matprops.hpp"
#include "utils.hpp"

constexpr double sensible_heat_reference = 273.;  // K

using SimplexValues = std::array<double, NODES_PER_ELEM>;

inline bool has_thermal_expansion(const double_vec &alpha)
{
    return std::any_of(alpha.begin(),alpha.end(),[](double a) { return a != 0.; });
}

inline double checked_heat_capacity(const MatProps &mat, int e)
{
    const double capacity = mat.vol_heat_capacity(e);
    if (!(capacity > 0) || !std::isfinite(capacity))
        die(EXIT_RUNTIME_NAN, "Temperature remapping requires finite positive volumetric heat capacity.");
    return capacity;
}

struct TemperatureCell {
    long double overlap_sensible_heat = 0;
    double lower = std::numeric_limits<double>::infinity();
    double upper = -std::numeric_limits<double>::infinity();
    SimplexValues exterior{};
    bool changed = false;


};

// For fixed material volumes and u = mean(T) - 273 K, the dry mass
// and heat capacity equal their reference values minus slope times u.
// The slopes use different weights when the specific heats differ.
struct DryCell {
    double mass, mass_slope, capacity, capacity_slope;
};

struct HeatTargets {
    uchar_vec fixed;
    double_vec lower, upper, base;
    std::vector<long double> target;
    int_vec cells, index;
    std::vector<DryCell> laws;
    int_vec free_nodes;
};

// Redistribute sensible heat within bounds, then enforce dry mass when supplied.
void balance_remapped_heat(const Param &param, Variables &var, const HeatTargets &heat,
                           const std::vector<TemperatureCell> &cell_heat, const double_vec &cell_mass_target);

#endif
