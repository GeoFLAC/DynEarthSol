#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>

#include "thermal-remap.hpp"
#include "geometry.hpp"
#include "fields.hpp"

namespace {

// Reuse the same free vertices and cell order throughout the heat solve.
struct HeatDistribution {
    struct Node {
        int n, last_cell;
        double previous_temperature, capacity, net_heat;
        double heat_limit[2], requested_heat[2], accepted_fraction[2];
    };
    struct Source {
        long double temperature_sum, roundoff_scale;
        int recipient_indices[NODES_PER_ELEM];
        size_t count = 0;
        double share[NODES_PER_ELEM];
        int share_sign = 0;
    };
    std::vector<Source> sources;
    std::vector<Node> free_nodes;
    int_vec free_node_index, recipients;
    double_vec weight_sum;

    struct Patch {
        int_vec nodes, cells;
    };
    std::vector<Patch> patches;
    int_vec component;

    // A surviving cell couples its free vertices. Two patches that only
    // touch at a fixed temperature must never exchange rejected heat.
    void partition(const Variables &var, const int_vec &index)
    {
        component.assign(free_nodes.size(),-1);
        uchar_vec seen(index.empty() ? 0 : weight_sum.size());
        for (const auto &seed : free_nodes) {
            if (component[free_node_index[seed.n]] >= 0) continue;
            const int id = patches.size();
            patches.emplace_back();
            auto &patch = patches.back();
            patch.nodes.push_back(seed.n);
            component[free_node_index[seed.n]] = id;
            for (size_t i=0; i<patch.nodes.size(); ++i) {
                const int n = patch.nodes[i];
                const int *incident = var.support.patch(n);
                for (int j=0; j<var.support.size(n); ++j) {
                    const int e = incident[j];
                    if (!index.empty()) {
                        if (seen[index[e]]) continue;
                        seen[index[e]] = 1;
                        patch.cells.push_back(e);
                    }
                    const auto conn = (*var.connectivity)[e];
                    for (int k=0; k<NODES_PER_ELEM; ++k) {
                        const int m = free_node_index[conn[k]];
                        if (m < 0 || component[m] >= 0) continue;
                        component[m] = id;
                        patch.nodes.push_back(conn[k]);
                    }
                }
            }
        }
    }
};

void append_heat_recipients(const Variables &var, HeatDistribution &work, int source, int cell, int patch)
{
    const auto conn = (*var.connectivity)[cell];
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int i = work.free_node_index[conn[j]];
        if (i >= 0 && work.free_nodes[i].last_cell != source) {
            if (patch >= 0 && work.component[i] != patch) continue;
            work.free_nodes[i].last_cell = source;
            work.recipients.push_back(i);
        }
    }
}

void collect_heat_neighbors(const Variables &var, HeatDistribution &work, int e)
{
    auto &nodes = work.recipients;
    nodes.clear();
    int patch = -1;
    append_heat_recipients(var,work,e,e,patch);
    if (!work.component.empty()) {
        if (nodes.empty()) return;
        patch = work.component[nodes.front()];
    }
    const auto conn = (*var.connectivity)[e];
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        const int *support = var.support.patch(n);
        for (int k = 0; k < var.support.size(n); ++k) append_heat_recipients(var,work,e,support[k],patch);
    }
}

// Each element offers its heat defect to its own free nodes. Rejected heat
// may use the free nodes in the same element's vertex neighborhood.
// Limit the offers simultaneously so the result cannot follow a chain of cells
// in element order. Including the full nodal capacity accounts for the heat
// changed in every incident cell, including cells that survived the remesh.
long double distribute_heat_defects(Variables &var, const HeatTargets &heat, HeatDistribution &work,
                                    std::vector<long double> &defect, bool neighbors)
{
    const auto &cells = heat.cells;
    const auto &lower = heat.lower;
    const auto &upper = heat.upper;
    auto &temperature = *var.temperature;
    for (auto &node : work.free_nodes) {
        const int n = node.n;
        node.last_cell = -1;
        node.heat_limit[0] = node.capacity * (temperature[n] - lower[n]);
        node.heat_limit[1] = node.capacity * (upper[n] - temperature[n]);
        for (int sign = 0; sign < 2; ++sign) {
            node.requested_heat[sign] = 0.;
            node.accepted_fraction[sign] = 1.;
        }
    }
    int direct[NODES_PER_ELEM];
    const auto recipients = [&](size_t k) {
        if (neighbors) {
            collect_heat_neighbors(var,work,cells[k]);
            return std::make_pair(work.recipients.data(),work.recipients.size());
        }
        if (!work.sources.empty()) {
            auto &source = work.sources[k];
            return std::make_pair(source.recipient_indices,source.count);
        }
        // Vertices of one simplex are distinct. Only neighbors need marking.
        const auto conn = (*var.connectivity)[cells[k]];
        size_t count = 0;
        for (int j=0; j<NODES_PER_ELEM; ++j) {
            const int i = work.free_node_index[conn[j]];
            if (i >= 0) direct[count++] = i;
        }
        return std::make_pair(direct,count);
    };
    const auto distribution_weight = [&](int i, int sign) {
        // Inside the source element each P1 vertex has the same local mass.
        const auto &node = work.free_nodes[i];
        return neighbors ? node.heat_limit[sign] : node.heat_limit[sign] / node.capacity;
    };
    for (size_t k=0; k<cells.size(); ++k) {
        work.weight_sum[k] = 0.;
        if (defect[k] == 0.) continue;
        const auto [v,len] = recipients(k);
        const int sign = defect[k] > 0.;
        double available = 0.;
        for (size_t j=0; j<len; ++j) available += distribution_weight(v[j],sign);
        if (available == 0.) continue;
        const double offer = static_cast<double>(std::fabs(defect[k]));
        work.weight_sum[k] = available;
        for (size_t j=0; j<len; ++j) {
            const int i = v[j];
            work.free_nodes[i].requested_heat[sign] += offer * (distribution_weight(i,sign) / available);
        }
    }
    bool limited = false;
    for (auto &node : work.free_nodes) {
        node.last_cell = -1;
        const double net = node.requested_heat[1] - node.requested_heat[0];
        const int sign = net > 0.;
        if (std::fabs(net) > node.heat_limit[sign]) {
            node.accepted_fraction[sign] = (node.heat_limit[sign] + node.requested_heat[1-sign]) /
                                           node.requested_heat[sign];
            limited = true;
        }
    }

    long double remaining = 0.;
    for (size_t k=0; k<cells.size(); ++k) {
        if (work.weight_sum[k] != 0.) {
            // With no clipped offers the second gather would sum exactly
            // the same weights in the same order as the first one.
            if (!limited) {
                defect[k] = 0.;
                continue;
            }
            const auto [v,len] = recipients(k);
            const int sign = defect[k] > 0.;
            double placed = 0.;
            for (size_t j=0; j<len; ++j) {
                const int i = v[j];
                placed += work.free_nodes[i].accepted_fraction[sign] * distribution_weight(i,sign);
            }
            defect[k] *= 1. - std::min(placed / work.weight_sum[k],1.);
        }
        remaining += std::fabs(defect[k]);
    }
    for (const auto &node : work.free_nodes) {
        const int n = node.n;
        const double heat = node.accepted_fraction[1]*node.requested_heat[1] -
                            node.accepted_fraction[0]*node.requested_heat[0];
        temperature[n] = std::clamp(temperature[n] + heat / node.capacity,lower[n],upper[n]);
    }
    return remaining;
}

// Safeguarded Newton for a continuous, nondecreasing piecewise-linear
// constraint. A flat segment has no usable derivative. Expand the bracket
// until a breakpoint is crossed, then bisect if Newton leaves the bracket.
template <class Evaluate>
bool solve_clipped_moment(double &x, double tolerance, double full_slope, Evaluate evaluate)
{
    double hi = std::numeric_limits<double>::infinity(), lo = -hi;
    double stride = std::abs(x);
    for (int i=0; i<std::numeric_limits<double>::digits; ++i) {
        double residual, slope;
        if (!evaluate(x,residual,slope) || !std::isfinite(residual)) return false;
        if (std::abs(residual) <= tolerance) return true;
        if (residual > 0.) hi = x;
        else lo = x;
        stride = std::max(2.*stride,std::abs(residual)/full_slope);
        double next = slope > 0. ? x-residual/slope : x;
        if (!(lo < next && next < hi) ||
            ((!std::isfinite(lo) || !std::isfinite(hi)) && std::abs(next-x) > stride))
            next = std::isfinite(lo) && std::isfinite(hi) ? .5*(lo+hi)
                 : x-std::copysign(stride,residual);
        if (!std::isfinite(next) || next == x) return false;
        x = next;
    }
    return false;
}

// A nodal temperature change d removes mass_slope*d of mass at fixed composition.
// The mass constraint narrows the admissible temperature interval [lower, upper].
// Cell heat changes by a*s - b*s*s, where s sums the free nodal changes.
struct ThermalBound {
    double lower, upper, mass_slope;
    double mass_limited_lower, mass_limited_upper, heat_slope, cold, hot;
    long double heat_per_mass_loss;
    double lump, step;
};
struct HeatChange {
    int node[NODES_PER_ELEM];
    double linear_heat_coeff, quadratic_heat_coeff, heat_deficit, reference_heat_capacity;
};

struct HeatConstraints {
    long double mass_excess, mass_tolerance, heat_deficit;
};

// Minimize the sum of squared cell errors in temperature units.
// Lump the normal matrix of the cell means and project each step
// onto the nodal bounds and mass constraint before restoring heat.
template <class Visit>
void improve_cell_heat(std::vector<ThermalBound> &bounds, const std::vector<HeatChange> &cells,
                       const HeatConstraints &balance, bool weighted, double_vec &trial, double_vec &prev, Visit visit)
{
    const int count = bounds.size()-1;
    for (auto &v : bounds) v.lump = 0.;
    for (const auto &cell : cells) {
        int free = 0;
        for (int i : cell.node) free += i != count;
        const double w = weighted ? cell.reference_heat_capacity : 1.;
        const double lump = w*free/(NODES_PER_ELEM*NODES_PER_ELEM);
        for (int i : cell.node) bounds[i].lump += lump;
    }
    long double last = 0.;
    double mass_norm_sq = 0.;
    for (int i=0; i<count; ++i) mass_norm_sq += bounds[i].mass_slope*bounds[i].mass_slope/bounds[i].lump;
    const auto project = [&](double x, double &r, double &derivative) {
        r = -balance.mass_excess;
        derivative = 0.;
        for (int i=0; i<count; ++i) {
            const auto &v = bounds[i];
            const double d = v.step+x*v.mass_slope/v.lump;
            trial[i] = std::clamp(d,v.lower,v.upper);
            r += v.mass_slope*trial[i];
            if (trial[i] == d) derivative += v.mass_slope*v.mass_slope/v.lump;
        }
        return true;
    };
    double previous = std::numeric_limits<double>::infinity();
    for (int pass=0; mass_norm_sq > 0.; ++pass) {
        for (int i=0; i<count; ++i) bounds[i].step = 0.;
        long double value = -balance.heat_deficit;
        double error = 0.;
        for (const auto &cell : cells) {
            double s = 0.;
            for (int i : cell.node) s += trial[i];
            const double delta = s*(cell.linear_heat_coeff-cell.quadratic_heat_coeff*s);
            value += delta;
            const double r = (cell.heat_deficit-delta)/cell.reference_heat_capacity;
            const double w = weighted ? cell.reference_heat_capacity : 1.;
            const double g = (cell.linear_heat_coeff-2.*cell.quadratic_heat_coeff*s)/cell.reference_heat_capacity*r*w;
            error += w*r*r;
            for (int i : cell.node) bounds[i].step += g;
        }
        if (pass) {
            const bool improved = visit(trial,prev,value,last,pass == 1);
            // The second projected point permits a crossing between successive steps.
            if (weighted && pass > 1 && !improved) break;
        }
        last = value;
        if (!(error < previous) || pass == std::numeric_limits<double>::digits) break;
        previous = error;
        for (int i=0; i<count; ++i) bounds[i].step = trial[i]+bounds[i].step/bounds[i].lump;
        prev.swap(trial);
        double shift = 0.;
        if (!solve_clipped_moment(shift,balance.mass_tolerance,mass_norm_sq,project)) break;
    }
}

bool limit_temperature_by_mass(std::vector<ThermalBound> &bounds, long double mass_excess,
                               long double mass_tolerance)
{
    const int count = bounds.size()-1; // last entry stands for fixed nodes
    long double up = mass_excess+mass_tolerance, down = mass_tolerance-mass_excess;
    for (const auto &v : bounds) {
        up -= v.mass_slope*(v.mass_slope < 0. ? v.upper : v.lower);
        down += v.mass_slope*(v.mass_slope < 0. ? v.lower : v.upper);
    }
    if (up < 0. || down < 0.) return false;
    for (int i=0; i<count; ++i) {
        auto &v = bounds[i];
        v.mass_limited_lower = v.lower;
        v.mass_limited_upper = v.upper;
        if (v.mass_slope != 0.) {
            const double rate = std::abs(v.mass_slope);
            const double decrease = double((v.mass_slope > 0. ? down : up)/rate);
            const double increase = double((v.mass_slope > 0. ? up : down)/rate);
            v.mass_limited_lower = std::max(v.mass_limited_lower,v.upper-decrease);
            v.mass_limited_upper = std::min(v.mass_limited_upper,v.lower+increase);
        }
        if (v.mass_limited_lower > v.mass_limited_upper) return false;
        v.heat_slope = 0.;
    }
    return true;
}

// A tangent and a secant bound the quadratic on each cell's interval.
// Split the nodal interval with the largest uncertainty in heat.
int bound_cell_heat_change(std::vector<ThermalBound> &bounds, const std::vector<HeatChange> &cells,
                           long double &lower, long double &upper)
{
    int split = -1;
    double largest = 0.;
    for (const auto &cell : cells) {
        double lo = 0., hi = 0.;
        for (int i : cell.node) {
            lo += bounds[i].mass_limited_lower;
            hi += bounds[i].mass_limited_upper;
        }
        const double mid = .5*(lo+hi), radius = .5*(hi-lo);
        const double h = mid*(cell.linear_heat_coeff-cell.quadratic_heat_coeff*mid);
        lower += h-std::max(cell.quadratic_heat_coeff,0.)*radius*radius;
        upper += h-std::min(cell.quadratic_heat_coeff,0.)*radius*radius;
        for (int i : cell.node) {
            auto &v = bounds[i];
            v.heat_slope += cell.linear_heat_coeff-2.*cell.quadratic_heat_coeff*mid;
            const double gap = std::abs(cell.quadratic_heat_coeff)*radius*
                               (v.mass_limited_upper-v.mass_limited_lower);
            if (gap > largest) {
                largest = gap;
                split = i;
            }
        }
    }
    return split;
}

void fill_mass_interval(std::vector<ThermalBound> &bounds, int_vec &order, long double mass_excess,
                        long double mass_tolerance, long double &lower, long double &upper)
{
    // Fractional knapsack. Fill the mass interval from opposite
    // ends in order of heat change per unit mass.
    long double add = mass_excess-mass_tolerance, remove = -mass_excess-mass_tolerance;
    for (int i : order) {
        auto &v = bounds[i];
        v.cold = v.mass_slope < 0. ? v.mass_limited_upper : v.mass_limited_lower;
        v.hot = v.mass_slope < 0. ? v.mass_limited_lower : v.mass_limited_upper;
        add -= v.mass_slope*v.cold;
        remove += v.mass_slope*v.hot;
        v.heat_per_mass_loss = v.mass_slope == 0. ? 0. :
            static_cast<long double>(v.heat_slope)/v.mass_slope;
    }
    std::sort(order.begin(),order.end(),[&](int i, int j) {
        return bounds[i].heat_per_mass_loss < bounds[j].heat_per_mass_loss;
    });
    for (int i : order) {
        auto &v = bounds[i];
        if (v.mass_slope == 0.) {
            if (v.heat_slope < 0.) std::swap(v.cold,v.hot);
        } else {
            const double span = v.mass_slope*(v.hot-v.cold);
            const double a = std::clamp(
                double(add+(v.heat_per_mass_loss < 0. ? 2.*mass_tolerance : 0.)),0.,span);
            const double b = std::clamp(
                double(remove+(v.heat_per_mass_loss < 0. ? 2.*mass_tolerance : 0.)),0.,span);
            add -= a;
            remove -= b;
            v.cold = std::clamp(v.cold+a/v.mass_slope,v.mass_limited_lower,v.mass_limited_upper);
            v.hot = std::clamp(v.hot-b/v.mass_slope,v.mass_limited_lower,v.mass_limited_upper);
        }
        lower += v.heat_slope*(v.cold-.5*(v.mass_limited_lower+v.mass_limited_upper));
        upper += v.heat_slope*(v.hot-.5*(v.mass_limited_lower+v.mass_limited_upper));
    }
}

struct HeatBracket {
    double_vec cold, hot;
    long double minimum = std::numeric_limits<long double>::infinity(), maximum = -minimum;
};

void update_heat_bracket(const std::vector<ThermalBound> &bounds, const std::vector<HeatChange> &cells,
                         long double heat_deficit, const int_vec &order, HeatBracket &bracket)
{
    long double left = -heat_deficit, right = -heat_deficit;
    for (const auto &cell : cells) {
        double x = 0., y = 0.;
        for (int i : cell.node) {
            x += bounds[i].cold;
            y += bounds[i].hot;
        }
        left += x*(cell.linear_heat_coeff-cell.quadratic_heat_coeff*x);
        right += y*(cell.linear_heat_coeff-cell.quadratic_heat_coeff*y);
    }
    const auto keep = [&](long double value, bool first) {
        if (value < bracket.minimum) {
            bracket.minimum = value;
            for (int i : order) bracket.cold[i] = first ? bounds[i].cold : bounds[i].hot;
        }
        if (value > bracket.maximum) {
            bracket.maximum = value;
            for (int i : order) bracket.hot[i] = first ? bounds[i].cold : bounds[i].hot;
        }
    };
    keep(left,true);
    keep(right,false);
}

// Search the intersection of the mass slab with the temperature box.
// Subdivide only if the bounds still allow a missing side of the root.
HeatBracket find_heat_bracket(std::vector<ThermalBound> &bounds, const std::vector<HeatChange> &cells,
                              const HeatConstraints &balance)
{
    const int count = bounds.size()-1;
    int_vec order(count);
    std::iota(order.begin(),order.end(),0);
    HeatBracket bracket{double_vec(count+1),double_vec(count+1)};
    constexpr int digits = std::numeric_limits<double>::digits;
    int remaining = digits*digits; // cap work as in the nested scalar projections
    const auto search = [&](auto &&visit, int depth) -> bool {
        if (remaining <= 0) return false;
        --remaining;
        if (!limit_temperature_by_mass(bounds,balance.mass_excess,balance.mass_tolerance)) return false;
        long double lower = -balance.heat_deficit, upper = -balance.heat_deficit;
        const int split = bound_cell_heat_change(bounds,cells,lower,upper);
        fill_mass_interval(bounds,order,balance.mass_excess,balance.mass_tolerance,lower,upper);
        update_heat_bracket(bounds,cells,balance.heat_deficit,order,bracket);
        if (bracket.minimum <= 0. && bracket.maximum >= 0.) return true;
        const bool need_lower = bracket.minimum > 0.;
        if (split < 0 || depth == digits || (need_lower ? lower > 0. : upper < 0.)) return false;

        auto &v = bounds[split];
        const double mid = .5*(v.mass_limited_lower+v.mass_limited_upper);
        if (!(mid > v.lower && mid < v.upper)) return false;
        const bool lower_first = (need_lower ? v.cold : v.hot) < mid;
        double &first = lower_first ? v.upper : v.lower;
        double &second = lower_first ? v.lower : v.upper;
        const double old = first;
        first = mid;
        const bool hit = visit(visit,depth+1);
        first = old;
        if (hit) return true;
        const double other = second;
        second = mid;
        const bool found = visit(visit,depth+1);
        second = other;
        return found;
    };
    search(search,0);
    return bracket;
}

template <class Consider>
void bracket_heat_change(std::vector<ThermalBound> &bounds, const std::vector<HeatChange> &cells,
                         const HeatConstraints &balance,
                         const double_vec &best, const double_vec &anchor, Consider consider)
{
    // A finite box search may miss an interior crossing. Its mass-feasible
    // endpoints can still bracket a root with a projected interior point.
    const auto bracket = find_heat_bracket(bounds,cells,balance);
    if (!std::isfinite(bracket.minimum)) return;

    // H(x+t(y-x)) = (1-t) H(x) + t H(y) + t(1-t) curvature.
    // For opposite signs use the crossing in [0,1]. Otherwise try
    // the nearer root and check extrapolated temperatures explicitly.
    const auto root = [&](const double_vec &x, const double_vec &y, long double left, long double right) {
        if (left == 0.) return consider(x,y,0.);
        if (right == 0.) return consider(x,y,1.);
        long double curvature = 0.;
        for (const auto &cell : cells) {
            double diff = 0.;
            for (int i : cell.node) diff += y[i]-x[i];
            curvature += cell.quadratic_heat_coeff*diff*diff;
        }
        const long double b = right-left+curvature;
        const long double c = right+left+curvature;
        const long double disc = c*c-4.*left*right;
        if (disc < 0.) return false;
        const bool crossing = (left < 0.) != (right < 0.);
        const long double d = std::copysign(std::sqrt(disc),crossing ? right : b);
        if (b == 0. && d == 0.) return false;
        const double t = b*d >= 0. ? -2.*left/(b+d) : (b-d)/(2.*curvature);
        return std::isfinite(t) && consider(x,y,t);
    };
    if (bracket.minimum <= 0. && bracket.maximum >= 0.)
        root(bracket.cold,bracket.hot,bracket.minimum,bracket.maximum);
    const auto visit = [&](const double_vec &trial, const double_vec &prev, long double value,
                           long double last, bool first) {
        const bool accepted = value <= 0. ? root(trial,bracket.hot,value,bracket.maximum) :
                                             root(bracket.cold,trial,bracket.minimum,value);
        if (!first && root(trial,prev,value,last)) return true;
        return accepted;
    };
    // Fit cell errors in K first, then weight them by heat capacity from the
    // best admissible field. Both passes use the same physical acceptance test.
    const int count = bounds.size()-1;
    double_vec trial(count+1), prev(count+1);
    improve_cell_heat(bounds,cells,balance,false,trial,prev,visit);
    for (int i=0; i<count; ++i) trial[i] = best[i]-anchor[i];
    improve_cell_heat(bounds,cells,balance,true,trial,prev,visit);
}

constexpr double thermal_balance_tolerance = 32*std::numeric_limits<double>::epsilon();

enum class ThermalBalanceStage { newton, donor_secant, resume_newton, reduce_error, restore_heat };

bool corrects_mass_and_heat(ThermalBalanceStage step)
{
    return step != ThermalBalanceStage::reduce_error && step != ThermalBalanceStage::restore_heat;
}

struct PatchResidual {
    long double mass_excess, heat_deficit, weighted_squared_error = 0.;
    double max_temperature_error = 0., slope = 0., curvature = 0.;
    long double weighted_cubic_error = 0., weighted_quartic_error = 0.;
};

struct ThermalGradient {
    double weight, mass_slope;
    // The heat projection and the fallback error correction use this slot in separate passes.
    double direction, error_step, mobility;
};

struct TemperatureChange {
    double value;
    bool within_bounds;
};

struct TemperatureConstraint {
    double mass_slope, heat_slope, weight, lower, upper;

    TemperatureChange change(double mass_multiplier, double heat_multiplier) const
    {
        const double trial = (mass_multiplier*mass_slope + heat_multiplier*heat_slope)/weight;
        const double change = std::clamp(trial,lower,upper);
        return {change, change == trial};
    }
};

struct ThermalWorkspace {
    std::vector<ThermalGradient> gradient;
    std::vector<TemperatureConstraint> rows;
    double_vec saved_temperature, initial_temperature;
    int_vec local, clamped;
    std::vector<ThermalBound> bounds;
    std::vector<HeatChange> terms;
};

struct ThermalProjection {
    long double mass, heat_scale, mass_excess;
    double mass_norm_sq, mass_projection, projected_heat_norm_sq, projected_heat_deficit;
};

bool solve_clipped_mass(const std::vector<TemperatureConstraint> &rows, const ThermalProjection &projection,
                        double tolerance, double heat_multiplier, double &mass_multiplier)
{
    const auto mass_row = [&](double trial, double &residual, double &derivative) {
        residual = -projection.mass_excess;
        derivative = 0.;
        for (const auto &row : rows) {
            const auto [change,free] = row.change(trial,heat_multiplier);
            residual += row.mass_slope*change;
            if (free) derivative += row.mass_slope*row.mass_slope/row.weight;
        }
        return true;
    };
    return solve_clipped_moment(mass_multiplier,tolerance,projection.mass_norm_sq,mass_row);
}

// Subtracting any multiple of the mass constraint leaves the heat balance
// unchanged. The free nodes give a tight upper bound on the remaining heat.
bool heat_target_out_of_bounds(const std::vector<TemperatureConstraint> &rows, const ThermalProjection &projection,
                               double mass_factor, double residual)
{
    const double sign = residual < 0. ? 1. : -1.;
    long double margin = sign*(mass_factor*projection.mass_excess-projection.projected_heat_deficit);
    for (const auto &row : rows) {
        const double slope = sign*(row.heat_slope-mass_factor*row.mass_slope);
        margin += slope*(slope > 0. ? row.upper : row.lower);
    }
    const long double scale = projection.heat_scale + std::abs(projection.mass_projection+mass_factor)*projection.mass;
    return margin < -thermal_balance_tolerance*scale;
}

// For each trial heat multiplier solve the mass constraint first. The
// derivative at fixed mass is the Schur complement on the free nodes.
bool solve_bounded_heat(const std::vector<TemperatureConstraint> &rows, const ThermalProjection &projection,
                        ThermalBalanceStage step, double &mass_multiplier, double &heat_multiplier)
{
    constexpr double eps = thermal_balance_tolerance;
    // The total heat residual includes mass_projection times the mass residual.
    const double heat_tolerance = .25*eps*projection.heat_scale;
    const double mass_projection = std::abs(projection.mass_projection);
    const double mass_tolerance = mass_projection*projection.mass > projection.heat_scale ?
                                  heat_tolerance/mass_projection : .25*eps*projection.mass;
    const double initial_mass_multiplier = mass_multiplier;
    double best_mass_multiplier = 0., best_heat_multiplier = 0.;
    double best_residual = std::numeric_limits<double>::infinity();
    const auto heat_row = [&](double trial, double &residual, double &derivative) {
        mass_multiplier = initial_mass_multiplier;
        if (!solve_clipped_mass(rows,projection,mass_tolerance,trial,mass_multiplier)) return false;
        double free_mass_norm_sq = 0., free_mass_heat_dot = 0., free_heat_norm_sq = 0.;
        residual = -projection.projected_heat_deficit;
        for (const auto &row : rows) {
            const auto [change,free] = row.change(mass_multiplier,trial);
            residual += row.heat_slope*change;
            if (free) {
                free_mass_norm_sq += row.mass_slope*row.mass_slope/row.weight;
                free_mass_heat_dot += row.mass_slope*row.heat_slope/row.weight;
                free_heat_norm_sq += row.heat_slope*row.heat_slope/row.weight;
            }
        }
        if (std::abs(residual) < best_residual) {
            best_mass_multiplier = mass_multiplier;
            best_heat_multiplier = trial;
            best_residual = std::abs(residual);
        }
        derivative = free_mass_norm_sq > 0. ?
            free_heat_norm_sq - free_mass_heat_dot*free_mass_heat_dot/free_mass_norm_sq : free_heat_norm_sq;
        if (step == ThermalBalanceStage::newton && derivative <= eps*free_heat_norm_sq &&
            residual*trial < 0. && std::abs(residual) > heat_tolerance) {
            const double mass_factor = free_mass_norm_sq > 0. ?
                free_mass_heat_dot/free_mass_norm_sq : -mass_multiplier/trial;
            return !heat_target_out_of_bounds(rows,projection,mass_factor,residual);
        }
        return true;
    };
    if (solve_clipped_moment(heat_multiplier,heat_tolerance,projection.projected_heat_norm_sq,heat_row))
        return true;

    // After a secant prediction, the best trial can still improve the
    // nonlinear residual. Only the full balance check can accept it.
    if (step == ThermalBalanceStage::newton || !std::isfinite(best_residual) ||
        (std::abs(projection.mass_excess) <= eps*projection.mass &&
         best_residual >= std::abs(projection.projected_heat_deficit))) return false;
    mass_multiplier = best_mass_multiplier;
    heat_multiplier = best_heat_multiplier;
    return true;
}

struct DryPatch {
    const Variables &var;
    const int_vec &nodes, &cells, &free_node_index, &index;
    const double_vec &lower, &upper, &cell_mass_target;
    const std::vector<DryCell> &laws;
    const std::vector<long double> &target;
    long double mass = 0., heat = 0., scale = 0.;
    double limit = 0., capacity = 0., min_change = 0., max_change = 0.;

    double mean_temperature_offset(int e) const {
        const auto conn = (*var.connectivity)[e];
        double sum = 0.;
        for (int j=0; j<NODES_PER_ELEM; ++j) sum += (*var.temperature)[conn[j]];
        return sum / NODES_PER_ELEM - sensible_heat_reference;
    }
};

// Remove the mass component of the heat gradient in the lumped capacity norm.
bool project_heat_gradient(const DryPatch &patch, const PatchResidual &state,
                           std::vector<ThermalGradient> &gradient, ThermalProjection &projection)
{
    double mass_norm_sq = 0., mass_heat_dot = 0., heat_norm_sq = 0.;
    for (int n : patch.nodes) {
        const auto &node = gradient[patch.free_node_index[n]];
        const double inverse_weight = 1./node.weight;
        mass_norm_sq += node.mass_slope*node.mass_slope*inverse_weight;
        mass_heat_dot += node.mass_slope*node.direction*inverse_weight;
        heat_norm_sq += node.direction*node.direction*inverse_weight;
    }
    if (!(mass_norm_sq > 0.)) return false;
    const double mass_projection = mass_heat_dot/mass_norm_sq;
    double projected_heat_norm_sq = 0.;
    for (int n : patch.nodes) {
        auto &node = gradient[patch.free_node_index[n]];
        node.direction -= mass_projection*node.mass_slope;
        projected_heat_norm_sq += node.direction*node.direction/node.weight;
    }
    if (!(projected_heat_norm_sq > thermal_balance_tolerance*heat_norm_sq)) return false;
    const double heat_deficit = state.heat_deficit - mass_projection*state.mass_excess;
    projection = {patch.mass,patch.scale,state.mass_excess,mass_norm_sq,
                  mass_projection,projected_heat_norm_sq,heat_deficit};
    return true;
}

TemperatureConstraint temperature_constraint(const DryPatch &patch, const ThermalWorkspace &work, size_t i)
{
    const int n = patch.nodes[i];
    const auto &node = work.gradient[patch.free_node_index[n]];
    const double temperature = (*patch.var.temperature)[n];
    const double initial = work.saved_temperature[i];
    return {node.mass_slope,node.direction,node.weight,
            std::max(patch.lower[n],initial-patch.limit)-temperature,
            std::min(patch.upper[n],initial+patch.limit)-temperature};
}

// Keep the field untouched on failure so the next attempt can use the
// donor secant or switch to reducing the local error at fixed mass.
ThermalBalanceStage project_thermal_step(const DryPatch &patch, const PatchResidual &state,
                                 ThermalBalanceStage step, ThermalWorkspace &work)
{
    ThermalProjection projection{};
    if (!project_heat_gradient(patch,state,work.gradient,projection)) return ThermalBalanceStage::reduce_error;
    double mass_multiplier = state.mass_excess/projection.mass_norm_sq;
    double heat_multiplier = projection.projected_heat_deficit/projection.projected_heat_norm_sq;

    // Store the rows only if a bound requires repeated projections.
    const auto &nodes = patch.nodes;
    bool bounded = false;
    for (size_t i=0; i<nodes.size(); ++i) {
        const auto row = temperature_constraint(patch,work,i);
        if (!row.change(mass_multiplier,heat_multiplier).within_bounds) {
            bounded = true;
            break;
        }
    }
    if (bounded) {
        work.rows.resize(nodes.size());
        for (size_t i=0; i<nodes.size(); ++i) work.rows[i] = temperature_constraint(patch,work,i);
        if (!solve_bounded_heat(work.rows,projection,step,mass_multiplier,heat_multiplier))
            return step == ThermalBalanceStage::newton ? ThermalBalanceStage::donor_secant : ThermalBalanceStage::reduce_error;
    }
    if (!std::isfinite(mass_multiplier) || !std::isfinite(heat_multiplier)) return ThermalBalanceStage::reduce_error;
    auto &temperature = *patch.var.temperature;
    for (size_t i=0; i<nodes.size(); ++i) {
        const int n = nodes[i];
        const auto &node = work.gradient[patch.free_node_index[n]];
        temperature[n] += bounded ? work.rows[i].change(mass_multiplier,heat_multiplier).value :
            (mass_multiplier*node.mass_slope+heat_multiplier*node.direction)/node.weight;
    }
    return step == ThermalBalanceStage::newton ? step : ThermalBalanceStage::resume_newton;
}

// Test both balances and both error norms using the rounded nodal field.
bool accept_thermal_field(const DryPatch &patch, PatchResidual &best)
{
    constexpr double eps = thermal_balance_tolerance;
    double max_temperature_error = 0.;
    long double mass_excess = -patch.mass, heat_deficit = patch.heat, weighted_squared_error = 0.;
    for (int e : patch.cells) {
        const auto &cell = patch.laws[patch.index[e]];
        const double offset = patch.mean_temperature_offset(e);
        const double mass = cell.mass-cell.mass_slope*offset;
        const double capacity = cell.capacity-cell.capacity_slope*offset;
        if (!(mass > 0. && capacity > 0.)) return false;
        mass_excess += mass;
        heat_deficit -= capacity*offset;
        const long double heat_error = patch.target[e]-capacity*offset;
        weighted_squared_error += heat_error*heat_error/cell.capacity;
        max_temperature_error = std::max(max_temperature_error,double(std::abs(heat_error)/cell.capacity));
    }
    if (!(std::abs(mass_excess) <= eps*patch.mass && std::abs(heat_deficit) <= eps*patch.scale)) return false;
    if (std::abs(best.mass_excess) <= eps*patch.mass &&
        (max_temperature_error > best.max_temperature_error || weighted_squared_error > best.weighted_squared_error)) return false;
    best.mass_excess = mass_excess;
    best.heat_deficit = heat_deficit;
    best.max_temperature_error = max_temperature_error;
    best.weighted_squared_error = weighted_squared_error;
    return true;
}

void fit_thermal_patch(const DryPatch &patch, ThermalWorkspace &work, PatchResidual &best)
{
    const auto &anchor = work.initial_temperature;
    const auto &gradient = work.gradient;
    auto &original = work.saved_temperature;
    auto &local = work.local;
    auto &bounds = work.bounds;
    auto &terms = work.terms;
    const auto &nodes = patch.nodes;
    const auto &cells = patch.cells;
    const auto &free_node_index = patch.free_node_index;
    const long double mass = patch.mass;
    const double limit = patch.limit;
    auto &t = *patch.var.temperature;
    constexpr double eps = thermal_balance_tolerance;
    const int size = nodes.size();
    bounds.resize(size+1);
    bounds.back() = {};
    if (local.empty()) local.resize(gradient.size());
    for (int i=0; i<size; ++i) {
        const int n = nodes[i];
        local[free_node_index[n]] = i;
        t[n] = anchor[i];
        bounds[i].lower = std::max(patch.lower[n]-anchor[i],-limit);
        bounds[i].upper = std::min(patch.upper[n]-anchor[i],limit);
        bounds[i].mass_slope = gradient[free_node_index[n]].mass_slope;
    }
    terms.resize(cells.size());
    long double mass_excess = 0., heat_deficit = 0.;
    for (size_t k=0; k<cells.size(); ++k) {
        const int e = cells[k];
        const auto &cell = patch.laws[patch.index[e]];
        const double u = patch.mean_temperature_offset(e);
        mass_excess += (static_cast<long double>(cell.mass)-patch.cell_mass_target[e])-cell.mass_slope*u;
        auto &term = terms[k];
        term.heat_deficit = patch.target[e]-(cell.capacity-cell.capacity_slope*u)*u;
        term.reference_heat_capacity = cell.capacity;
        heat_deficit += term.heat_deficit;
        term.linear_heat_coeff = (cell.capacity-2.*cell.capacity_slope*u)/NODES_PER_ELEM;
        term.quadratic_heat_coeff = cell.capacity_slope/(NODES_PER_ELEM*NODES_PER_ELEM);
        const auto conn = (*patch.var.connectivity)[e];
        for (int j=0; j<NODES_PER_ELEM; ++j) {
            const int i = free_node_index[conn[j]];
            term.node[j] = i < 0 ? size : local[i];
        }
    }
    const auto consider = [&](const double_vec &x, const double_vec &y, double fraction) {
        for (int i=0; i<size; ++i) {
            const int n = nodes[i];
            const double change = x[i]+fraction*(y[i]-x[i]);
            if ((fraction < 0. || fraction > 1.) &&
                (change < bounds[i].lower || change > bounds[i].upper)) return false;
            t[n] = std::clamp(anchor[i]+change,std::max(patch.lower[n],anchor[i]-limit),
                              std::min(patch.upper[n],anchor[i]+limit));
        }
        if (!accept_thermal_field(patch,best)) return false;
        for (int i=0; i<size; ++i) original[i] = t[nodes[i]];
        return true;
    };
    const HeatConstraints balance{mass_excess,.125*eps*mass,heat_deficit};
    bracket_heat_change(bounds,terms,balance,original,anchor,consider);
}

// In the lumped capacity norm, remove the mass direction from the heat
// and error gradients, then the remaining heat direction from the error.
// A node close to a bound has less room to move than the RMS error in K.
bool compute_thermal_tangent(const DryPatch &patch, const double_vec &anchor,
                             std::vector<ThermalGradient> &gradient, double rms, double &projected_heat_norm_sq)
{
    const auto &temperature = *patch.var.temperature;
    double mass_norm_sq = 0., mass_heat_dot = 0., mass_error_dot = 0.;
    for (size_t i=0; i<patch.nodes.size(); ++i) {
        const int n = patch.nodes[i];
        auto &node = gradient[patch.free_node_index[n]];
        const double temperature_margin = std::min({patch.upper[n]-temperature[n], temperature[n]-patch.lower[n],
                                      patch.limit-std::abs(temperature[n]-anchor[i])});
        node.mobility = std::clamp(temperature_margin/rms,0.,1.)/node.weight;
        const double weighted_mass_slope = node.mobility*node.mass_slope;
        mass_norm_sq += weighted_mass_slope*node.mass_slope;
        mass_heat_dot += weighted_mass_slope*node.direction;
        mass_error_dot += weighted_mass_slope*node.error_step;
    }
    if (!(mass_norm_sq > 0.)) return false;
    const double heat_projection = mass_heat_dot/mass_norm_sq, error_projection = mass_error_dot/mass_norm_sq;
    double heat_error_dot = 0.;
    projected_heat_norm_sq = 0.;
    for (int n : patch.nodes) {
        auto &node = gradient[patch.free_node_index[n]];
        const double projected_heat = node.direction-heat_projection*node.mass_slope;
        node.direction = projected_heat*node.mobility;
        node.error_step = (node.error_step-error_projection*node.mass_slope)*node.mobility;
        projected_heat_norm_sq += projected_heat*node.direction;
        heat_error_dot += projected_heat*node.error_step;
    }
    if (!(projected_heat_norm_sq > thermal_balance_tolerance*heat_projection*mass_heat_dot)) return false;
    const double projection = heat_error_dot/projected_heat_norm_sq;
    for (int n : patch.nodes) {
        auto &node = gradient[patch.free_node_index[n]];
        node.error_step -= projection*node.direction;
    }
    return true;
}

// A tangent displacement d preserves mass exactly. Its heat defect is
// quadratic. Restore it along the mass-neutral heat direction h in one step.
// The caller keeps the saved state if the trial violates a bound or budget.
void improve_thermal_fit(const DryPatch &patch, ThermalWorkspace &work, PatchResidual &best)
{
    const auto &anchor = work.initial_temperature;
    auto &gradient = work.gradient;
    auto &saved = work.saved_temperature;
    const double rms = std::sqrt(best.weighted_squared_error/patch.capacity);
    double projected_heat_norm_sq;
    if (!(rms > 0.) || !compute_thermal_tangent(patch,anchor,gradient,rms,projected_heat_norm_sq)) return;
    double error_curvature = 0., cross_curvature = 0., heat_curvature = 0.;
    double fit_curvature = 0., previous_shift = 0.;
    for (int e : patch.cells) {
        const auto conn = (*patch.var.connectivity)[e];
        double error_sum = 0., heat_sum = 0.;
        for (int j=0; j<NODES_PER_ELEM; ++j) {
            const int i = patch.free_node_index[conn[j]];
            if (i < 0) continue;
            error_sum += gradient[i].error_step;
            heat_sum += gradient[i].direction;
        }
        const auto &cell = patch.laws[patch.index[e]];
        const double slope_weight = cell.capacity_slope/(NODES_PER_ELEM*NODES_PER_ELEM);
        fit_curvature += cell.capacity*error_sum*error_sum/(NODES_PER_ELEM*NODES_PER_ELEM);
        error_curvature += slope_weight*error_sum*error_sum;
        cross_curvature += slope_weight*error_sum*heat_sum;
        heat_curvature += slope_weight*heat_sum*heat_sum;
    }
    // Estimate the step length with the reference capacity.
    // The curvature uses cell means of the projected direction d:
    // a = sum(d_i^2 / mobility_i) / sum(C_e * mean_e(d)^2).
    double slope = 0., max_step = std::numeric_limits<double>::infinity();
    auto &temperature = *patch.var.temperature;
    for (size_t i=0; i<patch.nodes.size(); ++i) {
        const int n = patch.nodes[i];
        const auto &node = gradient[patch.free_node_index[n]];
        if (node.error_step == 0. || !(node.mobility > 0.)) continue;
        slope += node.error_step*node.error_step/node.mobility;
        const double stop = node.error_step > 0. ? std::min(patch.upper[n],anchor[i]+patch.limit)
                                                : std::max(patch.lower[n],anchor[i]-patch.limit);
        max_step = std::min(max_step,(stop-temperature[n])/node.error_step);
    }
    // Solve H(T + a*d + s*h) = H(T) for the smaller shift s.
    // The second trial starts from the accepted unit step.
    const auto advance = [&](double step, double previous_step) {
        const double linear_slope = projected_heat_norm_sq-2.*step*cross_curvature;
        const double discriminant = linear_slope*linear_slope-4.*heat_curvature*error_curvature*step*step;
        if (!(linear_slope > 0. && discriminant >= 0.)) return false;
        const double heat_shift = 2.*error_curvature*step*step/(linear_slope+std::sqrt(discriminant));
        for (size_t i=0; i<patch.nodes.size(); ++i) {
            const int n = patch.nodes[i];
            const auto &node = gradient[patch.free_node_index[n]];
            temperature[n] += (step-previous_step)*node.error_step+(heat_shift-previous_shift)*node.direction;
            if (!(temperature[n] >= patch.lower[n] && temperature[n] <= patch.upper[n] &&
                  std::abs(temperature[n]-anchor[i]) <= patch.limit)) return false;
        }
        previous_shift = heat_shift;
        if (!accept_thermal_field(patch,best)) return false;
        for (size_t i=0; i<patch.nodes.size(); ++i) saved[i] = temperature[patch.nodes[i]];
        return true;
    };
    if (advance(1.,0.) && fit_curvature > 0.) {
        const double step = std::min(max_step,slope/fit_curvature);
        if (step > 1. && std::isfinite(step)) advance(step,1.);
    }
}

constexpr int max_patch_balance_passes = 12;

// For H(u) = C*u - b*u^2 the secant to the donor mean v has slope
// C - b*(u+v). Use the increasing branch, or the local tangent if no root exists.
double donor_heat_slope(const DryCell &cell, long double target, double offset, double tangent)
{
    const double discriminant = cell.capacity*cell.capacity - 4.*cell.capacity_slope*target;
    if (!(discriminant >= 0.)) return tangent;
    const double donor_offset = 2.*target/(cell.capacity+std::sqrt(discriminant));
    return cell.capacity-cell.capacity_slope*(offset+donor_offset);
}

PatchResidual evaluate_thermal_patch(DryPatch &patch, ThermalBalanceStage step, bool first, ThermalWorkspace &work)
{
    auto &gradient = work.gradient;
    for (int n : patch.nodes) {
        auto &node = gradient[patch.free_node_index[n]];
        node.direction = node.error_step = 0.;
    }
    PatchResidual result{-patch.mass,patch.heat};
    for (int e : patch.cells) {
        const auto &cell = patch.laws[patch.index[e]];
        const double offset = patch.mean_temperature_offset(e);
        const double reference_capacity = cell.capacity;
        const double capacity = reference_capacity-cell.capacity_slope*offset;
        const double derivative = capacity-cell.capacity_slope*offset;
        if (!(capacity > 0. && cell.mass > cell.mass_slope*offset)) {
            result.weighted_squared_error = std::numeric_limits<long double>::infinity();
            break;
        }
        const long double residual = patch.target[e]-capacity*offset;
        result.mass_excess += cell.mass-cell.mass_slope*offset;
        result.heat_deficit -= capacity*offset;
        if (first) {
            patch.scale += capacity*std::max(std::fabs(offset),sensible_heat_reference);
            patch.limit = std::max(patch.limit,double(std::fabs(residual)/capacity));
        }
        double direction = derivative;
        if (step == ThermalBalanceStage::donor_secant)
            direction = donor_heat_slope(cell,patch.target[e],offset,derivative);
        const double error = std::abs(residual/reference_capacity);
        const long double square = residual*residual/reference_capacity;
        result.weighted_squared_error += square;
        result.max_temperature_error = std::max(result.max_temperature_error,error);
        const double descent = derivative*(residual/reference_capacity)/NODES_PER_ELEM;
        if (!corrects_mass_and_heat(step)) {
            // The cubic loss gives extra weight to large cell errors.
            direction = derivative*(residual/reference_capacity)*error;
            result.weighted_cubic_error += square*error;
            result.weighted_quartic_error += square*error*error;
        }
        const auto conn = (*patch.var.connectivity)[e];
        int adjustable_nodes = 0;
        for (int j=0; j<NODES_PER_ELEM; ++j) {
            const int i = patch.free_node_index[conn[j]];
            if (i >= 0) {
                auto &node = gradient[i];
                if (first) {
                    node.weight += reference_capacity/NODES_PER_ELEM;
                    node.mass_slope += cell.mass_slope/NODES_PER_ELEM;
                }
                node.direction += direction/NODES_PER_ELEM;
                node.error_step += descent;
                if (step == ThermalBalanceStage::restore_heat && !work.clamped[i]) ++adjustable_nodes;
            }
        }
        if (adjustable_nodes) {
            const double free_fraction = double(adjustable_nodes)/NODES_PER_ELEM;
            result.slope += derivative*free_fraction;
            result.curvature += cell.capacity_slope*free_fraction*free_fraction;
        }
    }
    return result;
}

std::pair<double,double> patch_temperature_bounds(const DryPatch &patch, const HeatTargets &heat,
                                                   const ThermalWorkspace &work, size_t i)
{
    const int n = patch.nodes[i];
    const double initial = work.initial_temperature[i];
    return {std::max({patch.lower[n],heat.base[n]+patch.min_change,initial-patch.limit}),
            std::min({patch.upper[n],heat.base[n]+patch.max_change,initial+patch.limit})};
}

// Fit the cubic loss gradient to the cell errors, then remove the net
// mass change of the clipped trial. Keep the last improving multiplier.
double mass_neutral_correction(const DryPatch &patch, const HeatTargets &heat,
                               ThermalWorkspace &work, const PatchResidual &state)
{
    const auto &temperature = *patch.var.temperature;
    const double error_scale = state.weighted_cubic_error/state.weighted_quartic_error;
    double multiplier = 0., previous_multiplier = 0.;
    double previous_error = std::numeric_limits<double>::infinity();
    for (int pass=0; pass<max_patch_balance_passes; ++pass) {
        double mass_change = 0., free_mass_norm_sq = 0.;
        for (size_t i=0; i<patch.nodes.size(); ++i) {
            const int n = patch.nodes[i];
            auto &node = work.gradient[patch.free_node_index[n]];
            double &correction = node.direction;
            if (!pass) correction *= error_scale/node.weight;
            const double trial = temperature[n]+multiplier*(node.mass_slope/node.weight)+correction;
            const auto [lower,upper] = patch_temperature_bounds(patch,heat,work,i);
            mass_change += node.mass_slope*(std::clamp(trial,lower,upper)-temperature[n]);
            if (trial > lower && trial < upper) free_mass_norm_sq += node.mass_slope*node.mass_slope/node.weight;
        }
        if (std::fabs(mass_change) >= previous_error) return previous_multiplier;
        if (std::fabs(mass_change) <= thermal_balance_tolerance*patch.mass || !(free_mass_norm_sq > 0.)) break;
        previous_multiplier = multiplier;
        previous_error = std::fabs(mass_change);
        multiplier -= mass_change/free_mass_norm_sq;
    }
    return multiplier;
}

// Alternate a mass-neutral reduction of the cell error with a uniform
// heat correction on the remaining unconstrained nodes.
bool reduce_thermal_residual(const DryPatch &patch, const HeatTargets &heat, ThermalWorkspace &work,
                             const PatchResidual &state, ThermalBalanceStage step, int pass)
{
    const bool restore_heat = step == ThermalBalanceStage::restore_heat;
    double shift;
    if (restore_heat) {
        // Use the smaller root of slope*s - curvature*s^2 = heat_deficit.
        const double discriminant = state.slope*state.slope - 4.*state.curvature*state.heat_deficit;
        if (!(state.slope > 0. && discriminant >= 0.)) return false;
        shift = 2.*state.heat_deficit/(state.slope+std::sqrt(discriminant));
    } else {
        if (pass+2 >= max_patch_balance_passes || !(state.weighted_quartic_error > 0.)) return false;
        shift = mass_neutral_correction(patch,heat,work,state);
    }
    const double error_weight = restore_heat ? 0. : 1.;
    auto &temperature = *patch.var.temperature;
    for (size_t i=0; i<patch.nodes.size(); ++i) {
        const int n = patch.nodes[i];
        const int free_index = patch.free_node_index[n];
        if (restore_heat && work.clamped[free_index]) continue;
        const auto &node = work.gradient[free_index];
        const double delta = restore_heat ? shift : shift*(node.mass_slope/node.weight);
        const double trial = temperature[n]+delta+error_weight*node.direction;
        if (!std::isfinite(trial)) return false;
        const auto [lower,upper] = patch_temperature_bounds(patch,heat,work,i);
        temperature[n] = std::clamp(trial,lower,upper);
        work.clamped[free_index] = trial != temperature[n];
    }
    return true;
}

void save_patch_temperature(const DryPatch &patch, double_vec &saved)
{
    saved.clear();
    for (int n : patch.nodes) saved.push_back((*patch.var.temperature)[n]);
}

void restore_patch_temperature(const DryPatch &patch, const double_vec &saved)
{
    for (size_t i=0; i<patch.nodes.size(); ++i)
        (*patch.var.temperature)[patch.nodes[i]] = saved[i];
}

void prepare_patch_temperature(DryPatch &patch, const double_vec &base, ThermalWorkspace &work)
{
    const auto &temperature = *patch.var.temperature;
    for (int n : patch.nodes) {
        patch.min_change = std::min(patch.min_change,temperature[n]-base[n]);
        patch.max_change = std::max(patch.max_change,temperature[n]-base[n]);
    }
    patch.limit = std::max(-patch.min_change,patch.max_change);
    save_patch_temperature(patch,work.saved_temperature);
}

void accept_balanced_patch(const DryPatch &patch, ThermalWorkspace &work, PatchResidual &best,
                           bool improve_fit)
{
    if (improve_fit) work.initial_temperature.swap(work.saved_temperature);
    save_patch_temperature(patch,work.saved_temperature);
    if (improve_fit) improve_thermal_fit(patch,work,best);
}

// A failed linearization must not become the starting field for a retry.
ThermalBalanceStage try_mass_heat_correction(const DryPatch &patch, ThermalWorkspace &work,
                                    const PatchResidual &state, ThermalBalanceStage step)
{
    const auto next = project_thermal_step(patch,state,step,work);
    if (next == ThermalBalanceStage::donor_secant || next == ThermalBalanceStage::reduce_error)
        restore_patch_temperature(patch,work.saved_temperature);
    if (next == ThermalBalanceStage::reduce_error) work.initial_temperature = work.saved_temperature;
    return next;
}

bool thermal_trial_fails_to_improve(const PatchResidual &trial, const PatchResidual &best)
{
    return std::fabs(trial.mass_excess) >= std::fabs(best.mass_excess) ||
           trial.weighted_squared_error >= best.weighted_squared_error ||
           trial.max_temperature_error > best.max_temperature_error;
}

void balance_thermal_patch(DryPatch &patch, const HeatTargets &heat, ThermalWorkspace &work)
{
    constexpr double eps = thermal_balance_tolerance;
    prepare_patch_temperature(patch,heat.base,work);
    PatchResidual best{};
    ThermalBalanceStage step = ThermalBalanceStage::newton;
    for (int pass=0; pass<max_patch_balance_passes; ++pass) {
        const auto state = evaluate_thermal_patch(patch,step,!pass,work);
        if (!std::isfinite(state.weighted_squared_error)) break;
        if (!pass) best = state;
        const bool heat_balanced = std::fabs(state.heat_deficit) <= eps*patch.scale;
        if (corrects_mass_and_heat(step)) {
            if (heat_balanced && std::fabs(state.mass_excess) <= eps*patch.mass) {
                best = state;
                const bool refine = pass && step != ThermalBalanceStage::donor_secant;
                accept_balanced_patch(patch,work,best,refine);
                break;
            }
            step = try_mass_heat_correction(patch,work,state,step);
            continue;
        }

        if (step == ThermalBalanceStage::restore_heat && heat_balanced) {
            if (thermal_trial_fails_to_improve(state,best)) break;
            best = state;
            save_patch_temperature(patch,work.saved_temperature);
            step = ThermalBalanceStage::reduce_error;
        }
        if (!reduce_thermal_residual(patch,heat,work,state,step,pass)) break;
        step = ThermalBalanceStage::restore_heat;
    }

    // Dependent linearized rows can still admit an exact quadratic solution.
    if (std::abs(best.mass_excess) > eps*patch.mass) {
        if (corrects_mass_and_heat(step)) work.initial_temperature = work.saved_temperature;
        fit_thermal_patch(patch,work,best);
    }
    restore_patch_temperature(patch,work.saved_temperature);
    if (std::fabs(best.heat_deficit) > eps*patch.scale)
        std::fprintf(stderr,"\nTemperature remap: heat residual %.8Lg %s on patch at node %d.\n",
                     best.heat_deficit,NDIMS == 2 ? "J/m" : "J",patch.nodes.front());
    if (std::fabs(best.mass_excess) > eps*patch.mass)
        std::fprintf(stderr,"\nTemperature remap: relative mass residual %.8Lg on patch at node %d.\n",
                     best.mass_excess/patch.mass,patch.nodes.front());
}

void balance_dry_mass_and_heat(const Variables &var, const HeatTargets &heat, const double_vec &cell_mass_target,
                               HeatDistribution &distribution)
{
    if (distribution.component.empty()) distribution.partition(var,heat.index);
    const auto free_node_index = std::move(distribution.free_node_index);
    const auto patches = std::move(distribution.patches);
    ThermalWorkspace work;
    // Each error reduction sets every free slot before heat restoration reads it.
    work.clamped = std::move(distribution.component);
    distribution = {};
    work.gradient.resize(heat.free_nodes.size());
    for (const auto &region : patches) {
        DryPatch patch{var,region.nodes,region.cells,free_node_index,heat.index,heat.lower,heat.upper,
                       cell_mass_target,heat.laws,heat.target};
        for (int e : region.cells) {
            patch.mass += cell_mass_target[e];
            patch.heat += heat.target[e];
            patch.capacity += heat.laws[heat.index[e]].capacity;
        }
        balance_thermal_patch(patch,heat,work);
    }
}

// The P1 vertices share the same element weight. In a direct offer,
// dividing the available heat by nodal capacity leaves the temperature
// room. Only this fraction stays fixed while the heat capacity changes.
bool prepare_heat_shares(HeatDistribution::Source &source, const HeatDistribution &work,
                         const HeatTargets &heat, int sign)
{
    if (source.share_sign == sign) return true;
    source.share_sign = 0;
    double sum = 0.;
    for (size_t j=0; j<source.count; ++j) {
        const int n = work.free_nodes[source.recipient_indices[j]].n;
        const double margin = sign > 0 ? heat.upper[n]-heat.base[n] : heat.base[n]-heat.lower[n];
        sum += margin;
        source.share[j] = margin;
    }
    if (!(sum > 0. && std::isfinite(sum))) return false;
    for (size_t j=0; j<source.count; ++j) source.share[j] /= sum;
    source.share_sign = sign;
    return true;
}

// Commit all offers together. A clipped node needs separate positive and
// negative offers so the rejected heat can return to its donors.
bool apply_direct_heat(const HeatDistribution &work, const HeatTargets &heat, double_vec &temperature)
{
    for (const auto &node : work.free_nodes) {
        const int n = node.n;
        if (!(node.net_heat >= node.capacity*(heat.lower[n]-heat.base[n]) &&
              node.net_heat <= node.capacity*(heat.upper[n]-heat.base[n]))) return false;
    }
    for (const auto &node : work.free_nodes) {
        const int n = node.n;
        temperature[n] = std::clamp(heat.base[n]+node.net_heat/node.capacity,heat.lower[n],heat.upper[n]);
    }
    return true;
}

constexpr int max_heat_distribution_passes = 50;

void distribute_bounded_heat(Variables &var, const HeatTargets &heat, HeatDistribution &work,
                             std::vector<long double> &defect, long double tolerance, bool restrict_heat_to_patch)
{
    long double remaining = distribute_heat_defects(var,heat,work,defect,false);
    if (restrict_heat_to_patch && remaining > tolerance && work.component.empty())
        work.partition(var,heat.index);
    for (int i = 0; i < max_heat_distribution_passes && remaining > tolerance; ++i) {
        const long double next = distribute_heat_defects(var,heat,work,defect,true);
        if (remaining - next <= tolerance) break;
        remaining = next;
    }
}

double lumped_heat_capacity(const Variables &var, const std::vector<DryCell> &laws, int e, size_t k)
{
    const auto &temperature = *var.temperature;
    if (laws.empty())
        return var.mat->vol_heat_capacity(e) * (*var.volume)[e] / NODES_PER_ELEM;
    const auto &cell = laws[k];
    const auto conn = (*var.connectivity)[e];
    double sum = 0.;
    for (int j=0; j<NODES_PER_ELEM; ++j) sum += temperature[conn[j]];
    const double u = sum/NODES_PER_ELEM - sensible_heat_reference;
    if (!(cell.mass > cell.mass_slope*u)) return 0.;
    return (cell.capacity-cell.capacity_slope*u) / NODES_PER_ELEM;
}

// Material properties depend on the current temperature. Evaluate them before
// scattering heat to shared vertices, keeping the accumulation in mesh order.
void update_lumped_capacities(const Variables &var, const HeatTargets &heat, double_vec &capacity)
{
    int invalid = 0;
    #pragma omp parallel for default(none) shared(var,heat,capacity) reduction(|:invalid) if(heat.cells.size() >= 256)
    for (size_t k=0; k<heat.cells.size(); ++k) {
        const double lump = lumped_heat_capacity(var,heat.laws,heat.cells[k],k);
        invalid |= !(lump > 0. && std::isfinite(lump));
        capacity[k] = lump;
    }
    if (invalid)
        die(EXIT_RUNTIME_NAN, heat.laws.empty() ?
            "Temperature remapping requires finite positive heat capacity." :
            "Invalid mass or heat capacity in a dry mixture.");
}

// Reuse shares only while the clamped reference temperatures remain fixed.
long double assemble_heat_defects(const Variables &var, const HeatTargets &heat, HeatDistribution &work,
                                  const double_vec &lumped_capacity, std::vector<long double> &defect,
                                  bool reuse_shares, bool &direct)
{
    for (auto &node : work.free_nodes) node.capacity = node.net_heat = 0.;
    long double tolerance = 0.;
    for (size_t k=0; k<heat.cells.size(); ++k) {
        const int e = heat.cells[k];
        const double lump = lumped_capacity[k];
        long double temperature_sum = 0., roundoff_scale = 0.;
        if (reuse_shares) {
            const auto &source = work.sources[k];
            temperature_sum = source.temperature_sum;
            roundoff_scale = source.roundoff_scale;
            for (size_t j=0; j<source.count; ++j)
                work.free_nodes[source.recipient_indices[j]].capacity += lump;
        } else {
            auto *source = work.sources.empty() ? nullptr : &work.sources[k];
            const auto conn = (*var.connectivity)[e];
            for (int j=0; j<NODES_PER_ELEM; ++j) {
                const int n = conn[j];
                const int i = work.free_node_index[n];
                if (i >= 0) {
                    work.free_nodes[i].capacity += lump;
                    if (source) source->recipient_indices[source->count++] = i;
                }
                temperature_sum += heat.base[n]-sensible_heat_reference;
                roundoff_scale += std::max(std::fabs(heat.base[n]),sensible_heat_reference);
            }
            if (source) {
                source->temperature_sum = temperature_sum;
                source->roundoff_scale = roundoff_scale;
            }
        }
        defect[k] = heat.target[e] - temperature_sum*lump;
        const long double roundoff = 8*std::numeric_limits<double>::epsilon()*lump*roundoff_scale;
        tolerance += roundoff;
        if (std::fabs(defect[k]) <= roundoff)
            defect[k] = 0.;
        else if (direct) {
            auto &source = work.sources[k];
            const int sign = defect[k] > 0. ? 1 : -1;
            direct = prepare_heat_shares(source,work,heat,sign);
            if (!direct) continue;
            const double amount = defect[k];
            for (size_t j=0; j<source.count; ++j)
                work.free_nodes[source.recipient_indices[j]].net_heat += amount*source.share[j];
        }
    }
    return tolerance;
}

bool temperatures_unchanged(const HeatDistribution &work, const double_vec &temperature)
{
    return std::all_of(work.free_nodes.begin(),work.free_nodes.end(),[&](const auto &node) {
        const double current = temperature[node.n];
        return std::fabs(current-node.previous_temperature) <=
               4*std::numeric_limits<double>::epsilon()*std::fabs(current);
    });
}

void redistribute_heat(Variables &var, const HeatTargets &heat, HeatDistribution &work,
                       double_vec &lumped_capacity, std::vector<long double> &defect,
                       bool expands, bool restrict_heat_to_patch)
{
    auto &temperature = *var.temperature;
    // Composition and pore volume stay fixed during redistribution. Only
    // thermal expansion can change the capacity before the final heat check.
    if (expands && restrict_heat_to_patch) work.sources.resize(heat.cells.size());
    for (int pass=0; pass<max_heat_distribution_passes; ++pass) {
        update_lumped_capacities(var,heat,lumped_capacity);
        bool direct = !work.sources.empty() && !heat.index.empty();
        const bool reuse_shares = pass && !work.sources.empty();
        const long double tolerance = assemble_heat_defects(var,heat,work,lumped_capacity,defect,
                                                           reuse_shares,direct);
        if (work.free_nodes.empty()) break;
        for (auto &node : work.free_nodes) {
            if (expands) node.previous_temperature = temperature[node.n];
            temperature[node.n] = heat.base[node.n];
        }
        direct = direct && apply_direct_heat(work,heat,temperature);
        if (!direct) distribute_bounded_heat(var,heat,work,defect,tolerance,restrict_heat_to_patch);
        if (!expands || pass+1 == max_heat_distribution_passes ||
            temperatures_unchanged(work,temperature)) {
            if (direct) std::fill(defect.begin(),defect.end(),0.);
            break;
        }
    }
}

void prepare_heat_distribution(const HeatTargets &heat, HeatDistribution &work)
{
    work.weight_sum.resize(heat.cells.size());
    work.free_node_index.resize(heat.fixed.size(),-1);
    work.free_nodes.resize(heat.free_nodes.size());
    for (size_t i=0; i<heat.free_nodes.size(); ++i) {
        const int n = heat.free_nodes[i];
        work.free_node_index[n] = i;
        work.free_nodes[i].n = n;
    }
}

// Cells with no free vertex cannot enter a mass-correction patch.
void check_heat_distribution(const Variables &var, const HeatTargets &targets,
                               const std::vector<TemperatureCell> &cell_heat, const double_vec &cell_mass_target,
                               const long double *unplaced_heat, const double_vec &lumped_capacity)
{
    const auto &temperature = *var.temperature;
    const auto &cells = targets.cells;
    const auto &laws = targets.laws;
    long double residual = 0., unplaced = 0., scale = 0.;
    int unclosed = 0;
    long double fixed_mass_error = 0.;
    for (size_t k=0; k<cells.size(); ++k) {
        const int e = cells[k];
        const double lump = lumped_capacity[k];
        const auto conn = (*var.connectivity)[e];
        long double heat = 0., magnitude = 0.;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double t = temperature[conn[j]];
            heat += t - sensible_heat_reference;
            magnitude += std::max(std::fabs(t),sensible_heat_reference);
        }
        const long double delta = targets.target[e] - heat*lump;
        residual += delta;
        scale += magnitude*lump;
        if (!cell_mass_target.empty() && cell_heat[e].changed) {
            bool locked = true;
            for (int j=0; j<NODES_PER_ELEM; ++j) locked = locked && targets.fixed[conn[j]];
            if (locked) {
                const auto &cell = laws[k];
                const long double dm = cell.mass-cell.mass_slope*heat/NODES_PER_ELEM-cell_mass_target[e];
                if (std::fabs(dm) > 64*std::numeric_limits<double>::epsilon()*cell_mass_target[e])
                    fixed_mass_error += std::fabs(dm);
            }
        }
        if (unplaced_heat && std::fabs(unplaced_heat[k]) > 8*std::numeric_limits<double>::epsilon()*lump*magnitude) {
            unplaced += std::fabs(unplaced_heat[k]);
            ++unclosed;
        }
    }
    if (!unplaced_heat) {
        if (std::fabs(residual) > thermal_balance_tolerance*scale)
            std::fprintf(stderr,"Temperature remap: heat residual (target minus actual) %.17Lg %s.\n",
                         residual,NDIMS == 2 ? "J/m" : "J");
    } else if (unclosed || std::fabs(residual) > 8*std::numeric_limits<double>::epsilon()*scale)
        std::fprintf(stderr,"Temperature remap: heat residual (target minus actual) %.17Lg %s; "
                     "unplaced absolute defect %.17Lg across %d cells.\n",
                     residual,NDIMS == 2 ? "J/m" : "J",unplaced,unclosed);
    if (fixed_mass_error > 0.)
        std::fprintf(stderr,"Temperature remap: absolute mass residual %.8Lg %s "
                            "in cells with fixed temperature at every node.\n",
                     fixed_mass_error,NDIMS == 2 ? "kg/m" : "kg");
}

} // anonymous namespace

void balance_remapped_heat(const Param &param, Variables &var, const HeatTargets &heat,
                           const std::vector<TemperatureCell> &cell_heat, const double_vec &cell_mass_target)
{
    HeatDistribution work;
    prepare_heat_distribution(heat,work);
    const bool expands = has_thermal_expansion(param.mat.alpha);
    double_vec lumped_capacity(heat.cells.size());
    std::vector<long double> defect(heat.cells.size());
    redistribute_heat(var,heat,work,lumped_capacity,defect,expands,!cell_mass_target.empty());
    const bool balance_mass = !heat.free_nodes.empty() && !cell_mass_target.empty();
    if (balance_mass) balance_dry_mass_and_heat(var,heat,cell_mass_target,work);
    if (expands) update_lumped_capacities(var,heat,lumped_capacity);
    check_heat_distribution(var,heat,cell_heat,cell_mass_target,balance_mass ? nullptr : defect.data(),
                            lumped_capacity);
}
