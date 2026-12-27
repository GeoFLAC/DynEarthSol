#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

#include "point_sources.hpp"
#include "hydraulics.hpp"
#include "mpi_simulation.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "utils.hpp"

namespace {

bool compute_point_shape_weights(const Variables &var, int e,
                                 const double q[NDIMS],
                                 double weights[NODES_PER_ELEM])
{
    if (!((*var.volume)[e] > 0 && std::isfinite((*var.volume)[e]))) return false;
#ifdef THREED
    const double tolerance = 5e-11;
#else
    const double tolerance = 1e-12;
#endif
    ConstArrayAccessor origin = (*var.coord)[(*var.connectivity)[e][0]];
    double gradient[NDIMS][NODES_PER_ELEM];
    get_shape_gradients(var, e, gradient);
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        weights[i] = (i == 0);
        for (int d = 0; d < NDIMS; ++d)
            weights[i] += gradient[d][i] * (q[d] - origin[d]);
    }

    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        if (!std::isfinite(weights[i]) || weights[i] < -tolerance || weights[i] > 1.0 + tolerance)
            return false;
    }

    double sum = 0.0;
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        weights[i] = std::min(1.0, std::max(0.0, weights[i]));
        sum += weights[i];
    }
    if (!(sum > 0.0)) return false;
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        weights[i] /= sum;

    return true;
}

double injection_rate_for_step(const Injection& injection, double origin,
                               double step_start, double step_end, int point_id, bool peak_rate)
{
    const double source_start = injection.start_time[point_id];
    const double source_end = injection.end_time[point_id];
    const double overlap =
        std::min(step_end, source_end - origin) - std::max(step_start, source_start - origin);
    if (!(overlap > 0.0)) return 0.0;

    const double rate = injection.rate[point_id];
    return peak_rate ? rate : rate * (overlap / (step_end - step_start));
}

bool source_totals_match(long double actual, long double expected,
                         long double absolute_rate_total,
                         std::size_t accumulation_terms)
{
    const long double scale =
        std::max(absolute_rate_total,
                 std::max(std::abs(actual), std::abs(expected)));
    if (scale == 0.0L) return actual == expected;

    const std::size_t terms = std::max<std::size_t>(1, accumulation_terms);
    const long double tolerance =
        32.0L * terms * std::numeric_limits<double>::epsilon() * scale;
    return std::abs(actual - expected) <= tolerance;
}

void point_position(const Injection &injection, int p, double q[NDIMS])
{
    q[0] = injection.points_x[p];
#ifdef THREED
    q[1] = injection.points_y[p];
#endif
    q[NDIMS - 1] = injection.points_z[p];
}

[[noreturn]] void point_source_error(ExitCode code, int point_id,
                                     const double q[NDIMS],
                                     const Variables& var, const char* reason)
{
    std::ostringstream message;
    message << "Source point " << point_id << " at (";
    for (int d = 0; d < NDIMS; ++d) {
        if (d != 0) message << ", ";
        message << q[d];
    }
    message << ") " << reason << " at step " << var.steps
            << " and time " << var.time << " s.";
    const std::string text = message.str();
    die(code, text.c_str());
}

// Current positions of the material points that owners hold.
void owner_positions(const Variables &var, const PointSourceOwners &owners, double_vec &positions)
{
    positions.resize(owners.element.size()*NDIMS);
    for (std::size_t p = 0; p < owners.element.size(); ++p)
        barycentric_point(var, owners.element[p], &owners.weight[p*NODES_PER_ELEM], &positions[p*NDIMS]);
}

} // namespace

void place_point_sources(const Injection &injection, const Variables &var,
                         PointSourceOwners &owners, const double_vec *positions, bool porous_only)
{
    owners.element.clear();
    owners.weight.clear();
    if (!injection.enabled) return;
    owners.element.assign(injection.num_points, -1);
    owners.weight.assign(std::size_t(injection.num_points)*NODES_PER_ELEM, 0.0);
    for (int p = 0; p < injection.num_points; ++p) {
        double q[NDIMS];
        if (positions) std::copy_n(&(*positions)[p*NDIMS], NDIMS, q);
        else point_position(injection, p, q);
        for (int d = 0; d < NDIMS; ++d) {
            if (!std::isfinite(q[d]))
                point_source_error(EXIT_RUNTIME_NAN, p, q, var, "has a non-finite coordinate");
        }
        for (int e = 0; e < var.nelem; ++e) {
            if (porous_only && var.mat && !hydraulic_element(*var.mat, e)) continue;
            double weights[NODES_PER_ELEM];
            if (!compute_point_shape_weights(var, e, q, weights)) continue;
            // Shared faces can have several candidates. Element order is
            // stable, so selecting the first maps the requested rate once.
            owners.element[p] = e;
            std::copy_n(weights, NODES_PER_ELEM, &owners.weight[p*NODES_PER_ELEM]);
            break;
        }
        if (owners.element[p] < 0)
            point_source_error(EXIT_RUNTIME_LOOKUP, p, q, var,
                               porous_only ? "could not be mapped into a porous element of the current mesh"
                                           : "could not be mapped into the current mesh");
    }
}

SourcePositions source_positions(const Variables &var)
{
    #pragma acc wait
    SourcePositions at;
    owner_positions(var, var.fluid_points, at.fluid);
    owner_positions(var, var.heat_points, at.heat);
    well_screen_positions(var, at.wells);
    return at;
}

SourcePositions configured_source_positions(const Param &param)
{
    SourcePositions at;
    const Injection &injection = param.fluid_point_sources;
    at.fluid.resize(std::size_t(injection.num_points)*NDIMS);
    for (int p = 0; p < injection.num_points; ++p)
        point_position(injection, p, &at.fluid[p*NDIMS]);
    const Injection &heat = param.heat_point_sources;
    at.heat.resize(std::size_t(heat.num_points)*NDIMS);
    for (int p = 0; p < heat.num_points; ++p)
        point_position(heat, p, &at.heat[p*NDIMS]);
    const BC &bc = param.bc;
    at.wells.reserve(std::size_t(bc.num_wells)*(NDIMS+1));
    for (int w = 0; w < bc.num_wells; ++w) {
        at.wells.push_back(bc.well_x[w]);
#ifdef THREED
        at.wells.push_back(bc.well_y[w]);
#endif
        at.wells.push_back(bc.well_z_bottom[w]);
        at.wells.push_back(bc.well_z_top[w]);
    }
    return at;
}

void place_sources(const Param &param, Variables &var, const SourcePositions *at)
{
    mark_carried(var, {FIELD(fluid_points), FIELD(heat_points), FIELD(well_pieces)});
    #pragma acc wait
    place_point_sources(param.fluid_point_sources, var, var.fluid_points, at ? &at->fluid : nullptr);
    place_point_sources(param.heat_point_sources, var, var.heat_points, at ? &at->heat : nullptr, false);
    place_well_screens(param, var, at ? &at->wells : nullptr);
    assemble_well_source(param, var);
}

void PointSourceBalance::check() const
{
    if (!source_totals_match(assembled, requested, magnitude, contributions))
        die_together(EXIT_INTERNAL_ASSERT,
            "Point-source nodal total does not equal the requested active rate.");
}

static void add_requested_rate(PointSourceBalance &balance, double rate)
{
    balance.requested += rate;
    balance.magnitude += std::abs(rate);
    if (rate != 0) balance.contributions += NODES_PER_ELEM;
}

// Visit each current-mesh contribution once. The rate has volume/time units
// for fluid sources and energy/time units for heat sources.
static void deposit_point_sources(const Injection &injection, const PointSourceOwners &owners,
                                  const Variables &var, double origin, double start, double stop,
                                  PointSourceSink sink, void *context,
                                  const double_vec *scale, bool peak_rate,
                                  PointSourceBalance *totals, const double_vec *point_weight)
{
    if (!injection.enabled) return;
    if (!std::isfinite(origin) || !std::isfinite(stop - start) || !(stop > start)) {
        die(EXIT_RUNTIME_NAN,
            "Point-source integration interval must be finite and positive.");
    }
    if (owners.element.size() != std::size_t(injection.num_points))
        die(EXIT_INTERNAL_ASSERT, "Point sources were not placed in the mesh.");

    for (int p = 0; p < injection.num_points; ++p) {
        const double source_rate = (scale ? (*scale)[p] : 1.0) *
            injection_rate_for_step(injection, origin, start, stop, p, peak_rate);
        // Every rank accounts for the requested rate before filtering ownership.
        if (totals) {
            add_requested_rate(totals[0], source_rate);
            if (point_weight) add_requested_rate(totals[1], source_rate * (*point_weight)[p]);
        }
        if (source_rate == 0) continue;

        // The owner is an element of the whole mesh; a compute rank holds it
        // as an owned or ghost element, or not at all.
        const int mapped_element = mpi_local_element(var, owners.element[p]);
        const double *mapped_weights = &owners.weight[p*NODES_PER_ELEM];
        if (mapped_element < 0) continue;  // on another rank
        if (!std::isfinite(source_rate)) {
            double q[NDIMS];
            point_position(injection, p, q);
            point_source_error(EXIT_RUNTIME_NAN, p, q, var,
                               "produced a non-finite rate");
        }
        ConstConnAccessor conn = (*var.connectivity)[mapped_element];
        long double distributed_rate = 0.0L;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const double contribution = source_rate * mapped_weights[i];
            sink(p,conn[i],contribution,context);
            distributed_rate += static_cast<long double>(contribution);
        }

        const long double point_rate = static_cast<long double>(source_rate);
        if (!source_totals_match(distributed_rate, point_rate,
                                 std::abs(point_rate), NODES_PER_ELEM)) {
            double q[NDIMS];
            point_position(injection, p, q);
            point_source_error(EXIT_INTERNAL_ASSERT, p, q, var,
                               "did not conserve its requested nodal source total");
        }
    }
}

void deposit_point_sources(const Injection &injection, const PointSourceOwners &owners,
                           const Variables &var, double origin, double start, double stop,
                           PointSourceSink sink, void *context, const double_vec *scale, bool peak_rate)
{
    deposit_point_sources(injection,owners,var,origin,start,stop,sink,context,scale,peak_rate,nullptr,nullptr);
}

namespace {
struct PointSourceAssembly {
    double_vec &source;
    double_vec *weighted;
    const double_vec *point_weight;
};

void add_point_source(int point, int node, double rate, void *context)
{
    auto &assembly = *static_cast<PointSourceAssembly *>(context);
    assembly.source[node] += rate;
    if (!std::isfinite(assembly.source[node]))
        die(EXIT_RUNTIME_NAN,"Point source overflowed a nodal source value.");
    if (assembly.weighted) {
        auto &value = (*assembly.weighted)[node];
        value += rate * (*assembly.point_weight)[point];
        if (!std::isfinite(value))
            die(EXIT_RUNTIME_NAN,"Point source overflowed a weighted nodal source value.");
    }
}
} // namespace

void assemble_point_sources(const Injection &injection, const PointSourceOwners &owners,
                            const Variables &var, double origin, double start, double stop, double_vec &source,
                            PointSourceBalance *balance, const double_vec *scale, bool peak_rate,
                            double_vec *weighted, const double_vec *point_weight)
{
    #pragma acc wait
    if ((weighted == nullptr) != (point_weight == nullptr) || weighted == &source ||
        (weighted && (weighted->size() != source.size() ||
                      point_weight->size() != static_cast<std::size_t>(injection.num_points))))
        die(EXIT_INTERNAL_ASSERT,"Weighted point source requires distinct matching output and point-weight arrays.");
    std::fill(source.begin(),source.end(),0.0);
    if (weighted) std::fill(weighted->begin(),weighted->end(),0.0);
    if (!injection.enabled) {
        if (balance) *balance = {};
        return;
    }
    if (source.size() != static_cast<std::size_t>(var.nnode))
        die(EXIT_INTERNAL_ASSERT,"Point-source vector size does not match the current mesh node count.");
    PointSourceAssembly assembly{source,weighted,point_weight};
    PointSourceBalance totals[2];
    deposit_point_sources(injection,owners,var,origin,start,stop,add_point_source,&assembly,
                          scale,peak_rate,totals,point_weight);
    for (int n = 0; n < mpi_node_end(var); ++n) {
        totals[0].assembled += source[n];
        if (weighted) totals[1].assembled += (*weighted)[n];
    }
    if (balance) *balance = totals[0];
    const int first = balance ? 1 : 0, count = weighted ? 2 : 1;
#ifdef USEMPI
    if (first < count && var.mpi && var.mpi->in_kernel()) {
        double sums[] = {static_cast<double>(totals[0].assembled), static_cast<double>(totals[1].assembled)};
        var.mpi->sum(sums+first, count-first);
        for (int field = first; field < count; ++field) totals[field].assembled = sums[field];
    }
#endif
    for (int field = first; field < count; ++field) totals[field].check();
}
