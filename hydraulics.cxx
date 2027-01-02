#if defined(_OPENMP) && !defined(ACC)
#include <omp.h>
#endif
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "constants.hpp"
#include "parameters.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "hydraulics.hpp"
#include "hydraulic_response.hpp"
#include "matprops.hpp"
#include "utils.hpp"
#include "point_sources.hpp"
#include "mpi_simulation.hpp"

namespace {

// Calls apply for each flux-boundary facet with the element that owns it:
// density at a shared boundary node can differ between adjoining materials;
// only the facet geometry is common.
template <class Apply>
void flux_facets(const BC &bc, const Variables &var, Apply apply)
{
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        if (bc.hbc_type[side] != hbc_outward_flux) continue;
        for (const auto &face : *var.bfacets[side]) {
            const int e = face.first, f = face.second;
            if (!hydraulic_element(*var.mat, e)) continue;
            int nodes[NODES_PER_FACET];
            for (int j = 0; j < NODES_PER_FACET; ++j)
                nodes[j] = (*var.connectivity)[e][NODE_OF_FACET[f][j]];
            apply(side,e,f,nodes,compute_facet_measure(var.coord->view_const(nodes)));
        }
    }
}

bool hydraulic_node(int n, const Variables &var)
{
    if (!var.mat || !var.mat->has_nonporous_material) return true;
    const int *patch = var.support.patch(n);
    for (int k = 0; k < var.support.size(n); ++k)
        if (hydraulic_element(*var.mat, patch[k])) return true;
    return false;
}

// Value-only masks shared with the pressure kernels.
struct PressureFaces {
    uint prescribed, hold_initial;
};

PressureFaces pressure_faces(const BC &bc)
{
    PressureFaces faces{};
    for (int i = 0; i < nbdrytypes_hydro; ++i) {
        if (bc.hbc_type[i] == hbc_prescribed_pressure) faces.prescribed |= 1U << i;
        if (bc.hbc_type[i] == hbc_hold_initial_pressure) faces.hold_initial |= 1U << i;
    }
    return faces;
}

// In a mixed mesh only porous exterior facets carry a pressure condition.
void mark_pressure_faces(const Variables &var, uint sides, uint_vec &tags)
{
    if (sides == 0 || !var.mat || !var.mat->has_nonporous_material) {
        tags.clear();
        return;
    }
    tags.assign(var.nnode, 0);
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        const uint flag = 1U << side;
        if (!(sides & flag)) continue;
        for (const auto &face : *var.bfacets[side]) {
            if (!hydraulic_element(*var.mat, face.first)) continue;
            const ConstConnAccessor conn = (*var.connectivity)[face.first];
            for (int j = 0; j < NODES_PER_FACET; ++j)
                tags[conn[NODE_OF_FACET[face.second][j]]] |= flag;
        }
    }
}

uint_vec porous_pressure_tags(const Variables &var, uint sides)
{
    uint_vec tags;
    mark_pressure_faces(var,sides,tags);
    return tags;
}

// Dirichlet side, or -1 for a free pressure node. Prescribed pressure takes precedence.
#pragma acc routine seq
inline int pressure_boundary(int n, const Variables &var, PressureFaces faces, const uint *porous_tags)
{
    if (!(faces.prescribed | faces.hold_initial)) return -1;
    const uint tags = porous_tags ? porous_tags[n] : (*var.bcflag)[n];
    const uint prescribed = tags & faces.prescribed, held = tags & faces.hold_initial;
    if (!(prescribed | held)) return -1;
    int fixed = -1;
    for (int i = 0; i < nbdrytypes_hydro; ++i) {
        if (prescribed & (1U << i)) return i;
        if (held & (1U << i)) fixed = i;
    }
    return fixed;
}

struct HydraulicBoundaryValues {
    double value[nbdrytypes_hydro] = {}, depth[nbdrytypes_hydro] = {};
    double weight = 0., beta = 0.;
    uint hydrostatic = 0;
};

#pragma acc routine seq
inline bool prescribed_pressure(PressureFaces faces, int side, const HydraulicBoundaryValues &boundary,
                                double z, double &value)
{
    if (side < 0 || !(faces.prescribed & (1U << side))) return false;
    value = boundary.value[side];
    if (!(boundary.hydrostatic & (1U << side))) return true;
    const double increment = hydrostatic_pore_pressure(boundary.weight,z,-boundary.depth[side]);
    if (boundary.beta == 0.) value += increment;
    else if (increment != 0.)
        value -= portable::log1p(-boundary.beta*increment*portable::exp(boundary.beta*value))/boundary.beta;
    return true;
}

// Exact mean of the piecewise-linear multiplier over offsets [a, b] in seconds.
double period_mean(const double_vec &t, const double_vec &r, double origin, double a, double b)
{
    if (t.empty()) return 1.0;
    const int n = static_cast<int>(t.size());
    if (n == 1) return r.front();
    if (a == b) return period_value(t, r, a, false, origin);
    // Integral of y0 + slope*(s - s0) over the part of [s0, s1] inside [a, b].
    auto part = [a, b](double s0, double s1, double y0, double slope) {
        const double lo = std::max(a, s0), hi = std::min(b, s1);
        return hi > lo ? (hi - lo) * (y0 + slope * ((lo - s0) + 0.5 * (hi - lo))) : 0.0;
    };
    const double first = t.front() - origin, last = t.back() - origin;
    double sum = part(std::min(a, first), first, r.front(), 0.0) +
                 part(last, std::max(b, last), r.back(), 0.0);
    const auto next = std::upper_bound(t.begin(), t.end(), a,
                                      [origin](double x, double knot) { return x < knot - origin; });
    for (int i = std::max(0, int(next - t.begin()) - 1); i + 1 < n; ++i) {
        const double left = t[i] - origin, right = t[i+1] - origin;
        if (left >= b) break;
        if (right > left)
            sum += part(left, right, r[i], (r[i+1] - r[i]) / (t[i+1] - t[i]));
    }
    return sum / (b - a);
}

double well_period_mean(const BC &bc, double origin, double start, double stop)
{
    return bc.num_wells > 0 ?
        period_mean(bc.well_period_time, bc.well_period_ratio, origin, start, stop) : 0.0;
}

// Evaluate each face once: pressure at the endpoint and flux over the interval.
HydraulicBoundaryValues hydraulic_boundary_values(const Param &param, const Variables &var, double start, double stop)
{
    const BC &bc = param.bc;
    HydraulicBoundaryValues values;
    values.hydrostatic = bc.hbc_hydrostatic;
    if (values.hydrostatic) {
        values.weight = param.mat.fluid_rho0*param.control.gravity;
        if (param.control.fluid_mass_option == 1)
            values.beta = 1./param.mat.fluid_bulk_modulus;
    }
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        const int type = bc.hbc_type[side];
        if (type < hbc_prescribed_pressure) continue;
        values.depth[side] = bc.hbc_reference_depth[side];
        values.value[side] = bc.hbc_val[side] * period_mean(bc.hbc_period_time[side],
            bc.hbc_period_ratio[side], var.time, type == hbc_prescribed_pressure ? stop : start, stop);
    }
    return values;
}

bool same_prescribed_pressure(const BC &bc, int i, int j)
{
    const bool depth_i = bc.hbc_hydrostatic & (1U << i), depth_j = bc.hbc_hydrostatic & (1U << j);
    if (depth_i != depth_j || (depth_i && bc.hbc_reference_depth[i] != bc.hbc_reference_depth[j])) return false;
    const auto &ti = bc.hbc_period_time[i], &tj = bc.hbc_period_time[j];
    const auto &ri = bc.hbc_period_ratio[i], &rj = bc.hbc_period_ratio[j];
    const double pi = bc.hbc_val[i], pj = bc.hbc_val[j];
    if (ti.empty() && tj.empty()) return pi == pj;
    if (pi == pj && ti == tj && ri == rj) return true;
    // Equality at both sides of every knot also covers each linear interval.
    const auto agrees = [&](double time) {
        return pi*period_value(ti,ri,time,true) == pj*period_value(tj,rj,time,true) &&
               pi*period_value(ti,ri,time) == pj*period_value(tj,rj,time);
    };
    return std::all_of(ti.begin(), ti.end(), agrees) && std::all_of(tj.begin(), tj.end(), agrees);
}

#pragma acc routine seq
inline double nodal_fluid_density(const Variables &var, int n)
{
    return fluid_density(*var.mat,(*var.ppressure)[n],(*var.temperature)[n],var.fluid_reference_temperature);
}

// Track the uncompressed pore structure for shear dilation. Elastic strain
// changes the water storage independently of this history.
#pragma acc routine seq
inline void update_structural_porosity(const Variables &var, int e)
{
    if (!var.structural_porosity) return;
    double &pore = (*var.structural_porosity)[e];
    const double change = (*var.plastic_volume_strain_increment)[e] -
                          (var.pore_closure_strain ? (*var.pore_closure_strain)[e] : 0);
    if (change == 0 || (change < 0 && pore == 0)) return;
    const double reference = var.mat->phi0(e);
    pore = advance_porosity(reference > 0 ? reference : pore,
                            var.mat->failure_pressure_coeff(e),pore,change);
}

// Pore dilation after its recovery and the accepted plastic increment.
#pragma acc routine seq
inline void update_recoverable_dilation(const Variables &var, int e, double recovery)
{
    (*var.recoverable_dilation)[e] = std::max(0.0,(*var.recoverable_dilation)[e]-recovery+
                                       (*var.plastic_volume_strain_increment)[e]);
}

// Element scratch slot (after the nodal residuals) holding V*phi/(N*sum of raw pore weights).
// Multiply by a material's raw pore weight to get its pore volume at a node.
const int pore_volume_weight_index = NODES_PER_ELEM;

// The same normalization for the fluid storage when it is weighted by saturation.
const int fluid_storage_weight_index = NODES_PER_ELEM + 1;

// Bishop fixed-stress slots: D = mean(p - p_old), E = mean(Se*p - Se_old*p_old)
// of the last physical step. Retain E=D for a wet step through later suction.
const int pressure_increment_index = NODES_PER_ELEM + 2;
const int equivalent_pressure_increment_index = NODES_PER_ELEM + 3;

// With partial saturation, the fixed-stress term that the saturation does not
// scale: the buffer L*D*V/(N*dt) when the source is the strain rate, else L
// for the Bishop correction. A saturated run folds the buffer into the source.
const int pressure_coupling_index = NODES_PER_ELEM + 4;
static_assert(pressure_coupling_index < NODES_PER_ELEM*3, "the element scratch holds every slot");

// Saturation laws in the fixed-stress branch with pressure feedback.
inline bool has_bishop_correction(const Param &param, const Variables &var)
{
    return var.mat->active_retention && param.control.has_poroelastic_pressure_feedback &&
           !hydraulic_strain_form(param);
}

// Use the accepted strain and pending pressure increment when the stress
// increment does not give the local dilatation.
inline bool fixed_stress_strain_source(const Param &param)
{
    return param.control.has_poroelastic_pressure_feedback &&
           !hydraulic_strain_form(param) && !hydraulic_mean_stress_source(param);
}

// Save D and E before clearing the pending increment. The source adds
// L*(chi*E - D)/dt, L = alpha^2*compliance: a lag that vanishes as dt shrinks.
void pressure_increments(const Variables &var, const double_vec &ppressure, const double_vec &pending_pressure_drop,
                         elem_cache &work)
{
    const int owned = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ppressure, pending_pressure_drop, work) firstprivate(owned)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned)
    for (int e = 0; e < owned; ++e) {
        const auto value = element_pressure<true>(var,e,ppressure,pending_pressure_drop,true,false);
        work[e][pressure_increment_index] = value.increment;
        if (var.mat->active_retention) work[e][equivalent_pressure_increment_index] = value.equivalent_increment;
    }
}

// The (element, material) entries of one node for advance_content.
struct PorePatch
{
    const MatProps &mat;
    const elem_cache &work;
    const int *patch;
    int count;
    #pragma acc routine seq
    int size() const { return count * mat.nmat; }
    #pragma acc routine seq
    const SaturationLaw &law(int k) const { return mat.saturation_law(k % mat.nmat); }
    #pragma acc routine seq
    double weight(int k) const
    {
        const int e = patch[k / mat.nmat], m = k % mat.nmat;
        return work[e][pore_volume_weight_index] * mat.pore_weight(e, m);
    }
    #pragma acc routine seq
    double fluid(int k) const
    {
        if (!mat.saturation_weighted_storage) return 0;
        const int e = patch[k / mat.nmat], m = k % mat.nmat;
        return work[e][fluid_storage_weight_index] * mat.pore_weight(e, m);
    }
};

} // namespace

ElementPressure partial_element_pressure(const Variables &var, int e, const double_vec &p,
                                         const double_vec &dp, bool increment, bool equivalent,
                                         bool residual)
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    ElementPressure value = {0, 0, 0};
    bool saturated = true;
    #pragma acc loop seq
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        if (increment) {
            if (residual) value.increment -= dp[n] / NODES_PER_ELEM;
            else value.increment += dp[n] / double(NODES_PER_ELEM);
        }
        // At fixed pressure a PT trial has no pressure work. Avoid
        // evaluating both retention primitives for an exact zero change.
        if (!equivalent && (!increment || dp[n] == 0)) continue;
        const double load = var.fixed_stress_buffer ? storage_pressure(*var.mat,e,p[n]) :
            element_effective_saturation(*var.mat,e,p[n])*p[n];
        if (equivalent) value.equivalent += load / NODES_PER_ELEM;
        if (!increment || dp[n] == 0) continue;
        const double old = p[n] + dp[n];
        const double old_load = var.fixed_stress_buffer ? storage_pressure(*var.mat,e,old) :
            element_effective_saturation(*var.mat,e,old)*old;
        if (load != p[n] || old_load != old) saturated = false;
        if (residual) value.equivalent_increment += (load-old_load) / NODES_PER_ELEM;
        else value.equivalent_increment += (old_load-load) / double(NODES_PER_ELEM);
    }
    if (saturated) value.equivalent_increment = value.increment;
    return value;
}

double partial_bulk_density(const Variables &var, int e)
{
    return hydraulic_bulk_density(*var.mat, e,
                                  element_mean_saturation(*var.mat, e,
                                                          (*var.connectivity)[e], *var.ppressure));
}

void allocate_hydraulic_state(Variables &var)
{
    var.nodal_pressure_storage = new double_vec(var.nnode);
    var.fluid_source = new double_vec(var.nnode);
    var.fluid_balance = new double_vec(5, 0);
    var.old_mean_stress = new double_vec(var.nelem, 0);
    var.ppressure = new double_vec(var.nnode);
    var.pending_pressure_drop = new double_vec(var.nnode);
}

void clear_inactive_pressure_nodes(const Variables &var)
{
    if (!var.mat->has_nonporous_material) return;
    #pragma acc wait
    for (int n = 0; n < var.nnode; ++n)
        if (!hydraulic_node(n, var)) (*var.ppressure)[n] = (*var.pending_pressure_drop)[n] = 0;
}

void reset_hydraulic_assembly(const Param &param, Variables &var)
{
    renew(var.nodal_pressure_storage, var.nnode);
    renew(var.fluid_source, var.nnode);
    if (param.control.has_hydraulic_diffusion)
        renew(var.old_mean_stress, var.nelem);
    // Pressure and its pending increment were already transferred by the
    // nodal remapper. Reallocating them here would discard the remapped state.
}

namespace {
#pragma acc routine seq
inline double hydraulic_flux(const Param &param, const Variables &var, int e,
                           const double g[NDIMS][NODES_PER_ELEM], double mobility, double density, double *q,
                           int trial = -1, double pressure = 0, const double *local = nullptr)
{
    for (int d = 0; d < NDIMS; ++d) q[d] = 0;
    ConstConnAccessor conn = (*var.connectivity)[e];
    double drive[NDIMS];
    if (param.control.fluid_mass_option == 1) {
        for (int d = 0; d < NDIMS; ++d) {
            drive[d] = d == NDIMS-1 ? density*param.control.gravity : 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) drive[d] += g[d][j]*
                (local ? local[j] : j == trial ? pressure : (*var.ppressure)[conn[j]]);
        }
    } else hydraulic_drive(var, *var.ppressure, e, g, hydraulic_head(param, var, e), drive);
    if (var.mat->active_retention)
        mobility *= element_mean_relative_permeability(*var.mat, e, conn,
                                                       PressureLaws{*var.ppressure});
    var.mat->permeability_shape_at(e).apply(drive, -mobility, q);
    return mobility;
}

} // namespace

#pragma acc routine seq
double hydraulic_element_flux(const Param &param, const Variables &var, int e, double *q,
                            const double (*gradient)[NODES_PER_ELEM], double *corner_density)
{
    if (!param.control.has_hydraulic_diffusion || !hydraulic_element(*var.mat, e)) {
        for (int d = 0; d < NDIMS; ++d) q[d] = 0;
        return 0;
    }
    double g[NDIMS][NODES_PER_ELEM];
    if (!gradient) {
        get_shape_gradients(var, e, g);
        gradient = g;
    }
    double density = 0;
    if (param.control.fluid_mass_option == 1) {
        const auto conn = (*var.connectivity)[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double rho = nodal_fluid_density(var,conn[j]);
            if (corner_density) corner_density[j] = rho;
            density += rho/NODES_PER_ELEM;
        }
    }
    return hydraulic_flux(param,var,e,gradient,hydraulic_mobility(*var.mat,e),density,q);
}

namespace {

constexpr double screen_tolerance = 1e-10;

struct ElementBounds {
    double lower[NDIMS], upper[NDIMS];
};

// The pieces of the segment a + t d, t0 <= t <= t1, in the elements of the whole
// mesh, appended to pieces in order of t, each part counted once. Along a piece
// the barycentric coordinates are affine in t, N_i = l0 + dl t; scale converts a
// span of t to the length a piece records. Returns the length covered.
double clip_segment(const Variables &var, const std::vector<ElementBounds> &bounds,
                    const double a[NDIMS], const double d[NDIMS],
                    double t0, double t1, double scale, int well, WellPieces &pieces)
{
    struct Piece { int e; double t0, t1, l0[NODES_PER_ELEM], dl[NODES_PER_ELEM]; };
    double covered = 0;
    auto append = [&](const Piece &pc, double lo, double hi) {
        const double mid = 0.5 * (lo + hi);
        pieces.well.push_back(well);
        pieces.element.push_back(pc.e);
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            pieces.start.push_back(pc.l0[i] + pc.dl[i] * lo);
            pieces.end.push_back(pc.l0[i] + pc.dl[i] * hi);
            pieces.mean.push_back(pc.l0[i] + pc.dl[i] * mid);
        }
        pieces.length.push_back((hi - lo) * scale);
        covered += hi - lo;
    };
    std::vector<Piece> found;
    double lower[NDIMS], upper[NDIMS];
    for (int i = 0; i < NDIMS; ++i) {
        lower[i] = std::min(a[i] + d[i] * t0, a[i] + d[i] * t1);
        upper[i] = std::max(a[i] + d[i] * t0, a[i] + d[i] * t1);
    }
    for (int e = 0; e < var.nelem; ++e) {
        if (!hydraulic_element(*var.mat, e)) continue;
        const ElementBounds &box = bounds[e];
        bool apart = false;
        for (int i = 0; i < NDIMS; ++i)
            apart = apart || box.upper[i] < lower[i] || upper[i] < box.lower[i];
        if (apart) continue;
        ConstConnAccessor conn = (*var.connectivity)[e];
        ConstArrayAccessor v0 = (*var.coord)[conn[0]];
        double grad[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, grad);
        Piece pc = {e, t0, t1, {}, {}};
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            double l0 = (i == 0) + grad[0][i] * (a[0] - v0[0]) + grad[NDIMS-1][i] * (a[NDIMS-1] - v0[NDIMS-1]);
            double dl = grad[0][i] * d[0] + grad[NDIMS-1][i] * d[NDIMS-1];
#ifdef THREED
            l0 += grad[1][i] * (a[1] - v0[1]);
            dl += grad[1][i] * d[1];
#endif
            pc.l0[i] = l0;
            pc.dl[i] = dl;
            // Allow boundary roundoff for a contained segment. Otherwise
            // split at the face, where the two elements share the weights.
            if (l0 + dl*t0 >= -screen_tolerance && l0 + dl*t1 >= -screen_tolerance) continue;
            if (dl > 0) pc.t0 = std::max(pc.t0, -l0 / dl);
            else if (dl < 0) pc.t1 = std::min(pc.t1, -l0 / dl);
            else pc.t1 = pc.t0 - 1;
        }
        if (pc.t0 == t0 && pc.t1 == t1) {
            append(pc, t0, t1);
            return covered * scale;
        }
        if (pc.t1 > pc.t0) found.push_back(pc);
    }

    // A segment along a shared face or edge lies in several elements, whose
    // nodal weights agree there: count each part of it once.
    std::vector<double> cuts = {t0, t1};
    for (const Piece &pc : found) {
        cuts.push_back(pc.t0);
        cuts.push_back(pc.t1);
    }
    std::sort(cuts.begin(), cuts.end());
    const Piece *owner = nullptr;
    double start = t0;
    for (std::size_t k = 0; k + 1 < cuts.size(); ++k) {
        const double lo = cuts[k], hi = cuts[k+1], mid = 0.5 * (lo + hi);
        if (hi <= lo) continue;
        const auto it = std::find_if(found.begin(), found.end(),
                                     [mid](const Piece &pc) { return pc.t0 <= mid && mid <= pc.t1; });
        const Piece *next = it == found.end() ? nullptr : &*it;
        if (next == owner) continue;
        if (owner) append(*owner, start, lo);
        owner = next;
        start = lo;
    }
    if (owner) append(*owner, start, t1);
    return covered * scale;
}

// A single segment can represent adjacent pieces only if their join is at the
// same fraction of the straight line and of the configured screen length,
// within the placement tolerance in barycentric coordinates.
void merge_pieces(WellPieces &pieces)
{
    WellPieces merged;
    for (std::size_t k = 0; k < pieces.element.size(); ++k) {
        const std::size_t n = merged.element.size();
        const double *start = &pieces.start[k*NODES_PER_ELEM];
        const double *end = &pieces.end[k*NODES_PER_ELEM];
        const double *mean = &pieces.mean[k*NODES_PER_ELEM];
        const double length = pieces.length[k];
        if (n && merged.well[n-1] == pieces.well[k] && merged.element[n-1] == pieces.element[k]) {
            const double previous_length = merged.length[n-1];
            const double total = previous_length + length;
            const double fraction = previous_length / total;
            const std::size_t offset = (n-1)*NODES_PER_ELEM;
            bool straight = true;
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                const double first = merged.start[offset+i];
                const double join = first + fraction * (end[i] - first);
                straight &= std::fabs(start[i] - merged.end[offset+i]) <= screen_tolerance &&
                            std::fabs(start[i] - join) <= screen_tolerance;
            }
            if (straight) {
                for (int i = 0; i < NODES_PER_ELEM; ++i) {
                    double &m = merged.mean[offset+i];
                    m = (m * previous_length + mean[i] * length) / total;
                    merged.end[offset+i] = end[i];
                }
                merged.length[n-1] = total;
                continue;
            }
        }
        merged.well.push_back(pieces.well[k]);
        merged.element.push_back(pieces.element[k]);
        merged.start.insert(merged.start.end(), start, start+NODES_PER_ELEM);
        merged.end.insert(merged.end.end(), end, end+NODES_PER_ELEM);
        merged.mean.insert(merged.mean.end(), mean, mean+NODES_PER_ELEM);
        merged.length.push_back(length);
    }
    pieces = std::move(merged);
}

} // namespace

void well_screen_positions(const Variables &var, double_vec &ends)
{
    const WellPieces &pieces = var.well_pieces;
    ends.resize(pieces.element.size()*2*NDIMS);
    for (std::size_t k = 0; k < pieces.element.size(); ++k) {
        barycentric_point(var, pieces.element[k], &pieces.start[k*NODES_PER_ELEM], &ends[(2*k)*NDIMS]);
        barycentric_point(var, pieces.element[k], &pieces.end[k*NODES_PER_ELEM], &ends[(2*k+1)*NDIMS]);
    }
}

void place_well_screens(const Param &param, Variables &var, const double_vec *ends)
{
    const BC &bc = param.bc;
    if (!param.control.has_hydraulic_diffusion || bc.num_wells == 0) {
        var.well_pieces = {};
        return;
    }
    // Pad the element boxes to include points admitted by the barycentric
    // tolerance in clip_segment.
    std::vector<ElementBounds> bounds(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ElementBounds &box = bounds[e];
        double size = 0;
        for (int d = 0; d < NDIMS; ++d) {
            box.lower[d] = box.upper[d] = (*var.coord)[conn[0]][d];
            for (int j = 1; j < NODES_PER_ELEM; ++j) {
                const double x = (*var.coord)[conn[j]][d];
                box.lower[d] = std::min(box.lower[d], x);
                box.upper[d] = std::max(box.upper[d], x);
            }
            size = std::max(size, box.upper[d] - box.lower[d]);
        }
        for (int d = 0; d < NDIMS; ++d) {
            box.lower[d] -= 1e-6 * size;
            box.upper[d] += 1e-6 * size;
        }
    }
    WellPieces placed;
    const WellPieces &previous = var.well_pieces;
    for (int w = 0; w < bc.num_wells; ++w) {
        const double zb = bc.well_z_bottom[w], zt = bc.well_z_top[w];
        const std::size_t first = placed.length.size();
        double covered = 0;
        if (!ends) {
            // Parameterize the screen from its bottom, using local distances.
            double a[NDIMS] = {bc.well_x[w]}, d[NDIMS] = {0};
#ifdef THREED
            a[1] = bc.well_y[w];
#endif
            a[NDIMS-1] = zb;
            d[NDIMS-1] = zt - zb;
            covered = clip_segment(var, bounds, a, d, 0, 1, d[NDIMS-1], w, placed);
        } else {
            // Each piece of the previous mesh, straight between its two ends,
            // keeps its length in the material.
            for (std::size_t k = 0; k < previous.element.size(); ++k) {
                if (previous.well[k] != w) continue;
                const double *a = &(*ends)[(2*k)*NDIMS], *b = &(*ends)[(2*k+1)*NDIMS];
                double d[NDIMS];
                for (int i = 0; i < NDIMS; ++i) d[i] = b[i] - a[i];
                covered += clip_segment(var, bounds, a, d, 0, 1, previous.length[k], w, placed);
            }
        }
        if (covered >= (1 - 1e-9) * (zt - zb)) continue;
        if (!ends) {
            die_error(EXIT_CONFIG_VALUE, "the screen of well ", w, " is not entirely inside porous elements of the mesh.");
        }
        if (!(covered > 0)) {
            die_error(EXIT_RUNTIME_LOOKUP, "the screen of well ", w, " has no length inside the remeshed domain.");
        }
        if (mpi_reports(var))
            std::cout << "Well " << w << ": prescribed rate redistributed over "
                      << covered/(zt-zb) << " of the screen after remeshing.\n";
        // The prescribed rate is for the whole well. Redistribute it over
        // the in-domain pieces in proportion to their remaining material lengths.
        for (std::size_t k = first; k < placed.length.size(); ++k)
            placed.length[k] = (placed.length[k] / covered) * (zt - zb);
    }
    if (ends) merge_pieces(placed);
    var.well_pieces = std::move(placed);
}

void assemble_well_source(const Param &param, const Variables &var)
{
    MARK_CALL(var);
    if (!param.control.has_hydraulic_diffusion || param.bc.num_wells == 0) return;
    #pragma acc wait
    const BC &bc = param.bc;
    const WellPieces &pieces = var.well_pieces;
    double_vec &source = *var.fluid_source;
    std::fill(source.begin(), source.end(), 0.0);
    // The screen's rate, spread uniformly over its configured length.
    for (std::size_t k = 0; k < pieces.element.size(); ++k) {
        const int w = pieces.well[k];
        const double q = bc.well_rate[w] * pieces.length[k] / (bc.well_z_top[w] - bc.well_z_bottom[w]);
        ConstConnAccessor conn = (*var.connectivity)[pieces.element[k]];
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            source[conn[i]] += q * pieces.mean[k*NODES_PER_ELEM+i];
    }
}

// Integrate the thermal factor of the hydrostatic EOS over the node levels.
// Use their horizontal mean temperature and extend it beyond the end levels.
static void buoyancy_profile(const Param &param, const Variables &var, double alpha_f, bool finite_density,
                             double_vec &zs, double_vec &area)
{
    const double t0 = param.bc.surface_temperature;
    std::vector<std::pair<double,double>> nodes(var.nnode);
    for (int n = 0; n < var.nnode; ++n) {
        const double t = (*var.temperature)[n];
        if (!finite_density && !(1 - alpha_f * (t - t0) > 0))
            die(EXIT_CONFIG_VALUE, "Buoyant fluid density is not positive at the initial temperature.");
        nodes[n] = std::make_pair((*var.coord)[n][NDIMS-1], t);
    }
    std::sort(nodes.begin(), nodes.end());
    const double tol = 1e-9 * (1 + nodes.back().first - nodes.front().first);
    double_vec ts;
    int_vec count;
    for (int n = 0; n < var.nnode; ++n) {
        if (zs.empty() || nodes[n].first - zs.back() > tol) {
            zs.push_back(nodes[n].first);
            ts.push_back(0);
            count.push_back(0);
        }
        ts.back() += nodes[n].second;
        ++count.back();
    }
    const int nlevel = zs.size();
    area.assign(nlevel, 0);
    for (int k = 0; k < nlevel; ++k) {
        const double excess = ts[k]/count[k]-t0;
        ts[k] = finite_density ? portable::exp(-alpha_f*excess) : excess;
    }
    for (int k = 1; k < nlevel; ++k)
        area[k] = area[k-1] + 0.5 * (ts[k-1] + ts[k]) * (zs[k] - zs[k-1]);
    zs.insert(zs.begin(), zs.front() - 1);
    area.insert(area.begin(), -ts.front());
    zs.push_back(zs.back() + 1);
    area.push_back(area.back() + ts.back());
}

static double profile_integral(const double_vec &zs, const double_vec &area, double z)
{
    if (zs.empty()) return 0;
    const int k = std::upper_bound(zs.begin()+1, zs.end()-1, z) - zs.begin();
    return area[k-1] + (area[k] - area[k-1]) / (zs[k] - zs[k-1]) * (z - zs[k-1]);
}

void validate_hydraulic_boundaries(const Param &param, const Variables &var)
{
    if (!param.control.has_hydraulic_diffusion) return;
    // Imported boundary tags need not be box faces. Only actual shared nodes
    // constrain two prescribed values; type 2 takes precedence over type 1.
    const auto porous_tags = porous_pressure_tags(var, pressure_faces(param.bc).prescribed);
    // Initially intact faces can become hydraulic after dilation.
    const auto &tags = porous_tags.empty() || var.new_porosity_at_vertex ? *var.bcflag : porous_tags;
    for (int i = 0; i < nbdrytypes_hydro; ++i) {
        if (param.bc.hbc_type[i] != hbc_prescribed_pressure) continue;
        for (int j = 0; j < i; ++j) {
            if (param.bc.hbc_type[j] != hbc_prescribed_pressure || same_prescribed_pressure(param.bc, i, j)) continue;
            const uint both = (1U << i) | (1U << j);
            for (int n = 0; n < var.nnode; ++n) {
                if ((tags[n] & both) != both) continue;
                std::cerr << "Node " << n << ": prescribed pressures on " << side_name[j]
                          << " and " << side_name[i] << " disagree over their period tables.\n";
                die(EXIT_CONFIG_VALUE, "Intersecting prescribed-pressure tags must agree at their shared nodes.");
            }
        }
    }
}


void initial_hydrostatic_state(const Param &param, const Variables &var,
                               double_vec &ppressure, double_vec &pending_pressure_drop)
{
    MARK_CALL(var);
    const auto boundary_value = hydraulic_boundary_values(param, var, 0, 0);
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    const int option = param.ic.pore_pressure_option;
    double weight = 0, pressure_excess = 0, x0 = 0, length = 0;
    const bool finite_density = param.control.fluid_mass_option == 1;
    double alpha_f = 0, beta_f = 0, table = 0;
    double_vec zs, area;
    if (option == 0) {
        const Mat &mat = param.mat;
        const int ref = hydraulic_reference_material(param);
        weight = mat.fluid_rho0 * param.control.gravity;
        const double alpha = mat.biot_coeff[ref];
        const double storage = pore_weighted(param.ic.porosity[ref], alpha,
                                             1.0 / mat.fluid_bulk_modulus, mat.grain_compressibility[ref]);
        const double modulus = mat.ti_stiffness.empty()
            ? mat.bulk_modulus[ref] + 4.0 * mat.shear_modulus[ref] / 3.0
            : mat.ti_stiffness[ref].uniaxial_modulus(mat.ti_axes[ref][FULL_NDIMS - 1]);
        if (alpha != 0)
            pressure_excess = alpha / (modulus * storage + alpha * alpha) * param.ic.undrained_uniaxial_load;
        // Integrate dp/dz = -rho(p,T)*g from the zero-pressure datum.
        alpha_f = mat.fluid_alpha;
        beta_f = 1 / mat.fluid_bulk_modulus;
        if (alpha_f != 0 && (finite_density || hydraulic_buoyancy(param))) {
            buoyancy_profile(param, var, alpha_f, finite_density, zs, area);
            table = profile_integral(zs, area, param.ic.hydrostatic_head);
        }
    } else if (option == 1) {
        x0 = (*var.coord)[0][0];
        double x1 = x0;
        for (int n = 1; n < var.nnode; ++n) {
            const double x = (*var.coord)[n][0];
            x0 = std::min(x0, x);
            x1 = std::max(x1, x);
        }
        length = x1 - x0;
        if (!(length > 0 && std::isfinite(length)))
            die(EXIT_CONFIG_VALUE, "Linear initial pressure needs a finite nonzero mesh extent in x.");
    }

    for (int n = 0; n < var.nnode; ++n) {
        double &p = ppressure[n];
        pending_pressure_drop[n] = 0;
        if (!hydraulic_node(n, var)) {
            p = 0;
            continue;
        }
        const int side = pressure_boundary(n, var, faces, porous_tags);
        const double z = (*var.coord)[n][NDIMS-1];
        if (prescribed_pressure(faces, side, boundary_value, z, p)) {
            if (!std::isfinite(p))
                die(EXIT_CONFIG_VALUE,"No finite hydrostatic face pressure for the fluid EOS at this depth.");
            continue;
        }
        if (option == 0) {
            const double depth = param.ic.hydrostatic_head - z;
            const double integral = table - profile_integral(zs, area, z);
            if (finite_density) {
                const double compressive_head = -beta_f*weight*(zs.empty() ? depth : integral);
                if (!(compressive_head > -1 && std::isfinite(compressive_head)))
                    die(EXIT_CONFIG_VALUE,"No finite hydrostatic pressure for the fluid EOS at this depth.");
                p = -portable::log1p(compressive_head)/beta_f;
            } else {
                p = hydrostatic_pore_pressure(weight, z, param.ic.hydrostatic_head);
                if (!zs.empty()) p -= weight*alpha_f*integral;
            }
            if (side < 0 && pressure_excess != 0 && var.mat->has_partial_saturation) {
                // The undrained increment assumes saturated storage and chi = 1
                // from the hydrostatic to the loaded pressure.
                const double lowest = std::min(p, p + pressure_excess);
                const int *patch = var.support.patch(n);
                for (int i = 0; i < var.support.size(n); ++i) {
                    const int e = patch[i];
                    for (int m = 0; m < var.mat->nmat; ++m) {
                        if (var.mat->pore_weight(e, m) == 0 ||
                            is_saturated(var.mat->saturation_law(m), lowest)) continue;
                        std::cerr << "Node " << n << " at pore pressure " << lowest
                                  << " Pa is below the air entry of material " << m << ".\n";
                        die(EXIT_CONFIG_VALUE, "ic.undrained_uniaxial_load needs every loaded node at or "
                            "above the air entry pressure of its saturation laws.");
                    }
                }
            }
            if (side < 0) p += pressure_excess;
        } else if (option == 1) {
            double a = boundary_value.value[iboundx0], b = boundary_value.value[iboundx1];
            prescribed_pressure(faces, iboundx0, boundary_value, z, a);
            prescribed_pressure(faces, iboundx1, boundary_value, z, b);
            p = a + (b-a)*((*var.coord)[n][0] - x0)/length;
        } else {
            p = param.ic.pore_pressure_value;
        }
    }
}

void check_saturation_phase_change(const Variables &var, const double_vec &before)
{
    // A phase change keeps the nodal pressure and the element porosity, so the
    // pore water stays the same only if the materials involved in the
    // conversion hold the same saturation at each node of the element.
    #pragma acc wait
    const MatProps &mat = *var.mat;
    int_vec converted;
    for (int e = 0; e < var.nelem; ++e) {
        const double *old = before.data() + std::size_t(e) * mat.nmat;
        converted.clear();
        for (int m = 0; m < mat.nmat; ++m)
            if (mat.porous_material(m) && mat.material_weight(e, m) != old[m])
                converted.push_back(m);
        if (converted.size() < 2) continue;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double p = (*var.ppressure)[(*var.connectivity)[e][j]];
            int first = -1;
            double s0 = 0;
            for (int m : converted) {
                const double s = saturation(mat.saturation_law(m), p);
                if (first < 0) {
                    first = m;
                    s0 = s;
                } else if (s != s0) {
                    std::cerr << "Element " << e << " at pore pressure " << p << " Pa: material "
                              << first << " holds saturation " << s0 << ", material " << m
                              << " holds " << s << ".\n";
                    die(EXIT_CONFIG_VALUE, "A phase change moves material between saturation laws with "
                        "different saturation at the same pressure, which would create or remove pore "
                        "water. Give both materials the same saturation law or keep the transition "
                        "where both are saturated.");
                }
            }
        }
    }
}

static void prepare_pore_recovery(const Variables &var)
{
    if (!var.recoverable_dilation) return;
    // Recovery reads temperatures from the asynchronous heat update.
    #pragma acc wait
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(|:invalid)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(|:invalid)
    for (int e = 0; e < var.nelem; ++e) {
        const double rate = var.mat->pore_recovery_rate(e);
        const double change = (*var.recoverable_dilation)[e]*(-portable::expm1(-var.dt*rate));
        const double loss = recovered_porosity(var.mat->phi0(e),var.mat->existing_biot(e),
                                               var.mat->existing_porosity(e),change);
        (*var.pore_closure_strain)[e] = change;
        if (!(rate >= 0 && std::isfinite(rate) && change >= 0 && std::isfinite(change) &&
              loss >= 0 && std::isfinite(loss))) invalid = 1;
    }
    if (invalid) die(EXIT_RUNTIME_NAN,"Invalid pore recovery temperature or rate.");
}

#pragma acc routine seq
static double plastic_pore_strain_increment(double ref, double alpha, double phi,
                                            double eps, double volume)
{
    if (volume == 0) return 0;
    const double trial = advance_porosity(ref,alpha,phi,eps);
    const double gap = alpha-trial;
    if (!(gap > 0 && volume < gap && std::isfinite(volume)))
        return std::numeric_limits<double>::quiet_NaN();
    // An opening can leave the compaction tail. A closing increment
    // advances along that tail and cannot consume more than is present.
    if (volume > 0 && trial < pore_transition(ref,alpha))
        return biot_pore_strain(ref,alpha,trial+volume)-biot_pore_strain(ref,alpha,trial);
    return -portable::log1p(-volume/gap);
}

static void commit_plastic_pore_content(const Variables &var)
{
    if (!var.pending_plastic_pore_content) return;
    const int nelem = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(nelem)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(nelem)
    for (int e = 0; e < nelem; ++e) {
        if (!hydraulic_element(*var.mat, e)) continue;
        (*var.plastic_pore_content)[e] += (*var.pending_plastic_pore_content)[e];
        (*var.pending_plastic_pore_content)[e] = 0;
    }
}

void update_porosity(const Param &param, const Variables &var)
{
    if (!var.pore_strain) return;
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Porosity, var)) return;
#endif
    const int owned = mpi_element_end(var);
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(owned) reduction(|:invalid)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned) reduction(|:invalid)
    for (int e = 0; e < owned; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double dp = 0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            dp -= (*var.pending_pressure_drop)[conn[i]] / NODES_PER_ELEM;
        const double alpha = var.mat->alpha_biot(e), phi0 = var.mat->phi0(e);
        double eps = (*var.pore_strain)[e] + var.dt * trace((*var.strain_rate)[e])
                   + var.mat->beta_mineral(e) * dp
                   - var.mat->alpha_solid(e) * hydraulic_temperature_change(var, e)
                   - (var.pore_closure_strain ? (*var.pore_closure_strain)[e] : 0);
        if (var.pending_plastic_pore_content && (*var.pending_plastic_pore_content)[e] != 0)
            eps += plastic_pore_strain_increment(phi0,alpha,phi0,eps,
                                                (*var.pending_plastic_pore_content)[e]);
        const double phi = advance_porosity(phi0, alpha, phi0, eps);
        (*var.etmp)[e] = eps;
        if (!biot_porosity_valid(*var.mat, e, phi) || !std::isfinite(eps))
            invalid = 1;
        if (var.plastic_volume_strain_increment && !std::isfinite((*var.plastic_volume_strain_increment)[e])) invalid = 1;
    }
    if (invalid)
        die(EXIT_RUNTIME_NAN, "Porosity leaves the Biot model range; reduce loading or the physical timestep.");
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(owned)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned)
    for (int e = 0; e < owned; ++e)
    {
        (*var.pore_strain)[e] = (*var.etmp)[e];
        update_structural_porosity(var,e);
        if (var.recoverable_dilation) update_recoverable_dilation(var, e, (*var.pore_closure_strain)[e]);
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel())
        var.mpi->exchange(MpiEntity::Element, {{var.pore_strain->data(),1},
            {var.structural_porosity ? var.structural_porosity->data() : nullptr, var.structural_porosity ? 1 : 0},
            {var.recoverable_dilation ? var.recoverable_dilation->data() : nullptr, var.recoverable_dilation ? 1 : 0}});
#endif
    // In explicit coupling the pressure solve precedes the mechanical step.
    // Preserve this step's contribution until the next pressure solve consumes it.
    if (!hydraulic_strain_form(param)) commit_plastic_pore_content(var);
}

void update_old_mean_stress(const Param& param, const Variables& var, const tensor_t& stress,
                   double_vec& old_mean_stress)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::OldMeanStress, var, 0.0)) return;
#endif
    const int mpi_ee = mpi_element_end(var);
    PROFILE_RANGE(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none) \
                          \
        shared(param, var, stress, old_mean_stress) firstprivate(mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
    for (int e=0; e<mpi_ee; ++e) {
        ConstTensorAccessor s = stress[e];
        old_mean_stress[e] =trace(s)/NDIMS;
    }
}


struct PressureElement {
    double grad[NDIMS][NODES_PER_ELEM];
    double mobility_volume, source, thermal, recovery, exchange, matrix_capacity;
    HydraulicHead head;
};

// Linear thermoporoelastic fluid content (McTigue, 1986), reduced at fixed stress when requested.
#pragma acc routine seq
static double thermal_content_coefficient(const MatProps &mat, int e, bool reduced)
{
    const double alpha = mat.alpha_biot(e), solid = mat.alpha_solid(e);
    const double beta = pore_weighted(mat.phi(e), alpha, mat.alpha_fluid(), solid);
    return reduced ? beta - alpha*hydraulic_mean_stress_compliance(mat,e)*mat.bulkm(e)*solid : beta;
}

// Coefficients held fixed while pressure advances over one mechanical step.
// With partial saturation the element's pore and fluid weights and its
// coupling term go to its scratch slots, which keep them over the substeps.
#pragma acc routine seq
static void pressure_element(const Param &param, const Variables &var, int e,
                             const tensor_t &stress, const double_vec &old_mean_stress,
                             ElemCacheAccessor tr, bool mean_stress, bool fixed_stress_strain,
                             PressureElement &coef)
{
    const double volume = (*var.volume)[e];
    const double alpha = var.mat->alpha_biot(e);
    const bool partial = var.mat->active_retention;
    coef.mobility_volume = hydraulic_mobility(*var.mat, e) * volume;
    if (partial) {
        // Use the same pore weights here and in advance_content().
        double pores = 0;
        for (int m = 0; m < var.mat->nmat; ++m)
            pores += var.mat->pore_weight(e, m);
        tr[pore_volume_weight_index] = pores > 0 ? volume * var.mat->phi(e) / (NODES_PER_ELEM * pores) : 0;
        if (var.mat->saturation_weighted_storage)
            tr[fluid_storage_weight_index] = pores > 0 ? volume * hydraulic_fluid_storage(*var.mat, e, var.mat->phi0(e)) / (NODES_PER_ELEM * pores) : 0;
    }
    coef.head = hydraulic_head(param, var, e);
    coef.exchange = var.matrix_pressure ? var.mat->exchange(e) : 0;
    coef.matrix_capacity = var.matrix_pressure ? var.mat->matrix_capacity(e) : 0;
    const double loss = var.pore_closure_strain
        ? recovered_porosity(var.mat->phi0(e),alpha,var.mat->phi(e),(*var.pore_closure_strain)[e]) : 0;
    coef.recovery = loss*volume/(NODES_PER_ELEM*var.dt);
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    coef.thermal = param.control.has_thermal_pressurization && var.old_temperature
        ? thermal_content_coefficient(*var.mat, e, !feedback || mean_stress) *
          hydraulic_temperature_change(var, e) * volume / (NODES_PER_ELEM * var.dt) : 0;
    coef.source = 0;
    if (mean_stress) {
        const double change = trace(stress[e])/NDIMS - old_mean_stress[e];
        const double compliance = hydraulic_mean_stress_compliance(*var.mat, e);
        coef.source = alpha * change * compliance * volume / NODES_PER_ELEM / var.dt;
    } else if (param.control.has_poroelastic_pressure_feedback) {
        // Match the volume rate used by the anti-locking constitutive update.
        coef.source = alpha * (*var.edvoldt)[e] * volume / NODES_PER_ELEM;
        if (var.pending_plastic_pore_content)
            coef.source += (*var.pending_plastic_pore_content)[e] * volume / (NODES_PER_ELEM * var.dt);
    }
    if (fixed_stress_strain) {
        const double buffer = hydraulic_fixed_stress_lag(*var.mat, e) * tr[pressure_increment_index] * volume /
                              (NODES_PER_ELEM * var.dt);
        if (partial) tr[pressure_coupling_index] = buffer;
        else coef.source -= buffer;
    } else if (has_bishop_correction(param, var)) {
        tr[pressure_coupling_index] = hydraulic_fixed_stress_lag(*var.mat, e);
    }
    get_shape_gradients(var, e, coef.grad);
}

struct FluxFacet {
    int side, element, facet;
    double area;
};

// noinline for nvc++ 26.5: when a routine inlined into a compute region guards a
// dereference of a pointer parameter with if (p) and the call passes a null
// constant, as both callees do for an output nobody asked for, the region maps
// it with an implicit copy at an undefined host address and the launch faults.
// A definition without the inline keyword keeps the fault; noinline removes it.
#pragma acc routine seq
__attribute__((noinline)) static double node_relative_permeability(const SaturationLaw &r, double p, double *se)
{
    return relative_permeability(r, p, se);
}

#pragma acc routine seq
__attribute__((noinline)) static double table_relative_permeability(const MatProps &mat, int e,
                                                                   ConstConnAccessor conn, const TableLaws &laws,
                                                                   double *se_mean)
{
    return element_mean_relative_permeability(mat, e, conn, laws, se_mean);
}

struct PressureSources {
    HydraulicBoundaryValues boundary;
    PointSourceBalance points;
    double well_ratio, element_source, matrix_exchange;
};

static PressureSources assemble_pressure_sources(const Param &param, const Variables &var,
                                                const double_vec &ppressure, elem_cache &tmp_result,
                                                const tensor_t &stress, const double_vec &old_mean_stress,
                                                double dt, double start, double stop, const PressureElement *prepared,
                                                const double *kr_table, const double *se_table)
{
    // Keep the async reductions on local scalars until the flux assembly needs the rows.
    double source = 0, exchanged = 0;
    const bool has_partial_saturation = var.mat->active_retention;
    const bool weighted_storage = has_partial_saturation && var.mat->saturation_weighted_storage;
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const bool fixed_stress_strain = fixed_stress_strain_source(param);
    const bool mean_stress = hydraulic_mean_stress_source(param);
    const bool bishop_term = !fixed_stress_strain && has_bishop_correction(param, var);
    const int mpi_ee = mpi_element_end(var);
    const int nmat = var.mat->nmat;

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ppressure, tmp_result, stress, old_mean_stress, param) \
        firstprivate(dt, fixed_stress_strain, mean_stress, mpi_ee, prepared, has_partial_saturation, weighted_storage, bishop_term, feedback, kr_table, se_table, nmat) reduction(+:source, exchanged) if(sums_in_parallel())
#endif
    #pragma acc parallel loop if(sums_in_parallel() && des_acc_offload_enabled()) gang vector deviceptr(prepared, kr_table, se_table) firstprivate(dt, fixed_stress_strain, mean_stress, mpi_ee, has_partial_saturation, weighted_storage, bishop_term, feedback, nmat) reduction(+:source, exchanged) async
    for (int e = 0; e < mpi_ee; e++) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ElemCacheAccessor tr = tmp_result[e];
        if (!hydraulic_element(*var.mat, e)) {
            for (int i = 0; i < NODES_PER_ELEM; ++i) tr[i] = 0;
            if (has_partial_saturation) tr[pore_volume_weight_index] = 0;
            if (weighted_storage) tr[fluid_storage_weight_index] = 0;
            continue;
        }
        PressureElement local;
        if (!prepared)
            pressure_element(param, var, e, stress, old_mean_stress,
                             tmp_result[e], mean_stress, fixed_stress_strain, local);
        const PressureElement &coef = prepared ? prepared[e] : local;
        double pe = coef.source;
        double kv_pressure = coef.mobility_volume;
        if (has_partial_saturation) {
            double chi = 1;
            const double kr = table_relative_permeability(*var.mat, e, conn,
                                                          TableLaws{kr_table, se_table, nmat},
                                                          feedback ? &chi : nullptr);
            const double volume = (*var.volume)[e];
            kv_pressure = hydraulic_mobility(*var.mat, e) * kr * volume;
            if (chi != 1) pe *= chi;
            if (fixed_stress_strain)
                pe -= tr[pressure_coupling_index];
            else if (bishop_term) {
                const double correction = chi * tr[equivalent_pressure_increment_index] - tr[pressure_increment_index];
                if (correction != 0)
                    pe += tr[pressure_coupling_index] * correction * volume / NODES_PER_ELEM / var.dt;
            }
        }
        if (param.control.has_thermal_pressurization && var.old_temperature) pe -= coef.thermal;
        if (var.pore_closure_strain) pe -= coef.recovery;
        source += pe * NODES_PER_ELEM * dt;
        if (var.matrix_pressure) {
            double pressure = 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) pressure += ppressure[conn[j]] / NODES_PER_ELEM;
            const double h = coef.exchange, capacity = coef.matrix_capacity;
            if (h > 0) {
                const double q = h * (pressure - (*var.matrix_pressure)[e]);
                (*var.matrix_pressure)[e] += dt*q/capacity;
                exchanged += dt*q*(*var.volume)[e];
                pe += q*(*var.volume)[e]/NODES_PER_ELEM;
            }
        }
        double drive[NDIMS], flux[NDIMS] = {};
        hydraulic_drive(var, ppressure, e, coef.grad, coef.head, drive);
        var.mat->permeability_shape_at(e).apply(drive, kv_pressure, flux);
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            tr[i] = pe;
            for (int d = 0; d < NDIMS; ++d) tr[i] += coef.grad[d][i] * flux[d];
        }
    }

    // Ghost elements take their rows, and the pore and fluid weights that the
    // node update reads, from the ranks that own them; the boundary flux below
    // is added afterwards to every local facet, so each owned node receives
    // each facet once.
    const int synced = !has_partial_saturation ? NODES_PER_ELEM
                     : weighted_storage ? fluid_storage_weight_index + 1 : pore_volume_weight_index + 1;
    mpi_sync(var, tmp_result, MpiEntity::Element, synced);

    // Use the same signed supply rate for both source types over the substep.
    PointSourceBalance points;
    if (param.fluid_point_sources.enabled)
        assemble_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,start,stop,
                               *var.fluid_point_source,&points);
    const double well_ratio = well_period_mean(param.bc, var.time, start, stop);
    const auto boundary = hydraulic_boundary_values(param, var, start, stop);
    #pragma acc wait
    return {boundary, points, well_ratio, source, exchanged};
}

static double add_prescribed_flux(const Param &param, const Variables &var, elem_cache &tmp_result,
                                  const HydraulicBoundaryValues &boundary_value, double dt,
                                  const PressureElement *prepared, const std::vector<FluxFacet> &facets)
{
    const int mpi_ee = mpi_element_end(var);
    double prescribed_flux = 0;
    auto add_flux = [&](int side, int e, int f, const int *, double area) {
        const double q = boundary_value.value[side] * area;
        if (e < mpi_ee) prescribed_flux += q * dt;
        for (int k = 0; k < NODES_PER_FACET; ++k)
            tmp_result[e][NODE_OF_FACET[f][k]] += q / NODES_PER_FACET;
    };
    if (prepared) {
        for (const FluxFacet &face : facets)
            add_flux(face.side, face.element, face.facet, nullptr, face.area);
    } else {
        flux_facets(param.bc, var, add_flux);
    }
    return prescribed_flux;
}

// Use the same absolute row sum as pressure_step_limit. A simplex may
// keep its flux for two ticks if its own lumped storage covers both.
#pragma acc routine seq
static bool needs_fine_pressure_step(const Param &param, const Variables &var, int e,
                                     const PressureElement &coef, double interval)
{
    const double storage = hydraulic_storage(param, *var.mat, e) * (*var.volume)[e] / NODES_PER_ELEM;
    const auto shape = var.mat->permeability_shape_at(e);
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        if (interval * coef.mobility_volume * shape.row_sum(coef.grad, i) > storage)
            return true;
    return false;
}

struct PressureSubsteps {
    std::unique_ptr<PressureElement[]> coefficients;
    std::vector<FluxFacet> flux_facets;
    std::unique_ptr<int[]> fine_elements;
    int fine_count = 0;
};

static void prepare_pressure_substeps(const Param &param, const Variables &var,
                                      const tensor_t &stress, const double_vec &old_stress,
                                      elem_cache &work, double dt, int steps, PressureSubsteps &plan)
{
    const int nelem = mpi_element_end(var);
    plan.coefficients.reset(new PressureElement[nelem]);
    PressureElement *prepared = plan.coefficients.get();
    // Retention and dual-porosity exchange evolve within a tick. Keep their
    // global quadrature until both can share the same local content update.
    if (param.control.has_local_time_stepping && !var.mat->active_retention && !var.matrix_pressure)
        plan.fine_elements.reset(new int[std::size_t(nelem) + 1]);
    int *fine = plan.fine_elements.get();
    // Count into the tail of the optional work list. The global path needs
    // neither a device counter nor a host barrier after coefficient setup.
    int *count = fine ? fine + nelem : nullptr;
    if (count) *count = 0;
    const bool mean_stress = hydraulic_mean_stress_source(param);
    const bool fixed_stress_strain = fixed_stress_strain_source(param);
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var,stress,old_stress,work) \
        firstprivate(prepared,nelem,mean_stress,fixed_stress_strain,fine,count,dt)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(prepared,fine,count) \
        firstprivate(nelem,mean_stress,fixed_stress_strain,dt) async
    for (int e = 0; e < nelem; ++e) {
        if (!hydraulic_element(*var.mat, e)) continue;
        pressure_element(param, var, e, stress, old_stress, work[e],
                         mean_stress, fixed_stress_strain, prepared[e]);
        if (fine && needs_fine_pressure_step(param, var, e, prepared[e], 2*dt)) {
            int index;
#ifdef ACC
            #pragma acc atomic capture
#else
            #pragma omp atomic capture
#endif
            index = (*count)++;
            fine[index] = e;
        }
    }
    flux_facets(param.bc, var, [&](int side_id, int e, int f, const int *, double area) {
        plan.flux_facets.push_back({side_id,e,f,area});
    });
    if (!fine) return;
    #pragma acc wait
    plan.fine_count = *count;
    if (param.debug.dt && mpi_reports(var))
        std::printf("  Local Darcy pairs at step %d: %d, fine elements %d/%d on reporting rank\n",
                    var.steps, steps/2, plan.fine_count, nelem);
}

// Only the pressure gradient changes between the two ticks. Updating the
// whole simplex row retains equal and opposite transfers, including across
// MPI boundaries. Gravity, strain and prescribed flux stay in the first row.
static void refresh_fine_pressure_fluxes(const Variables &var, const PressureSubsteps &plan,
                                         double_vec &change,
                                         elem_cache &rows)
{
    mpi_sync(var, change, MpiEntity::Node);
    const auto *prepared = plan.coefficients.get();
    const int *fine = plan.fine_elements.get();
    const int count = plan.fine_count;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, change, rows) firstprivate(fine, count, prepared)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(fine, prepared) firstprivate(count)
    for (int j = 0; j < count; ++j) {
        const int e = fine[j];
        const PressureElement &coef = prepared[e];
        double drive[NDIMS], flux[NDIMS] = {};
        hydraulic_drive(var, change, e, coef.grad, HydraulicHead{}, drive);
        var.mat->permeability_shape_at(e).apply(drive, coef.mobility_volume, flux);
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int d = 0; d < NDIMS; ++d)
                rows[e][i] += coef.grad[d][i] * flux[d];
    }
    mpi_sync(var, rows, MpiEntity::Element, NODES_PER_ELEM);
}

static void advance_pressure_nodes(const Param &param, const Variables &var, double_vec &ppressure,
                                   double_vec &pending_pressure_drop, double_vec &tdot, elem_cache &tmp_result,
                                   double dt, double well_ratio, const HydraulicBoundaryValues &boundary_value,
                                   PressureFaces faces, const uint *porous_tags,
                                   double *wave_storage, double &stored_volume, double &well_volume, double &boundary_volume,
                                   bool save_pressure_change = false)
{
    // Preserve the element exchange and the imposed boundary flux in the nodal sums.
    double stored = 0, wells = 0, boundary = 0;
    const int mpi_ne = mpi_node_end(var);
    const bool has_partial_saturation = var.mat->active_retention;
    const bool has_wells = param.bc.num_wells > 0;
    const bool has_points = param.fluid_point_sources.enabled;
    int invalid = 0, bad_source_storage = 0;

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, tdot, ppressure, pending_pressure_drop, tmp_result) \
        firstprivate(save_pressure_change, has_wells, has_points, well_ratio, boundary_value, dt, has_partial_saturation, mpi_ne, porous_tags, faces, wave_storage) \
        reduction(+:stored, wells, boundary) reduction(|:invalid, bad_source_storage) if(sums_in_parallel())
#endif
    #pragma acc parallel loop if(sums_in_parallel() && des_acc_offload_enabled()) gang vector copyin(boundary_value) \
        reduction(+:stored, wells, boundary) reduction(|:invalid, bad_source_storage) \
        firstprivate(save_pressure_change, has_points, mpi_ne, faces) deviceptr(porous_tags,wave_storage)
    for (int n = 0; n < mpi_ne; n++) {
        tdot[n] = 0.0;
        {
            const int npatch = var.support.size(n);
            const int* patch = var.support.patch(n);
            const int* lpatch = var.support.local(n);
            for (int k = 0; k < npatch; ++k)
                tdot[n] += tmp_result[patch[k]][lpatch[k]];
        }
        const double well_rate = has_wells ? well_ratio * (*var.fluid_source)[n] : 0;
        if (has_wells) tdot[n] -= well_rate;
        const double point_rate = has_points ? (*var.fluid_point_source)[n] : 0;
        if (has_points) tdot[n] -= point_rate;
        const double content_rate = tdot[n];

        const double p0 = ppressure[n], mass = (*var.nodal_pressure_storage)[n];
        bad_source_storage |= (point_rate != 0 || well_rate != 0) && !(mass > 0 && std::isfinite(mass));
        if (wave_storage) wave_storage[n] = 0.;
        if (mass == 0) {
            ppressure[n] = pending_pressure_drop[n] = tdot[n] = 0;
            continue;
        }
        const int side = pressure_boundary(n, var, faces, porous_tags);
        double increment = 0, pressure = p0;
        if (side < 0 && mass > 0) {
            increment = content_rate * dt / mass;
            pressure -= increment;
        } else if (prescribed_pressure(faces, side, boundary_value, (*var.coord)[n][NDIMS-1], pressure)) {
            invalid |= !std::isfinite(pressure);
            increment = p0 - pressure;
        }
        double change = -mass * increment;

        double retention_slope = 0.;
        if (has_partial_saturation) {
            // Below the patch's saturation threshold the content, not the
            // pressure, is advanced; saturated nodes keep the line above.
            const PorePatch pore = {*var.mat, tmp_result,
                                    var.support.patch(n), var.support.size(n)};
            const double p_sat = patch_p_sat(pore);
            if (std::min(p0, pressure) < p_sat) {
                if (side < 0 && mass > 0) {
                    pressure = advance_content(pore, mass, p0, -(content_rate * dt), invalid, p_sat);
                    increment = p0 - pressure;
                }
                change = content_change(pore, mass, p0, pressure);
            }
            if (wave_storage && side < 0 && pressure < p_sat)
                pore_content(pore,pressure,&retention_slope);
            invalid |= !(std::isfinite(pressure) && std::isfinite(change));
        }
        if (wave_storage && side < 0) wave_storage[n] = mass+retention_slope;
        ppressure[n] = pressure;
        pending_pressure_drop[n] += increment;
        stored += change;
        if (has_wells) wells -= well_rate * dt;
        if (has_points) wells -= point_rate*dt;
        if (side >= 0) boundary += change + content_rate*dt;
        // Reuse the rate scratch for the pressure increment consumed by the
        // following fine-element flux refresh.
        if (save_pressure_change) tdot[n] = pressure - p0;

    }

    #pragma acc wait
    stored_volume += stored;
    well_volume += wells;
    boundary_volume += boundary;
    if (bad_source_storage)
        die(EXIT_RUNTIME_LOOKUP, "A fluid source reaches a node with invalid hydraulic storage.");
    if ((has_partial_saturation || boundary_value.hydrostatic) && mpi_any(var, invalid))
        die_together(EXIT_RUNTIME_NAN, "Invalid hydraulic content update or hydrostatic face pressure.");
}

static void pressure_step(const Param &param, const Variables &var, double_vec &ppressure,
                          double_vec &pending_pressure_drop, double_vec &tdot, elem_cache &tmp_result,
                          const tensor_t &stress, const double_vec &old_mean_stress,
                          double dt, double start, double stop, PressureFaces faces,
                          const PressureSubsteps &plan, const uint *porous_tags, double *law_table,
                          bool pair, bool refresh_fine)
{
    PROFILE_RANGE(__FUNCTION__);

    const bool has_partial_saturation = var.mat->active_retention;
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const int nmat = var.mat->nmat, nnode = var.nnode;
    double *const kr_table = law_table;
    double *const se_table = law_table && feedback ? law_table + std::size_t(nnode) * nmat : nullptr;

    if (has_partial_saturation) {
        // Each material's kr, and Se with pressure feedback, at every node of
        // the local mesh, evaluated once per substep for all of its elements.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, ppressure) firstprivate(kr_table, se_table, nmat, nnode)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(kr_table, se_table) firstprivate(nmat, nnode) async
        for (int n = 0; n < nnode; ++n) {
            for (int m = 0; m < nmat; ++m) {
                const int i = n * nmat + m;
                kr_table[i] = var.mat->porous_material(m)
                    ? node_relative_permeability(var.mat->saturation_law(m), ppressure[n],
                                                 se_table ? se_table + i : nullptr)
                    : 1;
            }
        }
    }

    const auto *prepared = plan.coefficients.get();
    auto sources = assemble_pressure_sources(param, var, ppressure, tmp_result, stress, old_mean_stress,
                                             dt, start, stop, prepared, kr_table, se_table);
    const double prescribed_flux = add_prescribed_flux(param, var, tmp_result, sources.boundary, dt, prepared, plan.flux_facets);
    double stored = sources.matrix_exchange, wells = 0, boundary = -prescribed_flux;
    // The pressure update still owns the boundary tags and retention weights.
    double *wave_storage = stop == 0 && var.local_step.needs_pressure_tangent()
        ? var.local_step.linear_pressure_storage.data() : nullptr;
    advance_pressure_nodes(param, var, ppressure, pending_pressure_drop, tdot, tmp_result, dt, sources.well_ratio,
                           sources.boundary, faces, porous_tags, pair ? nullptr : wave_storage,
                           stored, wells, boundary, pair);
    if (pair) {
        if (refresh_fine) refresh_fine_pressure_fluxes(var, plan, tdot, tmp_result);
        boundary -= prescribed_flux;
        sources.element_source *= 2;
        advance_pressure_nodes(param, var, ppressure, pending_pressure_drop, tdot, tmp_result, dt, sources.well_ratio,
                               sources.boundary, faces, porous_tags, wave_storage, stored, wells, boundary);
    }

    const bool has_points = param.fluid_point_sources.enabled;
    double source = sources.element_source;
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        double sums[] = {stored, source, wells, boundary, static_cast<double>(sources.points.assembled)};
        var.mpi->sum(sums, has_points ? 5 : 4);
        stored = sums[0]; source = sums[1]; wells = sums[2]; boundary = sums[3];
        sources.points.assembled = sums[4];
    }
#endif
    if (has_points) sources.points.check();
    if (var.fluid_balance) {
        const double value[] = {stored, source, wells, boundary, stored + source + wells - boundary};
        for (int i = 0; i < 5; ++i) (*var.fluid_balance)[i] += value[i];
    }
}


static double pressure_step_limit(const Param &param, const Variables &var, elem_cache &work)
{
    // Gershgorin bound on the lumped operator, including rotated tensors.
    // Reuse assembly scratch; no pressure or material history is copied.
    // These kernels run off the async queue: let it finish with work and the
    // masses first.
    #pragma acc wait
    double limit = std::numeric_limits<double>::max();
    const int mpi_ee = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, work) firstprivate(mpi_ee) reduction(min:limit)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ee) reduction(min:limit)
    for (int e = 0; e < mpi_ee; ++e) {
        if (!hydraulic_element(*var.mat, e)) {
            for (int i = 0; i < NODES_PER_ELEM; ++i) work[e][i] = 0;
            continue;
        }
        double g[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, g);
        const double kv = hydraulic_mobility(*var.mat, e) * (*var.volume)[e];
        const double exchange = var.matrix_pressure ? var.mat->exchange(e) : 0;
        // Each exchange row includes the mobile and matrix pressures with
        // opposite signs. Bound the full row so the difference decays.
        if (exchange > 0) limit = std::min(limit, var.mat->matrix_capacity(e)/(2*exchange));
        const double matrix_row = 2*exchange*(*var.volume)[e]/NODES_PER_ELEM;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            work[e][i] = kv * var.mat->permeability_shape_at(e).row_sum(g, i) + matrix_row;
    }
    mpi_sync(var, work, MpiEntity::Element, NODES_PER_ELEM);
    const double nodal = nodal_step_limit(var, work, *var.nodal_pressure_storage, limit);
    if (!var.mat->active_retention || !var.mat->saturation_weighted_storage) return nodal;
    // The content slope of a node is at least its nodal_pressure_storage times the smallest
    // storage floor ratio of its elements, so that ratio scales the bound.
    double ratio = 1;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var) firstprivate(mpi_ee) reduction(min:ratio)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ee) reduction(min:ratio)
    for (int e = 0; e < mpi_ee; ++e) {
        if (hydraulic_element(*var.mat, e))
            ratio = std::min(ratio, hydraulic_storage_floor_ratio(param, *var.mat, e));
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->minimum(&ratio, 1);
#endif
    if (!(ratio > 0))
        die_together(EXIT_CONFIG_VALUE, "Saturation-weighted fluid storage needs a positive storage at residual saturation.");
    return nodal * ratio;
}

void update_pore_pressure(const Param &param, const Variables &var,
                         double_vec &p, double_vec &dp, double_vec &rate,
                         elem_cache &work, const tensor_t &stress, const double_vec &old_stress)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PorePressure, var, 0.0)) return;
#endif
    if (var.hydro_step_limit == 0)
        var.hydro_step_limit = pressure_step_limit(param, var, work);
    // Before the pending increment is cleared below.
    if (has_bishop_correction(param, var) || fixed_stress_strain_source(param))
        pressure_increments(var, p, dp, work);
    const double limit = var.hydro_step_limit;
    #pragma acc wait
    std::fill(dp.begin(), dp.end(), 0.0);
    const int steps = explicit_substeps(var.dt, limit,
        "Hydraulic timestep needs too many explicit substeps; reduce fixed_dt.");
    if (param.control.hydraulic_dt_multiplier != 1 && param.debug.dt && mpi_reports(var))
        std::printf("  Hydraulic substeps at step %d: %d\n", var.steps, steps);
    const double dt = var.dt / steps;
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    PressureSubsteps plan;
    // Per-node table of pressure_step(): kr, then Se with pressure feedback.
    std::unique_ptr<double[]> law_table;
    if (var.mat->active_retention)
        law_table.reset(new double[std::size_t(var.nnode) * var.mat->nmat *
                                   (param.control.has_poroelastic_pressure_feedback ? 2 : 1)]);
    if (steps > 1)
        prepare_pressure_substeps(param, var, stress, old_stress, work, dt, steps, plan);
    // Fine elements are rank-local. Make the refresh branch common before
    // entering its two MPI halo exchanges.
    const bool refresh_fine = plan.fine_elements && mpi_any(var, plan.fine_count > 0);
    if (var.fluid_balance) std::fill(var.fluid_balance->begin(), var.fluid_balance->end(), 0.0);
    // Offsets from the accepted end time retain the substep width at late times.
    double start = -var.dt;
    for (int i = 0; i < steps; ) {
        const bool pair = plan.fine_elements && i+1 < steps;
        // Each substep reads its neighbours' ghost pressures; the dispatcher exchanges the last.
        if (i > 0) mpi_sync(var, p, MpiEntity::Node);
        i += pair ? 2 : 1;
        const double stop = -(steps - i)*dt;
        pressure_step(param, var, p, dp, rate, work, stress, old_stress, dt, start, stop, faces,
                      plan, porous_tags, law_table.get(), pair, refresh_fine);
        start = stop;
    }
    if (!var.pore_strain || hydraulic_strain_form(param)) commit_plastic_pore_content(var);
}


namespace {

struct CompensatedSum {
    double sum = 0, correction = 0;

    #pragma acc routine seq
    void add(double value)
    {
        const double term = value - correction;
        // Keep Kahan's rounding steps ordered with fast-math builds.
        const volatile double next = sum + term;
        const volatile double added = next - sum;
        correction = added - term;
        sum = next;
    }
};

enum FluidReference { fluid_phi, fluid_pressure, fluid_temperature, fluid_volume,
                      fluid_log_volume, fluid_pore_strain, fluid_recovery, fluid_pore_motion,
                      fluid_shear_motion };

#pragma acc routine seq
bool valid_fluid(const MatProps &mat, int e, const FluidState &state)
{
    // The Biot bound applies to the host. Corner openings have their own
    // constituent bound and need not equal their element mean.
    return ((state.porosity > 0 && state.porosity < 1 && (mat.evolving_frame() || state.porosity <= mat.existing_biot(e))) ||
            (state.porosity == 0 && (mat.phi0(e) == 0 || mat.evolving_frame()))) &&
           state.water_fraction >= 0 && std::isfinite(state.water_fraction) &&
           state.density > 0 && std::isfinite(state.density) && state.pressure_slope >= 0 &&
           std::isfinite(state.pressure_slope) && std::isfinite(state.temperature_slope);
}

FluidState remap_fluid_state(const Variables &var, int e, int n, double pressure, double p, double t)
{
    // Preserve the complete nodal storage state on the donor mesh. Only
    // an inlet with a different pressure needs a new constitutive evaluation.
    const auto state = pressure == (*var.ppressure)[n] ? nodal_fluid_state(var,e,n,p,t) :
        fluid_state(*var.mat,e,pressure,(*var.temperature)[n],
                    var.fluid_reference_temperature,var.mat->phi(e),p,t);
    if (!valid_fluid(*var.mat,e,state)) die(EXIT_RUNTIME_NAN,"Invalid fluid remap state.");
    return state;
}

double period_peak(const double_vec &time, const double_vec &ratio, double origin, double a, double b)
{
    double peak = std::max(std::fabs(period_mean(time,ratio,origin,a,a)),std::fabs(period_mean(time,ratio,origin,b,b)));
    for (std::size_t i = 0; i < time.size(); ++i)
        if (time[i]-origin >= a && time[i]-origin <= b) peak = std::max(peak,std::fabs(ratio[i]));
    return peak;
}

struct FluidSource {
    const Param &param;
    const Variables &var;
    double_vec &mass, &heat;
    bool bound;
};

void fluid_point_source(int point, int n, double volume_rate, void *context)
{
    auto &source = *static_cast<FluidSource *>(context);
    const auto &var = source.var;
    const double t = volume_rate > 0 && !source.param.fluid_point_sources.temperature.empty() ?
        source.param.fluid_point_sources.temperature[point] : (*var.temperature)[n];
    const double rate = volume_rate*fluid_density(*var.mat,(*var.ppressure)[n],t,
                                                 var.fluid_reference_temperature);
    source.mass[n] += source.bound ? std::fabs(rate) : rate;
    if (!source.heat.empty()) {
        const double heat = var.mat->cp_fluid()*t*rate;
        source.heat[n] += source.bound ? std::fabs(heat) : heat;
    }
}

} // namespace

namespace {
// The gas phase is vented. Only filled corners carry a liquid pressure.
#pragma acc routine seq
double filled_mean(const Variables &var, int e, const double_vec &field)
{
    double value = 0;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = (*var.connectivity)[e][j];
        if ((*var.water_saturation_in_new_pores)[n] == 1) value += field[n]/NODES_PER_ELEM;
    }
    return value;
}

#pragma acc routine seq
MatProps::StoragePoint opening_path(const MatProps &mat, int e, double pore, double plastic, double elastic,
                                    MatProps::OpeningCoordinate *anchor = nullptr)
{
    if (pore == 0 && plastic <= 0) return {0,0};
    const auto frame = mat.pore_frame(e);
    const double trial = plastic == 0 ? pore : advance_porosity(pore,frame.plastic,pore,plastic);
    if (trial == 0) return {0,0};
    return mat.opened_state(e,trial,elastic,anchor);
}

// P1 mass lumping samples the same initially intact constituent at each
// corner. Trapped liquid can hold a compacting pore open through dp.
#pragma acc routine seq
double opened_volume(const Variables &var, int e, int i, double fraction, double dilation,
                     double pressure_change, double temperature_change, double &slope,
                     MatProps::OpeningCoordinate *origin = nullptr)
{
    slope = 0;
    const double old = (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i];
    if (fraction == 0) return old;
    const auto frame = var.mat->pore_frame(e);
    if (!frame.weight) return 0;
    // Total dilation already includes the plastic strain. Only the remainder
    // loads the elastic frame after the plastic change in pore volume.
    const double plastic = fraction*(*var.plastic_volume_strain_increment)[e];
    double strain = fraction*dilation-plastic+frame.beta*pressure_change;
    if (temperature_change != 0) strain -= var.mat->alpha_solid(e)*temperature_change;
    const auto s = opening_path(*var.mat,e,old,plastic,strain,origin);
    slope = s.coupling-s.phi;
    return s.phi;
}

// Fluid mass of node n's patch at pressure p and temperature t, with its
// pressure and (optional) temperature slopes, or NaN for an invalid state.
// Fraction scales the element's accepted volume and pore-structure changes.
template <bool project = false, class Reference>
double patch_fluid_content(const Variables &var, const Reference &reference, int n, double p,
                           double t, double fraction, double &slope, double *thermal_slope,
                           const double_vec *initial_p = nullptr, double delta_t = 0, double fill = -1, double *held = nullptr,
                           MatProps::OpeningCoordinate *origin = nullptr)
{
    double value = 0, capacity = 0, support = 0;
    if (held) *held = 0;
    slope = 0;
    if (thermal_slope) *thermal_slope = 0;
    const int *patch = var.support.patch(n);
    // Retention depends on the rock, but all wet corners share one density.
    int previous = -1;
    RetentionPoint point{};
    double density = 0;
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k];
        // With no host pores a closed corner contributes neither water nor
        // tangent. Keep the first positive increment in the same inverse.
        const bool no_host = var.new_porosity_at_vertex && var.mat->phi0(e) == 0;
        if (no_host && (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+var.support.local(n)[k]] == 0 &&
            (fraction == 0 || (*var.plastic_volume_strain_increment)[e] <= 0)) continue;
        if (density == 0) {
            density = fluid_density(*var.mat,p,t,var.fluid_reference_temperature);
            if (!(density > 0 && std::isfinite(density))) return std::numeric_limits<double>::quiet_NaN();
        }
        const auto r = reference[e];
        if (var.mat->active_retention && p < 0) {
            const int m = var.mat->fluid_material(e);
            if (m >= 0 && m != previous) {
                point = retention_point(*var.mat,m,p);
                previous = m;
            }
        }
        const double weight = r[fluid_volume]*portable::exp(fraction*r[fluid_log_volume])/NODES_PER_ELEM;
        FluidState state{};
        if (no_host) {
            state.density = density;
        } else {
            state = fluid_state_at_density(*var.mat,e,p,t,density,r[fluid_phi],
                r[fluid_pressure],r[fluid_temperature],fraction*r[fluid_pore_motion],fraction*r[fluid_recovery],
                r[fluid_pore_strain],previous >= 0 ? &point : nullptr);
            if (!valid_fluid(*var.mat,e,state)) return std::numeric_limits<double>::quiet_NaN();
        }
        if (project) {
            // Use the occupied support of this corner, not the element
            // average opening. Zero-volume corners were skipped above.
            support += weight;
            capacity += weight*state.pressure_slope/state.density;
        }
        if (var.mat->has_opening_material_fraction(e)) {
            const double sat = fill < 0 ? (*var.water_saturation_in_new_pores)[n] : fill;
            const double p0 = initial_p && (*var.water_saturation_in_new_pores)[n] == 1 ? (*initial_p)[n] : 0;
            double derivative;
            const double pore = opened_volume(var,e,var.support.local(n)[k],fraction,
                                              r[fluid_log_volume]+r[fluid_shear_motion],
                                              sat == 1 ? p-p0 : 0,delta_t,derivative,
                                              origin ? origin+k : nullptr);
            value += weight*state.density*sat*pore;
            if (project && pore > 0)
                capacity += weight*pore_weighted(pore,var.mat->opened_biot(e,pore),
                                                 var.mat->beta_fluid(),var.mat->pore_frame(e).beta);
            // The timestep uses the saturated tangent at an advancing front.
            // The pressure inverse differentiates only the occupied space.
            const double active = fill < 0 ? 1 : sat;
            slope += weight*state.density*active*(derivative*var.mat->pore_frame(e).beta+var.mat->beta_fluid()*pore);
            if (thermal_slope)
                *thermal_slope -= weight*state.density*sat*(derivative*var.mat->alpha_solid(e)+var.mat->alpha_fluid()*pore);
        }
        if (no_host) continue;
        value += weight*state.density*state.water_fraction;
        if (held) *held += weight*state.density*state.water_fraction;
        slope += weight*state.pressure_slope;
        if (thermal_slope) *thermal_slope += weight*state.temperature_slope;
    }
    // The finite-density inverse uses storage_slope. Between begin() and
    // the next mass assembly the linear solver can lend its storage array.
    if (project) predictor_storage(var,n) = support > 0 ? capacity/support : 0;
    return value;
}

// FluidReference rows of the current state, without volume or recovery change.
struct CurrentReference
{
    const Param &param;
    const Variables &var;
    const elem_cache *accepted = nullptr;
    #pragma acc routine seq
    std::array<double,fluid_shear_motion+1> operator[](int e) const
    {
        double p, t;
        if (accepted) {
            p = (*accepted)[e][fluid_pressure];
            t = (*accepted)[e][fluid_temperature];
        } else fluid_means(var,e,p,t);
        return {var.mat->existing_porosity(e),p,t,effective_fluid_volume(param,var,e),0,(*var.pore_strain)[e],0,0,0};
    }
};

double current_fluid_content(const Param &param, const Variables &var, int n, double pressure,
                             double temperature, double &mp, double &mt)
{
    return patch_fluid_content(var,CurrentReference{param,var},n,pressure,temperature,0,mp,&mt);
}

// The converged residual already evaluated both quantities at the
// accepted pressure. The lag term belongs only to the pressure solve.
struct PatchStorage {
    double mass, slope;
};

#pragma acc routine seq
template <class Reference>
static inline bool fill_at_vent_pressure(const Variables &var, const Reference &reference,
                                        int n, double fraction, double liquid, double t,
                                        const double_vec *initial_p, double delta_t, double &fill,
                                        PatchStorage *storage, MatProps::OpeningCoordinate *origin)
{
    const int *patch = var.support.patch(n);
    bool vented = false;
    for (int k = 0; k < var.support.size(n) && !vented; ++k)
        vented = var.mat->has_opening_material_fraction(patch[k]);
    if (!vented) return false;
    // At zero gas pressure H is the liquid held in existing pores.
    // Only the local capacity above H admits a continuum of fillings.
    double slope, held;
    const double full = patch_fluid_content(var,reference,n,0,t,fraction,slope,nullptr,initial_p,delta_t,1,&held,origin);
    if (held <= liquid && liquid <= full) {
        fill = full > held ? (liquid-held)/(full-held) : 0;
        if (storage) {
            // At vent pressure both pressure increments vanish, so
            // M = held + fill*(full-held). Keep the conserved mass
            // and the saturated tangent for the front stability bound.
            storage->slope = slope;
            storage->mass = fill == 0 ? held : fill == 1 ? full : liquid;
        }
        return true;
    }
    fill = liquid > full ? 1 : 0;
    return false;
}

#pragma acc routine seq
template <class Reference>
static inline double minimum_patch_pressure(const Variables &var, const Reference &reference,
                                            int n, double fraction, double t, double beta,
                                            double roundoff)
{
    const int *patch = var.support.patch(n);
    // Keep exp itself normal as well as the resulting density. Some math
    // runtimes flush a subnormal exponential before multiplication by rho0.
    // For rho0 >= 1 the exponential itself reaches the floor first.
    const double rho0 = var.mat->rho_fluid_reference();
    const double exponent_floor = portable::log(std::numeric_limits<double>::min())+portable::log(16.0)-
        (rho0 < 1 ? portable::log(rho0) : 0.);
    double lower = exponent_floor;
    if (t != var.fluid_reference_temperature)
        lower += var.mat->alpha_fluid()*(t-var.fluid_reference_temperature);
    lower /= beta;
    // Calibrated frames use the full density bracket at every corner.
    const int bracket_cells = var.mat->evolving_frame() ? 0 : var.support.size(n);
    for (int k = 0; k < bracket_cells; ++k) {
        const int e = patch[k];
        const auto r = reference[e];
        const double alpha = var.mat->existing_biot(e), beta_s = var.mat->beta_mineral(e);
        const double gap = alpha-r[fluid_phi];
        // With incompressible grains, pressure cannot change pore volume.
        if (gap > 0 && beta_s > 0) {
            // Bound the mass bracket at the normal range of the pore
            // fraction, including the log-linear compaction tail.
            const double ref = var.mat->phi0(e);
            const double join = pore_transition(ref,alpha);
            const double pore_limit = biot_pore_strain(ref,alpha,join) +
                (exponent_floor-portable::log(join))*(ref/alpha) - r[fluid_pore_strain] -
                fraction*r[fluid_pore_motion] + fraction*r[fluid_recovery] +
                var.mat->alpha_solid(e)*(t-r[fluid_temperature]);
            lower = std::max(lower, r[fluid_pressure]+(pore_limit+roundoff)/beta_s);
        }
    }
    lower += roundoff*std::max(1.0,std::fabs(lower));
    return lower;
}

#pragma acc routine seq
template <class Residual>
static inline double solve_patch_pressure(const Residual &residual, double guess, double lower,
                                          double reference_pressure, double beta, double tolerance)
{
    double upper = std::max(reference_pressure,lower+std::max(1e4,1e-3/beta));
    // A small pressure correction often satisfies the mass tolerance
    // without evaluating the two remote endpoints of the bracket.
    double first_slope = 0, first_error = 0;
    const bool admissible = guess >= lower;
    if (admissible) {
        first_error = residual(guess,first_slope);
        if (std::isfinite(first_error) && std::fabs(first_error) <= tolerance) return guess;
        double p = guess, error = first_error, tangent = first_slope;
        for (int i = 0; i < 2 && tangent > 0; ++i) {
            const double next = p-error/tangent;
            // Stay within one log-density unit of the initial guess.
            if (!(next > lower && std::fabs(next-guess)*beta < 1.)) break;
            const double previous = error;
            error = residual(next,tangent);
            if (std::isfinite(error) && std::fabs(error) <= tolerance) return next;
            if (!(std::fabs(error) < std::fabs(previous))) break;
            p = next;
        }
    }
    double slope, f = residual(lower,slope);
    if (!std::isfinite(f) || f > tolerance) return std::numeric_limits<double>::quiet_NaN();
    for (int i = 0; i < 100; ++i) {
        f = residual(upper,slope);
        if (!std::isfinite(f) || f >= 0) break;
        // Expand from the reference pressure in log-density units. The
        // lower endpoint can be hundreds of fluid bulk moduli away.
        upper += std::max(1./beta,upper-reference_pressure);
        if (i == 99) return std::numeric_limits<double>::quiet_NaN();
    }
    double p = std::max(lower,std::min(upper,guess));
    for (int i = 0; i < 100; ++i) {
        if (i == 0 && admissible && p == guess) {
            f = first_error;
            slope = first_slope;
        } else {
            f = residual(p,slope);
            if (std::isfinite(f) && std::fabs(f) <= tolerance) return p;
        }
        if (!std::isfinite(f) || f > 0) upper = p;
        else lower = p;
        const double next = slope > 0 ? p-f/slope : lower;
        p = std::isfinite(next) && next > lower && next < upper ? next : lower+.5*(upper-lower);
    }
    return std::numeric_limits<double>::quiet_NaN();
}

#pragma acc routine seq
template <class Reference>
double invert_patch_fluid_mass(const Variables &var, const Reference &reference, int n, double fraction,
                               double value, double guess, double t, double reference_pressure,
                               double reference_mass, double lag, const double_vec *initial_p,
                               double &fill, double delta_t = 0, PatchStorage *storage = nullptr,
                               MatProps::OpeningCoordinate *origin = nullptr)
{
    // At the vent the pressure split still carries lag * (p - p_start).
    if (var.mat->has_opening_material && (*var.water_saturation_in_new_pores)[n] < 1 &&
        fill_at_vent_pressure(var,reference,n,fraction,value+lag*reference_pressure,t,
                              initial_p,delta_t,fill,storage,origin))
        return 0;

    const double beta = var.mat->beta_fluid();
    const double roundoff = 64*std::numeric_limits<double>::epsilon();
    const double lower = minimum_patch_pressure(var,reference,n,fraction,t,beta,roundoff);
    auto residual = [&](double p, double &slope) {
        const double m = patch_fluid_content(var,reference,n,p,t,fraction,slope,nullptr,initial_p,delta_t,fill,nullptr,origin);
        if (storage) *storage = {m,slope};
        slope += lag;
        return m+lag*(p-reference_pressure)-value;
    };
    const double tolerance = roundoff*std::max(std::fabs(value),reference_mass);
    return solve_patch_pressure(residual,guess,lower,reference_pressure,beta,tolerance);
}

double_vec lumped_volume(const Variables &var)
{
    double_vec volume(var.nnode,0);
    for (int e = 0; e < var.nelem; ++e)
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            volume[(*var.connectivity)[e][j]] += (*var.volume)[e]/NODES_PER_ELEM;
    return volume;
}
} // namespace

static double nodal_fluid_mass(const CurrentReference &current, int n)
{
    const auto &var = current.var;
    double mp;
    const double mass = patch_fluid_content(var,current,n,(*var.ppressure)[n],(*var.temperature)[n],0,mp,nullptr);
    if (!(mass >= 0 && std::isfinite(mass))) die(EXIT_RUNTIME_NAN,"Invalid fluid mass.");
    return mass;
}

double nodal_fluid_mass(const Param &param, const Variables &var, int n)
{
    return nodal_fluid_mass(CurrentReference{param,var},n);
}

double restore_host_porosity(const Variables &var, int e, double phi)
{
    const auto &mat = *var.mat;
    const double current = mat.existing_porosity(e);
    if (phi == current) return 0.;
    const double ref = mat.phi0(e), alpha = mat.existing_biot(e);
    // A fixed pore fraction (including zero) has no inverse. Overlap
    // weights and deposited volumes can differ by a few ulps of bulk volume.
    if (phi > 0 && phi < 1 && ref > 0 && ref < alpha && (mat.evolving_frame() || phi < alpha)) {
        const double x = mat.pore_coordinate(e,phi);
        if (std::isfinite(x)) {
            const double actual = mat.host_state(e,x).phi;
            if (std::fabs(actual-phi) <= 64*std::numeric_limits<double>::epsilon()) {
                (*var.pore_strain)[e] = x;
                return 0.;
            }
        }
    }
    const double residual = std::fabs(phi-current);
    if (!(residual <= 64*std::numeric_limits<double>::epsilon()))
        die_error(EXIT_RUNTIME_NAN,"Transferred pore volume is outside the receiving Biot porosity range at element ",
                  e,". Requested ",phi,", current ",current,", reference ",ref,", Biot ",alpha,".");
    return residual;
}

void initialize_fluid_content(const Param &param, Variables &var)
{
    if (!var.fixed_stress_buffer) return;
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::FluidContent, var)) return;
#endif
    #pragma acc wait
#ifdef USEMPI
    // Fixed-mesh fluid volume depends on total strain, which is owned per element.
    if (var.mpi && var.mpi->in_kernel() && !param.control.has_moving_mesh)
        var.mpi->exchange(MpiEntity::Element, {{var.strain->data(),NSTR}});
#endif
    const int owned = mpi_node_end(var);
    std::fill(var.fixed_stress_buffer->begin(), var.fixed_stress_buffer->end(), 0.);
    std::fill(var.pending_temperature->begin(), var.pending_temperature->end(), 0.);
    for (int n = 0; n < owned; ++n) {
        double mass = 0, capacity = 0;
        const int *patch = var.support.patch(n);
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = patch[k];
            double p, t; fluid_means(var,e,p,t);
            const auto state = nodal_fluid_state(var,e,n,p,t);
            if (!valid_fluid(*var.mat,e,state) || !((*var.temperature)[n] > 0))
                die(EXIT_RUNTIME_NAN,"Invalid initial finite-density fluid state.");
            const double solid = effective_fluid_volume(param,var,e)/NODES_PER_ELEM*
                                 (1-state.porosity)*var.mat->rho(e);
            if (!(solid > 0 && std::isfinite(solid) && var.mat->cp(e) >= 0 && std::isfinite(var.mat->cp(e))))
                die(EXIT_RUNTIME_NAN,"Invalid initial solid mass or heat capacity.");
            mass += solid;
            capacity += solid*var.mat->cp(e);
        }
        (*var.solid_mass)[n] = mass;
        (*var.solid_capacity)[n] = capacity;
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel())
        var.mpi->exchange(MpiEntity::Node, {{var.solid_mass->data(),1},{var.solid_capacity->data(),1}});
#endif
}

double_vec hydraulic_reference(const Param &param)
{
    // These quantities define the saved mass/energy representation. Changing
    // a boundary, permeability or timestep must not redefine that inventory.
    double_vec law = {double(param.mat.nmat),double(param.control.has_moving_mesh),
        double(param.control.has_thermal_pressurization),param.mat.fluid_rho0,
        param.mat.fluid_bulk_modulus,param.mat.fluid_alpha,param.mat.fluid_heat_capacity,
        double(param.control.has_PT)};
    if (param.control.porosity_evolution_option == 2)
        law.push_back(2);
    if (std::find(param.ic.porosity.begin(),param.ic.porosity.end(),0.) != param.ic.porosity.end())
        for (int m = 0; m < param.mat.nmat; ++m)
            law.insert(law.end(),{param.mat.bulk_modulus[m],param.mat.shear_modulus[m],
                                  param.mat.failure_pressure_coeff[m]});
    for (const auto &curve : param.mat.frames)
        law.insert(law.end(),{curve.grain_bulk_modulus,curve.grain_shear_modulus,curve.porosity_at_zero_stiffness});
    const auto &retention = param.mat.pore_saturation_option;
    const bool partial = std::any_of(retention.begin(),retention.end(),[](int model) { return model != 0; });
    // Version the anchor only for retention laws. A nonuniform pressure
    // field saved with a raw pressure anchor would change nodal mass.
    if (partial) law.push_back(1);
    for (int m = 0; m < param.mat.nmat; ++m) {
        law.insert(law.end(),{param.ic.porosity[m],param.mat.biot_coeff[m],
                             param.mat.grain_compressibility[m],param.mat.alpha[m]});
        if (partial) law.insert(law.end(),{double(retention[m]),param.mat.pore_saturation_alpha[m],
                                          param.mat.pore_saturation_n[m],param.mat.pore_saturation_residual[m]});
    }
    return law;
}

#pragma acc routine seq
double HydraulicStep::content(const Param &param, const Variables &var, int n, double p,
                              double t, double fraction, double &slope, double *thermal_slope) const
{
    return patch_fluid_content(var,reference,n,p,t,fraction,slope,thermal_slope,&initial_pressure,t-temperature[n]);
}

// D:D of the recoverable deviatoric strain, also after a plastic return.
// Isotropic pressure shifts leave this invariant unchanged.
#pragma acc routine seq
static double elastic_shear_norm(const Variables &var, int e, double shear)
{
    if (shear <= 0) return 0;
    const auto s = (*var.stress)[e];
    const double j2 = var.mat->is_plane_strain ? second_invariant2(s,(*var.stressyy)[e]) :
                                                second_invariant2(s);
    return j2/(2*shear*shear);
}

void HydraulicStep::capture_elements(const Param &param, const Variables &var, bool use_frame)
{
    auto *const step = this;
    const int owned_elements = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) firstprivate(step,use_frame,owned_elements) if(var.nelem >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(use_frame,owned_elements) \
        if(des_acc_offload_enabled() && var.nelem >= 256)
    for (int e = 0; e < var.nelem; ++e) {
        double p, t; fluid_means(var,e,p,t);
        auto r = step->reference[e];
        r[fluid_phi] = var.mat->existing_porosity(e);
        r[fluid_pressure] = p;
        r[fluid_temperature] = t;
        r[fluid_volume] = effective_fluid_volume(param,var,e);
        r[fluid_log_volume] = 0;
        r[fluid_pore_strain] = (*var.pore_strain)[e];
        r[fluid_recovery] = var.pore_closure_strain ? (*var.pore_closure_strain)[e] : 0;
        r[fluid_pore_motion] = 0;
        r[fluid_shear_motion] = 0;
        if (use_frame && e < owned_elements) {
            auto &frame = step->elastic[e];
            const double pore = var.mat->created_porosity(e);
            if (var.mat->has_opening_material_fraction(e))
                step->opening[e] = {pore,filled_mean(var,e,step->initial_pressure)};
            frame.start = var.mat->elastic_frame(e,r[fluid_pore_strain],pore);
            const double q0 = elastic_shear_norm(var,e,frame.start.shear);
            frame.mean_shear_load = (frame.start.shear+(1-r[fluid_phi]-pore)*frame.start.shear_slope)*q0;
            // Recover the previous mechanical stage before its pressure and
            // thermal update. This keeps the shear shifts telescoping.
            frame.initial_shear = frame.start.shear_slope*q0;
            if (q0 > 0) {
                const double beta = var.mat->beta_mineral(e), x0 = r[fluid_pore_strain];
                const double dp = element_pressure<false>(var,e,*var.ppressure,*var.pending_pressure_drop,
                                                           true,false).equivalent_increment;
                const double lag = beta*dp+var.mat->alpha_solid(e)*hydraulic_temperature_change(var,e);
                const double lag_open = pore > 0 ?
                    var.mat->pore_frame(e).beta*filled_mean(var,e,*var.pending_pressure_drop)+
                    var.mat->alpha_solid(e)*hydraulic_temperature_change(var,e) : 0;
                if (lag != 0 || lag_open != 0) {
                    const double prior = lag_open != 0 ? var.mat->opened_state(e,pore,lag_open).phi : pore;
                    frame.initial_shear = var.mat->elastic_frame(e,x0+lag,prior).shear_slope*q0;
                }
            }
        }
    }
#ifdef USEMPI
    // On a fixed mesh only the owner has the current total strain.
    if (var.mpi && var.mpi->in_kernel() && !param.control.has_moving_mesh)
        var.mpi->exchange(MpiEntity::Element, {{reference.data()+fluid_volume*var.nelem,1}});
#endif
}

void HydraulicStep::capture_inventory(const Param &param, const Variables &var, int owned_nodes)
{
    auto *const step = this;
    initial_mass.resize(var.nnode);
    storage_slope.resize(var.nnode);
    const bool thermal = has_temperature_transport(param);
    if (thermal) initial_energy.resize(var.nnode);
    fixed_stress_mass_per_pressure.assign(var.nnode,0);
    // The return and transport see the same exterior facets until the
    // opening is committed. The node owner sends nodal_pressure_storage with the strain halo.
    const auto faces = pressure_faces(param.bc);
    mark_pressure_faces(var,faces.prescribed | faces.hold_initial,pressure_tags);
    const uint *porous_tags = pressure_tags.empty() ? nullptr : pressure_tags.data();
    const bool predict = hydraulic_dilation_predictor(param,var);
    int invalid_start = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) firstprivate(step,owned_nodes,thermal,predict,faces,porous_tags) \
        reduction(|:invalid_start) if(owned_nodes >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(owned_nodes,thermal,predict,faces) deviceptr(porous_tags) \
        reduction(|:invalid_start) if(des_acc_offload_enabled() && owned_nodes >= 256)
    for (int n = 0; n < owned_nodes; ++n) {
        double slope;
        // Keep each inverse's curve coordinates contiguous in patch order,
        // including ghost cells. Reset once per physical step, before trials.
        if (var.mat->has_opening_material)
            for (int j = var.support.idx[n]; j < var.support.idx[n+1]; ++j)
                step->opening_origin[j] = {};
        const double p = step->initial_pressure[n], t = step->temperature[n];
        const double m = predict ?
            patch_fluid_content<true>(var,step->reference,n,p,t,0,slope,nullptr,&step->initial_pressure) :
            step->content(param,var,n,p,t,0,slope);
        if (predict && pressure_boundary(n,var,faces,porous_tags) >= 0)
            predictor_storage(var,n) = fixed_pressure_storage;
        step->initial_mass[n] = m;
        step->storage_slope[n] = slope;
        if (thermal) step->initial_energy[n] = ((*var.solid_capacity)[n]+param.mat.fluid_heat_capacity*m)*t;
        invalid_start |= !(m >= 0 && std::isfinite(m) && t > 0);
        if (!param.control.has_PT) continue;
        const double density = fluid_density(*var.mat,p,t,var.fluid_reference_temperature);
        const int *patch = var.support.patch(n);
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = patch[k];
            // An unfilled opening has no liquid pressure load.
            const double alpha = var.mat->has_opening_material_fraction(e) && (*var.water_saturation_in_new_pores)[n] < 1 ?
                var.mat->host_coupling(e) : var.mat->alpha_biot(e);
            step->fixed_stress_mass_per_pressure[n] += step->reference[e][fluid_volume]/NODES_PER_ELEM*
                density*alpha*alpha*hydraulic_mean_stress_compliance(*var.mat,e);
        }
    }
    if (invalid_start) die(EXIT_RUNTIME_NAN,"Invalid finite-density physical-start state.");
}

void HydraulicStep::begin(const Param &param, const Variables &var)
{
    if (!var.fixed_stress_buffer && !var.recoverable_dilation) return;
    MARK_CALL(var);
    // The opening predictor borrows this storage until compute_mass() rebuilds it.
    if (hydraulic_dilation_predictor(param,var)) mark_stale(var, {FIELD(nodal_pressure_storage)});
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PoreStart, var)) return;
#endif
    prepare_pore_recovery(var);
    if (!var.fixed_stress_buffer) return;
    #pragma acc wait
    interval = var.dt;
    initial_pressure = *var.ppressure;
    temperature = *var.temperature;
    initial_split = *var.fixed_stress_buffer;
    const bool use_frame = var.mat->evolving_frame();
    if (use_frame) elastic.resize(var.nelem);
    else elastic.clear();
    const int owned_nodes = mpi_node_end(var);
    if (var.mat->has_opening_material) {
        candidate_fill.resize(var.nnode);
        opening.resize(var.nelem);
        opening_origin.resize(var.support.idx[owned_nodes]);
    }
    if (!param.control.has_PT && (param.control.has_moving_mesh || hydraulic_coupling_control(param,var))) {
        initial_velocity.resize(var.nnode,false);
        std::copy(var.vel->begin(),var.vel->end(),initial_velocity.begin());
    }
    if (reference.size() != static_cast<std::size_t>(var.nelem)) {
        reference.resize(var.nelem);
        transport.resize(var.nelem);
        if (has_temperature_transport(param)) aux_transport.resize(var.nelem);
        if (var.new_porosity_at_vertex) edge_flux.resize(var.nelem);
    }
    capture_elements(param, var, use_frame);
    capture_inventory(param, var, owned_nodes);
}

// Projection is overwritten on each restored PT trial. Only advance()
// commits transport, after the solver has accepted the candidate.
void HydraulicStep::project_trial(const Param &param, Variables &var)
{
    if (elastic.empty()) return;
    trial_deformation = prepare_motion(param,var,true);
}

#pragma acc routine seq
static inline bool add_plastic_pore_motion(const Variables &var, int e, ElemCacheAccessor r)
{
    const double plastic = (*var.pending_plastic_pore_content)[e];
    if (plastic == 0) return true;
    // Apply the extra plastic pore volume at frozen p and T. Express it
    // as a strain so transport and the saved porosity use the same law.
    const double eps = r[fluid_log_volume]-r[fluid_recovery];
    double increment;
    if (var.mat->evolving_frame()) {
        const double x = r[fluid_pore_strain]+eps;
        const auto trial = var.mat->host_state(e,x);
        const double target = plastic > 0 ? trial.phi+plastic :
            trial.phi*portable::exp(plastic/trial.phi);
        increment = var.mat->pore_coordinate(e,target)-x;
    } else {
        increment = plastic_pore_strain_increment(var.mat->phi0(e),
            var.mat->existing_biot(e),r[fluid_phi],eps,plastic);
    }
    if (!std::isfinite(increment)) return false;
    r[fluid_pore_motion] += increment;
    return true;
}

bool HydraulicStep::solve_shear_pore_correction(const Param &param, const Variables &var, int e, bool trial,
                                                MatProps::ElasticFrame &end)
{
    auto r = reference[e];
    bool valid = true;
    auto &frame = elastic[e];
    const double q1 = trial || !param.control.has_PT ?
        elastic_shear_norm(var,e,frame.start.shear) : frame.shear_norm;
    frame.shear_norm = q1;
    const auto intact = var.mat->pore_frame(e);
    const double beta = (1-intact.weight)*var.mat->beta_mineral(e)+intact.weight*intact.beta;
    const double x0 = r[fluid_pore_strain];
    const double x1 = x0+r[fluid_pore_motion]-r[fluid_recovery];
    const double pore = intact.weight ? opening[e].pore : 0;
    const double plastic = intact.weight ? (*var.plastic_volume_strain_increment)[e] : 0;
    const double gap = frame.start.coupling-r[fluid_phi]-pore;
    r[fluid_shear_motion] = 0;
    if (beta > 0 && (gap > 0 || plastic > 0) && (frame.initial_shear != 0 || q1 > 0)) {
        // The stored coordinate y represents the physical pore fraction.
        // At fixed pressure solve y = x - beta * dG/dphi * (D:D).
        double shift = 0, previous = 0, residual = 0;
        for (int i = 0; i < 24; ++i) {
            const double opened = intact.weight ? opening_path(*var.mat,e,pore,plastic,
                r[fluid_log_volume]-plastic+shift).phi : 0;
            end = var.mat->elastic_frame(e,x1+shift,opened);
            const double next = beta*(frame.initial_shear-end.shear_slope*q1);
            if (std::fabs(next-shift) <= 8*std::numeric_limits<double>::epsilon()) {
                if (trial && next != shift)
                    end = var.mat->elastic_frame(e,x1+next,opened);
                shift = next;
                break;
            }
            if (i == 23 || !std::isfinite(next)) {
                valid = false;
                break;
            }
            const double error = next-shift;
            const double correction = i && error != residual ?
                error*(previous-shift)/(error-residual) : error;
            residual = error;
            previous = shift;
            shift += correction;
        }
        r[fluid_shear_motion] = shift;
        r[fluid_pore_motion] += shift;
    } else if (trial) {
        const double opened = intact.weight ? opening_path(*var.mat,e,pore,plastic,
            r[fluid_log_volume]-plastic).phi : 0;
        end = var.mat->elastic_frame(e,x1,opened);
    }
    return valid;
}

double HydraulicStep::prepare_motion(const Param &param, Variables &var, bool trial)
{
    auto *const step = this;
    const int owned_elements = mpi_element_end(var);
    const bool use_frame = !elastic.empty();
    int invalid_motion = 0;
    double deformation = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) firstprivate(step,owned_elements,use_frame,trial) \
        reduction(max:deformation) reduction(|:invalid_motion) if(owned_elements >= 256)
#endif
    #pragma acc parallel loop gang vector firstprivate(owned_elements,use_frame,trial) copyin(step[0:1]) \
        reduction(max:deformation) reduction(|:invalid_motion) if(des_acc_offload_enabled() && owned_elements >= 256)
    for (int e = 0; e < owned_elements; ++e) {
        auto r = step->reference[e];
        r[fluid_log_volume] = trial && param.control.has_moving_mesh ?
            var.dt*trace((*var.strain_rate)[e]) :
            portable::log(effective_fluid_volume(param,var,e)/r[fluid_volume]);
        r[fluid_pore_motion] = r[fluid_log_volume];
        if (var.pending_plastic_pore_content && !add_plastic_pore_motion(var,e,r)) {
            invalid_motion |= 1;
            continue;
        }
        if (use_frame) {
            MatProps::ElasticFrame end;
            if (!step->solve_shear_pore_correction(param,var,e,trial,end)) invalid_motion |= 2;
            // Evaluate the drained trial without advancing corner history.
            if (trial) step->correct_element_stress(param,var,e,&end);
        }
        deformation = std::max(deformation,std::max(std::fabs(r[fluid_log_volume]),
                                                   std::fabs(r[fluid_pore_motion]))+r[fluid_recovery]);
    }
    if (invalid_motion & 1)
        die(EXIT_RUNTIME_NAN,"Plastic pore volume leaves the Biot porosity range.");
    if (invalid_motion & 2)
        die(EXIT_RUNTIME_NAN,"Elastic shear leaves the stable pore-volume branch.");
    return deformation;
}

namespace {

// RKL2, Vaidya et al. (2017), Appendix A. For s stages the stable
// diffusion interval is (s-1)(s+2)/4 times the forward Euler limit.
double legendre_weight(int j)
{
    return j < 2 ? 1./3 : .5-1./(j*(j+1.));
}

// Round the positive root up to the next odd stage count. Keep the
// estimate in double until the executing clock checks its integer range.
static double odd_rkl_stages(double span, double limit)
{
    return 2*std::ceil((std::sqrt(2.25+4*span/limit)-1.5)/2)+1;
}

// For bounded smooth-cycle candidates only.
static int rkl_stages(double span, double limit)
{
    return std::max(3,static_cast<int>(odd_rkl_stages(span,limit)));
}

// Grouped smooth RKL2 intervals have equal interior lengths and a
// shorter final interval. Balance a suffix in proportion to its odd
// stage capacities, only if it saves at least two stages. Its longest
// interval cannot grow. Each cycle still checks its current row bound.
static double grouped_rkl_span(double unit, double limit, int middle, int groups, int &balanced_cycle_count)
{
    const double interior = middle*unit/groups;
    const auto count = [limit](double h) {
        return std::max(3.,odd_rkl_stages(h,limit));
    };
    const double smaller = count(interior)-2;
    if (smaller < 3) return interior;
    const double capacity = (smaller-1)*(smaller+2);
    const double last = count(unit);
    // Each shortened interval releases one pair of stages. Give the
    // tail only as many pairs as it needs. There are at most four
    // grouped intervals, and a tie keeps the longer balanced suffix.
    int saved = 0;
    double span = interior;
    for (int n = groups; n > saved; --n) {
        for (int extra = 0; extra < n-saved; ++extra) {
            const double tail = last+2*extra;
            if (tail > smaller) break;
            const double ratio = (tail-1)*(tail+2)/capacity;
            const double h = (n*interior+unit)/(n+ratio);
            if (h < interior && 4*h < capacity*limit) {
                balanced_cycle_count = n;
                span = h;
                saved = n-extra;
                break;
            }
        }
    }
    return span;
}

// Mass rates for a frozen P1 simplex with one trial corner or a trial field.
// Every pair sees the same velocity, including pairs opposite a.
using CornerRates = std::array<double,NODES_PER_ELEM>;
CornerRates pore_equilibration_flux(const Param &param, const Variables &var, int e, int a, double p,
                            const double g[NDIMS][NODES_PER_ELEM], const double_vec &mass,
                            double release = 1, const double *trial = nullptr)
{
    const auto conn = (*var.connectivity)[e];
    double q[NDIMS], rho[NODES_PER_ELEM], mean = 0, local[NODES_PER_ELEM];
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        const double pressure = trial ? trial[n] : i == a ? p : (*var.ppressure)[n];
        local[i] = pressure;
        rho[i] = fluid_density(*var.mat,pressure,(*var.temperature)[n],var.fluid_reference_temperature);
        mean += rho[i]/NODES_PER_ELEM;
    }
    hydraulic_flux(param,var,e,g,hydraulic_mobility(*var.mat,e),mean,q,-1,0,local);
    CornerRates rate{};
    for (int j = 1; j < NODES_PER_ELEM; ++j) {
        if ((*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] == 0) continue;
        for (int i = 0; i < j; ++i) {
            if ((*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] == 0) continue;
            double flux = 0;
            for (int d = 0; d < NDIMS; ++d) {
                const double face = -(*var.volume)[e]/NODES_PER_ELEM*(g[d][i]-g[d][j]);
                flux += face*q[d];
            }
            const int donor = flux >= 0 ? i : j;
            if (donor != a && mass[conn[donor]] == 0) continue;
            flux *= rho[donor]*(donor == a ? release : 1.);
            rate[i] -= flux;
            rate[j] += flux;
        }
    }
    return rate;
}

// Integrate the secant in mass between the starting state and the
// zero of the net rate. Exact for constant storage and affine fluxes.
// The constant part at equilibrium transports water between neighbours.
template<class Flux, class Inventory>
bool relax_storage(double h, double p, double m, double beta, bool vented,
                   Flux flux, Inventory inventory, double &equilibrium,
                   double &duration, double &release, double &result)
{
    const double f = flux(p,1.);
    equilibrium = p;
    duration = h;
    release = 1;
    result = m;
    if (f == 0) return true;
    const double drain = vented && f < 0 ? (p == 0 ? f : flux(0.,1.)) : 0;
    if (drain < 0) {
        // If the full pore decompresses to the vent, integrate up to
        // that event first. A draining film passes the simultaneous
        // inflow even after the stored water is exhausted.
        const double supply = flux(0.,0.);
        const double total = h;
        equilibrium = 0;
        duration = 0;
        if (p > 0) {
            const double full = inventory(0.);
            if (!(full <= m && f < drain)) return false;
            const double tau = (m-full)/(drain-f);
            const double hit = tau*portable::log1p((f-drain)/drain);
            // The vent has nonzero net flux. Match the exponential
            // integral to duration*f + (span-duration)*drain.
            const double span = std::min(hit,h);
            const double transfer = tau == 0 ? 0 : -f*tau*portable::expm1(-span/tau);
            duration = (transfer-span*drain)/(f-drain);
            if (hit >= h) {
                result = m+duration*f+(h-duration)*drain;
                return true;
            }
            h -= hit;
            m = full;
        }
        result = std::max(0.,m+h*drain);
        if (result == 0) {
            const double vent = total-duration;
            release = (vent*supply+m-(vent-h)*drain)/(vent*(supply-drain));
        }
        return true;
    }
    double wait = 0;
    if (vented && p == 0) {
        const double full = inventory(0.);
        wait = std::max(0.,(full-m)/f);
        if (wait >= h) {
            result = m+h*f;
            return true;
        }
        h -= wait;
        m = full;
    }
    // Fixed neighbours, upwind density and gravity evaluated at each
    // trial. Bracket a restoring root without dividing by the CFL bound.
    double left = p, right = p;
    // Start with a resolvable relative change of density.
    double distance = std::sqrt(std::numeric_limits<double>::epsilon())/beta;
    double start = f, end = f;
    while ((end > 0) == (f > 0) && end != 0) {
        if (distance*beta > portable::log(std::numeric_limits<double>::max())) return false;
        right = p+std::copysign(distance,f);
        end = flux(right,1.);
        if (!std::isfinite(end)) return false;
        distance *= 2;
    }
    for (int i = 0; i < 64 && end != 0; ++i) {
        // Accelerate smooth upwind branches. Bisection guarantees
        // contraction if the donor switches or the secant stalls.
        const double secant = left+(right-left)*(start/(start-end));
        const bool interior = secant > std::min(left,right) && secant < std::max(left,right);
        const double mid = i < 6 && interior ? secant : .5*(left+right);
        if (mid == left || mid == right) break;
        const double value = flux(mid,1.);
        if (!std::isfinite(value)) return false;
        if ((value > 0) == (f > 0) && value != 0) { left = mid; start = value; }
        else { right = mid; end = value; }
        if (std::fabs(value) <= std::numeric_limits<double>::epsilon()*std::fabs(f)) {
            right = mid;
            break;
        }
    }
    equilibrium = right;
    const double steady = inventory(right);
    const double delta = steady-m;
    if ((delta < 0) != (f < 0) && std::fabs(delta) > 64*std::numeric_limits<double>::epsilon()*m) return false;
    const double tau = std::max(0.,delta/f);
    if (!std::isfinite(tau)) return false;
    const double fraction = tau == 0 ? 1 : -portable::expm1(-h/tau);
    duration = wait+tau*fraction;
    result = fraction == 1 ? steady : m+fraction*(steady-m);
    return result >= 0 && std::isfinite(result);
}

// Fast rows occupy the front of the index list. Only the limiter
// needs slow recipients, which grow from the opposite end.
#pragma acc routine seq
inline int transport_node(const int *list, int i, int count, int fine, int owned)
{
    if (count == owned) return i;
    return list[std::size_t(owned)+(i < fine ? i : owned-1-(i-fine))];
}

#pragma acc routine seq
inline double transport_change(double rate, double source, double boundary, double dt, bool frozen,
                               double base, double duration)
{
    return frozen ? dt*(rate-base)+duration*(base+boundary) : dt*(rate+source+boundary);
}

// The slow Euler clock must fit twice in the physical step to amortize
// classification. RKL2 becomes eligible after two levels of this ratio.
constexpr int max_lts_ratio = 8;
constexpr int stabilization_step_ratio = max_lts_ratio*max_lts_ratio;
// Stiff RKL2 modes retain about half their amplitude per cycle away
// from the stability endpoints. Seven cycles damp transients to ~1%.
constexpr int rkl2_damping_cycles = 7;
constexpr double relative_change_limit = .05;
constexpr double min_gross_exchange_fraction = relative_change_limit;
// Use the quadratic error scale of the allowed state change for
// both the fast/slow time ratio and the exterior feedback budget.
constexpr double quasi_steady_tolerance = relative_change_limit*relative_change_limit;
constexpr int edges_per_element = NODES_PER_ELEM*(NODES_PER_ELEM-1)/2;
// Positive flux goes from i to j, with i < j.
#pragma acc routine seq
inline int pair_index(int i, int j)
{
    return j*(j-1)/2+i;
}

constexpr int film_edge_mask = 8; // Above the three local time-level bits.

} // namespace

// Host scheduling state for one physical interval. Only the fields in
// HydraulicStep and the selected lists are passed to device kernels.
struct HydraulicStep::Subcycle {
    bool thermal, wells, points, has_source, has_flux = false, host_pores;
    double fluid_specific_heat, deformation;
    int owned_nodes, owned_elements;
    PressureFaces faces;
    const uint *porous_tags;
#ifdef USEMPI
    MpiSimulation *mpi;
#endif
    double elapsed = 0;
    std::uint64_t hydraulic_substeps = 0;
    double boundary = 0, extraction = 0;
    double supplied_heat = 0, well_heat = 0, carried_heat = 0, thermal_reaction = 0;

    // The stage clock and the cost estimates survive until the next
    // common time. A rejected polynomial restores the entire interval.
    bool stabilized_integration_allowed, stabilized, short_start = false;
    bool uses_split_rkl_cycles = false;
    double retry_cycle_limit = std::numeric_limits<double>::max();
    int integration_cycle_index = 0, integration_stage_index = 0, integration_stages_per_cycle = 0;
    int intervals = rkl2_damping_cycles, balanced_cycle_count = 0;
    double span, integration_cycle_end = 0, growth = 0;
    double initial_dt_limit = 0, balanced_cycle_span = 0, rkl2_w1 = 0;
    double startup_limit = 0;
    std::uint64_t euler_steps = 0, limited_stages = 0;
    double total_work = 0, fine_work = 0, added_work = 0, tail_work = 0;

    // Local clocks and the fine subsets between synchronization points.
    bool multirate;
    int fine_elements, fine_nodes, limiter_nodes;
    double lts_sync_interval = 0, time_since_lts_sync = 0;
    std::uint64_t windows = 0;
#ifndef ACC
    bool packed = false;
#endif
#ifdef USEMPI
    bool use_active_halo = false, exchange_outgoing_rates = false;
#endif

    // Reduced exponential response for strongly coupled wet rows.
    bool use_exponential_integration = false, tried_response = false;
    int exponential_substeps_per_cycle = 0, first_column = 0, blocks = 0, response_rows = 0;
    double radius = 0, exponential_limit = 0, rkl_cycle_limit = 0;
    bool response_uses_ghosts = false;
#ifdef USEMPI
    int_vec layers, column_ids;
    int column_end = 0, columns = 0;
    int halo_depth = 0; // Select the overlap after timing the first pressure response.
    double interface_ratio = 0;
    void extend_pressure_stencil();
    int exchange_pressure_layers(int degree, int order, int owned, double *iterate, double *previous);
    void select_halo_depth(const std::pair<double,double> &start, int degree);
    int smallest_partition = 0, busiest_partition = 0;
    double largest_diagonal = 0, second_diagonal = 0;
    PressureMatrix shared_matrix;
    int_vec shared_rows;
    double_vec shared_scale;
    bool assemble_mpi_pressure_rows(const double_vec &column_by_node, double_vec &index);
    bool prepare_mpi_pressure_modes(const double_vec &column_by_node, int visits, bool device,
                              PressureModes &candidate, int &degree);
#endif
    double_vec series, factor, current, older;
    PressureModes *modes = nullptr;
    PressureStencil pressure_series_stencil() const;
    template<bool separate_correction>
    void apply_pressure_series(const Variables &var, const double *flux);
    void build_pressure_rows(const Variables &var, const double_vec &column_by_node,
                             const double_vec &row_dt_limit, int_vec &node_by_column,
                             const std::vector<PressureLink> &coupling);
    bool limit_rkl_cycle(double interval, double stage_limit);
    double pressure_spectral_bound();
    bool prepare_chebyshev_response(PressureModes &candidate, const Variables &var, const double_vec &column_by_node, const double_vec &row_dt_limit,
                                    int_vec &node_by_column,
                                    const std::vector<PressureLink> &coupling, double saved);
    void compute_mean_pressure_increment(const Variables &var, const double *flux);
    std::vector<int> stiff, response_column;
    std::vector<std::size_t> response_index;
    double_vec drive, weights, forcing, fast_node_dt_limit;

    // Rows whose storage equilibrates within the physical step.
    bool checked_fast_pores = false, reuse_flux = false;
    int_vec centers, relaxed_elements, deferred;
    struct Equilibrium { int node; double pressure, mass; };
    std::vector<Equilibrium> equilibrium;
    std::vector<std::pair<int,double>> exchange;
#if defined(_OPENMP) && !defined(ACC)
    // Publish one summary per thread. A compound OpenMP reduction can
    // serialize the whole team on one runtime lock.
    struct alignas(64) Partial {
        double limit, drain, motion, defect, exchange, drift, exponential_limit;
        int flags;
    };
    std::vector<Partial> partial;
#endif
};

// Per-pass bounds are discarded on reassembly, including when a
// change of integrator leaves physical time unchanged.
struct HydraulicStep::Substep {
    double explicit_dt_limit, donor_emptying_time, motion_limit, defect, exchange, drift_limit, exponential_limit;
    bool steady, smooth, transient, stabilized_restart_allowed, adapt, classify;
    int integration_stage_number;
    double integration_stage_weight, dt, next_fraction;
    bool partition, draining, sync;
    int inverses;
#ifdef USEMPI
    bool check_front;
    void reduce_bounds(const Subcycle &run, bool opening);
#endif
};

void HydraulicStep::advance_hydraulic_time(Subcycle &run, const Substep &pass, double interval)
{
    if (run.stabilized) {
        if (pass.integration_stage_number == run.integration_stages_per_cycle) {
            run.integration_stage_index = 0;
            ++run.integration_cycle_index;
        } else if (!run.use_exponential_integration) {
            run.integration_stage_index = pass.integration_stage_number;
        }
    }
    if (run.lts_sync_interval > 0 && pass.sync) ++run.windows;
    run.time_since_lts_sync = pass.sync ? 0 : run.time_since_lts_sync+pass.dt;
    if (pass.sync) run.lts_sync_interval = 0;
    // The last substep can round short; make the completed interval exact.
    run.elapsed = pass.next_fraction == 1 ? interval : run.elapsed+pass.dt;
    if (++run.hydraulic_substeps > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
        die(EXIT_RUNTIME_RESOURCE,"Finite-density transport needs too many explicit substeps.");
}

void HydraulicStep::advance(const Param &param, Variables &var)
{
    if (!var.fixed_stress_buffer) return;
    MARK_CALL(var);
    // The wave correction borrows storage for the pressure derivative until compute_mass().
    if (var.local_step.needs_pressure_tangent()) mark_stale(var, {FIELD(nodal_pressure_storage)});
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::FluidStep, var)) return;
#endif
    #pragma acc wait
    var.fluid_pressure_consumed = false;
    if (initial_pressure.size() != static_cast<std::size_t>(var.nnode) || reference.size() != static_cast<std::size_t>(var.nelem))
        die(EXIT_INTERNAL_ASSERT,"Finite-density physical step requires fixed topology until transport accepts.");

    Subcycle run;
    prepare_transport(param,var,run);
    // The descriptors stay fixed across substeps. Kernels and MPI update
    // the managed arrays they point to, including the boundary ghosts.
#ifdef ACC
    auto *const step = this;
#endif
    #pragma acc enter data copyin(param,var,step[0:1]) if(des_acc_offload_enabled() && (var.nelem >= 256 || var.nnode >= 256))
    while (run.elapsed < interval) {
        Substep pass;
        compute_fluxes_and_dt(param,var,run,pass);
        // A new set of pressure rows or a different integrator can invalidate the rates.
        if (select_quasi_steady_pores(param,var,run,pass) == FluxAssembly::recompute) continue;
        if (select_transport_method(param,var,run,pass) == FluxAssembly::recompute) continue;

        const bool stable = compute_integration_stage_dt(run,pass);
        if (stable) select_active_nodes_and_elements(param,var,run,pass);
        if (!stable || !advance_stage(param,var,run,pass)) {
            if (param.debug.dt && mpi_reports(var))
                std::printf("  Hydraulic %s retry at step %d: elapsed=%g span=%g dt=%g diffusion=%g drift=%g motion=%g (%s)\n",
                            run.use_exponential_integration ? "exponential" : "RKL2", var.steps,run.elapsed,run.span,
                            pass.dt,pass.explicit_dt_limit,pass.drift_limit,pass.motion_limit,stable ? "state" : "clock");
            set_hydraulic_retry_limits(var,run,pass);
            restore_initial_fluid_state(var,run);
            continue;
        }
        if (!run.stabilized) commit_euler(param,var,run,pass);
        synchronize_transport(param,var,run,pass);
        advance_hydraulic_time(run,pass,interval);
    }
    update_fluid_state(param,var,run);
    #pragma acc exit data delete(param,var,step[0:1]) if(des_acc_offload_enabled() && (var.nelem >= 256 || var.nnode >= 256))
    if (!hydraulic_strain_form(param)) commit_plastic_pore_content(var);
    // Pressure ownership is independent of the number of local elements.
    if (!param.control.has_PT || var.mat->evolving_frame()) correct_mechanics(param,var);
}

#ifdef USEMPI
void HydraulicStep::exchange_transport_state(const Param &param, Variables &var, Subcycle &run, bool frame)
{
    run.mpi = var.mpi && var.mpi->in_kernel() ? var.mpi : nullptr;
    if (run.mpi) {
        // The owner of a node needs its full patch for storage and the
        // final mass check. Moving meshes already exchanged their volumes.
        const bool motion = var.pending_plastic_pore_content || frame;
        if (!param.control.has_moving_mesh || var.pending_shear_heat || motion || var.plastic_volume_strain_increment)
            run.mpi->exchange(MpiEntity::Element, {{var.strain->data(),param.control.has_moving_mesh ? 0 : NSTR},
            {var.pending_shear_heat ? var.pending_shear_heat->data() : nullptr, var.pending_shear_heat ? 1 : 0},
            {reference.data()+fluid_pore_motion*var.nelem, motion ? (var.mat->has_opening_material ? 2 : 1) : 0},
            {var.plastic_volume_strain_increment ? var.plastic_volume_strain_increment->data() : nullptr,
             var.plastic_volume_strain_increment ? 1 : 0},
            {var.edvoldt->data(),hydraulic_dilation_predictor(param,var) ? 1 : 0}});
        for (int e = run.owned_elements; e < var.nelem; ++e) {
            auto r = reference[e];
            r[fluid_log_volume] = portable::log(effective_fluid_volume(param,var,e)/r[fluid_volume]);
            if (!motion) r[fluid_pore_motion] = r[fluid_log_volume];
        }
        if (var.mat->has_opening_material) mpi_sync(var,initial_mass,MpiEntity::Node);
    }
}
#endif

void HydraulicStep::prepare_transport_heat(const Param &param, const Variables &var, const Subcycle &run)
{
    energy = initial_energy;
    for (double_vec *work : {&energy_rate,&heat_source,&boundary_heat,
                             &candidate_temperature,&candidate_energy})
        work->resize(var.nnode);
    double_vec solid_weight(var.nelem);
    for (int e = 0; e < var.nelem; ++e)
        solid_weight[e] = reference[e][fluid_volume] * (1-reference[e][fluid_phi]-var.mat->created_porosity(e)) *
                          var.mat->rho(e) / NODES_PER_ELEM;
    // Only timed heat injections need a separate background field.
    auto &background = param.heat_point_sources.enabled ? internal_heat : heat_source;
    background.assign(var.nnode,0);
    for (int n = 0; n < run.owned_nodes; ++n) {
        double solid = 0, power = 0, shear = 0;
        const int *patch = var.support.patch(n);
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = patch[k];
            solid += solid_weight[e];
            power += solid_weight[e]*(*var.radiogenic_source)[e];
            if (var.pending_shear_heat)
                shear += (*var.pending_shear_heat)[e]/NODES_PER_ELEM;
        }
        // Distribute the conserved nodal solid mass among incident cells
        // in proportion to their solid mass, then apply their specific heat sources.
        background[n] = (solid > 0 ? (*var.solid_mass)[n]*power/solid : 0)+shear/interval;
    }
}

void HydraulicStep::initialize_subcycling(const Param &param, const Variables &var, Subcycle &run)
{
    // Heat, independent sources and time-varying boundaries need their own
    // quadrature. Constant prescribed fluxes use the hydraulic local clocks.
    // Both endpoints share one slow transfer until synchronization
    // (Hundsdorfer et al., 2015). Freeze mass and donor enthalpy together.
    // A moving wetting front needs the fine heat quadrature even when
    // the mechanical wave can take a longer interval.
    const bool fixed_fill = !var.mat->has_opening_material ||
        (var.local_step.has_waves() && var.local_step.openings_stay_closed);
    const bool local_heat = !param.heat_point_sources.enabled && fixed_fill;
    run.multirate = param.control.has_local_time_stepping && (!run.thermal || local_heat) && !run.has_source;
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        run.has_flux |= param.bc.hbc_type[side] == hbc_outward_flux;
    }
    // Source quadrature and local clocks are mutually exclusive.
    source_rate.resize(run.has_source || run.multirate ? var.nnode : 0);
    run.fine_elements = var.nelem;
    run.fine_nodes = run.limiter_nodes = run.owned_nodes;
    if (run.multirate) {
        local_limit.resize(var.nnode);
        fine_element.resize(2*std::size_t(var.nelem));
        fine_node.resize(2*std::size_t(run.owned_nodes));
    }
    run.span = interval/rkl2_damping_cycles;
    run.stabilized_integration_allowed = run.multirate && !run.thermal && !param.control.has_PT;
    // A nonempty history predicts which row bound to assemble first.
    run.stabilized = run.stabilized_integration_allowed && !flux_history.empty();
    if (run.stabilized) resize_flux_history(var.nelem);
#if defined(_OPENMP) && !defined(ACC)
    run.partial.resize(omp_get_max_threads());
#endif
}

void HydraulicStep::prepare_transport(const Param &param, Variables &var, Subcycle &run)
{
    run.owned_nodes = mpi_node_end(var);
    run.owned_elements = mpi_element_end(var);
    run.faces = pressure_faces(param.bc);
    run.porous_tags = pressure_tags.empty() ? nullptr : pressure_tags.data();
    run.thermal = has_temperature_transport(param);
    run.fluid_specific_heat = run.thermal ? param.mat.fluid_heat_capacity : 0;
    run.wells = param.bc.num_wells > 0;
    run.points = param.fluid_point_sources.enabled;
    run.has_source = run.wells || run.points;
    run.host_pores = std::any_of(param.ic.porosity.begin(),param.ic.porosity.end(),
                               [](double phi) { return phi > 0; });
    // A moving mesh now carries the material volume, before surface exchange.
    const bool frame = var.mat->evolving_frame();
    run.deformation = param.control.has_PT && frame && !param.control.has_moving_mesh ?
        trial_deformation : prepare_motion(param,var,false);
#ifdef USEMPI
    exchange_transport_state(param,var,run,frame);
#endif
    mass = target = initial_mass;
    target_roundoff.assign(var.nnode, 0.);
    source_heat.resize(run.has_source && run.thermal ? var.nnode : 0);
    if (run.thermal) prepare_transport_heat(param,var,run);
    for (double_vec *work : {&rate,&outgoing,&boundary_rate,&trial_pressure,&candidate_mass})
        work->resize(var.nnode);
    compute_transport_geometry(param,var);
    initialize_subcycling(param,var,run);
}

void HydraulicStep::resize_flux_history(int nelem)
{
    // Keep the same integrator on empty MPI partitions.
    flux_history.resize(std::max(std::size_t(1),std::size_t(nelem)*edges_per_element));
}

void HydraulicStep::compute_transport_geometry(const Param &param, const Variables &var)
{
    // Surface diffusion and sediment mixing require a moving mesh.
    const bool rebuild = param.control.has_moving_mesh || geometry.size() != std::size_t(var.nelem);
    geometry.resize(var.nelem);
    if (param.control.has_thermal_diffusion) conduction.resize(var.nelem);
    if (!rebuild) return;
#if defined(_OPENMP) && !defined(ACC)
    #pragma omp parallel for default(none) shared(var) schedule(static) if(var.nelem >= 128)
#endif
    for (int e = 0; e < var.nelem; ++e) {
        auto &g = geometry[e];
        get_shape_gradients(var,e,g.grad);
        double total = 0;
        const auto &shape = var.mat->permeability_shape_at(e);
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            g.row[i] = shape.row_sum(g.grad, i);
            total += g.row[i];
        }
        for (int i = 0; i < NODES_PER_ELEM; ++i) g.row[i] += total/NODES_PER_ELEM;
        if (!conduction.empty()) {
            const double kv = (*var.volume)[e]*var.mat->k(e);
            const auto &tensor = var.mat->conductivity_shape_at(e);
            for (int j = 1; j < NODES_PER_ELEM; ++j) {
                double gradient[NDIMS], projected[NDIMS];
                for (int d = 0; d < NDIMS; ++d) gradient[d] = g.grad[d][j];
                tensor.apply(gradient,kv,projected);
                for (int i = 0; i < j; ++i) {
                    double conductance = 0;
                    for (int d = 0; d < NDIMS; ++d)
                        conductance -= g.grad[d][i]*projected[d];
                    conduction[e][pair_index(i,j)] = conductance;
                }
            }
        }
    }
}

// Integrate water and its sensible heat on the same boundary facets.
// Local clocks use constant boundary data. Global steps use the interval mean.
static void assemble_boundary_flow(const BC &bc, const Variables &var, const HydraulicBoundaryValues &values,
                                   double fluid_heat_capacity, double_vec &mass_rate, double_vec &heat_rate)
{
    std::fill(mass_rate.begin(), mass_rate.end(), 0.);
    if (fluid_heat_capacity > 0) std::fill(heat_rate.begin(), heat_rate.end(), 0.);
    flux_facets(bc, var, [&](int side, int, int, const int *nodes, double area) {
        const double q = values.value[side]*area/NODES_PER_FACET;
        for (int j = 0; j < NODES_PER_FACET; ++j) {
            const int n = nodes[j];
            const double flow = -q*nodal_fluid_density(var,n);
            mass_rate[n] += flow;
            if (fluid_heat_capacity > 0)
                heat_rate[n] += fluid_heat_capacity*(*var.temperature)[n]*flow;
        }
    });
}

void HydraulicStep::compute_prescribed_flux_rates(const Param &param, const Variables &var, const Subcycle &run)
{
    const double time = run.elapsed-interval;
    assemble_boundary_flow(param.bc, var, hydraulic_boundary_values(param,var,time,time),
                           run.fluid_specific_heat, boundary_rate, boundary_heat);
}

// Keep the element scatter and nodal gather in one OpenMP team. The
// barrier between the two loops publishes all incident fluxes together.
// The limiter changes the integrated transfer. Keep the next polynomial
// stage consistent with the amount that actually left the donor.
#pragma acc routine seq
inline void HydraulicStep::FluxHistory::constrain(double flux, double dc, bool first)
{
    if (first) initial = flux;
    else if (flux == 0) last = older-dc*initial;
    else last = older+dc*(flux-initial);
}

struct HydraulicStep::StageFluxAssembler {
    double fluid_specific_heat, mu, nu, stage_weight;
    bool thermal, initial, host_pores, exponential;
    int integration_stage_index;

    double open_time_fraction(const HydraulicStep *step, const Param &param, const Variables &var,
                              int e, bool &growing, unsigned &closed) const;
    double compute_corner_densities(const Variables &var, int e, double beta,
                                    double *rho, double &max_rho) const;
    void add_pair_heat_flux(HydraulicStep *step, const Variables &var, int e, int i, int j,
                            double flux, const double *conductance) const;
    double gravity_drift_bound(const TransportGeometry &cell, double volume, double mean_rho,
                                  double density_scale, double gravity_dot_velocity, double explicit_drift) const;
    double common_density(const HydraulicStep *step, const Variables &var, int e,
                          const TransportGeometry &cell, const double *rho, double &minimum) const;
    double integrate(FluxHistory &h, double flux) const;
    void first_inflow(const HydraulicStep *step, const Variables &var, int e, const TransportGeometry &cell,
                      const double *q, const double *rho, double effective, double beta,
                      double exposure, double *admitted) const;
    void assemble(HydraulicStep *step, const Param &param, const Variables &var, int e,
                  TransportGeometry &cell, const double *conductance, FluxHistory *history) const;
};

#pragma acc routine seq
inline double HydraulicStep::StageFluxAssembler::integrate(FluxHistory &h, double flux) const
{
    // Deviations from the initial flux preserve steady flow exactly.
    if (!integration_stage_index) h = {flux,0,0};
    else {
        const double y = mu*(h.last+(flux-h.initial))+nu*h.older;
        flux = h.initial+(y-h.last)/stage_weight;
        h.older = h.last;
        h.last = y;
    }
    return flux;
}

// At first contact supply - D*p = growth*(1 + beta*p).
// A vented corner admits the full supply. Preserve each donor's share.
#pragma acc routine seq
inline void HydraulicStep::StageFluxAssembler::first_inflow(const HydraulicStep *step, const Variables &var,
                                                            int e, const TransportGeometry &cell, const double *q,
                                                            const double *rho, double effective, double beta,
                                                            double exposure, double *admitted) const
{
    const auto &g = cell.grad;
    const auto conn = (*var.connectivity)[e];
    const double growth = var.mat->pore_frame(e).plastic*(*var.plastic_volume_strain_increment)[e]/step->interval;
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        admitted[i] = 1;
        if (step->mass[conn[i]] != 0 || (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] != 0) continue;
        double supply = 0;
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            if (step->mass[conn[j]] > 0)
                supply += exposure*std::max(0.,corner_inflow(g,q,rho,i,j));
        if (supply > growth) {
            const double D = exposure*corner_conductance(*var.mat,e,effective,g,i);
            const double p = (supply-growth)/(D+beta*growth);
            admitted[i] = (growth/supply)*(1+beta*p);
        }
    }
}

#pragma acc routine seq
inline double HydraulicStep::StageFluxAssembler::common_density(const HydraulicStep *step, const Variables &var,
                                                                int e, const TransportGeometry &cell,
                                                                const double *rho, double &minimum) const
{
    const auto conn = (*var.connectivity)[e];
    minimum = rho[0];
    double sum = 0;
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        sum += cell.row[i];
        minimum = std::min(minimum,rho[i]);
        // Corner history is committed at the end of the step.
        // A positive liquid pressure already implies full wetting.
        const int n = conn[i];
        if (var.mat->has_opening_material && (step->mass[n] == 0 ||
            ((*var.water_saturation_in_new_pores)[n] < 1 && (*var.ppressure)[n] <= 0) ||
            (step->reference[e][fluid_phi] == 0 &&
             (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] == 0 &&
             (initial || (*var.plastic_volume_strain_increment)[e] <= 0))))
            minimum = 0;
    }
    return minimum*(sum/(2*NODES_PER_ELEM));
}

#pragma acc routine seq
inline double HydraulicStep::StageFluxAssembler::open_time_fraction(
    const HydraulicStep *step, const Param &param, const Variables &var,
    int e, bool &growing, unsigned &closed) const
{
    // Average each pair over the time BOTH endpoints are open.
    // The mechanics scratch holds the post-yield time fraction.
    const bool created_only = var.new_porosity_at_vertex && step->reference[e][fluid_phi] == 0;
    growing = created_only && (*var.plastic_volume_strain_increment)[e] > 0;
    const double exposure = !created_only ? 1 : !growing ? 0 :
        hydraulic_dilation_predictor(param,var) ? post_yield_fraction(var,e) : 1;
    closed = 0;
    if (exposure < 1)
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            if ((*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] == 0) closed |= 1u << i;
    return exposure;
}

#pragma acc routine seq
inline double HydraulicStep::StageFluxAssembler::compute_corner_densities(
    const Variables &var, int e, double beta,
    double *rho, double &max_rho) const
{
    // Material mixing is element-local, pressure and temperature are nodal.
    const auto conn = (*var.connectivity)[e];
    const double rho0 = var.mat->rho_fluid_reference();
    double mean_rho = 0;
    max_rho = 0;
    const double alpha = var.mat->alpha_fluid();
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        rho[i] = fluid_density(rho0,beta,alpha,(*var.ppressure)[n],(*var.temperature)[n],
                               var.fluid_reference_temperature);
        max_rho = std::max(max_rho,rho[i]);
        mean_rho += rho[i]/NODES_PER_ELEM;
    }
    return mean_rho;
}

#pragma acc routine seq
inline void HydraulicStep::StageFluxAssembler::add_pair_heat_flux(
    HydraulicStep *step, const Variables &var, int e, int i, int j,
    double flux, const double *conductance) const
{
    const auto conn = (*var.connectivity)[e];
    const double ti = (*var.temperature)[conn[i]], tj = (*var.temperature)[conn[j]];
    const double advected = fluid_specific_heat*flux*(flux >= 0 ? ti : tj);
    const double coefficient = conductance ? conductance[pair_index(i,j)] : 0.;
    const double heat_flux = advected+coefficient*(ti-tj);
    auto heat = step->aux_transport[e];
    heat[i] += heat_flux; heat[j] -= heat_flux;
    const double heat_bound = fluid_specific_heat*std::fabs(flux)*(1+std::fabs(var.mat->alpha_fluid())*std::max(ti,tj))+
                              2*std::fabs(coefficient);
    heat[NODES_PER_ELEM+i] += heat_bound;
    heat[NODES_PER_ELEM+j] += heat_bound;
}

#pragma acc routine seq
inline double HydraulicStep::StageFluxAssembler::gravity_drift_bound(
    const TransportGeometry &cell, double volume, double mean_rho,
    double density_scale, double gravity_dot_velocity, double explicit_drift) const
{
    // Bound the common P1 gravity load in the storage norm. Split the
    // half-step budget between the remainder and the filtered response.
    // For the gravity-driven Darcy velocity q_g, (g dot q_g)/rho = g^T (k/mu) g.
    const double gravity_quadratic_form = gravity_dot_velocity/mean_rho;
    const double energy = volume*gravity_quadratic_form
        *(volume*cell.mobility/cell.frozen_pressure_weight)
        *density_scale*density_scale/NODES_PER_ELEM;
    return 2*explicit_drift+8*energy;
}

#pragma acc routine seq
inline void HydraulicStep::StageFluxAssembler::assemble(HydraulicStep *step, const Param &param, const Variables &var,
                                                        int e, TransportGeometry &cell, const double *conductance,
                                                        FluxHistory *history) const
{
    const auto &g = cell.grad;
    double q[NDIMS], rho[NODES_PER_ELEM], max_rho;
    const auto conn = (*var.connectivity)[e];
    // Created corners are frozen until commit. Only host pores
    // can change the intrinsic permeability during transport.
    const double mobility = initial || host_pores ?
        hydraulic_mobility(*var.mat,e) : cell.mobility;
    if (initial || host_pores) cell.mobility = mobility;
    if (!thermal && mobility == 0) {
        if (initial || host_pores) {
            step->transport[e] = 0.;
            cell.drift = cell.exponential_drift = 0;
            if (initial) cell.frozen_pressure_weight = 0;
            if (var.mat->has_opening_material)
                for (auto &flux : step->edge_flux[e]) flux = 0;
        }
        return;
    }
    // Accumulate pairs locally before publishing the three corner fields.
    double work[3*NODES_PER_ELEM] = {};
    double drift = 0;
    if (thermal) step->aux_transport[e] = 0.;
    bool growing;
    unsigned closed;
    const double exposure = open_time_fraction(step,param,var,e,growing,closed);
    // A stationary partial simplex contributes only to the explicit flux.
    // An open corner needs an exposed partner even if its own storage is positive.
    const bool fixed_partial_opening = closed && !growing;
    const unsigned open_corners = ((1u << NODES_PER_ELEM)-1u) & ~closed;
    const double beta = var.mat->beta_fluid();
    const double mean_rho = compute_corner_densities(var,e,beta,rho,max_rho);
    const double volume = (*var.volume)[e];
    if (initial && history) cell.frozen_pressure_weight = fixed_partial_opening ? 0 : volume*mobility*mean_rho;
    // For an intact stencil the common part of the upwind
    // densities multiplies the assembled P1 row, since sum grad N=0.
    // Only the density differences need the additional pair bound.
    double min_rho = 0;
    const double common = history ? common_density(step,var,e,cell,rho,min_rho) : 0;
    const double effective = hydraulic_flux(param,var,e,g,mobility,mean_rho,q);
    double gravity_drive[NDIMS] = {}, gravity_velocity[NDIMS];
    gravity_drive[NDIMS-1] = mean_rho*param.control.gravity;
    var.mat->permeability_shape_at(e).apply(gravity_drive, -mobility, gravity_velocity);
    const bool filter_gravity = history && (initial || exponential) && common > 0 && !closed &&
        param.control.gravity != 0 && cell.frozen_pressure_weight > 0;
    double explicit_drift = 0;
    const bool opening = initial && growing;
    double admitted[NODES_PER_ELEM];
    if (opening) first_inflow(step,var,e,cell,q,rho,effective,beta,exposure,admitted);
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const double row = cell.row[i];
        // Use 80% of the frozen diffusion stability interval 2/row.
        // Retain the full safety margin on density and blocked edges.
        // The common P1 cancellation requires equal weights on
        // all incident pairs. Preserve density terms from j < i.
        const bool initially_closed = closed & (1u << i);
        const double bound = common > 0 && (!closed || initially_closed) ?
            (max_rho*row-common)*mobility*volume*(.5/1.6) : max_rho*mobility*volume*row;
        if (!fixed_partial_opening || (open_corners & ~(1u << i)))
            work[NODES_PER_ELEM+i] += initially_closed ? exposure*bound : bound;
        for (int j = i+1; j < NODES_PER_ELEM; ++j) {
            double flux = 0, gravity_flux = 0;
            for (int d = 0; d < NDIMS; ++d) {
                const double face = -volume/NODES_PER_ELEM*(g[d][i]-g[d][j]);
                flux += face*q[d];
                gravity_flux += face*gravity_velocity[d];
            }
            if (var.mat->has_opening_material) {
                if (initially_closed || (closed & (1u << j))) {
                    flux *= exposure;
                    gravity_flux *= exposure;
                }
                if (step->mass[conn[flux >= 0 ? i : j]] == 0) flux = 0;
                else if (opening) flux *= admitted[flux >= 0 ? j : i];
            }
            flux *= flux >= 0 ? rho[i] : rho[j];
            // Bound the density derivative of the physical operator,
            // before converting the pair flux to an RKL increment.
            const double density_row = beta*(std::fabs(flux)+max_rho*std::fabs(gravity_flux));
            if (history) drift += density_row;
            if (filter_gravity)
                explicit_drift += beta*(std::fabs(flux)+(max_rho-min_rho)*std::fabs(gravity_flux));
            if (history && !exponential) {
                auto &h = history[e*edges_per_element+pair_index(i,j)];
                flux = integrate(h,flux);
                // The integrated transfer can reverse direction.
                if (integration_stage_index && var.mat->has_opening_material &&
                    step->mass[conn[flux >= 0 ? i : j]] == 0) {
                    flux = 0;
                    h.constrain(0,stage_weight,false);
                }
            }
            if (var.mat->has_opening_material) step->edge_flux[e][pair_index(i,j)] = flux;
            work[i] += flux; work[j] -= flux;
            work[2*NODES_PER_ELEM+i] += std::max(0.0,flux);
            work[2*NODES_PER_ELEM+j] += std::max(0.0,-flux);
            work[NODES_PER_ELEM+i] += density_row;
            work[NODES_PER_ELEM+j] += density_row;
            if (thermal) add_pair_heat_flux(step,var,e,i,j,flux,conductance);
        }
    }
    if (history) {
        double response_drift = drift;
        if (filter_gravity) {
            const double gravity_dot_velocity = -gravity_velocity[NDIMS-1]*param.control.gravity;
            response_drift = std::min(drift,gravity_drift_bound(cell,volume,mean_rho,
                min_rho*beta*max_rho,gravity_dot_velocity,explicit_drift));
        }
        cell.drift = exponential ? response_drift : drift;
        if (initial) cell.exponential_drift = response_drift;
    }
    step->transport[e].copy_from(work);
}

namespace {
constexpr int invalid_row = 1, invalid_heat = 2, settled_front = 4, transient_flow = 8, curved = 16, changing = 32;
}

struct HydraulicStep::HydraulicNodeLimits {
    PressureFaces faces;
    double fluid_specific_heat, well_peak, startup_limit, elapsed, span, remaining_spans;
    bool thermal, wells, points, host_pores, stabilized, short_start;
    bool classify, internal_flow_only, adapt, check_equilibrium, exponential, local_steps;

    struct Row { double rate, outgoing, bound, drift, exponential_drift, source, energy_rate, heat_row; };
    Row sum_flux_rates(const HydraulicStep *step, const Variables &var, int n,
                       const TransportGeometry *element_geometry, double &motion_limit) const;
    bool draining_only(const HydraulicStep *step, const Variables &var, int n, double outgoing) const;
    void accumulate(HydraulicStep *step, const Variables &var, int n, const TransportGeometry *element_geometry,
                    const uint *porous_tags, const double *initial_slope, const double *fast_node_dt_limit,
                    double &limit, double &drain, double &motion_limit, double &drift_limit,
                    double &exponential_limit, double &defect, double &exchange, int &transport_flags) const;
};

#pragma acc routine seq
inline HydraulicStep::HydraulicNodeLimits::Row HydraulicStep::HydraulicNodeLimits::sum_flux_rates(
    const HydraulicStep *step, const Variables &var, int n, const TransportGeometry *element_geometry,
    double &motion_limit) const
{
    Row sum{};
    bool has_explicit_row = false;
    const int *patch = var.support.patch(n), *local = var.support.local(n);
    for (int k = 0; k < var.support.size(n); ++k) {
        // Only an active retention slope invalidates the frozen
        // mobility estimate. A saturated law has no such slope.
        if (stabilized && var.mat->active_retention && (*var.ppressure)[n] < 0 &&
            element_effective_saturation(*var.mat,patch[k],(*var.ppressure)[n]) < 1)
            motion_limit = 0;
        const auto work = step->transport[patch[k]];
        const double row = work[NODES_PER_ELEM+local[k]];
        if (stabilized && row > 0) {
            const auto &cell = element_geometry[patch[k]];
            // A flux outside the frozen operator keeps its own full row
            // limit at setup and at every subsequent exponential stage.
            const bool explicit_flux = cell.frozen_pressure_weight == 0;
            sum.drift += exponential && explicit_flux ? row : cell.drift;
            if (elapsed == 0) {
                sum.exponential_drift += explicit_flux ? row : cell.exponential_drift;
                has_explicit_row |= explicit_flux;
            }
        }
        sum.rate -= work[local[k]];
        sum.bound += row;
        sum.outgoing += work[2*NODES_PER_ELEM+local[k]];
        if (thermal) {
            sum.energy_rate -= step->aux_transport[patch[k]][local[k]];
            sum.heat_row += step->aux_transport[patch[k]][NODES_PER_ELEM+local[k]];
        }
    }
    // A constant volume flux changes mass through the fluid density. Include
    // that pressure sensitivity in the same local storage bound as Darcy flow.
    const double boundary = step->boundary_rate[n];
    sum.bound += var.mat->beta_fluid()*std::fabs(boundary);
    sum.source = (wells ? nodal_fluid_density(var,n)*
        (std::fabs((*var.fluid_source)[n])*well_peak) : 0) + (points ? step->source_rate[n] : 0);
    sum.outgoing += sum.source;
    sum.bound += var.mat->beta_fluid()*sum.source;
    if (has_explicit_row) sum.exponential_drift /= 1-relative_change_limit;
    return sum;
}

#pragma acc routine seq
inline bool HydraulicStep::HydraulicNodeLimits::draining_only(
    const HydraulicStep *step, const Variables &var, int n, double outgoing) const
{
    if (!host_pores && outgoing == 0) return true;
    const int *patch = var.support.patch(n), *local = var.support.local(n);
    // A tiny inflow can round away in the net rate. Inspect ambiguous pairs only.
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k], a = local[k];
        if (host_pores && step->reference[e][fluid_phi] > 0) return false;
        if (outgoing == 0) continue;
        for (int b = 0; b < NODES_PER_ELEM; ++b) {
            if (a == b) continue;
            const int i = std::min(a,b), j = std::max(a,b);
            const double flux = step->edge_flux[e][pair_index(i,j)];
            if (a == i ? flux < 0 : flux > 0) return false;
        }
    }
    return true;
}

#pragma acc routine seq
inline void HydraulicStep::HydraulicNodeLimits::accumulate(
    HydraulicStep *step, const Variables &var, int n, const TransportGeometry *element_geometry,
    const uint *porous_tags, const double *initial_slope, const double *fast_node_dt_limit,
    double &limit, double &drain, double &motion_limit, double &drift_limit, double &exponential_limit,
    double &defect, double &exchange, int &transport_flags) const
{
    const double interval = step->interval;
    // Publish only complete sums. During RKL2 each donor must read the
    // same starting inventory, including across the ownership boundary.
    if (stabilized && var.mat->has_opening_material) step->candidate_mass[n] = step->mass[n];
    const auto sum = sum_flux_rates(step,var,n,element_geometry,motion_limit);
    const double boundary_rate = step->boundary_rate[n];
    const double rate = sum.rate+boundary_rate;
    const double outgoing = sum.outgoing+std::max(0.,-boundary_rate);
    step->rate[n] = sum.rate;
    step->outgoing[n] = sum.outgoing;
    const double mass = step->mass[n], lag = step->fixed_stress_mass_per_pressure[n], slope = step->storage_slope[n];
    const int *patch = var.support.patch(n);
    const double row = sum.bound, source = sum.source, drift = sum.drift;
    if (!(std::isfinite(rate) && row >= 0 && std::isfinite(row) &&
          outgoing >= 0 && std::isfinite(outgoing) && slope >= 0 && std::isfinite(slope) &&
          (slope+lag > 0 || mass == 0))) {
        transport_flags |= invalid_row;
        return;
    }
    // Explicit Euler: the absolute Jacobian row bounds the rate
    // per unit pressure. Use half a row time for changing nonlinear
    // coefficients and retain half the donor inventory. Apply the
    // same margin to enthalpy and natural faces. A dry patch has
    // no depletion time until the mass inverse accepts water.
    // A prescribed pressure is not an unknown in the diffusion
    // operator. Its inventory and heat still constrain transport.
    // Without local time stepping its row still bounds the common step.
    const bool free = pressure_boundary(n,var,faces,porous_tags) < 0;
    double bound = (free || !local_steps) && row > 0 && slope+lag > 0 ?
        .5*(slope+lag)/row : std::numeric_limits<double>::max();
    const bool vented = var.mat->has_opening_material && source == 0 &&
        (*var.water_saturation_in_new_pores)[n] < 1 && (*var.ppressure)[n] == 0 && free;
    // At vent pressure an isolated or draining opening changes fill,
    // not pressure. Keep its local clock and donor limit. Any incoming
    // flux restores the saturated bound before advancing the front.
    // Without local time stepping every row bounds the common step.
    const bool inactive = local_steps && internal_flow_only && vented && rate == -outgoing &&
                          draining_only(step,var,n,outgoing);
    // RKL2 keeps the full drift limit. The exponential estimate
    // applies only when the selected pressure rows absorb diffusion.
    if (stabilized && free && !inactive && slope+lag > 0) {
        if (drift > 0) drift_limit = std::min(drift_limit,.5*(slope+lag)/drift);
        if (elapsed == 0 && sum.exponential_drift > 0)
            exponential_limit = std::min(exponential_limit,.5*(slope+lag)/sum.exponential_drift);
    }
    if (outgoing > 0 && mass > 0) {
        if (vented) drain = std::min(drain,mass/outgoing);
        else {
            const double depletion = .5*mass/outgoing;
            bound = std::min(bound,depletion);
            if (stabilized) motion_limit = std::min(motion_limit,depletion);
        }
    }
    if (check_equilibrium) {
        // Check both directions. Cancellation in the net flow
        // alone does not imply equilibrium.
        if (step->initial_split[n] != 0 || interval*std::max(outgoing,outgoing+rate) >
            std::numeric_limits<double>::epsilon()*mass)
            transport_flags |= changing;
        for (int k = 0; k < var.support.size(n); ++k)
            if (step->reference[patch[k]][fluid_shear_motion] != 0) transport_flags |= changing;
    }
    // Use the motion allowance for both the flux estimate of
    // log-density change and the observed fast-row pressure change.
    if (adapt && free && slope+lag > 0 &&
        (std::fabs(rate)*interval*var.mat->beta_fluid() > relative_change_limit*(slope+lag) ||
         (bound < interval && std::fabs((*var.ppressure)[n]-step->initial_pressure[n]) >
          relative_change_limit*std::fabs(step->initial_pressure[n]))))
        transport_flags |= transient_flow;
    // Embedded right-rectangle defect at the first common time.
    // Compare the actual mass transfer with the endpoint flux
    // over that span. Use net transport with a gross-flow floor so
    // near cancellation cannot dominate the relative error.
    if (adapt && free && slope > 0 && bound < (short_start ? rkl2_damping_cycles : rkl2_damping_cycles-1)*interval) {
        const double moved = (step->target[n]-step->initial_mass[n])-step->target_roundoff[n];
        defect = std::max(defect,std::fabs(span*rate-moved));
        const double gross = span*(2*outgoing+rate);
        const double net = std::max(std::fabs(moved),span*std::fabs(rate));
        exchange = std::max(exchange,std::max(net,min_gross_exchange_fraction*gross));
        if (remaining_spans*std::fabs((*var.ppressure)[n]-step->initial_pressure[n]) >
            relative_change_limit*std::fabs(step->initial_pressure[n]))
            transport_flags |= curved;
    }
    if (initial_slope && bound < startup_limit && initial_slope[n] == 0 && step->initial_mass[n] == 0) {
        // For a pore growing from zero, M/t estimates the filling
        // rate at fixed pressure. Keep Euler through saturation and
        // while the excess flux over one span could change p by p.
        // This selects the integrator only. Both use the full EOS.
        const double p = (*var.ppressure)[n];
        const bool settled = p > 0 &&
            std::fabs(rate*elapsed-mass)*span <= (slope+lag)*p*elapsed;
        transport_flags |= settled ? settled_front : transient_flow;
    }
    if (!fast_node_dt_limit || fast_node_dt_limit[n] == 0) {
        if (!inactive) limit = std::min(limit,bound);
    } else if (bound < (1-relative_change_limit)*fast_node_dt_limit[n] ||
             std::fabs((*var.ppressure)[n]-step->initial_pressure[n])*var.mat->beta_fluid() > relative_change_limit)
        limit = 0;
    if (classify) {
        // Resolve first wetting and a draining film on the fine clock.
        if (mass == 0 && rate != 0) bound = 0;
        if (vented && outgoing > 0) bound = std::min(bound,.5*mass/outgoing);
        step->local_limit[n] = bound;
        // Frozen geometry pressure rate for the slow midpoint sample.
        if (!var.mat->active_retention) {
            auto &pressure_rate = step->source_rate;
            pressure_rate[n] = free && !vented && slope+lag > 0 ? rate/(slope+lag) : 0;
        }
    }
    if (thermal) {
        const double split = free ? lag*((*var.ppressure)[n]-step->initial_pressure[n]) : 0.;
        const double capacity = (*var.solid_capacity)[n]+fluid_specific_heat*(mass+split);
        step->energy_rate[n] = sum.energy_rate;
        double heat_row = sum.heat_row;
        heat_row += fluid_specific_heat*source + (points ? std::fabs(var.mat->alpha_fluid())*step->source_heat[n] : 0);
        if (!(capacity > 0 && std::isfinite(capacity))) {
            transport_flags |= invalid_heat;
            return;
        }
        if (heat_row > 0) {
            const double heat_limit = .5*capacity/heat_row;
            limit = std::min(limit,heat_limit);
            if (classify) step->local_limit[n] = std::min(step->local_limit[n],heat_limit);
        }
    }
}

HydraulicStep::StageFluxAssembler HydraulicStep::prepare_stage_fluxes(const Subcycle &run, Substep &pass) const
{
    StageFluxAssembler flux;
    flux.fluid_specific_heat = run.fluid_specific_heat;
    flux.thermal = run.thermal;
    flux.initial = run.elapsed == 0;
    flux.host_pores = run.host_pores;
    flux.exponential = run.use_exponential_integration;
    flux.integration_stage_index = run.integration_stage_index;

    const int k = flux.exponential ?
        int(run.hydraulic_substeps%run.exponential_substeps_per_cycle)+1 : run.integration_stage_index+1;
    flux.mu = run.integration_stage_index ? (2.-1./k)*legendre_weight(k)/legendre_weight(k-1) : 0;
    flux.nu = run.integration_stage_index ? (1./k-1.)*legendre_weight(k)/legendre_weight(k-2) : 0;
    // Differences of the RKL2 stage times in units of w times span.
    flux.stage_weight = k == 1 ? 1./3 : k == 2 ? 2./3 : .5*k;
    pass.integration_stage_number = k;
    pass.integration_stage_weight = flux.stage_weight;
    return flux;
}

HydraulicStep::HydraulicNodeLimits HydraulicStep::prepare_node_limits(
    const Param &param, const Variables &var, const Subcycle &run, bool refresh) const
{
    HydraulicNodeLimits limits;
    limits.faces = run.faces;
    limits.fluid_specific_heat = run.fluid_specific_heat;
    limits.thermal = run.thermal;
    limits.wells = run.wells;
    limits.points = run.points;
    limits.host_pores = run.host_pores;
    limits.well_peak = run.wells ? period_peak(param.bc.well_period_time,param.bc.well_period_ratio,
                                              var.time,run.elapsed-interval,0) : 0;
    limits.internal_flow_only = !run.has_flux && !run.has_source && !run.thermal;
    limits.local_steps = param.control.has_local_time_stepping;

    limits.elapsed = run.elapsed;
    limits.span = run.span;
    limits.startup_limit = run.startup_limit;
    limits.stabilized = run.stabilized;
    limits.short_start = run.short_start;
    limits.exponential = run.use_exponential_integration;
    limits.classify = run.multirate && refresh && !(limits.exponential && run.exponential_substeps_per_cycle == 1);
    limits.check_equilibrium = run.stabilized && run.elapsed == 0 && run.deformation == 0 &&
        !var.mat->has_opening_material;
    limits.adapt = run.stabilized && !limits.exponential && !run.euler_steps && !run.uses_split_rkl_cycles &&
        run.integration_cycle_index == 1 && !run.integration_stage_index;
    limits.remaining_spans = limits.adapt && run.short_start ? (interval-run.span)/run.span : rkl2_damping_cycles-1;
    return limits;
}

void HydraulicStep::assemble_flux_rates(const Param &param, Variables &var, Subcycle &run, Substep &pass)
{
    const bool refresh = run.time_since_lts_sync == 0;
    // GCC 8 requires non-const objects in shared(). Both kernels use only const methods.
    auto flux = prepare_stage_fluxes(run,pass);
    auto node_limits = prepare_node_limits(param,var,run,refresh);

    const int owned_nodes = run.owned_nodes;
    const int elements = run.reuse_flux ? 0 : refresh ? var.nelem : run.fine_elements;
    const int nodes = refresh ? owned_nodes : run.fine_nodes;
    run.reuse_flux = false;
    auto *const step = this;
    auto *element_geometry = geometry.data();
    const auto *conductance_rows = conduction.empty() ? nullptr : conduction.data();
    auto *history = run.stabilized ? flux_history.data() : nullptr;
    const auto *omitted = run.deferred.empty() ? nullptr : run.deferred.data();
    const uint *porous_tags = run.porous_tags;
    const auto *fast_node_dt_limit = run.use_exponential_integration ? run.fast_node_dt_limit.data() : nullptr;
    // First wetting can expose a fast unknown even on an Euler start.
    const bool check_front = run.startup_limit > 0 && refresh && !flux.initial;
    const double *initial_slope = check_front ? saved_slope.data() : nullptr;

    // This relative log-volume allowance is a heuristic, independent of the diffusion bound.
    double motion_limit = run.deformation > relative_change_limit ? interval*relative_change_limit/run.deformation : interval;
    double limit = motion_limit;
    double drain = std::numeric_limits<double>::max(), drift_limit = drain, exponential_limit = drain;
    double defect = 0, exchange = 0;
    int transport_flags = 0;
    // Assemble face pairs before reducing their nodal rates and limits.
    // The implicit barrier between the two loops is required.
#if defined(_OPENMP) && !defined(ACC)
    const bool short_start = run.short_start;
    auto &partial = run.partial;
    int workers = 1;
    #pragma omp parallel default(none) shared(param,var,partial,workers,flux,node_limits) \
        firstprivate(owned_nodes,step,porous_tags,refresh,nodes,short_start,fast_node_dt_limit,initial_slope) \
        firstprivate(limit,drain,motion_limit,defect,exchange,drift_limit,exponential_limit,transport_flags) \
        firstprivate(omitted,element_geometry,conductance_rows,history,elements) if(elements >= 128 || nodes >= 128)
    {
    #pragma omp for schedule(static,short_start ? 1+(elements-1)/omp_get_num_threads() : 8)
#endif
    #pragma acc parallel loop gang vector deviceptr(omitted,element_geometry,conductance_rows,history) copyin(step[0:1]) \
        firstprivate(flux) if(des_acc_offload_enabled() && var.nelem >= 256)
    for (int idx = 0; idx < elements; ++idx) {
        const int e = elements == var.nelem ? idx : step->fine_element[std::size_t(var.nelem)+idx];
        if (!refresh && elements == var.nelem && !(step->fine_element[e] & 1)) continue;
        if (omitted && omitted[e] >= 0) continue;
        flux.assemble(step,param,var,e,element_geometry[e],
                      conductance_rows ? conductance_rows[e].data() : nullptr,history);
    }
#if defined(_OPENMP) && !defined(ACC)
    #pragma omp for schedule(static,short_start ? 1+(nodes-1)/omp_get_num_threads() : 8) nowait
#endif
    #pragma acc parallel loop gang vector firstprivate(owned_nodes,refresh,node_limits) \
        deviceptr(element_geometry,porous_tags,initial_slope,fast_node_dt_limit) copyin(step[0:1]) \
        reduction(min:limit,drain,motion_limit,drift_limit,exponential_limit) \
        reduction(max:defect,exchange) reduction(|:transport_flags) if(des_acc_offload_enabled() && var.nnode >= 256)
    for (int j = 0; j < nodes; ++j) {
        const int n = nodes == owned_nodes ? j : step->fine_node[std::size_t(owned_nodes)+j];
        if (!refresh && nodes == owned_nodes && !(step->fine_node[n] & 1)) continue;
        node_limits.accumulate(step,var,n,element_geometry,porous_tags,initial_slope,fast_node_dt_limit,
                               limit,drain,motion_limit,drift_limit,exponential_limit,defect,exchange,transport_flags);
    }
#if defined(_OPENMP) && !defined(ACC)
        const int t = omp_get_thread_num();
        if (!t) workers = omp_get_num_threads();
        partial[t] = {limit,drain,motion_limit,defect,exchange,drift_limit,exponential_limit,transport_flags};
    }
    for (int t = 0; t < workers; ++t) {
        const auto &p = partial[t];
        limit = std::min(limit,p.limit);
        drain = std::min(drain,p.drain);
        drift_limit = std::min(drift_limit,p.drift);
        exponential_limit = std::min(exponential_limit,p.exponential_limit);
        motion_limit = std::min(motion_limit,p.motion);
        defect = std::max(defect,p.defect);
        exchange = std::max(exchange,p.exchange);
        transport_flags |= p.flags;
    }
#endif
    if (transport_flags & invalid_row)
        die(EXIT_RUNTIME_NAN,"Invalid finite-density transport coefficients.");
    if (transport_flags & invalid_heat)
        die(EXIT_RUNTIME_NAN,"Finite-density sensible heat has nonpositive constrained capacity.");
    pass.explicit_dt_limit = limit;
    pass.donor_emptying_time = drain;
    pass.drift_limit = drift_limit;
    pass.exponential_limit = exponential_limit;
    pass.motion_limit = motion_limit;
    pass.defect = defect;
    pass.exchange = exchange;
    // No active flux, storage motion or carried split needs damping.
    pass.steady = node_limits.check_equilibrium && !(transport_flags & changing);
    pass.smooth = !(transport_flags & curved);
    pass.transient = transport_flags & transient_flow;
    pass.stabilized_restart_allowed = (transport_flags & (settled_front | transient_flow)) == settled_front;
    pass.adapt = node_limits.adapt;
    pass.classify = node_limits.classify;
#ifdef USEMPI
    pass.check_front = check_front;
#endif
}

double HydraulicStep::boundary_flux_limit(const Param &param, const Variables &var, int owned_nodes,
                                           double time, double limit) const
{
    // Each natural face has its own peak over the remaining interval.
    double boundary_peak[nbdrytypes_hydro] = {};
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        if (param.bc.hbc_type[side] != hbc_outward_flux) continue;
        boundary_peak[side] = std::fabs(param.bc.hbc_val[side]) * period_peak(
            param.bc.hbc_period_time[side], param.bc.hbc_period_ratio[side], var.time, time, 0);
    }
    flux_facets(param.bc,var,[&](int side, int, int, const int *nodes, double area) {
        const double volume_rate = boundary_peak[side]*area/NODES_PER_FACET;
        for (int j = 0; j < NODES_PER_FACET; ++j) {
            const int n = nodes[j];
            if (n >= owned_nodes) continue;
            const double flux = volume_rate*nodal_fluid_density(var,n);
            if (flux > 0 && mass[n] > 0) {
                const double slope = storage_slope[n];
                limit = std::min({limit,.5*mass[n]/flux,.5*(slope+fixed_stress_mass_per_pressure[n])
                    /(var.mat->beta_fluid()*flux)});
            }
        }
    });
    return limit;
}

#ifdef USEMPI
void HydraulicStep::Substep::reduce_bounds(const Subcycle &run, bool opening)
{
    const bool start_cycle = run.stabilized && run.elapsed == 0;
    // Share the fourth slot between restart and cycle selection.
    // A transient on any rank vetoes coarsening.
    const double state = transient ? -1. : (stabilized_restart_allowed || !smooth) ? 0. : 1.;
    // Startup and curvature sampling occur on different passes.
    double bounds[] = {explicit_dt_limit,donor_emptying_time,motion_limit,state,drift_limit,
                       start_cycle ? exponential_limit : -defect,-exchange};
    if (start_cycle) bounds[3] = steady;
    run.mpi->minimum(bounds,adapt ? 7 : start_cycle ? 6 : run.stabilized ? 5 : check_front ? 4 : classify ? 3 :
                 opening ? 2 : 1);
    if (start_cycle) {
        steady = bounds[3] != 0;
        exponential_limit = bounds[5];
    }
    if (check_front) stabilized_restart_allowed = bounds[3] == 0;
    if (adapt) {
        transient = bounds[3] < 0;
        smooth = bounds[3] > 0;
        defect = -bounds[5];
        exchange = -bounds[6];
    }
    explicit_dt_limit = bounds[0];
    donor_emptying_time = bounds[1];
    if (run.stabilized) drift_limit = bounds[4];
    if (classify || run.stabilized) motion_limit = bounds[2];
}
#endif

void HydraulicStep::compute_fluxes_and_dt(const Param &param, Variables &var, Subcycle &run, Substep &pass)
{
    const double time = run.elapsed-interval;
    if (param.control.has_local_time_stepping && run.has_flux)
        compute_prescribed_flux_rates(param,var,run);
    if (run.points) {
        std::fill(source_rate.begin(),source_rate.end(),0.0);
        std::fill(source_heat.begin(),source_heat.end(),0.0);
        FluidSource source{param,var,source_rate,source_heat,true};
        deposit_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,time,0,fluid_point_source,&source,nullptr,true);
    }
    assemble_flux_rates(param,var,run,pass);
    if (run.has_flux)
        pass.explicit_dt_limit = boundary_flux_limit(param,var,run.owned_nodes,time,pass.explicit_dt_limit);
#ifdef USEMPI
    if (run.mpi) pass.reduce_bounds(run,var.mat->has_opening_material);
#endif
    pass.dt = std::min(pass.explicit_dt_limit,interval-run.elapsed);
}

namespace {
// Positive layers count links to exterior storage (layer zero).
constexpr double unassigned_pore = -1, isolated_pore = -2, rejected_pore = -3;
}

bool HydraulicStep::collect_equilibrium_cells(const Variables &var, const Subcycle &run, const int_vec &nodes, int_vec &cells) const
{
    const auto &pore_layer = trial_pressure;
    // Every owner has the complete star of its nodes. A shared simplex
    // needs one evaluation per rank even with several fast corners.
    auto collect = [&](int n) {
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
            if (transport[e][NODES_PER_ELEM+i] > 0) cells.push_back(e);
        }
    };
    for (int n : nodes) collect(n);
    bool halo = false;
    for (int n = run.owned_nodes; n < var.nnode; ++n)
        if (pore_layer[n] > 0) {
            halo = true;
            collect(n);
        }
    halo = mpi_any(var,halo);
    std::sort(cells.begin(),cells.end());
    cells.erase(std::unique(cells.begin(),cells.end()),cells.end());
    return halo;
}

void HydraulicStep::exclude_unresolved_pores(const Variables &var, int owned_nodes, int_vec &cells)
{
    auto &pore_layer = trial_pressure;
    bool invalid;
    do {
        mpi_sync(var,pore_layer,MpiEntity::Node);
        invalid = false;
        for (int e : cells) {
            const auto conn = (*var.connectivity)[e];
            bool reject = false;
            for (int j = 0; j < NODES_PER_ELEM; ++j) reject |= pore_layer[conn[j]] == rejected_pore;
            if (reject)
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    if (conn[j] < owned_nodes && pore_layer[conn[j]] > 0) {
                        pore_layer[conn[j]] = rejected_pore;
                        invalid = true;
                    }
        }
    } while (mpi_any(var,invalid));
    cells.erase(std::remove_if(cells.begin(),cells.end(),[&](int e) {
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            if (pore_layer[(*var.connectivity)[e][j]] == rejected_pore) return true;
        return false;
    }),cells.end());
}

void HydraulicStep::route_equilibrium_residual(const Variables &var, Subcycle &run, const int_vec &cells,
                                    const std::vector<int_vec> &layers, bool halo)
{
    auto &residual_per_weight = source_rate;
    const auto &pore_layer = trial_pressure;
    // Route the roundoff residual to exterior storage along decreasing
    // graph distance. All owners see the same weights on shared cells.
    for (int depth = int(layers.size()); depth > 0; --depth) {
        for (int n : layers[depth-1]) {
            if (pore_layer[n] <= 0) continue;
            double weight = 0;
            for (int k = 0; k < var.support.size(n); ++k) {
                const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
                const auto conn = (*var.connectivity)[e];
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    if (pore_layer[conn[j]] == depth-1 && (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] > 0)
                        weight += transport[e][NODES_PER_ELEM+i];
            }
            residual_per_weight[n] = boundary_rate[n]/weight;
        }
#ifdef USEMPI
        if (halo) run.mpi->exchange_active({{residual_per_weight.data(),1}});
#endif
        for (int e : cells) {
            const auto conn = (*var.connectivity)[e];
            double correction = 0;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                if (pore_layer[conn[i]] == depth && (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] > 0)
                    correction += residual_per_weight[conn[i]]*transport[e][NODES_PER_ELEM+i];
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                if (pore_layer[conn[j]] == depth-1 && (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] > 0)
                    boundary_rate[conn[j]] += correction;
        }
    }
    for (int e : cells)
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = (*var.connectivity)[e][j];
            if (pore_layer[n] == 0 && n < run.owned_nodes && boundary_rate[n] != 0)
                run.exchange.emplace_back(n,boundary_rate[n]);
            boundary_rate[n] = 0;
        }
}

struct HydraulicStep::PoreBalance {
    double_vec inverse, change, bulk, previous;
    std::vector<unsigned char> failed;
    explicit PoreBalance(std::size_t n) : inverse(n), change(n), bulk(n), previous(n), failed(n) {}
};

void HydraulicStep::solve_equilibrium_pressure(const Param &param, const Variables &var, Subcycle &run,
                                               const int_vec &nodes, const int_vec &cells, bool halo,
                                               PoreBalance &work)
{
    const auto &pore_layer = trial_pressure;
    auto &equilibrium_pressure = candidate_mass;
    auto &next_trial_pressure = source_rate;
    const auto count = nodes.size();
    // Test progress in units of the EOS resolution. Require at
    // least one more resolved bit per mantissa-length of sweeps.
    constexpr double eps = std::numeric_limits<double>::epsilon();
    std::fill(work.previous.begin(),work.previous.end(),std::numeric_limits<double>::max());
    for (int sweep = 0; ; ++sweep) {
        for (int n : nodes) boundary_rate[n] = 0;
        for (int e : cells) {
            const auto flux = pore_equilibration_flux(param,var,e,-1,0,geometry[e].grad,mass,1.,equilibrium_pressure.data());
            const auto conn = (*var.connectivity)[e];
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                if (pore_layer[conn[j]] > 0) boundary_rate[conn[j]] += flux[j];
        }
        bool more = false;
        for (std::size_t i = 0; i < count; ++i) {
            const int n = nodes[i];
            const double dp = work.inverse[i]*(boundary_rate[n]-work.change[i]/interval);
            const double defect = std::fabs(dp)/(std::fabs(equilibrium_pressure[n])+work.bulk[i]);
            if (!std::isfinite(dp) || std::fabs(dp) >= work.bulk[i]) work.failed[i] = 1;
            if (sweep && sweep % std::numeric_limits<double>::digits == 0) {
                if (defect > eps && defect >= .5*work.previous[i]) work.failed[i] = 1;
                work.previous[i] = std::max(eps,defect);
            }
            more |= !work.failed[i] && defect > eps;
            next_trial_pressure[n] = work.failed[i] ? equilibrium_pressure[n] : equilibrium_pressure[n]+dp;
        }
        if (!(halo ? mpi_any(var,more) : more)) break;
        for (int n : nodes) equilibrium_pressure[n] = next_trial_pressure[n];
#ifdef USEMPI
        if (halo) run.mpi->exchange_active({{equilibrium_pressure.data(),1}});
#endif
    }
}

// Eliminate only grounded, rapidly equilibrating rows. In the linear
// limit these are the two Dirichlet problems for the endpoint and mean
// of C p' = r(p). Use explicit residual relaxation on the small patch,
// retaining the actual gravity and upwind density in each evaluation.
void HydraulicStep::compute_equilibrium_fluxes(const Param &param, const Variables &var, Subcycle &run,
                                               const int_vec &nodes, const std::vector<int_vec> &layers)
{
    auto &pore_layer = trial_pressure;
    int_vec cells;
    const bool halo = collect_equilibrium_cells(var, run, nodes, cells);
    const auto count = nodes.size();
    PoreBalance work(count);
    double_vec end(count), stored(count);
    for (std::size_t i = 0; i < count; ++i) {
        const int n = nodes[i];
        double row = 0;
        for (int k = 0; k < var.support.size(n); ++k)
            row += transport[var.support.patch(n)[k]][NODES_PER_ELEM+var.support.local(n)[k]];
        // Undo the enlarged Legendre interval when taking explicit
        // pseudo-time steps. No physical clock advances in this loop.
        work.inverse[i] = (run.stabilized ? .5/1.6 : 1.)/row;
        work.bulk[i] = 1/var.mat->beta_fluid();
    }
    auto &equilibrium_pressure = candidate_mass;
    for (int e : cells)
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = (*var.connectivity)[e][j];
            equilibrium_pressure[n] = initial_pressure[n];
            boundary_rate[n] = 0;
        }
    solve_equilibrium_pressure(param, var, run, nodes, cells, halo, work);
    for (std::size_t i = 0; i < count; ++i) {
        const int n = nodes[i];
        end[i] = equilibrium_pressure[n];
        double slope;
        stored[i] = patch_fluid_content(var,reference,n,end[i],temperature[n],1,slope,
                                        nullptr,&initial_pressure,0,1.);
        if (!(stored[i] > 0 && std::isfinite(stored[i]) && slope > 0)) work.failed[i] = 1;
        else work.change[i] = stored[i]-mass[n];
    }
    solve_equilibrium_pressure(param, var, run, nodes, cells, halo, work);
    // Reject the connected region of a slow or unresolved mode only.
    // The remaining components have disjoint pressure unknowns.
    bool invalid = false;
    for (std::size_t i = 0; i < count; ++i)
        if (work.failed[i] || std::fabs(equilibrium_pressure[nodes[i]]-end[i]) > quasi_steady_tolerance*work.bulk[i]) {
            pore_layer[nodes[i]] = rejected_pore;
            invalid = true;
        }
    if (mpi_any(var, invalid)) exclude_unresolved_pores(var, run.owned_nodes, cells);
    // Use the same signed integral at both endpoints. Never recover a
    // tiny trapped inventory by subtracting two large through-fluxes.
    for (std::size_t i = 0; i < count; ++i) {
        if (pore_layer[nodes[i]] < 0) {
            boundary_rate[nodes[i]] = 0;
            continue;
        }
        boundary_rate[nodes[i]] = -work.change[i];
        run.equilibrium.push_back({nodes[i],end[i],stored[i]});
    }
    for (int e : cells) {
        const auto flux = pore_equilibration_flux(param,var,e,-1,0,geometry[e].grad,mass,1.,equilibrium_pressure.data());
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            boundary_rate[(*var.connectivity)[e][j]] += interval*flux[j];
    }
    route_equilibrium_residual(var, run, cells, layers, halo);
}

void HydraulicStep::find_fast_pores(const Variables &var, const Subcycle &run, double quasi_steady_dt_limit, int_vec &pending)
{
    auto &pore_layer = trial_pressure;
    for (int n = 0; n < run.owned_nodes; ++n) {
        pore_layer[n] = 0;
        if (local_limit[n] >= quasi_steady_dt_limit || storage_slope[n] <= 0 ||
            pressure_boundary(n,var,run.faces,run.porous_tags) >= 0) continue;
        double row = 0;
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
            if ((*var.plastic_volume_strain_increment)[e] != 0 || reference[e][fluid_phi] > 0) {
                row = 0;
                break;
            }
            row += transport[e][NODES_PER_ELEM+i];
        }
        if (.5*storage_slope[n] < quasi_steady_dt_limit*row) {
            pore_layer[n] = unassigned_pore;
            pending.push_back(n);
        }
    }
}

template <class Visit>
static inline void visit_open_neighbours(const Variables &var, const elem_cache &transport, int n, Visit visit)
{
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
        if (transport[e][NODES_PER_ELEM+i] == 0) continue;
        const auto conn = (*var.connectivity)[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            if (i != j && (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] > 0)
                visit(e,i,j,conn[j]);
    }
}

// A rejected row can become an exterior pressure for another row.
// Propagate the rejections across ranks before measuring distances.
void HydraulicStep::exclude_unsafe_pores(const Variables &var, double tol, int_vec &pending)
{
    auto &pore_layer = trial_pressure;
    mpi_sync(var,pore_layer,MpiEntity::Node);
    int_vec remove;
    do {
        remove.clear();
        for (int n : pending) {
            bool safe = true;
            visit_open_neighbours(var,transport,n,[&](int e,int,int j,int r) {
                if (pore_layer[r] < 0) {
                    if ((*var.water_saturation_in_new_pores)[n] < 1 || mass[n] <= 0) safe = false;
                } else if (transport[e][NODES_PER_ELEM+j]*interval >
                           tol*mass[r]*var.mat->beta_fluid()) safe = false;
            });
            if (!safe) remove.push_back(n);
        }
        if (!mpi_any(var,!remove.empty())) break;
        for (int n : remove) pore_layer[n] = 0;
        mpi_sync(var,pore_layer,MpiEntity::Node);
        pending.erase(std::remove_if(pending.begin(),pending.end(),
            [&](int n) {return pore_layer[n] == 0;}),pending.end());
    } while (true);
}

void HydraulicStep::group_connected_pores(const Variables &var, Subcycle &run, int_vec &pending,
                                         std::vector<int_vec> &layers, int_vec &coupled)
{
    auto &pore_layer = trial_pressure;
    for (int depth = 1; ; ++depth) {
        int_vec next;
        for (int n : pending) {
            bool grounded = false;
            visit_open_neighbours(var,transport,n,[&](int,int,int,int r) { grounded |= pore_layer[r] == depth-1; });
            if (grounded) next.push_back(n);
        }
        if (!mpi_any(var,!next.empty())) break;
        for (int n : next) pore_layer[n] = depth;
        mpi_sync(var,pore_layer,MpiEntity::Node);
        pending.erase(std::remove_if(pending.begin(),pending.end(),
            [&](int n) {return pore_layer[n] > 0;}),pending.end());
        layers.emplace_back(std::move(next));
    }
    if (layers.empty()) return;
    for (const auto &layer : layers)
        for (int n : layer) {
            bool shared = false;
            visit_open_neighbours(var,transport,n,[&](int,int,int,int r) { shared |= pore_layer[r] > 0; });
            if (shared) coupled.push_back(n);
            else run.centers.push_back(n);
        }
    // Positive labels identify the coupled unknowns. A scalar secant
    // has no shared flux and can wait until the exterior is updated.
    for (int n : run.centers) pore_layer[n] = isolated_pore;
#ifdef USEMPI
    if (run.mpi) run.mpi->exchange_active({},pore_layer.data());
#endif
}

void HydraulicStep::defer_pore_fluxes(const Variables &var, Subcycle &run)
{
    const auto &pore_layer = trial_pressure;
    run.deferred.assign(std::max(1,var.nelem),-1);
    auto defer = [&](int n) {
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
            if (transport[e][NODES_PER_ELEM+i] == 0) continue;
            if (pore_layer[n] == isolated_pore) run.relaxed_elements.push_back(e);
            run.deferred[e] = i;
            transport[e] = 0.;
            geometry[e].drift = geometry[e].exponential_drift = geometry[e].mobility = 0;
            for (auto &flux : edge_flux[e]) flux = 0;
        }
    };
    for (int n : run.centers) defer(n);
    for (const auto &state : run.equilibrium) defer(state.node);
    for (int n = run.owned_nodes; n < var.nnode; ++n)
        if (pore_layer[n] > 0 || pore_layer[n] == isolated_pore) defer(n);
    // Only the nodal reduction needs repeating. The remaining
    // simplex transfers and the initial RKL history are valid.
    run.reuse_flux = true;
}

HydraulicStep::FluxAssembly HydraulicStep::select_quasi_steady_pores(
    const Param &param, const Variables &var, Subcycle &run, const Substep &pass)
{
    // The patch solve eliminates internal Darcy relaxation only. Keep rows
    // explicit when an external source or boundary flux drives the patch.
    if (run.thermal || run.elapsed != 0 || run.checked_fast_pores || !run.multirate || run.has_source || run.has_flux ||
        param.control.has_PT || !var.mat->has_opening_material || var.mat->active_retention)
        return FluxAssembly::keep;
    // The global minimum only skips the patch search. It must admit
    // the same row times as the local storage/conductance test.
    const double quasi_steady_dt_limit = quasi_steady_tolerance*interval;
    if (!(pass.explicit_dt_limit < quasi_steady_dt_limit)) return FluxAssembly::keep;
    run.checked_fast_pores = true;
    // A time scale alone cannot identify a removable pressure mode.
    // Require a path to exterior storage, and limit its feedback over
    // the entire interval. A closed component retains its constant mode.
    int_vec pending, coupled;
    std::vector<int_vec> layers;
    find_fast_pores(var,run,quasi_steady_dt_limit,pending);
    exclude_unsafe_pores(var,quasi_steady_tolerance,pending);
    group_connected_pores(var,run,pending,layers,coupled);
    if (layers.empty()) return FluxAssembly::keep;
    if (mpi_any(var,!coupled.empty()))
        compute_equilibrium_fluxes(param,var,run,coupled,layers);
    const int count = int(run.centers.size()+run.equilibrium.size());
    if (!mpi_any(var,count != 0)) return FluxAssembly::keep;
    defer_pore_fluxes(var,run);
    if (param.debug.dt)
        std::printf("  Hydraulic relaxed rows at step %d: %zu\n",var.steps,std::size_t(count));
    return FluxAssembly::recompute;
}

// A change between Euler and a stabilized scheme requires a fresh
// assembly at the same physical time, with that scheme's row bound.
HydraulicStep::FluxAssembly HydraulicStep::select_transport_method(
    const Param &param, const Variables &var, Subcycle &run, const Substep &pass)
{
    if (run.stabilized_integration_allowed && run.stabilized) {
        if (!(pass.motion_limit >= interval && interval >= stabilization_step_ratio*pass.dt)) {
            // A loose bound proves nothing about the Euler limit.
            // Reassemble it before taking any step or choosing a clock.
            run.stabilized = false;
            flux_history.clear();
            return FluxAssembly::recompute;
        }
        run.stabilized_integration_allowed = false;
        saved_slope = storage_slope;
    } else if (((run.stabilized_integration_allowed && !run.hydraulic_substeps) || pass.stabilized_restart_allowed) &&
               pass.motion_limit >= interval && interval-run.elapsed >= stabilization_step_ratio*pass.dt) {
        run.stabilized_integration_allowed = false;
        run.stabilized = true;
        resize_flux_history(var.nelem);
        if (pass.stabilized_restart_allowed) {
            // Start fresh polynomials on the remaining time. Preserve
            // the original tangents for a full rollback if needed.
            run.euler_steps = run.hydraulic_substeps;
            // The new pore storage grows roughly as t. Equal ratios of
            // end to start time balance stage counts across cycles.
            run.growth = portable::pow(interval/run.elapsed,1./rkl2_damping_cycles);
            run.startup_limit = 0;
        } else {
            saved_slope = storage_slope;
        }
        return FluxAssembly::recompute;
    } else if (run.stabilized_integration_allowed && !run.hydraulic_substeps && var.mat->has_opening_material &&
               pass.dt < interval && pass.motion_limit >= interval) {
        // The first Euler bound predates any newly filled pressure row.
        // Preserve the original tangent for the same restart and rollback
        // tests used after a rejected stabilized cycle.
        run.startup_limit = pass.dt;
        saved_slope = storage_slope;
    }
    // Exponential Euler for the fully wet stiff subspace. The
    // remaining rows keep their explicit bounds and local clocks.
    if (run.elapsed == 0 && run.stabilized && run.multirate && !run.tried_response && !pass.steady &&
        !var.mat->active_retention && interval >= 4*stabilization_step_ratio*pass.explicit_dt_limit) {
        run.tried_response = true;
        run.rkl_cycle_limit = std::min(pass.motion_limit,pass.drift_limit);
        run.exponential_limit = std::min(pass.motion_limit,pass.exponential_limit);
        run.use_exponential_integration = prepare_pressure_response(var,run,pass.explicit_dt_limit);
        if (run.use_exponential_integration) {
            // Preserve the row selection across local-clock packing.
            run.fast_node_dt_limit.assign(run.owned_nodes,0.);
            for (int n : run.stiff) run.fast_node_dt_limit[n] = local_limit[n];
            run.initial_dt_limit = pass.explicit_dt_limit;
        }
    }
    return FluxAssembly::keep;
}

// Scratch lives only while comparing clocks. The accepted operator and
// its forcing stay in Subcycle, the topology cache survives across steps.
struct HydraulicStep::ResponsePlan {
    HydraulicStep &step;
    const Variables &var;
    Subcycle &run;
    const double span, limit;
    const int owned_nodes;
    // Exponential damping needs no repeated Legendre cycles. Allow
    // fewer full updates, retaining an interior flux evaluation. For
    // shorter steps LTS can use more substeps per synchronization window.
    static constexpr int last_plan = rkl2_damping_cycles + max_lts_ratio - 1;
    double substep_dt[last_plan+1] = {};
    int response_intervals = 0, sync_windows = rkl2_damping_cycles;
    int sync_window_count(int plan) const { return plan < rkl2_damping_cycles ? plan : sync_windows; }
    static int substeps_per_window(int plan) { return std::max(1,plan-rkl2_damping_cycles+1); }
    int first_plan_within_dt_limit = 2;
    int columns = 0, offset = 0, count = 0, selected = 0;
    double global_nodes = 0, global_elements = 0, estimated_rkl_stages = 0, flux_sweep_work = 0;
    double work_per_row = 0;
    std::size_t entries = 0;
    int_vec nodes, excluded, parent, width, position;
    // The extra entries after the pressure rows share the MPI reductions.
    // bounds holds row time limits then link counts for each plan.
    // excluded holds blocked rows, a graph-change flag, then rejected plans.
    double_vec bounds, capacity;
    std::vector<PressureLink> coupling;

    ResponsePlan(HydraulicStep &step, const Variables &var, Subcycle &run, double limit)
        : step(step), var(var), run(run), span(run.span), limit(limit), owned_nodes(run.owned_nodes) {}

    bool has_saturated_storage(int n) const;
    bool build_pressure_step_candidates();
    using PlanFlags = std::array<int,last_plan+1>;
    void exclude_inaccurate_pressure_steps(double row_limit, double log_density_rate, double sync_span,
                                           PlanFlags &excluded_plans) const;
    bool find_stiff_nodes();
    bool index_stiff_nodes(bool valid, const PlanFlags &excluded_plans);
    void assemble_columns();
    void update_graph();
    bool mark_stiff_rows(int plan, int &active);
    void label_pressure_components(std::size_t partition);
    double estimate_response_work(int plan, int active, double visits, double best,
                                  std::size_t &dense_entries) const;
    bool select_hydraulic_substep_count();
    bool sample_storage();
    bool prepare_operator();
    bool prepare_dense(double h);
    void pack_blocks(int_vec &start, int_vec &first, int_vec &order, double_vec &packed);
    bool evaluate_blocks(double h, const int_vec &start, const int_vec &first,
                         double_vec &packed, double_vec &response, bool retain);
    void store_weights(const int_vec &start, const int_vec &first, const int_vec &order,
                       const double_vec &response);
};

bool HydraulicStep::prepare_pressure_response(const Variables &var, Subcycle &run, double limit)
{
    ResponsePlan plan(*this,var,run,limit);
    if (!plan.build_pressure_step_candidates() || !plan.find_stiff_nodes()) return false;
    plan.assemble_columns();
    plan.update_graph();
    if (!plan.select_hydraulic_substep_count() || !plan.sample_storage()) return false;
    const int original_intervals = run.intervals;
    run.intervals = plan.response_intervals;
    run.span = interval/run.intervals;
    if (plan.prepare_operator()) return true;
    run.intervals = original_intervals;
    run.span = plan.span;
    return false;
}

bool HydraulicStep::ResponsePlan::has_saturated_storage(int n) const
{
    // The fill field measures new pores only. A saturated host
    // can have zero fill if its patch has no opening to fill.
    if (!var.mat->has_opening_material || (*var.water_saturation_in_new_pores)[n] == 1) return true;
    if (!run.host_pores || step.mass[n] <= 0) return false;
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = var.support.patch(n)[k];
        if (var.mat->has_opening_material_fraction(e) && ((*var.plastic_volume_strain_increment)[e] > 0 ||
            (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+var.support.local(n)[k]] > 0))
            return false;
    }
    return true;
}

bool HydraulicStep::ResponsePlan::build_pressure_step_candidates()
{
    // The explicit remainder sets the minimum number of updates.
    // Bound the local work between synchronizations, not the number
    // of synchronizations within a mechanical interval.
    if (!(run.exponential_limit > 0)) return false;
    const double required = step.interval/run.exponential_limit;
    if (required > rkl2_damping_cycles*max_lts_ratio) {
        const double groups = std::ceil(required/((1-relative_change_limit)*max_lts_ratio));
        if (groups > std::numeric_limits<int>::max()/max_lts_ratio) return false;
        sync_windows = int(groups);
    }
    for (int plan = first_plan_within_dt_limit; plan <= last_plan; ++plan)
        substep_dt[plan] = step.interval/sync_window_count(plan)/substeps_per_window(plan);
    while (first_plan_within_dt_limit <= last_plan &&
           substep_dt[first_plan_within_dt_limit] > run.exponential_limit)
        ++first_plan_within_dt_limit;
    if (first_plan_within_dt_limit > last_plan) return false;

    const double damping_cycles = span > run.rkl_cycle_limit ?
        std::ceil(step.interval/((1-relative_change_limit)*run.rkl_cycle_limit)) : rkl2_damping_cycles;
    estimated_rkl_stages = damping_cycles*std::max(3.,odd_rkl_stages(step.interval/damping_cycles,limit));
    return true;
}

void HydraulicStep::ResponsePlan::exclude_inaccurate_pressure_steps(
    double row_limit, double log_density_rate, double sync_span, PlanFlags &excluded_plans) const
{
    // An exterior row uses a frozen flux. Over T/h rectangles its
    // estimated log-density defect is beta T h L |dp/dt| / (2 C),
    // with row time C/(2 L). Use the full synchronization span
    // for rows that can sleep between local updates.
    const double error_limit = 4*relative_change_limit*relative_change_limit*row_limit;
    const double excursion = step.interval*log_density_rate;
    const double frozen_interval = row_limit >= rkl2_damping_cycles*sync_span ? sync_span : 0;
    for (int plan = first_plan_within_dt_limit; plan <= last_plan; ++plan) {
        const double h = substep_dt[plan];
        // Keep the same density range as the fast-row check.
        // A large initial derivative inside the exponential
        // block need not imply a large pressure excursion.
        if (excursion <= relative_change_limit && std::max(h,frozen_interval)*excursion <= error_limit) break;
        if (h <= (1-relative_change_limit)*row_limit) excluded_plans[plan] = 1;
    }
}

bool HydraulicStep::ResponsePlan::find_stiff_nodes()
{
    const auto &pressure_rate = step.source_rate;
    // Collect the union of the candidate clocks once. Only saturated
    // pressure unknowns participate in the frozen diffusion operator.
    bool valid = true;
    PlanFlags inaccurate{};
    const double sync_span = step.interval/sync_windows;
    const double longest_substep = substep_dt[first_plan_within_dt_limit];
    double max_log_rate = run.deformation/step.interval;
    for (int n = 0; n < owned_nodes; ++n) {
        const double bound = step.local_limit[n];
        // New pressure unknowns have no previous tangent to extrapolate.
        if (step.mass[n] == 0 && step.rate[n] != 0)
            max_log_rate = std::numeric_limits<double>::infinity();
        if (!(bound > 0)) continue;
        if (pressure_rate[n] != 0 && bound < std::numeric_limits<double>::max()) {
            const double log_density_rate = std::fabs(pressure_rate[n])*var.mat->beta_fluid();
            max_log_rate = std::max(max_log_rate,log_density_rate);
            exclude_inaccurate_pressure_steps(bound,log_density_rate,sync_span,inaccurate);
        }
        if (bound >= longest_substep/(1-relative_change_limit)) continue;
        if (!has_saturated_storage(n)) {
            // Vented films keep the explicit donor limiter. They
            // impose no pressure mode on the saturated block.
            if ((*var.ppressure)[n] > 0) {
                if (bound < std::min(span,longest_substep)/(1-relative_change_limit)) valid = false;
                for (int plan = first_plan_within_dt_limit; plan < rkl2_damping_cycles; ++plan)
                    if (substep_dt[plan] > (1-relative_change_limit)*bound) inaccurate[plan] = 1;
            }
            continue;
        }
        nodes.push_back(n);
    }
    // For a longer frozen solve keep the estimated log-density and
    // log-volume changes within the local truncation-error budget.
    for (int plan = first_plan_within_dt_limit; plan < rkl2_damping_cycles; ++plan)
        if (max_log_rate*substep_dt[plan] > relative_change_limit*relative_change_limit)
            inaccurate[plan] = 1;
    return index_stiff_nodes(valid,inaccurate);
}

bool HydraulicStep::ResponsePlan::index_stiff_nodes(bool valid, const PlanFlags &excluded_plans)
{
    columns = static_cast<int>(nodes.size());
    double sizes[4];
    sizes[0] = columns;
    sizes[1] = owned_nodes;
    sizes[2] = run.owned_elements;
    sizes[3] = !valid;
#ifdef USEMPI
    if (run.mpi) run.mpi->sum(sizes,4);
#endif
    if (sizes[0] == 0 || sizes[3] != 0 || sizes[0] >= std::numeric_limits<int>::max()-last_plan) return false;
    count = int(sizes[0]);
    global_nodes = sizes[1];
    global_elements = sizes[2];
#ifdef USEMPI
    if (run.mpi) offset = run.mpi->prefix(columns);
#endif
    auto &column_by_node = step.trial_pressure;
    std::fill(column_by_node.begin(),column_by_node.end(),-1.);
    // Append one link count per plan to the existing MPI row-time sum.
    bounds.resize(count+last_plan+1);
    // Column positions are only needed for the winning plan.
    auto &last_stiff_plan = position;
    last_stiff_plan.resize(count);
    for (int i = 0; i < columns; ++i) {
        column_by_node[nodes[i]] = offset+i;
        bounds[offset+i] = step.local_limit[nodes[i]];
        int last = first_plan_within_dt_limit;
        while (last < last_plan && bounds[offset+i] < substep_dt[last+1]/(1-relative_change_limit)) ++last;
        last_stiff_plan[offset+i] = last;
    }
    mpi_sync(var,column_by_node,MpiEntity::Node);
    excluded.resize(count+1+last_plan);
    std::copy(excluded_plans.begin()+1,excluded_plans.end(),excluded.begin()+count+1);
    return true;
}

void HydraulicStep::ResponsePlan::assemble_columns()
{
    const auto &column_by_node = step.trial_pressure;
    const auto *element_geometry = step.geometry.data();
    // Accumulate each P1 coefficient before testing it for a graph edge.
    // Fixed pressure and slow rows receive flux but cannot join blocks.
    coupling.reserve(std::size_t(columns)*NODES_PER_ELEM*NODES_PER_ELEM);
    std::vector<std::size_t> entry_by_row(owned_nodes,0);
    // Owned columns are already compact. Only the halo needs
    // a scan for columns selected by neighbouring ranks.
    const int ghosts = var.nnode-owned_nodes;
    for (int id = 0; id < columns+ghosts; ++id) {
        const int n = id < columns ? nodes[id] : owned_nodes+(id-columns);
        if (column_by_node[n] < 0) continue;
        const int col = int(column_by_node[n]);
        bool full = true;
        const auto begin = coupling.size();
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
            if (step.transport[e][NODES_PER_ELEM+i] == 0) continue;
            const auto conn = (*var.connectivity)[e];
            const auto &g = element_geometry[e].grad;
            // Keep a complete simplex in the symmetric operator or
            // leave all its pairs in the physical, explicit residual.
            // A moving front still requires the original fallback.
            if (var.mat->has_opening_material) {
                // Incomplete stationary elements stay entirely explicit.
                // A blocked endpoint cannot donate or receive mass, but
                // its pressure still enters the physical P1 gradient.
                if (element_geometry[e].frozen_pressure_weight == 0) {
                    for (int j = 0; j < NODES_PER_ELEM; ++j)
                        if ((*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] > 0)
                            full &= has_saturated_storage(conn[j]);
                    continue;
                }
                bool intact = true;
                for (int j = 0; j < NODES_PER_ELEM; ++j) {
                    full &= step.mass[conn[j]] > 0;
                    intact &= step.reference[e][fluid_phi] > 0 ||
                              (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] > 0;
                }
                if (!intact) {
                    full = false;
                    continue;
                }
            }
            double gradient[NDIMS], projected[NDIMS];
            for (int d = 0; d < NDIMS; ++d) gradient[d] = g[d][i];
            var.mat->permeability_shape_at(e).apply(gradient,element_geometry[e].frozen_pressure_weight,projected);
            // Each column sums to zero, including reservoir rows.
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const int r = conn[j];
                if (r >= owned_nodes) continue;
                double diffusion_weight = 0;
                for (int d = 0; d < NDIMS; ++d) diffusion_weight += projected[d]*g[d][j];
                auto &entry = entry_by_row[r];
                if (entry <= begin) {
                    full &= column_by_node[r] >= 0 || has_saturated_storage(r);
                    coupling.push_back({r,col,diffusion_weight});
                    entry = coupling.size();
                } else {
                    coupling[entry-1].value += diffusion_weight;
                }
            }
        }
        if (!full || (n < owned_nodes && begin == coupling.size())) excluded[col] = 1;
    }
}

void HydraulicStep::ResponsePlan::update_graph()
{
    const auto &column_by_node = step.trial_pressure;
    if (!step.pressure_cache) step.pressure_cache = std::make_unique<PressureCache>();
    auto &cache = *step.pressure_cache;
    // Compact endpoints suffice even after renumbering. A change on
    // any owner invalidates all partitions before collective labelling.
    auto &edges = cache.edges;
    const auto &last_stiff_plan = position;
    double *links = bounds.data()+count;
    std::size_t used = 0;
    for (const auto &a : coupling) {
        const int r = int(column_by_node[a.rank_local_node]);
        if (r < 0 || r == a.global_column || a.value == 0) continue;
        // Charge each off-diagonal to the last plan using its row.
        // The other endpoint may become explicit sooner.
        ++links[last_stiff_plan[r]];
        const std::array<int,2> edge = {r,a.global_column};
        if (used == edges.size()) {
            edges.push_back(edge);
            excluded[count] = 1;
        } else if (edges[used] != edge) {
            edges[used] = edge;
            excluded[count] = 1;
        }
        ++used;
    }
    excluded[count] |= used != edges.size();
    edges.resize(used);
#ifdef USEMPI
    if (run.mpi) {
        run.mpi->sum(bounds.data(),int(bounds.size()));
        run.mpi->maximum(excluded.data(),int(excluded.size()));
    }
#endif
    for (int plan = last_plan; plan > first_plan_within_dt_limit; --plan)
        links[plan-1] += links[plan];
    if (excluded[count]) cache.partitions.clear();
}

bool HydraulicStep::ResponsePlan::mark_stiff_rows(int plan, int &active)
{
    const double threshold = substep_dt[plan]/(1-relative_change_limit);
    active = 0;
    bool admissible = true;
    for (int i = 0; i < count; ++i) {
        parent[i] = bounds[i] < threshold ? i : -1;
        if (parent[i] >= 0) {
            ++active;
            admissible &= !excluded[i];
        }
    }
    return admissible;
}

void HydraulicStep::ResponsePlan::label_pressure_components(std::size_t partition)
{
    // The topology is cached. A partition is reusable only for the same active rows.
    auto &cache = *step.pressure_cache;
    if (partition == cache.partitions.size()) cache.partitions.emplace_back();
    auto &labels = cache.partitions[partition];
    if (labels.size() == parent.size() && std::equal(parent.begin(),parent.begin()+count,labels.begin(),
            [](int i, int j) { return (i < 0) == (j < 0); })) {
        parent = labels;
    } else {
        // Join nonzero links across rank boundaries too.
        pressure_components(var,cache.edges,parent);
        labels = parent;
    }
    std::fill(width.begin(),width.end(),0);
    auto &fastest = position;
    for (int i = 0; i < count; ++i) {
        const int root = parent[i];
        if (root < 0) continue;
        if (!width[root] || bounds[i] < bounds[fastest[root]]) fastest[root] = i;
        ++width[root];
    }
}

double HydraulicStep::ResponsePlan::estimate_response_work(int plan, int active, double visits,
                                                            double best, std::size_t &dense_entries) const
{
    const auto &fastest = position;
    double storage = 0, products = 0, doubling = 0;
    const double h = substep_dt[plan];
    for (int i = 0; i < count; ++i) {
        const double n = width[i];
        if (!n) continue;
        storage += n*n;
        products += n*n*n;
        doubling += pressure_doubling_work(n,h/bounds[fastest[i]]);
    }
    const bool fits = storage <= global_elements*NODES_PER_ELEM*NODES_PER_ELEM &&
        storage <= std::numeric_limits<int>::max()-active &&
        products <= (estimated_rkl_stages-visits)*(global_nodes+global_elements);
    dense_entries = fits ? static_cast<std::size_t>(storage) : 0;

    // The row time only prices the action. The assembled operator
    // determines the actual polynomial degree and safety checks.
    const int degree = phi2_chebyshev_degree(h/limit);
    const double off_diagonal_links = bounds[count+plan];
    const double links = active+off_diagonal_links;
    const double sparse = degree ? pressure_series_work(degree,visits,active,links)/work_per_row : best;
    const double dense = fits ? (doubling+3*visits*storage)/work_per_row : best;
    return std::min(dense,sparse);
}

bool HydraulicStep::ResponsePlan::select_hydraulic_substep_count()
{
    auto &cache = *step.pressure_cache;
    parent.resize(count+1);
    width.resize(count);
    // Price dense and matrix-free actions on each admissible plan.
    // One nodal update visits the element corners in the density
    // evaluation, the flux gather and the mass inverse. Express the
    // separate matrix work in equivalent mesh-row visits.
    flux_sweep_work = global_nodes+(edges_per_element+NODES_PER_ELEM)*global_elements;
    const double update_work = flux_sweep_work+2*NODES_PER_ELEM*global_elements;
    const double mean_links = 1+edges_per_element*global_elements/global_nodes;
    work_per_row = 4+3*mean_links;
    double best = estimated_rkl_stages*update_work;
    std::size_t partition = 0, chosen = 0;
    for (int plan = first_plan_within_dt_limit; plan <= last_plan; ++plan) {
        const int cycles = sync_window_count(plan);
        const double visits = cycles*substeps_per_window(plan);
        if (2*visits > estimated_rkl_stages) break;
        if (visits*update_work >= best) break;
        if (excluded[count+plan]) continue;
        int active;
        const bool admissible = mark_stiff_rows(plan,active);
        if (!active) break;
        if (!admissible) continue;

        const std::size_t candidate = partition++;
        label_pressure_components(candidate);
        std::size_t dense_entries;
        const double cost = visits*update_work+estimate_response_work(plan,active,visits,best,dense_entries);
        if (cost >= best) continue;
        best = cost;
        selected = active;
        entries = dense_entries;
        chosen = candidate;
        response_intervals = cycles;
        run.exponential_substeps_per_cycle = substeps_per_window(plan);
    }
    if (!selected) return false;
    parent = cache.partitions[chosen];
    std::fill(width.begin(),width.end(),0);
    for (int i = 0; i < count; ++i)
        if (parent[i] >= 0) position[i] = width[parent[i]]++;
    if (!entries)
        run.blocks = int(std::count_if(width.begin(),width.end(),[](int n) { return n > 0; }));
    run.response_rows = selected;
    return true;
}

bool HydraulicStep::ResponsePlan::sample_storage()
{
    coupling.erase(std::remove_if(coupling.begin(),coupling.end(),[&](const PressureLink &a) {
        return parent[a.global_column] < 0 || a.value == 0;
    }),coupling.end());
    run.stiff.reserve(columns);
    for (int i = 0; i < columns; ++i)
        if (parent[i+offset] >= 0) run.stiff.push_back(nodes[i]);
    const int active_rows = int(run.stiff.size());
    capacity.resize(active_rows);
    bool valid = true;
    run.drive.resize(active_rows);
#if defined(_OPENMP) && !defined(ACC)
    #pragma omp parallel for default(none) firstprivate(active_rows) reduction(&&:valid) if(active_rows >= 128)
#endif
    for (int i = 0; i < active_rows; ++i) {
        const int n = run.stiff[i];
        auto *origin = var.mat->has_opening_material ? step.opening_origin.data()+var.support.idx[n] : nullptr;
        double slope, tangent;
        const auto sample = [&](double fraction, double &derivative) {
            return patch_fluid_content(var,step.reference,n,step.initial_pressure[n],step.temperature[n],fraction,derivative,
                                       nullptr,&step.initial_pressure,0,-1,nullptr,origin);
        };
        const double final_mass = sample(1,slope);
        sample(.5,tangent);
        valid &= std::isfinite(final_mass) && tangent > 0 && std::isfinite(tangent) &&
            std::fabs(slope-tangent) <= relative_change_limit*tangent;
        run.drive[i] = (step.initial_mass[n]+step.initial_split[n]-final_mass)/step.interval;
        capacity[i] = tangent;
    }
    return !mpi_any(var,!valid);
}

bool HydraulicStep::ResponsePlan::prepare_operator()
{
    const auto &column_by_node = step.trial_pressure;
    // Replacing a fitting dense block with a recurrence must not add a
    // halo exchange or a device launch per polynomial degree. Large
    // systems outside the dense budget always use the distributed series.
    const double h = run.span/run.exponential_substeps_per_cycle;
    const int visits = run.intervals*run.exponential_substeps_per_cycle;
    const double saved = (estimated_rkl_stages-visits)*flux_sweep_work;
    bool local = entries != 0;
#ifdef USEMPI
    local &= !run.mpi;
#endif
#ifdef ACC
    local &= !des_acc_offload_enabled() || var.nnode < 256;
#endif
    // Retain the row times for scaling. Reuse the polynomial workspace
    // for the temporary cost estimate before the first product.
    if (local) run.current.resize(var.nnode);
    if (local && prefer_pressure_series(coupling,column_by_node,parent,width,run.current,capacity,h,
                                         visits,saved)) {
        run.blocks = int(std::count_if(width.begin(),width.end(),[](int n) { return n > 0; }));
        entries = 0;
    }
    if (!entries) {
        run.factor.swap(capacity);
#ifdef USEMPI
        run.column_end = offset+columns;
        run.columns = count;
#endif
        return run.prepare_chebyshev_response(step.pressure_cache->modes,var,column_by_node,bounds,position,coupling,saved);
    }

    return prepare_dense(h);
}

bool HydraulicStep::ResponsePlan::prepare_dense(double h)
{
    int_vec start(count), first(count), order(selected);
    double_vec packed(entries+selected);
    pack_blocks(start,first,order,packed);
    auto &cache = *step.pressure_cache;
    const bool retain = cache.duration == h;
    auto &response = retain ? cache.response : packed;
    if (!evaluate_blocks(h,start,first,packed,response,retain)) return false;
    store_weights(start,first,order,response);
    return true;
}

void HydraulicStep::ResponsePlan::pack_blocks(int_vec &start, int_vec &first, int_vec &order, double_vec &packed)
{
    const auto &column_by_node = step.trial_pressure;
    // Pack diagonal blocks for a single reduction. Retain the owner
    // ordering in the forcing vector, even for blocks spanning ranks.
    int cells = 0, members = 0, active = 0;
    for (int i = 0; i < count; ++i) {
        start[i] = cells;
        first[i] = members;
        cells += width[i]*width[i];
        members += width[i];
    }
    for (int i = 0; i < count; ++i) {
        if (i == offset) run.first_column = active;
        if (parent[i] < 0) continue;
        const int j = first[parent[i]]+position[i];
        order[j] = active++;
        if (i >= offset && i < offset+columns)
            packed[entries+j] = capacity[order[j]-run.first_column];
    }
    for (const auto &a : coupling) {
        const int r = int(column_by_node[a.rank_local_node]), b = parent[a.global_column];
        if (r >= 0 && parent[r] >= 0)
            packed[start[b]+position[r]*width[b]+position[a.global_column]] = a.value;
    }
#ifdef USEMPI
    if (run.mpi) run.mpi->sum(packed.data(),int(packed.size()));
#endif
}

bool HydraulicStep::ResponsePlan::evaluate_blocks(double h, const int_vec &start, const int_vec &first,
                                                  double_vec &packed, double_vec &response, bool retain)
{
    auto &cache = *step.pressure_cache;
    bool valid = true;
    // Variable steps can use the packed operator in place. Retain a
    // separate key and result only once the duration repeats.
    const bool reusable = retain && cache.widths == width;
    std::vector<int> blocks;
    for (int b = 0; b < count; ++b) {
        const int n = width[b];
        if (!n) continue;
        ++run.blocks;
        const auto c = entries+first[b];
        const int k = start[b];
        if (reusable && std::equal(packed.begin()+c,packed.begin()+c+n,cache.packed.begin()+c) &&
            std::equal(packed.begin()+k,packed.begin()+k+n*n,cache.packed.begin()+k)) continue;
        blocks.push_back(b);
    }
    if (retain) response.resize(entries);
#if defined(_OPENMP) && !defined(ACC)
    std::sort(blocks.begin(),blocks.end(),[&](int i, int j) { return width[i] > width[j]; });
    // As for the element kernels, amortize a fork over at least 256
    // independent entries outside the largest block.
    int independent = 0;
    for (std::size_t k = 1; k < blocks.size(); ++k) independent += width[blocks[k]]*width[blocks[k]];
    const bool parallel = independent >= 256;
    #pragma omp parallel default(none) shared(blocks,packed,first,start,response) firstprivate(h,retain) reduction(&&:valid) if(parallel)
#endif
    {
        std::vector<double> scratch;
#if defined(_OPENMP) && !defined(ACC)
        #pragma omp for schedule(dynamic,1)
#endif
        for (int k = 0; k < int(blocks.size()); ++k) {
            const int b = blocks[k], n = width[b];
            double *matrix = response.data()+start[b];
            if (retain) std::copy_n(packed.data()+start[b],n*n,matrix);
            valid &= mean_pressure_response(n,h,packed.data()+entries+first[b],matrix,scratch);
        }
    }
    if (!valid) {
        cache.widths.clear();
        return false;
    }
    if (retain) {
        if (!reusable) cache.widths = width;
        cache.packed.swap(packed);
    } else {
        cache.duration = h;
        cache.widths.clear();
    }
    return true;
}

void HydraulicStep::ResponsePlan::store_weights(const int_vec &start, const int_vec &first, const int_vec &order,
                                                const double_vec &response)
{
    std::sort(coupling.begin(),coupling.end(),[&](const PressureLink &a, const PressureLink &b) {
        if (a.rank_local_node != b.rank_local_node) return a.rank_local_node < b.rank_local_node;
        if (parent[a.global_column] != parent[b.global_column])
            return parent[a.global_column] < parent[b.global_column];
        return a.global_column < b.global_column;
    });
    run.response_index.resize(owned_nodes+1);
    auto it = coupling.begin();
    for (int r = 0; r < owned_nodes; ++r) {
        run.response_index[r] = run.weights.size();
        while (it != coupling.end() && it->rank_local_node == r) {
            const int b = parent[it->global_column], n = width[b];
            const auto begin = it;
            do { ++it; } while (it != coupling.end() && it->rank_local_node == r && parent[it->global_column] == b);
            for (int j = 0; j < n; ++j) {
                double value = 0;
                for (auto a = begin; a != it; ++a)
                    value += a->value*response[start[b]+j*n+position[a->global_column]];
                run.weights.push_back(value);
                run.response_column.push_back(order[first[b]+j]);
            }
        }
    }
    run.response_index[owned_nodes] = run.weights.size();
    run.forcing.resize(selected);
}

#ifdef USEMPI
// A product at graph distance d needs only the previous two polynomials
// within distance d+1. Import each remote row once, in breadth-first order.
// Physical fluxes, forcing and the final correction stay on the owner.
void HydraulicStep::Subcycle::extend_pressure_stencil()
{
    int_vec local(columns,-1);
    const auto ends = mpi->column_ends(column_end);
    const auto owner = [&](int id) {
        return int(std::upper_bound(ends.begin(),ends.end(),id)-ends.begin());
    };
    int_vec scale_at(owned_nodes);
    for (int i = 0; i < int(stiff.size()); ++i) scale_at[stiff[i]] = i;
    for (int n : stiff) local[column_ids[n]] = n;
    int_vec ghosts;
    const auto node = [&](int id) {
        if (local[id] < 0) {
            local[id] = owned_nodes+int(ghosts.size());
            ghosts.push_back(id);
        }
        return local[id];
    };
    for (int& col : response_column) col = node(column_ids[col]);
    std::vector<MpiStencilRows> send(ends.size()), recv(ends.size());
    std::vector<double_vec> messages(ends.size());
    std::vector<std::size_t> next(ends.size());
    double_vec reply;
    int begin = 0;
    for (int d = 0; d < halo_depth; ++d) {
        const int stop = int(ghosts.size());
        for (auto& m : messages) m.clear();
        for (int i = begin; i < stop; ++i) {
            const int r = owner(ghosts[i]);
            messages[r].push_back(ghosts[i]);
            recv[r].ids.push_back(owned_nodes+i);
        }
        mpi->route(messages);
        for (std::size_t r = 0; r < ends.size(); ++r) {
            reply.clear();
            for (double id : messages[r]) {
                const int n = local[int(id)];
                send[r].ids.push_back(n);
                if (d+1 == halo_depth) continue;
                reply.push_back(factor[scale_at[n]]);
                reply.push_back(double(response_index[n+1]-response_index[n]));
                for (auto j = response_index[n]; j < response_index[n+1]; ++j) {
                    const int col = response_column[j];
                    reply.push_back(col < owned_nodes ? column_ids[col] : ghosts[col-owned_nodes]);
                    reply.push_back(weights[j]);
                }
            }
            send[r].end.push_back(send[r].ids.size());
            recv[r].end.push_back(recv[r].ids.size());
            messages[r].swap(reply);
        }
        layers.push_back(int(stiff.size())+begin);
        if (d+1 == halo_depth) break;
        mpi->route(messages);
        std::fill(next.begin(),next.end(),0);
        for (int i = begin; i < stop; ++i) {
            const int r = owner(ghosts[i]);
            const auto& row = messages[r];
            auto& j = next[r];
            factor.push_back(row[j++]);
            const int links = int(row[j++]);
            for (int k = 0; k < links; ++k) {
                response_column.push_back(node(int(row[j++])));
                weights.push_back(row[j++]);
            }
            response_index.push_back(weights.size());
        }
        begin = stop;
    }
    mpi->stencil_plan(std::move(send),std::move(recv));
    // Append overlap rows in dependency order. A single prefix length
    // now selects each sweep, with no ownership test in the inner loop.
    const int owned = int(stiff.size());
    for (int i = owned; i < layers.back(); ++i) stiff.push_back(owned_nodes+(i-owned));
    const auto length = owned_nodes+ghosts.size();
    forcing.resize(length);
    older.resize(length);
    current.resize(length);
    column_ids.clear();
}
#endif

void HydraulicStep::Subcycle::build_pressure_rows(const Variables &var, const double_vec &column_by_node,
                                                  const double_vec &row_dt_limit, int_vec &node_by_column,
                                                  const std::vector<PressureLink> &coupling)
{
    // Retain the original P1 links for conservative fluxes, including ghosts.
    current.resize(var.nnode);
    auto &diagonal_scale = current;
    for (int n = 0; n < var.nnode; ++n) {
        const int pressure_column = int(column_by_node[n]);
        if (pressure_column < 0) continue;
        node_by_column[pressure_column] = n;
        diagonal_scale[n] = 1/std::sqrt(row_dt_limit[pressure_column]);
    }
    auto &row = response_index;
    row.resize(owned_nodes+1);
    for (const auto &a : coupling) ++row[a.rank_local_node+1];
    for (int i = 1; i <= owned_nodes; ++i) row[i] += row[i-1];
    weights.resize(coupling.size());
    response_column.resize(coupling.size());
    for (const auto &a : coupling) {
        const auto j = --row[a.rank_local_node+1];
        weights[j] = a.value;
        response_column[j] = node_by_column[a.global_column];
        response_uses_ghosts |= node_by_column[a.global_column] >= owned_nodes;
    }
    for (int i = 0; i < owned_nodes; ++i) row[i] = row[i+1];
    row[owned_nodes] = coupling.size();
}

// A = h C^-1 K is similar to a symmetric positive semidefinite matrix.
// For any positive d, max_i (|A|d)_i/d_i bounds its spectral radius.
// Reuse two recurrence vectors for the initial and improved scalings.
double HydraulicStep::Subcycle::pressure_spectral_bound()
{
    const auto &scale = current;
    auto &next_scale = older;
    double unscaled = 0, scaled = 0;
    for (std::size_t i = 0; i < stiff.size(); ++i) {
        const int n = stiff[i];
        double row_sum = 0, scaled_sum = 0;
        for (auto j = response_index[n]; j < response_index[n+1]; ++j) {
            const double abs_weight = std::fabs(weights[j]);
            row_sum += abs_weight;
            scaled_sum += abs_weight*scale[response_column[j]];
#ifdef USEMPI
            if (mpi && response_column[j] == n) {
                const double d = factor[i]*weights[j];
                second_diagonal = std::max(second_diagonal,std::min(largest_diagonal,d));
                largest_diagonal = std::max(largest_diagonal,d);
            }
#endif
        }
        const double next = factor[i]*scaled_sum;
        next_scale[n] = next > 0 && std::isfinite(next) ? next : scale[n];
        unscaled = std::max(unscaled,factor[i]*row_sum);
        const double row_bound = next/scale[n];
        scaled = std::isfinite(row_bound) ? std::max(scaled,row_bound) : std::numeric_limits<double>::infinity();
    }
#ifdef USEMPI
    // Exchange |A|d once during setup. A partition-dependent diagonal
    // bound here can cost extra halo exchanges in every recurrence.
    if (mpi) mpi->exchange(MpiEntity::Node,{{next_scale.data(),1}});
#endif
    double refined = 0;
    for (std::size_t i = 0; i < stiff.size(); ++i) {
        const int n = stiff[i];
        double sum = 0;
        for (auto j = response_index[n]; j < response_index[n+1]; ++j)
            sum += std::fabs(weights[j])*next_scale[response_column[j]];
        const double bound = factor[i]*(sum/next_scale[n]);
        refined = std::isfinite(bound) ? std::max(refined,bound) : std::numeric_limits<double>::infinity();
    }
#ifdef USEMPI
    if (mpi) {
        const double ghosts_per_owner = double(scale.size()-owned_nodes)/std::max(1,owned_nodes);
        double info[] = {unscaled,double(response_uses_ghosts),ghosts_per_owner,scaled,refined,
                         -double(owned_nodes),double(stiff.size()),largest_diagonal,second_diagonal};
        mpi->maximum(info,9);
        largest_diagonal = info[7];
        second_diagonal = info[8];
        smallest_partition = int(-info[5]);
        busiest_partition = int(info[6]);
        scaled = info[3];
        refined = info[4];
        interface_ratio = info[2];
        unscaled = info[0];
        response_uses_ghosts = info[1] > 0;
    }
#endif
    // Use the same scaling on every rank.
    const double best = std::min(scaled,refined);
    return best > 0 ? std::min(unscaled,best) : unscaled;
}

#ifdef USEMPI
// Each owner fills disjoint CSR slices, including its storage factors.
bool HydraulicStep::Subcycle::assemble_mpi_pressure_rows(const double_vec &column_by_node, double_vec &index)
{
    for (int n : stiff)
        index[int(column_by_node[n])] = 1+response_index[n+1]-response_index[n];
    mpi->sum(index.data(),columns);
    auto &matrix = shared_matrix;
    matrix.row.resize(response_rows+1);
    // Reuse the row counts for the global-to-active permutation.
    int active = 0;
    for (int i = 0; i < columns; ++i) {
        if (!index[i]) continue;
        matrix.row[active+1] = matrix.row[active]+std::size_t(index[i]-1);
        index[i] = active++;
    }
    const auto links = matrix.row.back();
    if (links > std::size_t((std::numeric_limits<int>::max()-response_rows)/2)) return false;
    const auto row_id = [&](int n) { return int(index[int(column_by_node[n])]); };
    double_vec packed(response_rows+2*links);
    for (std::size_t i = 0; i < stiff.size(); ++i) {
        const int n = stiff[i], r = row_id(n);
        packed[r] = factor[i];
        auto pos = response_rows+2*matrix.row[r];
        for (auto j = response_index[n]; j < response_index[n+1]; ++j) {
            packed[pos++] = row_id(response_column[j]);
            packed[pos++] = weights[j];
        }
    }
    mpi->sum(packed.data(),int(packed.size()));
    shared_scale.assign(packed.begin(),packed.begin()+response_rows);
    shared_rows.resize(response_rows);
    for (int i = 0; i < response_rows; ++i) shared_rows[i] = i;
    matrix.column.resize(links);
    matrix.weight.resize(links);
    for (std::size_t j = 0; j < links; ++j) {
        matrix.column[j] = int(packed[response_rows+2*j]);
        matrix.weight[j] = packed[response_rows+2*j+1];
    }
    return true;
}

// A mode can cross many halo layers. When the entire active graph fits
// on one partition, assemble its sparse rows once in owner order. This
// trades the halo rounds of the recurrence for one sum per forcing.
bool HydraulicStep::Subcycle::prepare_mpi_pressure_modes(const double_vec &column_by_node, int visits, bool device,
                                                   PressureModes &candidate, int &degree)
{
    if (response_rows > smallest_partition || columns > smallest_partition ||
        double(degree)*busiest_partition <= response_rows) return false;

    double_vec index(columns);
    if (!assemble_mpi_pressure_rows(column_by_node,index)) return false;
    const auto &matrix = shared_matrix;
    const PressureStencil op{shared_rows,matrix.column,matrix.row,matrix.weight,shared_scale};
    int reduced = degree;
    double bound = radius;
    // Local seeds need not agree on different ranks. Restart the search
    // when switching from partition-local to shared indexing.
    if (!candidate.uses_shared_rows) candidate.previous_rows.clear();
    candidate.uses_shared_rows = true;
    const bool selected = separate_pressure_modes(op,visits,device,reduced,bound,candidate,current,older);
    const bool cheaper = double(reduced)*response_rows < double(degree)*busiest_partition;
    if (mpi->maximum(double(!selected || !cheaper))) {
        candidate.previous_rows.clear();
        shared_rows.clear();
        return false;
    }
    const auto row_id = [&](int n) { return int(index[int(column_by_node[n])]); };
    first_column = stiff.empty() ? 0 : row_id(stiff.front());
    for (int &n : response_column) n = row_id(n);
    response_uses_ghosts = false;
    degree = reduced;
    radius = bound;
    return true;
}
#endif

bool HydraulicStep::Subcycle::prepare_chebyshev_response(PressureModes &candidate, const Variables &var, const double_vec &column_by_node,
                                                         const double_vec &row_dt_limit, int_vec &node_by_column,
                                                         const std::vector<PressureLink> &coupling,
                                                         double saved)
{
    older.resize(var.nnode);
    build_pressure_rows(var,column_by_node,row_dt_limit,node_by_column,coupling);
    const double h = span/exponential_substeps_per_cycle;
    for (double &capacity : factor) capacity = h/capacity;
    radius = pressure_spectral_bound();
    int degree = phi2_chebyshev_degree(radius);
    const double sweeps = double(intervals)*exponential_substeps_per_cycle*response_rows;
    if (!degree || degree*(degree+sweeps) > saved) return false;
    const int visits = intervals*exponential_substeps_per_cycle;
#ifdef ACC
    const bool device = des_acc_offload_enabled() && var.nnode >= 256;
#else
    const bool device = false;
#endif
    if (!response_uses_ghosts && !stiff.empty()) {
        const PressureStencil stencil{stiff,response_column,response_index,weights,factor};
#ifdef USEMPI
        candidate.uses_shared_rows = false;
#endif
        if (separate_pressure_modes(stencil,visits,device,degree,radius,candidate,current,older))
            modes = &candidate;
    }
#ifdef USEMPI
    // Each local runner-up bounds the principal row norm from below.
    // Skip the gather if even this optimistic gap cannot pay for a search.
    else if (mpi && response_uses_ghosts &&
             (!second_diagonal || max_pressure_power_iterations(largest_diagonal,second_diagonal,degree,visits)) &&
             prepare_mpi_pressure_modes(column_by_node,visits,device,candidate,degree))
        modes = &candidate;
#endif
    phi2_chebyshev_coefficients(radius,degree,series);
#ifdef USEMPI
    if (mpi && response_uses_ghosts) column_ids.assign(column_by_node.begin(),column_by_node.end());
#endif
    forcing.resize(var.nnode);
    return true;
}

void HydraulicStep::select_cycles_after_short_start(Subcycle &run, const Substep &pass) const
{
    const double limit = pass.explicit_dt_limit;
    // Extending the fine set adds fluxes for all adjacent nodes.
    const bool limit_relaxed = limit >= max_lts_ratio*run.initial_dt_limit;
    bool merge_remaining_cycles = false;
    const double remaining_spans = (interval-run.elapsed)/run.span;
    if (!limit_relaxed && pass.smooth && !pass.transient &&
        remaining_spans*pass.defect <= relative_change_limit*pass.exchange &&
        interval <= 2*stabilization_step_ratio*(rkl2_damping_cycles-2)*limit) {
        const double unit = interval/rkl2_damping_cycles;
        const int first_stages = rkl_stages(unit,run.initial_dt_limit);
        const int tail_stages = rkl_stages(interval-unit,limit);
        const int remaining_stages = rkl_stages(interval-run.elapsed,limit);
        const int saved_stages = first_stages+tail_stages-run.integration_stages_per_cycle-remaining_stages;
        merge_remaining_cycles = saved_stages > 0 && (!pass.classify || saved_stages*run.fine_work >
            (remaining_stages-tail_stages)*run.added_work+(remaining_stages-1)*run.tail_work);
    }
    if (merge_remaining_cycles) {
        run.intervals = 2;
        return;
    }
    // Count the short probe separately from the remaining damping cycles.
    run.intervals = limit_relaxed ? 3*rkl2_damping_cycles : rkl2_damping_cycles;
    if (!limit_relaxed && pass.exchange > 0 && pass.defect > relative_change_limit*pass.exchange) {
        // Budget one extra damping cycle for each factor of two
        // above the quadratic scale of a resolved transient.
        const double ratio = std::min(pass.defect,pass.exchange)/pass.exchange/
            (relative_change_limit*relative_change_limit);
        run.intervals += ceil_log2(ratio);
    }
    run.span = (interval-run.elapsed)/run.intervals;
    ++run.intervals;
}

void HydraulicStep::group_smooth_rkl_cycles(Subcycle &run, const Substep &pass) const
{
    const double limit = pass.explicit_dt_limit;
    const double count = std::ceil((rkl2_damping_cycles-2)*run.span/(2*stabilization_step_ratio*limit));
    run.intervals = 2 + static_cast<int>(std::clamp(count,2.,double(rkl2_damping_cycles-2)));
    if (run.intervals < rkl2_damping_cycles)
        run.balanced_cycle_span = grouped_rkl_span(run.span,limit,rkl2_damping_cycles-2,
                                                  run.intervals-2,run.balanced_cycle_count);
    // Compare the remaining work at the first common time.
    // A longer cycle promotes elements and all their nodes.
    if (run.intervals == 4 && pass.smooth) {
        const double interior_span = (rkl2_damping_cycles-2)*run.span;
        const double last_span = run.span+run.balanced_cycle_count*(interior_span/2-run.balanced_cycle_span);
        const int split_stages = (2-run.balanced_cycle_count)*rkl_stages(interior_span/2,limit)
            + run.balanced_cycle_count*rkl_stages(run.balanced_cycle_span,limit) + rkl_stages(last_span,limit);
        const int merged_interior_stages = rkl_stages(interior_span,limit);
        const int merged_stages = merged_interior_stages+rkl_stages(run.span,limit);
        const int single_stages = rkl_stages(interval-run.elapsed,limit);
        const double split_cost = 3*run.total_work + (split_stages-3)*run.fine_work;
        const double merged_cost = 2*run.total_work + (merged_stages-2)*run.fine_work
            + (merged_interior_stages-1)*run.added_work;
        const double single_cost = run.total_work + (single_stages-1)*(run.fine_work+run.added_work+run.tail_work);
        const bool merge_interior = merged_stages < split_stages && (!pass.classify || merged_cost < split_cost);
        if (single_stages < std::min(split_stages,merged_stages) &&
            (!pass.classify || single_cost < std::min(split_cost,merged_cost))) {
            run.intervals = 2;
            run.balanced_cycle_count = 0;
        } else if (merge_interior) {
            run.intervals = 3;
            run.balanced_cycle_count = 0;
        }
    }
}

void HydraulicStep::set_rkl_cycle_end(Subcycle &run, double drift_limit) const
{
    if (run.euler_steps && drift_limit < (run.growth-1)*run.elapsed) {
        // A newly wetted volume grows like t. Split the remaining
        // geometric intervals to keep density transport on its own clock.
        const double left = portable::log(interval/run.elapsed);
        const double count = std::ceil(left/portable::log1p(drift_limit/run.elapsed));
        if (count < std::numeric_limits<int>::max()-run.integration_cycle_index) {
            run.intervals = run.integration_cycle_index+int(count);
            run.growth = portable::exp(left/count);
        }
    }
    if (run.integration_cycle_index+1 == run.intervals) run.integration_cycle_end = interval;
    else if (run.euler_steps) run.integration_cycle_end = run.elapsed*run.growth;
    else if (run.short_start) run.integration_cycle_end = run.elapsed+run.span;
    else if (run.intervals < rkl2_damping_cycles &&
             run.integration_cycle_index >= run.intervals-1-run.balanced_cycle_count)
        run.integration_cycle_end = run.elapsed+run.balanced_cycle_span;
    else if (run.intervals < rkl2_damping_cycles)
        run.integration_cycle_end = interval/rkl2_damping_cycles
            *(1.+double(rkl2_damping_cycles-2)*run.integration_cycle_index/(run.intervals-2));
    else run.integration_cycle_end = run.span*(run.integration_cycle_index+1);
    if (run.euler_steps || run.intervals < rkl2_damping_cycles) run.span = run.integration_cycle_end-run.elapsed;
}

void HydraulicStep::plan_rkl_cycle(Subcycle &run, const Substep &pass) const
{
    const double limit = pass.explicit_dt_limit;
    if (!run.integration_cycle_index) {
        run.initial_dt_limit = limit;
        if (pass.steady) run.intervals = 1;
        // A three-stage probe spans two row times. Use it only when
        // a single longer cycle could cover the remaining interval.
        else if (!run.euler_steps && interval >= stabilization_step_ratio*limit &&
                 interval <= 2*stabilization_step_ratio*(rkl2_damping_cycles-2)*limit) {
            run.short_start = true;
            run.span = 2*limit;
        }
    }

    if (pass.adapt) {
        if (run.short_start) {
            select_cycles_after_short_start(run,pass);
        } else if (limit >= max_lts_ratio*run.initial_dt_limit) {
            // The row limit relaxed by a full LTS level as storage grew.
            constexpr int parts = 3;
            run.intervals = parts*rkl2_damping_cycles;
            run.integration_cycle_index *= parts;
            run.span /= parts;
        } else if (!pass.transient && (rkl2_damping_cycles-1)*pass.defect <= relative_change_limit*pass.exchange) {
            group_smooth_rkl_cycles(run,pass);
        }
    }
    set_rkl_cycle_end(run,pass.drift_limit);
}

// More Legendre stages extend the diffusion bound only. Fit entire
// cycles under the explicit limits, repricing the time still to advance
// at each common endpoint. A growing front already has its own clock.
bool HydraulicStep::Subcycle::limit_rkl_cycle(double interval, double stage_limit)
{
    const double limit = std::min(stage_limit,retry_cycle_limit);
    if (euler_steps || (!uses_split_rkl_cycles && span <= limit)) return true;
    const double left = interval-elapsed;
    const double cap = std::min(interval/rkl2_damping_cycles,(1-relative_change_limit)*limit);
    if (!(cap > 0)) return false;
    const double cycles = std::ceil(left/cap);
    if (cycles > std::numeric_limits<int>::max()-integration_cycle_index) return false;
    uses_split_rkl_cycles = true;
    intervals = integration_cycle_index+int(cycles);
    span = left/cycles;
    integration_cycle_end = cycles == 1 ? interval : elapsed+span;
    return integration_cycle_end > elapsed;
}

bool HydraulicStep::compute_integration_stage_dt(Subcycle &run, Substep &pass) const
{
    bool retry = false;
    if (run.use_exponential_integration) {
        run.integration_stages_per_cycle = run.exponential_substeps_per_cycle;
        if (pass.integration_stage_number == 1)
            run.integration_cycle_end = run.integration_cycle_index+1 == run.intervals ?
                interval : run.span*(run.integration_cycle_index+1);
        pass.dt = pass.integration_stage_number == run.integration_stages_per_cycle ?
            run.integration_cycle_end-run.elapsed : run.span/run.integration_stages_per_cycle;
        retry = (run.elapsed != 0 && run.span/run.integration_stages_per_cycle > pass.explicit_dt_limit) ||
                pass.dt > (run.elapsed == 0 ? run.exponential_limit : std::min(pass.motion_limit,pass.drift_limit));
    } else if (run.stabilized) {
        if (!run.integration_stage_index) {
            if (!run.uses_split_rkl_cycles) plan_rkl_cycle(run,pass);
            if (!run.limit_rkl_cycle(interval,std::min(pass.drift_limit,pass.motion_limit))) return false;
            const double count = odd_rkl_stages(run.span,pass.explicit_dt_limit);
            retry = !(count <= std::numeric_limits<int>::max()-2);
            run.integration_stages_per_cycle = retry ? 3 : std::max(3,static_cast<int>(count));
            run.rkl2_w1 = 4./((run.integration_stages_per_cycle-1.)*(run.integration_stages_per_cycle+2.));
        }
        retry |= run.span*run.rkl2_w1 > pass.explicit_dt_limit;
        pass.dt = pass.integration_stage_number != run.integration_stages_per_cycle ?
            run.span*run.rkl2_w1*pass.integration_stage_weight : run.integration_cycle_end-run.elapsed;
        retry |= pass.dt > pass.motion_limit || run.span > pass.drift_limit;
    }
    return !retry;
}

void HydraulicStep::select_active_nodes_and_elements(const Param &param, const Variables &var, Subcycle &run, Substep &pass)
{
    const int owned_nodes = run.owned_nodes;
    const bool stabilized = run.stabilized;
    const int stages = run.integration_stages_per_cycle;
    const double dt = pass.dt;
    const bool partition = pass.classify && (stabilized ? stages > 1 :
        (interval >= 2*max_lts_ratio*dt && std::min(interval-run.elapsed,pass.motion_limit) >= 2*dt));
#ifdef USEMPI
    if (run.time_since_lts_sync == 0) {
        run.use_active_halo = run.mpi && partition && stabilized && stages > 3;
        run.exchange_outgoing_rates = partition && dt >= pass.donor_emptying_time;
    }
#endif
    pass.partition = partition;
    if (partition) classify_transport(param,var,run,pass);
    if (!stabilized && run.lts_sync_interval > 0) pass.dt = std::min(pass.dt,run.lts_sync_interval-run.time_since_lts_sync);
    const bool draining = pass.dt >= pass.donor_emptying_time && var.mat->has_opening_material;
#ifdef USEMPI
    if (run.mpi && draining && !partition) {
        if (run.use_active_halo && run.exchange_outgoing_rates)
            run.mpi->exchange_active({{outgoing.data(),1}});
        else
            run.mpi->exchange(MpiEntity::Node,{{outgoing.data(),1}});
        run.exchange_outgoing_rates = true;
    }
#endif
    // A new pressure unknown can shorten the Euler clock inside a
    // frozen window. Bring the next flux refresh and RKL2 restart
    // test forward, keeping every accepted transfer up to that time.
    const bool sync = run.lts_sync_interval == 0 || (stabilized ? pass.integration_stage_number == stages :
        run.time_since_lts_sync+1.5*pass.dt >= std::min(run.lts_sync_interval,max_lts_ratio*pass.dt) ||
        pass.dt == interval-run.elapsed);
    // A frozen flux needs a single inventory update at synchronization.
    // A donor limiter can change either end during the window.
    pass.inverses = sync ? owned_nodes : draining ? run.limiter_nodes : run.fine_nodes;
    pass.sync = sync;
    pass.draining = draining;
}

void HydraulicStep::predict_slow_flux(const Param &param, const Variables &var, int e, double half)
{
    const auto conn = (*var.connectivity)[e];
    double p[NODES_PER_ELEM], rho[NODES_PER_ELEM], mean = 0;
    bool moving = false;
    const double beta = var.mat->beta_fluid();
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        const auto &pressure_rate = source_rate;
        const double dp = half*pressure_rate[n];
        p[i] = (*var.ppressure)[n]+dp;
        if (std::fabs(beta*dp) > relative_change_limit || (var.mat->has_opening_material &&
            ((*var.water_saturation_in_new_pores)[n] < 1 || (reference[e][fluid_phi] == 0 &&
              (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] == 0)))) return;
        moving |= dp != 0;
    }
    if (!moving) return;
    const double rho0 = var.mat->rho_fluid_reference(), alpha = var.mat->alpha_fluid();
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        rho[i] = fluid_density(rho0,beta,alpha,p[i],(*var.temperature)[conn[i]],var.fluid_reference_temperature);
        mean += rho[i]/NODES_PER_ELEM;
    }
    const auto &cell = geometry[e];
    double q[NDIMS];
    hydraulic_flux(param,var,e,cell.grad,cell.mobility,mean,q,-1,0,p);
    auto work = transport[e];
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        work[i] = work[2*NODES_PER_ELEM+i] = 0;
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int j = i+1; j < NODES_PER_ELEM; ++j) {
            double f = 0;
            for (int d = 0; d < NDIMS; ++d)
                f -= (*var.volume)[e]/NODES_PER_ELEM*(cell.grad[d][i]-cell.grad[d][j])*q[d];
            f *= f >= 0 ? rho[i] : rho[j];
            if (var.mat->has_opening_material) edge_flux[e][pair_index(i,j)] = f;
            work[i] += f;
            work[j] -= f;
            work[2*NODES_PER_ELEM+i] += std::max(0.,f);
            work[2*NODES_PER_ELEM+j] += std::max(0.,-f);
        }
}

struct HydraulicStep::LevelCounts {
    int active = 0;
    double next = 0, tail = 0;
    bool changed = false;
};

void HydraulicStep::classify_elements(const Param &param, const Variables &var, const Subcycle &run,
                           bool midpoint, bool predict, LevelCounts &counts)
{
    auto *const step = this;
    const int owned_elements = run.owned_elements;
    const bool host_pores = run.host_pores;
    const bool thermal = run.thermal;
    const auto *element_geometry = geometry.data();
    const double half = .5*run.lts_sync_interval;
    double required = run.stabilized ? interval : run.lts_sync_interval;
    if (run.stabilized && !run.euler_steps) {
        const double threshold = rkl2_damping_cycles*run.lts_sync_interval;
        required = run.uses_split_rkl_cycles || (run.use_exponential_integration && run.intervals > rkl2_damping_cycles) ?
            threshold : std::max(required,threshold);
    }
    const double longer = (run.short_start ? rkl2_damping_cycles-1 : rkl2_damping_cycles-2)*interval;
    const double longest = run.short_start ? rkl2_damping_cycles*(interval-run.span) : (rkl2_damping_cycles-1)*interval;
    int active = 0, added = 0, extra = 0;
#ifndef ACC
    int changed = 0;
    #pragma omp parallel for default(none) shared(param,var) firstprivate(step,required,element_geometry,host_pores,thermal,half,midpoint) \
        firstprivate(predict,longer,longest,owned_elements) reduction(+:active,added,extra) reduction(|:changed) if(var.nelem >= 256)
#endif
    #pragma acc parallel loop deviceptr(element_geometry) copyin(step[0:1]) firstprivate(host_pores,thermal,half,midpoint) \
        reduction(+:active,added,extra) if(des_acc_offload_enabled() && var.nelem >= 256)
    for (int e = 0; e < var.nelem; ++e) {
        if (!thermal && !host_pores && element_geometry[e].mobility == 0) {
#ifndef ACC
            changed |= step->fine_element[e] & 1;
#endif
            step->fine_element[e] = 0;
            continue;
        }
        const auto conn = (*var.connectivity)[e];
        double local = step->local_limit[conn[0]];
        for (int i = 1; i < NODES_PER_ELEM; ++i)
            local = std::min(local,step->local_limit[conn[i]]);
        const int level = local < required ? 1 : !predict ? 0 :
            local < longer ? 2 : local < longest ? 4 : 0;
        // Evaluate one shared flux at the predicted midpoint. A
        // changing active set keeps the original donor-limited sample.
        if (midpoint && level != 1 && element_geometry[e].mobility > 0)
            step->predict_slow_flux(param,var,e,half);
        // Only a vented donor can exhaust its inventory within an
        // accepted stage. Keep both endpoints of every possible
        // limited transfer, including edges with frozen flux.
        bool film = false;
        if (var.mat->has_opening_material)
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                // A frozen pair cannot reverse or start flowing.
                film |= (*var.water_saturation_in_new_pores)[conn[i]] < 1 &&
                        (level == 1 || step->transport[e][2*NODES_PER_ELEM+i] > 0);
#ifndef ACC
        changed |= (step->fine_element[e]^level) & 1;
#endif
        step->fine_element[e] = level | (film ? film_edge_mask : 0);
        if (predict && e < owned_elements) {
            active += level == 1;
            added += level == 2;
            extra += level == 4;
        }
    }
    counts.active = active;
    counts.next = added;
    counts.tail = extra;
#ifndef ACC
    counts.changed = changed;
#endif
}

int HydraulicStep::classify_nodes(const Variables &var, const Subcycle &run, bool midpoint,
                       LevelCounts &counts)
{
    auto *const step = this;
    const int owned_nodes = run.owned_nodes;
#ifndef ACC
    int changed = 0;
#endif
    int slow = 0, promoted = 0, outer = 0;
    // During RKL2 the Euler pressure scratch is free for halo flags.
    double *halo_selection = nullptr;
#ifdef USEMPI
    if (run.use_active_halo) halo_selection = trial_pressure.data();
    #pragma omp parallel for default(none) shared(var) firstprivate(step,owned_nodes,halo_selection,midpoint) \
        reduction(+:slow,promoted,outer) reduction(|:changed) if(owned_nodes >= 256)
#endif
    #pragma acc parallel loop copyin(step[0:1]) deviceptr(halo_selection) reduction(+:slow,promoted,outer) \
        if(des_acc_offload_enabled() && owned_nodes >= 256)
    for (int n = 0; n < owned_nodes; ++n) {
        int level = 0;
        double rate = 0, outgoing = 0;
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
            level |= step->fine_element[e];
            if (midpoint) {
                rate -= step->transport[e][i];
                outgoing += step->transport[e][2*NODES_PER_ELEM+i];
            }
        }
        if (midpoint) {
            step->rate[n] = rate;
            step->outgoing[n] = outgoing;
        }
        const bool fine = level & 1;
        promoted += (level & 3) == 2;
        outer += (level & ~film_edge_mask) == 4;
        if (halo_selection) halo_selection[n] = fine;
        const int mask = int(fine) | (level & film_edge_mask);
#ifndef ACC
        changed |= step->fine_node[n]^mask;
#endif
        step->fine_node[n] = mask;
        // Classification has consumed the local bounds. Keep the
        // unlimited rate here in case a donor dries on a fine step.
        if (!fine) step->local_limit[n] = step->rate[n];
        slow += !fine;
    }
    counts.next += promoted;
    counts.tail += outer;
#ifndef ACC
    counts.changed |= changed;
#endif
    return slow;
}

void HydraulicStep::pack_active_rows(const Variables &var, Subcycle &run, int slow, bool changed)
{
    const int owned_nodes = run.owned_nodes;
#ifndef ACC
    // Compact once if the remaining stages would skip more node
    // entries than one pass over the mask. Euler has no fixed count.
    const bool sparse = slow > owned_nodes/(run.stabilized ? run.integration_stages_per_cycle-1 : 2);
    if (sparse && (!run.packed || changed)) {
        run.fine_elements = run.fine_nodes = run.limiter_nodes = 0;
        for (int e = 0; e < var.nelem; ++e)
            if (fine_element[e] & 1)
                fine_element[std::size_t(var.nelem)+run.fine_elements++] = e;
        for (int n = 0; n < owned_nodes; ++n) {
            if (fine_node[n] & 1)
                fine_node[std::size_t(owned_nodes)+run.fine_nodes++] = n;
            else if (fine_node[n] & film_edge_mask)
                fine_node[2*std::size_t(owned_nodes)-1-run.limiter_nodes++] = n;
        }
        run.limiter_nodes += run.fine_nodes;
    } else if (!sparse) {
        run.fine_elements = var.nelem;
        run.fine_nodes = run.limiter_nodes = owned_nodes;
    }
    run.packed = sparse;
#else
    auto *const step = this;
    // Device lists add an index load on every active lane and
    // require a count transfer. Keep a dense mask for short cycles
    // or when skipped lanes cannot pay for the extra indices.
    run.fine_elements = var.nelem;
    run.fine_nodes = run.limiter_nodes = owned_nodes;
    if (run.stabilized && run.integration_stages_per_cycle > 3 &&
        double(run.integration_stages_per_cycle-1)*(2.*slow-owned_nodes) > owned_nodes) {
        const int entries = std::max(var.nelem,owned_nodes);
        int counts[3] = {};
        #pragma acc parallel loop gang vector copyin(step[0:1]) copy(counts[0:3]) firstprivate(owned_nodes) \
            if(des_acc_offload_enabled() && (var.nelem >= 256 || owned_nodes >= 256))
        for (int i = 0; i < entries; ++i) {
            int work_index;
            if (i < var.nelem && (step->fine_element[i] & 1)) {
                #pragma acc atomic capture
                work_index = counts[0]++;
                step->fine_element[std::size_t(var.nelem)+work_index] = i;
            }
            if (i < owned_nodes && step->fine_node[i]) {
                if (step->fine_node[i] & 1) {
                    #pragma acc atomic capture
                    work_index = counts[1]++;
                } else {
                    #pragma acc atomic capture
                    work_index = counts[2]++;
                    work_index = owned_nodes-1-work_index;
                }
                step->fine_node[std::size_t(owned_nodes)+work_index] = i;
            }
        }
        run.fine_elements = counts[0];
        run.fine_nodes = counts[1];
        run.limiter_nodes = run.fine_nodes+counts[2];
    }
#endif
}

void HydraulicStep::classify_transport(const Param &param, const Variables &var, Subcycle &run, const Substep &pass)
{
    // Reclassify at each common time. A fast simplex needs every
    // corner pressure at the fine time, including across MPI halos.
    // Keep the same limit on interface lag when merging cycles.
    // After Euler startup, the front sets its own spacing.
    run.lts_sync_interval = run.stabilized ? run.span :
        std::min({max_lts_ratio*pass.dt,interval-run.elapsed,pass.motion_limit});
    // A pressure-only predictor would advance mass without its heat.
    const bool midpoint = !run.thermal && !var.mat->active_retention && !pass.steady;
#ifdef USEMPI
    // A new window is at least one stage long, so its first dt
    // already determines whether the limiter needs halo donors.
    if (run.mpi)
        run.mpi->exchange(MpiEntity::Node, {{local_limit.data(),1},{source_rate.data(),midpoint ? 1 : 0},
            {outgoing.data(), pass.dt >= pass.donor_emptying_time && var.mat->has_opening_material ? 1 : 0}});
#endif
    // Bit zero runs on the fine clock. The other bits count
    // extra visits for the two longer candidate windows.
    const bool predict = !run.windows && run.stabilized && !run.use_exponential_integration &&
        !run.euler_steps && !run.uses_split_rkl_cycles;
    LevelCounts counts;
    classify_elements(param, var, run, midpoint, predict, counts);
    const int slow = classify_nodes(var, run, midpoint, counts);
    if (!run.windows) {
        // Count each physical element and pressure row once.
        // Each synchronization costs a full pass, each remaining
        // stage visits only the fine set. The split schedule uses
        // at least the first fine set if the bounds stay fixed.
        double work[] = {double(slow), double(run.owned_nodes) + run.owned_elements,
                         double(run.owned_nodes - slow) + counts.active, counts.next, counts.tail};
#ifdef USEMPI
        if (run.mpi) run.mpi->sum(work,predict ? 5 : 1);
#endif
        run.total_work = work[1];
        run.fine_work = work[2];
        run.added_work = work[3];
        run.tail_work = work[4];
        if (!work[0]) {
            run.multirate = false;
            run.lts_sync_interval = 0;
        }
    }
    pack_active_rows(var, run, slow, counts.changed);
}

// Project in the storage metric. Store the analytic response once and
// remove leakage along this direction before restoring it at the end.
template<bool restore>
static void project_pressure_modes(const Variables &var, PressureModes &modes,
                                   double *current, double *result, double constant_term)
{
    const int count = int(modes.projections.size());
    const int *nodes = modes.support.data();
    const double *left = modes.left.data(), *right = modes.right.data();
    auto *basis = modes.projections.data();
    // Apply nested projections in reverse order on the way back.
    #pragma acc serial async deviceptr(nodes,left,right,current,result,basis) if(des_acc_offload_enabled() && var.nnode >= 256)
    {
        for (int k = 0; k < count; ++k) {
            auto &mode = basis[restore ? count-1-k : k];
            double projection = 0;
            for (auto j = mode.begin; j < mode.end; ++j)
                projection += left[j]*(restore ? result[nodes[j]] : current[nodes[j]]);
            if constexpr (!restore) mode.mean_increment = mode.response*projection;
            for (auto j = mode.begin; j < mode.end; ++j) {
                const int n = nodes[j];
                if constexpr (restore) result[n] += (mode.mean_increment-projection)*right[j];
                else {
                    current[n] -= projection*right[j];
                    result[n] = constant_term*current[n];
                }
            }
        }
    }
}

#pragma acc routine seq
static inline double pressure_mode_product(int size, const int *nodes, const double *correction,
                                           const double *current)
{
    double sum = 0;
    for (int j = 0; j < size; ++j) {
        const int n = nodes[j];
        sum += correction[n]*current[n];
    }
    return sum;
}

#ifdef USEMPI
// All threads use the same halo depth. The master receives both iterates
// before the team advances the prefix needed for this Chebyshev order.
inline int HydraulicStep::Subcycle::exchange_pressure_layers(
    int degree, int order, int owned, double *iterate, double *previous)
{
    const int depth = layers.empty() ? 1 : int(layers.size());
    const int level = layers.empty() ? 0 : (order-1)%depth;
    // The final block can be shorter than the planned overlap.
    const int remaining = std::min(depth-level,degree-order+1);
    const int rows = layers.empty() ? owned : layers[remaining-1];
    if (mpi && response_uses_ghosts && !level) {
#if defined(_OPENMP) && !defined(ACC)
        #pragma omp master
#endif
        {
            if (layers.empty()) mpi->exchange(MpiEntity::Node,{{iterate,1}});
            else mpi->exchange_stencil(remaining,iterate,order == 1 ? nullptr : previous);
        }
#if defined(_OPENMP) && !defined(ACC)
        #pragma omp barrier
#endif
    }
    return rows;
}

void HydraulicStep::Subcycle::select_halo_depth(const std::pair<double,double> &start, int degree)
{
    // Price the first real product, including host staging. For
    // depth s, balance communication/s against extra boundary
    // sweeps and s setup rounds. Timing changes placement only.
    const auto end = mpi->clock_and_communication();
    const double communication_time = end.second-start.second;
    const double compute_time = end.first-start.first-communication_time;
    const double communication_ratio = compute_time > 0 ? std::min(1.,communication_time/compute_time) : 1.;
    const double max_communication_ratio = mpi->maximum(communication_ratio);
    halo_depth = std::max(1,int(std::sqrt(max_communication_ratio/(interface_ratio+1./degree))));
    if (halo_depth == 1) column_ids.clear();
}
#endif

PressureStencil HydraulicStep::Subcycle::pressure_series_stencil() const
{
    const auto *reduced = modes && !modes->reduced.row.empty() ? &modes->reduced : nullptr;
#ifdef USEMPI
    if (!shared_rows.empty()) {
        const auto &matrix = reduced ? *reduced : shared_matrix;
        return {shared_rows,matrix.column,matrix.row,matrix.weight,shared_scale};
    }
#endif
    if (reduced) return {stiff,reduced->column,reduced->row,reduced->weight,factor};
    return {stiff,response_column,response_index,weights,factor};
}

// Apply the mean response to this stage's forcing. T_k(I-2h C^-1 K/B)
// needs only two local vectors. Slow and fixed nodes contribute zero
// increments here and receive the same conservative K_:F correction below.
void HydraulicStep::Subcycle::compute_mean_pressure_increment(const Variables &var, const double *flux)
{
#ifdef USEMPI
    if (halo_depth > 1 && layers.empty()) extend_pressure_stencil();
    const bool measure = mpi && response_uses_ghosts && halo_depth == 0;
    std::pair<double,double> start;
    if (measure) start = mpi->clock_and_communication();
#endif
    if (modes && modes->has_separate_rank_one_term) apply_pressure_series<true>(var,flux);
    else apply_pressure_series<false>(var,flux);
#ifdef USEMPI
    if (mpi && response_uses_ghosts) {
        if (layers.empty()) mpi->exchange(MpiEntity::Node,{{forcing.data(),1}});
        else mpi->exchange_stencil(1,forcing.data());
        if (measure) select_halo_depth(start,int(series.size())-1);
    }
#endif
}

template<bool separate_correction>
void HydraulicStep::Subcycle::apply_pressure_series(const Variables &var, const double *flux)
{
    const auto *last = separate_correction ? &modes->projections.back() : nullptr;
    const int size = last ? int(last->end-last->begin) : 0;
    const int *nodes = last ? modes->support.data()+last->begin : nullptr;
    const double *correction = separate_correction ? modes->correction.data() : nullptr;
    const auto stencil = pressure_series_stencil();
    const int *ids = stencil.nodes.data(), *col = stencil.column.data();
    const std::size_t *row = stencil.row.data();
    const double *link = stencil.weight.data(), *scale = stencil.scale.data();
    const double *source = drive.data();
    int count = int(drive.size()); // Overlap rows have no local forcing.
#ifdef USEMPI
    if (!shared_rows.empty()) {
        count = response_rows;
        source = nullptr; // The owner already included the storage source.
    }
#endif
    const int degree = int(series.size())-1;
    const double constant_term = series[0], spectral_scale = 2/radius;
    double *result = forcing.data(), *previous = older.data(), *iterate = current.data();
#if defined(_OPENMP) && !defined(ACC)
    // Each row reads the scale, both iterates and the accumulated
    // response in addition to one vector gather per stencil entry.
    const int team = omp_get_max_threads();
    const auto reads = stencil.weight.size()+4*std::size_t(count);
    const bool parallel_rows = count >= team && reads/team >= 128;
    #pragma omp parallel default(none) shared(var) firstprivate(ids,col,row,link,source,scale,flux) \
        firstprivate(result,previous,iterate,constant_term,spectral_scale,count,degree,size,nodes,correction) if(parallel_rows)
    {
    #pragma omp for schedule(static)
#endif
    #pragma acc parallel loop gang vector async deviceptr(ids,source,scale,flux,result,iterate) if(des_acc_offload_enabled() && var.nnode >= 256)
    for (int i = 0; i < count; ++i) {
        const int n = ids[i];
        iterate[n] = scale[i]*(source ? flux[n]+source[i] : flux[n]);
        result[n] = constant_term*iterate[n];
    }
    if (modes) {
#if defined(_OPENMP) && !defined(ACC)
        #pragma omp single
#endif
        project_pressure_modes</*restore=*/false>(var,*modes,iterate,result,constant_term);
    }
    for (int k = 1; k <= degree; ++k) {
#ifdef USEMPI
        const int rows = exchange_pressure_layers(degree,k,count,iterate,previous);
#else
        const int rows = count;
#endif
        const double coefficient = series[k];
        // A short dot per thread avoids a second team barrier. On the
        // device keep the dot in the row kernel to avoid host reductions.
        double projection = 0;
#ifndef ACC
        if constexpr (separate_correction) projection = pressure_mode_product(size,nodes,correction,iterate);
#endif
#if defined(_OPENMP) && !defined(ACC)
        #pragma omp for schedule(static)
#endif
        #pragma acc parallel loop gang vector async deviceptr(ids,col,row,link,scale,result,previous,iterate,nodes,correction) if(des_acc_offload_enabled() && var.nnode >= 256)
        for (int i = 0; i < rows; ++i) {
            const int n = ids[i];
            double v = 0;
            #pragma acc loop seq
            for (std::size_t j = row[n]; j < row[n+1]; ++j) v += link[j]*iterate[col[j]];
            if constexpr (separate_correction) {
#ifdef ACC
                if (correction[n] != 0)
                    v -= correction[n]*pressure_mode_product(size,nodes,correction,iterate);
#else
                v -= correction[n]*projection;
#endif
            }
            const double z = iterate[n]-spectral_scale*scale[i]*v;
            previous[n] = k == 1 ? z : 2*z-previous[n];
            // Only owners need the sum. Flux correction uses one halo exchange.
            if (i < count) result[n] += coefficient*previous[n];
        }
        std::swap(iterate,previous);
    }
#if defined(_OPENMP) && !defined(ACC)
    }
#endif
    if (modes) project_pressure_modes</*restore=*/true>(var,*modes,iterate,result,constant_term);
    #pragma acc wait
}

void HydraulicStep::prepare_forcing(const Variables &var, Subcycle &run)
{
#ifdef USEMPI
    const bool shared = !run.shared_rows.empty();
#else
    constexpr bool shared = false;
#endif
    if (!shared && !run.series.empty()) {
        run.compute_mean_pressure_increment(var,rate.data());
        return;
    }
    auto *const step = this;
    double *rhs = run.forcing.data();
    const int offset = run.first_column;
    const int columns = static_cast<int>(run.stiff.size());
    const int *ids = run.stiff.data();
    const double *source = run.drive.data();
#ifdef USEMPI
    if (run.mpi) std::fill_n(rhs,shared ? run.response_rows : int(run.forcing.size()),0.);
#endif
    #pragma acc parallel loop deviceptr(ids,source,rhs) copyin(step[0:1]) if(des_acc_offload_enabled() && var.nnode >= 256)
    for (int i = 0; i < columns; ++i)
        rhs[offset+i] = step->rate[ids[i]]+source[i];
#ifdef USEMPI
    if (run.mpi) run.mpi->sum(rhs,shared ? run.response_rows : int(run.forcing.size()));
    if (shared) run.compute_mean_pressure_increment(var,rhs);
#endif
}

// Scalar controls of a single attempted substep. The mesh and pair
// history stay resident while Euler retries with a shorter interval.
struct HydraulicStep::StageTrial {
    PressureFaces faces;
    HydraulicBoundaryValues boundary_value;
    double dt, next_fraction, fraction, extrapolation, well_ratio, cf, window, dc;
    int owned_nodes, attempt;
    bool first, thermal, stabilized, has_source;

    StageTrial(const Param &param, const Variables &var, const Subcycle &run, const Substep &pass,
               int retry, double duration, double interval)
        : faces(run.faces), boundary_value(hydraulic_boundary_values(param,var,run.elapsed-interval,
                                                                      run.elapsed+duration-interval)),
          dt(duration), next_fraction(dt == interval-run.elapsed ? 1 : (run.elapsed+dt)/interval),
          fraction(run.stabilized ? run.elapsed/interval : 0),
          extrapolation(run.stabilized && run.elapsed > 0 ? dt/run.elapsed : 0),
          well_ratio(well_period_mean(param.bc,var.time,run.elapsed-interval,run.elapsed+dt-interval)),
          cf(run.fluid_specific_heat), window(run.lts_sync_interval), dc(pass.integration_stage_weight),
          owned_nodes(run.owned_nodes), attempt(retry),
          first(pass.integration_stage_number == 1), thermal(run.thermal),
              stabilized(run.stabilized), has_source(run.has_source) {}

    int limit_outflow(HydraulicStep *step, const Variables &var, FluxHistory *history, int n) const;
    bool recover_pressure_and_temperature(HydraulicStep *step, const Param &param, Variables &var, int n, int side,
                                          double change, double next_target, double heat_dt, double &boundary) const;
};

void HydraulicStep::compute_integration_stage_sources(const Param &param, const Variables &var, const Subcycle &run,
                                          const StageTrial &trial, double time, double stop)
{
    const int owned_nodes = run.owned_nodes;
    const bool thermal = run.thermal;
    const double cf = run.fluid_specific_heat;
    if (run.has_source) {
        std::fill(source_rate.begin(),source_rate.end(),0.0);
        std::fill(source_heat.begin(),source_heat.end(),0.0);
        if (run.points) {
            FluidSource source{param,var,source_rate,source_heat,false};
            deposit_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,time,stop,
                                  fluid_point_source,&source);
        }
    }
    if (thermal && param.heat_point_sources.enabled) {
        assemble_point_sources(param.heat_point_sources,var.heat_points,var,var.time,time,stop,heat_source);
        for (int n = 0; n < owned_nodes; ++n) heat_source[n] += internal_heat[n];
    }
    if (run.has_flux && !param.control.has_local_time_stepping)
        assemble_boundary_flow(param.bc, var, trial.boundary_value, cf, boundary_rate, boundary_heat);
}

namespace {
// A rejection takes precedence over a history repair in the same reduction.
constexpr int limited_history = 1, rejected = 2;
}

// A rejected Euler step changes the available rate M/dt.
// Rebuild both ends from the untouched edge fluxes on every
// attempt. Only a thermal retry needs to recover the base heat.
#pragma acc routine seq
inline int HydraulicStep::StageTrial::limit_outflow(HydraulicStep *step, const Variables &var,
                                                    FluxHistory *history, int n) const
{
    int status = 0;
    constexpr double safety = 1-64*std::numeric_limits<double>::epsilon();
    double limited = 0, heat_change = 0, base_heat = 0;
    const int *patch = var.support.patch(n), *local = var.support.local(n);
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k], a = local[k];
        if (thermal && attempt) base_heat -= step->aux_transport[e][a];
        const auto conn = (*var.connectivity)[e];
        for (int b = 0; b < NODES_PER_ELEM; ++b) {
            if (a == b) continue;
            const int i = std::min(a,b), j = std::max(a,b);
            double flux = step->edge_flux[e][pair_index(i,j)];
            if (flux == 0) continue;
            const int donor = conn[flux >= 0 ? i : j];
            const double available = stabilized && donor < owned_nodes ?
                step->candidate_mass[donor] : step->mass[donor];
            if (step->outgoing[donor]*dt >= available) {
                const double old = flux;
                flux *= safety*available/(step->outgoing[donor]*dt);
                // Each rank needs one writer per local pair. If
                // i is a ghost, its owned partner j writes.
                if (history && (a == i || conn[i] >= owned_nodes) &&
                    (window == 0 || (step->fine_element[e] & 1))) {
                    auto &h = history[e*edges_per_element+pair_index(i,j)];
                    h.constrain(flux,dc,first);
                    status |= limited_history;
                }
                // Advection follows the limited water flux. Leave conduction intact.
                if (thermal)
                    heat_change += cf*(*var.temperature)[donor]*(a == i ? old-flux : flux-old);
            }
            limited += a == i ? -flux : flux;
        }
    }
    step->rate[n] = limited;
    if (thermal) step->energy_rate[n] = (attempt ? base_heat : step->energy_rate[n])+heat_change;
    return status;
}

#pragma acc routine seq
inline bool HydraulicStep::StageTrial::recover_pressure_and_temperature(HydraulicStep *step, const Param &param, Variables &var,
                                                                        int n, int side, double change,
                                                                        double next_target, double heat_dt, double &boundary) const
{
    const double t = (*var.temperature)[n];
    const double predicted_energy = thermal
        ? step->energy[n]+heat_dt*(step->energy_rate[n]+(has_source ? step->source_heat[n] : 0)+step->boundary_heat[n]+step->heat_source[n])
        : 0;
    double fixed_t;
    const bool fixed = thermal && prescribed_temperature(param,var,n,fixed_t);
    double next_t = fixed ? fixed_t : t;
    double next_p = (*var.ppressure)[n];
    const double augmented_target = next_target+next_fraction*step->initial_split[n];
    double fill = 1.;
    // Only owned nodes invert. Each one reuses its own row on
    // later stages and retries, without gathering the physical fields.
    auto *origin = var.mat->has_opening_material ?
        step->opening_origin.data()+var.support.idx[n] : nullptr;
    PatchStorage storage{};
    if (side >= 0) {
        double fixed_p;
        next_p = prescribed_pressure(faces,side,boundary_value,(*var.coord)[n][NDIMS-1],fixed_p) ?
            fixed_p : step->initial_pressure[n];
        if (thermal && !fixed) {
            const double predicted_mass = step->mass[n]+change;
            const double predicted_capacity = (*var.solid_capacity)[n]+cf*predicted_mass;
            next_t = predicted_capacity > 0 ? predicted_energy/predicted_capacity : -1;
        }
        if (var.mat->has_opening_material && next_p < 0 && (*var.water_saturation_in_new_pores)[n] < 1) fill = 0;
        storage.mass = patch_fluid_content(var,step->reference,n,next_p,
            next_t,next_fraction,storage.slope,nullptr,&step->initial_pressure,next_t-step->temperature[n],fill,nullptr,
            origin);
    } else {
        if (thermal && !fixed) {
            // The mass equation fixes M + R. Use that same capacity
            // in the heat equation and ramp in c_f R_old T_old.
            const double capacity = (*var.solid_capacity)[n]+cf*augmented_target;
            const double old_buffer_heat = cf*step->initial_split[n]*step->temperature[n];
            next_t = capacity > 0.
                ? (predicted_energy+next_fraction*old_buffer_heat)/capacity : -1.;
        }
        // Extrapolate along the accepted RKL path only on the
        // active clock. Correct for transport above its mean rate
        // using the same split mass tangent as the inverse.
        if (extrapolation > 0 && (window == 0 || (step->fine_node[n] & 1)) &&
            (!var.mat->has_opening_material || (*var.water_saturation_in_new_pores)[n] == 1)) {
            const double tangent = step->storage_slope[n]+step->fixed_stress_mass_per_pressure[n];
            if (tangent > 0) {
                const double dp = next_p-step->initial_pressure[n];
                const double prior = step->mass[n]-step->initial_mass[n]+step->fixed_stress_mass_per_pressure[n]*dp;
                const double excess = change+extrapolation*(fraction*step->initial_split[n]-prior);
                const double delta = extrapolation*dp+excess/tangent;
                // Only the Newton seed changes. The full mass
                // residual and its bracket still decide acceptance.
                if (std::fabs(delta)*var.mat->beta_fluid() < relative_change_limit)
                    next_p += delta;
            }
        }
        if (next_t > 0. && std::isfinite(next_t))
            next_p = invert_patch_fluid_mass(var,step->reference,n,next_fraction,
                augmented_target,next_p,next_t,step->initial_pressure[n],step->initial_mass[n],
                step->fixed_stress_mass_per_pressure[n],
                    &step->initial_pressure,fill,next_t-step->temperature[n],&storage,origin);
        else return false;
    }
    if (var.mat->has_opening_material && next_fraction == 1) step->candidate_fill[n] = fill;
    if (stabilized) {
        if (side >= 0) boundary += (storage.mass-step->mass[n])-change;
        step->mass[n] = storage.mass;
        (*var.ppressure)[n] = next_p;
    } else {
        step->trial_pressure[n] = next_p;
        step->candidate_mass[n] = storage.mass;
    }
    if (next_fraction < 1) {
        // A front that leaves zero pressure still uses the initial
        // fill for the stability bound until the physical step ends.
        if (var.mat->has_opening_material && (*var.water_saturation_in_new_pores)[n] < 1 && next_p != 0)
            step->content(param,var,n,next_p,next_t,next_fraction,storage.slope);
        step->storage_slope[n] = storage.slope;
    }
    if (thermal) {
        const double split = side < 0 ? step->fixed_stress_mass_per_pressure[n]*(next_p-step->initial_pressure[n]) : 0.;
        step->candidate_temperature[n] = next_t;
        step->candidate_energy[n] = ((*var.solid_capacity)[n]+cf*(step->candidate_mass[n]+split))*next_t;
        if (side < 0)
            step->candidate_energy[n] -= next_fraction*cf*step->initial_split[n]*step->temperature[n];
        if (!(next_t > 0 && std::isfinite(next_t) && std::isfinite(step->candidate_energy[n]))) return false;
    }
    return std::isfinite(next_p) && storage.mass >= 0 && std::isfinite(storage.mass);
}

int HydraulicStep::advance_nodes(const Param &param, Variables &var, const Subcycle &run,
                                 const Substep &pass, StageTrial trial, double &boundary_mass)
{
    auto *const step = this;
    const int owned_nodes = run.owned_nodes;
    const uint *porous_tags = run.porous_tags;
    const int fine_nodes = run.fine_nodes, inverses = pass.inverses;
    const double age = run.time_since_lts_sync, window = run.lts_sync_interval;
    const bool sync = pass.sync, draining = pass.draining;
    const bool wells = run.wells, stabilized = run.stabilized;
    auto *history = draining && stabilized && !run.use_exponential_integration &&
        pass.integration_stage_number < run.integration_stages_per_cycle ?
        flux_history.data() : nullptr;
#if defined(_OPENMP) && !defined(ACC)
    const bool contiguous = run.short_start && (sync || inverses == fine_nodes);
#endif
    const std::size_t *rows = run.use_exponential_integration ? run.response_index.data() : nullptr;
    const int *column = run.response_column.data();
    const double *matrix = run.weights.data();
    const double *rhs = run.forcing.data();
    int status = 0;
    // A local, as a kernel of nvc++ crashes that sums into a reference parameter.
    double boundary = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var,trial) \
        firstprivate(owned_nodes,step,wells,porous_tags) \
        firstprivate(history,sync,draining,inverses,stabilized,window,age,fine_nodes,contiguous,rows,column,rhs,matrix) \
        reduction(+:boundary) schedule(static,contiguous ? 1+(inverses-1)/omp_get_max_threads() : 8) reduction(|:status) if(sums_in_parallel() && inverses >= 128)
#endif
    #pragma acc parallel loop firstprivate(draining,window,trial) deviceptr(porous_tags,rows,column,rhs,matrix,history) copyin(step[0:1]) \
        reduction(+:boundary) reduction(|:status) if(sums_in_parallel() && des_acc_offload_enabled() && var.nnode >= 256)
    for (int idx = 0; idx < inverses; ++idx) {
        const int n = transport_node(step->fine_node.data(),idx,inverses,fine_nodes,owned_nodes);
        const bool update_node = sync || (step->fine_node[n] & 1);
        const bool check_donors = draining && (window == 0 || (step->fine_node[n] & film_edge_mask));
        if (!update_node && !check_donors) continue;
        if (check_donors && (trial.attempt || step->outgoing[n] != 0 || step->rate[n] != 0))
            status |= trial.limit_outflow(step,var,history,n);
        if (rows && rows[n] != rows[n+1]) {
            double correction = 0;
            for (std::size_t j = rows[n]; j < rows[n+1]; ++j) correction += matrix[j]*rhs[column[j]];
            step->rate[n] -= correction;
        }
        if (!update_node && !stabilized) continue;
        const double t = (*var.temperature)[n];
        if (wells) {
            const double well = nodal_fluid_density(var,n)*(trial.well_ratio*(*var.fluid_source)[n]);
            step->source_rate[n] += well;
            if (trial.thermal) step->source_heat[n] += trial.cf*t*well;
        }
        const double injection = trial.has_source ? step->source_rate[n] : 0;
        // Accumulate a slow row once at the common time. A donor
        // correction still contributes on both ends of each stage.
        const bool frozen = window > 0 && !(step->fine_node[n] & 1);
        if (stabilized) {
            const double boundary_duration = frozen ? (sync ? window : 0.) : trial.dt;
            boundary += boundary_duration*step->boundary_rate[n];
        }
        const double change = transport_change(step->rate[n],injection,step->boundary_rate[n],trial.dt,frozen,
            frozen ? step->local_limit[n] : 0.,sync ? (stabilized ? window : age+trial.dt) : 0.);
        const int side = pressure_boundary(n, var, trial.faces, porous_tags);
        double next_target;
        if (stabilized) {
            // A rejected RKL2 stage rolls back the whole polynomial.
            // Euler retries only this substep and commits separately.
            CompensatedSum inventory{step->target[n],step->target_roundoff[n]};
            inventory.add(change);
            step->target[n] = inventory.sum;
            next_target = inventory.sum;
            step->target_roundoff[n] = inventory.correction;
            if (!update_node) {
                if (side >= 0) boundary -= change;
                if (draining) step->rate[n] = step->local_limit[n];
                continue;
            }
        } else next_target = step->target[n]+(change-step->target_roundoff[n]);
        const double heat_dt = frozen ? age+trial.dt : trial.dt;
        if (!trial.recover_pressure_and_temperature(step,param,var,n,side,change,next_target,heat_dt,boundary))
            status |= rejected;
    }
    boundary_mass += boundary;
    return mpi_any(var,status);
}

bool HydraulicStep::advance_stage(const Param &param, Variables &var, Subcycle &run, Substep &pass)
{
    if (run.use_exponential_integration) prepare_forcing(var,run);
    const double elapsed = run.elapsed, time = elapsed-interval;
    double dt = pass.dt;
    double boundary = run.boundary;
    for (int attempt = 0; attempt < 50; ++attempt) {
        if (!(dt > 0 && std::isfinite(dt)) || elapsed+dt == elapsed)
            die(EXIT_RUNTIME_RESOURCE,"Finite-density substep exhausts physical-time resolution.");
        const StageTrial trial(param,var,run,pass,attempt,dt,interval);
        compute_integration_stage_sources(param,var,run,trial,time,elapsed+dt-interval);
        const int status = advance_nodes(param,var,run,pass,trial,boundary);
        if (status < rejected) {
            if (status == limited_history) ++run.limited_stages;
            run.boundary = boundary;
            pass.dt = dt;
            pass.next_fraction = trial.next_fraction;
            return true;
        }
        if (run.stabilized) return false;
        dt *= .5;
    }
    die(EXIT_RUNTIME_NAN,"Finite-density transport leaves its physical state; reduce loading or the physical timestep.");
}

void HydraulicStep::set_hydraulic_retry_limits(const Variables &var, Subcycle &run, const Substep &pass) const
{
    // Changing nonlinear limits or an inadmissible inverse invalidate
    // the whole polynomial. No corner history has been committed yet.
    // A new diffusion mode needs Euler startup until the front settles.
    // Recheck donor depletion on each stage, including after startup.
    if (var.mat->has_opening_material && !run.euler_steps && run.hydraulic_substeps &&
        run.span*run.rkl2_w1 > pass.explicit_dt_limit && pass.dt <= pass.motion_limit)
        run.startup_limit = run.span*run.rkl2_w1;
    // A tightened explicit limit detected inside a polynomial belongs
    // to the whole cycle. Replay once with that bound before using Euler.
    const double limit = std::min(pass.drift_limit,pass.motion_limit);
    const bool retry_cycle = !run.use_exponential_integration && !run.euler_steps && run.integration_stage_index &&
        run.retry_cycle_limit == std::numeric_limits<double>::max() && limit > 0 &&
        (run.span > pass.drift_limit || pass.dt > pass.motion_limit) &&
        run.span*run.rkl2_w1 <= pass.explicit_dt_limit;
    if (retry_cycle) run.retry_cycle_limit = limit;
    run.stabilized_integration_allowed = run.stabilized = run.use_exponential_integration || retry_cycle;
    run.use_exponential_integration = false;
}

void HydraulicStep::restore_initial_fluid_state(Variables &var, Subcycle &run)
{
    run.euler_steps = 0;
    run.short_start = run.uses_split_rkl_cycles = false;
    run.integration_cycle_index = run.integration_stage_index = 0;
    run.intervals = rkl2_damping_cycles;
    run.span = interval/rkl2_damping_cycles;
    run.elapsed = run.boundary = 0;
    run.hydraulic_substeps = run.limited_stages = 0;
    mass = target = initial_mass;
    storage_slope = saved_slope;
    run.time_since_lts_sync = run.lts_sync_interval = 0;
    run.windows = 0;
    std::fill(target_roundoff.begin(),target_roundoff.end(),0.);
    *var.ppressure = initial_pressure;
    if (run.host_pores)
        for (int e = 0; e < var.nelem; ++e)
            (*var.pore_strain)[e] = reference[e][fluid_pore_strain];
}

void HydraulicStep::commit_euler(const Param &param, Variables &var, Subcycle &run, const Substep &pass)
{
    auto *const step = this;
    const int owned_nodes = run.owned_nodes;
    const auto faces = run.faces;
    const uint *porous_tags = run.porous_tags;
    const bool thermal = run.thermal;
    const double cf = run.fluid_specific_heat;
    const bool has_source = run.has_source;
    const int fine_nodes = run.fine_nodes, inverses = pass.inverses;
    const double age = run.time_since_lts_sync, window = run.lts_sync_interval;
    const bool sync = pass.sync, draining = pass.draining;
    const double dt = pass.dt;
    double boundary = 0, extraction = 0, supplied_heat = 0, well_heat = 0, carried_heat = 0, thermal_reaction = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) firstprivate(owned_nodes,step,thermal,has_source,dt,cf,faces,porous_tags,sync,draining,age,window,inverses,fine_nodes) \
        reduction(+:boundary,extraction,supplied_heat,well_heat,carried_heat,thermal_reaction) if(sums_in_parallel() && var.nnode >= 256)
#endif
    #pragma acc parallel loop gang vector firstprivate(owned_nodes,faces) copyin(step[0:1]) deviceptr(porous_tags) \
        reduction(+:boundary,extraction,supplied_heat,well_heat,carried_heat,thermal_reaction) \
        if(sums_in_parallel() && des_acc_offload_enabled() && var.nnode >= 256)
    for (int idx = 0; idx < inverses; ++idx) {
        const int n = transport_node(step->fine_node.data(),idx,inverses,fine_nodes,owned_nodes);
        const bool frozen = window > 0 && !(step->fine_node[n] & 1);
        if (!sync && frozen && !(draining && (step->fine_node[n] & film_edge_mask))) continue;
        const double injection = has_source ? step->source_rate[n] : 0;
        const double change = transport_change(step->rate[n],injection,step->boundary_rate[n],dt,frozen,
            frozen ? step->local_limit[n] : 0.,sync ? age+dt : 0.);
        CompensatedSum inventory{step->target[n],step->target_roundoff[n]};
        inventory.add(change);
        step->target[n] = inventory.sum;
        step->target_roundoff[n] = inventory.correction;
        // A frozen node receives its prescribed flow once, at synchronization.
        const double boundary_dt = frozen ? (sync ? age+dt : 0.) : dt;
        boundary += boundary_dt*step->boundary_rate[n];
        extraction -= dt*injection;
        const bool fixed_p = pressure_boundary(n,var,faces,porous_tags) >= 0;
        if (!sync && !(step->fine_node[n] & 1)) {
            if (fixed_p) boundary -= change;
            if (draining) step->rate[n] = step->local_limit[n];
            continue;
        }
        const double reaction = fixed_p ? (step->candidate_mass[n]-step->mass[n])-change : 0;
        boundary += reaction;
        if (thermal) {
            double accepted_energy = step->candidate_energy[n];
            const double heat_dt = frozen ? age+dt : dt;
            const double transported = heat_dt*(step->energy_rate[n]+(has_source ? step->source_heat[n] : 0)+step->heat_source[n])
                                     + boundary_dt*step->boundary_heat[n];
            const double reaction_heat = cf*step->candidate_temperature[n]*reaction;
            supplied_heat += heat_dt*step->heat_source[n];
            if (has_source) well_heat += dt*step->source_heat[n];
            carried_heat += heat_dt*step->boundary_heat[n]+reaction_heat;
            double fixed_t;
            if (prescribed_temperature(param,var,n,fixed_t))
                thermal_reaction += step->candidate_energy[n]-step->energy[n]-transported-reaction_heat;
            else
                // Carry the integrated target, not each local Newton
                // residual, through the remaining transport substeps.
                accepted_energy = step->energy[n]+transported+reaction_heat;
            step->energy[n] = accepted_energy;
            (*var.temperature)[n] = step->candidate_temperature[n];
        }
        step->mass[n] = step->candidate_mass[n];
        (*var.ppressure)[n] = step->trial_pressure[n];
    }
    run.boundary += boundary;
    run.extraction += extraction;
    run.supplied_heat += supplied_heat;
    run.well_heat += well_heat;
    run.carried_heat += carried_heat;
    run.thermal_reaction += thermal_reaction;
}

void HydraulicStep::synchronize_transport(const Param &param, Variables &var, Subcycle &run, const Substep &pass)
{
    auto *const step = this;
    const bool sync = pass.sync;
    const double next_fraction = pass.next_fraction;
#ifdef USEMPI
    // All compact elements, including boundary ghosts, use the same
    // endpoint pressures. Mass is needed only at a draining front.
    if (run.use_active_halo && !sync) {
        auto *halo_selection = pass.partition ? trial_pressure.data() : nullptr;
        run.mpi->exchange_active({{var.ppressure->data(),1}, {mass.data(),var.mat->has_opening_material ? 1 : 0}},
                                 halo_selection);
    } else if (run.mpi)
        run.mpi->exchange(MpiEntity::Node, {{var.ppressure->data(),1}, {var.temperature->data(),run.thermal ? 1 : 0},
            {mass.data(),var.mat->has_opening_material && (next_fraction < 1 || !run.deferred.empty()) ? 1 : 0},
            {candidate_fill.data(),var.mat->has_opening_material && next_fraction == 1 ? 1 : 0}});
#endif
    if (next_fraction == 1 && !run.deferred.empty()) relax_pores(param,var,run);
    if (run.host_pores || next_fraction == 1) {
        const int update = sync ? var.nelem : run.fine_elements;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var,param) firstprivate(step,next_fraction,sync,update) if(update >= 128)
#endif
        #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(next_fraction) \
            if(des_acc_offload_enabled() && var.nelem >= 256)
        for (int j = 0; j < update; ++j) {
            const int e = update == var.nelem ? j : step->fine_element[std::size_t(var.nelem)+j];
            if (!sync && update == var.nelem && !(step->fine_element[e] & 1)) continue;
            auto r = step->reference[e];
            double p, t; fluid_means(var,e,p,t);
            (*var.pore_strain)[e] = r[fluid_pore_strain]+next_fraction*(r[fluid_pore_motion]-r[fluid_recovery])+
                var.mat->beta_mineral(e)*(p-r[fluid_pressure])-var.mat->alpha_solid(e)*(t-r[fluid_temperature]);
            // The initial means are no longer needed after the last inverse.
            // Reuse the accepted means in every incident node's mass audit.
            if (next_fraction == 1) {
                r[fluid_pressure] = p;
                r[fluid_temperature] = t;
                if (param.control.surface_process_option == 1) {
                    // Reuse the finished flux buffer before deposition can
                    // change the material mix. A moving cell carries its
                    // initial solid inventory into its deformed volume.
                    auto cell = step->transport[e];
                    cell[0] = (*var.volume)[e];
                    cell[1] = r[fluid_volume]*(1-r[fluid_phi]-var.mat->created_porosity(e))*var.mat->rho(e);
                    cell[2] = cell[1]*var.mat->cp(e);
                }
            }
        }
    }
}

void HydraulicStep::relax_pores(const Param &param, Variables &var, Subcycle &run)
{
    // Lie split at the common time. Reuse the Euler scratch after
    // all owners have committed the diffusion and motion update.
    for (int n : run.centers) {
        auto flux = [&](double p, double release) {
            double net = 0;
            for (int k = 0; k < var.support.size(n); ++k) {
                const int e = var.support.patch(n)[k], a = run.deferred[e];
                if (a == var.support.local(n)[k])
                    net += pore_equilibration_flux(param,var,e,a,p,geometry[e].grad,mass,release)[a];
            }
            return net;
        };
        auto inventory = [&](double p) {
            double slope;
            return patch_fluid_content(var,reference,n,p,temperature[n],1,slope,nullptr,&initial_pressure,0,1.);
        };
        const double beta = var.mat->beta_fluid();
        if (!relax_storage(interval,(*var.ppressure)[n],mass[n],beta,(*var.water_saturation_in_new_pores)[n] < 1,
                           flux,inventory,trial_pressure[n],rate[n],outgoing[n],candidate_mass[n]))
            die(EXIT_RUNTIME_NAN,"Invalid local hydraulic relaxation.");
    }
#ifdef USEMPI
    if (run.mpi) run.mpi->exchange(MpiEntity::Node,{{trial_pressure.data(),1},{rate.data(),1},{outgoing.data(),1}});
#endif
    // Each endpoint receives the same signed transfer on every
    // rank. Keep the tiny net storage independently of cancellation
    // between much larger through-fluxes.
    std::vector<int> recipients;
    for (const auto &state : run.equilibrium) {
        (*var.ppressure)[state.node] = state.pressure;
        candidate_fill[state.node] = 1;
        mass[state.node] = state.mass;
    }
    for (const auto &transfer : run.exchange) {
        const int n = transfer.first;
        if (pressure_boundary(n,var,run.faces,run.porous_tags) >= 0) run.boundary -= transfer.second;
        else {
            recipients.push_back(n);
            boundary_rate[n] = transfer.second;
        }
    }
    for (int e : run.relaxed_elements) {
        const auto conn = (*var.connectivity)[e];
        const int a = run.deferred[e], n = conn[a];
        const auto start = pore_equilibration_flux(param,var,e,a,(*var.ppressure)[n],geometry[e].grad,mass);
        const auto end = pore_equilibration_flux(param,var,e,a,trial_pressure[n],geometry[e].grad,mass,outgoing[n]);
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int r = conn[j];
            if (j == a || r >= run.owned_nodes || (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] == 0) continue;
            const double delta = rate[n]*start[j]+(interval-rate[n])*end[j];
            if (pressure_boundary(r,var,run.faces,run.porous_tags) >= 0) run.boundary -= delta;
            else {
                if (boundary_rate[r] == 0) recipients.push_back(r);
                boundary_rate[r] += delta;
            }
        }
    }
    const auto neighbours = recipients.size();
    recipients.insert(recipients.end(),run.centers.begin(),run.centers.end());
    for (std::size_t i = 0; i < recipients.size(); ++i) {
        const int n = recipients[i];
        const bool center = i >= neighbours;
        if (!center && boundary_rate[n] == 0) continue;
        const double next = center ? candidate_mass[n] : mass[n]+boundary_rate[n];
        boundary_rate[n] = 0;
        PatchStorage stored{};
        const double guess = center ? trial_pressure[n] : (*var.ppressure)[n];
        const double p = invert_patch_fluid_mass(var,reference,n,1,next,guess,
            temperature[n],initial_pressure[n],initial_mass[n],0,&initial_pressure,candidate_fill[n],0,&stored);
        if (!(std::isfinite(p) && stored.mass >= 0 && std::isfinite(stored.mass)))
            die(EXIT_RUNTIME_NAN,"Invalid mass after local hydraulic relaxation.");
        mass[n] = stored.mass;
        (*var.ppressure)[n] = p;
    }
#ifdef USEMPI
    if (run.mpi) run.mpi->exchange(MpiEntity::Node,{{var.ppressure->data(),1},{candidate_fill.data(),1}});
#endif
}

void HydraulicStep::update_pore_saturation(Variables &var)
{
    auto *const step = this;
    // Commit the same corner volumes used by the local mass inverse.
    // The accepted nodal fill determines the corner on every local
    // copy of a simplex. Only the node owner sees the full volume.
    // Nodes write disjoint corners, including on a shared simplex.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(step) if(var.nnode >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) if(des_acc_offload_enabled() && var.nnode >= 256)
    for (int n = 0; n < var.nnode; ++n) {
        const double p0 = (*var.water_saturation_in_new_pores)[n] == 1 ? step->initial_pressure[n] : 0;
        const double dp = step->candidate_fill[n] == 1 ? (*var.ppressure)[n]-p0 : 0;
        double volume = 0;
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
            if (!var.mat->has_opening_material_fraction(e)) continue;
            double derivative;
            const auto r = step->reference[e];
            const double pore = opened_volume(var,e,i,1,r[fluid_log_volume]+r[fluid_shear_motion],
                                              dp,(*var.temperature)[n]-step->temperature[n],derivative);
            (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] = pore;
            volume += pore;
        }
        (*var.water_saturation_in_new_pores)[n] = volume > 0 ? step->candidate_fill[n] : 0;
    }
    mpi_sync(var,*var.water_saturation_in_new_pores,MpiEntity::Node);
}

void HydraulicStep::update_pore_history(Variables &var)
{
    auto *const step = this;
    const bool frame = var.mat->evolving_frame();
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(step,frame) reduction(|:invalid) if(var.nelem >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(frame) reduction(|:invalid) \
        if(des_acc_offload_enabled() && var.nelem >= 256)
    for (int e = 0; e < var.nelem; ++e) {
        if (frame && !var.mat->frame_valid(e)) invalid = 1;
        update_structural_porosity(var,e);
        if (var.recoverable_dilation) update_recoverable_dilation(var,e,step->reference[e][fluid_recovery]);
    }
    // This solver requires a load-bearing solid. A suspension law would need
    // to select its regime per material before evaluating the solid response.
    if (invalid) die(EXIT_RUNTIME_NAN,"Accepted pore state outside the DEM rigidity range.");
}

void HydraulicStep::report_transport(const Param &param, const Variables &var, const Subcycle &run) const
{
    if (param.debug.dt && run.use_exponential_integration && mpi_reports(var)) {
        std::printf("  Hydraulic exponential stages at step %d: %llu (%zu rows) in %d blocks\n",var.steps,
                    static_cast<unsigned long long>(run.hydraulic_substeps),std::size_t(run.response_rows),run.blocks);
        if (!run.series.empty())
            std::printf("  Hydraulic matrix-free degree %zu, scaled bound %.8g\n",run.series.size()-1,run.radius);
        if (run.modes)
            std::printf("  Hydraulic fast pressure mode %zu nodes, %d iterations, reused %d, rank %zu\n",
                        run.modes->support.size(),run.modes->power_iterations,int(run.modes->reused_seed),
                        run.modes->projections.size());
#ifdef USEMPI
        if (!run.layers.empty())
            std::printf("  Hydraulic stencil depth %zu\n",run.layers.size());
#endif
    } else if (param.debug.dt && run.stabilized && mpi_reports(var)) {
        std::printf("  Hydraulic RKL2 cycles at step %d: %d\n",var.steps,run.integration_cycle_index);
        if (run.limited_stages)
            std::printf("  Hydraulic donor-limited RKL2 stages at step %d: %llu\n",
                        var.steps, static_cast<unsigned long long>(run.limited_stages));
        if (run.euler_steps)
            std::printf("  Hydraulic Euler startup steps at step %d: %llu\n",
                        var.steps, static_cast<unsigned long long>(run.euler_steps));
        std::printf("  Hydraulic RKL2 stages at step %d: %llu\n",
                    var.steps, static_cast<unsigned long long>(run.hydraulic_substeps-run.euler_steps));
    }
    if (param.debug.dt && run.windows && mpi_reports(var))
        std::printf("  Hydraulic local intervals at step %d: %llu\n",
                    var.steps, static_cast<unsigned long long>(run.windows));
    if (var.steps == 1 && run.hydraulic_substeps > 1 && mpi_reports(var))
        std::printf("    Finite-density transport: %llu substeps in %.17g s\n",
                    static_cast<unsigned long long>(run.hydraulic_substeps),interval);
}

void HydraulicStep::check_sensible_heat_balance(Variables &var, Subcycle &run) const
{
    const int owned_nodes = run.owned_nodes;
    const auto faces = run.faces;
    const uint *porous_tags = run.porous_tags;
    const double cf = run.fluid_specific_heat;
    CompensatedSum change, magnitude, buffer_heat_change, buffer_heat_reset;
    for (int n = 0; n < owned_nodes; ++n) {
        const double actual = ((*var.solid_capacity)[n]+cf*mass[n])*(*var.temperature)[n];
        const double old_buffer_heat = cf*initial_split[n]*temperature[n];
        const double new_buffer_heat = cf*(*var.fixed_stress_buffer)[n]*(*var.temperature)[n];
        change.add(actual-initial_energy[n]);
        buffer_heat_change.add(new_buffer_heat-old_buffer_heat);
        if (pressure_boundary(n,var,faces,porous_tags) >= 0)
            buffer_heat_reset.add(-old_buffer_heat);
        magnitude.add(std::fabs(actual)+std::fabs(initial_energy[n])+
                      std::fabs(old_buffer_heat)+std::fabs(new_buffer_heat));
    }
#ifdef USEMPI
    if (run.mpi) {
        double sums[] = {change.sum,magnitude.sum,buffer_heat_change.sum,buffer_heat_reset.sum,
                         run.supplied_heat,run.well_heat,run.carried_heat,run.thermal_reaction};
        run.mpi->sum(sums,8);
        change.sum = sums[0]; magnitude.sum = sums[1];
        buffer_heat_change.sum = sums[2]; buffer_heat_reset.sum = sums[3];
        run.supplied_heat = sums[4]; run.well_heat = sums[5]; run.carried_heat = sums[6]; run.thermal_reaction = sums[7];
    }
#endif
    const double numerical_heat = buffer_heat_change.sum-buffer_heat_reset.sum;
    const double error = change.sum+numerical_heat-run.supplied_heat-run.well_heat-run.carried_heat-run.thermal_reaction;
    const double roundoff = 1024*std::numeric_limits<double>::epsilon()*magnitude.sum+
        1e-10*(std::fabs(change.sum)+std::fabs(numerical_heat)+std::fabs(run.supplied_heat)+
               std::fabs(run.well_heat)+std::fabs(run.carried_heat)+std::fabs(run.thermal_reaction));
    if (!std::isfinite(error) || std::fabs(error) > roundoff) {
        std::fprintf(stderr,"Sensible heat: change %.17g, supplied %.17g, source %.17g, carried %.17g, reaction %.17g, error %.17g, tolerance %.17g, substeps %llu\n",
                     change.sum,run.supplied_heat,run.well_heat,run.carried_heat,run.thermal_reaction,error,roundoff,
                     static_cast<unsigned long long>(run.hydraulic_substeps));
        die(EXIT_INTERNAL_ASSERT,"Finite-density transport fails its sensible-energy constraint.");
    }
    *var.energy_balance = {change.sum,run.supplied_heat,run.well_heat,run.carried_heat,run.thermal_reaction,error};
    var.split_energy_balance = {buffer_heat_change.sum,buffer_heat_reset.sum};
}

void HydraulicStep::check_fluid_mass_balance(Variables &var, Subcycle &run, double stored, double buffer,
                                             double reset, double scale) const
{
#ifdef USEMPI
    if (run.mpi) {
        double sums[] = {stored,buffer,run.extraction,run.boundary,reset,scale};
        run.mpi->sum(sums,6);
        stored = sums[0]; buffer = sums[1]; run.extraction = sums[2];
        run.boundary = sums[3]; reset = sums[4]; scale = sums[5];
    }
#endif
    const double residual = stored+buffer+run.extraction-run.boundary-reset;
    const double tolerance = 512*std::numeric_limits<double>::epsilon()*scale+
        1e-10*(std::fabs(stored)+std::fabs(buffer)+std::fabs(run.extraction)+std::fabs(run.boundary)+std::fabs(reset));
    if (!std::isfinite(residual) || std::fabs(residual) > tolerance) {
        std::fprintf(stderr,"Fluid mass: stored %.17g, buffer %.17g, extraction %.17g, boundary %.17g, reset %.17g, residual %.17g, tolerance %.17g\n",
                     stored,buffer,run.extraction,run.boundary,reset,residual,tolerance);
        die(EXIT_INTERNAL_ASSERT,"Finite-density transport fails its mass constraint.");
    }
    *var.fluid_balance = {stored,buffer,run.extraction,run.boundary,reset,residual};
}

void HydraulicStep::update_fluid_state(const Param &param, Variables &var, Subcycle &run)
{
    auto *const step = this;
    const int owned_nodes = run.owned_nodes;
    const auto faces = run.faces;
    const uint *porous_tags = run.porous_tags;
    const bool thermal = run.thermal;
    if (var.mat->has_opening_material) update_pore_saturation(var);
    // Recompute the physical inventory independently of the inverse.
    // Reuse this value for the sensible heat audit on the same patch.
    double stored = 0, buffer = 0, reset = 0, scale = 0;
    const bool adaptive = hydraulic_adaptive_step(param,var);
    const bool pressure_tangent = var.local_step.needs_pressure_tangent();
    double turnover = 0;
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,param) firstprivate(step,owned_nodes,faces,porous_tags,thermal) \
        firstprivate(adaptive,pressure_tangent) reduction(max:turnover) reduction(+:stored,buffer,reset,scale) reduction(|:invalid) if(sums_in_parallel() && var.nnode >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(owned_nodes,faces,thermal) deviceptr(porous_tags) \
        firstprivate(adaptive,pressure_tangent) reduction(max:turnover) reduction(+:stored,buffer,reset,scale) reduction(|:invalid) if(sums_in_parallel() && des_acc_offload_enabled() && var.nnode >= 256)
    for (int n = 0; n < var.nnode; ++n) {
        (*var.pending_pressure_drop)[n] = step->initial_pressure[n]-(*var.ppressure)[n];
        (*var.pending_temperature)[n] = (*var.temperature)[n]-step->temperature[n];
        if (n >= owned_nodes) continue;
        const bool free = pressure_boundary(n, var, faces, porous_tags) < 0;
        const double next_split = free ? step->fixed_stress_mass_per_pressure[n]*((*var.ppressure)[n]-step->initial_pressure[n]) : 0;
        if (!free) reset -= step->initial_split[n];
        (*var.fixed_stress_buffer)[n] = next_split;
        double slope;
        const double actual = patch_fluid_content(var,CurrentReference{param,var,&step->reference},n,
                              (*var.ppressure)[n],(*var.temperature)[n],0,slope,nullptr);
        if (!(actual >= 0 && std::isfinite(actual))) invalid = 1;
        // Lend the linear-storage scratch to the wave correction. The
        // mass assembly restores it before the next physical interval.
        if (pressure_tangent) (*var.nodal_pressure_storage)[n] = free ? slope : double(fixed_pressure_storage);
        if (thermal || param.control.surface_process_option == 1) step->mass[n] = actual;
        // Compare physical mass on the same patch, excluding the split
        // buffer. Use both endpoints so a first filling has unit change
        // and no arbitrary reference pore volume is needed.
        double change = 0;
        if (adaptive && free && actual > 0 && (*var.pending_pressure_drop)[n] != 0)
            change = std::fabs(actual-step->initial_mass[n])/std::max(actual,step->initial_mass[n]);
        turnover = std::max(turnover,change);
        stored += actual-step->initial_mass[n];
        buffer += next_split-step->initial_split[n];
        scale += step->initial_mass[n];
    }
    var.max_relative_water_mass_rate = turnover/interval;
    if (invalid) die(EXIT_RUNTIME_NAN,"Invalid fluid mass.");
    update_pore_history(var);
    // Revert to Euler-first selection when a direct start would
    // have required a second assembly. Keep the allocation for reuse.
    if (!run.stabilized || run.euler_steps || interval < stabilization_step_ratio*run.initial_dt_limit)
        flux_history.clear();
    report_transport(param, var, run);
    check_fluid_mass_balance(var, run, stored, buffer, reset, scale);
    if (thermal) {
        check_sensible_heat_balance(var, run);
        if (var.pending_shear_heat) std::fill(var.pending_shear_heat->begin(),var.pending_shear_heat->end(),0.0);
    }
}

#pragma acc routine seq
static inline double apply_surface_volume_changes(const Variables &var, const elem_cache &transport,
                                                  int n, double &removed, double &added)
{
    double current = 0;
    const int *patch = var.support.patch(n);
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k];
        const double before = transport[e][0], after = (*var.volume)[e];
        current += after;
        if (after > before) {
            added += after-before;
            if (var.new_porosity_at_vertex)
                (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+var.support.local(n)[k]] *= before/after;
        } else {
            removed += before-after;
        }
    }
    return current;
}

// Mass and heat capacity have different weights in a mixed patch.
// The common corner factor 1/N cancels in each ratio.
#pragma acc routine seq
static inline bool compute_eroded_mass_and_capacity(const Variables &var, const elem_cache &transport,
                                                    int n, double &lost_mass, double &lost_capacity)
{
    const int *patch = var.support.patch(n);
    double mass = 0, capacity = 0;
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k];
        const auto cell = transport[e];
        const double loss = std::max(0.,cell[0]-(*var.volume)[e])/cell[0];
        mass += cell[1];
        capacity += cell[2];
        lost_mass += loss*cell[1];
        lost_capacity += loss*cell[2];
    }
    if (!(mass > 0 && std::isfinite(mass) && capacity >= 0 && std::isfinite(capacity)))
        return false;
    lost_mass *= (*var.solid_mass)[n]/mass;
    if (capacity > 0) lost_capacity *= (*var.solid_capacity)[n]/capacity;
    return true;
}

// After Darcy transport the surface exchanges material at the receiving
// pressure and temperature. The transport scratch holds the material volumes,
// before the surface moved. Erosion exports the local mixture. Deposition adds
// fresh sediment, whose intact part has no opening history or water.
void HydraulicStep::surface_exchange(const Param &param, Variables &var)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::SurfaceExchange,var)) return;
    auto *mpi = var.mpi && var.mpi->in_kernel() ? var.mpi : nullptr;
#endif
    auto *const step = this;
    const int owned = mpi_node_end(var);
    const bool pressure_tangent = var.local_step.needs_pressure_tangent();
    const int sediment = param.mat.mattype_sediment;
    const double density = (1-param.ic.porosity[sediment])*param.mat.rho0[sediment];
    const double cp = param.mat.heat_capacity[sediment], cf = param.mat.fluid_heat_capacity;
    const double expansion = param.mat.alpha[sediment];
    double water = 0, heat = 0;
    int invalid = 0;
    // Per-corner storage must be diluted on the ghosts too. Each node
    // writes only its own corner before reading the new patch mass.
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) firstprivate(step,owned,density,cp,cf,expansion,pressure_tangent) \
        reduction(+:water,heat) reduction(|:invalid) if(sums_in_parallel() && var.nnode >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(owned,density,cp,cf,expansion) \
        reduction(+:water,heat) reduction(|:invalid) if(sums_in_parallel() && des_acc_offload_enabled() && var.nnode >= 256)
    for (int n = 0; n < var.nnode; ++n) {
        double removed = 0, added = 0;
        const double current = apply_surface_volume_changes(var, step->transport, n, removed, added);
        if (n >= owned) continue;
        // The force corrector and mixed stress use the post-surface mesh.
        (*var.volume_n)[n] = current;
        if (removed == 0 && added == 0) continue;
        const double t = (*var.temperature)[n];
        double lost_mass = 0, lost_capacity = 0;
        if (removed > 0 && !compute_eroded_mass_and_capacity(var, step->transport, n, lost_mass, lost_capacity)) {
            invalid = 1;
            continue;
        }
        const double incoming = density*(1-expansion*(t-273.))*added/NODES_PER_ELEM;
        const double dc = incoming*cp-lost_capacity;
        (*var.solid_mass)[n] += incoming-lost_mass;
        (*var.solid_capacity)[n] += dc;
        double slope;
        const double m = patch_fluid_content(var,CurrentReference{param,var},n,
            (*var.ppressure)[n],t,0,slope,nullptr);
        if (!(m >= 0 && std::isfinite(m) && (*var.solid_mass)[n] > 0 && (*var.solid_capacity)[n] >= 0))
            invalid = 1;
        if (pressure_tangent && (*var.nodal_pressure_storage)[n] != fixed_pressure_storage)
            (*var.nodal_pressure_storage)[n] = slope;
        const double dm = m-step->mass[n];
        water += dm;
        heat += (dc+cf*dm)*t;
    }
    if (invalid) die(EXIT_RUNTIME_NAN,"Invalid surface material inventory.");
#ifdef USEMPI
    if (mpi) {
        double sums[] = {water,heat};
        mpi->sum(sums,2);
        water = sums[0]; heat = sums[1];
        mpi->exchange(MpiEntity::Node, {{var.solid_mass->data(),1},{var.solid_capacity->data(),1},
                                        {var.volume_n->data(),1}});
    }
#endif
    // Include sediment exchange in both the storage change and net boundary input.
    (*var.fluid_balance)[0] += water;
    (*var.fluid_balance)[3] += water;
    if (var.energy_balance) {
        (*var.energy_balance)[0] += heat;
        (*var.energy_balance)[3] += heat;
    }
}

namespace {

// Pressure storage and fixed-stress buffer coefficient of element e in the
// remapped content. With mechanical feedback off, storage is the reduced flow
// model's capacity. The saturation-dependent part is subtracted in
// proportion to the empty pore fraction when weighted storage is enabled.
struct RemapCoefficients {
    double storage, fixed_stress_storage_coefficient, strain_induced_fluid_content, volumetric_strain;
    double porosity, saturation_dependent_storage, thermal;
};

RemapCoefficients remap_coefficients(const Param &param, const Variables &var, int e)
{
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const double volumetric_strain = feedback ? trace((*var.strain)[e]) : 0;
    double strain_induced_fluid_content = feedback ? var.mat->alpha_biot(e)*volumetric_strain : 0;
    if (var.plastic_pore_content) strain_induced_fluid_content += (*var.plastic_pore_content)[e];
    return {feedback ? hydraulic_inverse_biot_modulus(*var.mat,e,var.mat->phi0(e)) : hydraulic_storage(param,*var.mat,e),
            feedback && !hydraulic_strain_form(param) ? hydraulic_fixed_stress_lag(*var.mat,e) : 0,
            strain_induced_fluid_content,
            volumetric_strain, var.mat->has_partial_saturation && hydraulic_element(*var.mat,e) ? var.mat->phi(e) : 0,
            var.mat->saturation_weighted_storage && hydraulic_element(*var.mat,e) ? hydraulic_fluid_storage(*var.mat,e,var.mat->phi0(e)) : 0,
            param.control.has_thermal_pressurization && hydraulic_element(*var.mat,e)
                ? thermal_content_coefficient(*var.mat,e,!feedback) : 0};
}

// Mobile content and numerical fixed-stress buffer; returns
// the pressure part of the mobile content. Unsaturated content is measured
// from full saturation, storage*p - phi*(1-S), less the empty fraction of the fluid
// storage times p when storage is weighted by S, plus the dilatation weighted by Bishop's
// chi = Se.
// The mechanical source alpha*chi*d(strain) adds water only as the strain
// changes, so the dilatation term, exact while chi stays constant, is set
// by the remapped state and stays fixed through a pressure correction at
// fixed strain. A node that is wet keeps the saturated content, because S
// and Se are exactly 1 there. dilatation, if given, receives that term.
// Thermal pressurization removes thermal*(T - T0) from the pressure part.
double remap_content(const Param &param, const Variables &var, int e, int n, double p, const RemapCoefficients &coef,
                     bool feedback, double value[2], double *dilatation = nullptr)
{
    double pressure_content = coef.storage*p, se = 1;
    if (coef.porosity > 0) {
        double sat;
        se = element_effective_saturation(*var.mat,e,p,&sat);
        pressure_content += coef.porosity*(sat-1);
        if (coef.saturation_dependent_storage != 0) pressure_content -= coef.saturation_dependent_storage*(1-sat)*p;
    }
    if (coef.thermal != 0)
        pressure_content -= coef.thermal*((*var.temperature)[n]-param.bc.surface_temperature);
    value[0] = pressure_content;
    if (feedback) value[0] += coef.strain_induced_fluid_content*se;
    if (dilatation) *dilatation = coef.strain_induced_fluid_content*se;
    value[1] = -coef.fixed_stress_storage_coefficient*(*var.pending_pressure_drop)[n];
    return pressure_content;
}

// Keep effective stress under the nodal changes in mechanical pressure.
void restore_remapped_stress(const Variables &var, int e, bool viscous, bool lagged,
                             bool changed, const double_vec &pressure_change)
{
    if (!hydraulic_element(*var.mat, e)) return;
    const bool plane_strain = var.mat->is_plane_strain;
    double equivalent_change = 0;
    bool moved = false;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = (*var.connectivity)[e][j];
        const double change = pressure_change[n];
        if (change == 0) continue;
        moved = true;
        if (viscous) break;
        if (var.mat->has_partial_saturation) {
            const double p = (*var.ppressure)[n] + (lagged ? (*var.pending_pressure_drop)[n] : 0);
            const double before = p - change;
            const double after_se = element_effective_saturation(*var.mat,e,p);
            const double before_se = element_effective_saturation(*var.mat,e,before);
            equivalent_change += after_se == 1 && before_se == 1 ? change
                                : after_se*p - before_se*before;
        } else equivalent_change += change;
    }
    if (!moved && !(viscous && changed)) return;

    TensorAccessor stress = (*var.stress)[e];
    const double alpha = var.mat->alpha_biot(e);
    double shift = -alpha*equivalent_change/NODES_PER_ELEM;
    if (viscous) {
        // The bulk stress follows the remapped dilatation and its mechanical pressure.
        const auto p = element_pressure<false>(var, e, *var.ppressure, *var.pending_pressure_drop, lagged, true);
        const double bulk = var.mat->bulkm(e) * trace((*var.strain)[e]);
        const double mean = mean_normal_stress(stress, plane_strain ? &(*var.stressyy)[e] : nullptr);
        shift = bulk - alpha * (p.equivalent + p.equivalent_increment) - mean;
    }
    if (shift == 0) return;
    for (int d = 0; d < NDIMS; ++d) stress[d] += shift;
    if (plane_strain) (*var.stressyy)[e] += shift;
}

double unsaturated_remap_offset(const Variables &var, const int_vec &cells, const uchar_vec &adjustable,
                                double difference, double capacity, double tolerance)
{
    // The shift leaves the strain, and so the dilatation term, unchanged.
    // Saturation is monotone in pressure, and the content rises at least at
    // capacity less the fluid storage of the pores empty at residual
    // saturation (zero unless that storage is weighted by S), so difference
    // over that floor brackets the root with zero even where a saturation
    // curve is flat.
    const double bound = difference/capacity;
    if (!std::isfinite(bound)) die(EXIT_RUNTIME_NAN,"Invalid fluid remap correction.");
    // The free (element, node) entries, their pore volume, fluid storage and
    // saturation before the shift are fixed during the bisection.
    struct Entry { int e; double p, pores, fluid, sat; };
    std::vector<Entry> entries;
    double empty_storage = 0, unsaturated_storage = 0;
    for (int e : cells) {
        if (!hydraulic_element(*var.mat, e)) continue;
        const double pores = (*var.volume)[e]*var.mat->phi(e)/NODES_PER_ELEM;
        const double fluid = var.mat->saturation_weighted_storage
            ? (*var.volume)[e]*hydraulic_fluid_storage(*var.mat,e,var.mat->phi0(e))/NODES_PER_ELEM : 0;
        const double residual = fluid != 0 ? element_residual_saturation(*var.mat,e) : 1;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = (*var.connectivity)[e][j];
            if (!adjustable[n]) continue;
            const double p = (*var.ppressure)[n];
            double before;
            element_effective_saturation(*var.mat,e,p,&before);
            entries.push_back({e, p, pores, fluid, before});
            empty_storage += fluid*(1-residual);
            unsaturated_storage += fluid*(1-before);
        }
    }
    const double reach = empty_storage == 0 ? bound : difference/(capacity-empty_storage);
    if (!(capacity > empty_storage && std::isfinite(reach)))
        die(EXIT_RUNTIME_NAN,"Invalid fluid remap correction.");
    // Change of the pore water after a uniform shift, and that of the whole
    // pressure part of the content beyond capacity*shift.
    const auto saturation_content_change = [&](double shift, double *water = nullptr) {
        double change = 0, moved = 0;
        for (const Entry &k : entries) {
            double after;
            element_effective_saturation(*var.mat,k.e,k.p+shift,&after);
            moved += k.pores*(after-k.sat);
            if (k.fluid != 0) change -= k.fluid*((1-after)*(k.p+shift)-(1-k.sat)*k.p);
        }
        if (water) *water = moved;
        return change+moved;
    };
    // Where no saturation changes over the bracket, the content is linear in
    // the shift, with the fluid storage of the empty pores removed.
    double water;
    saturation_content_change(reach, &water);
    if (water == 0) return difference/(capacity-unsaturated_storage);
    double lo = std::min(0.0,reach), hi = std::max(0.0,reach);
    for (;;) {
        const double shift = .5*lo+.5*hi;
        const double change = capacity*shift + saturation_content_change(shift);
        if (std::fabs(change-difference) <= tolerance || shift == lo || shift == hi) return shift;
        if (change < difference) lo = shift;
        else hi = shift;
    }
}

} // namespace

// Pressure transport commits once, on the accepted geometry. The explicit
// force uses that pressure in this interval; a moving-mesh predictor must not
// add a second momentum kick or use the next GVS interval/mass for this one.
void HydraulicStep::correct_mechanics(const Param &param, Variables &var)
{
    #pragma acc wait
    const int owned_nodes = mpi_node_end(var);
    if (!param.control.has_PT && param.control.has_moving_mesh && !param.control.surface_process_option &&
        (param.control.gravity != 0 || param.control.is_using_mixed_stress)) {
        // The pressure corrector uses the new nodal volumes for gravity and
        // mixed stress. The momentum update still uses the start-of-step mass.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) firstprivate(owned_nodes)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned_nodes)
        for (int n = 0; n < owned_nodes; ++n) {
            const int *patch = var.support.patch(n);
            double volume = 0;
            for (int i = 0; i < var.support.size(n); ++i)
                volume += (*var.volume)[patch[i]];
            (*var.volume_n)[n] = volume;
        }
        mpi_sync(var, *var.volume_n, MpiEntity::Node);
    }
    const int owned_elements = mpi_element_end(var);
    if (!param.control.has_PT) var.dt = interval;
    if (!param.control.has_PT && param.control.has_moving_mesh && !var.local_step.has_waves())
        std::copy(initial_velocity.begin(),initial_velocity.end(),var.vel->begin());
    const bool automatic = hydraulic_coupling_control(param,var);
    if ((param.debug.dt || automatic) && !param.control.has_PT) {
        // End-point versus trapezoidal impulse of the isotropic
        // corrector, before nodal stress smoothing. The same correction
        // includes the change in stiffness as pores open or close.
        double peak = 0, scale = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var,param) firstprivate(owned_elements,automatic) reduction(max:peak,scale)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned_elements,automatic) reduction(max:peak,scale)
        for (int e = 0; e < owned_elements; ++e) {
            const double change = correct_element_stress(param,var,e,nullptr);
            peak = std::max(peak,std::fabs(change));
            if (automatic && (change != 0 || hydraulic_element(*var.mat,e))) {
                const double *yy = NDIMS == 2 && var.mat->is_plane_strain ? &(*var.stressyy)[e] : nullptr;
                const double mean = mean_normal_stress((*var.stress)[e],yy);
                scale = std::max(scale,std::max(std::fabs(mean),std::fabs(mean-change)));
            }
        }
        correction_peak = peak;
        normal_scale = scale;
#ifdef USEMPI
        if (param.debug.dt && var.mpi && var.mpi->in_kernel()) var.mpi->maximum(&peak,1);
#endif
        if (param.debug.dt && mpi_reports(var))
            std::printf("  Coupling impulse defect at step %d: %.17g Pa s\n",var.steps,.5*interval*peak);
    } else {
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, param) firstprivate(owned_elements)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned_elements)
        for (int e = 0; e < owned_elements; ++e)
            correct_element_stress(param,var,e,nullptr);
    }
    var.fluid_pressure_consumed = true;
}

#pragma acc routine seq
static inline void rescale_deviatoric_stress(Variables &var, int e, double previous, double current)
{
    // Preserve elastic strain when the shear stiffness changes.
    auto s = (*var.stress)[e];
    const bool plane = NDIMS == 2 && var.mat->is_plane_strain;
    const double mean = (trace(s)+(plane ? (*var.stressyy)[e] : 0))/(NDIMS+plane);
    const double scale = previous > 0 ? (current-previous)/previous : 0;
    for (int i = 0; i < NSTR; ++i)
        s[i] += scale*(s[i]-(i < NDIMS ? mean : 0));
    if (plane) (*var.stressyy)[e] += scale*((*var.stressyy)[e]-mean);
}

double HydraulicStep::correct_elastic_frame(const Param &param, Variables &var, int e,
                                            const MatProps::ElasticFrame *trial)
{
    const double dp = trial ? 0 :
        element_pressure<false>(var,e,*var.ppressure,*var.pending_pressure_drop,true,false).equivalent_increment;
    auto &frame = elastic[e];
    const auto r = reference[e];
    const double x0 = r[fluid_pore_strain];
    const double x1 = trial ? x0+r[fluid_pore_motion]-r[fluid_recovery] : var.mat->strain_at(e);
    const auto intact = var.mat->pore_frame(e);
    const double plastic = var.plastic_volume_strain_increment ? (*var.plastic_volume_strain_increment)[e] : 0;
    const double dv = r[fluid_log_volume]-plastic;
    const double pore0 = intact.weight ? opening[e].pore : 0;
    const double pw = intact.weight && !trial ? opening[e].pressure-filled_mean(var,e,*var.ppressure) : 0;
    const double thermal = !trial && param.control.has_thermal_pressurization ?
        var.mat->alpha_solid(e)*hydraulic_temperature_change(var,e) : 0;
    const double motion = dv+r[fluid_shear_motion]-intact.beta*pw-thermal;
    const double pore1 = trial ? (intact.weight ? opening_path(*var.mat,e,pore0,plastic,motion).phi : 0)
                               : var.mat->created_porosity(e);
    const auto end = trial ? *trial : var.mat->elastic_frame(e,x1,pore1);
    const double dx = x1-x0;
    // Integrate the volumetric tangent and its pressure conjugate
    // over the same path in pore strain.
    // Four-point Gauss-Lobatto reuses both endpoint tangents.
    const double l = .5-1/std::sqrt(20.), h = .5+1/std::sqrt(20.);
    const bool active = pore0 > 0 || pore1 > 0;
    const double pl = active ? opening_path(*var.mat,e,pore0,l*plastic,l*motion).phi : 0;
    const double ph = active ? opening_path(*var.mat,e,pore0,h*plastic,h*motion).phi : 0;
    const auto left = var.mat->elastic_frame(e,x0+l*dx,pl,false);
    const auto right = var.mat->elastic_frame(e,x0+h*dx,ph,false);
    const double k = (frame.start.bulk+5*(left.bulk+right.bulk)+end.bulk)/12;
    const double alpha = (frame.start.coupling+5*(left.coupling+right.coupling)+end.coupling)/12;
    double increment = alpha*dp + (k-frame.start.bulk)*dv +
        k*r[fluid_shear_motion];
    // The host pressure increment already includes the mixed retention law.
    // The intact share may still be vented at a pressurized host node.
    if (active && pw != dp) {
        const double opened = intact.weight == 1 ? alpha :
            (var.mat->opened_biot(e,pore0)+5*(var.mat->opened_biot(e,pl)+
             var.mat->opened_biot(e,ph))+var.mat->opened_biot(e,pore1))/12;
        increment += opened*(pw-dp);
    }
    increment += (end.bulk-k)*thermal;
    const double dg = end.shear_slope;
    increment += (end.shear+(1-end.phi)*dg)*frame.shear_norm
        -frame.mean_shear_load;
    double previous = frame.start.shear;
    if (trial) {
        frame.trial_increment = increment;
        frame.trial_shear = end.shear;
    } else if (param.control.has_PT) {
        // The accepted trial already carries the drained correction.
        // Add only the change due to transport and mesh motion.
        increment -= frame.trial_increment;
        previous = frame.trial_shear;
    }
    rescale_deviatoric_stress(var,e,previous,end.shear);
    return increment;
}

#pragma acc routine seq
static inline double host_pore_stress_increment(const Variables &var, int e, ElemCacheAccessor r)
{
    const double a = var.mat->existing_biot(e);
    const double old = var.mat->evolving_frame() ? var.mat->host_state(e,r[fluid_pore_strain]).coupling :
                       pore_coupling(var.mat->phi0(e),a,r[fluid_phi]);
    const double current = var.mat->host_coupling(e);
    const auto load = element_pressure<false>(var,e,*var.ppressure,*var.pending_pressure_drop,true,old != current);
    return old*load.equivalent_increment + (old-current)*load.equivalent;
}

double HydraulicStep::correct_element_stress(const Param &param, Variables &var, int e,
                                             const MatProps::ElasticFrame *trial)
{
    const double increment = elastic.empty()
        ? host_pore_stress_increment(var,e,reference[e])
        : correct_elastic_frame(param,var,e,trial);
    for (int d = 0; d < NDIMS; ++d) (*var.stress)[e][d] += increment;
    const bool plane_strain = NDIMS == 2 && var.mat->is_plane_strain;
    if (plane_strain) (*var.stressyy)[e] += increment;
    if (param.control.is_using_mixed_stress)
        (*var.dpressure)[e] += (NDIMS + plane_strain)*increment;
    return increment;
}

ContentRemap::ContentRemap(const Param &param, const Variables &var) :
    fluid(param.control.has_hydraulic_diffusion && param.control.fluid_mass_option == 0),
    nonlinear(param.control.fluid_mass_option == 1)
{
    if (!param.control.has_hydraulic_diffusion && !var.pending_shear_heat) return;
    #pragma acc wait
    if (var.pending_shear_heat) {
        heat_density.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            heat_density[e] = (*var.pending_shear_heat)[e]/(*var.volume)[e];
            heat_total += (*var.pending_shear_heat)[e];
        }
    }
    if (var.pore_strain) {
        old_pore_fraction.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) old_pore_fraction[e] = var.mat->phi(e);
    }
    if (nonlinear) {
        const auto volume = lumped_volume(var);
        const bool thermal = has_temperature_transport(param);
        CompensatedSum total_inventory[inventory_channels];
        inventory.resize(var.nelem);
        if (var.new_porosity_at_vertex) old_created.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            double p, t; fluid_means(var,e,p,t);
            const double ratio = effective_fluid_volume(param,var,e)/(*var.volume)[e];
            if (var.new_porosity_at_vertex) old_created[e].pore = var.mat->created_porosity(e);
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const int n = (*var.connectivity)[e][j];
                const auto state = remap_fluid_state(var,e,n,(*var.ppressure)[n],p,t);
                const double mass = ratio*state.density*state.water_fraction;
                if (var.new_porosity_at_vertex) {
                    const double occupied = state.opened_water;
                    auto &created = old_created[e];
                    created.water_at[j] = ratio*state.density*occupied;
                    created.heat_at[j] = var.mat->cp_fluid()*created.water_at[j]*(*var.temperature)[n];
                    created.occupied += occupied/NODES_PER_ELEM;
                    created.water += created.water_at[j]/NODES_PER_ELEM;
                    created.heat += created.heat_at[j]/NODES_PER_ELEM;
                }
                const double solid = (*var.solid_mass)[n]/volume[n], capacity = (*var.solid_capacity)[n]/volume[n];
                const double cf = var.mat->cp_fluid(), t_node = (*var.temperature)[n];
                const double split = (*var.fixed_stress_buffer)[n]/volume[n];
                const double values[inventory_channels] = {mass,split,solid,capacity,
                    (capacity+cf*mass)*t_node,t_node-(*var.pending_temperature)[n],
                    thermal ? cf*split*t_node : 0.};
                for (int k = 0; k < inventory_channels; ++k) {
                    inventory[e][k*NODES_PER_ELEM+j] = values[k];
                    total_inventory[k].add((*var.volume)[e]*values[k]/NODES_PER_ELEM);
                }
            }
        }
        for (int k = 0; k < inventory_channels; ++k) inventory_total[k] = total_inventory[k].sum;
    }
    if (!fluid) return;
    old_content.resize(var.nelem);
    if (var.matrix_pressure) old_dual_porosity_matrix_content.resize(var.nelem);
    if (var.mat->has_nonporous_material) old_porous.resize(var.nelem);
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    if (feedback) old_volumetric_strain.resize(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        const auto coef = remap_coefficients(param,var,e);
        if (!old_porous.empty()) old_porous[e] = hydraulic_element(*var.mat,e);
        if (feedback) old_volumetric_strain[e] = coef.volumetric_strain;
        const double volume = (*var.volume)[e];
        if (!old_dual_porosity_matrix_content.empty()) {
            old_dual_porosity_matrix_content[e] = var.mat->matrix_capacity(e)*(*var.matrix_pressure)[e];
            total_matrix_fluid_volume += volume*old_dual_porosity_matrix_content[e];
        }
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double value[2];
            const int n = (*var.connectivity)[e][j];
            remap_content(param,var,e,n,(*var.ppressure)[n],coef,feedback,value);
            total += volume*value[0]/NODES_PER_ELEM;
            for (int k = 0; k < 2; ++k)
                old_content[e][k*NODES_PER_ELEM+j] = value[k];
        }
    }
}

// Interface reconstruction takes bulk shares. Material fractions stored
// in checkpoints are solid shares, so restore each group's own pore space.
double_vec2D ContentRemap::bulk_fractions(const Param &param, const double_vec2D &solid)
{
    double_vec2D bulk(solid);
    old_pore_support.assign(solid.size(),{});
    for (std::size_t e = 0; e < solid.size(); ++e) {
        const double phi = old_pore_fraction[e];
        const PoreVolumes pore = {phi-old_created[e].pore,old_created[e].pore};
        PoreVolumes total = {};
        for (int m = 0; m < param.mat.nmat; ++m)
            total[pore_group(param,m)] += solid[e][m];
        for (int m = 0; m < param.mat.nmat; ++m) {
            const auto group = pore_group(param,m);
            if (total[group] == 0) continue;
            bulk[e][m] = (1-phi)*solid[e][m]+pore[group]*(solid[e][m]/total[group]);
            old_pore_support[e][group] += bulk[e][m];
        }
    }
    return bulk;
}

double ContentRemap::pore_fraction(int donor, PoreGroup group) const
{
    const double volume = old_pore_support[donor][group];
    if (volume == 0) return 0;
    const double created = old_created[donor].pore;
    return (group == host_pores ? old_pore_fraction[donor]-created : created)/volume;
}

namespace {

// Extensive quantities on the median dual of a receiving simplex.
struct PoreParcel {
    double volume, occupied, water, heat;
};
struct CornerPores {
    PoreParcel vented, full;
};

// A trace of empty space mixed into a pressurized corner would vent its
// entire nodal storage. Exchange that space for the same volume of liquid
// from vented parcels of this simplex, carrying their mass and heat. Use
// interpolated pressure only to locate the front. The EOS recovers pressure.
void separate_front(CornerPores *corners, const Variables &var, int e)
{
    const auto nodes = (*var.connectivity)[e];
    // Classify by overlap volume, so roundoff in interpolated ambient
    // pressures cannot disqualify a donor. Never draw from full parcels.
    double needed = 0;
    PoreParcel available = {};
    double deficit[NODES_PER_ELEM] = {};
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const auto &part = corners[i].vented;
        if (corners[i].full.volume > part.volume) {
            if ((*var.ppressure)[nodes[i]] > 0) {
                deficit[i] = part.volume - part.occupied;
                needed += deficit[i];
            }
        } else {
            available.occupied += part.occupied;
            available.water += part.water;
            available.heat += part.heat;
        }
    }
    // Without enough local water keep the geometric projection.
    if (needed <= 0 || needed > available.occupied) return;
    const double keep = (available.occupied - needed) / available.occupied;
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        auto &part = corners[i].vented;
        if (deficit[i] > 0) {
            const double share = deficit[i] / available.occupied;
            part.occupied = part.volume;
            part.water += share * available.water;
            part.heat += share * available.heat;
        } else if (corners[i].full.volume <= part.volume) {
            part.occupied *= keep;
            part.water *= keep;
            part.heat *= keep;
        }
    }
}

} // namespace

// Scratch for one overlap traversal. Every field uses the same donor intersections.
struct ContentRemap::DonorFields {
    const array_t &coordinates;
    const conn_t &connectivity;
    double_vec porosity{}, structural_porosity{}, new_porosity_at_vertex{}, water_saturation{};
    double_vec plastic_content{}, pending_plastic_content{};
    bool mixed = false;
    uint constrained = 0;

    // A receiving cell without storage delegates the content of each porous donor
    // to a porous receiver in that donor's overlap support.
    struct Receiver { int cell = -1; double volume = 0; };
    struct DonorBudget {
        Receiver porous, dry;
        double content[2] = {}, magnitude[2] = {};
    };
    std::vector<DonorBudget> donor_budget{};
};

struct ContentRemap::CellPores {
    std::array<CornerPores,NODES_PER_ELEM> corners;
    bool sharpen;
};

bool ContentRemap::prepare_overlap_transfer(const Param &param, Variables &var, const CellTransfer &transfer_cells,
                                            DonorFields &donors)
{
    const bool hydraulic = fluid || nonlinear;
    const bool transfer_heat = !heat_density.empty();
    const bool transfer_plastic = var.plastic_pore_content != nullptr;
    if (!hydraulic && !var.porosity && !transfer_heat && !transfer_plastic && !transfer_cells) return false;
    #pragma acc wait
    if (var.pore_strain) {
        var.porosity->resize(var.nelem);
    } else if (var.porosity) {
        const double seed = param.ic.porosity.front();
        const auto matches_seed = [seed](double phi) { return phi == seed; };
        if (std::all_of(param.ic.porosity.begin(), param.ic.porosity.end(), matches_seed) &&
            std::all_of(var.porosity->begin(), var.porosity->end(), matches_seed)) {
            var.porosity->resize(var.nelem, seed);
        } else {
            donors.porosity.swap(*var.porosity);
            var.porosity->resize(var.nelem);
        }
    }
    const bool transfer_porosity = !donors.porosity.empty();
    if (!hydraulic && !transfer_porosity && !var.structural_porosity &&
        !transfer_heat && !transfer_plastic && !transfer_cells) return false;
    if (var.structural_porosity) {
        donors.structural_porosity.swap(*var.structural_porosity);
        var.structural_porosity->resize(var.nelem);
    }
    if (var.new_porosity_at_vertex) {
        donors.new_porosity_at_vertex.swap(*var.new_porosity_at_vertex);
        donors.water_saturation.swap(*var.water_saturation_in_new_pores);
        var.new_porosity_at_vertex->resize(var.nelem*NODES_PER_ELEM,0.);
        var.water_saturation_in_new_pores->resize(var.nnode,0.);
        mapped_capacity.assign(var.nnode,0.);
    }
    if (transfer_plastic) {
        donors.plastic_content.swap(*var.plastic_pore_content);
        donors.pending_plastic_content.swap(*var.pending_plastic_pore_content);
        var.plastic_pore_content->resize(var.nelem);
        var.pending_plastic_pore_content->resize(var.nelem);
    }
    donors.mixed = fluid && std::find(param.ic.porosity.begin(), param.ic.porosity.end(), 0.0) !=
                           param.ic.porosity.end();
    if (nonlinear) {
        projected.resize(var.nnode,0.0);
        cell_overlap_inventory.resize(var.nelem,0.0);
    }
    if (var.pore_strain) overlap_pore_and_bulk_volume.resize(var.nelem,0.0);
    if (transfer_heat) mapped_heat.assign(var.nelem,0.0);
    if (!old_dual_porosity_matrix_content.empty()) dual_porosity_overlap.resize(var.nelem);
    if (hydraulic) outside.resize(var.nelem,0.0);
    if (fluid) budget.resize(var.nelem);
    donors.donor_budget.resize(old_porous.size());
    if (var.new_porosity_at_vertex) {
        const auto faces = pressure_faces(param.bc);
        donors.constrained = faces.prescribed | faces.hold_initial;
        if (has_temperature_transport(param))
            for (int side = 0; side < nbdrytypes_hydro; ++side)
                if (param.bc.tbc[side] == 1) donors.constrained |= 1U << side;
    }
    return true;
}

std::optional<double> ContentRemap::project_porosity(const Param &param, Variables &var, const DonorFields &donors,
                                                     const CellTransfer &transfer_cells, int e, const std::vector<CellOverlap> &overlaps,
                                                     double covered_volume, double uncovered, std::vector<PoreOverlap> &pores) const
{
    const bool transfer_porosity = !donors.porosity.empty();
    const auto &porosity_donors = old_pore_fraction.empty() ? donors.porosity : old_pore_fraction;
    const auto porosity = transfer_cells ?
        transfer_cells(e, overlaps, covered_volume, uncovered, porosity_donors, pores) : std::nullopt;
    if (var.structural_porosity) {
        const double exterior = uncovered == 0 ? 0. : var.material_fractions ?
            initial_porosity(param.ic, (*var.material_fractions)[e]) :
            initial_porosity(param.ic, (*var.elemmarkers)[e]);
        (*var.structural_porosity)[e] = project_cell_average(overlaps,donors.structural_porosity,covered_volume,uncovered,exterior);
    }
    if (porosity && !var.pore_strain) {
        (*var.porosity)[e] = *porosity;
    } else if (transfer_porosity) {
        const double exterior = uncovered > 0 ? initial_porosity(param.ic, (*var.elemmarkers)[e]) : 0;
        (*var.porosity)[e] = project_cell_average(overlaps, donors.porosity, covered_volume, uncovered, exterior);
    }
    return porosity;
}

void ContentRemap::copy_cell_inventory(Variables &var, const DonorFields &donors, int e, int repeated,
                                       const int *match, double volume)
{
    const auto nodes = (*var.connectivity)[e];
    // Lumped nodal inventory is already on the same support.
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int k = 0; k < inventory_channels; ++k)
            projected[nodes[i]][k] += volume/NODES_PER_ELEM*inventory[repeated][k*NODES_PER_ELEM+match[i]];
    if (var.new_porosity_at_vertex) {
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const double pore = donors.new_porosity_at_vertex[repeated*NODES_PER_ELEM+match[i]];
            (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] = pore;
            mapped_capacity[nodes[i]] += volume*pore/NODES_PER_ELEM;
            (*var.water_saturation_in_new_pores)[nodes[i]] += volume*pore/NODES_PER_ELEM*
                donors.water_saturation[donors.connectivity[repeated][match[i]]];
        }
    }
}

void ContentRemap::project_donor(const Variables &var, DonorFields &donors, int e, const CellOverlap &cell_overlap,
                                 const PoreOverlap *cut_pores, bool porous, bool add_porosity, bool rebuilt_inventory,
                                 CellPores &openings)
{
    const int old = cell_overlap.donor;
    const auto &overlap = cell_overlap.intersection;
    const auto nodes = (*var.connectivity)[e];
    const bool cut = cut_pores && cut_pores->reconstructed;
    double host = 1., created = 1.;
    if (cut) {
        auto share = [&](PoreGroup group) {
            const double support = old_pore_support[old][group];
            return support > 0 ? cut_pores->volume[group]/(overlap.volume*support) : 0.;
        };
        host = share(host_pores);
        created = share(opening_pores);
    }
    const double opened = var.new_porosity_at_vertex ? old_created[old].pore : 0.;
    const double existing = host*(old_pore_fraction.empty() ? 0. : old_pore_fraction[old]-opened);
    // An interface cut has separate host and opening measures. Use
    // each group's mean on its region instead of smearing the donor's
    // water into neighbors with no pore space.
    double water = 0.;
    if (cut) {
        for (int j = 0; j < NODES_PER_ELEM; ++j) water += inventory[old][j]/NODES_PER_ELEM;
        water = host*std::max(0.,water-old_created[old].water);
    }
    if (rebuilt_inventory) overlap_pore_and_bulk_volume[e][0] += overlap.volume*existing;
    // Integrate a moving wet/dry front on the median dual, whose
    // corner volumes are the lumped weights in the mass equation.
    double corner[NODES_PER_ELEM][NODES_PER_ELEM];
    const bool partition = rebuilt_inventory && !cut && opened > 0.;
    if (partition)
        corner_overlaps(donors.coordinates.view_const(donors.connectivity[old]),var.coord->view_const(nodes),
                        corner, overlap.pad_faces);
    if (cut) openings.sharpen = false;
    double *target = nullptr, *magnitude = nullptr;
    if (fluid) {
        if (add_porosity) overlap_pore_and_bulk_volume[e][0] += overlap.volume*old_pore_fraction[old];
        auto &cell = budget[e];
        auto *donor = !old_porous.empty() && old_porous[old] ? &donors.donor_budget[old] : nullptr;
        if (donor) {
            auto &receiver = porous ? donor->porous : donor->dry;
            if (overlap.volume > receiver.volume) receiver = {e, overlap.volume};
        }
        const bool delegate = donor && !porous;
        target = delegate ? donor->content : cell.target;
        magnitude = delegate ? donor->magnitude : cell.magnitude;
    }
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            outside[e][i] -= overlap.product[i][j];
            if (fluid) {
                const double weight = overlap.product[i][j];
                for (int k = 0; k < 2; ++k) {
                    const double value = old_content[old][k*NODES_PER_ELEM+j];
                    target[k] += weight*value;
                    magnitude[k] += weight*std::fabs(value);
                }
            }
            if (rebuilt_inventory) {
                const double weight = overlap.product[i][j];
                const auto donor = inventory[old];
                double host_water = donor[water_mass_index*NODES_PER_ELEM+j];
                double heat = donor[sensible_heat_index*NODES_PER_ELEM+j];
                if (var.new_porosity_at_vertex) {
                    // Use the same projection for opening capacity,
                    // occupied volume and its water. Redistributing the
                    // water alone would compress it at a moving front.
                    const auto &a = old_created[old];
                    const double pore = cut ? created*opened : donors.new_porosity_at_vertex[old*NODES_PER_ELEM+j];
                    const double occupied = cut ? created*a.occupied : pore*donors.water_saturation[donors.connectivity[old][j]];
                    const double part = partition ? corner[i][j] : weight;
                    auto &share = occupied == pore ? openings.corners[i].full : openings.corners[i].vented;
                    share.volume += part*pore;
                    share.occupied += part*occupied;
                    share.water += part*(cut ? created*a.water : a.water_at[j]);
                    share.heat += part*(cut ? created*a.heat : a.heat_at[j]);
                    host_water = cut ? water : std::max(0.,host_water-a.water_at[j]);
                    heat -= a.heat_at[j];
                }
                auto overlap_inventory = cell_overlap_inventory[e];
                overlap_inventory[overlap_water_mass] += weight*host_water;
                overlap_inventory[overlap_solid_mass] += weight*donor[solid_mass_index*NODES_PER_ELEM+j];
                overlap_inventory[overlap_solid_heat_capacity] += weight*donor[solid_heat_capacity_index*NODES_PER_ELEM+j];
                overlap_inventory[overlap_sensible_heat] += weight*heat;
                auto node_target = projected[nodes[i]];
                node_target[buffer_mass_index] += weight*donor[buffer_mass_index*NODES_PER_ELEM+j];
                node_target[previous_temperature_index] += weight*donor[previous_temperature_index*NODES_PER_ELEM+j];
                node_target[buffer_heat_index] += weight*donor[buffer_heat_index*NODES_PER_ELEM+j];
            }
        }
}

void ContentRemap::project_open_pores(Variables &var, int e, double volume, uint constrained, CellPores &openings)
{
    auto *corners = openings.corners.data();
    bool sharpen = openings.sharpen;
    const auto nodes = (*var.connectivity)[e];
    const double lump = volume/NODES_PER_ELEM;
    // Leave reconstructed material cuts and imposed reservoir
    // exchanges on their geometric supports.
    if (sharpen && constrained)
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            if ((*var.bcflag)[nodes[i]] & constrained) sharpen = false;
    if (sharpen) separate_front(corners, var, e);
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = nodes[i];
        const auto &a = corners[i].vented, &b = corners[i].full;
        (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] = (a.volume+b.volume)/lump;
        mapped_capacity[n] += a.volume+b.volume;
        (*var.water_saturation_in_new_pores)[n] += a.occupied+b.occupied;
        projected[n][water_mass_index] += a.water+b.water;
        projected[n][sensible_heat_index] += a.heat+b.heat;
    }
}

static void check_uncovered_weights(const Variables &var, int e, double volume, int repeated, shapefn &outside)
{
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        if (outside[e][j] < -1e-9*volume) {
            std::fprintf(stderr,"Error: remap element %d, node %d has excess donor weight %.17g of volume %.17g.\n",
                         e,j,-outside[e][j],volume);
            const auto coordinate = var.coord->view_const((*var.connectivity)[e]);
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                for (int d = 0; d < NDIMS; ++d) std::fprintf(stderr," %.17g",coordinate[i][d]);
                std::fputc('\n',stderr);
            }
            die(EXIT_MESH_QUALITY,"Overlapping donor cells in fluid remapping.");
        }
        if (std::fabs(outside[e][j]) < 1e-12*volume || repeated >= 0) outside[e][j] = 0;
    }
}

static void report_overlap_cell(const char *kind, int id, ConstArrayIndirectAccessor x, double contribution)
{
    std::fprintf(stderr, "%s %d %.17g", kind, id, contribution);
    for (int j=0; j<NODES_PER_ELEM; ++j)
        for (int d=0; d<NDIMS; ++d) std::fprintf(stderr, " %.17g", x[j][d]);
    std::fputc('\n', stderr);
}

void ContentRemap::project_cell(const Param &param, Variables &var, DonorFields &donors, const CellTransfer &transfer_cells,
                                int e, const std::vector<CellOverlap> &overlaps, double covered_volume, std::vector<PoreOverlap> &pores)
{
    const bool hydraulic = fluid || nonlinear;
    const bool transfer_heat = !heat_density.empty();
    const bool transfer_plastic = var.plastic_pore_content != nullptr;
    const bool transfer_matrix_fluid = !old_dual_porosity_matrix_content.empty();
    const bool transfer_porosity = !donors.porosity.empty();
    pores.clear();
    const double volume = (*var.volume)[e];
    if ((transfer_porosity || transfer_cells || transfer_heat || transfer_plastic) &&
        overlap_exceeds_cell_volume(covered_volume, volume)) {
        report_overlap_cell("Target", e, var.coord->view_const((*var.connectivity)[e]), volume);
        for (const auto &row : overlaps)
            report_overlap_cell("Donor", row.donor, donors.coordinates.view_const(donors.connectivity[row.donor]),
                                row.intersection.volume);
        die_error(EXIT_MESH_QUALITY, transfer_porosity ? "Overlapping donor cells in porosity remapping."
                                                      : "Overlapping donor cells in field remapping.",
                  " Target ", e, ", donors ", overlaps.size(), ", relative excess ", (covered_volume-volume)/volume, ".");
    }
    const double uncovered = std::max(volume - covered_volume, 0.0);
    if (transfer_matrix_fluid) dual_porosity_overlap[e].uncovered_volume = uncovered;
    const auto porosity = project_porosity(param, var, donors, transfer_cells, e, overlaps, covered_volume, uncovered, pores);
    if (!hydraulic && !transfer_heat && !transfer_plastic) return;

    if (hydraulic)
        for (int j = 0; j < NODES_PER_ELEM; ++j) outside[e][j] = volume/NODES_PER_ELEM;
    const bool porous = fluid && (!donors.mixed || (var.material_fractions ?
        initial_porosity(param.ic, (*var.material_fractions)[e]) :
        initial_porosity(param.ic, (*var.elemmarkers)[e])) > 0);
    const bool transfer_element_strain = !old_volumetric_strain.empty() && porous;
    const double strain = transfer_element_strain ? trace((*var.strain)[e]) : 0;
    double strain_adjustment = 0;
    // A cell that one old cell covers takes that cell's dilatation alone.
    const int whole = covering_donor(overlaps, volume);
    double plastic_content = 0, pending_plastic_content = 0;
    const auto nodes = (*var.connectivity)[e];
    int match[NODES_PER_ELEM];
    const int repeated = hydraulic ? matching_cell_donor(overlaps,var.coord->view_const(nodes),
        donors.coordinates,donors.connectivity,nonlinear ? match : nullptr) : -1;
    if (fluid) budget[e].changed = repeated < 0;
    const bool linear_pores = fluid && var.pore_strain && repeated < 0;
    if (linear_pores) {
        // The material projection includes inlet pores. Without it, only
        // the uncovered part enters at the marker reference porosity.
        overlap_pore_and_bulk_volume[e][1] = volume;
        if (porosity) overlap_pore_and_bulk_volume[e][0] = volume * *porosity;
        else if (uncovered > 0.)
            overlap_pore_and_bulk_volume[e][0] = uncovered * initial_porosity(param.ic, (*var.elemmarkers)[e]);
    }
    const bool rebuilt_inventory = nonlinear && repeated < 0;
    if (rebuilt_inventory) overlap_pore_and_bulk_volume[e][1] = covered_volume;
    if (nonlinear && repeated >= 0) copy_cell_inventory(var, donors, e, repeated, match, volume);

    CellPores openings;
    const bool remap_openings = rebuilt_inventory && var.new_porosity_at_vertex;
    if (remap_openings) openings.corners = {};
    openings.sharpen = remap_openings;
    for (std::size_t o = 0; o < overlaps.size(); ++o) {
        const int old = overlaps[o].donor;
        const auto &overlap = overlaps[o].intersection;
        if (transfer_heat) mapped_heat[e] += overlap.volume*heat_density[old];
        if (transfer_matrix_fluid)
            dual_porosity_overlap[e].matrix_fluid_volume +=
                overlap.volume*old_dual_porosity_matrix_content[old];
        if (transfer_plastic) {
            plastic_content += overlap.volume * donors.plastic_content[old];
            pending_plastic_content += overlap.volume * donors.pending_plastic_content[old];
        }
        if (!hydraulic) continue;
        if (transfer_element_strain && (whole < 0 || old == whole))
            strain_adjustment += overlap.volume * (old_volumetric_strain[old] - strain);
        const auto *cut_pores = rebuilt_inventory && !pores.empty() ? &pores[o] : nullptr;
        project_donor(var, donors, e, overlaps[o], cut_pores, porous, linear_pores && !porosity,
                      rebuilt_inventory, openings);
    }
    if (remap_openings) project_open_pores(var, e, volume, donors.constrained, openings);
    if (transfer_plastic) {
        const double weight = covered_volume + uncovered;
        (*var.plastic_pore_content)[e] = plastic_content / weight;
        (*var.pending_plastic_pore_content)[e] = pending_plastic_content / weight;
    }
    if (!hydraulic) return;
    // New material outside the donor mesh contributes zero dilatation.
    if (whole < 0) strain_adjustment -= uncovered * strain;
    if (strain_adjustment != 0) {
        const double shift = strain_adjustment / (std::max(volume, covered_volume) * NDIMS);
        for (int d = 0; d < NDIMS; ++d) (*var.strain)[e][d] += shift;
    }
    check_uncovered_weights(var, e, volume, repeated, outside);
}

void ContentRemap::transfer_content_to_porous_cells(const DonorFields &donors)
{
    if (old_porous.empty()) return;
    std::vector<DonorFields::Receiver> porous_support(donors.coordinates.size());
    for (int e = 0; e < static_cast<int>(donors.donor_budget.size()); ++e) {
        const auto receiver = donors.donor_budget[e].porous;
        if (receiver.cell < 0) continue;
        const auto conn = donors.connectivity[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            if (receiver.volume > porous_support[conn[j]].volume)
                porous_support[conn[j]] = receiver;
    }
    for (int e = 0; e < static_cast<int>(donors.donor_budget.size()); ++e) {
        const auto &donor = donors.donor_budget[e];
        if (donor.dry.cell < 0) continue;
        auto receiver = donor.porous;
        if (receiver.cell < 0) {
            // A donor with no porous receiver can use the adjacent donor's
            // overlap through nodes of the hydraulic support.
            const auto conn = donors.connectivity[e];
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                if (porous_support[conn[j]].volume > receiver.volume)
                    receiver = porous_support[conn[j]];
        }
        auto &cell = budget[receiver.cell >= 0 ? receiver.cell : donor.dry.cell];
        for (int k = 0; k < 2; ++k) {
            cell.target[k] += donor.content[k];
            cell.magnitude[k] += donor.magnitude[k];
        }
    }
}

void ContentRemap::transfer(const Param &param, Variables &var, const array_t &old_coordinate,
                            const conn_t &old_connectivity, bool integrate_first_moments,
                            const CellTransfer &transfer_cells, const int_vec *nearest_old_cell)
{
    mark_carried(var, {FIELD(porosity), FIELD(plastic_pore_content),
                       FIELD(pending_plastic_pore_content)});
    DonorFields donors{old_coordinate, old_connectivity};
    if (!prepare_overlap_transfer(param, var, transfer_cells, donors)) return;
    std::vector<PoreOverlap> pores;

    if (fluid || nonlinear || var.porosity || var.pore_strain || var.structural_porosity ||
        var.new_porosity_at_vertex || var.plastic_pore_content || !heat_density.empty() ||
        !old_dual_porosity_matrix_content.empty())
        nearest_old_cell = nullptr;
    visit_cell_overlaps(old_coordinate, old_connectivity, *var.coord, *var.connectivity,
                        fluid || nonlinear, integrate_first_moments,
                        [&](int e, const std::vector<CellOverlap> &overlaps, double covered_volume) {
        project_cell(param, var, donors, transfer_cells, e, overlaps, covered_volume, pores);
    }, nearest_old_cell);
    transfer_content_to_porous_cells(donors);
    for (const auto &cell : budget) mapped += cell.target[0];
    old_content.resize(0,false);
    double_vec().swap(old_dual_porosity_matrix_content);
}

// A common receiving pressure can extend a saturated donor's head where the
// receiving pore laws are saturated at the donor pressure. Use this inlet state
// for the recovered stress reference and for the uncovered-volume inventory.
void ContentRemap::prepare_inlet(Variables &var, double_vec &inlet_pressure) const
{
    if (inlet_pressure.empty()) return;
    auto &pressure = *var.ppressure;
    for (int n = 0; n < var.nnode; ++n) {
        const double donor = inlet_pressure[n];
        if (!std::isfinite(donor)) continue;
        const int *support = var.support.patch(n);
        for (int k = 0; k < var.support.size(n) && pressure[n] > donor; ++k) {
            const int e = support[k];
            if (hydraulic_element(*var.mat, e) &&
                element_effective_saturation(*var.mat,e,donor) < 1)
                pressure[n] = donor;
        }
        inlet_pressure[n] = pressure[n];
    }
}

namespace {

constexpr double remap_roundoff = 128*std::numeric_limits<double>::epsilon();

struct PressurePatch {
    double difference[2] = {}, magnitude[2] = {}, capacity[2] = {}, fixed_capacity[2] = {};
    double reaction[2] = {};
};

struct PressureSupport {
    uchar_vec participating_cell, adjustable_node;
};

struct PressureRemapBalance {
    double imported = 0, frozen_dilatation = 0;
    double reaction = 0, shifted[2] = {}, physical_capacity = 0, max_residual[2] = {};
    int patches = 0;
};

void prescribe_remap_pressure(const Param &param, Variables &var, const PressureFaces &faces, const uint *porous_tags,
                              uchar_vec &free_node, double_vec &pressure_change)
{
    auto &pressure = *var.ppressure;
    auto &increment = *var.pending_pressure_drop;
    const bool lagged = !hydraulic_strain_form(param);
    pressure_change.assign(var.nnode, 0);
    const auto boundary_value = hydraulic_boundary_values(param, var, 0, 0);
    for (int n = 0; n < var.nnode; ++n) {
        if (var.mat->has_nonporous_material && (*var.nodal_pressure_storage)[n] == 0) continue;
        const int side = pressure_boundary(n, var, faces, porous_tags);
        free_node[n] = side < 0;
        const double before = pressure[n];
        if (prescribed_pressure(faces, side, boundary_value, (*var.coord)[n][NDIMS-1], pressure[n])) {
            if (!std::isfinite(pressure[n])) die(EXIT_RUNTIME_NAN,"Invalid remapped hydrostatic face pressure.");
            const double change = pressure[n] - before;
            // Enforce the current boundary value while preserving p + dp.
            if (lagged) {
                if (change != 0) increment[n] -= change;
            } else pressure_change[n] = change;
        }
    }
}

void measure_cell_deficits(const Param &param, const Variables &var, const double_vec &inlet_pressure,
                           const shapefn &outside, const uchar_vec &free_node, std::vector<ContentRemap::CellBudget> &budget,
                           PressureSupport &support, PressureRemapBalance &balance)
{
    const auto &pressure = *var.ppressure;
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    for (int e = 0; e < var.nelem; ++e) {
        auto &cell = budget[e];
        const double lump = (*var.volume)[e]/NODES_PER_ELEM;
        const auto coef = remap_coefficients(param,var,e);
        const auto conn = (*var.connectivity)[e];
        double current[2] = {};
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double value[2], dilatation;
            const int n = conn[j];
            const double pressure_content = remap_content(param,var,e,n,pressure[n],coef,feedback,value,&dilatation);
            cell.dilatation += lump*dilatation;
            double inlet_content = pressure_content;
            if (outside[e][j] != 0 && !inlet_pressure.empty() && std::isfinite(inlet_pressure[n]) &&
                inlet_pressure[n] != pressure[n]) {
                double inlet_value[2];
                inlet_content = remap_content(param,var,e,n,inlet_pressure[n],coef,feedback,inlet_value);
            }
            const double added = outside[e][j]*inlet_content;
            balance.imported += added;
            cell.target[0] += added;
            cell.target[1] += outside[e][j]*value[1];
            for (int k = 0; k < 2; ++k) {
                current[k] += lump*value[k];
                cell.magnitude[k] += lump*std::fabs(value[k]);
            }
        }
        balance.frozen_dilatation += cell.dilatation;
        bool mismatch = false;
        for (int k = 0; k < 2; ++k) {
            cell.difference[k] = cell.target[k] - current[k];
            mismatch = mismatch || std::fabs(cell.difference[k]) > 1e-12*cell.magnitude[k];
        }
        // A change in composition or fixed pressure can change a coincident cell's inventory.
        cell.changed = cell.changed || mismatch;
        support.participating_cell[e] = hydraulic_element(*var.mat,e) || mismatch;
        if (cell.changed && support.participating_cell[e])
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                support.adjustable_node[conn[j]] = free_node[conn[j]];
    }
}

// Reuse the traversal storage across patches without joining disconnected cells.
struct PatchSearch {
    uchar_vec visited_cell, visited_node;
    int_vec cells, nodes;
};

void collect_pressure_patch(const Param &param, const Variables &var, const PressureFaces &faces, const uint *porous_tags,
                            const std::vector<ContentRemap::CellBudget> &budget, const PressureSupport &support,
                            int seed, PatchSearch &search, PressurePatch &patch)
{
    auto &cells = search.cells;
    auto &nodes = search.nodes;
    cells.assign(1,seed);
    nodes.clear();
    search.visited_cell[seed] = 1;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const int e = cells[i];
        const auto &cell = budget[e];
        const auto coef = remap_coefficients(param,var,e);
        const double lump = (*var.volume)[e]/NODES_PER_ELEM;
        const auto conn = (*var.connectivity)[e];
        for (int k = 0; k < 2; ++k) {
            patch.difference[k] += cell.difference[k];
            patch.magnitude[k] += cell.magnitude[k];
        }
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = conn[j];
            if (!support.adjustable_node[n]) {
                if (pressure_boundary(n,var,faces,porous_tags) >= 0) {
                    patch.fixed_capacity[0] += lump*coef.storage;
                    patch.fixed_capacity[1] += lump*coef.fixed_stress_storage_coefficient;
                }
                continue;
            }
            patch.capacity[0] += lump*coef.storage;
            patch.capacity[1] += lump*coef.fixed_stress_storage_coefficient;
            if (search.visited_node[n]) continue;
            search.visited_node[n] = 1;
            nodes.push_back(n);
            // Include all storage affected by this node, even in a surviving cell.
            const int *neighbors = var.support.patch(n);
            for (int k = 0; k < var.support.size(n); ++k) {
                const int neighbor = neighbors[k];
                if (search.visited_cell[neighbor] || !support.participating_cell[neighbor]) continue;
                search.visited_cell[neighbor] = 1;
                cells.push_back(neighbor);
            }
        }
    }
}

void correct_patch_pressure(Variables &var, bool lagged, const uchar_vec &adjustable, const PatchSearch &search,
                            PressurePatch &patch, double_vec &pressure_change, PressureRemapBalance &balance)
{
    auto &pressure = *var.ppressure;
    auto &increment = *var.pending_pressure_drop;
    const bool partial = var.mat->has_partial_saturation;
    double correction[2] = {};
    for (int k = 0; k < 2; ++k) {
        const double tolerance = remap_roundoff*std::max(patch.magnitude[k],1e-30);
        if (std::fabs(patch.difference[k]) <= tolerance) continue;
        if (patch.capacity[k] <= 0) {
            if (patch.fixed_capacity[k] > 0) patch.reaction[k] = -patch.difference[k];
        } else if (k == 0 && partial)
            correction[k] = unsaturated_remap_offset(var,search.cells,adjustable,patch.difference[k],patch.capacity[k],tolerance);
        else correction[k] = patch.difference[k]/patch.capacity[k];
        if (!std::isfinite(correction[k])) die(EXIT_RUNTIME_NAN,"Invalid fluid remap correction.");
    }
    balance.reaction += patch.reaction[0];
    balance.physical_capacity += patch.capacity[0];
    for (int k = 0; k < 2; ++k) balance.shifted[k] += patch.capacity[k]*correction[k];
    for (int n : search.nodes) {
        const double before = pressure[n] + (lagged ? increment[n] : 0);
        if (correction[0] != 0) pressure[n] += correction[0];
        // The fixed-stress buffer is -L*pending_pressure_drop, separate from the mobile inventory.
        if (correction[1] != 0) increment[n] -= correction[1];
        pressure_change[n] = pressure[n] + (lagged ? increment[n] : 0) - before;
    }
}

void check_patch_residual(const Param &param, const Variables &var, const std::vector<ContentRemap::CellBudget> &budget,
                          int seed, const int_vec &cells, const PressurePatch &patch, PressureRemapBalance &balance)
{
    const auto &pressure = *var.ppressure;
    const bool partial = var.mat->has_partial_saturation;
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    double residual[2] = {patch.reaction[0], patch.reaction[1]};
    for (int e : cells) {
        const auto &cell = budget[e];
        const double lump = (*var.volume)[e]/NODES_PER_ELEM;
        const auto coef = remap_coefficients(param,var,e);
        if (partial) residual[0] -= cell.dilatation;
        for (int k = 0; k < 2; ++k) residual[k] += cell.target[k];
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double value[2];
            const int n = (*var.connectivity)[e][j];
            const double content = remap_content(param,var,e,n,pressure[n],coef,feedback,value);
            residual[0] -= lump*(partial ? content : value[0]);
            residual[1] -= lump*value[1];
        }
    }
    for (int k = 0; k < 2; ++k) {
        if (!std::isfinite(residual[k])) die(EXIT_RUNTIME_NAN,"Invalid fluid remap residual.");
        balance.max_residual[k] = std::max(balance.max_residual[k],std::fabs(residual[k]));
        if (std::fabs(residual[k]) > 1e-10*std::max(patch.magnitude[k],1e-30))
            std::fprintf(stderr,"Fluid remap patch at cell %d: %s residual %.17g m^%d.\n",
                         seed,k == 0 ? "mobile content" : "fixed-stress buffer",residual[k],NDIMS);
    }
}

void restore_pressure_patches(const Param &param, Variables &var, const PressureFaces &faces, const uint *porous_tags,
                              const std::vector<ContentRemap::CellBudget> &budget, const PressureSupport &support,
                              double_vec &pressure_change, PressureRemapBalance &balance)
{
    PatchSearch search{uchar_vec(var.nelem), uchar_vec(var.nnode), {}, {}};
    const bool lagged = !hydraulic_strain_form(param);
    for (int seed = 0; seed < var.nelem; ++seed) {
        if (!budget[seed].changed || !support.participating_cell[seed] || search.visited_cell[seed]) continue;
        PressurePatch patch;
        collect_pressure_patch(param, var, faces, porous_tags, budget, support, seed, search, patch);
        correct_patch_pressure(var, lagged, support.adjustable_node, search, patch, pressure_change, balance);
        check_patch_residual(param, var, budget, seed, search.cells, patch, balance);
        ++balance.patches;
    }
}

void report_pressure_remap(const PressureRemapBalance &balance, bool partial, double removed)
{
    // The reported pressure shift is the capacity-weighted mean over the patches.
    const double mean_pressure_correction = balance.physical_capacity > 0 ? balance.shifted[0]/balance.physical_capacity : 0;
    std::printf("    %s content remap: removed/added/Dirichlet [m^%d] = %.17g %.17g %.17g; "
                "dp [Pa] = %.17g; buffer correction [m^%d] = %.17g\n",
                partial ? "Unsaturated" : "Biot",NDIMS,removed,balance.imported,balance.reaction,
                mean_pressure_correction,NDIMS,balance.shifted[1]);
    std::printf("    Fluid remap patches: %d; maximum mobile/buffer residual [m^%d] = %.17g %.17g\n",
                balance.patches,NDIMS,balance.max_residual[0],balance.max_residual[1]);
    if (partial)
        std::printf("    Unsaturated remap frozen dilatation [m^%d] = %.17g\n",NDIMS,balance.frozen_dilatation);
}

void restore_dual_porosity_matrix_pressure(Variables &var, const std::vector<ContentRemap::DualPorosityOverlap> &dual_porosity_overlap,
                                           double total_matrix_fluid_volume)
{
    double mapped_matrix_fluid_volume = 0, added = 0, unresolved = 0, max_unresolved = 0;
    for (int e = 0; e < var.nelem; ++e) {
        const auto &overlap = dual_porosity_overlap[e];
        double &p = (*var.matrix_pressure)[e];
        const double capacity = var.mat->matrix_capacity(e);
        const double inlet = overlap.uncovered_volume*capacity*p;
        const double target = overlap.matrix_fluid_volume+inlet;
        mapped_matrix_fluid_volume += overlap.matrix_fluid_volume;
        added += inlet;
        // The immobile reservoir is a cell average, with V*C*p in m^NDIMS.
        // A cell without receiving storage leaves its inventory unresolved.
        if (capacity == 0) {
            unresolved += target;
            max_unresolved = std::max(max_unresolved,std::fabs(target));
            continue;
        }
        const double storage = (*var.volume)[e]*capacity;
        const double current = storage*p;
        const double tolerance = remap_roundoff*(std::fabs(overlap.matrix_fluid_volume)+std::fabs(inlet)+std::fabs(current));
        if (std::fabs(target-current) > tolerance) p = target/storage;
        if (!std::isfinite(p)) die(EXIT_RUNTIME_NAN,"Invalid remapped matrix pressure.");
    }
    std::printf("    Matrix content remap: removed/added [m^%d] = %.17g %.17g\n",
                NDIMS,total_matrix_fluid_volume-mapped_matrix_fluid_volume,added);
    if (max_unresolved > 0)
        std::fprintf(stderr,"Matrix content remap: unresolved/max cell [m^%d] = %.17g %.17g\n",
                     NDIMS,unresolved,max_unresolved);
}

} // namespace

void ContentRemap::restore(const Param &param, Variables &var, double_vec &pressure_change, const double_vec &inlet_pressure)
{
    mark_carried(var, {FIELD(ppressure), FIELD(pending_pressure_drop), FIELD(matrix_pressure),
                       FIELD(pending_shear_heat)});
    #pragma acc wait
    if (!heat_density.empty()) {
        *var.pending_shear_heat = mapped_heat;
        double mapped_pending_heat = 0;
        for (double energy : mapped_heat) mapped_pending_heat += energy;
        std::printf("    Pending heat remap: retained/removed [J] = %.17g %.17g\n",mapped_pending_heat,heat_total-mapped_pending_heat);
    }
    if (!fluid && !nonlinear) return;
    if (nonlinear) { restore_inventory(param,var,inlet_pressure); return; }
    clear_inactive_pressure_nodes(var);
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    PressureRemapBalance balance;
    uchar_vec free_node(var.nnode);
    PressureSupport support{uchar_vec(var.nelem), uchar_vec(var.nnode)};
    prescribe_remap_pressure(param, var, faces, porous_tags, free_node, pressure_change);
    measure_cell_deficits(param, var, inlet_pressure, outside, free_node, budget, support, balance);
    outside.resize(0,false);
    restore_pressure_patches(param, var, faces, porous_tags, budget, support, pressure_change, balance);

    const bool viscous = param.mat.rheol_type == MatProps::rh_viscous;
    const bool lagged = !hydraulic_strain_form(param);
    for (int e = 0; e < var.nelem; ++e)
        restore_remapped_stress(var,e,viscous,lagged,budget[e].changed,pressure_change);
    report_pressure_remap(balance, var.mat->has_partial_saturation, total-mapped);
    if (!dual_porosity_overlap.empty())
        restore_dual_porosity_matrix_pressure(var, dual_porosity_overlap, total_matrix_fluid_volume);
}

void ContentRemap::restore_pore_volume(const Variables &var) const
{
    mark_carried(var, {FIELD(pore_strain), FIELD(structural_porosity), FIELD(new_porosity_at_vertex),
                       FIELD(water_saturation_in_new_pores)});
    if (var.new_porosity_at_vertex)
        for (int n = 0; n < var.nnode; ++n)
            (*var.water_saturation_in_new_pores)[n] = mapped_capacity[n] > 0 ? std::clamp((*var.water_saturation_in_new_pores)[n]/mapped_capacity[n],0.,1.) : 0.;
    // Recover the pore fraction that anchors the fluid equation of state.
    // Material properties are available here, after material fractions have been remapped.
    CompensatedSum pore_volume_residual;
    int limited_cells = 0;
    for (int e = 0; e < var.nelem; ++e) {
        const double covered = overlap_pore_and_bulk_volume[e][1];
        if (covered == 0.) continue;
        const double exterior = var.mat->existing_porosity(e);
        const double uncovered = std::max((*var.volume)[e]-covered,0.);
        const double phi = (overlap_pore_and_bulk_volume[e][0]+uncovered*exterior)/(covered+uncovered);
        const double residual = restore_host_porosity(var,e,phi);
        if (residual > 0.) {
            pore_volume_residual.add((covered+uncovered)*residual);
            ++limited_cells;
        }
    }
    if (limited_cells != 0)
        std::printf("    Pore volume remap: %d cells outside the receiving Biot range; "
                    "absolute residual [m^%d] = %.17g\n",limited_cells,NDIMS,pore_volume_residual.sum);
}

// The nodal inversions hold the element means fixed. Move the strain
// anchor by the mean equivalent pressure and temperature changes so the
// same corner states are recovered with the new means.
static void update_pore_strain_after_recovery(const Variables &var, const double_vec &pressure,
                                              const double_vec *temperature_change)
{
    for (int e = 0; e < var.nelem; ++e) {
        double dp = 0, dt = 0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = (*var.connectivity)[e][j];
            dp += (storage_pressure(*var.mat,e,pressure[n])-
                   storage_pressure(*var.mat,e,(*var.ppressure)[n]))/NODES_PER_ELEM;
            if (temperature_change) dt += (*temperature_change)[n]/NODES_PER_ELEM;
        }
        (*var.pore_strain)[e] += var.mat->beta_mineral(e)*dp-var.mat->alpha_solid(e)*dt;
    }
}

static inline void restore_pressure_reference(const Variables &var, int n, double pressure)
{
    // The last mechanical pressure is p + pending pressure drop.
    const double change = pressure-(*var.ppressure)[n];
    if (change != 0) (*var.pending_pressure_drop)[n] -= change;
    (*var.ppressure)[n] = pressure;
}

static bool has_open_pore_at_node(const Variables &var, int n)
{
    if (!var.new_porosity_at_vertex) return false;
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = var.support.patch(n)[k];
        const int j = var.support.local(n)[k];
        if ((*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+j] > 0) return true;
    }
    return false;
}

static int recover_checkpoint_pressure(const CurrentReference &reference, const double_vec &saved,
                                       double_vec &pressure, double &max_change)
{
    // A change of storage law is instantaneous. Preserve each node's
    // physical water, temperature and split buffer, including on faces
    // where the next transport step will account for a reservoir reaction.
    const Variables &var = reference.var;
    const double roundoff = 512*std::numeric_limits<double>::epsilon();
    int recovered = 0;
    for (int n = 0; n < var.nnode; ++n) {
        const double p = (*var.ppressure)[n], t = (*var.temperature)[n];
        if (!(saved[n] >= 0 && std::isfinite(saved[n]) && std::isfinite(p) && t > 0 && std::isfinite(t)))
            die_error(EXIT_IO_RESTART,"Invalid saved water state at node ",n,".");
        const double mass = nodal_fluid_mass(reference,n);
        if (std::fabs(saved[n]-mass) <= roundoff*std::max(saved[n],mass)) continue;
        if (var.support.size(n) == 0)
            die_error(EXIT_IO_RESTART,"No storage for saved water at node ",n,".");

        if (pressure.empty()) pressure = *var.ppressure;
        double fill = 1.;
        pressure[n] = invert_patch_fluid_mass(var,reference,n,0.,saved[n],p,t,p,saved[n],0.,nullptr,fill);
        if (!std::isfinite(pressure[n]))
            die_error(EXIT_IO_RESTART,"Cannot recover the saved water mass at node ",n,".");
        if (has_open_pore_at_node(var,n)) (*var.water_saturation_in_new_pores)[n] = fill;
        max_change = std::max(max_change,std::fabs(pressure[n]-p));
        ++recovered;
    }
    return recovered;
}

void restore_checkpoint_water_mass(const Param &param, Variables &var, const double_vec &saved)
{
    const CurrentReference reference{param,var};
    double_vec pressure;
    double max_change = 0;
    const int recovered = recover_checkpoint_pressure(reference, saved, pressure, max_change);
    if (!recovered) return;

    if (max_change > 0.) {
        update_pore_strain_after_recovery(var, pressure, nullptr);
        // A consumed increment is already present in the saved stress.
        if (var.fluid_pressure_consumed) {
            std::fill(var.pending_pressure_drop->begin(),var.pending_pressure_drop->end(),0.);
            var.fluid_pressure_consumed = false;
        }
        for (int n = 0; n < var.nnode; ++n)
            restore_pressure_reference(var, n, pressure[n]);
    }
    for (int n = 0; n < var.nnode; ++n) {
        const double mass = nodal_fluid_mass(reference,n);
        if (std::fabs(saved[n]-mass) > 1e-10*std::max(saved[n],mass))
            die_error(EXIT_IO_RESTART,"Restored water mass disagrees with the checkpoint at node ",n,".");
    }
    std::printf("    Restored water mass at %d nodes, maximum pressure change [Pa] = %.17g\n",
                recovered,max_change);
}

struct ContentRemap::InventoryBalance {
    CompensatedSum imported[inventory_channels], mapped_inventory[inventory_channels];
    CompensatedSum boundary, carried, reaction, numerical_reset, buffer_heat_reset;
    CompensatedSum remaining_mass, remaining_heat;
    double max_pressure_correction = 0., max_temperature_correction = 0.;
    int recovered_nodes = 0;
};

struct ContentRemap::RecoveredFields {
    double_vec pressure, temperature_correction;
    uint_vec pressure_is_unknown, temperature_is_unknown;
};

void ContentRemap::project_cell_inventory(const Param &param, const Variables &var, const double_vec &inlet_pressure,
                                          NodalInventory &target, InventoryBalance &balance) const
{
    // Heat follows the transferred capacity in a separate pass.
    static constexpr std::array<int,overlap_sensible_heat> mass_and_capacity_indices = {
        water_mass_index, solid_mass_index, solid_heat_capacity_index
    };
    const double cf = var.mat->cp_fluid();
    for (int e = 0; e < var.nelem; ++e) {
        const auto overlap_inventory = cell_overlap_inventory[e];
        // An overlap of porous solid has positive solid mass.
        const bool distribute = overlap_inventory[overlap_solid_mass] > 0.;
        std::array<double,mass_and_capacity_indices.size()> shares[NODES_PER_ELEM]{}, totals{};
        std::array<double,NODES_PER_ELEM> covered{};
        double covered_volume = 0.;
        double p, t; fluid_means(var,e,p,t);
        const double ratio = effective_fluid_volume(param,var,e)/(*var.volume)[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double inlet = outside[e][j];
            if (!distribute && inlet == 0.) continue;
            const int n = (*var.connectivity)[e][j];
            const double pressure = !inlet_pressure.empty() && std::isfinite(inlet_pressure[n])
                                      ? inlet_pressure[n] : (*var.ppressure)[n];
            const auto state = remap_fluid_state(var,e,n,pressure,p,t);
            const double fluid = ratio*state.density*state.water_fraction;
            const double solid = ratio*(1-state.porosity)*var.mat->rho(e);
            const double capacity = solid*var.mat->cp(e);
            // Only host water is redistributed here. New material entering
            // from outside the old mesh has no prior opening history.
            const double host = fluid-ratio*state.density*state.opened_water;
            const double values[inventory_channels] = {host,0,solid,capacity,
                (capacity+cf*host)*(*var.temperature)[n],(*var.temperature)[n],0.};
            for (int k = 0; k < inventory_channels; ++k) {
                const double value = inlet*values[k];
                target[n][k] += value;
                balance.imported[k].add(value);
            }
            if (!distribute) continue;
            covered[j] = std::max((*var.volume)[e]/NODES_PER_ELEM-inlet,0.);
            covered_volume += covered[j];
            for (std::size_t k = 0; k < mass_and_capacity_indices.size(); ++k) {
                shares[j][k] = covered[j]*values[mass_and_capacity_indices[k]];
                totals[k] += shares[j][k];
            }
        }
        if (!distribute) continue;
        if (!(covered_volume > 0.))
            die(EXIT_INTERNAL_ASSERT,"Retained fluid inventory requires cell overlap.");
        // Normalize the receiving cell's inventory profile over its covered volume.
        // This preserves the overlap total without imposing a donor profile on its nodes.
        std::array<double,NODES_PER_ELEM> heat{};
        for (std::size_t k = 0; k < mass_and_capacity_indices.size(); ++k) {
            const int channel = mass_and_capacity_indices[k];
            balance.mapped_inventory[channel].add(overlap_inventory[k]);
            if (overlap_inventory[k] == 0.) continue;
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const double share = totals[k] > 0. ? shares[j][k]/totals[k] : covered[j]/covered_volume;
                const double amount = overlap_inventory[k]*share;
                target[(*var.connectivity)[e][j]][channel] += amount;
                if (channel == water_mass_index) heat[j] += cf*amount;
                if (channel == solid_heat_capacity_index) heat[j] += amount;
            }
        }
        // Weight heat by the transferred capacity so a uniform temperature
        // remains uniform even when donor and receiving capacities differ.
        double trial_energy = 0.;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            heat[j] *= (*var.temperature)[(*var.connectivity)[e][j]];
            trial_energy += heat[j];
        }
        balance.mapped_inventory[sensible_heat_index].add(overlap_inventory[overlap_sensible_heat]);
        if (overlap_inventory[overlap_sensible_heat] > 0. && trial_energy > 0.)
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                target[(*var.connectivity)[e][j]][sensible_heat_index] += overlap_inventory[overlap_sensible_heat]*(heat[j]/trial_energy);
    }
}

void ContentRemap::apply_inventory_boundaries(const Param &param, Variables &var, const NodalInventory &target,
                                              const double_vec &volume, RecoveredFields &recovered, InventoryBalance &balance) const
{
    const bool thermal = has_temperature_transport(param);
    // Keep the interpolated pressure as the constitutive reference while
    // reconstructing the inventory against the actual face pressure.
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    const auto boundary_value = hydraulic_boundary_values(param, var, 0, 0);
    for (int n = 0; n < var.nnode; ++n) {
        const int side = pressure_boundary(n, var, faces, porous_tags);
        recovered.pressure_is_unknown[n] = side < 0;
        prescribed_pressure(faces, side, boundary_value, (*var.coord)[n][NDIMS-1], recovered.pressure[n]);
        if (!std::isfinite(recovered.pressure[n])) die(EXIT_RUNTIME_NAN,"Invalid remapped hydrostatic face pressure.");
        double fixed;
        recovered.temperature_is_unknown[n] = thermal && !prescribed_temperature(param,var,n,fixed);
        if (!(target[n][water_mass_index] >= 0 && target[n][solid_mass_index] > 0 && target[n][solid_heat_capacity_index] >= 0 &&
              target[n][sensible_heat_index] > 0 && volume[n] > 0))
            die(EXIT_RUNTIME_NAN,"Fluid remap has nonpositive physical inventory.");
        (*var.solid_mass)[n] = target[n][solid_mass_index];
        (*var.solid_capacity)[n] = target[n][solid_heat_capacity_index];
        for (int k = 0; k < inventory_channels; ++k) balance.mapped_inventory[k].add(projected[n][k]);
    }
}

void ContentRemap::recover_pressure_and_temperature(const Param &param, Variables &var, const NodalInventory &target,
                                                    RecoveredFields &recovered, InventoryBalance &balance) const
{
    const double cf = var.mat->cp_fluid();
    const double roundoff = 512*std::numeric_limits<double>::epsilon();
    // Each projected inventory already contains the contributions from the
    // full nodal support. Closing it independently prevents a common patch
    // offset from transferring heat or water between distant rebuilt cells.
    const CurrentReference reference{param,var};
    for (int n = 0; n < var.nnode; ++n) {
        const double target_mass = target[n][water_mass_index];
        const double initial_temperature = (*var.temperature)[n];
        double temperature = initial_temperature;
        if (recovered.temperature_is_unknown[n]) {
            // Boundary exchange and buffer resets carry heat at the recovered
            // temperature, leaving the projected capacity in this equation.
            const double capacity = target[n][solid_heat_capacity_index]+cf*(target_mass+target[n][buffer_mass_index]);
            const double heat = target[n][sensible_heat_index]+target[n][buffer_heat_index];
            if (!(capacity > 0. && heat > 0.))
                die(EXIT_RUNTIME_NAN,"Fluid remap has nonpositive augmented heat inventory.");
            const double energy = capacity*temperature;
            if (std::fabs(energy-heat) > roundoff*std::max(energy,heat))
                temperature = heat/capacity;
        }
        double mp, mt;
        const double pressure = recovered.pressure[n];
        const bool opened = !mapped_capacity.empty() && mapped_capacity[n] > 0;
        if (opened && !recovered.pressure_is_unknown[n] && (*var.water_saturation_in_new_pores)[n] < 1)
            (*var.water_saturation_in_new_pores)[n] = pressure >= 0 ? 1. : 0.;
        const double mass = current_fluid_content(param,var,n,pressure,temperature,mp,mt);
        const bool valid_mass = std::isfinite(mass);
        if (recovered.pressure_is_unknown[n] &&
            (!valid_mass || std::fabs(mass-target_mass) > roundoff*std::max(mass,target_mass) ||
             (opened && (*var.water_saturation_in_new_pores)[n] < 1 && pressure != 0))) {
            double fill = 1.;
            recovered.pressure[n] = invert_patch_fluid_mass(var,reference,n,0.,target_mass,pressure,
                                                            temperature,pressure,valid_mass ? mass : target_mass,
                                                            0.,nullptr,fill);
            if (opened) (*var.water_saturation_in_new_pores)[n] = fill;
        }
        if (!(temperature > 0.) || !std::isfinite(temperature) || (!recovered.pressure_is_unknown[n] && !valid_mass) ||
            !std::isfinite(recovered.pressure[n]))
            die(EXIT_RUNTIME_NAN,"Fluid remap cannot reconstruct positive mass and sensible energy.");
        recovered.temperature_correction[n] = temperature-initial_temperature;
        const double dp = recovered.pressure[n]-(*var.ppressure)[n];
        balance.recovered_nodes += dp != 0. || recovered.temperature_correction[n] != 0.;
        balance.max_pressure_correction = std::max(balance.max_pressure_correction,std::fabs(dp));
        balance.max_temperature_correction = std::max(balance.max_temperature_correction,std::fabs(recovered.temperature_correction[n]));
    }
}

double ContentRemap::check_remap_conservation(const Param &param, const Variables &var, const NodalInventory &target,
                                              const RecoveredFields &recovered, InventoryBalance &balance)
{
    const double cf = var.mat->cp_fluid();
    const bool thermal = has_temperature_transport(param);
    const double roundoff = 512*std::numeric_limits<double>::epsilon();
    for (int n = 0; n < var.nnode; ++n) {
        double mp, mt;
        const double t = (*var.temperature)[n]+recovered.temperature_correction[n];
        const double mass = current_fluid_content(param,var,n,recovered.pressure[n],t,mp,mt);
        const double water_reaction = recovered.pressure_is_unknown[n] ? 0 : mass-target[n][water_mass_index];
        const double heat_reaction = cf*t*water_reaction;
        const double split = recovered.pressure_is_unknown[n] ? target[n][buffer_mass_index] : 0.;
        const double energy = (target[n][solid_heat_capacity_index]+cf*(mass+(thermal ? split : 0.)))*t;
        const double heat_reset = thermal ? cf*t*(split-target[n][buffer_mass_index]) : 0.;
        balance.boundary.add(water_reaction); balance.carried.add(heat_reaction);
        balance.buffer_heat_reset.add(heat_reset);
        if (!recovered.temperature_is_unknown[n])
            balance.reaction.add(energy-target[n][sensible_heat_index]-target[n][buffer_heat_index]-heat_reaction-heat_reset);
        if (!recovered.pressure_is_unknown[n]) balance.numerical_reset.add(-target[n][buffer_mass_index]);
        balance.remaining_mass.add(mass); balance.remaining_heat.add(energy);
    }
    const double mass_scale = balance.mapped_inventory[water_mass_index].sum + balance.imported[water_mass_index].sum;
    const double sensible_heat = balance.mapped_inventory[sensible_heat_index].sum + balance.imported[sensible_heat_index].sum;
    const double heat_scale = sensible_heat + balance.mapped_inventory[buffer_heat_index].sum;
    const double mass_tolerance = roundoff*mass_scale;
    const double heat_tolerance = roundoff*(sensible_heat+std::fabs(balance.mapped_inventory[buffer_heat_index].sum));
    if (std::fabs(balance.remaining_mass.sum-mass_scale-balance.boundary.sum) > 2*mass_tolerance ||
        std::fabs(balance.remaining_heat.sum-heat_scale-balance.carried.sum-balance.reaction.sum-balance.buffer_heat_reset.sum) > 2*heat_tolerance)
        die(EXIT_INTERNAL_ASSERT,"Fluid remap fails its physical inventory constraints.");
    return mass_tolerance;
}

void ContentRemap::commit_inventory(const Param &param, Variables &var, const NodalInventory &target,
                                    const double_vec &volume, const RecoveredFields &recovered,
                                    double remaining_mass, double mass_tolerance)
{
    update_pore_strain_after_recovery(var, recovered.pressure, &recovered.temperature_correction);
    for (int n = 0; n < var.nnode; ++n) {
        restore_pressure_reference(var, n, recovered.pressure[n]);
        if (recovered.temperature_correction[n] != 0) (*var.temperature)[n] += recovered.temperature_correction[n];
        (*var.pending_temperature)[n] = (*var.temperature)[n]-target[n][previous_temperature_index]/volume[n];
        (*var.fixed_stress_buffer)[n] = recovered.pressure_is_unknown[n] ? target[n][buffer_mass_index] : 0;
    }
    CompensatedSum actual;
    for (int n = 0; n < var.nnode; ++n) actual.add(nodal_fluid_mass(param,var,n));
    if (std::fabs(actual.sum-remaining_mass) > 2*mass_tolerance)
        die(EXIT_INTERNAL_ASSERT,"Fluid remap reconstruction changes its anchored mass.");
}

void ContentRemap::report_remap_balance(const InventoryBalance &balance) const
{
    const auto removed = [&](NodeInventory channel) {
        return inventory_total[channel]-balance.mapped_inventory[channel].sum;
    };
    std::printf("    Fluid mass remap: removed/added/boundary [kg] = %.17g %.17g %.17g; numerical reset [kg] = %.17g\n",
                removed(water_mass_index),balance.imported[water_mass_index].sum,balance.boundary.sum,balance.numerical_reset.sum);
    std::printf("    Sensible heat remap: removed/added/carried/reaction [J] = %.17g %.17g %.17g %.17g;\n",
                removed(sensible_heat_index),balance.imported[sensible_heat_index].sum,balance.carried.sum,balance.reaction.sum);
    std::printf("    Finite-density remap nodes: %d; maximum |dp| [Pa] / |dT| [K] = %.17g %.17g\n",
                balance.recovered_nodes,balance.max_pressure_correction,balance.max_temperature_correction);
    std::printf("    Solid remap: removed/added mass [kg] = %.17g %.17g; capacity [J/K] = %.17g %.17g\n",
                removed(solid_mass_index),balance.imported[solid_mass_index].sum,
                removed(solid_heat_capacity_index),balance.imported[solid_heat_capacity_index].sum);
    std::printf("    Numerical buffer remap: removed/added/reset [kg] = %.17g %.17g %.17g\n",
                removed(buffer_mass_index),balance.imported[buffer_mass_index].sum,balance.numerical_reset.sum);
    std::printf("    Numerical buffer heat remap: removed/reset [J] = %.17g %.17g\n",
                removed(buffer_heat_index),balance.buffer_heat_reset.sum);
}

void ContentRemap::restore_inventory(const Param &param, Variables &var, const double_vec &inlet_pressure) const
{
    mark_carried(var, {FIELD(temperature), FIELD(solid_mass), FIELD(solid_capacity),
                       FIELD(fixed_stress_buffer), FIELD(pending_temperature)});
    // Close each node independently. Keep its interpolated pressure until the balances pass.
    NodalInventory target(projected);
    const auto volume = lumped_volume(var);
    RecoveredFields recovered{*var.ppressure, double_vec(var.nnode,0.), uint_vec(var.nnode), uint_vec(var.nnode)};
    InventoryBalance balance;
    project_cell_inventory(param, var, inlet_pressure, target, balance);
    apply_inventory_boundaries(param, var, target, volume, recovered, balance);
    recover_pressure_and_temperature(param, var, target, recovered, balance);
    const double mass_tolerance = check_remap_conservation(param, var, target, recovered, balance);
    commit_inventory(param, var, target, volume, recovered, balance.remaining_mass.sum, mass_tolerance);
    report_remap_balance(balance);
}
