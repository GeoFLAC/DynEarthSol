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
        value -= std::log1p(-boundary.beta*increment*std::exp(boundary.beta*value))/boundary.beta;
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
                           const double g[NDIMS][NODES_PER_ELEM], double mobility, double density, double *q)
{
    for (int d = 0; d < NDIMS; ++d) q[d] = 0;
    ConstConnAccessor conn = (*var.connectivity)[e];
    double drive[NDIMS];
    if (param.control.fluid_mass_option == 1) {
        for (int d = 0; d < NDIMS; ++d) {
            drive[d] = d == NDIMS-1 ? density*param.control.gravity : 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) drive[d] += g[d][j]*(*var.ppressure)[conn[j]];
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
            std::cerr << "Error: the screen of well " << w << " is not entirely inside porous elements of the mesh.\n";
            die(EXIT_CONFIG_VALUE);
        }
        if (!(covered > 0)) {
            std::cerr << "Error: the screen of well " << w << " has no length inside the remeshed domain.\n";
            die(EXIT_RUNTIME_LOOKUP);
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
        ts[k] = finite_density ? std::exp(-alpha_f*excess) : excess;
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
                p = -std::log1p(compressive_head)/beta_f;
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
        const double change = (*var.recoverable_dilation)[e]*(-std::expm1(-var.dt*rate));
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
    return -std::log1p(-volume/gap);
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
    #pragma omp parallel for default(none)                           \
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
        firstprivate(dt, fixed_stress_strain, mean_stress, mpi_ee, prepared, has_partial_saturation, weighted_storage, bishop_term, feedback, kr_table, se_table, nmat) reduction(+:source, exchanged)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(prepared, kr_table, se_table) firstprivate(dt, fixed_stress_strain, mean_stress, mpi_ee, has_partial_saturation, weighted_storage, bishop_term, feedback, nmat) reduction(+:source, exchanged) async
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

static void advance_pressure_nodes(const Param &param, const Variables &var, double_vec &ppressure,
                                   double_vec &pending_pressure_drop, double_vec &tdot, elem_cache &tmp_result,
                                   double dt, double well_ratio, const HydraulicBoundaryValues &boundary_value,
                                   PressureFaces faces, const uint *porous_tags,
                                   double &stored_volume, double &well_volume, double &boundary_volume)
{
    // Preserve the element exchange and the imposed boundary flux in the nodal sums.
    double stored = stored_volume, wells = well_volume, boundary = boundary_volume;
    const int mpi_ne = mpi_node_end(var);
    const bool has_partial_saturation = var.mat->active_retention;
    const bool has_wells = param.bc.num_wells > 0;
    const bool has_points = param.fluid_point_sources.enabled;
    int invalid = 0, bad_source_storage = 0;

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, tdot, ppressure, pending_pressure_drop, tmp_result) \
        firstprivate(has_wells, has_points, well_ratio, boundary_value, dt, has_partial_saturation, mpi_ne, porous_tags, faces) \
        reduction(+:stored, wells, boundary) reduction(|:invalid, bad_source_storage)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector copyin(boundary_value) \
        reduction(+:stored, wells, boundary) reduction(|:invalid, bad_source_storage) \
        firstprivate(has_points, mpi_ne, faces) deviceptr(porous_tags)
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

        const double p0 = ppressure[n], mass = (*var.nodal_pressure_storage)[n];
        bad_source_storage |= (point_rate != 0 || well_rate != 0) && !(mass > 0 && std::isfinite(mass));
        if (mass == 0) {
            ppressure[n] = pending_pressure_drop[n] = 0;
            continue;
        }
        const int side = pressure_boundary(n, var, faces, porous_tags);
        double increment = 0, pressure = p0;
        if (side < 0 && mass > 0) {
            increment = tdot[n] * dt / mass;
            pressure -= increment;
        } else if (prescribed_pressure(faces, side, boundary_value, (*var.coord)[n][NDIMS-1], pressure)) {
            invalid |= !std::isfinite(pressure);
            increment = p0 - pressure;
        }
        double change = -mass * increment;

        if (has_partial_saturation) {
            // Below the patch's saturation threshold the content, not the
            // pressure, is advanced; saturated nodes keep the line above.
            const PorePatch pore = {*var.mat, tmp_result,
                                    var.support.patch(n), var.support.size(n)};
            const double p_sat = patch_p_sat(pore);
            if (std::min(p0, pressure) < p_sat) {
                if (side < 0 && mass > 0) {
                    pressure = advance_content(pore, mass, p0, -(tdot[n] * dt), invalid, p_sat);
                    increment = p0 - pressure;
                }
                change = content_change(pore, mass, p0, pressure);
            }
            invalid |= !(std::isfinite(pressure) && std::isfinite(change));
        }
        ppressure[n] = pressure;
        pending_pressure_drop[n] += increment;
        stored += change;
        if (has_wells) wells -= well_rate * dt;
        if (has_points) wells -= point_rate*dt;
        if (side >= 0) boundary += change + tdot[n]*dt;

    }

    #pragma acc wait
    stored_volume = stored;
    well_volume = wells;
    boundary_volume = boundary;
    if (bad_source_storage)
        die(EXIT_RUNTIME_LOOKUP, "A fluid source reaches a node with invalid hydraulic storage.");
    if ((has_partial_saturation || boundary_value.hydrostatic) && mpi_any(var, invalid))
        die_together(EXIT_RUNTIME_NAN, "Invalid hydraulic content update or hydrostatic face pressure.");
}

static void pressure_step(const Param &param, const Variables &var, double_vec &ppressure,
                          double_vec &pending_pressure_drop, double_vec &tdot, elem_cache &tmp_result,
                          const tensor_t &stress, const double_vec &old_mean_stress,
                          double dt, double start, double stop, PressureFaces faces,
                          const PressureElement *prepared, const uint *porous_tags,
                          const std::vector<FluxFacet> &facets, double *law_table)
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

    auto sources = assemble_pressure_sources(param, var, ppressure, tmp_result, stress, old_mean_stress,
                                             dt, start, stop, prepared, kr_table, se_table);
    const double prescribed_flux = add_prescribed_flux(param, var, tmp_result, sources.boundary, dt, prepared, facets);
    double stored = sources.matrix_exchange, wells = 0, boundary = -prescribed_flux;
    advance_pressure_nodes(param, var, ppressure, pending_pressure_drop, tdot, tmp_result, dt, sources.well_ratio,
                           sources.boundary, faces, porous_tags, stored, wells, boundary);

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
    std::unique_ptr<PressureElement[]> coefficients;
    std::vector<FluxFacet> flux;
    // Per-node table of pressure_step(): kr, then Se with pressure feedback.
    std::unique_ptr<double[]> law_table;
    if (var.mat->active_retention)
        law_table.reset(new double[std::size_t(var.nnode) * var.mat->nmat *
                                   (param.control.has_poroelastic_pressure_feedback ? 2 : 1)]);
    if (steps > 1) {
        const int nelem = mpi_element_end(var);
        coefficients.reset(new PressureElement[nelem]);
        PressureElement *prepared = coefficients.get();
        const bool mean_stress = hydraulic_mean_stress_source(param);
        const bool fixed_stress_strain = fixed_stress_strain_source(param);
#ifndef ACC
        #pragma omp parallel for default(none) shared(param,var,stress,old_stress,work) \
            firstprivate(prepared,nelem,mean_stress,fixed_stress_strain)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(prepared) \
            firstprivate(nelem,mean_stress,fixed_stress_strain) async
        for (int e = 0; e < nelem; ++e)
            if (hydraulic_element(*var.mat, e))
                pressure_element(param, var, e, stress, old_stress, work[e],
                             mean_stress, fixed_stress_strain, prepared[e]);
        flux_facets(param.bc, var, [&](int side_id, int e, int f, const int *, double area) {
            flux.push_back({side_id,e,f,area});
        });
    }
    if (var.fluid_balance) std::fill(var.fluid_balance->begin(), var.fluid_balance->end(), 0.0);
    // Offsets from the accepted end time retain the substep width at late times.
    double start = -var.dt;
    for (int i = 0; i < steps; ++i) {
        // Each substep reads its neighbours' ghost pressures; the dispatcher exchanges the last.
        if (i > 0) mpi_sync(var, p, MpiEntity::Node);
        const double stop = -(steps - i - 1)*dt;
        pressure_step(param, var, p, dp, rate, work, stress, old_stress, dt, start, stop, faces,
                      coefficients.get(), porous_tags, flux, law_table.get());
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
double effective_fluid_volume(const Param &param, const Variables &var, int e)
{
    return (*var.volume)[e]*(param.control.has_moving_mesh ? 1 : std::exp(trace((*var.strain)[e])));
}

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
        const double weight = r[fluid_volume]*std::exp(fraction*r[fluid_log_volume])/NODES_PER_ELEM;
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
        if (var.mat->can_open(e)) {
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
    // Between begin() and the next mass assembly the linear solver's nodal_pressure_storage is free scratch.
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
double invert_patch_fluid_mass(const Variables &var, const Reference &reference, int n, double fraction,
                               double value, double guess, double t, double reference_pressure,
                               double reference_mass, double lag, const double_vec *initial_p,
                               double &fill, double delta_t = 0, PatchStorage *storage = nullptr,
                               MatProps::OpeningCoordinate *origin = nullptr)
{
    const int *patch = var.support.patch(n);
    bool vented = false;
    if (var.mat->has_opening_material && (*var.water_saturation_in_new_pores)[n] < 1)
        for (int k = 0; k < var.support.size(n) && !vented; ++k)
            vented = var.mat->can_open(patch[k]);
    if (vented) {
        // At zero gas pressure H is the liquid held in existing pores.
        // Only the local capacity above H admits a continuum of fillings.
        double slope, held;
        const double full = patch_fluid_content(var,reference,n,0,t,fraction,slope,nullptr,initial_p,delta_t,1,&held,origin);
        // The pressure split carries lag*(p-p_start) even at the vent.
        const double liquid = value+lag*reference_pressure;
        if (held <= liquid && liquid <= full) {
            fill = full > held ? (liquid-held)/(full-held) : 0;
            if (storage) {
                // At vent pressure both pressure increments vanish, so
                // M = held + fill*(full-held). Keep the conserved mass
                // and the saturated tangent for the front stability bound.
                storage->slope = slope;
                storage->mass = fill == 0 ? held : fill == 1 ? full : liquid;
            }
            return 0;
        }
        fill = liquid > full ? 1 : 0;
    }
    const double beta = var.mat->beta_fluid();
    // Keep exp itself normal as well as the resulting density. Some math
    // runtimes flush a subnormal exponential before multiplication by rho0.
    // For rho0 >= 1 the exponential itself reaches the floor first.
    const double rho0 = var.mat->rho_fluid_reference();
    const double exponent_floor = std::log(std::numeric_limits<double>::min())+std::log(16.0)-
        (rho0 < 1 ? std::log(rho0) : 0.);
    double lower = exponent_floor;
    if (t != var.fluid_reference_temperature)
        lower += var.mat->alpha_fluid()*(t-var.fluid_reference_temperature);
    lower /= beta;
    const double roundoff = 64*std::numeric_limits<double>::epsilon();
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
                (exponent_floor-std::log(join))*(ref/alpha) - r[fluid_pore_strain] -
                fraction*r[fluid_pore_motion] + fraction*r[fluid_recovery] +
                var.mat->alpha_solid(e)*(t-r[fluid_temperature]);
            lower = std::max(lower, r[fluid_pressure]+(pore_limit+roundoff)/beta_s);
        }
    }
    lower += roundoff*std::max(1.0,std::fabs(lower));
    auto residual = [&](double p, double &slope) {
        const double m = patch_fluid_content(var,reference,n,p,t,fraction,slope,nullptr,initial_p,delta_t,fill,nullptr,origin);
        if (storage) *storage = {m,slope};
        slope += lag;
        return m+lag*(p-reference_pressure)-value;
    };
    const double tolerance = roundoff*std::max(std::fabs(value),reference_mass);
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
    return patch_fluid_content(var,reference,n,p,t,fraction,slope,thermal_slope,&pressure,t-temperature[n]);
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

void HydraulicStep::begin(const Param &param, const Variables &var)
{
    if (!var.fixed_stress_buffer && !var.recoverable_dilation) return;
    MARK_CALL(var);
    // The predictor of the opening keeps its storage there until the next compute_mass().
    if (hydraulic_dilation_predictor(param,var)) mark_stale(var, {FIELD(nodal_pressure_storage)});
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PoreStart, var)) return;
#endif
    prepare_pore_recovery(var);
    if (!var.fixed_stress_buffer) return;
    #pragma acc wait
    interval = var.dt;
    pressure = *var.ppressure;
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
    if (!param.control.has_PT && param.control.has_moving_mesh) {
        initial_velocity.resize(var.nnode,false);
        std::copy(var.vel->begin(),var.vel->end(),initial_velocity.begin());
    }
    if (reference.size() != static_cast<std::size_t>(var.nelem)) {
        reference.resize(var.nelem);
        transport.resize(var.nelem);
        if (has_temperature_transport(param)) aux_transport.resize(var.nelem);
        if (var.new_porosity_at_vertex) edge_flux.resize(var.nelem);
    }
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
            if (var.mat->can_open(e))
                step->opening[e] = {pore,filled_mean(var,e,step->pressure)};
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
    initial_mass.resize(var.nnode);
    const bool thermal = has_temperature_transport(param);
    if (thermal) initial_energy.resize(var.nnode);
    lag.assign(var.nnode,0);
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
        const double p = step->pressure[n], t = step->temperature[n];
        const double m = predict ?
            patch_fluid_content<true>(var,step->reference,n,p,t,0,slope,nullptr,&step->pressure) :
            step->content(param,var,n,p,t,0,slope);
        if (predict && pressure_boundary(n,var,faces,porous_tags) >= 0)
            predictor_storage(var,n) = fixed_pressure_storage;
        step->initial_mass[n] = m;
        if (thermal) step->initial_energy[n] = ((*var.solid_capacity)[n]+param.mat.fluid_heat_capacity*m)*t;
        invalid_start |= !(m >= 0 && std::isfinite(m) && t > 0);
        if (!param.control.has_PT) continue;
        const double density = fluid_density(*var.mat,p,t,var.fluid_reference_temperature);
        const int *patch = var.support.patch(n);
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = patch[k];
            // An unfilled opening has no liquid pressure load.
            const double alpha = var.mat->can_open(e) && (*var.water_saturation_in_new_pores)[n] < 1 ?
                var.mat->host_coupling(e) : var.mat->alpha_biot(e);
            step->lag[n] += step->reference[e][fluid_volume]/NODES_PER_ELEM*
                density*alpha*alpha*hydraulic_mean_stress_compliance(*var.mat,e);
        }
    }
    if (invalid_start) die(EXIT_RUNTIME_NAN,"Invalid finite-density physical-start state.");
}

// Projection is overwritten on each restored PT trial. Only advance()
// commits transport, after the solver has accepted the candidate.
void HydraulicStep::project_trial(const Param &param, Variables &var)
{
    if (elastic.empty()) return;
    trial_deformation = prepare_motion(param,var,true);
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
            std::log(effective_fluid_volume(param,var,e)/r[fluid_volume]);
        r[fluid_pore_motion] = r[fluid_log_volume];
        if (var.pending_plastic_pore_content) {
            const double plastic = (*var.pending_plastic_pore_content)[e];
            if (plastic != 0) {
                // Apply the extra plastic pore volume at frozen p and T. Express it
                // as a strain so transport and the saved porosity use the same law.
                const double eps = r[fluid_log_volume]-r[fluid_recovery];
                double increment;
                if (var.mat->evolving_frame()) {
                    const double x = r[fluid_pore_strain]+eps;
                    const auto trial = var.mat->host_state(e,x);
                    const double target = plastic > 0 ? trial.phi+plastic :
                        trial.phi*std::exp(plastic/trial.phi);
                    increment = var.mat->pore_coordinate(e,target)-x;
                } else {
                    increment = plastic_pore_strain_increment(var.mat->phi0(e),
                        var.mat->existing_biot(e),r[fluid_phi],eps,plastic);
                }
                if (!std::isfinite(increment)) {
                    invalid_motion |= 1;
                    continue;
                }
                r[fluid_pore_motion] += increment;
            }
        }
        if (use_frame) {
            auto &frame = step->elastic[e];
            const double q1 = trial || !param.control.has_PT ?
                elastic_shear_norm(var,e,frame.start.shear) : frame.shear_norm;
            frame.shear_norm = q1;
            const auto intact = var.mat->pore_frame(e);
            const double beta = (1-intact.weight)*var.mat->beta_mineral(e)+intact.weight*intact.beta;
            const double x0 = r[fluid_pore_strain];
            const double x1 = x0+r[fluid_pore_motion]-r[fluid_recovery];
            const double pore = intact.weight ? step->opening[e].pore : 0;
            const double plastic = intact.weight ? (*var.plastic_volume_strain_increment)[e] : 0;
            const double gap = frame.start.coupling-r[fluid_phi]-pore;
            r[fluid_shear_motion] = 0;
            MatProps::ElasticFrame end;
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
                        invalid_motion |= 2;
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
            // Evaluate the drained trial without advancing corner history.
            if (trial) step->correct_element(param,var,e,&end);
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

void HydraulicStep::advance(const Param &param, Variables &var)
{
    if (!var.fixed_stress_buffer) return;
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::FluidStep, var)) return;
    auto *mpi = var.mpi && var.mpi->in_kernel() ? var.mpi : nullptr;
#endif
    const int owned_nodes = mpi_node_end(var);
    const auto faces = pressure_faces(param.bc);
    const uint *porous_tags = pressure_tags.empty() ? nullptr : pressure_tags.data();
    #pragma acc wait
    var.fluid_pressure_consumed = false;
    if (pressure.size() != static_cast<std::size_t>(var.nnode) || reference.size() != static_cast<std::size_t>(var.nelem))
        die(EXIT_INTERNAL_ASSERT,"Finite-density physical step requires fixed topology until transport accepts.");
    auto *const step = this;
    const int owned_elements = mpi_element_end(var);
    // Use material volumes before the surface exchanges sediment.
    const bool frame = var.mat->evolving_frame();
    const double deformation = param.control.has_PT && frame && !param.control.has_moving_mesh ?
        trial_deformation : prepare_motion(param,var,false);
#ifdef USEMPI
    if (mpi) {
        // The owner of a node needs its full patch for storage and the
        // final mass check. Moving meshes already exchanged their volumes.
        const bool motion = var.pending_plastic_pore_content || frame;
        if (!param.control.has_moving_mesh || var.pending_shear_heat || motion || var.plastic_volume_strain_increment)
            mpi->exchange(MpiEntity::Element, {{var.strain->data(),param.control.has_moving_mesh ? 0 : NSTR},
            {var.pending_shear_heat ? var.pending_shear_heat->data() : nullptr, var.pending_shear_heat ? 1 : 0},
            {reference.data()+fluid_pore_motion*var.nelem, motion ? (var.mat->has_opening_material ? 2 : 1) : 0},
            {var.plastic_volume_strain_increment ? var.plastic_volume_strain_increment->data() : nullptr,
             var.plastic_volume_strain_increment ? 1 : 0},
            {var.edvoldt->data(),hydraulic_dilation_predictor(param,var) ? 1 : 0}});
        for (int e = owned_elements; e < var.nelem; ++e) {
            auto r = reference[e];
            r[fluid_log_volume] = std::log(effective_fluid_volume(param,var,e)/r[fluid_volume]);
            if (!motion) r[fluid_pore_motion] = r[fluid_log_volume];
        }
        if (var.mat->has_opening_material) mpi_sync(var,initial_mass,MpiEntity::Node);
    }
#endif
    mass = target = initial_mass;
    target_roundoff.assign(var.nnode, 0.);
    const bool thermal = has_temperature_transport(param);
    const double cf = thermal ? param.mat.fluid_heat_capacity : 0;
    const bool wells = param.bc.num_wells > 0, points = param.fluid_point_sources.enabled;
    const bool has_source = wells || points;
    source_rate.resize(has_source ? var.nnode : 0);
    source_heat.resize(has_source && thermal ? var.nnode : 0);
    if (thermal) {
        energy = initial_energy;
        for (double_vec *work : {&energy_rate,&heat_source,&boundary_heat,
                                 &candidate_temperature,&candidate_energy})
            work->resize(var.nnode);
        double_vec solid_weight(var.nelem);
        for (int e = 0; e < var.nelem; ++e)
            solid_weight[e] = reference[e][fluid_volume] * (1-reference[e][fluid_phi]-var.mat->created_porosity(e)) *
                              var.mat->rho(e) / NODES_PER_ELEM;
        internal_heat.assign(var.nnode,0);
        for (int n = 0; n < owned_nodes; ++n) {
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
            internal_heat[n] = (solid > 0 ? (*var.solid_mass)[n]*power/solid : 0)+shear/interval;
        }
    }
    for (double_vec *work : {&rate,&row,&outgoing,&boundary_rate,&candidate,&candidate_mass})
        work->resize(var.nnode);
    bool has_flux = false;
    for (int side = 0; side < nbdrytypes_hydro; ++side)
        has_flux |= param.bc.hbc_type[side] == hbc_outward_flux;
    // Moving meshes also rebuild after a change of surface composition.
    const bool rebuild = param.control.has_moving_mesh || geometry.size() != std::size_t(var.nelem);
    geometry.resize(var.nelem);
    if (param.control.has_thermal_diffusion) conduction.resize(var.nelem);
    if (rebuild) for (int e = 0; e < var.nelem; ++e) {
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
                    conduction[e][j*(j-1)/2+i] = conductance;
                }
            }
        }
    }
    const auto *element_geometry = geometry.data();
    const auto *conductance_rows = conduction.empty() ? nullptr : conduction.data();
    double elapsed = 0, boundary = 0, extraction = 0;
    double supplied_heat = 0, well_heat = 0, carried_heat = 0, thermal_reaction = 0;
    std::uint64_t steps = 0;
    // The descriptors stay fixed across substeps. Kernels and MPI update
    // the managed arrays they point to, including the boundary ghosts.
    #pragma acc enter data copyin(param,var,step[0:1]) if(des_acc_offload_enabled() && (var.nelem >= 256 || var.nnode >= 256))
    while (elapsed < interval) {
        const double fraction = elapsed/interval, time = elapsed-interval;
#ifndef ACC
        #pragma omp parallel for default(none) shared(param,var) \
            firstprivate(element_geometry,conductance_rows,step,thermal,cf,fraction) if(var.nelem >= 256)
#endif
        #pragma acc parallel loop gang vector deviceptr(element_geometry,conductance_rows) copyin(step[0:1]) \
            firstprivate(thermal,cf) if(des_acc_offload_enabled() && var.nelem >= 256)
        for (int e = 0; e < var.nelem; ++e) {
            const auto &g = element_geometry[e].grad;
            double q[NDIMS], rho[NODES_PER_ELEM], max_rho = 0, mean_rho = 0;
            const auto conn = (*var.connectivity)[e];
            auto work = step->transport[e];
            work = 0.;
            if (thermal) step->aux_transport[e] = 0.;
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                rho[i] = nodal_fluid_density(var,conn[i]);
                max_rho = std::max(max_rho,rho[i]);
                mean_rho += rho[i]/NODES_PER_ELEM;
            }
            const double mobility = hydraulic_mobility(*var.mat,e);
            // Average each pair over the time BOTH endpoints are open.
            // The mechanics scratch holds the post-yield time fraction.
            const bool created_only = var.new_porosity_at_vertex && step->reference[e][fluid_phi] == 0;
            const bool growing = created_only && (*var.plastic_volume_strain_increment)[e] > 0;
            const double exposure = !created_only ? 1 : !growing ? 0 :
                hydraulic_dilation_predictor(param,var) ? post_yield_fraction(var,e) : 1;
            unsigned closed = 0;
            if (exposure < 1)
                for (int i = 0; i < NODES_PER_ELEM; ++i)
                    if ((*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i] == 0) closed |= 1u << i;
            const double effective = hydraulic_flux(param,var,e,g,mobility,mean_rho,q);
            double gravity_drive[NDIMS] = {}, gravity_velocity[NDIMS];
            gravity_drive[NDIMS-1] = mean_rho*param.control.gravity;
            var.mat->permeability_shape_at(e).apply(gravity_drive, -mobility, gravity_velocity);
            const double volume = (*var.volume)[e], beta = var.mat->beta_fluid();
            // First explicit sample at a growing, initially empty corner.
            // Linearize the incoming and required rates at p=0:
            // supply - D*p = growth*(1 + beta*p). If supply is smaller
            // the corner vents and admits it all. Keep the donor shares.
            const bool opening = fraction == 0 && growing;
            double admitted[NODES_PER_ELEM];
            if (opening) {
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
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                const bool delayed = closed & (1u << i);
                const double bound = max_rho*mobility*volume*element_geometry[e].row[i];
                work[NODES_PER_ELEM+i] += delayed ? exposure*bound : bound;
                for (int j = i+1; j < NODES_PER_ELEM; ++j) {
                    double flux = 0, gravity_flux = 0;
                    for (int d = 0; d < NDIMS; ++d) {
                        const double face = -volume/NODES_PER_ELEM*(g[d][i]-g[d][j]);
                        flux += face*q[d];
                        gravity_flux += face*gravity_velocity[d];
                    }
                    if (var.mat->has_opening_material) {
                        if (delayed || (closed & (1u << j))) {
                            flux *= exposure;
                            gravity_flux *= exposure;
                        }
                        if (step->mass[conn[flux >= 0 ? i : j]] == 0) flux = 0;
                        else if (opening) flux *= admitted[flux >= 0 ? j : i];
                    }
                    flux *= flux >= 0 ? rho[i] : rho[j];
                    if (var.mat->has_opening_material) step->edge_flux[e][j*(j-1)/2+i] = flux;
                    work[i] += flux; work[j] -= flux;
                    work[2*NODES_PER_ELEM+i] += std::max(0.0,flux);
                    work[2*NODES_PER_ELEM+j] += std::max(0.0,-flux);
                    const double density_row = beta*(std::fabs(flux)+max_rho*std::fabs(gravity_flux));
                    work[NODES_PER_ELEM+i] += density_row;
                    work[NODES_PER_ELEM+j] += density_row;
                    if (thermal) {
                        const double ti = (*var.temperature)[conn[i]], tj = (*var.temperature)[conn[j]];
                        const double advected = cf*flux*(flux >= 0 ? ti : tj);
                        const double conductance = conductance_rows ? conductance_rows[e][j*(j-1)/2+i] : 0.;
                        const double heat_flux = advected+conductance*(ti-tj);
                        auto heat = step->aux_transport[e];
                        heat[i] += heat_flux; heat[j] -= heat_flux;
                        const double heat_bound = cf*std::fabs(flux)*(1+std::fabs(var.mat->alpha_fluid())*std::max(ti,tj))+
                                                  2*std::fabs(conductance);
                        heat[NODES_PER_ELEM+i] += heat_bound;
                        heat[NODES_PER_ELEM+j] += heat_bound;
                    }
                }
            }
        }
        const double end = 0;
        const double well_peak = wells ? period_peak(param.bc.well_period_time,param.bc.well_period_ratio,var.time,time,end) : 0;
        if (points) {
            std::fill(source_rate.begin(),source_rate.end(),0.0);
            std::fill(source_heat.begin(),source_heat.end(),0.0);
            FluidSource source{param,var,source_rate,source_heat,true};
            deposit_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,time,end,fluid_point_source,&source,nullptr,true);
        }
        // Cap the log-volume change per inverse at 0.05 (about 5%
        // volume change). This is a heuristic, not a diffusion CFL.
        double limit = deformation > .05 ? interval*.05/deformation : interval;
        double drain = std::numeric_limits<double>::max();
        int invalid_coefficients = 0, invalid_capacity = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(param,var) \
            firstprivate(owned_nodes,step,fraction,thermal,cf,faces,porous_tags,wells,points,well_peak) \
            reduction(min:limit,drain) reduction(|:invalid_coefficients,invalid_capacity) if(var.nnode >= 256)
#endif
        #pragma acc parallel loop gang vector firstprivate(owned_nodes,fraction,thermal,cf,faces,wells,well_peak) \
            deviceptr(porous_tags) copyin(step[0:1]) reduction(min:limit,drain) \
            reduction(|:invalid_coefficients,invalid_capacity) if(des_acc_offload_enabled() && var.nnode >= 256)
        for (int n = 0; n < owned_nodes; ++n) {
            double &rate = step->rate[n], &row = step->row[n], &outgoing = step->outgoing[n];
            double energy_rate = 0, heat_row = 0;
            const double mass = step->mass[n], lag = step->lag[n];
            double slope;
            step->content(param,var,n,(*var.ppressure)[n],(*var.temperature)[n],fraction,slope);
            rate = row = outgoing = 0;
            const int *patch = var.support.patch(n), *local = var.support.local(n);
            for (int k = 0; k < var.support.size(n); ++k) {
                const auto work = step->transport[patch[k]];
                rate -= work[local[k]];
                row += work[NODES_PER_ELEM+local[k]];
                outgoing += work[2*NODES_PER_ELEM+local[k]];
                if (thermal) {
                    energy_rate -= step->aux_transport[patch[k]][local[k]];
                    heat_row += step->aux_transport[patch[k]][NODES_PER_ELEM+local[k]];
                }
            }
            const double source = (wells ? nodal_fluid_density(var,n)*
                (std::fabs((*var.fluid_source)[n])*well_peak) : 0) + (points ? step->source_rate[n] : 0);
            outgoing += source;
            row += var.mat->beta_fluid()*source;
            if (!(std::isfinite(rate) && row >= 0 && std::isfinite(row) &&
                  outgoing >= 0 && std::isfinite(outgoing) && slope >= 0 && std::isfinite(slope) &&
                  (slope+lag > 0 || mass == 0))) {
                invalid_coefficients = 1;
                continue;
            }
            // Explicit Euler: the absolute Jacobian row bounds the rate
            // per unit pressure. Use half a row time for changing nonlinear
            // coefficients and retain half the donor inventory. Apply the
            // same margin to enthalpy and natural faces. A dry patch has
            // no depletion time until the mass inverse accepts water.
            if (row > 0 && slope+lag > 0) limit = std::min(limit,.5*(slope+lag)/row);
            if (outgoing > 0 && mass > 0) {
                if (var.mat->has_opening_material && source == 0 && (*var.water_saturation_in_new_pores)[n] < 1 &&
                    (*var.ppressure)[n] == 0 && pressure_boundary(n,var,faces,porous_tags) < 0)
                    drain = std::min(drain,mass/outgoing);
                else
                    limit = std::min(limit,.5*mass/outgoing);
            }
            if (thermal) {
                const double split = pressure_boundary(n,var,faces,porous_tags) < 0
                    ? lag*((*var.ppressure)[n]-step->pressure[n]) : 0.;
                const double capacity = (*var.solid_capacity)[n]+cf*(mass+split);
                step->energy_rate[n] = energy_rate;
                heat_row += cf*source + (points ? std::fabs(var.mat->alpha_fluid())*step->source_heat[n] : 0);
                if (!(capacity > 0 && std::isfinite(capacity))) {
                    invalid_capacity = 1;
                    continue;
                }
                if (heat_row > 0) limit = std::min(limit,.5*capacity/heat_row);
            }
        }
        if (invalid_coefficients)
            die(EXIT_RUNTIME_NAN,"Invalid finite-density transport coefficients.");
        if (invalid_capacity)
            die(EXIT_RUNTIME_NAN,"Finite-density sensible heat has nonpositive constrained capacity.");
        // Each natural face has its own peak over the remaining interval.
        double boundary_peak[nbdrytypes_hydro] = {};
        for (int side = 0; side < nbdrytypes_hydro; ++side) {
            if (param.bc.hbc_type[side] != hbc_outward_flux) continue;
            boundary_peak[side] = std::fabs(param.bc.hbc_val[side]) * period_peak(
                param.bc.hbc_period_time[side], param.bc.hbc_period_ratio[side], var.time, time, end);
        }
        flux_facets(param.bc,var,[&](int side, int, int, const int *nodes, double area) {
            const double volume_rate = boundary_peak[side]*area/NODES_PER_FACET;
            for (int j = 0; j < NODES_PER_FACET; ++j) {
                const int n = nodes[j];
                if (n >= owned_nodes) continue;
                const double flux = volume_rate*nodal_fluid_density(var,n);
                if (flux > 0 && mass[n] > 0) {
                    double slope; content(param,var,n,(*var.ppressure)[n],(*var.temperature)[n],fraction,slope);
                    limit = std::min({limit,.5*mass[n]/flux,.5*(slope+lag[n])/(var.mat->beta_fluid()*flux)});
                }
            }
        });
#ifdef USEMPI
        if (mpi) {
            double bounds[] = {limit,drain};
            mpi->minimum(bounds,var.mat->has_opening_material ? 2 : 1);
            limit = bounds[0];
            drain = bounds[1];
        }
#endif
        double dt = std::min(limit,interval-elapsed), next_fraction = 0;
        // A vented patch can drain at zero pressure. Bound both sides of
        // each transfer by the donor's draining time, so a vanishing film
        // cannot drive the global step to zero. Reassemble from the pairs
        // to avoid subtracting nearly equal rates at a dry front.
        if (dt >= drain && var.mat->has_opening_material) {
            // The total outgoing rate is known only on the donor's owner.
            mpi_sync(var,outgoing,MpiEntity::Node);
            constexpr double safety = 1-64*std::numeric_limits<double>::epsilon();
            // Compact element IDs put ghosts last. Gather in the global
            // element order of each node's support, then in local pair order.
#ifndef ACC
            #pragma omp parallel for default(none) shared(var) firstprivate(owned_nodes,dt,step,thermal,cf) if(owned_nodes >= 256)
#endif
            #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(owned_nodes,dt,thermal,cf) \
                if(des_acc_offload_enabled() && owned_nodes >= 256)
            for (int n = 0; n < owned_nodes; ++n) {
                double limited = 0, heat_change = 0;
                const int *patch = var.support.patch(n), *local = var.support.local(n);
                for (int k = 0; k < var.support.size(n); ++k) {
                    const int e = patch[k], a = local[k];
                    const auto conn = (*var.connectivity)[e];
                    for (int b = 0; b < NODES_PER_ELEM; ++b) {
                        if (a == b) continue;
                        const int i = std::min(a,b), j = std::max(a,b);
                        double flux = step->edge_flux[e][j*(j-1)/2+i];
                        const int donor = conn[flux >= 0 ? i : j];
                        if (step->outgoing[donor]*dt >= step->mass[donor] && flux != 0) {
                            const double old = flux;
                            flux *= safety*step->mass[donor]/(step->outgoing[donor]*dt);
                            // Advection follows the limited water flux. Leave conduction intact.
                            if (thermal)
                                heat_change += cf*(*var.temperature)[donor]*(a == i ? old-flux : flux-old);
                        }
                        limited += a == i ? -flux : flux;
                    }
                }
                step->rate[n] = limited;
                if (thermal) step->energy_rate[n] += heat_change;
            }
        }
        bool accepted = false;
        for (int attempt = 0; attempt < 50 && !accepted; ++attempt) {
            if (!(dt > 0 && std::isfinite(dt)) || elapsed+dt == elapsed)
                die(EXIT_RUNTIME_RESOURCE,"Finite-density substep exhausts physical-time resolution.");
            next_fraction = dt == interval-elapsed ? 1 : (elapsed+dt)/interval;
            const double stop = elapsed+dt-interval;
            const double well_ratio = well_period_mean(param.bc, var.time, time, stop);
            const auto boundary_value = hydraulic_boundary_values(param, var, time, stop);
            std::fill(source_rate.begin(),source_rate.end(),0.0);
            std::fill(source_heat.begin(),source_heat.end(),0.0);
            if (points) {
                FluidSource source{param,var,source_rate,source_heat,false};
                deposit_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,time,stop,fluid_point_source,&source);
            }
            if (thermal) {
                if (param.heat_point_sources.enabled) {
                    assemble_point_sources(param.heat_point_sources,var.heat_points,var,var.time,time,stop,heat_source);
                    for (int n = 0; n < owned_nodes; ++n) heat_source[n] += internal_heat[n];
                } else {
                    std::copy(internal_heat.begin(),internal_heat.end(),heat_source.begin());
                }
            }
            if (has_flux) {
                std::fill(boundary_rate.begin(),boundary_rate.end(),0.0);
                std::fill(boundary_heat.begin(),boundary_heat.end(),0.0);
            }
            flux_facets(param.bc,var,[&](int side, int, int, const int *nodes, double area) {
                const double q = boundary_value.value[side]*area/NODES_PER_FACET;
                for (int j = 0; j < NODES_PER_FACET; ++j) {
                    const int n = nodes[j];
                    const double t = (*var.temperature)[n];
                    const double flow = -q*nodal_fluid_density(var,n);
                    boundary_rate[n] += flow;
                    if (thermal) boundary_heat[n] += cf*t*flow;
                }
            });
            accepted = true;
#ifndef ACC
            #pragma omp parallel for default(none) shared(param,var) \
                firstprivate(owned_nodes,step,cf,thermal,wells,has_source,well_ratio,dt,next_fraction,boundary_value,faces,porous_tags) \
                reduction(&&:accepted) if(var.nnode >= 256)
#endif
            #pragma acc parallel loop firstprivate(faces) deviceptr(porous_tags) copyin(step[0:1],boundary_value) \
                reduction(&&:accepted) if(des_acc_offload_enabled() && var.nnode >= 256)
            for (int n = 0; n < owned_nodes; ++n) {
                const double t = (*var.temperature)[n];
                if (wells) {
                    const double well = nodal_fluid_density(var,n)*(well_ratio*(*var.fluid_source)[n]);
                    step->source_rate[n] += well;
                    if (thermal) step->source_heat[n] += cf*t*well;
                }
                const double injection = has_source ? step->source_rate[n] : 0;
                const double change = dt*(step->rate[n]+injection+step->boundary_rate[n]);
                const double next_target = step->target[n]+(change-step->target_roundoff[n]);
                const double predicted_energy = thermal
                    ? step->energy[n]+dt*(step->energy_rate[n]+(has_source ? step->source_heat[n] : 0)+step->boundary_heat[n]+step->heat_source[n])
                    : 0;
                const int side = pressure_boundary(n, var, faces, porous_tags);
                double fixed_t;
                const bool fixed = thermal && prescribed_temperature(param,var,n,fixed_t);
                double next_t = fixed ? fixed_t : t;
                step->candidate[n] = (*var.ppressure)[n];
                const double augmented_target = next_target+next_fraction*step->initial_split[n];
                double fill = 1.;
                // Only owned nodes invert. Each one reuses its own row on
                // later stages and retries, without gathering the physical fields.
                auto *origin = var.mat->has_opening_material ?
                    step->opening_origin.data()+var.support.idx[n] : nullptr;
                PatchStorage storage{};
                if (side >= 0) {
                    double fixed_p;
                    step->candidate[n] = prescribed_pressure(faces,side,boundary_value,(*var.coord)[n][NDIMS-1],fixed_p) ? fixed_p : step->pressure[n];
                    if (thermal && !fixed) {
                        const double predicted_mass = step->mass[n]+change;
                        const double predicted_capacity = (*var.solid_capacity)[n]+cf*predicted_mass;
                        next_t = predicted_capacity > 0 ? predicted_energy/predicted_capacity : -1;
                    }
                    if (var.mat->has_opening_material && step->candidate[n] < 0 && (*var.water_saturation_in_new_pores)[n] < 1) fill = 0;
                    storage.mass = patch_fluid_content(var,step->reference,n,step->candidate[n],
                        next_t,next_fraction,storage.slope,nullptr,&step->pressure,next_t-step->temperature[n],fill,nullptr,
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
                    if (next_t > 0. && std::isfinite(next_t))
                        step->candidate[n] = invert_patch_fluid_mass(var,step->reference,n,next_fraction,
                            augmented_target,step->candidate[n],next_t,step->pressure[n],step->initial_mass[n],
                            step->lag[n],&step->pressure,fill,next_t-step->temperature[n],&storage,origin);
                    else {
                        accepted = false;
                        continue;
                    }
                }
                if (var.mat->has_opening_material) step->candidate_fill[n] = fill;
                step->candidate_mass[n] = storage.mass;
                if (thermal) {
                    const double split = side < 0 ? step->lag[n]*(step->candidate[n]-step->pressure[n]) : 0.;
                    step->candidate_temperature[n] = next_t;
                    step->candidate_energy[n] = ((*var.solid_capacity)[n]+cf*(step->candidate_mass[n]+split))*next_t;
                    if (side < 0)
                        step->candidate_energy[n] -= next_fraction*cf*step->initial_split[n]*step->temperature[n];
                    if (!(next_t > 0 && std::isfinite(next_t) && std::isfinite(step->candidate_energy[n]))) accepted = false;
                }
                if (!(std::isfinite(step->candidate[n]) && step->candidate_mass[n] >= 0 &&
                      std::isfinite(step->candidate_mass[n]))) accepted = false;
            }
            accepted = !mpi_any(var,!accepted);
            if (!accepted) dt *= .5;
        }
        if (!accepted) die(EXIT_RUNTIME_NAN,"Finite-density transport leaves its physical state; reduce loading or the physical timestep.");
#ifndef ACC
        #pragma omp parallel for default(none) shared(param,var) firstprivate(owned_nodes,step,thermal,has_source,dt,cf,faces,porous_tags) \
            reduction(+:boundary,extraction,supplied_heat,well_heat,carried_heat,thermal_reaction) if(var.nnode >= 256)
#endif
        #pragma acc parallel loop gang vector firstprivate(owned_nodes,faces) copyin(step[0:1]) deviceptr(porous_tags) \
            reduction(+:boundary,extraction,supplied_heat,well_heat,carried_heat,thermal_reaction) \
            if(des_acc_offload_enabled() && var.nnode >= 256)
        for (int n = 0; n < owned_nodes; ++n) {
            const double injection = has_source ? step->source_rate[n] : 0;
            const double change = dt*(step->rate[n]+injection+step->boundary_rate[n]);
            CompensatedSum inventory{step->target[n],step->target_roundoff[n]};
            inventory.add(change);
            step->target[n] = inventory.sum;
            step->target_roundoff[n] = inventory.correction;
            boundary += dt*step->boundary_rate[n];
            extraction -= dt*injection;
            const double reaction = pressure_boundary(n, var, faces, porous_tags) >= 0 ? (step->candidate_mass[n]-step->mass[n])-change : 0;
            boundary += reaction;
            if (thermal) {
                double accepted_energy = step->candidate_energy[n];
                const double transported = dt*(step->energy_rate[n]+(has_source ? step->source_heat[n] : 0)+step->boundary_heat[n]+step->heat_source[n]);
                const double reaction_heat = cf*step->candidate_temperature[n]*reaction;
                supplied_heat += dt*step->heat_source[n];
                if (has_source) well_heat += dt*step->source_heat[n];
                carried_heat += dt*step->boundary_heat[n]+reaction_heat;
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
            (*var.ppressure)[n] = step->candidate[n];
        }
#ifdef USEMPI
        // All compact elements, including boundary ghosts, use the same
        // endpoint pressures. Mass is needed only at a draining front.
        if (mpi)
            mpi->exchange(MpiEntity::Node, {{var.ppressure->data(),1}, {var.temperature->data(),thermal ? 1 : 0},
                {mass.data(),var.mat->has_opening_material && next_fraction < 1 ? 1 : 0},
                {candidate_fill.data(),var.mat->has_opening_material && next_fraction == 1 ? 1 : 0}});
#endif
#ifndef ACC
        #pragma omp parallel for default(none) shared(var,param) firstprivate(step,next_fraction) if(var.nelem >= 256)
#endif
        #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(next_fraction) \
            if(des_acc_offload_enabled() && var.nelem >= 256)
        for (int e = 0; e < var.nelem; ++e) {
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
        elapsed = next_fraction == 1 ? interval : elapsed+dt;   // the sum can round to just below interval
        if (++steps > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
            die(EXIT_RUNTIME_RESOURCE,"Finite-density transport needs too many explicit substeps.");
    }
    if (var.mat->has_opening_material) {
        // Commit the same corner volumes used by the local mass inverse.
        // The accepted nodal fill determines the corner on every local
        // copy of a simplex. Only the node owner sees the full volume.
        // Nodes write disjoint corners, including on a shared simplex.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) firstprivate(step) if(var.nnode >= 256)
#endif
        #pragma acc parallel loop gang vector copyin(step[0:1]) if(des_acc_offload_enabled() && var.nnode >= 256)
        for (int n = 0; n < var.nnode; ++n) {
            const double p0 = (*var.water_saturation_in_new_pores)[n] == 1 ? step->pressure[n] : 0;
            const double dp = step->candidate_fill[n] == 1 ? (*var.ppressure)[n]-p0 : 0;
            double volume = 0;
            for (int k = 0; k < var.support.size(n); ++k) {
                const int e = var.support.patch(n)[k], i = var.support.local(n)[k];
                if (!var.mat->can_open(e)) continue;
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
    // Recompute the physical inventory independently of the inverse.
    // Reuse this value for the sensible heat audit on the same patch.
    double stored = 0, buffer = 0, reset = 0, scale = 0;
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,param) firstprivate(step,owned_nodes,faces,porous_tags,thermal) \
        reduction(+:stored,buffer,reset,scale) reduction(|:invalid) if(var.nnode >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(owned_nodes,faces,thermal) deviceptr(porous_tags) \
        reduction(+:stored,buffer,reset,scale) reduction(|:invalid) if(des_acc_offload_enabled() && var.nnode >= 256)
    for (int n = 0; n < var.nnode; ++n) {
        (*var.pending_pressure_drop)[n] = step->pressure[n]-(*var.ppressure)[n];
        (*var.pending_temperature)[n] = (*var.temperature)[n]-step->temperature[n];
        if (n >= owned_nodes) continue;
        const bool free = pressure_boundary(n, var, faces, porous_tags) < 0;
        const double next_split = free ? step->lag[n]*((*var.ppressure)[n]-step->pressure[n]) : 0;
        if (!free) reset -= step->initial_split[n];
        (*var.fixed_stress_buffer)[n] = next_split;
        double slope;
        const double actual = patch_fluid_content(var,CurrentReference{param,var,&step->reference},n,
                              (*var.ppressure)[n],(*var.temperature)[n],0,slope,nullptr);
        if (!(actual >= 0 && std::isfinite(actual))) invalid = 1;
        if (thermal || param.control.surface_process_option == 1) step->mass[n] = actual;
        stored += actual-step->initial_mass[n];
        buffer += next_split-step->initial_split[n];
        scale += step->initial_mass[n];
    }
    if (invalid) die(EXIT_RUNTIME_NAN,"Invalid fluid mass.");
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
    #pragma acc exit data delete(param,var,step[0:1]) if(des_acc_offload_enabled() && (var.nelem >= 256 || var.nnode >= 256))
    // This solver requires a load-bearing solid. A suspension law would need
    // to select its regime per material before evaluating the solid response.
    if (invalid) die(EXIT_RUNTIME_NAN,"Accepted pore state outside the DEM rigidity range.");
    if (var.steps == 1 && steps > 1 && mpi_reports(var))
        std::printf("    Finite-density transport: %llu substeps in %.17g s\n",
                    static_cast<unsigned long long>(steps),interval);
#ifdef USEMPI
    if (mpi) {
        double sums[] = {stored,buffer,extraction,boundary,reset,scale};
        mpi->sum(sums,6);
        stored = sums[0]; buffer = sums[1]; extraction = sums[2];
        boundary = sums[3]; reset = sums[4]; scale = sums[5];
    }
#endif
    const double residual = stored+buffer+extraction-boundary-reset;
    const double tolerance = 512*std::numeric_limits<double>::epsilon()*scale+
        1e-10*(std::fabs(stored)+std::fabs(buffer)+std::fabs(extraction)+std::fabs(boundary)+std::fabs(reset));
    if (!std::isfinite(residual) || std::fabs(residual) > tolerance)
        die(EXIT_INTERNAL_ASSERT,"Finite-density transport fails its mass constraint.");
    *var.fluid_balance = {stored,buffer,extraction,boundary,reset,residual};
    if (thermal) {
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
        if (mpi) {
            double sums[] = {change.sum,magnitude.sum,buffer_heat_change.sum,buffer_heat_reset.sum,
                             supplied_heat,well_heat,carried_heat,thermal_reaction};
            mpi->sum(sums,8);
            change.sum = sums[0]; magnitude.sum = sums[1];
            buffer_heat_change.sum = sums[2]; buffer_heat_reset.sum = sums[3];
            supplied_heat = sums[4]; well_heat = sums[5]; carried_heat = sums[6]; thermal_reaction = sums[7];
        }
#endif
        const double numerical_heat = buffer_heat_change.sum-buffer_heat_reset.sum;
        const double error = change.sum+numerical_heat-supplied_heat-well_heat-carried_heat-thermal_reaction;
        const double roundoff = 1024*std::numeric_limits<double>::epsilon()*magnitude.sum+
            1e-10*(std::fabs(change.sum)+std::fabs(numerical_heat)+std::fabs(supplied_heat)+
                   std::fabs(well_heat)+std::fabs(carried_heat)+std::fabs(thermal_reaction));
        if (!std::isfinite(error) || std::fabs(error) > roundoff) {
            std::fprintf(stderr,"Sensible heat: change %.17g, supplied %.17g, source %.17g, carried %.17g, reaction %.17g, error %.17g, tolerance %.17g, substeps %llu\n",
                         change.sum,supplied_heat,well_heat,carried_heat,thermal_reaction,error,roundoff,
                         static_cast<unsigned long long>(steps));
            die(EXIT_INTERNAL_ASSERT,"Finite-density transport fails its sensible-energy constraint.");
        }
        *var.energy_balance = {change.sum,supplied_heat,well_heat,carried_heat,thermal_reaction,error};
        var.split_energy_balance = {buffer_heat_change.sum,buffer_heat_reset.sum};
        if (var.pending_shear_heat) std::fill(var.pending_shear_heat->begin(),var.pending_shear_heat->end(),0.0);
    }
    if (!hydraulic_strain_form(param)) commit_plastic_pore_content(var);
    // Even the rank writing the checkpoint may own no elements. Pressure
    // ownership is a property of the model, independent of partition size.
    if (!param.control.has_PT || frame) correct_mechanics(param,var);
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
static inline bool eroded_solid(const Variables &var, const elem_cache &transport,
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
    const int sediment = param.mat.mattype_sediment;
    const double density = (1-param.ic.porosity[sediment])*param.mat.rho0[sediment];
    const double cp = param.mat.heat_capacity[sediment], cf = param.mat.fluid_heat_capacity;
    const double expansion = param.mat.alpha[sediment];
    double water = 0, heat = 0;
    int invalid = 0;
    // Per-corner storage must be diluted on the ghosts too. Each node
    // writes only its own corner before reading the new patch mass.
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) firstprivate(step,owned,density,cp,cf,expansion) \
        reduction(+:water,heat) reduction(|:invalid) if(var.nnode >= 256)
#endif
    #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(owned,density,cp,cf,expansion) \
        reduction(+:water,heat) reduction(|:invalid) if(des_acc_offload_enabled() && var.nnode >= 256)
    for (int n = 0; n < var.nnode; ++n) {
        double removed = 0, added = 0;
        const double current = apply_surface_volume_changes(var, step->transport, n, removed, added);
        if (n >= owned) continue;
        // The force corrector and mixed stress use the post-surface mesh.
        (*var.volume_n)[n] = current;
        if (removed == 0 && added == 0) continue;
        const double t = (*var.temperature)[n];
        double lost_mass = 0, lost_capacity = 0;
        if (removed > 0 && !eroded_solid(var, step->transport, n, lost_mass, lost_capacity)) {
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
// model's capacity. fluid is the part of storage that the empty pores lose
// with MatProps::saturation_weighted_storage, else 0.
struct RemapCoefficients {
    double storage, fixed_stress_storage_coefficient, strain, volumetric_strain, porosity, fluid, thermal;
};

RemapCoefficients remap_coefficients(const Param &param, const Variables &var, int e)
{
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const double volumetric_strain = feedback ? trace((*var.strain)[e]) : 0;
    double strain_content = feedback ? var.mat->alpha_biot(e)*volumetric_strain : 0;
    if (var.plastic_pore_content) strain_content += (*var.plastic_pore_content)[e];
    return {feedback ? hydraulic_inverse_biot_modulus(*var.mat,e,var.mat->phi0(e)) : hydraulic_storage(param,*var.mat,e),
            feedback && !hydraulic_strain_form(param) ? hydraulic_fixed_stress_lag(*var.mat,e) : 0,
            strain_content,
            volumetric_strain, var.mat->has_partial_saturation && hydraulic_element(*var.mat,e) ? var.mat->phi(e) : 0,
            var.mat->saturation_weighted_storage && hydraulic_element(*var.mat,e) ? hydraulic_fluid_storage(*var.mat,e,var.mat->phi0(e)) : 0,
            param.control.has_thermal_pressurization && hydraulic_element(*var.mat,e)
                ? thermal_content_coefficient(*var.mat,e,!feedback) : 0};
}

// Mobile content and numerical fixed-stress buffer; returns
// the pressure part of the mobile content. Unsaturated content is measured
// from full saturation, storage*p - phi*(1-S), less fluid*(1-S)*p when the
// fluid storage is weighted by S, plus the dilatation weighted by Bishop's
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
        if (coef.fluid != 0) pressure_content -= coef.fluid*(1-sat)*p;
    }
    if (coef.thermal != 0)
        pressure_content -= coef.thermal*((*var.temperature)[n]-param.bc.surface_temperature);
    value[0] = pressure_content;
    if (feedback) value[0] += coef.strain*se;
    if (dilatation) *dilatation = coef.strain*se;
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
    const auto retained = [&](double shift, double *water = nullptr) {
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
    retained(reach, &water);
    if (water == 0) return difference/(capacity-unsaturated_storage);
    double lo = std::min(0.0,reach), hi = std::max(0.0,reach);
    for (;;) {
        const double shift = .5*lo+.5*hi;
        const double change = capacity*shift + retained(shift);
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
    if (!param.control.has_PT && param.control.has_moving_mesh)
        std::copy(initial_velocity.begin(),initial_velocity.end(),var.vel->begin());
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, param) firstprivate(owned_elements)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned_elements)
    for (int e = 0; e < owned_elements; ++e)
        correct_element(param,var,e,nullptr);
    var.fluid_pressure_consumed = true;
}

void HydraulicStep::correct_element(const Param &param, Variables &var, int e,
                                    const MatProps::ElasticFrame *trial)
{
    double increment;
    if (!elastic.empty()) {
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
        increment = alpha*dp + (k-frame.start.bulk)*dv +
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
        // Preserve elastic strain when the shear stiffness changes.
        auto s = (*var.stress)[e];
        const bool plane = NDIMS == 2 && var.mat->is_plane_strain;
        const double mean = (trace(s)+(plane ? (*var.stressyy)[e] : 0))/(NDIMS+plane);
        const double scale = previous > 0 ? (end.shear-previous)/previous : 0;
        for (int i = 0; i < NSTR; ++i)
            s[i] += scale*(s[i]-(i < NDIMS ? mean : 0));
        if (plane) (*var.stressyy)[e] += scale*((*var.stressyy)[e]-mean);
    } else {
        const double a = var.mat->existing_biot(e);
        const double old = var.mat->evolving_frame() ? var.mat->host_state(e,reference[e][fluid_pore_strain]).coupling :
                           pore_coupling(var.mat->phi0(e),a,reference[e][fluid_phi]);
        const double current = var.mat->host_coupling(e);
        const auto load = element_pressure<false>(var,e,*var.ppressure,*var.pending_pressure_drop,true,old != current);
        increment = old*load.equivalent_increment + (old-current)*load.equivalent;
    }
    for (int d = 0; d < NDIMS; ++d) (*var.stress)[e][d] += increment;
    const bool plane_strain = NDIMS == 2 && var.mat->is_plane_strain;
    if (plane_strain) (*var.stressyy)[e] += increment;
    if (param.control.is_using_mixed_stress)
        (*var.dpressure)[e] += (NDIMS + plane_strain)*increment;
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
        corner_overlaps(donors.coordinates.view_const(donors.connectivity[old]),var.coord->view_const(nodes),corner);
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
    if ((transfer_porosity || transfer_cells || transfer_heat || transfer_plastic) && covered_volume - volume > 1e-9 * volume)
        die(EXIT_MESH_QUALITY, transfer_porosity ? "Overlapping donor cells in porosity remapping."
                                                : "Overlapping donor cells in field remapping.");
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
                            const CellTransfer &transfer_cells)
{
    mark_carried(var, {FIELD(porosity), FIELD(plastic_pore_content),
                       FIELD(pending_plastic_pore_content)});
    DonorFields donors{old_coordinate, old_connectivity};
    if (!prepare_overlap_transfer(param, var, transfer_cells, donors)) return;
    std::vector<PoreOverlap> pores;

    visit_cell_overlaps(old_coordinate, old_connectivity, *var.coord, *var.connectivity,
                        fluid || nonlinear, integrate_first_moments,
                        [&](int e, const std::vector<CellOverlap> &overlaps, double covered_volume) {
        project_cell(param, var, donors, transfer_cells, e, overlaps, covered_volume, pores);
    });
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
