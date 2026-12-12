#include <algorithm>
#include <iostream>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "constants.hpp"
#include "parameters.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "hydraulics.hpp"
#include "matprops.hpp"
#include "utils.hpp"
#include "point_sources.hpp"
#include "mpi_simulation.hpp"

namespace {

// Calls apply for each flux-boundary facet with the element that owns it.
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
            apply(side,e,f,compute_facet_measure(var.coord->view_const(nodes)));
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
uint_vec porous_pressure_tags(const Variables &var, uint sides)
{
    if (sides == 0 || !var.mat || !var.mat->has_nonporous_material) return {};
    uint_vec tags(var.nnode, 0);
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

#pragma acc routine seq
inline bool prescribed_pressure(PressureFaces faces, int side, const double *boundary_value,
                                double &value)
{
    if (side < 0 || !(faces.prescribed & (1U << side))) return false;
    value = boundary_value[side];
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
void hydraulic_boundary_values(const BC &bc, const Variables &var, double start, double stop,
                               double *values)
{
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        const int type = bc.hbc_type[side];
        if (type < hbc_prescribed_pressure) continue;
        values[side] = bc.hbc_val[side] * period_mean(bc.hbc_period_time[side],
            bc.hbc_period_ratio[side], var.time, type == hbc_prescribed_pressure ? stop : start, stop);
    }
}

bool same_prescribed_pressure(const BC &bc, int i, int j)
{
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

// Element scratch slot (after the nodal residuals) holding V*phi/(N*markers):
// times a material's marker count it is that material's pore weight at a node.
const int pore_slot = NODES_PER_ELEM;

// With MatProps::saturation_weighted_storage, V*phi0/(K_f*N*markers): times a
// material's marker count it is the fluid storage of its pores at a node.
const int fluid_slot = NODES_PER_ELEM + 1;

// Bishop fixed-stress slots: D = mean(p - p_old), E = mean(Se*p - Se_old*p_old)
// of the last physical step. Retain E=D for a wet step through later suction.
const int pressure_d_slot = NODES_PER_ELEM + 2;
const int equivalent_e_slot = NODES_PER_ELEM + 3;

// With partial saturation, the fixed-stress term that the saturation does not
// scale: the buffer L*D*V/(N*dt) when the source is the strain rate, else L
// for the Bishop correction. A saturated run folds the buffer into the source.
const int coupling_slot = NODES_PER_ELEM + 4;
static_assert(coupling_slot < NODES_PER_ELEM*3, "the element scratch holds every slot");

// Saturation laws in the fixed-stress branch with pressure feedback.
inline bool has_bishop_correction(const Param &param, const Variables &var)
{
    return var.mat->has_partial_saturation && param.control.has_poroelastic_pressure_feedback &&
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
void pressure_increments(const Variables &var, const double_vec &ppressure, const double_vec &dppressure,
                         elem_cache &work)
{
    const int owned = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ppressure, dppressure, work) firstprivate(owned)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(owned)
    for (int e = 0; e < owned; ++e) {
        const auto value = element_pressure<true>(var,e,ppressure,dppressure,true,false);
        work[e][pressure_d_slot] = value.increment;
        if (var.mat->has_partial_saturation) work[e][equivalent_e_slot] = value.equivalent_increment;
    }
}

// The (element, material) entries of one node for advance_content.
struct PorePatch
{
    const MatProps &mat;
    const int_vec2D &markers;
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
        return work[e][pore_slot] * (markers[e][m] * mat.pore_share(m));
    }
    #pragma acc routine seq
    double fluid(int k) const
    {
        if (!mat.saturation_weighted_storage) return 0;
        const int e = patch[k / mat.nmat], m = k % mat.nmat;
        return work[e][fluid_slot] * (markers[e][m] * mat.pore_share(m));
    }
};

} // namespace

ElementPressure partial_element_pressure(const Variables &var, int e, const double_vec &p,
                                         const double_vec &dp, bool increment, bool equivalent,
                                         bool residual)
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    const int_vec &markers = (*var.elemmarkers)[e];
    ElementPressure value = {0, 0, 0};
    bool saturated = true;
    #pragma acc loop seq
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        if (increment) {
            if (residual) value.increment -= dp[n] / NODES_PER_ELEM;
            else value.increment += dp[n] / double(NODES_PER_ELEM);
        }
        if (!increment && !equivalent) continue;
        const double se = element_effective_saturation(*var.mat, markers, p[n]);
        if (equivalent) value.equivalent += se * p[n] / NODES_PER_ELEM;
        if (!increment) continue;
        const double old = p[n] + dp[n];
        const double se_old = element_effective_saturation(*var.mat, markers, old);
        if (se != 1 || se_old != 1) saturated = false;
        if (residual) value.equivalent_increment += (se * p[n] - se_old * old) / NODES_PER_ELEM;
        else value.equivalent_increment += (se_old * old - se * p[n]) / double(NODES_PER_ELEM);
    }
    if (saturated) value.equivalent_increment = value.increment;
    return value;
}

double partial_bulk_density(const Variables &var, int e)
{
    return hydraulic_bulk_density(*var.mat, e,
                                  element_mean_saturation(*var.mat, (*var.elemmarkers)[e],
                                                          (*var.connectivity)[e], *var.ppressure));
}

void allocate_hydraulic_state(Variables &var)
{
    var.hmass = new double_vec(var.nnode);
    var.fluid_source = new double_vec(var.nnode);
    var.fluid_balance = new double_vec(5, 0);
    var.old_mean_stress = new double_vec(var.nelem, 0);
    var.ppressure = new double_vec(var.nnode);
    var.dppressure = new double_vec(var.nnode);
}

void clear_inactive_pressure_nodes(const Variables &var)
{
    if (!var.mat->has_nonporous_material) return;
    #pragma acc wait
    for (int n = 0; n < var.nnode; ++n)
        if ((*var.hmass)[n] == 0) (*var.ppressure)[n] = (*var.dppressure)[n] = 0;
}

void reset_hydraulic_assembly(const Param &param, Variables &var)
{
    renew(var.hmass, var.nnode);
    renew(var.fluid_source, var.nnode);
    if (param.control.has_hydraulic_diffusion)
        renew(var.old_mean_stress, var.nelem);
    // Pressure and its pending increment were already transferred by the
    // nodal remapper. Reallocating them here would discard the remapped state.
}

namespace {
#pragma acc routine seq
inline void hydraulic_flux(const Param &param, const Variables &var, int e,
                           const double g[NDIMS][NODES_PER_ELEM], double mobility, double *q)
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    double drive[NDIMS];
    hydraulic_drive(var, *var.ppressure, e, g, hydraulic_head(param, var, e), drive);
    if (var.mat->has_partial_saturation)
        mobility *= element_mean_relative_permeability(*var.mat, (*var.elemmarkers)[e], conn,
                                                       PressureLaws{*var.ppressure});
    var.mat->permeability_shape_at(e).apply(drive, -mobility, q);
}

} // namespace

#pragma acc routine seq
void hydraulic_element_flux(const Param &param, const Variables &var, int e, double *q,
                            const double (*gradient)[NODES_PER_ELEM])
{
    if (!param.control.has_hydraulic_diffusion || !hydraulic_element(*var.mat, e)) {
        for (int d = 0; d < NDIMS; ++d) q[d] = 0;
        return;
    }
    double g[NDIMS][NODES_PER_ELEM];
    if (!gradient) {
        get_shape_gradients(var, e, g);
        gradient = g;
    }
    hydraulic_flux(param,var,e,gradient,hydraulic_mobility(*var.mat,e),q);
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

// Integral of T - T0 from the lowest node level up to each level, from the
// horizontal mean temperature of each level. One extra level at each end
// extends the end temperatures beyond the mesh, e.g. to a water table above it.
static void buoyancy_profile(const Param &param, const Variables &var, double alpha_f,
                             double_vec &zs, double_vec &area)
{
    const double t0 = param.bc.surface_temperature;
    std::vector<std::pair<double,double>> nodes(var.nnode);
    for (int n = 0; n < var.nnode; ++n) {
        const double t = (*var.temperature)[n];
        if (!(1 - alpha_f * (t - t0) > 0))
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
    for (int k = 0; k < nlevel; ++k) ts[k] = ts[k] / count[k] - t0;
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
    const auto &tags = porous_tags.empty() ? *var.bcflag : porous_tags;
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
                               double_vec &ppressure, double_vec &dppressure)
{
    double boundary_value[nbdrytypes_hydro] = {};
    hydraulic_boundary_values(param.bc, var, 0, 0, boundary_value);
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    const int option = param.ic.pore_pressure_option;
    double weight = 0, pressure_excess = 0, x0 = 0, length = 0;
    double alpha_f = 0, table = 0;
    double_vec zs, area;
    if (option == 0) {
        const Mat &mat = param.mat;
        const int ref = hydraulic_reference_material(param);
        weight = mat.fluid_rho0[ref] * param.control.gravity;
        const double alpha = mat.biot_coeff[ref];
        const double storage = pore_weighted(param.ic.porosity[ref], alpha,
                                             1.0 / mat.fluid_bulk_modulus[ref], mat.grain_compressibility[ref]);
        const double modulus = mat.ti_stiffness.empty()
            ? mat.bulk_modulus[ref] + 4.0 * mat.shear_modulus[ref] / 3.0
            : mat.ti_stiffness[ref].uniaxial_modulus(mat.ti_axes[ref][FULL_NDIMS - 1]);
        if (alpha != 0)
            pressure_excess = alpha / (modulus * storage + alpha * alpha) * param.ic.undrained_uniaxial_load;
        // Buoyant water: dp/dz = -rho_f0*g*(1 - alpha_f*(T - T0)).
        alpha_f = mat.fluid_alpha[ref];
        if (hydraulic_buoyancy(param) && alpha_f != 0) {
            buoyancy_profile(param, var, alpha_f, zs, area);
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

    const double a = boundary_value[iboundx0], b = boundary_value[iboundx1];
    for (int n = 0; n < var.nnode; ++n) {
        double &p = ppressure[n];
        dppressure[n] = 0;
        if (!hydraulic_node(n, var)) {
            p = 0;
            continue;
        }
        const int side = pressure_boundary(n, var, faces, porous_tags);
        if (prescribed_pressure(faces, side, boundary_value, p)) continue;
        if (option == 0) {
            const double z = (*var.coord)[n][NDIMS-1];
            p = hydrostatic_pore_pressure(weight, z, param.ic.hydrostatic_head);
            if (!zs.empty())
                p -= weight * alpha_f * (table - profile_integral(zs, area, z));
            if (side < 0 && pressure_excess != 0 && var.mat->has_partial_saturation) {
                // The undrained increment assumes saturated storage and chi = 1
                // from the hydrostatic to the loaded pressure.
                const double lowest = std::min(p, p + pressure_excess);
                const int *patch = var.support.patch(n);
                for (int i = 0; i < var.support.size(n); ++i) {
                    const int_vec &markers = (*var.elemmarkers)[patch[i]];
                    for (int m = 0; m < var.mat->nmat; ++m) {
                        if (markers[m] == 0 || !var.mat->porous_material(m) ||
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
            p = a + (b-a)*((*var.coord)[n][0] - x0)/length;
        } else {
            p = param.ic.pore_pressure_value;
        }
    }
}

void check_saturation_phase_change(const Variables &var, const int_vec2D &before)
{
    // A phase change keeps the nodal pressure and the element porosity, so the
    // pore water stays the same only if every material whose marker count
    // changed holds the same saturation at each node of the element.
    #pragma acc wait
    const MatProps &mat = *var.mat;
    for (int e = 0; e < var.nelem; ++e) {
        const int_vec &after = (*var.elemmarkers)[e];
        if (after == before[e]) continue;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double p = (*var.ppressure)[(*var.connectivity)[e][j]];
            int first = -1;
            double s0 = 0;
            for (int m = 0; m < mat.nmat; ++m) {
                if (after[m] == before[e][m] || !mat.porous_material(m)) continue;
                const double s = saturation(mat.saturation_law(m), p);
                if (first < 0) {
                    first = m;
                    s0 = s;
                } else if (s != s0) {
                    std::cerr << "Element " << e << " at pore pressure " << p << " Pa: material "
                              << first << " holds saturation " << s0 << ", material " << m
                              << " holds " << s << ".\n";
                    die(EXIT_CONFIG_VALUE, "A phase change moves markers between saturation laws with "
                        "different saturation at the same pressure, which would create or remove pore "
                        "water. Give both materials the same saturation law or keep the transition "
                        "where both are saturated.");
                }
            }
        }
    }
}

void update_old_mean_stress(const Param& param, const Variables& var, tensor_t& stress,
                   double_vec& old_mean_stress)
{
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
    double mobility_volume, source, thermal;
    HydraulicHead head;
};

// Linear thermoporoelastic fluid content (McTigue, 1986), reduced at fixed stress when requested.
#pragma acc routine seq
static double thermal_content_coefficient(const MatProps &mat, int e, bool reduced)
{
    const double alpha = mat.alpha_biot(e), solid = mat.alpha_solid(e);
    const double beta = pore_weighted(mat.phi(e), alpha, mat.alpha_fluid(e), solid);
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
    const bool partial = var.mat->has_partial_saturation;
    coef.mobility_volume = hydraulic_mobility(*var.mat, e) * volume;
    if (partial) {
        // Pore volume per node, per unit of a material's markers times its
        // reference porosity; see element_effective_saturation(). The fluid
        // weight shares the fluid storage of the pores the same way.
        const auto &markers = (*var.elemmarkers)[e];
        double pores = 0;
        for (int m = 0; m < var.mat->nmat; ++m)
            pores += markers[m] * var.mat->pore_share(m);
        tr[pore_slot] = pores > 0 ? volume * var.mat->phi(e) / (NODES_PER_ELEM * pores) : 0;
        if (var.mat->saturation_weighted_storage)
            tr[fluid_slot] = pores > 0 ? volume * hydraulic_fluid_storage(*var.mat, e) / (NODES_PER_ELEM * pores) : 0;
    }
    coef.head = hydraulic_head(param, var, e);
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    coef.thermal = var.old_temperature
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
        const double buffer = hydraulic_fixed_stress_lag(*var.mat, e) * tr[pressure_d_slot] * volume /
                              (NODES_PER_ELEM * var.dt);
        if (partial) tr[coupling_slot] = buffer;
        else coef.source -= buffer;
    } else if (has_bishop_correction(param, var)) {
        tr[coupling_slot] = hydraulic_fixed_stress_lag(*var.mat, e);
    }
    get_shape_gradients(var, e, coef.grad);
}

struct FluxFacet {
    int side, element, facet;
    double area;
};

static void pressure_step(const Param &param, const Variables &var, double_vec &ppressure,
                          double_vec &dppressure, double_vec &tdot, elem_cache &tmp_result,
                          const tensor_t &stress, const double_vec &old_mean_stress,
                          double dt, double start, double stop, PressureFaces faces,
                          const PressureElement *prepared, const uint *porous_tags,
                          const std::vector<FluxFacet> &facets, double *law_table)
{
    PROFILE_RANGE(__FUNCTION__);

    double source = 0;
    const bool has_partial_saturation = var.mat->has_partial_saturation;
    const bool weighted_storage = var.mat->saturation_weighted_storage;
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const bool fixed_stress_strain = fixed_stress_strain_source(param);
    const bool mean_stress = hydraulic_mean_stress_source(param);
    const bool bishop_term = !fixed_stress_strain && has_bishop_correction(param, var);
    const int mpi_ee = mpi_element_end(var), mpi_ne = mpi_node_end(var);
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
                    ? relative_permeability(var.mat->saturation_law(m), ppressure[n], se_table ? se_table + i : nullptr)
                    : 1;
            }
        }
    }

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ppressure, tmp_result, stress, old_mean_stress, param) \
        firstprivate(dt, fixed_stress_strain, mean_stress, mpi_ee, prepared, has_partial_saturation, weighted_storage, bishop_term, feedback, kr_table, se_table, nmat) reduction(+:source)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(prepared, kr_table, se_table) firstprivate(dt, fixed_stress_strain, mean_stress, mpi_ee, has_partial_saturation, weighted_storage, bishop_term, feedback, nmat) reduction(+:source) async
    for (int e = 0; e < mpi_ee; e++) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ElemCacheAccessor tr = tmp_result[e];
        if (!hydraulic_element(*var.mat, e)) {
            for (int i = 0; i < NODES_PER_ELEM; ++i) tr[i] = 0;
            if (has_partial_saturation) tr[pore_slot] = 0;
            if (weighted_storage) tr[fluid_slot] = 0;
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
            const double kr = element_mean_relative_permeability(*var.mat, (*var.elemmarkers)[e], conn,
                                                                 TableLaws{kr_table, se_table, nmat},
                                                                 feedback ? &chi : nullptr);
            const double volume = (*var.volume)[e];
            kv_pressure = hydraulic_mobility(*var.mat, e) * kr * volume;
            if (chi != 1) pe *= chi;
            if (fixed_stress_strain)
                pe -= tr[coupling_slot];
            else if (bishop_term) {
                const double correction = chi * tr[equivalent_e_slot] - tr[pressure_d_slot];
                if (correction != 0)
                    pe += tr[coupling_slot] * correction * volume / NODES_PER_ELEM / var.dt;
            }
        }
        if (var.old_temperature) pe -= coef.thermal;
        source += pe * NODES_PER_ELEM * dt;
        // One potential gradient and flux per element, shared by its nodes.
        double drive[NDIMS], flux[NDIMS];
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
                     : weighted_storage ? fluid_slot + 1 : pore_slot + 1;
    mpi_sync(var, tmp_result, MpiEntity::Element, synced);

    // Use the same signed supply rate for both source types over the substep.
    const bool has_wells = param.bc.num_wells > 0;
    const bool has_points = param.fluid_point_sources.enabled;
    PointSourceBalance point_balance;
    if (has_points)
        assemble_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,start,stop,
                               *var.fluid_point_source,&point_balance);
    const double well_ratio = well_period_mean(param.bc, var.time, start, stop);
    double boundary_value[nbdrytypes_hydro] = {};
    hydraulic_boundary_values(param.bc, var, start, stop, boundary_value);
    #pragma acc wait
    double prescribed_flux = 0;
    auto add_flux = [&](int side, int e, int f, double area) {
        const double q = boundary_value[side] * area;
        if (e < mpi_ee) prescribed_flux += q * dt;
        for (int k = 0; k < NODES_PER_FACET; ++k)
            tmp_result[e][NODE_OF_FACET[f][k]] += q / NODES_PER_FACET;
    };
    if (prepared) {
        for (const FluxFacet &face : facets)
            add_flux(face.side, face.element, face.facet, face.area);
    } else {
        flux_facets(param.bc, var, add_flux);
    }
    double stored = 0, wells = 0, boundary = -prescribed_flux;
    int invalid = 0, bad_source_storage = 0;

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, tdot, ppressure, dppressure, tmp_result) \
        firstprivate(has_wells, has_points, well_ratio, boundary_value, dt, has_partial_saturation, mpi_ne, porous_tags, faces) \
        reduction(+:stored, wells, boundary) reduction(|:invalid, bad_source_storage)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector copyin(boundary_value[0:nbdrytypes_hydro]) \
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

        const double p0 = ppressure[n], mass = (*var.hmass)[n];
        bad_source_storage |= (point_rate != 0 || well_rate != 0) && !(mass > 0 && std::isfinite(mass));
        if (mass == 0) {
            ppressure[n] = dppressure[n] = 0;
            continue;
        }
        const int side = pressure_boundary(n, var, faces, porous_tags);
        double increment = 0, pressure = p0;
        if (side < 0 && mass > 0) {
            increment = tdot[n] * dt / mass;
            pressure -= increment;
        } else if (prescribed_pressure(faces, side, boundary_value, pressure)) {
            increment = p0 - pressure;
        }
        double change = -mass * increment;

        if (has_partial_saturation) {
            // Below the patch's saturation threshold the content, not the
            // pressure, is advanced; saturated nodes keep the line above.
            const PorePatch pore = {*var.mat, *var.elemmarkers, tmp_result,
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
        dppressure[n] += increment;
        stored += change;
        if (has_wells) wells -= well_rate * dt;
        if (has_points) wells -= point_rate*dt;
        if (side >= 0) boundary += change + tdot[n]*dt;

    }

    #pragma acc wait
    if (bad_source_storage)
        die(EXIT_RUNTIME_LOOKUP, "A fluid source reaches a node with invalid hydraulic storage.");
    if (has_partial_saturation && mpi_any(var, invalid))
        die_together(EXIT_RUNTIME_NAN, "Unsaturated content update did not converge; check the pressure state.");
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        double sums[] = {stored, source, wells, boundary, static_cast<double>(point_balance.assembled)};
        var.mpi->sum(sums, has_points ? 5 : 4);
        stored = sums[0]; source = sums[1]; wells = sums[2]; boundary = sums[3];
        point_balance.assembled = sums[4];
    }
#endif
    if (has_points) point_balance.check();
    if (var.fluid_balance) {
        const double value[] = {stored, source, wells, boundary, stored + source + wells - boundary};
        for (int i = 0; i < 5; ++i) (*var.fluid_balance)[i] += value[i];
    }
}


static double pressure_step_limit(const Param &param, const Variables &var, elem_cache &work)
{
    // Gershgorin bound on the lumped operator.
    // Reuse assembly scratch; no pressure or material history is copied.
    // These kernels run off the async queue: let it finish with work and the
    // masses first.
    #pragma acc wait
    const int mpi_ee = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, work) firstprivate(mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ee)
    for (int e = 0; e < mpi_ee; ++e) {
        if (!hydraulic_element(*var.mat, e)) {
            for (int i = 0; i < NODES_PER_ELEM; ++i) work[e][i] = 0;
            continue;
        }
        double g[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, g);
        const double kv = hydraulic_mobility(*var.mat, e) * (*var.volume)[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            work[e][i] = kv * var.mat->permeability_shape_at(e).row_sum(g, i);
    }
    mpi_sync(var, work, MpiEntity::Element, NODES_PER_ELEM);
    const double limit = nodal_step_limit(var, work, *var.hmass, std::numeric_limits<double>::max());
    if (!var.mat->saturation_weighted_storage) return limit;
    // The content slope of a node is at least its hmass times the smallest
    // storage floor ratio of its elements, so that ratio scales the bound.
    double ratio = 1;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var) firstprivate(mpi_ee) reduction(min:ratio)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ee) reduction(min:ratio)
    for (int e = 0; e < mpi_ee; ++e) {
        if (hydraulic_element(*var.mat, e))
            ratio = std::min(ratio, hydraulic_storage_floor_ratio(param, *var.mat, (*var.elemmarkers)[e], e));
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->minimum(&ratio, 1);
#endif
    if (!(ratio > 0))
        die_together(EXIT_CONFIG_VALUE, "Saturation-weighted fluid storage needs a positive storage at residual saturation.");
    return limit * ratio;
}

void update_pore_pressure(const Param &param, const Variables &var,
                         double_vec &p, double_vec &dp, double_vec &rate,
                         elem_cache &work, tensor_t &stress, double_vec &old_stress)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PorePressure, var, 0.0)) return;
#endif
    if (var.mat->hydro_step_limit == 0)
        var.mat->hydro_step_limit = pressure_step_limit(param, var, work);
    // Before the pending increment is cleared below.
    if (has_bishop_correction(param, var) || fixed_stress_strain_source(param))
        pressure_increments(var, p, dp, work);
    const double limit = var.mat->hydro_step_limit;
    #pragma acc wait
    std::fill(dp.begin(), dp.end(), 0.0);
    const int steps = explicit_substeps(var.dt, limit,
        "Hydraulic timestep needs too many explicit substeps; reduce fixed_dt.");
    const double dt = var.dt / steps;
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    std::unique_ptr<PressureElement[]> coefficients;
    std::vector<FluxFacet> flux;
    // Per-node table of pressure_step(): kr, then Se with pressure feedback.
    std::unique_ptr<double[]> law_table;
    if (var.mat->has_partial_saturation)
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
        flux_facets(param.bc, var, [&](int side_id, int e, int f, double area) {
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
    if (var.pending_plastic_pore_content) {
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
}


namespace {

// Pressure storage and fixed-stress buffer coefficient of element e in the
// remapped content. With mechanical feedback off, storage is the reduced flow
// model's capacity. fluid is the part of storage that the empty pores lose
// with MatProps::saturation_weighted_storage, else 0.
struct RemapCoefficients {
    double storage, lag, strain, volumetric_strain, porosity, fluid, thermal;
};

RemapCoefficients remap_coefficients(const Param &param, const Variables &var, int e)
{
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const double volumetric_strain = feedback ? trace((*var.strain)[e]) : 0;
    double strain_content = feedback ? var.mat->alpha_biot(e)*volumetric_strain : 0;
    if (var.plastic_pore_content) strain_content += (*var.plastic_pore_content)[e];
    return {feedback ? hydraulic_inverse_biot_modulus(*var.mat,e) : hydraulic_storage(param,*var.mat,e),
            feedback && !hydraulic_strain_form(param) ? hydraulic_fixed_stress_lag(*var.mat,e) : 0,
            strain_content,
            volumetric_strain, var.mat->has_partial_saturation && hydraulic_element(*var.mat,e) ? var.mat->phi(e) : 0,
            var.mat->saturation_weighted_storage && hydraulic_element(*var.mat,e) ? hydraulic_fluid_storage(*var.mat,e) : 0,
            param.control.has_thermal_pressurization && hydraulic_element(*var.mat,e)
                ? thermal_content_coefficient(*var.mat,e,!feedback) : 0};
}

// Mobile content and numerical fixed-stress buffer; returns the pressure
// part of the content. Unsaturated content is measured from full saturation,
// storage*p - phi*(1-S), less fluid*(1-S)*p when the fluid storage is weighted
// by S, plus the dilatation weighted by Bishop's chi = Se.
// The mechanical source alpha*chi*d(strain) adds water only as the strain
// changes, so the dilatation term, exact while chi stays constant, is set
// by the remapped state and stays fixed through a pressure correction at
// fixed strain. A node that is wet keeps the saturated content, because S
// and Se are exactly 1 there. dilatation, if given, receives that term.
// Thermal pressurization removes thermal*(T - T0) from the pressure part.
double remap_content(const Param &param, const Variables &var, int e, int n, const RemapCoefficients &coef,
                     bool feedback, double value[2], double *dilatation = nullptr)
{
    const double p = (*var.ppressure)[n];
    double pressure_content = coef.storage*p, se = 1;
    if (coef.porosity > 0) {
        double sat;
        se = element_effective_saturation(*var.mat,(*var.elemmarkers)[e],p,&sat);
        pressure_content += coef.porosity*(sat-1);
        if (coef.fluid != 0) pressure_content -= coef.fluid*(1-sat)*p;
    }
    if (coef.thermal != 0)
        pressure_content -= coef.thermal*((*var.temperature)[n]-param.bc.surface_temperature);
    value[0] = pressure_content;
    if (feedback) value[0] += coef.strain*se;
    if (dilatation) *dilatation = coef.strain*se;
    value[1] = -coef.lag*(*var.dppressure)[n];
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
            const double p = (*var.ppressure)[n] + (lagged ? (*var.dppressure)[n] : 0);
            const auto &markers = (*var.elemmarkers)[e];
            const double before = p - change;
            const double after_se = element_effective_saturation(*var.mat, markers, p);
            const double before_se = element_effective_saturation(*var.mat, markers, before);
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
        const auto p = element_pressure<false>(var, e, *var.ppressure, *var.dppressure, lagged, true);
        const double bulk = var.mat->bulkm(e) * trace((*var.strain)[e]);
        const double mean = plane_strain ? (trace(stress) + (*var.stressyy)[e]) / 3
                                         : trace(stress) / NDIMS;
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
            ? (*var.volume)[e]*hydraulic_fluid_storage(*var.mat,e)/NODES_PER_ELEM : 0;
        const double residual = fluid != 0 ? element_residual_saturation(*var.mat,(*var.elemmarkers)[e]) : 1;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = (*var.connectivity)[e][j];
            if (!adjustable[n]) continue;
            const double p = (*var.ppressure)[n];
            double before;
            element_effective_saturation(*var.mat,(*var.elemmarkers)[e],p,&before);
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
            element_effective_saturation(*var.mat,(*var.elemmarkers)[k.e],k.p+shift,&after);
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

ContentRemap::ContentRemap(const Param &param, const Variables &var)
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
    if (!param.control.has_hydraulic_diffusion) return;
    old_content.resize(var.nelem);
    if (var.mat->has_nonporous_material) old_porous.resize(var.nelem);
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    if (feedback) old_volumetric_strain.resize(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        const auto coef = remap_coefficients(param,var,e);
        if (!old_porous.empty()) old_porous[e] = hydraulic_element(*var.mat,e);
        if (feedback) old_volumetric_strain[e] = coef.volumetric_strain;
        const double volume = (*var.volume)[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double value[2];
            remap_content(param,var,e,(*var.connectivity)[e][j],coef,feedback,value);
            total += volume*value[0]/NODES_PER_ELEM;
            for (int k = 0; k < 2; ++k)
                old_content[e][k*NODES_PER_ELEM+j] = value[k];
        }
    }
}

void ContentRemap::transfer(const Param &param, Variables &var, const array_t &old_coordinate,
                            const conn_t &old_connectivity, bool integrate_first_moments,
                            const CellTransfer &transfer_cells)
{
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    const bool transfer_heat = !heat_density.empty();
    if (!hydraulic && !var.porosity && !transfer_heat && !transfer_cells) return;
    #pragma acc wait
    double_vec old_porosity;
    if (var.porosity) {
        const double seed = param.ic.porosity.front();
        const auto matches_seed = [seed](double phi) { return phi == seed; };
        if (std::all_of(param.ic.porosity.begin(), param.ic.porosity.end(), matches_seed) &&
            std::all_of(var.porosity->begin(), var.porosity->end(), matches_seed)) {
            var.porosity->resize(var.nelem, seed);
        } else {
            old_porosity.swap(*var.porosity);
            var.porosity->resize(var.nelem);
        }
    }
    const bool transfer_porosity = !old_porosity.empty();
    if (!hydraulic && !transfer_porosity && !transfer_heat && !transfer_cells) return;
    const bool transfer_strain = !old_volumetric_strain.empty();
    const bool transfer_plastic = var.plastic_pore_content != nullptr;
    double_vec old_plastic, old_pending_plastic;
    if (transfer_plastic) {
        old_plastic.swap(*var.plastic_pore_content);
        old_pending_plastic.swap(*var.pending_plastic_pore_content);
        var.plastic_pore_content->resize(var.nelem);
        var.pending_plastic_pore_content->resize(var.nelem);
    }
    const bool mixed = std::find(param.ic.porosity.begin(), param.ic.porosity.end(), 0.0) !=
                       param.ic.porosity.end();
    if (transfer_heat) mapped_heat.assign(var.nelem,0.0);
    if (hydraulic) {
        outside.resize(var.nelem,0.0);
        budget.resize(var.nelem);
    }
    // A receiving cell without storage delegates the content of each porous donor
    // to a porous receiver in that donor's overlap support.
    struct Receiver { int cell = -1; double volume = 0; };
    struct DonorBudget {
        Receiver porous, dry;
        double content[2] = {}, magnitude[2] = {};
    };
    std::vector<DonorBudget> donor_budget(old_porous.size());
    visit_cell_overlaps(old_coordinate, old_connectivity, *var.coord, *var.connectivity,
                        hydraulic, integrate_first_moments,
                        [&](int e, const std::vector<CellOverlap> &overlaps, double covered_volume) {
        const double volume = (*var.volume)[e];
        if ((transfer_porosity || transfer_cells || transfer_heat) && covered_volume - volume > 1e-9 * volume)
            die(EXIT_MESH_QUALITY, transfer_porosity ? "Overlapping donor cells in porosity remapping."
                                                    : "Overlapping donor cells in field remapping.");
        const double uncovered = std::max(volume - covered_volume, 0.0);
        if (transfer_cells) transfer_cells(e, overlaps, covered_volume, uncovered);
        if (transfer_porosity) {
            const double exterior = uncovered > 0 ? initial_porosity(param.ic, (*var.elemmarkers)[e]) : 0;
            (*var.porosity)[e] = project_cell_average(overlaps, old_porosity, covered_volume, uncovered, exterior);
        }
        if (!hydraulic && !transfer_heat) return;

        if (hydraulic)
            for (int j = 0; j < NODES_PER_ELEM; ++j) outside[e][j] = volume/NODES_PER_ELEM;
        const bool porous = hydraulic && (!mixed || initial_porosity(param.ic, (*var.elemmarkers)[e]) > 0);
        const bool transfer_element_strain = transfer_strain && porous;
        const double strain = transfer_element_strain ? trace((*var.strain)[e]) : 0;
        double strain_adjustment = 0;
        double plastic_content = 0, pending_plastic_content = 0;
        for (const auto &[old, overlap] : overlaps) {
            if (transfer_heat) mapped_heat[e] += overlap.volume*heat_density[old];
            if (!hydraulic) continue;
            auto &cell = budget[e];
            DonorBudget *donor = !old_porous.empty() && old_porous[old] ? &donor_budget[old] : nullptr;
            if (donor) {
                auto &receiver = porous ? donor->porous : donor->dry;
                if (overlap.volume > receiver.volume) receiver = {e, overlap.volume};
            }
            const bool delegate = donor && !porous;
            double *target = delegate ? donor->content : cell.target;
            double *magnitude = delegate ? donor->magnitude : cell.magnitude;
            if (transfer_element_strain)
                strain_adjustment += overlap.volume * (old_volumetric_strain[old] - strain);
            // Mutual coverage distinguishes a repeated simplex from a subdivided cell.
            if (std::fabs(overlap.volume - volume) <= 1e-12 * volume &&
                std::fabs(compute_volume(old_coordinate.view_const(old_connectivity[old])) - volume) <= 1e-12 * volume)
                cell.changed = false;
            if (transfer_plastic) {
                plastic_content += overlap.volume * old_plastic[old];
                pending_plastic_content += overlap.volume * old_pending_plastic[old];
            }
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                for (int j = 0; j < NODES_PER_ELEM; ++j) {
                    const double weight = overlap.product[i][j];
                    outside[e][i] -= weight;
                    for (int k = 0; k < 2; ++k) {
                        const double value = old_content[old][k*NODES_PER_ELEM+j];
                        target[k] += weight*value;
                        magnitude[k] += weight*std::fabs(value);
                    }
                }
        }
        if (!hydraulic) return;
        if (transfer_plastic) {
            const double weight = covered_volume + uncovered;
            (*var.plastic_pore_content)[e] = plastic_content / weight;
            (*var.pending_plastic_pore_content)[e] = pending_plastic_content / weight;
        }
        // New material outside the donor mesh contributes zero dilatation.
        strain_adjustment -= uncovered * strain;
        if (strain_adjustment != 0) {
            const double shift = strain_adjustment / (std::max(volume, covered_volume) * NDIMS);
            for (int d = 0; d < NDIMS; ++d) (*var.strain)[e][d] += shift;
        }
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
            if (std::fabs(outside[e][j]) < 1e-12*volume) outside[e][j] = 0;
        }
    });
    if (!old_porous.empty()) {
        std::vector<Receiver> porous_support(old_coordinate.size());
        for (int e = 0; e < static_cast<int>(donor_budget.size()); ++e) {
            const auto receiver = donor_budget[e].porous;
            if (receiver.cell < 0) continue;
            const auto conn = old_connectivity[e];
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                if (receiver.volume > porous_support[conn[j]].volume)
                    porous_support[conn[j]] = receiver;
        }
        for (int e = 0; e < static_cast<int>(donor_budget.size()); ++e) {
            const auto &donor = donor_budget[e];
            if (donor.dry.cell < 0) continue;
            auto receiver = donor.porous;
            if (receiver.cell < 0) {
                // A donor with no porous receiver can use the adjacent donor's
                // overlap through nodes of the hydraulic support.
                const auto conn = old_connectivity[e];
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
    for (const auto &cell : budget) mapped += cell.target[0];
    old_content.resize(0,false);
}

void ContentRemap::restore(const Param &param, Variables &var, double_vec &pressure_change)
{
    #pragma acc wait
    if (!heat_density.empty()) {
        *var.pending_shear_heat = mapped_heat;
        double retained = 0;
        for (double energy : mapped_heat) retained += energy;
        std::printf("    Pending heat remap: retained/removed [J] = %.17g %.17g\n",retained,heat_total-retained);
    }
    if (!param.control.has_hydraulic_diffusion) return;
    clear_inactive_pressure_nodes(var);
    const bool lagged = !hydraulic_strain_form(param);
    const bool partial = var.mat->has_partial_saturation;
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    const double roundoff = 128*std::numeric_limits<double>::epsilon();
    auto &pressure = *var.ppressure;
    auto &increment = *var.dppressure;
    pressure_change.assign(var.nnode, 0);
    uchar_vec free(var.nnode, 0), adjustable(var.nnode, 0);
    double boundary_value[nbdrytypes_hydro] = {};
    if (faces.prescribed) hydraulic_boundary_values(param.bc, var, 0, 0, boundary_value);
    for (int n = 0; n < var.nnode; ++n) {
        if (var.mat->has_nonporous_material && (*var.hmass)[n] == 0) continue;
        const int side = pressure_boundary(n, var, faces, porous_tags);
        free[n] = side < 0;
        const double before = pressure[n];
        if (prescribed_pressure(faces, side, boundary_value, pressure[n])) {
            const double change = pressure[n] - before;
            // Enforce the current boundary value while preserving p + dp.
            if (lagged) {
                if (change != 0) increment[n] -= change;
            } else pressure_change[n] = change;
        }
    }

    double imported = 0, frozen_dilatation = 0;
    uchar_vec participates(var.nelem, 0);
    for (int e = 0; e < var.nelem; ++e) {
        auto &cell = budget[e];
        const double lump = (*var.volume)[e]/NODES_PER_ELEM;
        const auto coef = remap_coefficients(param,var,e);
        const auto conn = (*var.connectivity)[e];
        double current[2] = {};
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double value[2], dilatation;
            const double pressure_content = remap_content(param,var,e,conn[j],coef,feedback,value,&dilatation);
            cell.dilatation += lump*dilatation;
            const double added = outside[e][j]*pressure_content;
            imported += added;
            cell.target[0] += added;
            cell.target[1] += outside[e][j]*value[1];
            for (int k = 0; k < 2; ++k) {
                current[k] += lump*value[k];
                cell.magnitude[k] += lump*std::fabs(value[k]);
            }
        }
        frozen_dilatation += cell.dilatation;
        bool mismatch = false;
        for (int k = 0; k < 2; ++k) {
            cell.difference[k] = cell.target[k] - current[k];
            mismatch = mismatch || std::fabs(cell.difference[k]) > 1e-12*cell.magnitude[k];
        }
        // A change in composition or fixed pressure can change a coincident cell's inventory.
        cell.changed = cell.changed || mismatch;
        participates[e] = hydraulic_element(*var.mat,e) || mismatch;
        if (cell.changed && participates[e])
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                adjustable[conn[j]] = free[conn[j]];
    }

    outside.resize(0,false);
    uchar_vec visited_cell(var.nelem, 0), visited_node(var.nnode, 0);
    int_vec cells, nodes;
    double reaction = 0, shifted[2] = {}, physical_capacity = 0, max_residual[2] = {};
    int patches = 0;
    for (int seed = 0; seed < var.nelem; ++seed) {
        if (!budget[seed].changed || !participates[seed] || visited_cell[seed]) continue;
        cells.assign(1,seed);
        nodes.clear();
        visited_cell[seed] = 1;
        ++patches;
        double difference[2] = {}, magnitude[2] = {}, capacity[2] = {}, fixed_capacity[2] = {};
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const int e = cells[i];
            const auto &cell = budget[e];
            const auto coef = remap_coefficients(param,var,e);
            const double lump = (*var.volume)[e]/NODES_PER_ELEM;
            const auto conn = (*var.connectivity)[e];
            for (int k = 0; k < 2; ++k) {
                difference[k] += cell.difference[k];
                magnitude[k] += cell.magnitude[k];
            }
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const int n = conn[j];
                if (!adjustable[n]) {
                    if (pressure_boundary(n,var,faces,porous_tags) >= 0) {
                        fixed_capacity[0] += lump*coef.storage;
                        fixed_capacity[1] += lump*coef.lag;
                    }
                    continue;
                }
                capacity[0] += lump*coef.storage;
                capacity[1] += lump*coef.lag;
                if (visited_node[n]) continue;
                visited_node[n] = 1;
                nodes.push_back(n);
                // Include all storage affected by this node, even in a surviving cell.
                const int *support = var.support.patch(n);
                for (int k = 0; k < var.support.size(n); ++k) {
                    const int neighbor = support[k];
                    if (visited_cell[neighbor] || !participates[neighbor]) continue;
                    visited_cell[neighbor] = 1;
                    cells.push_back(neighbor);
                }
            }
        }

        double correction[2] = {}, patch_reaction[2] = {};
        for (int k = 0; k < 2; ++k) {
            const double tolerance = roundoff*std::max(magnitude[k],1e-30);
            if (std::fabs(difference[k]) <= tolerance) continue;
            if (capacity[k] <= 0) {
                if (fixed_capacity[k] > 0) patch_reaction[k] = -difference[k];
            } else if (k == 0 && partial)
                correction[k] = unsaturated_remap_offset(var,cells,adjustable,difference[k],capacity[k],tolerance);
            else correction[k] = difference[k]/capacity[k];
            if (!std::isfinite(correction[k])) die(EXIT_RUNTIME_NAN,"Invalid fluid remap correction.");
        }
        reaction += patch_reaction[0];
        physical_capacity += capacity[0];
        for (int k = 0; k < 2; ++k) shifted[k] += capacity[k]*correction[k];
        for (int n : nodes) {
            const double before = pressure[n] + (lagged ? increment[n] : 0);
            if (correction[0] != 0) pressure[n] += correction[0];
            // The fixed-stress buffer is -L*dppressure, separate from the mobile inventory.
            if (correction[1] != 0) increment[n] -= correction[1];
            pressure_change[n] = pressure[n] + (lagged ? increment[n] : 0) - before;
        }

        double residual[2] = {patch_reaction[0], patch_reaction[1]};
        for (int e : cells) {
            const auto &cell = budget[e];
            const double lump = (*var.volume)[e]/NODES_PER_ELEM;
            const auto coef = remap_coefficients(param,var,e);
            if (partial) residual[0] -= cell.dilatation;
            for (int k = 0; k < 2; ++k) residual[k] += cell.target[k];
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                double value[2];
                const double content = remap_content(param,var,e,(*var.connectivity)[e][j],coef,feedback,value);
                residual[0] -= lump*(partial ? content : value[0]);
                residual[1] -= lump*value[1];
            }
        }
        for (int k = 0; k < 2; ++k) {
            if (!std::isfinite(residual[k])) die(EXIT_RUNTIME_NAN,"Invalid fluid remap residual.");
            max_residual[k] = std::max(max_residual[k],std::fabs(residual[k]));
            if (std::fabs(residual[k]) > 1e-10*std::max(magnitude[k],1e-30))
                std::fprintf(stderr,"Fluid remap patch at cell %d: %s residual %.17g m^%d.\n",
                             seed,k == 0 ? "mobile content" : "fixed-stress buffer",residual[k],NDIMS);
        }
    }

    const bool viscous = param.mat.rheol_type == MatProps::rh_viscous;
    for (int e = 0; e < var.nelem; ++e)
        restore_remapped_stress(var,e,viscous,lagged,budget[e].changed,pressure_change);
    // The reported pressure shift is the capacity-weighted mean over the patches.
    const double mean_shift = physical_capacity > 0 ? shifted[0]/physical_capacity : 0;
    std::printf("    %s content remap: removed/added/Dirichlet [m^%d] = %.17g %.17g %.17g; "
                "dp [Pa] = %.17g; buffer correction [m^%d] = %.17g\n",
                partial ? "Unsaturated" : "Biot",NDIMS,total-mapped,imported,reaction,
                mean_shift,NDIMS,shifted[1]);
    std::printf("    Fluid remap patches: %d; maximum mobile/buffer residual [m^%d] = %.17g %.17g\n",
                patches,NDIMS,max_residual[0],max_residual[1]);
    if (partial)
        std::printf("    Unsaturated remap frozen dilatation [m^%d] = %.17g\n",NDIMS,frozen_dilatation);
}
