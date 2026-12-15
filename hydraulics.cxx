#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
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
        const int reference = hydraulic_reference_material(param);
        values.weight = param.mat.fluid_rho0[reference]*param.control.gravity;
        if (param.control.fluid_mass_option == 1)
            values.beta = 1./param.mat.fluid_bulk_modulus[reference];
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

// Fluid density at node n's pressure and temperature with element e's law.
#pragma acc routine seq
inline double nodal_fluid_density(const Variables &var, int e, int n)
{
    return fluid_density(*var.mat,e,(*var.ppressure)[n],(*var.temperature)[n],var.fluid_reference_temperature);
}

// Pore dilation after its recovery and the accepted plastic increment.
#pragma acc routine seq
inline void update_pore_dilation(const Param &param, const Variables &var, int e, double recovery)
{
    double &opening = (*var.pore_dilation)[e];
    const double increment = (*var.pore_plastic_increment)[e];
    const bool vented = var.fault_water_mass != nullptr;
    const bool transferred_opening = var.fault_new_geometry_offset && (*var.fault_new_geometry_offset)[e] != 0.;
    if (vented && (param.control.porosity_evolution_option == 1 || hydraulic_element(*var.mat,e) ||
                   transferred_opening))
        opening += increment;
    else if (var.pore_recovery || (vented && var.mat->pore_creation_fraction(e) > 0.))
        opening = std::max(0., opening-recovery+increment);
    else
        opening += std::max(0., increment);
}

// Element scratch slot (after the nodal residuals) holding V*phi/(N*sum of raw pore weights).
// Multiply by a material's raw pore weight to get its pore volume at a node.
const int pore_slot = NODES_PER_ELEM;

// The same normalization for the fluid storage when it is weighted by saturation.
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
        return work[e][pore_slot] * mat.pore_weight(e, m);
    }
    #pragma acc routine seq
    double fluid(int k) const
    {
        if (!mat.saturation_weighted_storage) return 0;
        const int e = patch[k / mat.nmat], m = k % mat.nmat;
        return work[e][fluid_slot] * mat.pore_weight(e, m);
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
        if (!increment && !equivalent) continue;
        const double se = element_effective_saturation(*var.mat, e, p[n]);
        if (equivalent) value.equivalent += se * p[n] / NODES_PER_ELEM;
        if (!increment) continue;
        const double old = p[n] + dp[n];
        const double se_old = element_effective_saturation(*var.mat, e, old);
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
                                  element_mean_saturation(*var.mat, e,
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
    if (!var.mat->has_nonporous_material || var.fault_water_mass) return;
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
    if (var.mat->has_partial_saturation)
        mobility *= element_mean_relative_permeability(*var.mat, e, conn,
                                                       PressureLaws{*var.ppressure});
    var.mat->permeability_shape_at(e).apply(drive, -mobility, q);
}

} // namespace

#pragma acc routine seq
void hydraulic_element_flux(const Param &param, const Variables &var, int e, double *q,
                            const double (*gradient)[NODES_PER_ELEM])
{
    if (!param.control.has_hydraulic_diffusion ||
        (!var.fault_water_mass && !hydraulic_element(*var.mat, e))) {
        for (int d = 0; d < NDIMS; ++d) q[d] = 0;
        return;
    }
    double g[NDIMS][NODES_PER_ELEM];
    if (!gradient) {
        get_shape_gradients(var, e, g);
        gradient = g;
    }
#ifndef ACC
    if (var.fault_water_mass) {
        hydraulic_flux(param,var,e,gradient,fault_permeability(param,var,e)/param.mat.fluid_visc[0],0.,q);
        return;
    }
#endif
    double density = 0;
    if (param.control.fluid_mass_option == 1) {
        const auto conn = (*var.connectivity)[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            density += nodal_fluid_density(var,e,conn[j])/NODES_PER_ELEM;
    }
    hydraulic_flux(param,var,e,gradient,hydraulic_mobility(*var.mat,e),density,q);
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
        weight = mat.fluid_rho0[ref] * param.control.gravity;
        const double alpha = mat.biot_coeff[ref];
        const double storage = pore_weighted(param.ic.porosity[ref], alpha,
                                             1.0 / mat.fluid_bulk_modulus[ref], mat.grain_compressibility[ref]);
        const double modulus = mat.ti_stiffness.empty()
            ? mat.bulk_modulus[ref] + 4.0 * mat.shear_modulus[ref] / 3.0
            : mat.ti_stiffness[ref].uniaxial_modulus(mat.ti_axes[ref][FULL_NDIMS - 1]);
        if (alpha != 0)
            pressure_excess = alpha / (modulus * storage + alpha * alpha) * param.ic.undrained_uniaxial_load;
        // Integrate dp/dz = -rho(p,T)*g from the zero-pressure datum.
        alpha_f = mat.fluid_alpha[ref];
        beta_f = 1 / mat.fluid_bulk_modulus[ref];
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
        dppressure[n] = 0;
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

void prepare_pore_recovery(const Variables &var)
{
    if (!var.pore_recovery) return;
    // Recovery reads temperatures from the asynchronous heat update.
    #pragma acc wait
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(|:invalid)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(|:invalid)
    for (int e = 0; e < var.nelem; ++e) {
        const double rate = var.mat->pore_recovery_rate(e);
        const double change = (*var.pore_dilation)[e]*(-std::expm1(-var.dt*rate));
        const double loss = (var.mat->alpha_biot(e)-var.mat->phi(e))*std::expm1(change);
        (*var.pore_recovery)[e] = change;
        if (!(rate >= 0 && std::isfinite(rate) && change >= 0 && std::isfinite(change) &&
              loss >= 0 && std::isfinite(loss))) invalid = 1;
    }
    if (invalid) die(EXIT_RUNTIME_NAN,"Invalid pore recovery temperature or rate.");
}

#pragma acc routine seq
static double plastic_pore_strain_increment(double gap, double volume)
{
    if (volume == 0) return 0;
    if (!(gap > 0 && volume < gap && std::isfinite(volume)))
        return std::numeric_limits<double>::quiet_NaN();
    return -std::log1p(-volume/gap);
}

#pragma acc routine seq
static double advance_biot_strain(double strain, double deformation, double pressure_strain,
                                  double temperature_strain, double recovery,
                                  double capacity, double plastic_volume)
{
    double next = strain + deformation + pressure_strain - temperature_strain - recovery;
    if (plastic_volume != 0.)
        next += plastic_pore_strain_increment(capacity*std::exp(-next),plastic_volume);
    return next;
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
    if (!var.pore_strain) {
        if (var.pore_dilation) {
#ifndef ACC
            #pragma omp parallel for default(none) shared(param,var)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
            for (int e = 0; e < var.nelem; ++e)
                update_pore_dilation(param,var,e,0.);
        }
        if (var.fault_water_mass) commit_plastic_pore_content(var);
        return;
    }
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var) reduction(|:invalid)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(|:invalid)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double dp = 0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            dp -= (*var.dppressure)[conn[i]] / NODES_PER_ELEM;
        const double alpha = var.mat->alpha_biot(e), phi0 = var.mat->phi0(e);
        const double pressure_strain = var.mat->beta_mineral(e)*dp;
        const double temperature_strain = var.mat->alpha_solid(e)*hydraulic_temperature_change(var,e);
        const double recovery = var.pore_recovery ? (*var.pore_recovery)[e] : 0.;
        const double plastic = var.pending_plastic_pore_content ? (*var.pending_plastic_pore_content)[e] : 0.;
        const double eps = advance_biot_strain((*var.pore_strain)[e],var.dt*trace((*var.strain_rate)[e]),
                                             pressure_strain,temperature_strain,recovery,alpha-phi0,plastic);
        const double phi = biot_porosity(phi0, alpha, eps);
        (*var.etmp)[e] = eps;
        if (!biot_porosity_valid(*var.mat, e, phi) || !std::isfinite(eps))
            invalid = 1;
        if (var.pore_geometry_strain) {
            double &geometry = (*var.pore_geometry_strain)[e];
            geometry = advance_biot_strain(geometry,(*var.pore_plastic_increment)[e],pressure_strain,
                                          temperature_strain,recovery,alpha-phi0,plastic);
            if (!biot_porosity_valid(*var.mat,e,var.mat->geometric_porosity(e)) || !std::isfinite(geometry))
                invalid = 1;
        }
        if (var.pore_plastic_increment && !std::isfinite((*var.pore_plastic_increment)[e])) invalid = 1;
    }
    if (invalid)
        die(EXIT_RUNTIME_NAN, "Porosity leaves the Biot model range; reduce loading or the physical timestep.");
#ifndef ACC
    #pragma omp parallel for default(none) shared(param,var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int e = 0; e < var.nelem; ++e)
    {
        (*var.pore_strain)[e] = (*var.etmp)[e];
        if (var.pore_dilation)
            update_pore_dilation(param,var,e,var.pore_recovery ? (*var.pore_recovery)[e] : 0.);
    }
    // In explicit coupling the pressure solve precedes the mechanical step.
    // Preserve this step's contribution until the next pressure solve consumes it.
    if (!hydraulic_strain_form(param)) commit_plastic_pore_content(var);
}

double_vec fault_wetting_reference(const Param &param)
{
    double_vec law = {param.mat.fluid_rho0[0], param.mat.fluid_bulk_modulus[0]};
    const int model = param.mat.permeability_evolution_option;
    law.insert(law.end(), {double(model), double(param.control.porosity_evolution_option)});
    for (int m = 0; m < param.mat.nmat; ++m) {
        law.insert(law.end(), {param.ic.porosity[m], param.mat.hydraulic_perm[m],
                               param.mat.biot_coeff[m], param.mat.grain_compressibility[m],
                               param.mat.failure_pressure_coeff[m]});
        if (model) law.push_back(param.mat.permeability_reference_porosity[m]);
        if (model == 2) law.push_back(param.mat.permeability_exponent[m]);
    }
    return law;
}

namespace {

// Strain factor for the Eulerian opening contribution.
inline double vented_pore_strain_factor(double strain)
{
    return -std::expm1(-strain);
}

inline double vented_pore_strain_factor(const Param &param, const Variables &var, int e)
{
    if (param.control.porosity_evolution_option == 0) return 0.;
    const double strain = param.control.porosity_evolution_option == 1
        ? trace((*var.strain)[e]) : (*var.pore_dilation)[e];
    return vented_pore_strain_factor(strain);
}

struct VentedPoreState {
    double strain_factor;
    double plastic_strain;
    double porous_correction;
    double host_offset;
    double new_offset;
};

double fault_material_fraction(const Variables &var, int e, int m, double total)
{
    return total > 0 ? var.mat->material_weight(e,m)/total : double(m == 0);
}

VentedPoreState vented_pore_state(const Param &param, const Variables &var, int e, double factor)
{
    const double plastic_strain = var.pore_dilation ? (*var.pore_dilation)[e] : 0.;
    double correction = var.plastic_pore_content ? (*var.plastic_pore_content)[e] : 0.;
    if (correction != 0.) {
        const double total = var.mat->material_weight_sum(e);
        double porous_fraction = 0.;
        for (int m = 0; m < param.mat.nmat; ++m)
            if (param.ic.porosity[m] > 0.) porous_fraction += fault_material_fraction(var,e,m,total);
        // Plastic Biot content is stored per whole element. Apply it per unit
        // initially porous material so its volume average stays unchanged.
        correction /= porous_fraction;
    }
    return {factor,plastic_strain,correction,
            var.fault_host_geometry_offset ? (*var.fault_host_geometry_offset)[e] : 0.,
            var.fault_new_geometry_offset ? (*var.fault_new_geometry_offset)[e] : 0.};
}

VentedPoreState vented_pore_state(const Param &param, const Variables &var, int e)
{
    return vented_pore_state(param,var,e,vented_pore_strain_factor(param,var,e));
}

double vented_material_porosity_unbounded(const Param &param, int m, const VentedPoreState &state)
{
    const double phi0 = param.ic.porosity[m], alpha = param.mat.biot_coeff[m];
    const double plastic = phi0 > 0. ? state.porous_correction
        : (param.mat.failure_pressure_coeff[m]-alpha)*state.plastic_strain;
    const double correction = param.control.porosity_evolution_option ? plastic : 0.;
    const double offset = phi0 > 0. ? state.host_offset : state.new_offset;
    return phi0+(alpha-phi0)*state.strain_factor+correction+
        (phi0 > 0. || param.mat.hydraulic_perm[m] > 0. ? offset : 0.);
}

double vented_material_porosity(const Param &param, int m, const VentedPoreState &state)
{
    const double phi = vented_material_porosity_unbounded(param,m,state);
    if (!std::isfinite(phi) || phi >= 1.)
        die(EXIT_RUNTIME_NAN,"Fault porosity leaves the range of the permeability law.");
    return std::max(0.,phi);
}

double fault_created_porosity(const Param &param, const Variables &var, int e, const VentedPoreState &state)
{
    const double total = var.mat->material_weight_sum(e);
    double created = 0.;
    for (int m = 0; m < param.mat.nmat; ++m) {
        if (param.ic.porosity[m] != 0. || param.mat.hydraulic_perm[m] == 0.) continue;
        const double weight = fault_material_fraction(var,e,m,total);
        if (weight > 0.) created += weight*vented_material_porosity(param,m,state);
    }
    return created;
}

struct FaultPoreCapacity {
    double at_zero = 0;     // kg/m of water at zero gauge pressure
    double volume_change = 0.; // Change of at_zero during transport
    double closing_mass = 0.;  // Zero-pressure capacity lost by closing newly created pores
    double fluid_slope = 0; // kg/(m Pa) at fixed reference pore volume
    double grain_slope = 0; // kg/(m Pa) from pore volume gained as grains compress

    double storage(double bulk, bool finite_density) const
    {
        return grain_slope + (finite_density ? at_zero/bulk : fluid_slope);
    }
};

double fault_host_biot_coefficient(const Param &param, const Variables &var, int e, double *grain_storage = nullptr)
{
    double alpha = 0.;
    if (grain_storage) *grain_storage = 0.;
    if (!hydraulic_element(*var.mat,e)) return alpha;
    const double total = var.mat->material_weight_sum(e);
    for (int m = 0; m < param.mat.nmat; ++m) {
        const double phi0 = param.ic.porosity[m];
        if (phi0 == 0.) continue;
        const double weight = fault_material_fraction(var,e,m,total);
        const double biot = param.mat.biot_coeff[m];
        alpha += weight*biot;
        if (grain_storage)
            *grain_storage += weight*(biot-phi0)*param.mat.grain_compressibility[m];
    }
    return alpha;
}

// Capacity apportioned to one vertex, in mass units at the reference density.
FaultPoreCapacity fault_cell_capacity(const Param &param, const Variables &var, int e,
                                     double initial_strain, double closing_porosity,
                                     double moving_host_change)
{
    const double phi = fault_porosity(param,var,e);
    if (!(phi >= 0. && phi < 1.))
        die(EXIT_RUNTIME_NAN, "Fault wetting leaves the range of the pore-volume law.");
    double grain_storage;
    const double host_alpha = fault_host_biot_coefficient(param,var,e,&grain_storage);
    const double volume = (*var.volume)[e];
    const double strain = trace((*var.strain)[e]);
    const double fraction = var.fault_host_pore_volume ? phi : phi+host_alpha*strain;
    const double strain_change = var.fault_host_pore_volume
        ? moving_host_change/volume : host_alpha*(strain-initial_strain);
    const double change = strain_change-closing_porosity;
    if (!(fraction >= 0. && fraction < 1. && fraction-change >= 0. && fraction-change < 1.))
        die(EXIT_RUNTIME_NAN, "Fault wetting exceeds the small-strain Biot pore-volume range.");
    const double extra = var.plastic_pore_content ? (*var.plastic_pore_content)[e] : 0.;
    const double fluid_fraction = var.fault_host_pore_volume
        ? var.mat->phi0(e)+fault_created_porosity(param,var,e,vented_pore_state(param,var,e))
        : phi-extra;
    const double share = param.mat.fluid_rho0[0]*volume/NODES_PER_ELEM;
    return {share*fraction, share*change, share*closing_porosity,
            share*fluid_fraction/param.mat.fluid_bulk_modulus[0], share*grain_storage};
}

std::vector<FaultPoreCapacity> fault_pore_capacity(const Param &param, const Variables &var,
                                                 const double_vec *initial_strain = nullptr,
                                                 const double_vec *closing_porosity = nullptr,
                                                 const double_vec *moving_host_change = nullptr)
{
    std::vector<FaultPoreCapacity> capacity(var.nnode);
    for (int e = 0; e < var.nelem; ++e) {
        const auto cell = fault_cell_capacity(param,var,e,
            initial_strain ? (*initial_strain)[e] : trace((*var.strain)[e]),
            closing_porosity ? (*closing_porosity)[e] : 0.,
            moving_host_change ? (*moving_host_change)[e] : 0.);
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            auto &node = capacity[(*var.connectivity)[e][j]];
            node.at_zero += cell.at_zero;
            node.volume_change += cell.volume_change;
            node.closing_mass += cell.closing_mass;
            node.fluid_slope += cell.fluid_slope;
            node.grain_slope += cell.grain_slope;
        }
    }
    return capacity;
}

double fault_density_ratio(double p, double bulk, bool finite_density)
{
    return finite_density ? std::exp(p/bulk) : 1+p/bulk;
}

double fault_saturated_mass(const FaultPoreCapacity &capacity, double p, double bulk, bool finite_density)
{
    return finite_density
        ? (capacity.at_zero + capacity.grain_slope*p)*fault_density_ratio(p,bulk,true)
        : capacity.at_zero + capacity.storage(bulk,false)*p;
}

// The vented branch has zero gauge pressure. The saturated branch inverts
// linear Biot content or the finite-density EOS with linear grain compliance.
double fault_pressure(double mass, const FaultPoreCapacity &capacity, double bulk, bool finite_density)
{
    if (!(mass >= 0 && std::isfinite(mass)))
        die(EXIT_RUNTIME_NAN,"Invalid water mass in fault wetting.");
    const double excess = mass-capacity.at_zero;
    if (excess <= 0) return 0;
    const double storage = capacity.storage(bulk,finite_density);
    if (!(storage > 0))
        die(EXIT_RUNTIME_NAN,"Fault wetting has water remaining after complete pore closure.");
    double p = excess/storage;
    if (finite_density && capacity.at_zero > 0) {
        const double target = std::log1p(excess/capacity.at_zero);
        const double grain = capacity.grain_slope*bulk/capacity.at_zero;
        // x + log(1 + grain*x) is increasing and concave. Newton starts
        // below the root and increases monotonically to it.
        double x = target/(1+grain);
        for (;;) {
            const double gx = grain*x;
            const double correction = (target-x-std::log1p(gx))/(1+grain/(1+gx));
            if (!(x+correction > x)) break;
            x += correction;
        }
        p = bulk*x;
    } else if (finite_density) {
        // The finite-density pore-volume law requires an open pore at p=0.
        die(EXIT_RUNTIME_NAN,"Finite-density water mass without zero-pressure pore volume.");
    }
    if (!std::isfinite(p))
        die(EXIT_RUNTIME_NAN,"Non-finite fault water pressure.");
    return p;
}

double fault_permeability_at(const Param &param, const Variables &var, int e, const VentedPoreState &state)
{
    // The material mixture uses the same series rule as the fixed permeability.
    const int model = param.mat.permeability_evolution_option;
    const double total = var.mat->material_weight_sum(e);
    double resistance = 0;
    for (int m = 0; m < param.mat.nmat; ++m) {
        const double weight = fault_material_fraction(var,e,m,total);
        if (weight == 0) continue;
        const double phi = vented_material_porosity(param,m,state);
        const double k = porosity_dependent_permeability(model,param.mat.hydraulic_perm[m],
                                                       param.mat.permeability_reference_porosity[m],phi,
                                                       param.mat.permeability_exponent[m]);
        if (k == 0) return 0;
        if (!(k > 0 && std::isfinite(k))) die(EXIT_RUNTIME_NAN,"Invalid permeability in fault wetting.");
        resistance += weight/k;
    }
    return 1./resistance;
}

} // namespace

double fault_porosity(const Param &param, const Variables &var, int e)
{
    const double extra = var.plastic_pore_content ? (*var.plastic_pore_content)[e] : 0.;
    const double existing = var.fault_host_pore_volume
        ? (*var.fault_host_pore_volume)[e]/(*var.volume)[e] : var.mat->phi0(e)+extra;
    return existing+fault_created_porosity(param,var,e,vented_pore_state(param,var,e));
}

double fault_permeability(const Param &param, const Variables &var, int e)
{
    return fault_permeability_at(param,var,e,vented_pore_state(param,var,e));
}

double fault_output_porosity(const Param &param, const Variables &var, int e)
{
    const auto state = vented_pore_state(param,var,e);
    const double total = var.mat->material_weight_sum(e);
    double phi = 0.;
    for (int m = 0; m < param.mat.nmat; ++m) {
        const double weight = fault_material_fraction(var,e,m,total);
        if (weight > 0.) phi += weight*vented_material_porosity(param,m,state);
    }
    return phi;
}

namespace {

uint_vec wetting_boundary_tags(const Param &param, const Variables &var, const double_vec &permeability)
{
    const auto faces = pressure_faces(param.bc);
    uint_vec tags(var.nnode,0);
    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        const uint flag = 1U << side;
        if (!(faces.prescribed & flag)) continue;
        for (const auto &face : *var.bfacets[side]) {
            if (permeability[face.first] == 0.) continue;
            const auto conn = (*var.connectivity)[face.first];
            for (int j = 0; j < NODES_PER_FACET; ++j)
                tags[conn[NODE_OF_FACET[face.second][j]]] |= flag;
        }
    }
    return tags;
}

enum WettingPores { existing_storage, existing_geometry, new_geometry };

} // namespace

void initialize_fault_wetting(const Param &param, Variables &var)
{
    if (var.fault_host_pore_volume)
        for (int e = 0; e < var.nelem; ++e)
            (*var.fault_host_pore_volume)[e] = var.mat->phi0(e)*(*var.volume)[e];
    const auto capacity = fault_pore_capacity(param,var);
    const double bulk = param.mat.fluid_bulk_modulus[0];
    const double rho = param.mat.fluid_rho0[0];
    const bool finite_density = param.control.fluid_mass_option == 1;
    double_vec empty(var.nnode,0);
    for (int e = 0; e < var.nelem; ++e) {
        const double total = var.mat->material_weight_sum(e);
        double unused_pores = 0;
        for (int m = 0; m < param.mat.nmat; ++m) {
            const double weight = total > 0 ? var.mat->material_weight(e,m)/total : double(m == 0);
            unused_pores += weight*param.ic.porosity[m]*(1-param.ic.water_saturation[m]);
        }
        const double share = rho*(*var.volume)[e]*unused_pores/NODES_PER_ELEM;
        for (int j = 0; j < NODES_PER_ELEM; ++j) empty[(*var.connectivity)[e][j]] += share;
    }
    for (int n = 0; n < var.nnode; ++n) {
        double &p = (*var.ppressure)[n];
        if (capacity[n].at_zero == 0 || empty[n] > 0) p = 0;
        if (!(p >= 0 && std::isfinite(p)))
            die(EXIT_CONFIG_VALUE,"Fault wetting requires nonnegative initial gauge water pressure.");
        const double mass = fault_saturated_mass(capacity[n],p,bulk,finite_density)
            - std::min(empty[n],capacity[n].at_zero);
        if (!(mass >= 0 && std::isfinite(mass)))
            die(EXIT_CONFIG_VALUE,"Invalid initial mass in fault wetting.");
        (*var.fault_water_mass)[n] = mass;
    }
}

void validate_saved_fault_wetting(const Param &param, const Variables &var)
{
    const auto capacity = fault_pore_capacity(param,var);
    const double bulk = param.mat.fluid_bulk_modulus[0];
    const bool finite_density = param.control.fluid_mass_option == 1;
    for (int n = 0; n < var.nnode; ++n) {
        const double mass = (*var.fault_water_mass)[n], p = (*var.ppressure)[n];
        if (!(p >= 0 && std::isfinite(p) && std::isfinite((*var.dppressure)[n])) ||
            (capacity[n].storage(bulk,finite_density) == 0 && mass != 0))
            die(EXIT_IO_RESTART,"Invalid water state in fault wetting checkpoint.");
        const double expected = fault_pressure(mass,capacity[n],bulk,finite_density);
        if (std::fabs(p-expected) > 32*std::numeric_limits<double>::epsilon()*std::max(bulk,p))
            die(EXIT_IO_RESTART,"Saved fault pressure and water mass disagree.");
    }
}

// P1 stiffness gives one antisymmetric flux per pair. Fixed geometry and
// material composition let each step reuse the unit-permeability stencil.
void HydraulicStep::prepare_wetting_edges(const Variables &var)
{
    wetting_edges.clear();
    wetting_edge_terms.clear();
    std::map<std::pair<int,int>,std::vector<WettingEdgeTerm>> stiffness;
    for (int e = 0; e < var.nelem; ++e) {
        double g[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var,e,g);
        const auto conn = (*var.connectivity)[e];
        const auto &tensor = var.mat->permeability_shape_at(e);
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            double gradient[NDIMS], projected[NDIMS];
            for (int d = 0; d < NDIMS; ++d) gradient[d] = g[d][i];
            tensor.apply(gradient,-(*var.volume)[e],projected);
            for (int j = i+1; j < NODES_PER_ELEM; ++j) {
                double value = 0;
                for (int d = 0; d < NDIMS; ++d) value += projected[d]*g[d][j];
                if (value != 0)
                    stiffness[std::minmax(conn[i],conn[j])].push_back({e,value});
            }
        }
    }
    wetting_edges.reserve(stiffness.size());
    for (const auto &edge : stiffness) {
        wetting_edge_terms.insert(wetting_edge_terms.end(),edge.second.begin(),edge.second.end());
        wetting_edges.push_back({edge.first.first,edge.first.second,0,wetting_edge_terms.size()});
    }
}

void HydraulicStep::advance_wetting(const Param &param, Variables &var)
{
    int_vec previously_open(var.nelem);
    std::vector<VentedPoreState> initial(var.nelem), final(var.nelem);
    double_vec closing_porosity(var.nelem), permeability(var.nelem), host_change;
    if (var.fault_host_pore_volume) host_change.resize(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        const double factor = param.control.porosity_evolution_option == 1
            ? vented_pore_strain_factor(wetting_initial_strain[e])
            : vented_pore_strain_factor(param,var,e);
        initial[e] = vented_pore_state(param,var,e,factor);
        closing_porosity[e] = fault_created_porosity(param,var,e,initial[e]);
        const double extra = var.plastic_pore_content ? (*var.plastic_pore_content)[e] : 0.;
        const double existing = var.fault_host_pore_volume
            ? (*var.fault_host_pore_volume)[e]/wetting_initial_volume[e] : var.mat->phi0(e)+extra;
        previously_open[e] = existing+closing_porosity[e] > 0.;
        if (var.fault_host_pore_volume) host_change[e] = extra;
    }
    update_porosity(param,var);
    int_vec closing_elements;
    for (int e = 0; e < var.nelem; ++e) {
        final[e] = vented_pore_state(param,var,e);
        const double current_created = fault_created_porosity(param,var,e,final[e]);
        if (var.fault_new_geometry_offset && param.control.porosity_evolution_option == 2 &&
            !hydraulic_element(*var.mat,e) && current_created == 0. &&
            (*var.pore_plastic_increment)[e] < 0.) {
            (*var.pore_dilation)[e] = 0.;
            (*var.fault_new_geometry_offset)[e] = 0.;
            final[e] = vented_pore_state(param,var,e);
        }
        if (var.fault_host_pore_volume) {
            const double old_volume = wetting_initial_volume[e];
            const double new_volume = (*var.volume)[e];
            const double extra = var.plastic_pore_content ? (*var.plastic_pore_content)[e] : 0.;
            const double strain = trace((*var.strain)[e])-wetting_initial_strain[e];
            double &host = (*var.fault_host_pore_volume)[e];
            const double next = host+old_volume*(fault_host_biot_coefficient(param,var,e)*strain+
                                                 (extra-host_change[e]));
            host_change[e] = next-host;
            host = next;
            closing_porosity[e] *= old_volume/new_volume;
        }
        closing_porosity[e] = std::max(0.,closing_porosity[e]-current_created);
        permeability[e] = fault_permeability_at(param,var,e,final[e]);
        if (fault_permeability_at(param,var,e,initial[e]) > permeability[e]) closing_elements.push_back(e);
    }
    auto &mass = *var.fault_water_mass;
    auto &pressure = *var.ppressure;
    auto &pending = *var.dppressure;
    pending = pressure;
    const auto capacity = fault_pore_capacity(param,var,&wetting_initial_strain,&closing_porosity,
                                             var.fault_host_pore_volume ? &host_change : nullptr);
    const double bulk = param.mat.fluid_bulk_modulus[0];
    const bool finite_density = param.control.fluid_mass_option == 1;
    const double rho = param.mat.fluid_rho0[0], mu = param.mat.fluid_visc[0];
    const long double initial_mass = std::accumulate(mass.begin(),mass.end(),0.0L);

    if (wetting_edges.empty() || param.control.has_moving_mesh) prepare_wetting_edges(var);
    const auto update_conductance = [&](double remaining_fraction) {
        for (int e : closing_elements) {
            const auto interpolate = [remaining_fraction](double a, double b) {
                return b+remaining_fraction*(a-b);
            };
            const auto &a = initial[e], &b = final[e];
            const VentedPoreState state = {interpolate(a.strain_factor,b.strain_factor),
                                           interpolate(a.plastic_strain,b.plastic_strain),
                                           interpolate(a.porous_correction,b.porous_correction),
                                           b.host_offset,b.new_offset};
            permeability[e] = fault_permeability_at(param,var,e,state);
        }
        std::size_t k = 0;
        for (auto &edge : wetting_edges) {
            double conductance = 0, norm = 0;
            for (; k < edge.end; ++k) {
                const auto &term = wetting_edge_terms[k];
                const double value = term.unit_conductance*permeability[term.element];
                conductance += value;
                norm += std::fabs(value);
            }
            // Symmetric edge diffusion gives a monotone low-order flux on a moving mesh.
            if (!std::isfinite(conductance) ||
                (!param.control.has_moving_mesh && conductance < -32*std::numeric_limits<double>::epsilon()*norm))
                die(EXIT_CONFIG_VALUE,"Fault wetting requires finite, monotone Darcy edge conductances.");
            edge.conductance = std::max(0.,conductance);
        }
    };
    update_conductance(1.);
    const auto faces = pressure_faces(param.bc);
    const auto tags = wetting_boundary_tags(param,var,permeability);
    double_vec mass_roundoff(param.control.has_moving_mesh ? var.nnode : 0,0.);

    // Newly opened pores enter at the start of transport. Existing pores
    // deform and shrinking openings lose capacity throughout the interval.
    double_vec storage_lower_bound(var.nnode);
    for (int n = 0; n < var.nnode; ++n) {
        auto minimum = capacity[n];
        minimum.at_zero -= std::max(0.,minimum.volume_change);
        storage_lower_bound[n] = minimum.storage(bulk,finite_density);
    }

    long double supplied = 0;
    const auto equilibrate = [&](double offset) {
        const auto values = hydraulic_boundary_values(param,var,offset,offset);
        const double remaining_fraction = -offset/interval;
        for (int n = 0; n < var.nnode; ++n) {
            const int side = pressure_boundary(n,var,faces,tags.data());
            auto current = capacity[n];
            current.at_zero -= remaining_fraction*current.volume_change;
            current.fluid_slope += remaining_fraction*current.closing_mass/bulk;
            // A closing pore can have zero storage at the end of the step.
            // Its explicit flux uses the pressure slope at the current substep.
            if (current.closing_mass > 0.)
                storage_lower_bound[n] = current.storage(bulk,finite_density);
            double p = 0.;
            const double z = (*var.coord)[n][NDIMS-1];
            if (prescribed_pressure(faces,side,values,z,p)) {
                for (int s = 0; s < nbdrytypes_hydro; ++s) {
                    double other = 0.;
                    if ((tags[n] & (1U << s)) && prescribed_pressure(faces,s,values,z,other) && other != p)
                        die(EXIT_CONFIG_VALUE,"Conflicting fault wetting pressures at a boundary node.");
                }
                const double fixed_mass = fault_saturated_mass(current,p,bulk,finite_density);
                if (!(p >= 0 && std::isfinite(fixed_mass)))
                    die(EXIT_CONFIG_VALUE,"Fault wetting requires finite, nonnegative prescribed water pressure.");
                supplied += static_cast<long double>(fixed_mass)-mass[n];
                mass[n] = fixed_mass;
                if (!mass_roundoff.empty()) mass_roundoff[n] = 0.;
                if (current.storage(bulk,finite_density) == 0.) p = 0.;
            } else {
                p = fault_pressure(mass[n],current,bulk,finite_density);
            }
            pressure[n] = p;
        }
    };

    double_vec rate(var.nnode), row(var.nnode);
    double_vec edge_flux(param.control.has_moving_mesh ? wetting_edges.size() : 0,0.);
    double elapsed = 0;
    std::uint64_t substeps = 0;
    equilibrate(-interval);
    while (elapsed < interval) {
        std::fill(rate.begin(),rate.end(),0);
        std::fill(row.begin(),row.end(),0);
        std::fill(edge_flux.begin(),edge_flux.end(),0.);
        for (std::size_t k = 0; k < wetting_edges.size(); ++k) {
            const auto &edge = wetting_edges[k];
            if (edge.conductance == 0) continue;
            const int a = edge.a, b = edge.b;
            const double dp = pressure[a]-pressure[b];
            if (dp == 0 && (storage_lower_bound[a] == 0 || storage_lower_bound[b] == 0)) continue;
            // Any donor at positive pressure is fully saturated.
            const double concentration = fault_density_ratio(std::max(pressure[a],pressure[b]),bulk,finite_density);
            const double mobility = rho*edge.conductance/mu;
            const double flux = mobility*concentration*dp;
            if (!edge_flux.empty()) {
                edge_flux[k] = flux;
            } else {
                rate[a] -= flux;
                rate[b] += flux;
            }
            const double tangent = mobility*concentration*(1+std::fabs(dp)/bulk);
            row[a] += tangent;
            row[b] += tangent;
        }
        const double remaining = interval-elapsed;
        double dt = remaining;
        for (int n = 0; n < var.nnode; ++n)
            if (row[n] > 0) dt = std::min(dt,0.45*storage_lower_bound[n]/row[n]);
        if (!(dt > 0 && elapsed+dt > elapsed))
            die(EXIT_RUNTIME_NAN,"Fault wetting substep is too small to advance time.");
        if (!edge_flux.empty()) {
            const auto add_mass = [&](int n, double amount) {
                const double change = amount-mass_roundoff[n];
                const double updated = mass[n]+change;
                mass_roundoff[n] = (updated-mass[n])-change;
                mass[n] = updated;
            };
            // Use the same rounded mass transfer on both sides of each edge.
            for (std::size_t k = 0; k < wetting_edges.size(); ++k) {
                const double amount = dt*edge_flux[k];
                if (amount == 0.) continue;
                add_mass(wetting_edges[k].a,-amount);
                add_mass(wetting_edges[k].b, amount);
            }
        } else {
            for (int n = 0; n < var.nnode; ++n) mass[n] += dt*rate[n];
        }
        elapsed = dt == remaining ? interval : elapsed+dt;
        equilibrate(elapsed-interval);
        if (!closing_elements.empty() && elapsed < interval)
            update_conductance((interval-elapsed)/interval);
        if (++substeps > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
            die(EXIT_RUNTIME_RESOURCE,"Fault wetting needs too many hydraulic substeps.");
    }
    wetting_pressure_increment.assign(var.nelem, 0.);
    // Only open cells carry water pressure, even when their nodes are shared
    // with other open cells. A closed cell releases its previous pressure load.
    for (int e = 0; e < var.nelem; ++e) {
        const bool open = fault_porosity(param,var,e) > 0.;
        if (!open && !previously_open[e]) continue;
        const auto conn = (*var.connectivity)[e];
        double dp = 0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = conn[j];
            dp += ((previously_open[e] ? pending[n] : 0.)-(open ? pressure[n] : 0.))/NODES_PER_ELEM;
        }
        wetting_pressure_increment[e] = dp;
    }
    for (int n = 0; n < var.nnode; ++n) pending[n] -= pressure[n];
    const long double change = std::accumulate(mass.begin(),mass.end(),-initial_mass);
    (*var.fluid_balance)[0] = static_cast<double>(change);
    (*var.fluid_balance)[3] = static_cast<double>(supplied);
    (*var.fluid_balance)[4] = static_cast<double>(change-supplied);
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
    double mobility_volume, source, thermal, recovery, exchange, matrix_capacity;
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
        // Use the same pore weights here and in advance_content().
        double pores = 0;
        for (int m = 0; m < var.mat->nmat; ++m)
            pores += var.mat->pore_weight(e, m);
        tr[pore_slot] = pores > 0 ? volume * var.mat->phi(e) / (NODES_PER_ELEM * pores) : 0;
        if (var.mat->saturation_weighted_storage)
            tr[fluid_slot] = pores > 0 ? volume * hydraulic_fluid_storage(*var.mat, e) / (NODES_PER_ELEM * pores) : 0;
    }
    coef.head = hydraulic_head(param, var, e);
    coef.exchange = var.matrix_pressure ? var.mat->exchange(e) : 0;
    coef.matrix_capacity = var.matrix_pressure ? var.mat->matrix_capacity(e) : 0;
    const double loss = var.pore_recovery
        ? (alpha-var.mat->phi(e))*std::expm1((*var.pore_recovery)[e]) : 0;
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

static void pressure_step(const Param &param, const Variables &var, double_vec &ppressure,
                          double_vec &dppressure, double_vec &tdot, elem_cache &tmp_result,
                          const tensor_t &stress, const double_vec &old_mean_stress,
                          double dt, double start, double stop, PressureFaces faces,
                          const PressureElement *prepared, const uint *porous_tags,
                          const std::vector<FluxFacet> &facets, double *law_table)
{
    PROFILE_RANGE(__FUNCTION__);

    double source = 0, exchanged = 0;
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
                    ? node_relative_permeability(var.mat->saturation_law(m), ppressure[n],
                                                 se_table ? se_table + i : nullptr)
                    : 1;
            }
        }
    }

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
            const double kr = table_relative_permeability(*var.mat, e, conn,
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
        if (param.control.has_thermal_pressurization && var.old_temperature) pe -= coef.thermal;
        if (var.pore_recovery) pe -= coef.recovery;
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
    const auto boundary_value = hydraulic_boundary_values(param, var, start, stop);
    #pragma acc wait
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
    double stored = exchanged, wells = 0, boundary = -prescribed_flux;
    int invalid = 0, bad_source_storage = 0;

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, tdot, ppressure, dppressure, tmp_result) \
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
        dppressure[n] += increment;
        stored += change;
        if (has_wells) wells -= well_rate * dt;
        if (has_points) wells -= point_rate*dt;
        if (side >= 0) boundary += change + tdot[n]*dt;

    }

    #pragma acc wait
    if (bad_source_storage)
        die(EXIT_RUNTIME_LOOKUP, "A fluid source reaches a node with invalid hydraulic storage.");
    if ((has_partial_saturation || boundary_value.hydrostatic) && mpi_any(var, invalid))
        die_together(EXIT_RUNTIME_NAN, "Invalid hydraulic content update or hydrostatic face pressure.");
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
    const double nodal = nodal_step_limit(var, work, *var.hmass, limit);
    if (!var.mat->saturation_weighted_storage) return nodal;
    // The content slope of a node is at least its hmass times the smallest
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
    if (param.control.hydraulic_dt_multiplier > 1 && param.debug.dt && mpi_reports(var))
        std::printf("  Hydraulic substeps at step %d: %d\n", var.steps, steps);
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

// Water mass, solid mass and solid heat capacity in the remap inventory.
constexpr std::array<int,3> physical_inventory_channels = {0,2,3};

struct CompensatedSum {
    double sum = 0, correction = 0;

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
                      fluid_geometry_motion };
static_assert(fluid_geometry_motion < 3*NODES_PER_ELEM, "the element scratch holds every fluid reference slot");

double effective_fluid_volume(const Param &param, const Variables &var, int e)
{
    return (*var.volume)[e]*(param.control.has_moving_mesh ? 1 : std::exp(trace((*var.strain)[e])));
}

#pragma acc routine seq
bool valid_fluid(const MatProps &mat, int e, const FluidState &state)
{
    if (!hydraulic_element(mat,e)) return state.porosity == 0. && state.water_fraction == 0.;
    return biot_porosity_valid(mat,e,state.porosity) &&
           state.water_fraction >= 0 && std::isfinite(state.water_fraction) &&
           state.density > 0 && std::isfinite(state.density) && state.pressure_slope >= 0 &&
           std::isfinite(state.pressure_slope) && std::isfinite(state.temperature_slope);
}

FluidState remap_fluid_state(const Variables &var, int e, int n, double p, double t)
{
    const auto state = nodal_fluid_state(var,e,n,p,t);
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
    const int e = var.support.patch(n)[0];
    const double t = volume_rate > 0 && !source.param.fluid_point_sources.temperature.empty() ?
        source.param.fluid_point_sources.temperature[point] : (*var.temperature)[n];
    const double rate = volume_rate*fluid_density(*var.mat,e,(*var.ppressure)[n],t,
                                                 var.fluid_reference_temperature);
    source.mass[n] += source.bound ? std::fabs(rate) : rate;
    const double heat = var.mat->cp_fluid(e)*t*rate;
    source.heat[n] += source.bound ? std::fabs(heat) : heat;
}

} // namespace

namespace {
// Fluid mass of node n's patch at pressure p and temperature t, with its
// pressure and (optional) temperature slopes, or NaN for an invalid state.
// Fraction scales the element's accepted volume and pore-structure changes.
template <class Reference>
double patch_fluid_content(const Variables &var, const Reference &reference, int n, double p,
                           double t, double fraction, double &slope, double *thermal_slope)
{
    double value = 0;
    slope = 0;
    if (thermal_slope) *thermal_slope = 0;
    const int *patch = var.support.patch(n);
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k];
        if (!hydraulic_element(*var.mat,e)) continue;
        const auto r = reference[e];
        const auto state = fluid_state(*var.mat,e,p,t,var.fluid_reference_temperature,r[fluid_phi],
            r[fluid_pressure],r[fluid_temperature],fraction*r[fluid_pore_motion],fraction*r[fluid_recovery]);
        if (!valid_fluid(*var.mat,e,state)) return std::numeric_limits<double>::quiet_NaN();
        const double weight = r[fluid_volume]*std::exp(fraction*r[fluid_log_volume])/NODES_PER_ELEM;
        value += weight*state.density*state.water_fraction;
        slope += weight*state.pressure_slope;
        if (thermal_slope) *thermal_slope += weight*state.temperature_slope;
    }
    return value;
}

// FluidReference rows of the current state, without volume or recovery change.
struct CurrentReference
{
    const Param &param;
    const Variables &var;
    std::array<double,fluid_pore_motion+1> operator[](int e) const
    {
        double p, t; fluid_means(var,e,p,t);
        return {var.mat->phi(e),p,t,effective_fluid_volume(param,var,e),0,0,0,0};
    }
};

double current_fluid_content(const Param &param, const Variables &var, int n, double pressure,
                             double temperature, double &mp, double &mt)
{
    return patch_fluid_content(var,CurrentReference{param,var},n,pressure,temperature,0,mp,&mt);
}

#pragma acc routine seq
template <class Reference>
double invert_patch_fluid_mass(const Variables &var, const Reference &reference, int n, double fraction,
                               double value, double guess, double t, double reference_pressure,
                               double reference_mass, double lag)
{
    const int *patch = var.support.patch(n);
    int first = -1;
    for (int k = 0; k < var.support.size(n) && first < 0; ++k)
        if (hydraulic_element(*var.mat,patch[k])) first = patch[k];
    if (first < 0)
        return value == 0. ? 0. : std::numeric_limits<double>::quiet_NaN();
    const double beta = var.mat->beta_fluid(first);
    // Keep exp itself normal as well as the resulting density. Some math
    // runtimes flush a subnormal exponential before multiplication by rho0.
    const double exponent_floor = std::log(std::numeric_limits<double>::min())+std::log(16.0)-
        std::min(0.0,std::log(var.mat->rho_fluid_reference(first)));
    double lower = (exponent_floor+
        var.mat->alpha_fluid(first)*(t-var.fluid_reference_temperature))/beta;
    const double roundoff = 64*std::numeric_limits<double>::epsilon();
    for (int k = 0; k < var.support.size(n); ++k) {
        const int e = patch[k];
        const auto r = reference[e];
        const double alpha = var.mat->alpha_biot(e), beta_s = var.mat->beta_mineral(e);
        const double gap = alpha-r[fluid_phi];
        // With incompressible grains, pressure cannot change pore volume.
        if (gap > 0 && beta_s > 0) {
            const double pore_limit = std::log(gap/alpha) - fraction*r[fluid_pore_motion] +
                fraction*r[fluid_recovery] + var.mat->alpha_solid(e)*(t-r[fluid_temperature]);
            lower = std::max(lower, r[fluid_pressure]+(pore_limit+roundoff)/beta_s);
        }
    }
    lower += roundoff*std::max(1.0,std::fabs(lower));
    auto residual = [&](double p, double &slope) {
        const double m = patch_fluid_content(var,reference,n,p,t,fraction,slope,nullptr);
        slope += lag;
        return m+lag*(p-reference_pressure)-value;
    };
    double slope, f = residual(lower,slope);
    const double tolerance = roundoff*std::max(std::fabs(value),reference_mass);
    if (!std::isfinite(f) || f > tolerance) return std::numeric_limits<double>::quiet_NaN();
    double upper = std::max(reference_pressure,lower+std::max(1e4,1e-3/beta));
    for (int i = 0; i < 100; ++i) {
        f = residual(upper,slope);
        if (!std::isfinite(f) || f >= 0) break;
        upper = lower+2*(upper-lower);
        if (i == 99) return std::numeric_limits<double>::quiet_NaN();
    }
    double p = std::max(lower,std::min(upper,guess));
    for (int i = 0; i < 100; ++i) {
        f = residual(p,slope);
        if (std::isfinite(f) && std::fabs(f) <= tolerance) return p;
        if (!std::isfinite(f) || f > 0) upper = p;
        else lower = p;
        const double next = p-f/slope;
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

double nodal_fluid_mass(const Param &param, const Variables &var, int n)
{
    double mp, mt;
    const double mass = current_fluid_content(param,var,n,(*var.ppressure)[n],(*var.temperature)[n],mp,mt);
    if (!(mass >= 0 && std::isfinite(mass))) die(EXIT_RUNTIME_NAN,"Invalid fluid mass.");
    return mass;
}

void initialize_fluid_content(const Param &param, Variables &var)
{
    if (!var.fluid_split) return;
    #pragma acc wait
    for (int n = 0; n < var.nnode; ++n) {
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
        (*var.fluid_split)[n] = 0;
        (*var.pending_temperature)[n] = 0;
    }
}

double_vec hydraulic_reference(const Param &param)
{
    // These quantities define the saved mass/energy representation. Changing
    // a boundary, permeability or timestep must not redefine that inventory.
    double_vec law = {double(param.mat.nmat),double(param.control.has_moving_mesh),
        double(param.control.has_thermal_pressurization),param.mat.fluid_rho0[0],
        param.mat.fluid_bulk_modulus[0],param.mat.fluid_alpha[0],param.mat.fluid_heat_capacity[0],
        double(param.control.has_PT)};
    const auto &retention = param.mat.pore_saturation_option;
    const bool partial = std::any_of(retention.begin(),retention.end(),[](int model) { return model != 0; });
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
    return patch_fluid_content(var,reference,n,p,t,fraction,slope,thermal_slope);
}

void HydraulicStep::begin(const Param &param, const Variables &var)
{
    if (var.fault_water_mass) {
        interval = var.dt;
        wetting_initial_strain.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e)
            wetting_initial_strain[e] = trace((*var.strain)[e]);
        if (param.control.has_moving_mesh) {
            wetting_initial_volume = *var.volume;
            initial_velocity.resize(var.nnode,false);
            std::copy(var.vel->begin(),var.vel->end(),initial_velocity.begin());
        }
        return;
    }
    if (!var.fluid_split) return;
    #pragma acc wait
    interval = var.dt;
    pressure = *var.ppressure;
    temperature = *var.temperature;
    initial_split = *var.fluid_split;
    if (!param.control.has_PT && param.control.has_moving_mesh) {
        initial_velocity.resize(var.nnode,false);
        std::copy(var.vel->begin(),var.vel->end(),initial_velocity.begin());
    }
    if (reference.size() != static_cast<std::size_t>(var.nelem)) {
        reference.resize(var.nelem);
        transport.resize(var.nelem);
        heat_transport.resize(var.nelem);
    }
    for (int e = 0; e < var.nelem; ++e) {
        double p, t; fluid_means(var,e,p,t);
        auto r = reference[e];
        r[fluid_phi] = var.mat->phi(e);
        r[fluid_pressure] = p;
        r[fluid_temperature] = t;
        r[fluid_volume] = effective_fluid_volume(param,var,e);
        r[fluid_log_volume] = 0;
        r[fluid_pore_strain] = (*var.pore_strain)[e];
        r[fluid_recovery] = var.pore_recovery ? (*var.pore_recovery)[e] : 0;
        r[fluid_pore_motion] = 0;
    }
    initial_mass.resize(var.nnode);
    initial_energy.resize(var.nnode);
    lag.assign(var.nnode,0);
    for (int n = 0; n < var.nnode; ++n) {
        double slope;
        initial_mass[n] = content(param,var,n,pressure[n],temperature[n],0,slope);
        initial_energy[n] = ((*var.solid_capacity)[n]+var.mat->cp_fluid(0)*initial_mass[n])*temperature[n];
        if (!(initial_mass[n] >= 0 && std::isfinite(initial_mass[n]) && temperature[n] > 0))
            die(EXIT_RUNTIME_NAN,"Invalid finite-density physical-start state.");
        if (!param.control.has_PT) continue;
        const int *patch = var.support.patch(n);
        for (int k = 0; k < var.support.size(n); ++k) {
            const int e = patch[k];
            const double alpha = var.mat->alpha_biot(e);
            lag[n] += reference[e][fluid_volume]/NODES_PER_ELEM*
                fluid_density(*var.mat,e,pressure[n],temperature[n],var.fluid_reference_temperature)*
                alpha*alpha*hydraulic_mean_stress_compliance(*var.mat,e);
        }
    }
}

#pragma acc routine seq
double HydraulicStep::invert(const Param &param, const Variables &var, int n, double fraction,
                             double value, double guess, double t) const
{
    return invert_patch_fluid_mass(var,reference,n,fraction,value,guess,t,pressure[n],initial_mass[n],lag[n]);
}

void HydraulicStep::advance(const Param &param, Variables &var)
{
    if (var.fault_water_mass) {
        advance_wetting(param,var);
        return;
    }
    if (!var.fluid_split) return;
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    #pragma acc wait
    var.fluid_pressure_consumed = false;
    if (pressure.size() != static_cast<std::size_t>(var.nnode) || reference.size() != static_cast<std::size_t>(var.nelem))
        die(EXIT_INTERNAL_ASSERT,"Finite-density physical step requires fixed topology until transport accepts.");
    double deformation = 0;
    if (var.pore_geometry_strain) initial_geometry_strain = *var.pore_geometry_strain;
    for (int e = 0; e < var.nelem; ++e) {
        auto r = reference[e];
        r[fluid_log_volume] = std::log(effective_fluid_volume(param,var,e)/r[fluid_volume]);
        r[fluid_pore_motion] = r[fluid_log_volume];
        if (var.pore_geometry_strain) r[fluid_geometry_motion] = (*var.pore_plastic_increment)[e];
        if (var.pending_plastic_pore_content) {
            const double plastic = (*var.pending_plastic_pore_content)[e];
            if (plastic != 0) {
                // Apply the extra plastic pore volume at frozen p and T. Express it
                // as a strain so transport and the saved porosity use the same law.
                const double gap = (var.mat->alpha_biot(e)-r[fluid_phi]) *
                                   std::exp(r[fluid_recovery]-r[fluid_pore_motion]);
                const double increment = plastic_pore_strain_increment(gap,plastic);
                if (!std::isfinite(increment))
                    die(EXIT_RUNTIME_NAN,"Plastic pore volume leaves the Biot porosity range.");
                r[fluid_pore_motion] += increment;
                if (var.pore_geometry_strain) {
                    const double geometric_gap = (var.mat->alpha_biot(e)-var.mat->geometric_porosity(e)) *
                        std::exp(r[fluid_recovery]-r[fluid_geometry_motion]);
                    r[fluid_geometry_motion] += plastic_pore_strain_increment(geometric_gap,plastic);
                    if (!std::isfinite(r[fluid_geometry_motion]))
                        die(EXIT_RUNTIME_NAN,"Plastic pore volume leaves the Biot geometry range.");
                }
            }
        }
        deformation = std::max(deformation,std::max(std::fabs(r[fluid_log_volume]),
                                                   std::fabs(r[fluid_pore_motion]))+r[fluid_recovery]);
    }
    mass = target = initial_mass;
    target_roundoff.assign(var.nnode, 0.);
    energy = initial_energy;
    const bool thermal = has_temperature_transport(param);
    const double cf = var.mat->cp_fluid(0);
    if (thermal) {
        double_vec solid_weight(var.nelem);
        for (int e = 0; e < var.nelem; ++e)
            solid_weight[e] = reference[e][fluid_volume] * (1-reference[e][fluid_phi]) *
                              var.mat->rho(e) / NODES_PER_ELEM;
        internal_heat.assign(var.nnode,0);
        for (int n = 0; n < var.nnode; ++n) {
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
    for (double_vec *work : {&rate,&row,&outgoing,&boundary_rate,&source_rate,&candidate,&candidate_mass,
                            &energy_rate,&heat_row,&heat_source,&source_heat,&boundary_heat,
                            &candidate_temperature,&candidate_energy})
        work->resize(var.nnode);
    struct TransportGeometry {
        double grad[NDIMS][NODES_PER_ELEM];
        double row[NODES_PER_ELEM] = {};
    };
    std::vector<TransportGeometry> geometry(var.nelem);
    constexpr int pairs = NODES_PER_ELEM*(NODES_PER_ELEM-1)/2;
    std::vector<std::array<double,pairs>> conduction(param.control.has_thermal_diffusion ? var.nelem : 0);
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
                    conduction[e][j*(j-1)/2+i] = conductance;
                }
            }
        }
    }
    const auto *element_geometry = geometry.data();
    const auto *conductance_rows = conduction.empty() ? nullptr : conduction.data();
    auto *const step = this;
    double elapsed = 0, boundary = 0, extraction = 0;
    double supplied_heat = 0, well_heat = 0, carried_heat = 0, thermal_reaction = 0;
    std::uint64_t steps = 0;
    while (elapsed < interval) {
        const double fraction = elapsed/interval, time = elapsed-interval;
#ifndef ACC
        #pragma omp parallel for default(none) shared(param,var) \
            firstprivate(element_geometry,conductance_rows,step,thermal,cf) if(var.nelem >= 256)
#endif
        #pragma acc parallel loop gang vector deviceptr(element_geometry,conductance_rows) copyin(step[0:1]) \
            firstprivate(thermal,cf) if(des_acc_offload_enabled() && var.nelem >= 256)
        for (int e = 0; e < var.nelem; ++e) {
            const auto &g = element_geometry[e].grad;
            double q[NDIMS], rho[NODES_PER_ELEM], max_rho = 0, mean_rho = 0;
            const auto conn = (*var.connectivity)[e];
            auto work = step->transport[e];
            auto heat = step->heat_transport[e];
            work = 0.;
            if (thermal) heat = 0.;
            const bool porous = hydraulic_element(*var.mat,e);
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                rho[i] = porous ? nodal_fluid_density(var,e,conn[i]) : 0.;
                max_rho = std::max(max_rho,rho[i]);
                mean_rho += rho[i]/NODES_PER_ELEM;
            }
            const double mobility = hydraulic_mobility(*var.mat,e);
            hydraulic_flux(param,var,e,g,mobility,mean_rho,q);
            double gravity_drive[NDIMS] = {}, gravity_velocity[NDIMS];
            gravity_drive[NDIMS-1] = mean_rho*param.control.gravity;
            var.mat->permeability_shape_at(e).apply(gravity_drive, -mobility, gravity_velocity);
            const double volume = (*var.volume)[e], beta = var.mat->beta_fluid(e);
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                work[NODES_PER_ELEM+i] += max_rho*mobility*volume*element_geometry[e].row[i];
                for (int j = i+1; j < NODES_PER_ELEM; ++j) {
                    double flux = 0, gravity_flux = 0;
                    for (int d = 0; d < NDIMS; ++d) {
                        const double face = -volume/NODES_PER_ELEM*(g[d][i]-g[d][j]);
                        flux += face*q[d];
                        gravity_flux += face*gravity_velocity[d];
                    }
                    flux *= flux >= 0 ? rho[i] : rho[j];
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
                        heat[i] += heat_flux; heat[j] -= heat_flux;
                        const double heat_bound = cf*std::fabs(flux)*(1+std::fabs(var.mat->alpha_fluid(e))*std::max(ti,tj))+
                                                  2*std::fabs(conductance);
                        heat[NODES_PER_ELEM+i] += heat_bound;
                        heat[NODES_PER_ELEM+j] += heat_bound;
                    }
                }
            }
        }
        const double end = 0;
        const bool wells = param.bc.num_wells > 0, points = param.fluid_point_sources.enabled;
        const double well_peak = wells ? period_peak(param.bc.well_period_time,param.bc.well_period_ratio,var.time,time,end) : 0;
        std::fill(source_rate.begin(),source_rate.end(),0.0);
        std::fill(source_heat.begin(),source_heat.end(),0.0);
        if (points) {
            FluidSource source{param,var,source_rate,source_heat,true};
            deposit_point_sources(param.fluid_point_sources,var.fluid_points,var,var.time,time,end,fluid_point_source,&source,nullptr,true);
        }
        double limit = deformation > .05 ? interval*.05/deformation : interval;
        int invalid_coefficients = 0, invalid_capacity = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(param,var) \
            firstprivate(step,fraction,thermal,cf,faces,porous_tags,wells,well_peak) \
            reduction(min:limit) reduction(|:invalid_coefficients,invalid_capacity) if(var.nnode >= 256)
#endif
        #pragma acc parallel loop gang vector firstprivate(fraction,thermal,cf,faces,wells,well_peak) \
            deviceptr(porous_tags) copyin(step[0:1]) reduction(min:limit) \
            reduction(|:invalid_coefficients,invalid_capacity) if(des_acc_offload_enabled() && var.nnode >= 256)
        for (int n = 0; n < var.nnode; ++n) {
            double &rate = step->rate[n], &row = step->row[n], &outgoing = step->outgoing[n];
            double &energy_rate = step->energy_rate[n], &heat_row = step->heat_row[n];
            const double mass = step->mass[n], lag = step->lag[n];
            double slope;
            step->content(param,var,n,(*var.ppressure)[n],(*var.temperature)[n],fraction,slope);
            rate = row = outgoing = 0;
            if (thermal) energy_rate = heat_row = 0;
            const int *patch = var.support.patch(n), *local = var.support.local(n);
            for (int k = 0; k < var.support.size(n); ++k) {
                const auto work = step->transport[patch[k]];
                rate -= work[local[k]];
                row += work[NODES_PER_ELEM+local[k]];
                outgoing += work[2*NODES_PER_ELEM+local[k]];
                if (thermal) {
                    energy_rate -= step->heat_transport[patch[k]][local[k]];
                    heat_row += step->heat_transport[patch[k]][NODES_PER_ELEM+local[k]];
                }
            }
            const int e = patch[0];
            const double density = nodal_fluid_density(var,e,n);
            const double source = density*(wells ? std::fabs((*var.fluid_source)[n])*well_peak : 0)+step->source_rate[n];
            outgoing += source;
            row += var.mat->beta_fluid(e)*source;
            if (!(std::isfinite(rate) && row >= 0 && std::isfinite(row) &&
                  outgoing >= 0 && std::isfinite(outgoing) && slope >= 0 && std::isfinite(slope) &&
                  (slope+lag > 0 || mass == 0))) {
                invalid_coefficients = 1;
                continue;
            }
            // A zero-mass dry tail has no tangent timestep. The accepted mass
            // solve below controls its first wetting increment.
            if (row > 0 && slope+lag > 0) limit = std::min(limit,.5*(slope+lag)/row);
            if (outgoing > 0 && mass > 0) limit = std::min(limit,.5*mass/outgoing);
            if (thermal) {
                const double split = pressure_boundary(n,var,faces,porous_tags) < 0
                    ? lag*((*var.ppressure)[n]-step->pressure[n]) : 0.;
                const double capacity = (*var.solid_capacity)[n]+cf*(mass+split);
                heat_row += cf*source+std::fabs(var.mat->alpha_fluid(e))*step->source_heat[n];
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
        flux_facets(param.bc,var,[&](int side, int e, int, const int *nodes, double area) {
            const double volume_rate = boundary_peak[side]*area/NODES_PER_FACET;
            for (int j = 0; j < NODES_PER_FACET; ++j) {
                const int n = nodes[j];
                const double flux = volume_rate*nodal_fluid_density(var,e,n);
                if (flux > 0 && mass[n] > 0) {
                    double slope; content(param,var,n,(*var.ppressure)[n],(*var.temperature)[n],fraction,slope);
                    limit = std::min({limit,.5*mass[n]/flux,.5*(slope+lag[n])/(var.mat->beta_fluid(e)*flux)});
                }
            }
        });
        double dt = std::min(limit,interval-elapsed), next_fraction = 0;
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
                    for (int n = 0; n < var.nnode; ++n) heat_source[n] += internal_heat[n];
                } else {
                    heat_source = internal_heat;
                }
            }
            std::fill(boundary_rate.begin(),boundary_rate.end(),0.0);
            std::fill(boundary_heat.begin(),boundary_heat.end(),0.0);
            flux_facets(param.bc,var,[&](int side, int e, int, const int *nodes, double area) {
                const double q = boundary_value.value[side]*area/NODES_PER_FACET;
                for (int j = 0; j < NODES_PER_FACET; ++j) {
                    const int n = nodes[j];
                    const double t = (*var.temperature)[n];
                    const double flow = -q*nodal_fluid_density(var,e,n);
                    boundary_rate[n] += flow;
                    boundary_heat[n] += cf*t*flow;
                }
            });
            accepted = true;
#ifndef ACC
            #pragma omp parallel for default(none) shared(param,var) \
                firstprivate(step,cf,thermal,wells,well_ratio,dt,next_fraction,boundary_value,faces,porous_tags) \
                reduction(&&:accepted) if(var.nnode >= 256)
#endif
            #pragma acc parallel loop firstprivate(faces) deviceptr(porous_tags) copyin(step[0:1],boundary_value) \
                reduction(&&:accepted) if(des_acc_offload_enabled() && var.nnode >= 256)
            for (int n = 0; n < var.nnode; ++n) {
                const int e = var.support.patch(n)[0];
                const double t = (*var.temperature)[n];
                const double density = nodal_fluid_density(var,e,n);
                const double well = density*(wells ? well_ratio*(*var.fluid_source)[n] : 0);
                step->source_rate[n] += well;
                step->source_heat[n] += cf*t*well;
                const double change = dt*(step->rate[n]+step->source_rate[n]+step->boundary_rate[n]);
                const double next_target = step->target[n]+(change-step->target_roundoff[n]);
                const double predicted_energy = thermal
                    ? step->energy[n]+dt*(step->energy_rate[n]+step->source_heat[n]+step->boundary_heat[n]+step->heat_source[n])
                    : 0;
                const int side = pressure_boundary(n, var, faces, porous_tags);
                double fixed_t;
                const bool fixed = thermal && prescribed_temperature(param,var,n,fixed_t);
                step->candidate_temperature[n] = fixed ? fixed_t : t;
                step->candidate[n] = (*var.ppressure)[n];
                const double augmented_target = next_target+next_fraction*step->initial_split[n];
                if (side >= 0) {
                    double fixed_p;
                    step->candidate[n] = prescribed_pressure(faces,side,boundary_value,(*var.coord)[n][NDIMS-1],fixed_p) ? fixed_p : step->pressure[n];
                    if (thermal && !fixed) {
                        const double predicted_mass = step->mass[n]+dt*(step->rate[n]+step->source_rate[n]+step->boundary_rate[n]);
                        const double predicted_capacity = (*var.solid_capacity)[n]+cf*predicted_mass;
                        step->candidate_temperature[n] = predicted_capacity > 0 ? predicted_energy/predicted_capacity : -1;
                    }
                } else {
                    if (thermal && !fixed) {
                        // The mass equation fixes M + R. Use that same capacity
                        // in the heat equation and ramp in c_f R_old T_old.
                        const double capacity = (*var.solid_capacity)[n]+cf*augmented_target;
                        const double old_buffer_heat = cf*step->initial_split[n]*step->temperature[n];
                        step->candidate_temperature[n] = capacity > 0.
                            ? (predicted_energy+next_fraction*old_buffer_heat)/capacity : -1.;
                    }
                    const double next_t = step->candidate_temperature[n];
                    if (next_t > 0. && std::isfinite(next_t))
                        step->candidate[n] = step->invert(param,var,n,next_fraction,augmented_target,
                                                          step->candidate[n],next_t);
                    else {
                        accepted = false;
                        continue;
                    }
                }
                double slope;
                step->candidate_mass[n] = step->content(param,var,n,step->candidate[n],step->candidate_temperature[n],next_fraction,slope);
                const double split = side < 0 ? step->lag[n]*(step->candidate[n]-step->pressure[n]) : 0.;
                const double new_t = step->candidate_temperature[n];
                step->candidate_energy[n] = ((*var.solid_capacity)[n]+cf*(step->candidate_mass[n]+split))*new_t;
                if (thermal && side < 0)
                    step->candidate_energy[n] -= next_fraction*cf*step->initial_split[n]*step->temperature[n];
                if (!(std::isfinite(step->candidate[n]) && step->candidate_mass[n] >= 0 && std::isfinite(step->candidate_mass[n]) &&
                      step->candidate_temperature[n] > 0 && std::isfinite(step->candidate_temperature[n]) &&
                      std::isfinite(step->candidate_energy[n]))) accepted = false;
            }
            if (!accepted) dt *= .5;
        }
        if (!accepted) die(EXIT_RUNTIME_NAN,"Finite-density transport leaves its physical state; reduce loading or the physical timestep.");
        for (int n = 0; n < var.nnode; ++n) {
            const double change = dt*(rate[n]+source_rate[n]+boundary_rate[n]);
            CompensatedSum inventory{target[n],target_roundoff[n]};
            inventory.add(change);
            target[n] = inventory.sum;
            target_roundoff[n] = inventory.correction;
            boundary += dt*boundary_rate[n];
            extraction -= dt*source_rate[n];
            const double reaction = pressure_boundary(n, var, faces, porous_tags) >= 0 ? (candidate_mass[n]-mass[n])-change : 0;
            boundary += reaction;
            double accepted_energy = candidate_energy[n];
            if (thermal) {
                const double transported = dt*(energy_rate[n]+source_heat[n]+boundary_heat[n]+heat_source[n]);
                const double reaction_heat = cf*candidate_temperature[n]*reaction;
                supplied_heat += dt*heat_source[n];
                well_heat += dt*source_heat[n];
                carried_heat += dt*boundary_heat[n]+reaction_heat;
                double fixed_t;
                if (prescribed_temperature(param,var,n,fixed_t))
                    thermal_reaction += candidate_energy[n]-energy[n]-transported-reaction_heat;
                else
                    // Carry the integrated target, not each local Newton
                    // residual, through the remaining transport substeps.
                    accepted_energy = energy[n]+transported+reaction_heat;
            }
            mass[n] = candidate_mass[n];
            energy[n] = accepted_energy;
            (*var.ppressure)[n] = candidate[n];
            (*var.temperature)[n] = candidate_temperature[n];
        }
        int invalid_geometry = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) firstprivate(step,next_fraction) \
            reduction(|:invalid_geometry) if(var.nelem >= 256)
#endif
        #pragma acc parallel loop gang vector copyin(step[0:1]) firstprivate(next_fraction) \
            reduction(|:invalid_geometry) if(des_acc_offload_enabled() && var.nelem >= 256)
        for (int e = 0; e < var.nelem; ++e) {
            const auto r = step->reference[e];
            double p, t; fluid_means(var,e,p,t);
            const double pressure_strain = var.mat->beta_mineral(e)*(p-r[fluid_pressure]);
            const double temperature_strain = var.mat->alpha_solid(e)*(t-r[fluid_temperature]);
            (*var.pore_strain)[e] = r[fluid_pore_strain]+next_fraction*(r[fluid_pore_motion]-r[fluid_recovery])+
                pressure_strain-temperature_strain;
            if (var.pore_geometry_strain) {
                (*var.pore_geometry_strain)[e] = step->initial_geometry_strain[e]+
                    next_fraction*(r[fluid_geometry_motion]-r[fluid_recovery])+pressure_strain-temperature_strain;
                if (!biot_porosity_valid(*var.mat,e,var.mat->geometric_porosity(e))) invalid_geometry = 1;
            }
        }
        if (invalid_geometry) die(EXIT_RUNTIME_NAN,"Finite-density geometry leaves the Biot porosity range.");
        elapsed += dt;
        if (++steps > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
            die(EXIT_RUNTIME_RESOURCE,"Finite-density transport needs too many explicit substeps.");
    }
    double stored = 0, buffer = 0, reset = 0, scale = 0;
    if (var.steps == 1 && steps > 1)
        std::printf("    Finite-density transport: %llu substeps in %.17g s\n",
                    static_cast<unsigned long long>(steps),interval);
    for (int n = 0; n < var.nnode; ++n) {
        const bool free = pressure_boundary(n, var, faces, porous_tags) < 0;
        const double next_split = free ? lag[n]*((*var.ppressure)[n]-pressure[n]) : 0;
        if (!free) reset -= initial_split[n];
        (*var.fluid_split)[n] = next_split;
        (*var.dppressure)[n] = pressure[n]-(*var.ppressure)[n];
        (*var.pending_temperature)[n] = (*var.temperature)[n]-temperature[n];
        stored += nodal_fluid_mass(param,var,n)-initial_mass[n];
        buffer += next_split-initial_split[n];
        scale += initial_mass[n];
    }
    for (int e = 0; e < var.nelem; ++e)
        if (var.pore_dilation) update_pore_dilation(param,var,e,reference[e][fluid_recovery]);
    const double residual = stored+buffer+extraction-boundary-reset;
    const double tolerance = 512*std::numeric_limits<double>::epsilon()*scale+
        1e-10*(std::fabs(stored)+std::fabs(buffer)+std::fabs(extraction)+std::fabs(boundary)+std::fabs(reset));
    if (!std::isfinite(residual) || std::fabs(residual) > tolerance)
        die(EXIT_INTERNAL_ASSERT,"Finite-density transport fails its mass constraint.");
    *var.fluid_balance = {stored,buffer,extraction,boundary,reset,residual};
    if (thermal) {
        CompensatedSum change, magnitude, buffer_heat_change, buffer_heat_reset;
        for (int n = 0; n < var.nnode; ++n) {
            const double actual = ((*var.solid_capacity)[n]+cf*nodal_fluid_mass(param,var,n))*(*var.temperature)[n];
            const double old_buffer_heat = cf*initial_split[n]*temperature[n];
            const double new_buffer_heat = cf*(*var.fluid_split)[n]*(*var.temperature)[n];
            change.add(actual-initial_energy[n]);
            buffer_heat_change.add(new_buffer_heat-old_buffer_heat);
            if (pressure_boundary(n,var,faces,porous_tags) >= 0)
                buffer_heat_reset.add(-old_buffer_heat);
            magnitude.add(std::fabs(actual)+std::fabs(initial_energy[n])+
                          std::fabs(old_buffer_heat)+std::fabs(new_buffer_heat));
        }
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
double remap_content(const Param &param, const Variables &var, int e, int n, const RemapCoefficients &coef,
                     bool feedback, double value[2], double *dilatation = nullptr)
{
    const double p = (*var.ppressure)[n];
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
void HydraulicStep::correct_mechanics(const Param &param, Variables &var) const
{
    #pragma acc wait
    var.dt = interval;
    if (param.control.has_moving_mesh)
        std::copy(initial_velocity.begin(),initial_velocity.end(),var.vel->begin());
#ifndef ACC
    const double *wetting = var.fault_water_mass ? wetting_pressure_increment.data() : nullptr;
    #pragma omp parallel for default(none) shared(var, param) firstprivate(wetting)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int e = 0; e < var.nelem; ++e) {
#ifndef ACC
        if (wetting && !hydraulic_stress_element(var,e)) continue;
        double increment = wetting ? wetting[e] :
#else
        double increment =
#endif
            element_pressure<false>(var,e,*var.ppressure,*var.dppressure,true,false).equivalent_increment;
        increment *= var.mat->alpha_biot(e);
        for (int d = 0; d < NDIMS; ++d) (*var.stress)[e][d] += increment;
        const bool plane_strain = NDIMS == 2 && var.mat->is_plane_strain;
        if (plane_strain) (*var.stressyy)[e] += increment;
        if (param.control.is_using_mixed_stress)
            (*var.dpressure)[e] += (NDIMS + plane_strain)*increment;
    }
    var.fluid_pressure_consumed = true;
}

ContentRemap::ContentRemap(const Param &param, const Variables &var) :
    fluid(param.control.has_hydraulic_diffusion && !param.control.porosity_evolution_option && !var.fault_water_mass),
    nonlinear(var.fluid_split != nullptr), wetting(var.fault_host_pore_volume != nullptr)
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
    if (wetting) {
        const double bulk = param.mat.fluid_bulk_modulus[0];
        const bool finite = param.control.fluid_mass_option == 1;
        const auto capacity = fault_pore_capacity(param,var);
        old_wetting_pores.resize(var.nelem,0.);
        old_wetting_density.resize(var.nelem,0.);
        old_pore_fraction.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            const double volume = (*var.volume)[e];
            const auto state = vented_pore_state(param,var,e);
            auto pores = old_wetting_pores[e];
            pores[existing_storage] = (*var.fault_host_pore_volume)[e]/volume;
            pores[new_geometry] = fault_created_porosity(param,var,e,state);
            old_pore_fraction[e] = fault_output_porosity(param,var,e);
            pores[existing_geometry] = old_pore_fraction[e]-pores[new_geometry];
            const auto cell = fault_cell_capacity(param,var,e,trace((*var.strain)[e]),0.,0.);
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const int n = (*var.connectivity)[e][j];
                const double mass = (*var.fault_water_mass)[n];
                if (mass == 0. || cell.storage(bulk,finite) == 0.) continue;
                const double p = (*var.ppressure)[n];
                const double full = fault_saturated_mass(capacity[n],p,bulk,finite);
                if (!(full > 0. && std::isfinite(full)))
                    die(EXIT_RUNTIME_NAN,"Vented remapping requires pore volume for retained water.");
                // Assign the nodal inventory to its pore-bearing cells before projecting it.
                old_wetting_density[e][j] = mass*(fault_saturated_mass(cell,p,bulk,finite)/full)*
                                             (NODES_PER_ELEM/volume);
            }
        }
        old_wetting_mass = std::accumulate(var.fault_water_mass->begin(),var.fault_water_mass->end(),0.0L);
    }
    if (nonlinear || (var.pore_strain && param.mesh.conservative_material_remap)) {
        old_pore_fraction.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) old_pore_fraction[e] = var.mat->phi(e);
    }
    if (nonlinear) {
        const auto volume = lumped_volume(var);
        double_vec split_support, split_weight;
        if (var.mat->has_nonporous_material) {
            split_support.assign(var.nnode,0.);
            split_weight.assign(var.nelem,0.);
            for (int e = 0; e < var.nelem; ++e) {
                if (!hydraulic_element(*var.mat,e)) continue;
                const double lag = hydraulic_fixed_stress_lag(*var.mat,e);
                split_weight[e] = lag*effective_fluid_volume(param,var,e)/(*var.volume)[e];
                const double share = split_weight[e]*(*var.volume)[e]/NODES_PER_ELEM;
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    split_support[(*var.connectivity)[e][j]] += share;
            }
        }
        const bool thermal = has_temperature_transport(param);
        CompensatedSum total_inventory[inventory_channels];
        inventory.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            double p, t; fluid_means(var,e,p,t);
            const double ratio = effective_fluid_volume(param,var,e)/(*var.volume)[e];
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const int n = (*var.connectivity)[e][j];
                const auto state = remap_fluid_state(var,e,n,p,t);
                const double mass = ratio*state.density*state.water_fraction;
                const double solid = (*var.solid_mass)[n]/volume[n], capacity = (*var.solid_capacity)[n]/volume[n];
                const double cf = var.mat->cp_fluid(e), t_node = (*var.temperature)[n];
                // The fixed-stress buffer scales with the mechanical storage of each cell.
                const double split = split_support.empty() ? (*var.fluid_split)[n]/volume[n] :
                    split_support[n] > 0. ? (*var.fluid_split)[n]*(split_weight[e]/split_support[n]) : 0.;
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
    if (var.matrix_pressure) old_matrix_content.resize(var.nelem);
    if (var.mat->has_nonporous_material) old_porous.resize(var.nelem);
    const bool feedback = param.control.has_poroelastic_pressure_feedback;
    if (feedback) old_volumetric_strain.resize(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        const auto coef = remap_coefficients(param,var,e);
        if (!old_porous.empty()) old_porous[e] = hydraulic_element(*var.mat,e);
        if (feedback) old_volumetric_strain[e] = coef.volumetric_strain;
        const double volume = (*var.volume)[e];
        if (!old_matrix_content.empty()) {
            old_matrix_content[e] = var.mat->matrix_capacity(e)*(*var.matrix_pressure)[e];
            matrix_total += volume*old_matrix_content[e];
        }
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
    const bool hydraulic = fluid || nonlinear || wetting;
    const bool transfer_heat = !heat_density.empty();
    const bool transfer_matrix = !old_matrix_content.empty();
    const bool transfer_plastic = var.plastic_pore_content != nullptr;
    if (!hydraulic && !var.porosity && !transfer_heat && !transfer_plastic && !transfer_cells) return;
    #pragma acc wait
    double_vec old_porosity;
    if (var.pore_strain) {
        var.porosity->resize(var.nelem);
    } else if (var.porosity) {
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
    const auto &porosity_donors = old_pore_fraction.empty() ? old_porosity : old_pore_fraction;
    if (!hydraulic && !transfer_porosity && !transfer_heat && !transfer_plastic && !transfer_cells) return;
    const bool transfer_strain = !old_volumetric_strain.empty();
    double_vec old_plastic, old_pending_plastic;
    if (transfer_plastic) {
        old_plastic.swap(*var.plastic_pore_content);
        old_pending_plastic.swap(*var.pending_plastic_pore_content);
        var.plastic_pore_content->resize(var.nelem);
        var.pending_plastic_pore_content->resize(var.nelem);
    }
    const bool mixed = std::find(param.ic.porosity.begin(), param.ic.porosity.end(), 0.0) !=
                       param.ic.porosity.end();
    if (wetting) {
        retained_wetting_pores.resize(var.nelem,0.);
        projected_wetting_mass.assign(var.nnode,0.);
    }
    if (nonlinear) {
        projected.resize(var.nnode,0.0);
        retained_cell_inventory.resize(var.nelem,0.0);
        retained_pore_volume.resize(var.nelem,0.0);
    }
    if (transfer_heat) mapped_heat.assign(var.nelem,0.0);
    if (transfer_matrix) matrix_overlap.resize(var.nelem);
    if (hydraulic) outside.resize(var.nelem,0.0);
    if (fluid) budget.resize(var.nelem);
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
        if ((transfer_porosity || transfer_cells || transfer_heat || transfer_plastic) && covered_volume - volume > 1e-9 * volume)
            die(EXIT_MESH_QUALITY, transfer_porosity ? "Overlapping donor cells in porosity remapping."
                                                    : "Overlapping donor cells in field remapping.");
        const double uncovered = std::max(volume - covered_volume, 0.0);
        if (transfer_matrix) matrix_overlap[e].uncovered_volume = uncovered;
        const auto porosity = transfer_cells ?
            transfer_cells(e, overlaps, covered_volume, uncovered, porosity_donors) : std::nullopt;
        if (porosity && !var.pore_strain) {
            (*var.porosity)[e] = *porosity;
        } else if (transfer_porosity) {
            const double exterior = uncovered > 0 ? initial_porosity(param.ic, (*var.elemmarkers)[e]) : 0;
            (*var.porosity)[e] = project_cell_average(overlaps, old_porosity, covered_volume, uncovered, exterior);
        }
        if (!hydraulic && !transfer_heat && !transfer_plastic) return;

        if (hydraulic)
            for (int j = 0; j < NODES_PER_ELEM; ++j) outside[e][j] = volume/NODES_PER_ELEM;
        const bool porous = fluid && (!mixed || (var.material_fractions ?
            initial_porosity(param.ic, (*var.material_fractions)[e]) :
            initial_porosity(param.ic, (*var.elemmarkers)[e])) > 0);
        const bool transfer_element_strain = transfer_strain && porous;
        const double strain = transfer_element_strain ? trace((*var.strain)[e]) : 0;
        double strain_adjustment = 0;
        // A cell that one old cell covers takes that cell's dilatation alone.
        const int whole = covering_donor(overlaps, volume);
        double plastic_content = 0, pending_plastic_content = 0;
        const auto nodes = (*var.connectivity)[e];
        int match[NODES_PER_ELEM];
        const int repeated = fluid || nonlinear ? matching_cell_donor(overlaps,var.coord->view_const(nodes),
            old_coordinate,old_connectivity,nonlinear ? match : nullptr) : -1;
        if (fluid) budget[e].changed = repeated < 0;
        const bool rebuilt_inventory = nonlinear && repeated < 0;
        if (rebuilt_inventory) retained_pore_volume[e][1] = covered_volume;
        if (nonlinear && repeated >= 0) {
            // Lumped nodal inventory is already on the same support.
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                for (int k = 0; k < inventory_channels; ++k)
                    projected[nodes[i]][k] += volume/NODES_PER_ELEM*inventory[repeated][k*NODES_PER_ELEM+match[i]];
        }
        for (const auto &[old, overlap] : overlaps) {
            if (rebuilt_inventory) retained_pore_volume[e][0] += overlap.volume*old_pore_fraction[old];
            if (wetting)
                for (int k = 0; k < 3; ++k)
                    retained_wetting_pores[e][k] += overlap.volume*old_wetting_pores[old][k];
            if (transfer_heat) mapped_heat[e] += overlap.volume*heat_density[old];
            if (transfer_matrix) matrix_overlap[e].retained += overlap.volume*old_matrix_content[old];
            if (transfer_plastic) {
                plastic_content += overlap.volume * old_plastic[old];
                pending_plastic_content += overlap.volume * old_pending_plastic[old];
            }
            if (!hydraulic) continue;
            if (transfer_element_strain && (whole < 0 || old == whole))
                strain_adjustment += overlap.volume * (old_volumetric_strain[old] - strain);
            double *target = nullptr, *magnitude = nullptr;
            if (fluid) {
                auto &cell = budget[e];
                DonorBudget *donor = !old_porous.empty() && old_porous[old] ? &donor_budget[old] : nullptr;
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
                    const double weight = overlap.product[i][j];
                    outside[e][i] -= weight;
                    if (wetting)
                        projected_wetting_mass[nodes[i]] += weight*old_wetting_density[old][j];
                    if (fluid) {
                        for (int k = 0; k < 2; ++k) {
                            const double value = old_content[old][k*NODES_PER_ELEM+j];
                            target[k] += weight*value;
                            magnitude[k] += weight*std::fabs(value);
                        }
                    }
                    if (rebuilt_inventory) {
                        for (std::size_t k = 0; k < physical_inventory_channels.size(); ++k)
                            retained_cell_inventory[e][k] += weight*inventory[old][physical_inventory_channels[k]*NODES_PER_ELEM+j];
                        retained_cell_inventory[e][3] += weight*inventory[old][4*NODES_PER_ELEM+j];
                        projected[nodes[i]][1] += weight*inventory[old][NODES_PER_ELEM+j];
                        projected[nodes[i]][5] += weight*inventory[old][5*NODES_PER_ELEM+j];
                        projected[nodes[i]][6] += weight*inventory[old][6*NODES_PER_ELEM+j];
                    }
                }
        }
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
    double_vec().swap(old_matrix_content);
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
    if (wetting) { restore_wetting(param,var); return; }
    if (nonlinear) { restore_inventory(param,var); return; }
    if (!fluid) return;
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
    const auto boundary_value = hydraulic_boundary_values(param, var, 0, 0);
    for (int n = 0; n < var.nnode; ++n) {
        if (var.mat->has_nonporous_material && (*var.hmass)[n] == 0) continue;
        const int side = pressure_boundary(n, var, faces, porous_tags);
        free[n] = side < 0;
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
    if (!matrix_overlap.empty()) {
        double retained = 0, added = 0, unresolved = 0, max_unresolved = 0;
        for (int e = 0; e < var.nelem; ++e) {
            const auto &overlap = matrix_overlap[e];
            double &p = (*var.matrix_pressure)[e];
            const double capacity = var.mat->matrix_capacity(e);
            const double inlet = overlap.uncovered_volume*capacity*p;
            const double target = overlap.retained+inlet;
            retained += overlap.retained;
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
            const double tolerance = roundoff*(std::fabs(overlap.retained)+std::fabs(inlet)+std::fabs(current));
            if (std::fabs(target-current) > tolerance) p = target/storage;
            if (!std::isfinite(p)) die(EXIT_RUNTIME_NAN,"Invalid remapped matrix pressure.");
        }
        std::printf("    Matrix content remap: removed/added [m^%d] = %.17g %.17g\n",
                    NDIMS,matrix_total-retained,added);
        if (max_unresolved > 0)
            std::fprintf(stderr,"Matrix content remap: unresolved/max cell [m^%d] = %.17g %.17g\n",
                         NDIMS,unresolved,max_unresolved);
    }
}

namespace {

// Recover the porosity offset of a material group from its transferred void
// volume. The same clipped material porosity is used for flow and output.
double wetting_geometry_offset(const Param &param, const Variables &var, int e,
                               const VentedPoreState &state, bool existing, double porosity)
{
    const double total = var.mat->material_weight_sum(e);
    double current = 0., weight_sum = 0., low = 0., high = 0., smallest = 1.;
    for (int m = 0; m < param.mat.nmat; ++m) {
        const bool host = param.ic.porosity[m] > 0.;
        if (host != existing || (!host && param.mat.hydraulic_perm[m] == 0.)) continue;
        const double weight = fault_material_fraction(var,e,m,total);
        if (weight == 0.) continue;
        const double raw = vented_material_porosity_unbounded(param,m,state);
        current += weight*std::max(0.,raw);
        low = std::min(low,-raw);
        smallest = std::min(smallest,raw);
        weight_sum += weight;
    }
    if (weight_sum == 0.) {
        if (porosity > 0.) die(EXIT_RUNTIME_NAN,"Vented remapping loses a pore-bearing material fraction.");
        return 0.;
    }
    if (porosity == current) return 0.;
    if (porosity == 0.) return low;
    high = porosity/weight_sum-smallest;
    for (;;) {
        const double mid = low+.5*(high-low);
        if (mid == low || mid == high) return mid;
        double trial = 0.;
        for (int m = 0; m < param.mat.nmat; ++m) {
            const bool host = param.ic.porosity[m] > 0.;
            if (host != existing || (!host && param.mat.hydraulic_perm[m] == 0.)) continue;
            const double weight = fault_material_fraction(var,e,m,total);
            if (weight > 0.)
                trial += weight*std::max(0.,vented_material_porosity_unbounded(param,m,state)+mid);
        }
        if (trial == porosity) return mid;
        if (trial < porosity) low = mid;
        else high = mid;
    }
}

} // namespace

void ContentRemap::restore_wetting(const Param &param, Variables &var) const
{
    const double rho = param.mat.fluid_rho0[0], bulk = param.mat.fluid_bulk_modulus[0];
    const bool finite = param.control.fluid_mass_option == 1;
    var.fault_host_pore_volume->assign(var.nelem,0.);
    var.fault_host_geometry_offset->assign(var.nelem,0.);
    var.fault_new_geometry_offset->assign(var.nelem,0.);
    auto &mass = *var.fault_water_mass;
    mass = projected_wetting_mass;
    long double added = 0.;
    double_vec permeability(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        const auto retained = retained_wetting_pores[e];
        const auto conn = (*var.connectivity)[e];
        const double volume = (*var.volume)[e], phi0 = var.mat->phi0(e);
        double uncovered = 0.;
        for (int j = 0; j < NODES_PER_ELEM; ++j) uncovered += outside[e][j];
        const double host = retained[existing_storage]+uncovered*phi0;
        (*var.fault_host_pore_volume)[e] = host;
        const auto state = vented_pore_state(param,var,e);
        (*var.fault_host_geometry_offset)[e] = wetting_geometry_offset(param,var,e,state,true,
            (retained[existing_geometry]+uncovered*phi0)/volume);
        (*var.fault_new_geometry_offset)[e] = wetting_geometry_offset(param,var,e,state,false,
            retained[new_geometry]/volume);
        permeability[e] = fault_permeability(param,var,e);
        if (uncovered == 0. || phi0 == 0.) continue;
        const double total = var.mat->material_weight_sum(e);
        double filled = 0.;
        for (int m = 0; m < param.mat.nmat; ++m)
            filled += fault_material_fraction(var,e,m,total)*param.ic.porosity[m]*param.ic.water_saturation[m];
        // Where rezoning adds material, the entering pores use the initial water fraction.
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double water = rho*filled*outside[e][j];
            mass[conn[j]] += water;
            added += water;
        }
    }
    const auto capacity = fault_pore_capacity(param,var);
    const auto faces = pressure_faces(param.bc);
    const auto tags = wetting_boundary_tags(param,var,permeability);
    const auto values = hydraulic_boundary_values(param,var,0.,0.);
    double_vec shift(var.nnode);
    long double boundary = 0.;
    for (int n = 0; n < var.nnode; ++n) {
        double &pressure = (*var.ppressure)[n];
        double next;
        const int side = pressure_boundary(n,var,faces,tags.data());
        if (prescribed_pressure(faces,side,values,(*var.coord)[n][NDIMS-1],next)) {
            const double fixed_mass = fault_saturated_mass(capacity[n],next,bulk,finite);
            if (!(next >= 0. && std::isfinite(fixed_mass)))
                die(EXIT_CONFIG_VALUE,"Vented remapping requires finite nonnegative face pressure.");
            boundary += static_cast<long double>(fixed_mass)-mass[n];
            mass[n] = fixed_mass;
            if (capacity[n].storage(bulk,finite) == 0.) next = 0.;
        } else {
            next = fault_pressure(mass[n],capacity[n],bulk,finite);
        }
        shift[n] = pressure-next;
        pressure = next;
        (*var.dppressure)[n] = 0.;
    }
    // The remapped total stress follows the re-equilibrated water pressure.
    for (int e = 0; e < var.nelem; ++e) {
        if (fault_porosity(param,var,e) <= 0.) continue;
        double increment = 0.;
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            increment += shift[(*var.connectivity)[e][j]]/NODES_PER_ELEM;
        increment *= var.mat->alpha_biot(e);
        for (int d = 0; d < NDIMS; ++d) (*var.stress)[e][d] += increment;
        if (var.mat->is_plane_strain) (*var.stressyy)[e] += increment;
    }
    var.fluid_pressure_consumed = true;
    const long double retained = std::accumulate(projected_wetting_mass.begin(),projected_wetting_mass.end(),0.0L);
    const long double remaining = std::accumulate(mass.begin(),mass.end(),0.0L);
    const long double residual = remaining-retained-added-boundary;
    const double tolerance = 512*std::numeric_limits<double>::epsilon()*(old_wetting_mass+added+std::fabs(boundary));
    if (!std::isfinite(residual) || std::fabs(residual) > tolerance)
        die(EXIT_INTERNAL_ASSERT,"Vented remap fails its water inventory constraint.");
    std::printf("    Vented water remap: removed/added/boundary [kg/m] = %.17g %.17g %.17g; residual %.17g\n",
                double(old_wetting_mass-retained),double(added),double(boundary),double(residual));
}

void ContentRemap::restore_inventory(const Param &param, Variables &var) const
{
    // Recover the pore fraction that anchors the fluid equation of state.
    // Material properties are available here, after material fractions have been remapped.
    CompensatedSum pore_volume_residual;
    int limited_cells = 0;
    for (int e = 0; e < var.nelem; ++e) {
        const double covered = retained_pore_volume[e][1];
        if (covered == 0.) continue;
        const double exterior = var.mat->phi(e);
        const double uncovered = std::max((*var.volume)[e]-covered,0.);
        const double phi = (retained_pore_volume[e][0]+uncovered*exterior)/(covered+uncovered);
        if (phi == exterior) continue;
        const double phi0 = var.mat->phi0(e), alpha = var.mat->alpha_biot(e);
        const double reference_gap = alpha-phi0, pore_gap = alpha-phi;
        if (phi > 0. && pore_gap > 0. && reference_gap > 0.) {
            (*var.pore_strain)[e] = biot_pore_strain(phi0,alpha,phi);
        } else {
            // The receiving material cannot represent the projected porosity.
            pore_volume_residual.add((covered+uncovered)*std::fabs(phi-exterior));
            ++limited_cells;
        }
    }
    if (limited_cells != 0)
        std::printf("    Pore volume remap: %d cells outside the receiving Biot range; "
                    "absolute residual [m^%d] = %.17g\n",limited_cells,NDIMS,pore_volume_residual.sum);
    Array2D<double,inventory_channels> target(projected);
    const auto volume = lumped_volume(var);
    const double cf = var.mat->cp_fluid(0);
    const bool thermal = has_temperature_transport(param);
    CompensatedSum imported[inventory_channels], mapped_inventory[inventory_channels];
    for (int e = 0; e < var.nelem; ++e) {
        const auto retained = retained_cell_inventory[e];
        // An overlap of porous solid has positive retained solid mass.
        const bool distribute = retained[1] > 0.;
        std::array<double,physical_inventory_channels.size()> shares[NODES_PER_ELEM]{}, totals{};
        std::array<double,NODES_PER_ELEM> covered{};
        double covered_volume = 0.;
        double p, t; fluid_means(var,e,p,t);
        const double ratio = effective_fluid_volume(param,var,e)/(*var.volume)[e];
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double inlet = outside[e][j];
            if (!distribute && inlet == 0.) continue;
            const int n = (*var.connectivity)[e][j];
            const auto state = remap_fluid_state(var,e,n,p,t);
            const double fluid = ratio*state.density*state.water_fraction;
            const double solid = ratio*(1-state.porosity)*var.mat->rho(e);
            const double capacity = solid*var.mat->cp(e);
            const double values[inventory_channels] = {fluid,0,solid,capacity,
                (capacity+cf*fluid)*(*var.temperature)[n],(*var.temperature)[n],0.};
            for (int k = 0; k < inventory_channels; ++k) {
                const double value = inlet*values[k];
                target[n][k] += value;
                imported[k].add(value);
            }
            if (!distribute) continue;
            covered[j] = std::max((*var.volume)[e]/NODES_PER_ELEM-inlet,0.);
            covered_volume += covered[j];
            for (std::size_t k = 0; k < physical_inventory_channels.size(); ++k) {
                shares[j][k] = covered[j]*values[physical_inventory_channels[k]];
                totals[k] += shares[j][k];
            }
        }
        if (!distribute) continue;
        if (!(covered_volume > 0.))
            die(EXIT_INTERNAL_ASSERT,"Retained fluid inventory requires cell overlap.");
        // Normalize the receiving cell's inventory profile over its covered volume.
        // This preserves the overlap total without imposing a donor profile on its nodes.
        std::array<double,NODES_PER_ELEM> heat{};
        for (std::size_t k = 0; k < physical_inventory_channels.size(); ++k) {
            const int channel = physical_inventory_channels[k];
            mapped_inventory[channel].add(retained[k]);
            if (retained[k] == 0.) continue;
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const double share = totals[k] > 0. ? shares[j][k]/totals[k] : covered[j]/covered_volume;
                const double amount = retained[k]*share;
                target[(*var.connectivity)[e][j]][channel] += amount;
                if (channel == 0) heat[j] += cf*amount;
                if (channel == 3) heat[j] += amount;
            }
        }
        // Weight heat by the transferred capacity so a uniform temperature
        // remains uniform even when donor and receiving capacities differ.
        double trial_energy = 0.;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            heat[j] *= (*var.temperature)[(*var.connectivity)[e][j]];
            trial_energy += heat[j];
        }
        mapped_inventory[4].add(retained[3]);
        if (retained[3] > 0. && trial_energy > 0.)
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                target[(*var.connectivity)[e][j]][4] += retained[3]*(heat[j]/trial_energy);
    }
    // Keep the interpolated pressure as the constitutive reference while
    // reconstructing the inventory against the actual face pressure.
    double_vec recovered_pressure(*var.ppressure);
    uint_vec free_p(var.nnode), free_t(var.nnode);
    const auto faces = pressure_faces(param.bc);
    const auto tags = porous_pressure_tags(var, faces.prescribed | faces.hold_initial);
    const uint *porous_tags = tags.empty() ? nullptr : tags.data();
    const auto boundary_value = hydraulic_boundary_values(param, var, 0, 0);
    for (int n = 0; n < var.nnode; ++n) {
        const int side = pressure_boundary(n, var, faces, porous_tags);
        free_p[n] = side < 0;
        prescribed_pressure(faces, side, boundary_value, (*var.coord)[n][NDIMS-1], recovered_pressure[n]);
        if (!std::isfinite(recovered_pressure[n])) die(EXIT_RUNTIME_NAN,"Invalid remapped hydrostatic face pressure.");
        double fixed;
        free_t[n] = thermal && !prescribed_temperature(param,var,n,fixed);
        if (!(target[n][0] >= 0 && target[n][2] > 0 && target[n][3] >= 0 &&
              target[n][4] > 0 && volume[n] > 0))
            die(EXIT_RUNTIME_NAN,"Fluid remap has nonpositive physical inventory.");
        (*var.solid_mass)[n] = target[n][2];
        (*var.solid_capacity)[n] = target[n][3];
        for (int k = 0; k < inventory_channels; ++k) mapped_inventory[k].add(projected[n][k]);
    }
    const double mass_scale = mapped_inventory[0].sum + imported[0].sum;
    const double heat_scale = mapped_inventory[4].sum + imported[4].sum + mapped_inventory[6].sum;
    const double roundoff = 512*std::numeric_limits<double>::epsilon();
    const double mass_tolerance = roundoff*mass_scale;
    const double heat_tolerance = roundoff*(mapped_inventory[4].sum+imported[4].sum+
                                            std::fabs(mapped_inventory[6].sum));

    // Each projected inventory already contains the contributions from the
    // full nodal support. Closing it independently prevents a common patch
    // offset from transferring heat or water between distant rebuilt cells.
    const CurrentReference reference{param,var};
    double_vec temperature_shift(var.nnode,0.);
    double max_pressure_shift = 0., max_temperature_shift = 0.;
    int recovered_nodes = 0;
    for (int n = 0; n < var.nnode; ++n) {
        const double initial_temperature = (*var.temperature)[n];
        double temperature = initial_temperature;
        if (free_t[n]) {
            // Boundary exchange and buffer resets carry heat at the recovered
            // temperature, leaving the projected capacity in this equation.
            const double capacity = target[n][3]+cf*(target[n][0]+target[n][1]);
            const double heat = target[n][4]+target[n][6];
            if (!(capacity > 0. && heat > 0.))
                die(EXIT_RUNTIME_NAN,"Fluid remap has nonpositive augmented heat inventory.");
            const double energy = capacity*temperature;
            if (std::fabs(energy-heat) > roundoff*std::max(energy,heat))
                temperature = heat/capacity;
        }
        double mp, mt;
        const double pressure = recovered_pressure[n];
        const double mass = current_fluid_content(param,var,n,pressure,temperature,mp,mt);
        const bool valid_mass = std::isfinite(mass);
        if (free_p[n] && (!valid_mass || std::fabs(mass-target[n][0]) > roundoff*std::max(mass,target[n][0])))
            recovered_pressure[n] = invert_patch_fluid_mass(var,reference,n,0.,target[n][0],pressure,
                                                            temperature,pressure,valid_mass ? mass : target[n][0],0.);
        if (!(temperature > 0.) || !std::isfinite(temperature) || (!free_p[n] && !valid_mass) ||
            !std::isfinite(recovered_pressure[n]))
            die(EXIT_RUNTIME_NAN,"Fluid remap cannot reconstruct positive mass and sensible energy.");
        temperature_shift[n] = temperature-initial_temperature;
        const double dp = recovered_pressure[n]-(*var.ppressure)[n];
        recovered_nodes += dp != 0. || temperature_shift[n] != 0.;
        max_pressure_shift = std::max(max_pressure_shift,std::fabs(dp));
        max_temperature_shift = std::max(max_temperature_shift,std::fabs(temperature_shift[n]));
    }
    CompensatedSum boundary, carried, reaction, numerical_reset, buffer_heat_reset;
    CompensatedSum remaining_mass, remaining_heat;
    for (int n = 0; n < var.nnode; ++n) {
        double mp, mt;
        const double t = (*var.temperature)[n]+temperature_shift[n];
        const double mass = current_fluid_content(param,var,n,recovered_pressure[n],t,mp,mt);
        const double water_reaction = free_p[n] ? 0 : mass-target[n][0];
        const double heat_reaction = cf*t*water_reaction;
        const double split = free_p[n] ? target[n][1] : 0.;
        const double energy = (target[n][3]+cf*(mass+(thermal ? split : 0.)))*t;
        const double heat_reset = thermal ? cf*t*(split-target[n][1]) : 0.;
        boundary.add(water_reaction); carried.add(heat_reaction);
        buffer_heat_reset.add(heat_reset);
        if (!free_t[n]) reaction.add(energy-target[n][4]-target[n][6]-heat_reaction-heat_reset);
        if (!free_p[n]) numerical_reset.add(-target[n][1]);
        remaining_mass.add(mass); remaining_heat.add(energy);
    }
    if (std::fabs(remaining_mass.sum-mass_scale-boundary.sum) > 2*mass_tolerance ||
        std::fabs(remaining_heat.sum-heat_scale-carried.sum-reaction.sum-buffer_heat_reset.sum) > 2*heat_tolerance)
        die(EXIT_INTERNAL_ASSERT,"Fluid remap fails its physical inventory constraints.");
    for (int e = 0; e < var.nelem; ++e) {
        double pressure_change = 0, temperature_change = 0;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int n = (*var.connectivity)[e][j];
            pressure_change += (recovered_pressure[n]-(*var.ppressure)[n])/NODES_PER_ELEM;
            temperature_change += temperature_shift[n]/NODES_PER_ELEM;
        }
        const double pore_change = var.mat->beta_mineral(e)*pressure_change-
                                   var.mat->alpha_solid(e)*temperature_change;
        (*var.pore_strain)[e] += pore_change;
        if (var.pore_geometry_strain) (*var.pore_geometry_strain)[e] += pore_change;
    }
    for (int n = 0; n < var.nnode; ++n) {
        const double pressure_change = recovered_pressure[n]-(*var.ppressure)[n];
        // Keep the pending fixed-stress reference p + dp.
        if (pressure_change != 0) (*var.dppressure)[n] -= pressure_change;
        (*var.ppressure)[n] = recovered_pressure[n];
        if (temperature_shift[n] != 0) (*var.temperature)[n] += temperature_shift[n];
        (*var.pending_temperature)[n] = (*var.temperature)[n]-target[n][5]/volume[n];
        (*var.fluid_split)[n] = free_p[n] ? target[n][1] : 0;
    }
    CompensatedSum actual;
    for (int n = 0; n < var.nnode; ++n) actual.add(nodal_fluid_mass(param,var,n));
    if (std::fabs(actual.sum-remaining_mass.sum) > 2*mass_tolerance)
        die(EXIT_INTERNAL_ASSERT,"Fluid remap reconstruction changes its anchored mass.");
    std::printf("    Fluid mass remap: removed/added/boundary [kg] = %.17g %.17g %.17g; numerical reset [kg] = %.17g\n",
                inventory_total[0]-mapped_inventory[0].sum,imported[0].sum,boundary.sum,numerical_reset.sum);
    std::printf("    Sensible heat remap: removed/added/carried/reaction [J] = %.17g %.17g %.17g %.17g;\n",
                inventory_total[4]-mapped_inventory[4].sum,imported[4].sum,carried.sum,reaction.sum);
    std::printf("    Finite-density remap nodes: %d; maximum |dp| [Pa] / |dT| [K] = %.17g %.17g\n",
                recovered_nodes,max_pressure_shift,max_temperature_shift);
    std::printf("    Solid remap: removed/added mass [kg] = %.17g %.17g; capacity [J/K] = %.17g %.17g\n",
                inventory_total[2]-mapped_inventory[2].sum,imported[2].sum,
                inventory_total[3]-mapped_inventory[3].sum,imported[3].sum);
    std::printf("    Numerical buffer remap: removed/added/reset [kg] = %.17g %.17g %.17g\n",
                inventory_total[1]-mapped_inventory[1].sum,imported[1].sum,numerical_reset.sum);
    std::printf("    Numerical buffer heat remap: removed/reset [J] = %.17g %.17g\n",
                inventory_total[6]-mapped_inventory[6].sum,buffer_heat_reset.sum);
}
