#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <type_traits>

#include "constants.hpp"
#include "parameters.hpp"
#include "compaction_flow.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "hydraulics.hpp"
#include "matprops.hpp"
#include "profile_range.hpp"
#include "rheology.hpp"
#include "utils.hpp"

namespace {

// The slots of tmp_result during the flow. The material values are those at the start of the step.
enum ElementSlot {
    slot_outflow,                       // from the part of each corner, in m^3/s
    slot_conductance = NODES_PER_ELEM,  // volume * permeability / fluid viscosity
    slot_storage,                       // fluid_storage()
    slot_coupling,                      // fluid_coupling()
    slot_reference,                     // reference pressure at the centroid
    slot_start,                         // fluid pressure at the start of the step
    slot_relief,                        // outflow of the element by its own excess, in m^3/s
    element_slots
};
// And from there to compact_solid(): pressures at the start of the step.
enum PairSlot { slot_solid, slot_mixture, slot_effective };
static_assert(element_slots <= NODES_PER_ELEM*3, "tmp_result has too few slots for the flow");

// The columns of flow_weights: the weight of the element in the potential of each corner, then
constexpr int relief_conductance = NODES_PER_ELEM;  // outflow over excess pressure, see update_loss()

// The slots of flow_nodes. The part of a node is a share of each element around it.
enum NodeSlot {
    node_potential,     // fluid pressure + rho_f*g*z
    node_loss,          // of fluid from the part of the node, by the flow and through the sides, in m^3/s
    node_reference,     // reference pressure + rho_f*g*z
    node_surface,       // the potential that the open surface holds; elsewhere the largest double
    node_side_loss,     // through the sides of prescribed flux, in m^3/s
    node_held,          // 1 if the surface takes what the part of the node gives, else 0
    node_drained,       // through the open surface during the step, in m^3
    node_slots
};
static_assert(std::is_same_v<flow_cache, Array2D<double,node_slots>>, "flow_nodes has another number of slots");

// The sum of etmp[first] to etmp[last-1], after the queued kernels. By blocks of a fixed size, in ntmp: the last digits
// then do not depend on the number of threads, and the host reads few of the memory pages that the GPU uses.
double sum_of_terms(const Variables &var, int first, int last)
{
    constexpr int block = 64;   // untuned
    const int nblocks = (last - first + block - 1) / block;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(first, last, block, nblocks)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(first, last, block, nblocks)
    for (int b = 0; b < nblocks; ++b) {
        const int end = std::min(first + (b+1)*block, last);
        double sum = 0;
        #pragma acc loop seq
        for (int i = first + b*block; i < end; ++i) sum += (*var.etmp)[i];
        (*var.ntmp)[b] = sum;
    }
    #pragma acc wait
    double total = 0;
    for (int b = 0; b < nblocks; ++b) total += (*var.ntmp)[b];
    return total;
}

#pragma acc routine seq
inline double solid_pressure(const Param &param, const Variables &var, int e)
{
    return -mean_normal_stress((*var.stress)[e], param.mat.is_plane_strain ? &(*var.stressyy)[e] : nullptr);
}

// 1/height^2 of the lowest height of element e.
#pragma acc routine seq
double steepest_square(const Variables &var, int e)
{
    double g[NDIMS][NODES_PER_ELEM], steepest = 0;
    get_shape_gradients(var, e, g);
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        double square = 0;
        for (int d = 0; d < NDIMS; ++d) square += g[d][i] * g[d][i];
        steepest = std::max(steepest, square);
    }
    return steepest;
}

// x becomes the solution of matrix*y = x. matrix: symmetric, not negative.
#pragma acc routine seq
void solve_in_place(double matrix[NDIMS][NDIMS], double x[NDIMS])
{
    double scale = 0;
    for (int d = 0; d < NDIMS; ++d) scale += matrix[d][d] + x[d] * x[d];
    // The centroids of a patch can be one point, or lie on a line or a plane. Without this the slope across
    // them would be round-off over round-off. Small against the spread of the centroids in any other patch.
    for (int d = 0; d < NDIMS; ++d) matrix[d][d] += 1e-3 * scale;
    for (int k = 0; k < NDIMS; ++k) {
        const double pivot = 1 / matrix[k][k];
        for (int j = 0; j < NDIMS; ++j) matrix[k][j] *= pivot;
        x[k] *= pivot;
        for (int i = 0; i < NDIMS; ++i) {
            if (i == k) continue;
            const double factor = matrix[i][k];
            for (int j = 0; j < NDIMS; ++j) matrix[i][j] -= factor * matrix[k][j];
            x[i] -= factor * x[k];
        }
    }
}

#pragma acc routine seq
void element_centroid(const Variables &var, int e, double center[NDIMS])
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    for (int d = 0; d < NDIMS; ++d) {
        center[d] = 0;
        for (int i = 0; i < NODES_PER_ELEM; ++i) center[d] += (*var.coord)[conn[i]][d] / NODES_PER_ELEM;
    }
}

// flow_weights. The mean over a patch, weighted by volume, belongs to the center of the patch, not to its
// node. Each weight is therefore multiplied by 1 + slope*(centroid - center), the linear fit of the patch
// at the node, which is exact for a linear pressure. But the slope is limited to a factor between 0 and 2: at a
// boundary, where the fit extrapolates, and in lopsided patches a larger one would shorten the stable step.
void set_flow_weights(const Variables &var)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        const int npatch = var.support.size(n);
        const int *patch = var.support.patch(n), *local = var.support.local(n);
        double center[NDIMS] = {}, matrix[NDIMS][NDIMS] = {}, slope[NDIMS], point[NDIMS];
        double conductance = 0;
        for (int i = 0; i < npatch; ++i) {
            element_centroid(var, patch[i], point);
            for (int d = 0; d < NDIMS; ++d) center[d] += point[d] * (*var.volume)[patch[i]] / (*var.volume_n)[n];
            conductance += (*var.etmp)[patch[i]];
        }
        (*var.ntmp)[n] = conductance / (*var.volume_n)[n];
        for (int i = 0; i < npatch; ++i) {
            element_centroid(var, patch[i], point);
            for (int j = 0; j < NDIMS; ++j)
                for (int k = 0; k < NDIMS; ++k)
                    matrix[j][k] += (point[j] - center[j]) * (point[k] - center[k]) *
                                    (*var.volume)[patch[i]] / (*var.volume_n)[n];
        }
        for (int d = 0; d < NDIMS; ++d) slope[d] = (*var.coord)[n][d] - center[d];
        solve_in_place(matrix, slope);
        const auto factor = [&](int e) {
            element_centroid(var, e, point);
            double sum = 0;
            for (int d = 0; d < NDIMS; ++d) sum += slope[d] * (point[d] - center[d]);
            return sum;
        };
        double largest = 1;
        for (int i = 0; i < npatch; ++i) largest = std::max(largest, std::fabs(factor(patch[i])));
        for (int i = 0; i < npatch; ++i)
            (*var.flow_weights)[patch[i]][local[i]] =
                (1 + factor(patch[i]) / largest) * (*var.volume)[patch[i]] / (*var.volume_n)[n];
    }

    // No element answers faster to its own excess than its patches do to theirs, or the step limit would
    // not hold. The share is untuned: large enough to end a pattern of single elements, small enough to stay a
    // correction.
    constexpr double share = 0.3;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(share)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(share)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double least = (*var.etmp)[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i) least = std::min(least, (*var.ntmp)[conn[i]] * (*var.volume)[e]);
        (*var.flow_weights)[e][relief_conductance] = share * least;
    }
}

// What stays the same during the substeps: the mesh, the reference pressure on it, the material, the strain rate
// and what passes the sides of prescribed flux. The reference leaves the relief of the surface out, as only its
// gradient matters. duration: of the step, which ends at the time of the run. outflow: of each such side, in
// m^3/s.
void start_flow(const Param &param, const Variables &var, double duration, double *outflow)
{
    const double viscosity = param.mat.fluid_visc;
    const double fluid_weight = param.mat.fluid_rho0 * param.control.gravity;
    const bool open_top = param.bc.hbc_type[iboundz1] == hbc_prescribed_pressure;
    const HydraulicBoundaryValues boundary = hydraulic_boundary_values(param, var, -duration, 0);
    const double top_pressure = boundary.value[iboundz1];
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var) firstprivate(fluid_weight, open_top, top_pressure)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        firstprivate(fluid_weight, open_top, top_pressure)
    for (int n = 0; n < var.nnode; ++n) {
        const double z = (*var.coord)[n][NDIMS-1];
        flow_cache::Accessor node = (*var.flow_nodes)[n];
        node[node_reference] = ref_pressure(param, z) + fluid_weight * z;
        node[node_surface] = open_top && ((*var.bcflag)[n] & BOUNDZ1) ?
            top_pressure + loading_water_pressure(param, z) + fluid_weight * z : std::numeric_limits<double>::max();
        node[node_side_loss] = 0;
        node[node_drained] = 0;
    }

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var) firstprivate(viscosity)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(viscosity)
    for (int e = 0; e < var.nelem; ++e) {
        double center[NDIMS];
        element_centroid(var, e, center);
        ElemCacheAccessor tr = (*var.tmp_result)[e];
        tr[slot_conductance] = (*var.volume)[e] * var.mat->perm(e) / viscosity;
        tr[slot_storage] = fluid_storage(var, e);
        tr[slot_coupling] = fluid_coupling((*var.porosity)[e]);
        tr[slot_reference] = ref_pressure(param, center[NDIMS-1]);
        tr[slot_start] = (*var.fluid_pressure)[e];
        (*var.etmp)[e] = tr[slot_conductance] * steepest_square(var, e);
    }
    set_flow_weights(var);
    #pragma acc wait

    for (int side = 0; side < nbdrytypes_hydro; ++side) {
        outflow[side] = 0;
        if (param.bc.hbc_type[side] != hbc_outward_flux) continue;
        for (const auto &face : *var.bfacets[side]) {
            int nodes[NODES_PER_FACET];
            for (int j = 0; j < NODES_PER_FACET; ++j)
                nodes[j] = (*var.connectivity)[face.first][NODE_OF_FACET[face.second][j]];
            const double passes = boundary.value[side] * compute_facet_measure(var.coord->view_const(nodes));
            for (int n : nodes) (*var.flow_nodes)[n][node_side_loss] += passes / NODES_PER_FACET;
            outflow[side] += passes;
        }
    }
}

#pragma acc routine seq
inline bool is_open_surface(const Variables &var, int n)
{
    return (*var.flow_nodes)[n][node_surface] < std::numeric_limits<double>::max();
}

// The potential of the elements around node n, by flow_weights. It is taken of the difference to the reference,
// so that a pressure that follows the reference has no error on any mesh, not even at a boundary.
#pragma acc routine seq
double mean_potential(const Variables &var, int n)
{
    const int npatch = var.support.size(n);
    const int *patch = var.support.patch(n), *local = var.support.local(n);
    double sum = (*var.flow_nodes)[n][node_reference];
    for (int i = 0; i < npatch; ++i)
        sum += (*var.flow_weights)[patch[i]][local[i]] *
               ((*var.fluid_pressure)[patch[i]] - (*var.tmp_result)[patch[i]][slot_reference]);
    return sum;
}

void update_potential(const Variables &var)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        flow_cache::Accessor node = (*var.flow_nodes)[n];
        node[node_potential] = is_open_surface(var, n) ? node[node_surface] : mean_potential(var, n);
    }
}

// The divergence is the adjoint of the gradient of the nodal potential. The flow then only ever lowers the
// energy of the fluid pressure, also where the permeability jumps between two elements, and no side passes
// anything unless it is given. The nodes do not see a pressure that alternates between elements. So an element
// also gives to its corners what it holds in excess of their mean, which is nothing for a linear pressure.
void update_loss(const Variables &var)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ElemCacheAccessor tr = (*var.tmp_result)[e];
        double g[NDIMS][NODES_PER_ELEM], gradient[NDIMS] = {};
        get_shape_gradients(var, e, g);
        double excess = (*var.fluid_pressure)[e] - tr[slot_reference];
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            flow_cache::ConstAccessor node = (*var.flow_nodes)[conn[i]];
            excess -= (node[node_potential] - node[node_reference]) / NODES_PER_ELEM;
            for (int d = 0; d < NDIMS; ++d) gradient[d] += g[d][i] * node[node_potential];
        }
        tr[slot_relief] = (*var.flow_weights)[e][relief_conductance] * excess;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            double slope = 0;
            for (int d = 0; d < NDIMS; ++d) slope += g[d][i] * gradient[d];
            tr[slot_outflow + i] = tr[slot_conductance] * slope - tr[slot_relief] / NODES_PER_ELEM;
        }
    }

#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        const int npatch = var.support.size(n);
        const int *patch = var.support.patch(n), *local = var.support.local(n);
        double sum = (*var.flow_nodes)[n][node_side_loss];
        for (int i = 0; i < npatch; ++i) sum += (*var.tmp_result)[patch[i]][slot_outflow + local[i]];
        (*var.flow_nodes)[n][node_loss] = sum;
    }
}

// The open surface takes fluid and gives none: a node of it that would is closed. In one pass, as a closed node
// changes its neighbors little: with each step it is decided again. Returns the number of closed nodes.
int close_surface_nodes(const Variables &var)
{
    int closed = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(+:closed)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(+:closed) async
    for (int n = 0; n < var.nnode; ++n) {
        flow_cache::Accessor node = (*var.flow_nodes)[n];
        if (!is_open_surface(var, n) || node[node_loss] <= 0) continue;
        node[node_potential] = mean_potential(var, n);
        ++closed;
    }
    #pragma acc wait
    return closed;
}

void update_flow(const Variables &var)
{
    update_potential(var);
    update_loss(var);
    if (close_surface_nodes(var)) update_loss(var);
}

// storage*dp/dt = -div q - coupling*e, with e = SHARE times the strain rate of compute_edvoldt(). An element answers
// for the loss of its corners by its weight in their potential. What an open surface node gains leaves through the
// surface. The strain at that node still changes the pressure of its elements, as their pressure loads the solid there
// too: with only one of the two the surface does work on the solid, and with a small mass its velocity runs wild.
void update_fluid_pressure(const Variables &var, double dt, double share)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(dt)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(dt)
    for (int n = 0; n < var.nnode; ++n) {
        flow_cache::Accessor node = (*var.flow_nodes)[n];
        node[node_held] = node[node_potential] == node[node_surface] && node[node_loss] < 0;
        if (node[node_held] != 0) node[node_drained] -= node[node_loss] * dt;
    }

#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(dt, share)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(dt, share)
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ConstElemCacheAccessor tr = (*var.tmp_result)[e];
        double rate = tr[slot_relief] / (*var.volume)[e] + tr[slot_coupling] * share * (*var.edvoldt)[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            flow_cache::ConstAccessor node = (*var.flow_nodes)[conn[i]];
            if (node[node_held] == 0) rate += (*var.flow_weights)[e][i] * node[node_loss] / (*var.volume)[e];
        }
        (*var.fluid_pressure)[e] -= dt * rate / tr[slot_storage];
    }
}

} // namespace

double compaction_flow_step_limit(const Param &param, const Variables &var)
{
    // 0.5*height^2/diffusivity on an even mesh. The mobility is the mean around a node: an element that stores
    // little beside one that conducts well answers to the flow in its neighbor. The volumes are summed here, as
    // compute_dt() runs before compute_mass() brings volume_n up to date.
    const double viscosity = param.mat.fluid_visc;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(viscosity)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(viscosity)
    for (int e = 0; e < var.nelem; ++e) {
        (*var.etmp)[e] = (*var.volume)[e] * var.mat->perm(e) / viscosity * steepest_square(var, e);
    }
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        const int npatch = var.support.size(n);
        const int *patch = var.support.patch(n);
        double rate = 0, volume = 0;
        for (int i = 0; i < npatch; ++i) {
            rate += (*var.etmp)[patch[i]];
            volume += (*var.volume)[patch[i]];
        }
        (*var.ntmp)[n] = rate / volume;
    }

    double limit = std::numeric_limits<double>::max();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(min:limit)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:limit) async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double rate = 0;
        for (int i = 0; i < NODES_PER_ELEM; ++i) rate = std::max(rate, (*var.ntmp)[conn[i]]);
        if (rate > 0) limit = std::min(limit, 0.5 * fluid_storage(var, e) / rate);
    }
    #pragma acc wait
    return limit;
}

void advance_compaction_flow(const Param &param, const Variables &var)
{
    MARK_CALL(var);
    PROFILE_RANGE(__FUNCTION__);

    const int nsub = explicit_substeps(var.dt, compaction_flow_step_limit(param, var),
                                       "Compaction flow needs too many substeps: reduce control.fixed_dt.");
    // The fluid flows for the step to come, and the pores take the strain that update_stress() gives the solid.
    const double strain_dt = strain_interval(param, var);
    double outflow[nbdrytypes_hydro];
    start_flow(param, var, var.dt, outflow);
    for (int i = 0; i < nsub; ++i) {
        update_flow(var);
        update_fluid_pressure(var, var.dt / nsub, strain_dt / var.dt);
    }

    double_vec &balance = *var.liquid_balance;
    for (int side = 0; side < nbdrytypes_hydro; ++side) balance[liquid_inflow + side] -= outflow[side] * var.dt;
    if (param.bc.hbc_type[iboundz1] == hbc_prescribed_pressure) {
        const int ntop = var.surfinfo.ntop;
        // In the order of the nodes: a restart can change that of surfinfo.top_nodes, and so the last digits.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) firstprivate(ntop)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ntop)
        for (int i = 0; i < ntop; ++i)
            (*var.etmp)[i] = (*var.flow_nodes)[(*var.bnodes[iboundz1])[i]][node_drained];
        balance[liquid_inflow + iboundz1] -= sum_of_terms(var, 0, ntop);
    }

    // The solid takes up no fluid, so its volume strain is the change of the pores.
    int invalid = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var) firstprivate(strain_dt) reduction(|:invalid)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(strain_dt) \
        reduction(|:invalid)
    for (int e = 0; e < var.nelem; ++e) {
        ElemCacheAccessor tr = (*var.tmp_result)[e];
        const double start = tr[slot_start], coupling = tr[slot_coupling];
        (*var.etmp)[e] = tr[slot_storage] * ((*var.fluid_pressure)[e] - start) * (*var.volume)[e];
        double &phi = (*var.porosity)[e];
        tr[slot_solid] = solid_pressure(param, var, e);
        tr[slot_mixture] = (1 - phi) * tr[slot_solid] + phi * start;
        tr[slot_effective] = tr[slot_mixture] - coupling * start;
        phi += coupling * (*var.edvoldt)[e] * strain_dt;
        invalid |= !(phi >= 0);
    }
    balance[liquid_expansion] -= sum_of_terms(var, 0, var.nelem);
    if (!invalid) return;
    for (double phi : *var.porosity)
        if (!(phi >= 0))
            die_error(EXIT_RUNTIME_NAN, "The porosity of an element is ", phi, " at step ", var.steps,
                      ": the solid closes more pores in a step than there are.");
}

void compact_solid(const Param &param, const Variables &var)
{
    MARK_CALL(var);
    PROFILE_RANGE(__FUNCTION__);
    const bool creeps = param.mat.rheol_type & MatProps::rh_viscous;
    const double dt = strain_interval(param, var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var) firstprivate(creeps, dt)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(creeps, dt)
    for (int e = 0; e < var.nelem; ++e) {
        ConstElemCacheAccessor tr = (*var.tmp_result)[e];
        const double phi = (*var.porosity)[e], coupling = fluid_coupling(phi), fluid = (*var.fluid_pressure)[e];
        // update_stress() has changed the pressure of the solid by its elastic part.
        double effective = tr[slot_effective] + solid_pressure(param, var, e) - tr[slot_solid];
        // Creep, driven by the pressure of the mixture over that of the fluid (Räss et al. 2019, Eq. 6). Implicit, so
        // that a small compaction viscosity needs no small step.
        if (creeps) {
            const double rate = coupling * var.mat->bulkm(e) * dt /
                                ((1 - phi) * var.mat->compaction_viscosity(e, (*var.viscosity)[e]));
            effective = (effective + rate * (1 - coupling) * fluid) / (1 + rate);
        }
        (*var.etmp)[e] = effective + coupling * fluid - tr[slot_mixture];
    }

    // An element answers to a volume strain that is averaged over its patches. So the answer is averaged too, as in
    // NMD_stress(). Otherwise, where a rock that creeps meets one that does not, the pressures of single
    // elements run away from each other.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        const int npatch = var.support.size(n);
        const int *patch = var.support.patch(n);
        double sum = 0;
        for (int i = 0; i < npatch; ++i) sum += (*var.etmp)[patch[i]] * (*var.volume)[patch[i]];
        (*var.ntmp)[n] = sum / (*var.volume_n)[n];
    }

#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        const double phi = (*var.porosity)[e];
        double mixture = (*var.tmp_result)[e][slot_mixture];
        for (int i = 0; i < NODES_PER_ELEM; ++i) mixture += (*var.ntmp)[conn[i]] / NODES_PER_ELEM;
        const double change = (mixture - phi * (*var.fluid_pressure)[e]) / (1 - phi) - solid_pressure(param, var, e);
        for (int d = 0; d < NDIMS; ++d) (*var.stress)[e][d] -= change;
        if (param.mat.is_plane_strain) (*var.stressyy)[e] -= change;
    }
}

void warn_of_open_balance(const Param &param, const Variables &var, int &open_frames)
{
    // The force on the nodes inside over the weight of the solid in excess of the fluid, which drives the flow. A
    // solitary wave is 1 % slow at 0.003 and 7 % at 0.03.
    constexpr double limit = 0.01;
    #pragma acc wait
    double open = 0, driving = 0;
    for (int n = 0; n < var.nnode; ++n) {
        if ((*var.bcflag)[n]) continue;
        const int npatch = var.support.size(n);
        const int *patch = var.support.patch(n);
        double weight = 0;
        for (int i = 0; i < npatch; ++i) {
            const int e = patch[i];
            weight += (1 - (*var.porosity)[e]) * (var.mat->rho(e) - param.mat.fluid_rho0) * param.control.gravity *
                      (*var.volume)[e] / NODES_PER_ELEM;
        }
        const double force = (*var.force_residual)[n][NDIMS-1];
        open += force * force;
        driving += weight * weight;
    }
    if (driving == 0 || open <= limit * limit * driving) {
        open_frames = 0;
        return;
    }
    if (++open_frames != 2) return;     // one can be a start that settles
    std::cerr << "Warning: at step " << var.steps << " the solid of compaction flow lags behind the fluid: the force "
                 "that is not in balance is " << std::sqrt(open / driving) << " of the weight that drives the flow, "
                 "above " << limit << ". Raise control.characteristic_speed or control.inertial_scaling.\n";
}

double liquid_volume(const Variables &var)
{
    #pragma acc wait
    double sum = 0;
    for (int e = 0; e < var.nelem; ++e) sum += (*var.porosity)[e] * (*var.volume)[e];
    return sum;
}

BoundaryLiquid boundary_liquid_volume(const Variables &var, const double_vec &volume)
{
    // top_elems is the start of boundary_elems, which only a model that restores its bottom has.
    const int_vec &elems = var.boundary_elems ? *var.boundary_elems : *var.top_elems;
    const int ntop = var.ntop_elems, count = std::max(ntop, var.nboundary_elems);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, elems, volume) firstprivate(count)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(count)
    for (int i = 0; i < count; ++i) {
        const int e = elems[i];
        (*var.etmp)[i] = (*var.porosity)[e] * volume[e];
    }
    return {sum_of_terms(var, 0, ntop), sum_of_terms(var, ntop, count)};
}

void keep_liquid_volume(const Variables &var, const BoundaryLiquid &before)
{
    MARK_CALL(var);
    // volume_old: what each element had before the move, scaled by its growth in the surface processes and as the
    // bottom was put back.
    const BoundaryLiquid after = boundary_liquid_volume(var, *var.volume_old);
    (*var.liquid_balance)[liquid_deposition] += after.top - before.top;
    (*var.liquid_balance)[liquid_restoration] += after.bottom - before.bottom;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e)
        (*var.porosity)[e] *= (*var.volume_old)[e] / (*var.volume)[e];
}

void compaction_darcy_flux(const Param &param, const Variables &var, array_t &flux)
{
    double outflow[nbdrytypes_hydro];
    start_flow(param, var, 0, outflow);
    update_flow(var);
    #pragma acc wait
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double g[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, g);
        const double mobility = (*var.tmp_result)[e][slot_conductance] / (*var.volume)[e];
        for (int d = 0; d < NDIMS; ++d) {
            double gradient = 0;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                gradient += g[d][i] * (*var.flow_nodes)[conn[i]][node_potential];
            flux[e][d] = -mobility * gradient;
        }
    }
}
