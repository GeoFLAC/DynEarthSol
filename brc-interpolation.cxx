#include "algorithm"
#include "iostream"
#include <cstdio>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <memory>
#include <numeric>
#include <limits>

#include "constants.hpp"
#include "parameters.hpp"
#include "field_table.hpp"

#include "barycentric-fn.hpp"
#include "geometry.hpp"
#include "utils.hpp"
#include "knn.hpp"
#include "brc-interpolation.hpp"
#include "matprops.hpp"
#include "remesh-scratch.hpp"

namespace { // anonymous namespace

using brc_t = Array2D<double,NODES_PER_ELEM>;


void interpolate_field(const brc_t &brc, const int_vec &el, const conn_t &connectivity,
                       const double_vec &source, double_vec &target, int ntarget, bool add_to_target = false)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none)          \
        shared(brc, el, connectivity, source, target,ntarget) firstprivate(add_to_target)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<ntarget; i++) {
        int e = el[i];
        ConstConnAccessor conn = connectivity[e];
        double result = 0;
        for (int j=0; j<NODES_PER_ELEM; j++) {
            result += source[conn[j]] * brc[i][j];
        }
        target[i] = add_to_target ? result + target[i] : result;
    }
}


void interpolate_field(const brc_t &brc, const int_vec &el, const conn_t &connectivity,
                       const array_t &source, array_t &target, int ntarget)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none)          \
        shared(brc, el, connectivity, source, target,ntarget)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<ntarget; i++) {
        int e = el[i];
        ConstConnAccessor conn = connectivity[e];
        for (int d=0; d<NDIMS; d++) {
            double result = 0;
            for (int j=0; j<NODES_PER_ELEM; j++) {
                result += source[conn[j]][d] * brc[i][j];
            }
            target[i][d] = result;
        }
    }
}


void interpolate_field(const brc_t &brc, const int_vec &el, const conn_t &connectivity,
                       const tensor_t &source, tensor_t &target, int ntarget)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none) \
        shared(brc, el, connectivity, source, target, ntarget)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < ntarget; i++) {
        int e = el[i];
        ConstConnAccessor conn = connectivity[e];
        for (int d = 0; d < NSTR; d++) {
            double result = 0;
            for (int j = 0; j < NODES_PER_ELEM; j++)
                result += source[conn[j]][d] * brc[i][j];
            target[i][d] = result;
        }
    }
}


// Each worker reuses its queue. It records all visited elements, including
// the one that ended the previous search early.
struct ElementSearch {
    int_vec queue;
    bool_vec visited;

    void start(const int *patch, int count, int nelem)
    {
        if (visited.empty()) visited.resize(nelem);
        for (int e : queue) visited[e] = false;
        queue.assign(patch, patch + count);
        for (int e : queue) visited[e] = true;
    }

    bool enqueue_if_unseen(int e)
    {
        if (visited[e]) return false;
        visited[e] = true;
        queue.push_back(e);
        return true;
    }
};

// The old element that encloses new node i at q, with q's barycentric coordinates in r: one
// around q's nearest old node nn (at squared distance dd), then a capped search outward, else
// defer interior misses for a geometric search. Exterior points use the nearest node.
template<class OutsideNode>
int enclosing_old_element(int i, ConstArrayAccessor q, int nn, double dd, bool interior,
                          const Barycentric_transformation &bary,
                          const array_t &old_coord, const conn_t &old_connectivity,
                          const Support &old_support,
                          const OutsideNode &outside_node, double r[NDIMS], ElementSearch &search)
{
    int e;
    // elements surrounding nn
    const int nn_nelem = old_support.size(nn);
    const int* nn_elem = old_support.patch(nn);

    // shortcut: q coincides with nn (within round-off; dd is squared
    // distance, same tolerance as the element path in nn-interpolation)
    if (dd < 1e-15) {
        e = nn_elem[0];
        bary.transform(q, e, r);
        for (int d=0; d<NDIMS; ++d)
            r[d] = (r[d] > 0.9) ? 1.0 : 0.0;
        return e;
    }

    // loop over (old) elements surrounding nn to find
    // the element that is enclosing q
    for (int j=0; j<nn_nelem; j++) {
        e = nn_elem[j];
        bary.transform(q, e, r);
        if (bary.is_inside(r)) return e;
    }

    // On a graded mesh the containing element can lie beyond the nearest node's patch.
    {
        search.start(nn_elem, nn_nelem, old_connectivity.size());
        auto &queue = search.queue;
        // Track the element where q is least outside (highest min bary coord).
        // Used post-BFS to distinguish boundary-face vs. clearly-outside vs. bug.
        int    best_e_bfs    = (nn_nelem == 0) ? 0 : nn_elem[0];
        double best_min_bary = -1e30;

        const int MAX_LAYERS = 3;
        std::size_t head = 0;
        for (int layer = 0; layer < MAX_LAYERS && head < queue.size(); ++layer) {
            const std::size_t end = queue.size();
            for (; head < end; ++head) {
                const int ee = queue[head];
                ConstConnAccessor conn = old_connectivity[ee];
                for (int m=0; m<NODES_PER_ELEM; m++) {
                    // np is a node close to q
                    int np = conn[m];
                    const int np_nelem = old_support.size(np);
                    const int* np_elem = old_support.patch(np);
                    for (int jj=0; jj<np_nelem; jj++) {
                        int candidate = np_elem[jj];
                        if (!search.enqueue_if_unseen(candidate)) continue;
                        bary.transform(q, candidate, r);
                        // min bary coord = how far inside (negative means outside)
                        double min_bary = r[0];
                        for (int d = 1; d < NDIMS; d++)
                            if (r[d] < min_bary) min_bary = r[d];
                        double last = 1.0;
                        for (int d = 0; d < NDIMS; d++) last -= r[d];
                        if (last < min_bary) min_bary = last;
                        if (min_bary > best_min_bary) {
                            best_min_bary = min_bary;
                            best_e_bfs = candidate;
                        }
                        if (bary.is_inside(r)) return candidate;
                    }
                }
            }
        }
        // BFS exhausted without finding q.
        // best_min_bary > -1e-10: q is numerically on a face (FP tolerance
        //   missed it) — use best_e_bfs directly, no fallback needed.
        if (best_min_bary > -1e-10) {
            e = best_e_bfs;
            bary.transform(q, e, r);
            return e;
        }
    }
    if (interior) return -1;
    e = nn_elem[0];
    bary.transform(old_coord[nn], e, r);
    outside_node(i, nn, e);
    return e;
}


void store_barycentric_weights(brc_t &brc, int i, const double *r)
{
    double sum = 0.;
    for (int d=0; d<NDIMS; ++d) {
        brc[i][d] = r[d];
        sum += r[d];
    }
    brc[i][NODES_PER_ELEM-1] = 1. - sum;
}

template<class OutsideNode>
void locate_interior_nodes(const int_vec &missing, const array_t &coord,
                           const Barycentric_transformation &bary, const array_t &old_coord,
                           const conn_t &old_conn, const Support &old_support, brc_t &brc, int_vec &el,
                           const std::vector<char> *affected, const OutsideNode &outside_node)
{
    array_t points(missing.size());
    for (std::size_t k=0; k<missing.size(); ++k)
        for (int d=0; d<NDIMS; ++d)
            points[k][d] = coord[missing[k]][d];
    const auto owner = bary.find_containing_elements(points,old_coord,old_conn);
    for (std::size_t k=0; k<missing.size(); ++k) {
        const int i = missing[k];
        double r[NDIMS];
        if (owner[k] >= 0) {
            el[i] = owner[k];
            bary.transform(points[k],el[i],r);
        } else {
            const int nn = -1 - el[i];
            el[i] = old_support.patch(nn)[0];
            bary.transform(old_coord[nn],el[i],r);
            if (!affected || nn >= (int)affected->size() || !(*affected)[nn])
                std::printf("Warning: prepare_interpolation: interior node %d outside the old mesh, "
                            "nearest old node %d at distance %.6g m.\n", i, nn,
                            std::sqrt(dist2<ConstArrayAccessor>(points[k], old_coord[nn])));
            outside_node(i,nn,el[i]);
        }
        store_barycentric_weights(brc,i,r);
    }
}

template<class OutsideNode>
void prepare_interpolation(const Variables &var,
                           const Barycentric_transformation &bary,
                           const array_t &old_coord,
                           const conn_t &old_connectivity,
                           const Support &old_support,
                           brc_t &brc, int_vec &el,
                           const std::vector<char> *affected_old_node,
                           const OutsideNode &outside_node)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // for each new coord point, find the enclosing old element

#ifdef NPROF_DETAIL
    nvtxRangePush("create kdtree for coord");
#endif

#if defined(ACC) && !defined(USEMPI)
    array_t point_tmp(1);
    PointCloud cloud(point_tmp);
#else
    PointCloud cloud(old_coord);
#endif

    NANOKDTree nano_kdtree(NDIMS, cloud);
    KNN kdtree(old_coord, nano_kdtree);

#ifdef NPROF_DETAIL
    nvtxRangePop();
#endif

    int max_el = 1;
    int nodes_per_block_max = std::max(kdtree.max_batch_size(max_el), 1);

    int nodes_per_block = std::min(nodes_per_block_max, var.nnode);
    int nblocks = (var.nnode + nodes_per_block - 1) / nodes_per_block;

    {
        kdtree.print_search("    Node:             ", var.nnode, max_el, nodes_per_block);

        if (nblocks > 1) {
            printf("/blk (%d x %sq)", nblocks,
                    format_with_commas((unsigned long)nodes_per_block).c_str());
            fflush(stdout);
        } else {
            printf("\n");
        }
    }

#ifdef _OPENMP
    std::vector<ElementSearch> searches(omp_get_max_threads());
#else
    ElementSearch search;
#endif
    int unresolved = 0;
    array_t block_queries;

    // bary's coeff_ is filled by an async ACC kernel; it is read on the host below
    #pragma acc wait

    for (int b = 0; b < nblocks; b++) {
        int start = b * nodes_per_block;
        int end = std::min((b + 1) * nodes_per_block, var.nnode);
        if (start >= end) continue;

        if (nblocks > 1) {printf(" %d", b+1); fflush(stdout);}
        
        block_queries.resize(end - start);
        #pragma omp parallel for default(none) shared(var, block_queries, start, end)
        for (int i = start; i < end; i++) {
            ArrayAccessor q_dst = block_queries[i - start];
            ConstArrayAccessor q_src = (*var.coord)[i];
            for (int d = 0; d < NDIMS; d++) {
                q_dst[d] = q_src[d];
            }
        }

        neighbor* neighbors = kdtree.search(block_queries, (end - start), max_el);

        #pragma omp parallel for default(none) schedule(guided) \
            shared(var, bary, old_coord, old_connectivity, old_support, el, brc, neighbors, start, end, \
                   outside_node, searches) reduction(+:unresolved)
        for (int i = start; i < end; i++) {
            
#ifdef _OPENMP
            ElementSearch &search = searches[omp_get_thread_num()];
#endif
            int local_i = i - start;
            
            ConstArrayAccessor q = (*var.coord)[i];

            int nn = neighbors[local_i].idx;
#ifdef ACC
            // The GPU search rounds positions to float. Decide coincidence
            // from the mesh coordinates before snapping interpolation weights.
            const double dd = dist2(q, old_coord[nn]);
#else
            const double dd = neighbors[local_i].dist2;
#endif

            double r[NDIMS];
            const int e = enclosing_old_element(i, q, nn, dd, (*var.bcflag)[i] == 0, bary, old_coord,
                                                old_connectivity, old_support, outside_node, r, search);
            if (e < 0) {
                // Save the nearest node before the next KNN batch reuses the buffer.
                el[i] = -1 - nn;
                ++unresolved;
            } else {
                el[i] = e;
                store_barycentric_weights(brc,i,r);
            }
        }
    }

    if (nblocks > 1) printf("\n");
    if (unresolved) {
        int_vec missing;
        missing.reserve(unresolved);
        for (int i=0; i<var.nnode; ++i)
            if (el[i] < 0) missing.push_back(i);
        locate_interior_nodes(missing,*var.coord,bary,old_coord,old_connectivity,old_support,
                              brc,el,affected_old_node,outside_node);
    }
}

// Squared distance to the facet, and its linearly interpolated reference
// elevation at the closest point. An exterior projection clamps to an edge.
double closest_surface_height(ConstArrayAccessor q, const array_t &coord, ConstConnAccessor facet,
                              const array_t &reference, double &height)
{
    constexpr int z = NDIMS - 1;
    double offset[NODES_PER_FACET][NDIMS];
    for (int i=0; i<NODES_PER_FACET; ++i)
        for (int d=0; d<NDIMS; ++d)
            offset[i][d] = coord[facet[i]][d] - q[d];

#ifdef THREED
    double a[NDIMS], b[NDIMS], normal[NDIMS], ap_cross_b[NDIMS], a_cross_ap[NDIMS];
    for (int d=0; d<NDIMS; ++d) {
        a[d] = coord[facet[1]][d] - coord[facet[0]][d];
        b[d] = coord[facet[2]][d] - coord[facet[0]][d];
    }
    for (int d=0; d<NDIMS; ++d) {
        const int i = (d+1) % NDIMS, j = (d+2) % NDIMS;
        normal[d] = a[i]*b[j] - a[j]*b[i];
        ap_cross_b[d] = offset[0][j]*b[i] - offset[0][i]*b[j];
        a_cross_ap[d] = a[j]*offset[0][i] - a[i]*offset[0][j];
    }
    const double nn = std::inner_product(normal, normal+NDIMS, normal, 0.0);
    if (nn > 0.0) {
        const double u = std::inner_product(normal, normal+NDIMS, ap_cross_b, 0.0) / nn;
        const double v = std::inner_product(normal, normal+NDIMS, a_cross_ap, 0.0) / nn;
        if (u >= 0.0 && v >= 0.0 && u+v <= 1.0) {
            height = (1.0-u-v)*reference[facet[0]][z] + u*reference[facet[1]][z] +
                     v*reference[facet[2]][z];
            const double dist = std::inner_product(normal, normal+NDIMS, offset[0], 0.0);
            return dist*dist / nn;
        }
    }
#endif

    double closest = std::numeric_limits<double>::infinity();
    height = reference[facet[0]][z];
    for (int i=0; i<(NDIMS == 2 ? 1 : NODES_PER_FACET); ++i) {
        const int j = (i+1) % NODES_PER_FACET;
        double edge[NDIMS], projected[NDIMS];
        for (int d=0; d<NDIMS; ++d)
            edge[d] = coord[facet[j]][d] - coord[facet[i]][d];
        const double length2 = std::inner_product(edge, edge+NDIMS, edge, 0.0);
        const double t = length2 == 0.0 ? 0.0 : std::clamp(
            -std::inner_product(edge, edge+NDIMS, offset[i], 0.0)/length2, 0.0, 1.0);
        for (int d=0; d<NDIMS; ++d) projected[d] = offset[i][d]+t*edge[d];
        const double distance = std::inner_product(projected, projected+NDIMS, projected, 0.0);
        if (distance < closest) {
            closest = distance;
            height = (1.0-t)*reference[facet[i]][z] + t*reference[facet[j]][z];
        }
    }
    return closest;
}

// The vertical reference is the old surface datum at the closest point,
// including where remeshing places the new surface inside the old domain.
// The reported vertical displacement includes changes to the surface shape from remeshing.
void transfer_surface_height(const Variables &var, const array_t &old_coord,
                             const conn_t &old_surface, array_t &target)
{
    if (old_surface.size() == 0) return;
    constexpr int z = NDIMS - 1;
    const array_t &reference = *var.coord0;
    const double elevation = reference[old_surface[0][0]][z];
    bool flat = true;
    for (std::size_t f=0; f<old_surface.size() && flat; ++f)
        for (int j=0; j<NODES_PER_FACET; ++j)
            flat = flat && reference[old_surface[f][j]][z] == elevation;
    if (flat) {
        for (int n=0; n<var.nnode; ++n)
            if ((*var.bcflag)[n] & BOUNDZ1) target[n][z] = elevation;
        return;
    }

    array_t centroids(old_surface.size());
    double_vec facet_radius(old_surface.size());
    double max_radius2 = 0.0;
    for (std::size_t f=0; f<old_surface.size(); ++f) {
        ConstConnAccessor facet = old_surface[f];
        for (int d=0; d<NDIMS; ++d) {
            centroids[f][d] = 0.0;
            for (int j=0; j<NODES_PER_FACET; ++j) centroids[f][d] += old_coord[facet[j]][d];
            centroids[f][d] /= NODES_PER_FACET;
        }
        double facet_radius2 = 0.0;
        for (int j=0; j<NODES_PER_FACET; ++j) {
            double radius2 = 0.0;
            for (int d=0; d<NDIMS; ++d) {
                const double delta = centroids[f][d] - old_coord[facet[j]][d];
                radius2 += delta*delta;
            }
            facet_radius2 = std::max(facet_radius2, radius2);
        }
        facet_radius[f] = std::sqrt(facet_radius2);
        max_radius2 = std::max(max_radius2, facet_radius2);
    }

    const double max_radius = std::sqrt(max_radius2);
    const PointCloud cloud(centroids);
    NANOKDTree tree(NDIMS, cloud);
    #pragma omp parallel default(none) shared(var, old_coord, old_surface, reference, target, tree, facet_radius) firstprivate(max_radius, z)
    {
        std::vector<nanoflann::ResultItem<NANOKDTree::IndexType, double>> nearby;
        #pragma omp for
        for (int n=0; n<var.nnode; ++n) {
            if (!((*var.bcflag)[n] & BOUNDZ1)) continue;
            ConstArrayAccessor q = (*var.coord)[n];
            double point[NDIMS];
            for (int d=0; d<NDIMS; ++d) point[d] = q[d];
            NANOKDTree::IndexType best_facet;
            double centroid_dist2;
            if (tree.knnSearch(point, 1, &best_facet, &centroid_dist2) != 1)
                die(EXIT_RUNTIME_LOOKUP, "No old surface facet for the reference elevation.");

            double height;
            double closest = closest_surface_height(q, old_coord, old_surface[best_facet], reference, height);
            // A closer facet's centroid is at most its own radius farther away
            // than its closest point, by the triangle inequality.
            double closest_distance = std::sqrt(closest);
            const double radius = closest_distance + max_radius;
            tree.radiusSearch(point, std::nextafter(radius*radius, std::numeric_limits<double>::infinity()),
                              nearby, nanoflann::SearchParameters(0.0f, false));
            for (const auto &candidate : nearby) {
                const auto f = candidate.first;
                if (f == best_facet) continue;
                // Screen by this facet's radius before evaluating its projection.
                // Round the bound outwards to cover squared-distance arithmetic.
                constexpr double rounding = 1.0 + 16.0 * std::numeric_limits<double>::epsilon();
                const double bound = closest_distance + facet_radius[f];
                if (candidate.second > bound * bound * rounding) continue;
                double value;
                const double distance = closest_surface_height(q, old_coord, old_surface[f], reference, value);
                if (distance < closest || (distance == closest && f < best_facet)) {
                    height = value;
                    closest = distance;
                    closest_distance = std::sqrt(distance);
                    best_facet = f;
                }
            }
            target[n][z] = height;
        }
    }
}

} // anonymous namespace

void barycentric_node_interpolation(const Param &param, Variables &var,
                                    const Barycentric_transformation &bary,
                                    const array_t &old_coord,
                                    const conn_t &old_connectivity,
                                    const conn_t &old_surface,
                                    RemeshScratch &rs)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    const int n = var.nnode;

    int_vec el(n);
    brc_t brc(n);
    rs.node_outside.assign(n, 0);
    if (!rs.basal_donor.empty())
        rs.inlet_pressure.assign(n, std::numeric_limits<double>::infinity());
    double_vec *new_ppressure = new double_vec(n);
    const double gravity = param.control.has_hydraulic_diffusion ? param.control.gravity : 0;
    prepare_interpolation(var, bary, old_coord, old_connectivity, var.support, brc, el,
                          &rs.affected_old_node, [&](int i, int donor_node, int donor_element) {
        rs.node_outside[i] = 1;
        if (gravity == 0) return;
        const int_vec &markers = (*var.elemmarkers)[donor_element];
        if (initial_porosity(param.ic, markers) == 0) return;
        const double dz = old_coord[donor_node][NDIMS-1] - (*var.coord)[i][NDIMS-1];
        if (dz == 0) return;
        if (dz > 0 && !rs.basal_donor.empty()) {
            using Donor = RemeshScratch::BasalDonor;
            const auto donor = rs.basal_donor[donor_node];
            if (donor != Donor::none) rs.inlet_pressure[i] = (*var.ppressure)[donor_node];
            if (donor == Donor::unsaturated) return;
        }
        // Extend constant Darcy potential from the donor.
        (*new_ppressure)[i] = (param.mat.fluid_rho0 * gravity) * dz;
    });

    double_vec *new_temperature = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.temperature, *new_temperature, n);

    interpolate_field(brc, el, old_connectivity, *var.ppressure, *new_ppressure, n, gravity != 0);

    double_vec *new_pending_pressure_drop = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.pending_pressure_drop, *new_pending_pressure_drop, n);

    double_vec *new_init_elem_size_n = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.init_elem_size_n, *new_init_elem_size_n, n);
    double_vec *new_refined_elem_size_n = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.refined_elem_size_n,
                      *new_refined_elem_size_n, n);

    #pragma acc wait

    array_t *new_vel = new array_t(n);
    interpolate_field(brc, el, old_connectivity, *var.vel, *new_vel, n);

    // Running mean for control.highpass_damping_*, carried like vel so the filter keeps its state.
    array_t *new_vel_highpass_mean = nullptr;
    if (var.vel_highpass_mean) {
        new_vel_highpass_mean = new array_t(n);
        interpolate_field(brc, el, old_connectivity, *var.vel_highpass_mean, *new_vel_highpass_mean, n);
    }

    array_t *new_coord0 = new array_t(n);
    interpolate_field(brc, el, old_connectivity, *var.coord0, *new_coord0, n);

    // Null when remesh() switched the SPR chain off: nothing to carry across.
    std::unique_ptr<tensor_t> new_stress_n;
    if (rs.stress_n) {
        new_stress_n = std::make_unique<tensor_t>(n);
        interpolate_field(brc, el, old_connectivity, *rs.stress_n, *new_stress_n, n);
    }

    std::unique_ptr<double_vec> new_stressyy_n;
    if (rs.stressyy_n) {
        new_stressyy_n = std::make_unique<double_vec>(n);
        interpolate_field(brc, el, old_connectivity, *rs.stressyy_n, *new_stressyy_n, n);
    }

    mark_carried(var, {FIELD(init_elem_size_n), FIELD(refined_elem_size_n), FIELD(vel),
                       FIELD(vel_highpass_mean), FIELD(coord0)});
    // The hydraulic and conservative remaps correct these later in remesh().
    if (!param.control.has_hydraulic_diffusion)
        mark_carried(var, {FIELD(ppressure), FIELD(pending_pressure_drop)});
    if (!param.mesh.conservative_temperature_remap && !var.fixed_stress_buffer)
        mark_carried(var, {FIELD(temperature)});

    delete var.temperature;
    var.temperature = new_temperature;

    delete var.ppressure;
    var.ppressure = new_ppressure;

    delete var.pending_pressure_drop;
    var.pending_pressure_drop = new_pending_pressure_drop;

    delete var.init_elem_size_n;
    var.init_elem_size_n = new_init_elem_size_n;
    delete var.refined_elem_size_n;
    var.refined_elem_size_n = new_refined_elem_size_n;

    #pragma acc wait

    transfer_surface_height(var, old_coord, old_surface, *new_coord0);
    if (param.mesh.remeshing_option != 13) {  // Option 13 restores horizontal displacement separately.
        // A reconstructed boundary extends horizontal displacement from the fallback point.
        for (int i = 0; i < n; ++i) {
            if (!rs.node_outside[i] || (*var.bcflag)[i] == 0) continue;
            ConstConnAccessor conn = old_connectivity[el[i]];
            for (int d = 0; d < NDIMS - 1; ++d) {
                double old_x = 0;
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    old_x += brc[i][j] * old_coord[conn[j]][d];
                (*new_coord0)[i][d] += (*var.coord)[i][d] - old_x;
            }
        }
    }

    delete var.vel;
    var.vel = new_vel;

    if (var.vel_highpass_mean) {
        delete var.vel_highpass_mean;
        var.vel_highpass_mean = new_vel_highpass_mean;
    }

    delete var.coord0;
    var.coord0 = new_coord0;

    if (rs.stress_remap_acceleration) {
        auto acceleration = std::make_unique<array_t>(n);
        interpolate_field(brc, el, old_connectivity, *rs.stress_remap_acceleration, *acceleration, n);
        #pragma acc wait
        rs.stress_remap_acceleration = std::move(acceleration);
    }

    rs.stress_n = std::move(new_stress_n);
    rs.stressyy_n = std::move(new_stressyy_n);

    // The averaged velocity, as the velocity, and the averaged stress's SPR nodal stress.
    if (rs.averages) {
        array_t new_avg_vel(n);
        interpolate_field(brc, el, old_connectivity, rs.averages->velocity, new_avg_vel, n);
        std::unique_ptr<tensor_t> new_avg_stress_n;
        if (rs.avg_stress_n) {
            new_avg_stress_n = std::make_unique<tensor_t>(n);
            interpolate_field(brc, el, old_connectivity, *rs.avg_stress_n, *new_avg_stress_n, n);
        }
        #pragma acc wait
        rs.averages->velocity = std::move(new_avg_vel);
        rs.avg_stress_n = std::move(new_avg_stress_n);
    }

}
