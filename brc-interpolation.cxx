#include "algorithm"
#include "iostream"
#include "unordered_set"
#include <memory>

#include "constants.hpp"
#include "parameters.hpp"

#include "barycentric-fn.hpp"
#include "utils.hpp"
#include "knn.hpp"
#include "brc-interpolation.hpp"
#include "remesh-scratch.hpp"

namespace { // anonymous namespace

using brc_t = Array2D<double,NODES_PER_ELEM>;


void interpolate_field(const brc_t &brc, const int_vec &el, const conn_t &connectivity,
                       const double_vec &source, double_vec &target, int ntarget)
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
        double result = 0;
        for (int j=0; j<NODES_PER_ELEM; j++) {
            result += source[conn[j]] * brc[i][j];
        }
        target[i] = result;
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


// The old element that encloses new node i at q, with q's barycentric coordinates in r: one
// around q's nearest old node nn (at squared distance dd), then a capped search outward, else
// the element of nn with nn's own coordinates, and i is marked in outside_nodes.
static int enclosing_old_element(int i, ConstArrayAccessor q, int nn, double dd, bool interior,
                                 const Barycentric_transformation &bary,
                                 const array_t &old_coord, const conn_t &old_connectivity,
                                 const Support &old_support,
                                 const std::vector<char> *affected_old_node,
                                 std::vector<char> *outside_nodes, double r[NDIMS])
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
        // r should be a permutation of [1, 0, 0]
        // normalize r to remove round-off error
        for (int d=0; d<NDIMS; d++)
            r[d] = (r[d] > 0.9) ? 1 : 0;

        return e;
    }

    // loop over (old) elements surrounding nn to find
    // the element that is enclosing q
    for (int j=0; j<nn_nelem; j++) {
        e = nn_elem[j];
        bary.transform(q, e, r);
        if (bary.is_inside(r)) {
        // std::cout << e << " ";
        // print(std::cout, r, NDIMS);
        // std::cout << '\n';
            return e;
        }
    }

    /* not_found */

    {
        /* Situation: q is in the upper element, but its nearest point is o!
        * we won't find the enclosing element with the method above
        *     x
        *    / \   <-- this is a large triangle
        *   / q                            \
        *  x---- x
        *   \-o-/   <-- this is a small triangle
        *
        * True Breadth-First Search (BFS) outward from nn's element support, 
        * expanding level by level.
        * The one-level expansion above fails when q lies in a large old element
        * whose nearest node nn is not one of its vertices (common after aggressive
        * 3D remeshing that places new nodes far from any existing node).
        * BFS visits neighbors level-by-level (capped by MAX_LAYERS below) and will
        * typically find the enclosing element even after aggressive remeshing. If
        * the capped search does not find q, it may be outside the old domain and
        * will fall through to the nearest-node fallback below.
        */
        std::unordered_set<int> visited(nn_elem, nn_elem + nn_nelem);
        int_vec frontier(nn_elem, nn_elem + nn_nelem);
        // Track the element where q is least outside (highest min bary coord).
        // Used post-BFS to distinguish boundary-face vs. clearly-outside vs. bug.
        int    best_e_bfs    = (nn_nelem == 0) ? 0 : nn_elem[0];
        double best_min_bary = -1e30;

        const int MAX_LAYERS = 3;
        for (int layer = 0; layer < MAX_LAYERS && !frontier.empty(); layer++) {
            int_vec next_frontier;
            for (int ee : frontier) {
                ConstConnAccessor conn = old_connectivity[ee];
                for (int m=0; m<NODES_PER_ELEM; m++) {
                    // np is a node close to q
                    int np = conn[m];
                    const int np_nelem = old_support.size(np);
                    const int* np_elem = old_support.patch(np);
                    for (int jj=0; jj<np_nelem; jj++) {
                        int candidate = np_elem[jj];
                        if (!visited.insert(candidate).second) continue;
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
                        if (bary.is_inside(r)) {
                            e = candidate;
                            return e;
                        }
                        next_frontier.push_back(candidate);
                    }
                }
            }
            frontier = std::move(next_frontier);
        }
        // BFS exhausted without finding q.
        // best_min_bary > -1e-10: q is numerically on a face (FP tolerance
        //   missed it) — use best_e_bfs directly, no fallback needed.
        if (best_min_bary > -1e-10) {
            e = best_e_bfs;
            bary.transform(q, e, r);
            return e;
        }
        // Otherwise the nearest-node fallback below is used. Warn only for an interior
        // node whose nearest old node is not flagged in affected_old_node: a boundary
        // node may sit just outside the old mesh after remeshing (a restored wall, a
        // regenerated top or bottom).
        const bool near_affected_old_node =
            affected_old_node && nn >= 0 && nn < (int)affected_old_node->size()
            && (*affected_old_node)[nn];
        if (interior && !near_affected_old_node) {
            printf("Warning: prepare_interpolation: interior node %d (bcflag=0) "
                   "not found after capped BFS (MAX_LAYERS=%d; %zu/%d elements searched), "
                   "best_min_bary=%.3e. Mesh connectivity may be broken.\n",
                   i, MAX_LAYERS, visited.size(), (int)old_connectivity.size(), best_min_bary);
        }
    }
    {
    //std::cout << "New node is outside of the old domain. \n";

        // Situation: q must be outside the old domain
        // using nearest old_coord instead
        e = nn_elem[0];
        bary.transform(old_coord[nn], e, r);
        // RemeshScratch::node_outside; per-i write, thread-safe
        if (outside_nodes)
            (*outside_nodes)[i] = 1;
        return e;
    }
}


void prepare_interpolation(const Variables &var,
                           const Barycentric_transformation &bary,
                           const array_t &old_coord,
                           const conn_t &old_connectivity,
                           const Support &old_support,
                           brc_t &brc, int_vec &el,
                           const std::vector<char> *affected_old_node,
                           std::vector<char> *outside_nodes)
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
                   affected_old_node, outside_nodes)
        for (int i = start; i < end; i++) {
            
            int local_i = i - start;
            
            ConstArrayAccessor q = (*var.coord)[i];

            int nn = neighbors[local_i].idx;
            double dd = neighbors[local_i].dist2;

            double r[NDIMS];
            const int e = enclosing_old_element(i, q, nn, dd, (*var.bcflag)[i] == 0, bary, old_coord,
                                                old_connectivity, old_support, affected_old_node,
                                                outside_nodes, r);
            el[i] = e;
            double sum = 0;
            for (int d=0; d<NDIMS; d++) {
                brc[i][d] = r[d];
                sum += r[d];
            }
            brc[i][NODES_PER_ELEM-1] = 1 - sum;
        }
    }

    if (nblocks > 1) printf("\n");

    // print(std::cout, *var.coord);
    // std::cout << '\n';
    // print(std::cout, el);
    // std::cout << '\n';
    // print(std::cout, bar);
    // std::cout << '\n';
}

// The vertical reference on the free surface is a trace of the old surface field.
// Bulk weights may sample below that surface, even when the containing element exists.
void transfer_surface_height(const Variables &var, const array_t &old_coord,
                             const conn_t &old_connectivity, const int_vec &old_top,
                             const brc_t &brc, const int_vec &el, const std::vector<char> &outside,
                             array_t &target)
{
    if (old_top.empty()) return;
    const int z = NDIMS - 1;
    const array_t &reference = *var.coord0;
    const double elevation = reference[old_top.front()][z];
    if (std::all_of(old_top.begin(), old_top.end(), [&](int n) { return reference[n][z] == elevation; })) {
        for (int n = 0; n < var.nnode; ++n)
            if ((*var.bcflag)[n] & BOUNDZ1) target[n][z] = elevation;
        return;
    }

    std::vector<char> was_top(old_coord.size(), 0);
    for (int n : old_top) was_top[n] = 1;
    int_vec fallback;
    for (int n = 0; n < var.nnode; ++n) {
        if (!((*var.bcflag)[n] & BOUNDZ1)) continue;
        ConstConnAccessor conn = old_connectivity[el[n]];
        if (outside[n]) {
            // The largest weight identifies the nearest node used for the bulk fallback.
            int nearest = 0;
            for (int j = 1; j < NODES_PER_ELEM; ++j)
                if (brc[n][j] > brc[n][nearest]) nearest = j;
            if (was_top[conn[nearest]]) target[n][z] = reference[conn[nearest]][z];
            else fallback.push_back(n);
            continue;
        }

        // Restrict the bulk stencil to the surface vertices and normalise it on that simplex.
        double weight = 0.0, height = 0.0;
        bool surface_only = true;
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const double w = brc[n][j];
            if (w == 0.0) continue;
            if (!was_top[conn[j]] || w < 0.0) {
                surface_only = false;
                continue;
            }
            weight += w;
            height += w * reference[conn[j]][z];
        }
        if (surface_only && weight > 0.0) continue;
        if (weight > 0.0) target[n][z] = height / weight;
        else fallback.push_back(n);
    }
    if (fallback.empty()) return;

    // An interior stencil has no trace. Extend the nearest old surface datum in current coordinates.
    array_t points(old_top.size());
    for (std::size_t i = 0; i < old_top.size(); ++i)
        for (int d = 0; d < NDIMS; ++d) points[i][d] = old_coord[old_top[i]][d];
    const PointCloud cloud(points);
    const NANOKDTree tree(NDIMS, cloud);
    for (int n : fallback) {
        double q[NDIMS];
        for (int d = 0; d < NDIMS; ++d) q[d] = (*var.coord)[n][d];
        std::size_t nearest;
        double distance;
        KNNResultSet result(1);
        result.init(&nearest, &distance);
        if (!tree.findNeighbors(result, q))
            die(EXIT_RUNTIME_LOOKUP, "No old surface node for the reference elevation.");
        target[n][z] = reference[old_top[nearest]][z];
    }
}

} // anonymous namespace

void barycentric_node_interpolation(const Param &param, Variables &var,
                                    const Barycentric_transformation &bary,
                                    const array_t &old_coord,
                                    const conn_t &old_connectivity,
                                    const int_vec &old_top,
                                    RemeshScratch &rs)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    const int n = var.nnode;

    int_vec el(n);
    brc_t brc(n);
    rs.node_outside.assign(n, 0);
    prepare_interpolation(var, bary, old_coord, old_connectivity, var.support, brc, el,
                          &rs.affected_old_node, &rs.node_outside);

    double_vec *new_temperature = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.temperature, *new_temperature, n);

    double_vec *new_ppressure = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.ppressure, *new_ppressure, n);

    double_vec *new_dppressure = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.dppressure, *new_dppressure, n);

    double_vec *new_init_elem_size_n = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.init_elem_size_n, *new_init_elem_size_n, n);
    double_vec *new_refined_elem_size_n = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.refined_elem_size_n,
                      *new_refined_elem_size_n, n);

    #pragma acc wait

    array_t *new_vel = new array_t(n);
    interpolate_field(brc, el, old_connectivity, *var.vel, *new_vel, n);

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

    delete var.temperature;
    var.temperature = new_temperature;

    delete var.ppressure;
    var.ppressure = new_ppressure;

    delete var.dppressure;
    var.dppressure = new_dppressure;

    delete var.init_elem_size_n;
    var.init_elem_size_n = new_init_elem_size_n;
    delete var.refined_elem_size_n;
    var.refined_elem_size_n = new_refined_elem_size_n;

    #pragma acc wait

    transfer_surface_height(var, old_coord, old_connectivity, old_top, brc, el, rs.node_outside,
                            *new_coord0);
    if (param.mesh.remeshing_option != 13) {  // Option 13 restores horizontal displacement separately.
        // Outside the old mesh, extend horizontal displacement from the fallback point.
        for (int i = 0; i < n; ++i) {
            if (!rs.node_outside[i] || !((*var.bcflag)[i] & BOUNDZ1)) continue;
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

    delete var.coord0;
    var.coord0 = new_coord0;

    rs.stress_n = std::move(new_stress_n);
    rs.stressyy_n = std::move(new_stressyy_n);

}


void barycentric_node_interpolation_forT(const Variables &var,
                                         const Barycentric_transformation &bary,
                                         const array_t &input_coord,
                                         const conn_t &input_connectivity,
                                         const Support &input_support,
					 const double_vec &inputtemperature,
					 double_vec &outputtemperature)
{
    int_vec el(var.nnode);
    brc_t brc(var.nnode);
    prepare_interpolation(var, bary, input_coord, input_connectivity, input_support, brc, el,
                          nullptr, nullptr);

    interpolate_field(brc, el, input_connectivity, inputtemperature, outputtemperature, var.nnode);

    #pragma acc wait
}
