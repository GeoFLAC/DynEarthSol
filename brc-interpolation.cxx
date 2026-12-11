#include "algorithm"
#include "iostream"
#include "unordered_set"
#include <memory>
#include <numeric>

#include "constants.hpp"
#include "parameters.hpp"

#include "barycentric-fn.hpp"
#include "utils.hpp"
#include "knn.hpp"
#include "brc-interpolation.hpp"
#include "matprops.hpp"
#include "remesh-scratch.hpp"

namespace { // anonymous namespace

using brc_t = Array2D<double,NODES_PER_ELEM>;

// How far inside an element a point lies: its smallest barycentric coordinate r, the last being
// 1 less the others (negative outside).
double min_bary_coord(const double *r)
{
    double min_bary = r[0], last = 1.0;
    for (int d = 0; d < NDIMS; d++) {
        if (r[d] < min_bary) min_bary = r[d];
        last -= r[d];
    }
    return (last < min_bary) ? last : min_bary;
}

// A point whose min_bary_coord is above -ON_FACE lies on a face of the element, to round-off; above
// -ON_CURVED_FACE with mesh.geometry_option 1, whose remeshed oblique walls sit off the old facets
// (a heuristic).
constexpr double ON_FACE = 1e-10, ON_CURVED_FACE = 1e-8;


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


// The old element that encloses new node i at q, with q's barycentric coordinates in r: one
// around q's nearest old node nn (at squared distance dd), then a capped search outward, else
// the element of nn with nn's own coordinates, and outside_node is notified. If curved
// (mesh.geometry_option 1), q within ON_CURVED_FACE of a face takes that element.
template<class OutsideNode>
static int enclosing_old_element(int i, ConstArrayAccessor q, int nn, double dd, bool interior,
                                 bool curved,
                                 const Barycentric_transformation &bary,
                                 const array_t &old_coord, const conn_t &old_connectivity,
                                 const Support &old_support,
                                 const std::vector<char> *affected_old_node,
                                 const OutsideNode &outside_node, double r[NDIMS])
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

    // loop over (old) elements surrounding nn to find the element that is enclosing q;
    // if curved, track how far q is outside each (min bary coord) for the on-face test
    // below, which these elements must enter as the BFS's do
    int    best_e_patch    = (nn_nelem == 0) ? 0 : nn_elem[0];
    double best_patch_bary = -1e30;
    for (int j=0; j<nn_nelem; j++) {
        e = nn_elem[j];
        bary.transform(q, e, r);
        if (bary.is_inside(r)) {
        // std::cout << e << " ";
        // print(std::cout, r, NDIMS);
        // std::cout << '\n';
            return e;
        }
        if (!curved) continue;
        const double min_bary = min_bary_coord(r);
        if (min_bary > best_patch_bary) {
            best_patch_bary = min_bary;
            best_e_patch = e;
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
        // If curved, the nearest node's elements are tested too (ON_CURVED_FACE).
        int    best_e_bfs    = curved ? best_e_patch : ((nn_nelem == 0) ? 0 : nn_elem[0]);
        double best_min_bary = curved ? best_patch_bary : -1e30;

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
                        const double min_bary = min_bary_coord(r);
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
        // BFS exhausted without finding q. On a face (ON_FACE, ON_CURVED_FACE), q takes
        // best_e_bfs directly, no fallback needed.
        if (best_min_bary > -(curved ? ON_CURVED_FACE : ON_FACE)) {
            e = best_e_bfs;
            bary.transform(q, e, r);
            if (best_min_bary <= -ON_FACE)
                outside_node(i, nn, e, false);   // inflow restore, without nearest-node fallback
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
    e = nn_elem[0];
    bary.transform(old_coord[nn], e, r);
    outside_node(i, nn, e, true);
    return e;
}


template<class OutsideNode>
void prepare_interpolation(const Param& param, const Variables &var,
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

        // enclosing_old_element's on-face test: wider with mesh.geometry_option 1
        const bool curved = (param.mesh.geometry_option != 0);
        #pragma omp parallel for default(none) schedule(guided) \
            shared(var, bary, old_coord, old_connectivity, old_support, el, brc, neighbors, start, end, \
                   affected_old_node, outside_node) firstprivate(curved)
        for (int i = start; i < end; i++) {
            
            int local_i = i - start;
            
            ConstArrayAccessor q = (*var.coord)[i];

            int nn = neighbors[local_i].idx;
            double dd = neighbors[local_i].dist2;

            double r[NDIMS];
            const int e = enclosing_old_element(i, q, nn, dd, (*var.bcflag)[i] == 0, curved, bary,
                                                old_coord, old_connectivity, old_support,
                                                affected_old_node, outside_node, r);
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
    double_vec *new_ppressure = new double_vec(n);
    const double gravity = param.control.has_hydraulic_diffusion ? param.control.gravity : 0;
    prepare_interpolation(param, var, bary, old_coord, old_connectivity, var.support, brc, el,
                          &rs.affected_old_node, [&](int i, int donor_node, int donor_element, bool copied) {
        rs.node_outside[i] = copied ? 1 : 2;
        if (!copied || gravity == 0) return;
        const int_vec &markers = (*var.elemmarkers)[donor_element];
        if (initial_porosity(param.ic, markers) == 0) return;
        const double dz = old_coord[donor_node][NDIMS-1] - (*var.coord)[i][NDIMS-1];
        if (dz == 0) return;
        // Extend constant Darcy potential with the donor element's fluid weight.
        const double density = MatProps::rho_fluid_reference(param.mat.fluid_rho0, markers,
                                                            &param.ic.porosity);
        (*new_ppressure)[i] = (density * gravity) * dz;
    });

    double_vec *new_temperature = new double_vec(n);
    interpolate_field(brc, el, old_connectivity, *var.temperature, *new_temperature, n);

    interpolate_field(brc, el, old_connectivity, *var.ppressure, *new_ppressure, n, gravity != 0);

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

    // The surface datum and the horizontal extension take +z as up, so they apply to a box
    // (mesh.geometry_option 0); a spherical domain keeps the interpolated reference.
    if (param.mesh.geometry_option == 0) {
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
    }

    delete var.vel;
    var.vel = new_vel;

    delete var.coord0;
    var.coord0 = new_coord0;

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


void barycentric_node_interpolation_forT(const Param& param, const Variables &var,
                                         const Barycentric_transformation &bary,
                                         const array_t &input_coord,
                                         const conn_t &input_connectivity,
                                         const Support &input_support,
					 const double_vec &inputtemperature,
					 double_vec &outputtemperature)
{
    int_vec el(var.nnode);
    brc_t brc(var.nnode);
    prepare_interpolation(param, var, bary, input_coord, input_connectivity, input_support, brc, el,
                          nullptr, [](int, int, int, bool) {});

    interpolate_field(brc, el, input_connectivity, inputtemperature, outputtemperature, var.nnode);

    #pragma acc wait
}
