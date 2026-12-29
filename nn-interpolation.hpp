#ifndef DYNEARTHSOL3D_NN_INTERPOLATION_HPP
#define DYNEARTHSOL3D_NN_INTERPOLATION_HPP

using nn_t = Array2D<int, 32>;
using ratio_t = Array2D<double, 32>;

class KNN;
struct RemeshScratch;

// The element that holds each query, or -1 where none of the max_el elements nearest to the query
// does. kdtree holds the centers of the elements of bary.
void find_enclosing_elements(KNN &kdtree, const Barycentric_transformation &bary,
                             const array_t &queries, int nquery, int max_el,
                             Array2D<int,1> &elem);

// The element pass (is_surface false) fills rs.split_parent and rs.remesh_is_changed and carries
// rs.spr_blend_weight and rs.spr_p_ref_old to the new elements (remesh-scratch.hpp).
void nearest_neighbor_interpolation(Variables &var,
                                    const Barycentric_transformation &bary,
                                    const array_t &old_coord,
                                    const conn_t &old_connectivity,
                                    RemeshScratch &rs,
                                    const bool is_surface = false);

#endif
