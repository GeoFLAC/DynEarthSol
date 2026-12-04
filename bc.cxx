#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <memory>
#include <unordered_map>
#include <iomanip>
#include <math.h>
#include "constants.hpp"
#include "parameters.hpp"
#include "mpi_simulation.hpp"
#include "matprops.hpp"
#include "hydraulics.hpp"
#include "markerset.hpp"
#include "barycentric-fn.hpp"
#include "geometry.hpp"
#include "utils.hpp"
#ifdef HAS_GOSPL_CPP_INTERFACE
#include "gospl_driver/gospl-driver.hpp"
#endif


#include "bc.hpp"


namespace {

#pragma acc routine seq
void normal_vector_of_facet(ConstArrayIndirectAccessor facet_coord, double *normal, double &zcenter)
{
#ifdef THREED
    // vectors: n0-n1 and n0-n2
    double v01[NDIMS], v02[NDIMS];
    for (int i=0; i<NDIMS; ++i) {
        v01[i] = facet_coord[1][i] - facet_coord[0][i];
        v02[i] = facet_coord[2][i] - facet_coord[0][i];
    }

    // the outward normal vector is parallel to the cross product
    // of v01 and v02, with magnitude = area of the triangle
    normal[0] = (v01[1] * v02[2] - v01[2] * v02[1]) / 2;
    normal[1] = (v01[2] * v02[0] - v01[0] * v02[2]) / 2;
    normal[2] = (v01[0] * v02[1] - v01[1] * v02[0]) / 2;

    zcenter = (facet_coord[0][2] + facet_coord[1][2] + facet_coord[2][2]) / NODES_PER_FACET;
#else
    // the edge vector
    double v01[NDIMS];
    for (int i=0; i<NDIMS; ++i) {
        v01[i] = facet_coord[1][i] - facet_coord[0][i];
    }

    // the normal vector to the edge, pointing outward
    normal[0] = v01[1];
    normal[1] = -v01[0];

    zcenter = (facet_coord[0][1] + facet_coord[1][1]) / NODES_PER_FACET;
#endif
}

}

#pragma acc routine seq
bool is_on_boundary(const uint_vec &bcflag, int node)
{
    uint flag = bcflag[node];
    return flag & BOUND_ANY;
}


double find_max_vbc(const BC &bc)
{
    double max_vbc_val = 1e-12; // equal to 0.03 mm/yr
    if (bc.vbc_x0 % 2 == 1 || bc.vbc_x0 == 4)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_x0));
    if (bc.vbc_x1 % 2 == 1 || bc.vbc_x1 == 4)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_x1));
    if (bc.vbc_y0 % 2 == 1 || bc.vbc_y0 == 4)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_y0));
    if (bc.vbc_y1 % 2 == 1 || bc.vbc_y1 == 4)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_y1));
    if (bc.vbc_z0 % 2 == 1 || bc.vbc_z0 == 4)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_z0));
    if (bc.vbc_z1 % 2 == 1 || bc.vbc_z1 == 4)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_z1));
    if (bc.vbc_n0 % 2 == 1)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_n0));
    if (bc.vbc_n1 % 2 == 1)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_n1));
    if (bc.vbc_n2 % 2 == 1)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_n2));
    if (bc.vbc_n3 % 2 == 1)
        max_vbc_val = std::max(max_vbc_val, std::fabs(bc.vbc_val_n3));

    return max_vbc_val;
}


void create_boundary_normals(const Variables &var, array_t &bnormals,
                             double_vec& edge_vec, int* edge_slot)
{
    /* This subroutine finds the outward normal unit vectors of boundaries.
     * There are two types of boundaries: ibound{x,y,z}? and iboundn?.
     * The first type ibound{x,y,z}? has well defined "normal" direction
     * as their name implied. Thus they can be curved. (Ex. the top boundary
     * can have topography.)
     * The second type iboundn?, on the other hand, must be a plane so that
     * their vbc are well defined.
     *
     * If the normal component of the boundary velocity is fixed, the boundary
     * normal will not change with time.
     */

    #pragma acc wait

    for (int i=0; i<nbdrytypes; i++) {
        double normal[NDIMS] = {0};
        if (var.bfacets[i]->size() == 0) continue;

        for (auto j=var.bfacets[i]->begin(); j<var.bfacets[i]->end(); ++j) {
            int e = j->first;
            int f = j->second;
            double tmp;

            int idx[NODES_PER_FACET];
            for (int k=0; k<NODES_PER_FACET; ++k)
                idx[k] = (*var.connectivity)[e][NODE_OF_FACET[f][k]];

            ConstArrayIndirectAccessor facet_coord = var.coord->view_const(idx);

            normal_vector_of_facet(facet_coord, normal, tmp);

            // make an unit vector
            double len = 0;
            for(int d=0; d<NDIMS; d++)
                len += normal[d] * normal[d];

            len = std::sqrt(len);
            for(int d=0; d<NDIMS; d++)
                normal[d] = normal[d] / len;

            if (j == var.bfacets[i]->begin()) {
                for(int d=0; d<NDIMS; d++)
                    bnormals[i][d] = normal[d];

                if (i < iboundn0) break; // slant boundaries start at iboundn0, other boundary can be curved
            }
            else {
                // Make sure the boundary is a plane, ie. all facets have the same normal vector.
                const double eps2 = 1e-12;
                double diff2 = 0;
                for(int d=0; d<NDIMS; d++)
                    diff2 += (bnormals[i][d] - normal[d]) * (bnormals[i][d] - normal[d]);
                if (diff2 > eps2) {
                    std::cerr << "Error: boundary " << i << " is curved.\n";
                    std::cerr << "Got  -  Expected\n";
                    std::cerr << bnormals[i][0] << " - " << normal[0] << '\n';
                    std::cerr << bnormals[i][1] << " - " << normal[1] << '\n';
#ifdef THREED
                    std::cerr << bnormals[i][2] << " - " << normal[2] << '\n';
#endif
                    die(EXIT_MESH_QUALITY);
                }
            }
        }
    }

    // -1 = this pair of boundaries shares no edge. Only pairs with facets on both sides
    // get an entry, so the table is sparse and the absent case has to be representable.
    std::fill_n(edge_slot, nbdrytypes * nbdrytypes, -1);
    edge_vec.clear();

    for (int i=0; i<nbdrytypes; i++) {
        if (var.bfacets[i]->size() == 0) continue;

        const double eps = 1e-15;
        for (int j=i+1; j<nbdrytypes; j++) {
            if (var.bfacets[j]->size() == 0) continue;
            double_vec s (NDIMS);  // intersection of two boundaries
                                            // whole-application lifetime, no need to delete manually
#ifdef THREED
            // quick path: both walls are vertical
            if (std::abs((*var.bnormals)[i][NDIMS-1]) < eps &&
                std::abs((*var.bnormals)[j][NDIMS-1]) < eps) {
                s[0] = s[1] = 0;
                s[NDIMS-1] = 1;
            }
            else {
                // cross product of 2 normal vectors
                s[0] = (*var.bnormals)[i][1]*(*var.bnormals)[j][2] - (*var.bnormals)[i][2]*(*var.bnormals)[j][1];
                s[1] = (*var.bnormals)[i][2]*(*var.bnormals)[j][0] - (*var.bnormals)[i][0]*(*var.bnormals)[j][2];
                s[2] = (*var.bnormals)[i][0]*(*var.bnormals)[j][1] - (*var.bnormals)[i][1]*(*var.bnormals)[j][0];
            }
#else
            // 2D
            s[0] = 0;
            s[1] = 1;
#endif
            edge_slot[i*nbdrytypes + j] = edge_vec.size() / NDIMS;
            edge_vec.push_back(s[0]);
            edge_vec.push_back(s[1]);
#ifdef THREED
            edge_vec.push_back(s[2]);
#endif
        }
    }

    // apply_vbcs projects the velocity onto this edge for any node flagged on both
    // boundaries of a pair, from inside a device kernel that can neither report nor
    // abort. A pair can be flagged on a node while the loop above skipped it -- either
    // boundary having no facets is enough -- and the constraint is then dropped in
    // silence. Report it here, the last place with somewhere to say it, for the pairs
    // the kernel can actually ask about.
    for (int ib=iboundn0; ib<=iboundn3; ib++) {
        if (var.vbc_types[ib] != 1 && var.vbc_types[ib] != 11) continue;
        for (int ic=iboundx0; ic<ib; ic++) {
            if (var.vbc_types[ic] != 1) continue;
            if (edge_slot[ic*nbdrytypes + ib] >= 0) continue;
            for (int n=0; n<var.nnode; ++n) {
                uint flag = (*var.bcflag)[n];
                if (!(flag & (1U << ib)) || !(flag & (1U << ic))) continue;
                std::cerr << "Warning: boundaries " << ic << " and " << ib << " meet at node "
                          << n << " but share no edge; apply_vbcs leaves the edge-parallel "
                          << "velocity constraint unapplied there\n";
                break;
            }
        }
    }
}


namespace {
#pragma acc routine seq
void project_boundary_intersection(const Variables& var, int ic, int ib,
                                   ConstArrayAccessor n, ArrayAccessor v, bool normalized,
                                   double prescribed_normal)
{
    if (normalized) {
        // Add the new affine normal constraint while preserving the normal
        // component fixed by the earlier boundary. This retains imposed motion
        // at edges; projecting onto an edge through the origin would erase it.
        double earlier[NDIMS] = {}, current[NDIMS] = {};
        if (ic < iboundn0) {
            const int direction = ic <= iboundx1 ? 0 : (ic <= iboundy1 ? 1 : NDIMS-1);
            earlier[direction] = 1;
        } else {
            for (int d=0; d<NDIMS; ++d) earlier[d] = (*var.bnormals)[ic][d];
            if (var.vbc_types[ic] == 11) earlier[NDIMS-1] = 0;
        }
        double aa = 0, bb = 0;
        for (int d=0; d<NDIMS; ++d) {
            current[d] = (var.vbc_types[ib] == 11 && d == NDIMS-1) ? 0 : n[d];
            aa += earlier[d]*earlier[d];
            bb += current[d]*current[d];
        }
        if (!(aa > 0 && bb > 0)) return; // invalid normals rejected before kernel
        double ab = 0, vn = 0;
        for (int d=0; d<NDIMS; ++d) {
            earlier[d] /= std::sqrt(aa);
            current[d] /= std::sqrt(bb);
            ab += earlier[d]*current[d];
            vn += v[d]*current[d];
        }
        const double determinant = 1-ab*ab;
        const double delta = prescribed_normal-vn;
        for (int d=0; d<NDIMS; ++d)
            v[d] += determinant > 1e-12
                ? delta*(current[d]-ab*earlier[d])/determinant
                : delta*current[d]; // parallel normals: later boundary wins
        return;
    }
    // Otherwise keep only the velocity component along the precomputed edge.
    const int slot = var.edge_slot[ic*nbdrytypes + ib];
    if (slot < 0) return;
    const double* edge = &var.edge_vec[slot*NDIMS];
    double ve = 0;
    for (int d=0; d<NDIMS; ++d) ve += v[d]*edge[d];
    for (int d=0; d<NDIMS; ++d) v[d] = ve*edge[d];
}
}

// Normal velocity apply_vbcs prescribes on side wall t (0 = x0, 1 = x1, 2 = y0, 3 = y1) at
// time_in_yr, before the 2D depth profile and homogeneous constraints: vbc_val_* times the wall's
// period table; 0 for a code that leaves it free or holds it at 0 (1, 3, 6 set it, and 7 in 3D).
namespace {
double side_wall_normal_vbc(const BC &bc, int t, double time_in_yr)
{
    const bool lo = (t % 2 == 0), y = (t >= 2);
    const int code = y ? (lo ? bc.vbc_y0 : bc.vbc_y1) : (lo ? bc.vbc_x0 : bc.vbc_x1);
#ifdef THREED
    if (code != 1 && code != 3 && code != 6 && code != 7) return 0.;
#else
    if (code != 1 && code != 3 && code != 6) return 0.;
#endif
    const double v = y ? (lo ? bc.vbc_val_y0 : bc.vbc_val_y1)
                       : (lo ? bc.vbc_val_x0 : bc.vbc_val_x1);
    const double_vec &time = y ? (lo ? bc.vbc_period_y0_time_in_yr : bc.vbc_period_y1_time_in_yr)
                               : (lo ? bc.vbc_period_x0_time_in_yr : bc.vbc_period_x1_time_in_yr);
    const double_vec &ratio = y ? (lo ? bc.vbc_period_y0_ratio : bc.vbc_period_y1_ratio)
                                : (lo ? bc.vbc_period_x0_ratio : bc.vbc_period_x1_ratio);
    return v * period_value<true>(time, ratio, time_in_yr);
}

int active_top_vbc(const BC &bc, const Variables &var)
{
    return var.time > var.vbc_val_z1_loading_period ? 0 : bc.vbc_z1;
}
} // anonymous namespace

// True if side_wall_normal_vbc points into the domain (lower wall: > 0; upper wall: < 0).
bool side_wall_vbc_is_inflow(const BC &bc, int t, double time_in_yr)
{
    const double v = side_wall_normal_vbc(bc, t, time_in_yr);
    return (t % 2 == 0) ? (v > 0.) : (v < 0.);
}

// True if side_wall_normal_vbc points out of the domain (lower wall: < 0; upper wall: > 0).
bool side_wall_vbc_is_outflow(const BC &bc, int t, double time_in_yr)
{
    const double v = side_wall_normal_vbc(bc, t, time_in_yr);
    return (t % 2 == 0) ? (v < 0.) : (v > 0.);
}

double_vec velocity_boundary_controls(const Param &param, const Variables &var)
{
    const BC &bc = param.bc;
    // Checkpoint order. Evaluate periods at the checkpoint's physical time.
    double_vec controls = {static_cast<double>(active_top_vbc(bc, var)),
                           bc.vbc_val_x0_l, bc.vbc_val_x1_l};
    controls.insert(controls.end(), var.vbc_types, var.vbc_types + nbdrytypes);
    controls.insert(controls.end(), var.vbc_values, var.vbc_values + nbdrytypes);
    for (int t = 0; t < NSIDEWALL; ++t)
        controls.push_back(side_wall_normal_vbc(bc, t, var.time / YEAR2SEC));
#ifdef THREED
    controls.push_back(bc.vbc_val_y0_l);
    controls.push_back(bc.vbc_val_y1_l);
#else
    controls.push_back(bc.bottom_shear_zone_thickness);
    for (const double_vec *profile : {&var.vbc_vertical_div_x0, &var.vbc_vertical_div_x1,
                                     &var.vbc_vertical_ratio_x0, &var.vbc_vertical_ratio_x1})
        controls.insert(controls.end(), profile->begin(), profile->end());
#endif
    return controls;
}

void apply_vbcs(const Param &param, const Variables &var, array_t &vel, bool homogeneous, bool normalized)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::VelocityBC, var, 0.0)) return;
#endif

    PROFILE_RANGE(__FUNCTION__);
    // meaning of vbc flags (odd: free; even: fixed) --
    // 0: all components free
    // 1: normal component fixed, shear components free
    // 2: normal component free, shear components fixed at 0
    // 3: normal component fixed, shear components fixed at 0
    // 4: special tangential loading mode. In 2D, prescribe the tangential
    //    component and set the boundary-normal component to zero. In 3D on
    //    x/y boundaries, fix one tangential component and set vz=0.
    // 5: normal component fixed at 0, shear component (not z) fixed, only in 3D

    const BC &bc = param.bc;
    // normal velocity of each side wall, after its period table
    const double t_now = var.time / YEAR2SEC;
    double vbc_applied_x0 = side_wall_normal_vbc(bc, 0, t_now);
    double vbc_applied_x1 = side_wall_normal_vbc(bc, 1, t_now);
#ifdef THREED
    double vbc_applied_y0 = side_wall_normal_vbc(bc, 2, t_now);
    double vbc_applied_y1 = side_wall_normal_vbc(bc, 3, t_now);
#else

    // find max and min coordinate for BOUNDX0
    // Side-wall extents as device reductions (a host scan would migrate coord/bcflag every step).
    // max/min are exact, so the result is order-independent; a wall with no node gets extent 0.
    const double big = std::numeric_limits<double>::max();
    double BOUNDX0_max = -big, BOUNDX0_min = big;
    double BOUNDX1_max = -big, BOUNDX1_min = big;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) \
        reduction(max:BOUNDX0_max, BOUNDX1_max) reduction(min:BOUNDX0_min, BOUNDX1_min)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(max:BOUNDX0_max, BOUNDX1_max) reduction(min:BOUNDX0_min, BOUNDX1_min) async
    for (int i=0; i<var.nnode; ++i) {
        if (! is_on_boundary(*var.bcflag, i)) continue;
        uint flag = (*var.bcflag)[i];
        if (flag & BOUNDX0) {
            const double z = (*var.coord)[i][1];
            if (z > BOUNDX0_max) BOUNDX0_max = z;
            if (z < BOUNDX0_min) BOUNDX0_min = z;
        } else if (flag & BOUNDX1) {
            const double z = (*var.coord)[i][1];
            if (z > BOUNDX1_max) BOUNDX1_max = z;
            if (z < BOUNDX1_min) BOUNDX1_min = z;
        }
    }
    #pragma acc wait
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        double extents[] = {-BOUNDX0_max, BOUNDX0_min, -BOUNDX1_max, BOUNDX1_min};
        var.mpi->minimum(extents, 4);
        BOUNDX0_max=-extents[0]; BOUNDX0_min=extents[1];
        BOUNDX1_max=-extents[2]; BOUNDX1_min=extents[3];
    }
#endif
    if (BOUNDX0_max < BOUNDX0_min) { BOUNDX0_max = 0.; BOUNDX0_min = 0.; }
    if (BOUNDX1_max < BOUNDX1_min) { BOUNDX1_max = 0.; BOUNDX1_min = 0.; }
    double BOUNDX0_width = BOUNDX0_max - BOUNDX0_min;
    double BOUNDX1_width = BOUNDX1_max - BOUNDX1_min;

    const double_vec& vbc_vertical_ratios_x0 = var.vbc_vertical_ratio_x0;
    const double_vec& vbc_vertical_ratios_x1 = var.vbc_vertical_ratio_x1;

    double_vec vbc_vertical_divisions_x0(4,0.);
    double_vec vbc_vertical_divisions_x1(4,0.);
    for (int i=0;i<4;i++) {
        vbc_vertical_divisions_x0[i] = - (BOUNDX0_max - var.vbc_vertical_div_x0[i] * BOUNDX0_width);
        vbc_vertical_divisions_x1[i] = - (BOUNDX1_max - var.vbc_vertical_div_x1[i] * BOUNDX1_width);
    }
#endif

    // diverging x-boundary


    int bc_x0 = bc.vbc_x0;
    int bc_x1 = bc.vbc_x1;
    int bc_y0 = bc.vbc_y0;
    int bc_y1 = bc.vbc_y1;
    int bc_z0 = bc.vbc_z0;
    int bc_z1 = active_top_vbc(bc, var);

    double bc_vx0 = bc.vbc_val_x0;
    double bc_vx1 = bc.vbc_val_x1;
    double bc_vy0 = bc.vbc_val_y0;
    double bc_vy1 = bc.vbc_val_y1;
    double bc_vz0 = bc.vbc_val_z0;
    double bc_vz1 = bc.vbc_val_z1;

    double bc_vx0_l = bc.vbc_val_x0_l;
    double bc_vx1_l = bc.vbc_val_x1_l;
    double bc_vy0_l = bc.vbc_val_y0_l;
    double bc_vy1_l = bc.vbc_val_y1_l;

    if (homogeneous) {
        bc_vx0 = 0.0;
        bc_vx1 = 0.0;
#ifdef THREED
        // Only 3D has y boundaries to hold at rest; in 2D y is not a boundary direction.
        bc_vy0 = 0.0;
        bc_vy1 = 0.0;
        vbc_applied_y0 = 0.0;
        vbc_applied_y1 = 0.0;
#endif
        bc_vz0 = 0.0;
        bc_vz1 = 0.0;
        vbc_applied_x0 = 0.0;
        vbc_applied_x1 = 0.0;
    }

    double bc_vx0min = bc.vbc_val_division_x0_min;
    double bc_vx0max = bc.vbc_val_division_x0_max;

    double bc_vx0r0 = bc.vbc_val_x0_ratio0;
    double bc_vx0r1 = bc.vbc_val_x0_ratio1;
    double bc_vx0r2 = bc.vbc_val_x0_ratio2;

#ifdef THREED
    // Each lateral face is described by: boundary mask, normal component index (ni),
    // lateral-shear component index (li), bc type, normal value (val_n, after the period table),
    // tangential value of types 4 and 5 (val) and lateral shear value (val_l), both unscaled as
    // in 2D. The vertical shear (v[2]) is always either free or fixed at 0.
    struct LateralFace { uint mask; int ni; int li; int type;
                         double val_n; double val; double val_l; };
    const LateralFace lateral_faces[] = {
        {BOUNDX0, 0, 1, bc_x0, vbc_applied_x0, bc_vx0, bc_vx0_l},
        {BOUNDX1, 0, 1, bc_x1, vbc_applied_x1, bc_vx1, bc_vx1_l},
        {BOUNDY0, 1, 0, bc_y0, vbc_applied_y0, bc_vy0, bc_vy0_l},
        {BOUNDY1, 1, 0, bc_y1, vbc_applied_y1, bc_vy1, bc_vy1_l},
    };
#else
    double zmin = 0;
    #pragma acc enter data copyin(zmin) async if(des_acc_offload_enabled())
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(min:zmin)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async reduction(min:zmin)
    for (int k=0; k<var.nnode; ++k) {
        ConstArrayAccessor tmpx = (*var.coord)[k];
        if ( tmpx[NDIMS-1] < zmin )
            zmin = tmpx[NDIMS-1];
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        // The device reduction lands in the device copy, and the loop below reads it there.
        #pragma acc wait
        #pragma acc update self(zmin) if(des_acc_offload_enabled())
        var.mpi->minimum(&zmin, 1);
        #pragma acc update device(zmin) if(des_acc_offload_enabled())
    }
#endif
#endif
#ifndef ACC
#ifdef THREED
    #pragma omp parallel for default(none) \
        shared(bc, var, vel, homogeneous, normalized, bc_x0, bc_x1, bc_y0, bc_y1, bc_z0, bc_z1, \
        bc_vx0, bc_vx1, bc_vy0, bc_vy1, bc_vz0, bc_vz1, \
        bc_vx0_l, bc_vx1_l, bc_vy0_l, bc_vy1_l, lateral_faces)
#else
    #pragma omp parallel for default(none) \
        shared(bc, var, vel, homogeneous, normalized, bc_x0, bc_x1, bc_y0, bc_y1, bc_z0, bc_z1, \
        bc_vx0, bc_vx1, bc_vy0, bc_vy1, bc_vz0, bc_vz1, zmin, \
        bc_vx0_l, bc_vx1_l, \
        vbc_applied_x0, vbc_applied_x1, \
        vbc_vertical_divisions_x0, vbc_vertical_divisions_x1, \
        vbc_vertical_ratios_x0, vbc_vertical_ratios_x1)
#endif
#endif
#ifdef THREED
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async copyin(lateral_faces[0:4])
#else
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async present(zmin)
#endif
    for (int i=0; i<var.nnode; ++i) {

        // fast path: skip nodes not on boundary
        if (! is_on_boundary(*var.bcflag, i)) continue;

        uint flag = (*var.bcflag)[i];
        ArrayAccessor v = vel[i];
        const double prescribed = homogeneous ? 0.0 : 1.0;

#ifdef THREED
        //
        // X and Y (3D): unified lateral-face handler
        //
        for (const auto& f : lateral_faces) {
            if (!(flag & f.mask)) continue;
            switch (f.type) {
            case 0: break;
            case 1: v[f.ni] = prescribed*f.val_n; break;
            case 2: v[f.li] = 0; v[2] = 0; break;
            case 3: v[f.ni] = prescribed*f.val_n; v[f.li] = 0; v[2] = 0; break;
            case 4: v[f.li] = prescribed*f.val; v[2] = 0; break;
            case 5: v[f.ni] = 0; v[f.li] = prescribed*f.val; v[2] = 0; break;
            case 6: v[f.ni] = prescribed*f.val_n; v[f.li] = prescribed*f.val_l; break;
            case 7: v[f.ni] = prescribed*f.val_n; v[f.li] = 0; break;
            }
        }
#else
        ConstArrayAccessor x = (*var.coord)[i];
        double ratio, rr, dvr;
        double vbc_exact_x0 = prescribed * vbc_applied_x0 * interp1(vbc_vertical_divisions_x0, vbc_vertical_ratios_x0,-x[1]);
        double vbc_exact_x1 = prescribed * vbc_applied_x1 * interp1(vbc_vertical_divisions_x1, vbc_vertical_ratios_x1,-x[1]);
        //
        // X (2D)
        //
        if (flag & BOUNDX0) {
            switch (bc_x0) {
            case 0:
                break;
            case 1:
                v[0] = vbc_exact_x0;
                break;
            case 2:
                v[1] = 0;
                break;
            case 3:
                v[0] = vbc_exact_x0;
                if (bc.bottom_shear_zone_thickness > 0.) {
                    double dz = x[NDIMS-1] - zmin;
                    if (dz < bc.bottom_shear_zone_thickness)
                        v[0] = v[0] * dz / bc.bottom_shear_zone_thickness;
                }
                v[1] = 0;
                break;
            case 4:
                v[0] = 0;
                v[1] = bc_vx0;
                break;
            case 6:
                v[0] = vbc_exact_x0;
                v[1] = prescribed*bc_vx0_l;
                break;
            }
        }
        if (flag & BOUNDX1) {
            switch (bc_x1) {
            case 0:
                break;
            case 1:
                v[0] = vbc_exact_x1;
                break;
            case 2:
                v[1] = 0;
                break;
            case 3:
                v[0] = vbc_exact_x1;
                v[1] = 0;
                break;
            case 4:
                v[0] = 0;
                v[1] = bc_vx1;
                break;
            case 6:
                v[0] = vbc_exact_x1;
                v[1] = prescribed*bc_vx1_l;
                break;
            }
        }
#endif

        //
        // N
        //
        for (int ib=iboundn0; ib<=iboundn3; ib++) {
            const double eps = 1e-15;
            ConstArrayAccessor n = (*var.bnormals)[ib]; // unit normal vector

            if (flag & (1 << ib)) {
                double fac = 0;
                switch (var.vbc_types[ib]) {
                case 1:
                    if (flag == (1U << ib)) {  // ordinary boundary
                        double vn = 0;
                        for (int d=0; d<NDIMS; d++)
                            vn += v[d] * n[d];  // normal velocity

			for (int d=0; d<NDIMS; d++)
                            v[d] += ((prescribed * var.vbc_values[ib]) - vn) * n[d];  // setting normal velocity
                    }
                    else {  // intersection with another boundary
                        for (int ic=iboundx0; ic<ib; ic++) {
                            if (flag & (1 << ic)) {
                                if (var.vbc_types[ic] == 0) {
                                    double vn = 0;
                                    for (int d=0; d<NDIMS; d++)
                                        vn += v[d] * n[d];  // normal velocity

				    for (int d=0; d<NDIMS; d++)
                                        v[d] += ((prescribed * var.vbc_values[ib]) - vn) * n[d];  // setting normal velocity
                                }
                                else if (var.vbc_types[ic] == 1 || (normalized && var.vbc_types[ic] == 11)) {
                                    project_boundary_intersection(var, ic, ib, n, v, normalized, prescribed*var.vbc_values[ib]);
                                }
                            }
                        }
                    }
                    break;
                case 3:
                    for (int d=0; d<NDIMS; d++)
                        v[d] = (prescribed * var.vbc_values[ib]) * n[d];  // v must be normal to n
                    break;
                case 11:
                    fac = 1 / std::sqrt(1 - n[NDIMS-1]*n[NDIMS-1]);  // factor for horizontal normal unit vector
                    if (flag == (1U << ib)) {  // ordinary boundary
                        double vn = 0;
                        for (int d=0; d<NDIMS-1; d++)
                            vn += v[d] * n[d];  // normal velocity

			for (int d=0; d<NDIMS-1; d++)
                            v[d] += ((prescribed * var.vbc_values[ib]) * (normalized ? 1/fac : fac) - vn) * n[d] / (normalized ? (1 - n[NDIMS-1]*n[NDIMS-1]) : 1.0);  // setting normal velocity
                    }
                    else {  // intersection with another boundary
                        for (int ic=iboundx0; ic<ib; ic++) {
                            if (flag & (1 << ic)) {
                                if (var.vbc_types[ic] == 0) {
                                    double vn = 0;
                                    for (int d=0; d<NDIMS-1; d++)
                                        vn += v[d] * n[d];  // normal velocity

				    for (int d=0; d<NDIMS-1; d++)
                                        v[d] += ((prescribed * var.vbc_values[ib]) * (normalized ? 1/fac : fac) - vn) * n[d] / (normalized ? (1 - n[NDIMS-1]*n[NDIMS-1]) : 1.0);  // setting normal velocity
                                }
                                else if (var.vbc_types[ic] == 1 || (normalized && var.vbc_types[ic] == 11)) {
                                    project_boundary_intersection(var, ic, ib, n, v, normalized, prescribed*var.vbc_values[ib]);
                                }
                            }
                        }
                    }
                    break;
                case 13:
                    fac = 1 / std::sqrt(1 - n[NDIMS-1]*n[NDIMS-1]);  // factor for horizontal normal unit vector
                    for (int d=0; d<NDIMS-1; d++)
                        v[d] = (prescribed * var.vbc_values[ib]) * fac * n[d];
                    v[NDIMS-1] = 0;
                    break;
                }
            }
        }

        //
        // Z, must be dealt last
        //

        // fast path: vz is usually free in the models
        if (bc_z0==0 && bc_z1==0) continue;

        if (flag & BOUNDZ0) {
            switch (bc_z0) {
            case 0:
                break;
            case 1:
                v[NDIMS-1] = bc_vz0;
                break;
            case 2:
                v[0] = 0;
#ifdef THREED
                v[1] = 0;
#endif
                break;
            case 3:
                v[0] = 0;
#ifdef THREED
                v[1] = 0;
#endif
                v[NDIMS-1] = bc_vz0;
                break;
#ifndef THREED
            case 4:
                v[0] = bc_vz0;
                v[NDIMS-1] = 0;
                break;
#endif
            }
        }
        if (flag & BOUNDZ1) {
            switch (bc_z1) {
            case 0:
                break;
            case 1:
                v[NDIMS-1] = bc_vz1;
                break;
            case 2:
                v[0] = 0;
#ifdef THREED
                v[1] = 0;
#endif
                break;
            case 3:
                v[0] = 0.0;
#ifdef THREED
                v[1] = 0;
#endif
                v[NDIMS-1] = bc_vz1;
                break;
            case 4:
                v[0] = bc_vz1;
#ifdef THREED
                v[1] = 0;
#endif
                v[NDIMS-1] = 0;
                break;
            }
        }
    }
#ifndef THREED
    #pragma acc exit data copyout(zmin) async if(des_acc_offload_enabled())
#endif
    #pragma acc wait
}

void apply_stress_bcs(const Param& param, const Variables& var, array_t& force,
                      double displacement_dt)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

    if (param.control.gravity == 0) return;
    //
    // Gravity-induced (hydrostatic and lithostatic) stress BCs
    //

#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e=0; e<var.nelem; ++e)
        (*var.etmp_int)[e] = -1;

    #pragma acc wait

    for (int i=0; i<nbdrytypes; i++) {
        if (var.vbc_types[i] != 0 &&
            var.vbc_types[i] != 2 &&
            var.vbc_types[i] != 4) continue;

        if (i==iboundz0 && !param.bc.has_winkler_foundation) continue;
        if (i==iboundz1 && !param.bc.has_water_loading) continue;

        // Plain host reads of two vector sizes: an `acc kernels` block here becomes a serial device
        // kernel plus a synchronization per boundary per step (nvc++).
        int bound = static_cast<int>(var.bfacets[i]->size());
        int nbdry_nodes = static_cast<int>(var.bnodes[i]->size());

#ifndef ACC
        #pragma omp parallel default(none) \
            shared(param, var, force, i, NODE_OF_FACET, bound, nbdry_nodes, displacement_dt)
#endif
        {
            // loops over all bdry facets
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int n=0; n<bound; ++n) {
                // this facet belongs to element e
                int e = (*var.bfacets[i])[n].first;
                // this facet is the f-th facet of e
                int f = (*var.bfacets[i])[n].second;
                ConstConnAccessor conn = (*var.connectivity)[e];

                // the outward-normal vector
                double normal[NDIMS];
                // the z-coordinate of the facet center
                double zcenter;

                int idx[NODES_PER_FACET];
                for (int j=0; j<NODES_PER_FACET; ++j)
                    idx[j] = conn[NODE_OF_FACET[f][j]];

                ConstArrayIndirectAccessor facet_coord = var.coord->view_const(idx);

                normal_vector_of_facet(facet_coord, normal, zcenter);

                // Incremental PT uses reference facets but evaluates the support
                // pressure at the candidate height. Never move the actual mesh
                // or advance surface processes while testing a mechanical trial.
                if (displacement_dt != 0) {
                    double vz = 0;
                    for (int j=0; j<NODES_PER_FACET; ++j)
                        vz += (*var.vel)[idx[j]][NDIMS-1];
                    zcenter += displacement_dt * vz / NODES_PER_FACET;
                }

                double p;
                if (i==iboundz0 && param.bc.has_winkler_foundation) {
                    const double density = param.control.has_hydraulic_diffusion
                        ? hydraulic_bulk_density(*var.mat, e) : var.mat->rho(e);
                    p = var.compensation_pressure - (density + param.bc.winkler_delta_rho) *
                        param.control.gravity * (zcenter + param.mesh.zlength);
                }
                else if (i==iboundz1 && param.bc.has_water_loading) {
                    // hydrostatic water loading for the surface boundary
                    p = 0;
                    if (zcenter < param.control.surf_base_level) {
                        // below sea level
                        p = param.bc.sea_water_density * param.control.gravity * (param.control.surf_base_level - zcenter);
                    }
                }
                else {
                    // Floor exterior lithostatic pressure at zero so extrapolation
                    // above the datum cannot pull the wall outward: the exterior there is
                    // air, with zero traction. Only ref_pressure_option 0 goes negative
                    // above the datum; the PREM options return 0 there.
                    p = ref_pressure(param, zcenter);
                    if (p < 0.0) p = 0.0;
                }

                (*var.etmp_int)[e] = n;
                ElemCacheAccessor tmp = (*var.tmp_result)[n];
                // lithostatc support - Archimed force (normal to the surface)
                for (int j=0; j<NODES_PER_FACET; ++j) {
                    int nn = conn[NODE_OF_FACET[f][j]];
                    for (int d=0; d<NDIMS; ++d)
                        tmp[j*NDIMS + d] = p * normal[d] / NODES_PER_FACET;
                }
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int j=0; j<nbdry_nodes; ++j) {
                const int n = (*var.bnodes[i])[j];
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                for (int k=0; k<npatch; ++k) {
                    int e = patch[k];
                    int ibound = (*var.etmp_int)[e];
                    if (ibound < 0) continue;  // not a boundary element

                    int f = (*var.bfacets[i])[ibound].second;  // facet index
                    ConstConnAccessor conn = (*var.connectivity)[e];
                    for (int l=0; l<NODES_PER_FACET; ++l) {
                        if (n == conn[NODE_OF_FACET[f][l]]) {
                            for (int d=0; d<NDIMS; ++d)
                                force[n][d] -= (*var.tmp_result)[ibound][l*NDIMS + d];  // subtract the force from the facet
                            break;  // found the node in the facet
                        }
                    }
                }
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int n=0; n<bound; ++n) {
                const int e = (*var.bfacets[i])[n].first;
                (*var.etmp_int)[e] = -1;
            }
        }
    }

    #pragma acc wait

    if (param.bc.has_elastic_foundation) {
        /* A restoration force on the bottom nodes proportional to total vertical displacement */
        for (auto i=var.bnodes[iboundz0]->begin(); i<var.bnodes[iboundz0]->end(); ++i) {
            int n = *i;
            force[n][NDIMS-1] -= param.bc.elastic_foundation_constant * ((*var.coord)[n][NDIMS-1] - (*var.coord0)[n][NDIMS-1]);
        }
    }
}

static double platen_average(const Variables& var, const array_t& field, bool weighted)
{
    // The preceding force/velocity update can still be on an async queue.
    #pragma acc wait
    double t = 0, m = 0;
    double low = std::numeric_limits<double>::max(), high = -low;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, field) firstprivate(weighted) \
        reduction(+:t,m) reduction(min:low) reduction(max:high)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(+:t,m) reduction(min:low) reduction(max:high)
    for (int n=0; n<var.nnode; ++n) {
        if (!((*var.bcflag)[n] & BOUNDZ1)) continue;
        const double mn = (*var.mass)[n];
        const double value = field[n][NDIMS-1];
        t += (weighted ? mn : 1.0) * value;
        m += mn;
        if (weighted) {
            low = std::min(low, value);
            high = std::max(high, value);
        }
    }
    if (!(m > 0 && std::isfinite(m)))
        die(EXIT_CONFIG_VALUE, "A rigid top platen requires top nodes with positive finite mass.");
    // A uniform velocity is already admissible. Preserve its exact value,
    // including when initialization reapplies the constraint after restart.
    return weighted && low == high ? low : t/m;
}

void apply_platen_velocity(const Param& param, const Variables& var, array_t& vel)
{
    if (param.bc.vbc_z1 != 8) return;
    const double v = platen_average(var, vel, true);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel) firstprivate(v)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int n=0; n<var.nnode; ++n)
        if ((*var.bcflag)[n] & BOUNDZ1) vel[n][NDIMS-1] = v;
}

void apply_platen_force(const Param& param, const Variables& var, array_t& force)
{
    if (param.bc.vbc_z1 != 8) return;
    const double a = platen_average(var, force, false);  // platen acceleration
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force) firstprivate(a)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int n=0; n<var.nnode; ++n)
        if ((*var.bcflag)[n] & BOUNDZ1) force[n][NDIMS-1] = (*var.mass)[n] * a;
}

void apply_stress_bcs_neumann(const Param& param, const Variables& var, array_t& force)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

    #pragma acc wait

    // Apply general stress (Neumann) boundary conditions
    for (int i = 0; i < 6; ++i) {
    if (var.stress_bc_types[i] == 0) continue;

    const auto& bdry = *(var.bfacets[i]);
    const int bound = static_cast<int>(bdry.size());

    for (int n = 0; n < bound; ++n) {
        int e = bdry[n].first;      // This facet belongs to element e
        int f = bdry[n].second;     // This facet is the f-th facet of element e
        ConstConnAccessor conn = (*var.connectivity)[e];  // Element connectivity

        // Outward-normal vector and z-center for the facet
        double normal[NDIMS] = {0.0}; 
        double zcenter = 0.0;

        int idx[NODES_PER_FACET];

        for (int j=0; j<NODES_PER_FACET; ++j)
            idx[j] = conn[NODE_OF_FACET[f][j]];

        ConstArrayIndirectAccessor facet_coord = var.coord->view_const(idx);

        normal_vector_of_facet(facet_coord, normal, zcenter);

        double traction[NDIMS] = {0.0};

#ifdef THREED
        // 3D case: Apply stress based on boundary type (x0, x1, y0, y1, z0, z1)
        switch (var.stress_bc_types[i]) {
            case 1: // Traction in the x-direction
                traction[0] = var.stress_bc_values[i];
                break;
            case 2: // Traction in the y-direction
                traction[1] = var.stress_bc_values[i];
                break;
            case 3: // Traction in the z-direction
                traction[2] = var.stress_bc_values[i];
                break;
            case 4: // Normal stress on a facet of any orientation, e.g. a curved surface
                for (int d = 0; d < NDIMS; ++d) traction[d] = var.stress_bc_values[i];
                break;
            default:
                continue;
        }
#else
        // Traction components in 2D are ordered (x, z).
        switch (var.stress_bc_types[i]) {
            case 1: // Traction in the x-direction
                traction[0] = var.stress_bc_values[i];
                break;
            case 3: // Traction in the z-direction
                traction[1] = var.stress_bc_values[i];
                break;
            case 4: // Normal stress on a facet of any orientation, e.g. a curved surface
                for (int d = 0; d < NDIMS; ++d) traction[d] = var.stress_bc_values[i];
                break;
            default:
                continue;
        }
#endif

        // Apply the traction to the boundary facet nodes
        for (int j = 0; j < NODES_PER_FACET; ++j) {
            int nn = conn[NODE_OF_FACET[f][j]];
            ArrayAccessor force_node = force[nn];      // Pointer to the force array for this node

            // Each facet node takes an equal share of the facet force.
            for (int d = 0; d < NDIMS; ++d) {
                force_node[d] += traction[d] * normal[d] / NODES_PER_FACET; 
            }
        }
    }
    }

}

namespace {

    void simple_diffusion(const Variables& var)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        /* Diffusing surface topography to simulate the effect of erosion and
         * sedimentation.
         */

#ifndef ACC
        #pragma omp parallel default(none) shared(var,NODE_OF_FACET)
#endif
        {
            const array_t& coord = *var.coord;
            const int_vec& top_nodes = *var.surfinfo.top_nodes;

            const auto& top = *(var.bfacets[iboundz1]);

            const int ntop = var.surfinfo.ntop;
            // 3D diffuses over the top facets, 2D over the segments between consecutive top
            // nodes: as many as the top facets on a whole mesh, not on an MPI rank's part.
#ifdef THREED
            const int nsurf = var.surfinfo.etop;
#else
            const int nsurf = ntop - 1;
#endif

            double_vec& total_dx = *var.surfinfo.total_dx;
            double_vec& total_slope = *var.surfinfo.total_slope;
            double_vec& dh = *var.surfinfo.dh;

            // loops over all top facets
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<var.nnode; i++) {
                total_dx[i] = 0.;
                total_slope[i] = 0.;
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<nsurf; ++i) {
#ifdef THREED
                // this facet belongs to element e
                int e = top[i].first;
                // this facet is the f-th facet of e
                int f = top[i].second;

                ConstConnAccessor conn = (*var.connectivity)[e];
                int idx[NODES_PER_FACET];
                for (int j=0; j<NODES_PER_FACET; ++j)
                    idx[j] = conn[NODE_OF_FACET[f][j]];

                ConstArrayIndirectAccessor coord_f = var.coord->view_const(idx);

                double projected_area;
                {
                    // normal vector of this facet
                    double normal[NDIMS];

                    // two vectors n0-n1 and n0-n2
                    // n is the cross product of these two vectors
                    // the length of n is 2 * triangle area
                    double x01, y01, z01, x02, y02, z02;
                    x01 = coord_f[1][0] - coord_f[0][0];
                    y01 = coord_f[1][1] - coord_f[0][1];
                    z01 = coord_f[1][2] - coord_f[0][2];
                    x02 = coord_f[2][0] - coord_f[0][0];
                    y02 = coord_f[2][1] - coord_f[0][1];
                    z02 = coord_f[2][2] - coord_f[0][2];

                    normal[0] = y01*z02 - z01*y02;
                    normal[1] = z01*x02 - x01*z02;
                    normal[2] = x01*y02 - y01*x02;

                    /* the area of this facet is:
                    *   0.5 * std::sqrt(normal[0]*normal[0] + normal[1]*normal[1] + normal[2]*normal[2])
                    *
                    * theta is the angle between this facet and horizontal
                    *   tan_theta = std::sqrt(normal[0]*normal[0] + normal[1]*normal[1]) / normal[2]
                    *   cos_theta = normal[2] / (2 * area)
                    *
                    * the area projected on the horizontal plane is:
                    *   projected_area = area * cos_theta = 0.5 * normal[2]
                    */
                    projected_area = 0.5 * normal[2];
                }

                (*var.etmp)[i] = projected_area;

                double shp2dx[NODES_PER_FACET], shp2dy[NODES_PER_FACET];
                double iv = 1 / (2 * projected_area);
                shp2dx[0] = iv * (coord_f[1][1] - coord_f[2][1]);
                shp2dx[1] = iv * (coord_f[2][1] - coord_f[0][1]);
                shp2dx[2] = iv * (coord_f[0][1] - coord_f[1][1]);
                shp2dy[0] = iv * (coord_f[2][0] - coord_f[1][0]);
                shp2dy[1] = iv * (coord_f[0][0] - coord_f[2][0]);
                shp2dy[2] = iv * (coord_f[1][0] - coord_f[0][0]);

                double D[NODES_PER_FACET][NODES_PER_FACET];
                for (int j=0; j<NODES_PER_FACET; j++) {
                    for (int k=0; k<NODES_PER_FACET; k++) {
                        D[j][k] = (shp2dx[j] * shp2dx[k] +
                                shp2dy[j] * shp2dy[k]);
                    }
                }

                for (int j=0; j<NODES_PER_FACET; j++) {
                    double slope = 0;
                    for (int k=0; k<NODES_PER_FACET; k++)
                        slope += D[j][k] * coord_f[k][2];
                    (*var.tmp_result)[i][j] = slope * projected_area;
                }
#else
                /* The 1D diffusion operation is implemented ad hoc, not using FEM
                * formulation (e.g. computing shape function derivation on the edges).
                */
                int n0 = top_nodes[i];
                int n1 = top_nodes[i+1];

                double dx = std::fabs(coord[n1][0] - coord[n0][0]);
                (*var.etmp)[i] = dx;

                (*var.tmp_result)[i][0] = -(coord[n1][1] - coord[n0][1]) / dx;
                (*var.tmp_result)[i][1] = (coord[n1][1] - coord[n0][1]) / dx;
#endif
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<ntop; ++i) {
                int n = top_nodes[i];
#ifdef THREED
                const int nsurf_sup = var.surfinfo.support_surf.size(i);
                const int* surf_sup = var.surfinfo.support_surf.patch(i);

                for (int j=0; j<nsurf_sup; ++j) {
                    int k = surf_sup[j];
                    total_dx[n] += (*var.etmp)[k];

                    // this facet belongs to element e
                    int e = top[k].first;
                    // this facet is the f-th facet of e
                    int f = top[k].second;

                    ConstConnAccessor conn = (*var.connectivity)[e];
                    int n0 = conn[NODE_OF_FACET[f][0]];
                    int n1 = conn[NODE_OF_FACET[f][1]];
                    int n2 = conn[NODE_OF_FACET[f][2]];

                    const int nn[NODES_PER_FACET] = {n0, n1, n2};

                    for (int m=0; m<NODES_PER_FACET; ++m) {
                        if (nn[m] == n) {
                            total_slope[n] += (*var.tmp_result)[k][m];
                            break;
                        }
                    }
                }
#else
                if (i == 0) {
                    total_dx[n] = (*var.etmp)[i];
                    total_slope[n] = (*var.tmp_result)[i][0];
                } else if (i == ntop-1) {
                    total_dx[n] = (*var.etmp)[i-1];
                    total_slope[n] = (*var.tmp_result)[i-1][1];
                } else {
                    total_dx[n] = (*var.etmp)[i-1] + (*var.etmp)[i];
                    total_slope[n] = (*var.tmp_result)[i-1][1] + (*var.tmp_result)[i][0];
                }
#endif
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<ntop; ++i) {
                // we don't treat edge nodes specially, i.e. reflecting bc is used for erosion.
                int n = top_nodes[i];
                double conv =  var.surfinfo.surf_diff * var.dt * total_slope[n] / total_dx[n];
    #ifdef THREED
                dh[i] -= conv;
    #else
                if ( coord[n][1] >  var.surfinfo.base_level && conv > 0.) {
                    dh[i] -= var.surfinfo.diff_ratio_terrig * conv;
                } else if ( coord[n][1] <= var.surfinfo.base_level && conv < 0. ) {
                    dh[i] -= var.surfinfo.diff_ratio_marine * conv;
                } else {
                    dh[i] -= conv;
                }
    #endif
            }
        }
    }


    void custom_surface_processes(const Variables& var, array_t& coord)
    {
        #pragma acc wait // here is not ACC parallelized yet

        const int top_bdry = iboundz1;
        const int_vec& top_nodes = *var.bnodes[top_bdry];
        const std::size_t ntop = top_nodes.size();

        // loops over all top nodes
        for (std::size_t i=0; i<ntop; ++i) {
            int n = top_nodes[i];

            // coordinate of this node
            double x = coord[n][0];
            double z = coord[n][NDIMS-1];

            // compute topography changes here ...
            // positive dh means sedimentation, negative dh means erosion
            double dh = 0;
            {
                // dh == ....
            }

            coord[n][NDIMS-1] += dh;
        }
    }

#ifdef HAS_GOSPL_CPP_INTERFACE
    void use_gospl(const Param& param, const Variables& var)
    {
        if (!var.gospl_driver || !var.gospl_driver->is_initialized()) {
            std::cerr << "Error: GoSPL driver is not initialized" << std::endl;
            return;
        }

        // Accumulate time and steps since last coupling
        const double SEC_PER_YR = 3.1536e7;
        double dt_years = var.dt / SEC_PER_YR;
        var.gospl_driver->accumulated_dt += dt_years;
        var.gospl_driver->step_counter++;

        // Check whether it's time to couple
        bool do_couple;
        if (var.gospl_driver->coupling_by_time)
            do_couple = (var.gospl_driver->accumulated_dt >= var.gospl_driver->coupling_interval_in_yr);
        else
            do_couple = (var.gospl_driver->step_counter >= var.gospl_driver->coupling_frequency);

        if (!do_couple)
            return;  // GoSPL idle this step

        // ===== COUPLING STEP =====
        double total_dt = var.gospl_driver->accumulated_dt;
        var.gospl_driver->accumulated_dt = 0.0;
        var.gospl_driver->step_counter   = 0;

        const int_vec& top_nodes = *var.bnodes[iboundz1];
        const std::size_t ntop = top_nodes.size();

        // Only the first event is logged in full, as a check on the setup; later
        // ones go into the summary printed with DES's progress line.
        const bool log_event = (var.gospl_driver->total_events == 0);

        if (log_event)
            std::cout << "GoSPL coupling: dt=" << total_dt << " yr, "
                      << ntop << " surface nodes, vel_coupling="
                      << (var.gospl_driver->velocity_coupling ? "on" : "off")
                      << std::endl;

        // Build coordinate array for current DES surface nodes
        std::vector<double> coords(ntop * 3);
        for (std::size_t i = 0; i < ntop; ++i) {
            int n = top_nodes[i];
            for (int d = 0; d < NDIMS; d++)
                coords[i * 3 + d] = (*var.coord)[n][d];
        }

        // Static storage for time-averaged velocity reference.
        // Stored as static (not in GoSPLDriver) to avoid any allocation in
        // GoSPLDriver's memory space, which is adjacent to PETSc-managed memory
        // that can interfere with the C++ heap.
        static std::vector<double> surface_coords_start;
        static bool has_surface_start = false;
        // var.nremesh when surface_coords_start was recorded. A remesh renumbers the nodes
        // (renumbering_mesh), so top_nodes[i] may name a different node afterwards even
        // when the surface node count is unchanged.
        static int nremesh_at_start = -1;

        // Re-initialize GoSPL topography on the first coupling event only.
        // After that, GoSPL owns its topography (ASPECT-FastScape scheme).
        if (var.gospl_driver->needs_elevation_reset) {
            std::vector<double> des_elev(ntop);
            for (std::size_t i = 0; i < ntop; ++i)
                des_elev[i] = (*var.coord)[top_nodes[i]][NDIMS-1];
            int r = var.gospl_driver->apply_elevation_data(
                coords.data(), des_elev.data(), ntop, 3, 1.0);
            if (r != 0)
                std::cerr << "Warning: Failed to reset GoSPL elevation" << std::endl;
            var.gospl_driver->needs_elevation_reset = false;
            has_surface_start = false;  // force instantaneous vel this event
        }

        // Pass all three DES surface velocity components to GoSPL.
        // Use time-averaged velocities (Δcoord/Δt over the coupling interval) when
        // available to filter out inertial (quasi-dynamic) oscillations in the
        // instantaneous DES velocity.  Fall back to instantaneous on the first
        // coupling event or after remeshing.
        if (var.gospl_driver->velocity_coupling) {
            std::vector<double> vx_yr(ntop), vy_yr(ntop), vz_yr(ntop);
            bool use_time_avg = has_surface_start && nremesh_at_start == var.nremesh;
            for (std::size_t i = 0; i < ntop; ++i) {
                int n = top_nodes[i];
                if (use_time_avg) {
                    vx_yr[i] = (coords[i*3+0]       - surface_coords_start[i*3+0])       / total_dt;
#ifdef THREED
                    vy_yr[i] = (coords[i*3+1]       - surface_coords_start[i*3+1])       / total_dt;
#else
                    vy_yr[i] = 0.0;
#endif
                    vz_yr[i] = (coords[i*3+NDIMS-1] - surface_coords_start[i*3+NDIMS-1]) / total_dt;
                } else {
                    vx_yr[i] = (*var.vel)[n][0]       * SEC_PER_YR;
#ifdef THREED
                    vy_yr[i] = (*var.vel)[n][1]        * SEC_PER_YR;
#else
                    vy_yr[i] = 0.0;
#endif
                    vz_yr[i] = (*var.vel)[n][NDIMS-1]  * SEC_PER_YR;
                }
            }
            int r = var.gospl_driver->set_surface_velocity(
                coords.data(), vx_yr.data(), vy_yr.data(), vz_yr.data(), ntop, 3, 1.0);
            if (r != 0)
                std::cerr << "Warning: Failed to set surface velocity in GoSPL" << std::endl;

            // Velocity transfer diagnostics
            double vx_min = *std::min_element(vx_yr.begin(), vx_yr.end());
            double vx_max = *std::max_element(vx_yr.begin(), vx_yr.end());
            double vy_min = *std::min_element(vy_yr.begin(), vy_yr.end());
            double vy_max = *std::max_element(vy_yr.begin(), vy_yr.end());
            double vz_min = *std::min_element(vz_yr.begin(), vz_yr.end());
            double vz_max = *std::max_element(vz_yr.begin(), vz_yr.end());
            const double vmin[3] = {vx_min, vy_min, vz_min};
            const double vmax[3] = {vx_max, vy_max, vz_max};
            var.gospl_driver->record_velocity(vmin, vmax, !use_time_avg);
            if (log_event)
                std::cout << "  vel DES->GoSPL (" << (use_time_avg ? "time-avg" : "instantaneous") << ", m/yr):"
                          << " vx=[" << vx_min << ", " << vx_max << "]"
                          << " vy=[" << vy_min << ", " << vy_max << "]"
                          << " vz=[" << vz_min << ", " << vz_max << "]"
                          << std::endl;
            else if (!use_time_avg) {
                // The fallback after the first event means a remesh. "same count" marks
                // the case a node-count check cannot see.
                const std::size_t nstart = surface_coords_start.size() / 3;
                std::cout << "GoSPL: instantaneous velocity at t=" << var.time / YEAR2SEC
                          << " yr: remeshed since the last coupling (surface nodes "
                          << nstart << " -> " << ntop
                          << (nstart == ntop ? ", same count" : "") << ")" << std::endl;
            }
        }

        // Run GoSPL and get net dh in one call.
        // Internally: horiz advection (if vel set) + uplift + erosion/deposition,
        // differenced on the native GoSPL mesh, IDW-interpolated to DES query points.
        std::vector<double> net_erosion(ntop, 0.0);
        int run_result = var.gospl_driver->run_and_get_erosion(
            total_dt, coords.data(), ntop, net_erosion.data(), 3, 1.0);
        if (run_result != 0)
            // A failed call can leave GoSPL's surface partly advanced, so the
            // coupling cannot continue from it.
            die(EXIT_RUNTIME_GOSPL, "GoSPL run_and_get_erosion failed");

        // Apply dh to all DES surface nodes.
        // net_erosion contains only erosion+diffusion (uplift stripped in Python);
        // tectonic uplift is already present in DES coords from the mechanical solver.
        // The GoSPL mesh is padded beyond the DES domain (gospl_mesh_padding),
        // so all DES nodes query interior GoSPL nodes, free of boundary artifacts.
        double min_dh = 0, max_dh = 0, sum_dh = 0;
        for (std::size_t i = 0; i < ntop; ++i) {
            int n = top_nodes[i];
            double dh = net_erosion[i];
            min_dh = std::min(min_dh, dh);
            max_dh = std::max(max_dh, dh);
            sum_dh += dh;
            (*var.coord)[n][NDIMS-1] += dh;
            coords[i*3+NDIMS-1]      += dh;  // keep coords in sync for recording below
        }

        // Record end-of-coupling surface coords for next interval's time-averaged velocity.
        // Done after GoSPL returns; surface_coords_start is a static vector allocated in
        // DES's own memory space (not adjacent to PETSc memory), so assignment is safe.
        surface_coords_start = coords;
        nremesh_at_start = var.nremesh;
        has_surface_start = true;

        var.gospl_driver->record_coupling(total_dt, min_dh, max_dh, sum_dh / ntop);
        if (log_event)
            std::cout << "GoSPL: dh [" << min_dh << ", " << max_dh << "]"
                      << " mean=" << sum_dh / ntop << std::endl;
    }
#endif

    void get_surface_info(const Variables& var, \
        double_vec& top_base, double_vec& top_depth) {
        PROFILE_RANGE_DETAIL(__FUNCTION__);

        const array_t& coord = *var.coord;
        const SurfaceInfo& surfinfo = var.surfinfo;
        const int_vec& top_nodes = *surfinfo.top_nodes;
        const std::size_t ntop = top_nodes.size();

        for (std::size_t i=0; i<ntop-1;i++) {
            int n0 = top_nodes[i];
            int n1 = top_nodes[i+1];

            double dx = std::fabs(coord[n1][0] - coord[n0][0]);
            top_base[i] += dx;
            top_base[i+1] += dx;
        }

        for (std::size_t i=0; i<ntop; i++) {
            top_depth[i] = surfinfo.base_level - coord[top_nodes[i]][1];
            top_base[i] *= 0.5;
        }
    }

    void out_basin_info(const double_vec& top_depth) {
        const int chart_width = 60;
        const int ntop = top_depth.size();
        const double ratio = double(chart_width) / ntop;

        int sum = 0, count_sign = 0;
        int_vec signs(chart_width);

        for (int i=0;i<ntop;i++) {
            double prec = i * ratio;
            if(prec > sum) {
                int diff = ceil(prec) - sum;
                sum += diff;
                for (int j=0;j<diff;j++)
                    if (top_depth[i] > 0.)
                        signs[count_sign++] = 0;
                    else
                        signs[count_sign++] = 1;
            }
        }
        std::cout << "\t";

        for (int i=0;i<chart_width;i++)
            if (signs[i] == 0)
                std::cout << " ";
            else
                if (i == 0 || i == (chart_width-1))
                    std::cout << " ";
                else if (signs[i+1] == 0)
                    std::cout << " ";
                else if (signs[i-1] == 0)
                    std::cout << " ";
                else
                    std::cout << "_";

        std::cout << std::endl << "\t";

        for (int i=0;i<chart_width;i++)
            if (signs[i] == 0)
                std::cout << "_";
            else
                if (i == 0 || i == (chart_width-1))
                    std::cout << "|";
                else if (signs[i+1] == 0)
                    std::cout << "\\";
                else if (signs[i-1] == 0)
                    std::cout << "/";
                else
                    std::cout << " ";

        std::cout << " (ntop: " << std::setw(3) << ntop << ")\n";
    }


    void terrigenous_diffusion(const Param& param,const Variables& var, const double_vec& basin_x, const double_vec& basin_dx, const double_vec& basin_depth, \
            const int nbasin,const int option, double_vec& dh_terrig, double dt_cycle) {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        const double S0 = param.control.terrig_sediment_area;
        const double C0 = param.control.terrig_sediment_diffusivity;
        const double C1 = param.control.terrig_depth_coefficient;
        const double coeff = dt_cycle * C0;
        double_vec basin_slope(nbasin+1);

        // calculate basin slope
        for (int i=0; i<nbasin+1;i++)
            basin_slope[i] = -(basin_depth[i+1] - basin_depth[i]) / (basin_x[i+1] - basin_x[i]);

        // set boundary condition of basin_slope
        if (option == 0)
            basin_slope[0] = - S0 / C0;
        else
            basin_slope[nbasin] = S0 / C0;

        // calculate dh for depth-dependent terrigenous diffusion
        for (int i=0; i<nbasin;i++)
            dh_terrig[i] = coeff * exp(-C1*basin_depth[i+1]) * (basin_slope[i+1] - basin_slope[i]) / basin_dx[i];

        // set boundary condition if basin is larger than 1
        if (nbasin > 1) {
            if (option == 0)
                dh_terrig[nbasin-1] = 0.;
            else
                dh_terrig[0] = 0.;
        }

        for (int i=0;i<nbasin;i++)
            // make sure the sedimentation is positive
            if (dh_terrig[i] < 0.)
                dh_terrig[i] = 0.;
            // avoid deposition above the base level
            else if (dh_terrig[i] > basin_depth[i+1])
                dh_terrig[i] = basin_depth[i+1]+1e-2;

        return;
    }

    std::array<int,2> find_basin(const double_vec& depth_tmp,const int ntop, const int option) {

        std::array<int,2> basin = {-1, -1};

        double_vec boundary(ntop-1);
        for (int i=0;i<(ntop-1);i++)
            boundary[i] = depth_tmp[i] * depth_tmp[i+1];

        bool flag = false;

        if (option == 0) {
            for (int i=0;i<(ntop-1);i++) {
                if (boundary[i] <= 0. && depth_tmp[i] < 0.) {
                    basin[0] = i+1;
                    // boundary[j] pairs nodes j and j+1, so j stops one node short of the last
                    for (int j=i+1;j<ntop-1;j++) {
                        if (boundary[j] <= 0. && depth_tmp[j+1] < 0.) {
                            basin[1] = j;
                            flag = true;
                            break;
                        } else if (boundary[j] <= 0.) {
                            break;
                        }
                    }
                    if (flag) break;
                }
            }
        } else {
            for (int i=ntop-2;i>-1;i--) {
                if (boundary[i] <= 0. && depth_tmp[i+1] < 0.) {
                    basin[1] = i;
                    for (int j=i-1;j>=0;j--) {
                        if (boundary[j] <= 0. && depth_tmp[j] < 0.) {
                            basin[0] = j+1;
                            flag = true;
                            break;
                        } else if (boundary[j] <= 0.) {
                            break;
                        }
                    }
                    if (flag) break;
                }
            }
        }
        return basin;
    }

    void hemipelagic_deposition(const Param& param,const Variables& var) {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        #pragma acc wait

        const array_t& coord = *var.coord;
        const SurfaceInfo& surfinfo = var.surfinfo;
        const int_vec& top_nodes = *surfinfo.top_nodes;
        const int ntop = surfinfo.ntop;
        double_vec& dh = *var.surfinfo.dh;

        const bool is_report = param.control.is_reporting_terrigenous_info && var.steps%10000 == 0;
        // hemipelagic sedimentation (Emmerich et al., 2009)
        // maximum accumulation rate (m/s)
        const double dh_hemipelagic = param.control.hemipelagic_sedimentation_rate * var.dt;
        // pelagic sedimentation (Emmerich et al., 2009)
        // maximum accumulation rate (m/s)
        const double dh_pelagic = param.control.pelagic_sedimentation_rate * var.dt;

        double max_dhi = 0.;

        for (int i=0;i<ntop;i++) {
            double depth = surfinfo.base_level - coord[top_nodes[i]][1];
            if (depth > 0. ) {
                double dhi = dh_hemipelagic * exp(-pow((depth - param.control.hemipelagic_max_depth)/param.control.hemipelagic_width,2));
                dhi += dh_pelagic * (1. - exp(-pow(depth/param.control.pelagic_increasing_width,2)));
                dh[i] += dhi;
                if (dhi > max_dhi)
                    max_dhi = dhi;
            }
        }
        if (is_report)
            std::cout << "\tMax hemi/pelagic sedimentation rate (km/Myr): " << std::fixed << std::setprecision(3) << \
                max_dhi*YEAR2SEC*1e3/var.dt << std::endl;

    }


    void terrigenous_deposition(const Param& param,const Variables& var) {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        #pragma acc wait // here is not ACC parallelized yet

        const array_t& coord = *var.coord;
        const SurfaceInfo& surfinfo = var.surfinfo;
        const int_vec& top_nodes = *surfinfo.top_nodes;
        const int ntop = surfinfo.ntop;
        double_vec& dh = *var.surfinfo.dh;

        double_vec top_depth(ntop), dh_tmp(ntop);

        double max_depth = 0., min_depth = 0.;
        const bool is_report = param.control.is_reporting_terrigenous_info && var.steps%10000 == 0;
        int iter = 10;

        for (int i=0;i<ntop;i++) {
            dh_tmp[i] = 0.;
            top_depth[i] = surfinfo.base_level - coord[top_nodes[i]][1];
            if (top_depth[i] > max_depth)
                max_depth = top_depth[i];
            if (top_depth[i] < min_depth)
                min_depth = top_depth[i];
        }

        if (is_report) {
            std::cout << "\t** Sedimentation report: \n";
            out_basin_info(top_depth);
        }

        if (max_depth*min_depth >= 0.) {
            if (is_report)
                std::cout << "\tNo basin exist.\n";
            return;
        }

        // run source from both side
        for (int iside=0;iside<2;iside++){
            double dt_next = 0.;
            int itry = 0;

            // decreae dt of terrigenous sedimentation to increase the stability
            do {
                double_vec depth_tmp(ntop);
                for (int j=0;j<ntop;j++)
                    depth_tmp[j] = top_depth[j] - dh_tmp[j];

                const std::array<int,2> basin = find_basin(depth_tmp,ntop,iside);

                // check if basin exist
                if (basin[0] == -1 || basin[1] == -1) {
                    if (is_report)
                        std::cout << "\tSource " << iside << " : No accommodation space.\n";
                    break;
                } else {
                    if (is_report && itry == 0)
                        std::cout << "\tSource " << iside << " : Basin at " << basin[0] << " " << basin[1] << "\n";
                }

                itry++;
                int nbasin = basin[1] - basin[0] + 1;
                double_vec basin_x(nbasin+2), basin_dx(nbasin);
                double_vec basin_depth(nbasin+2), dh_basin(nbasin);
                double basin_area = 0.;
                double dt_cycle = var.dt / iter;
                if (dt_next > 0.){
                    dt_cycle = dt_next;
                    dt_next = 0.;
                }
                double area_ref = param.control.terrig_sediment_area * dt_cycle;

                for (int j=0;j<nbasin+2;j++) {
                    basin_x[j] = coord[top_nodes[basin[0]+j-1]][0];
                    basin_depth[j] = depth_tmp[basin[0]+j-1];
                }
                // loops over all top facets
                for (int j=0;j<nbasin;j++) {
                    basin_dx[j] = std::fabs(basin_x[j+2] - basin_x[j]) / 2.;
                    // calculate the area of the basin
                    basin_area += basin_dx[j] * (basin_depth[j+1] + 1e-2);
                }

                // if the area of the basin is smaller than the reference area,
                // use basin depth as the dh
                if (basin_area <= area_ref) {
                    itry -= 1;
                    dt_next = dt_cycle * (1. - basin_area/area_ref);
                    printf("dt_next %e dt_cycle %e\n",dt_next,dt_cycle);
                    for (int j=0; j<nbasin; j++)
                        dh_basin[j] = basin_depth[j+1] + 1e-2;
                } else
                    // calculate the terrigenous sedimentation
                    terrigenous_diffusion(param,var,basin_x,basin_dx,basin_depth,nbasin,iside,dh_basin,dt_cycle);

                for (int j=0; j<nbasin; j++)
                    dh_tmp[basin[0]+j] += dh_basin[j];
            } while (itry < iter);
            if (itry == 0) break;
        }

        for (int i=0; i<ntop; i++)
            dh[i] += dh_tmp[i];

    }
}


void surface_plstrain_diffusion(const Variables& var, double_vec& plstrain)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    double half_life = 1.e2 * YEAR2SEC;
    double lambha = 0.69314718056 / half_life; // ln2
    // Top elements only, but a host loop here would drag plstrain off the device on every call.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, plstrain, lambha)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int ti = 0; ti < var.ntop_elems; ++ti) {
        const int e = (*var.top_elems)[ti];
        plstrain[e] -= plstrain[e] * lambha * var.dt;
    }
}

void save_surface_element_volumes(const Variables& var, double_vec& volume)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, volume)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < var.ntop_elems; ++i) {
        const int e = (*var.top_elems)[i];
        volume[e] = compute_volume(var.coord->view_const((*var.connectivity)[e]));
    }
}

void correct_surface_element(const Param& param, const Variables& var, double_vec& volume, \
    tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    const bool plane_strain = hydraulic && param.mat.is_plane_strain;
    const bool viscous = hydraulic && param.mat.rheol_type == MatProps::rh_viscous;
    const bool lagged = !hydraulic_strain_form(param);
    const bool mix_porosity = var.porosity && param.control.surface_process_option != 0;
    const double sediment_phi = mix_porosity ? param.ic.porosity[param.mat.mattype_sediment] : 0;
    // Deposited solid is mattype_sediment; eroded volume leaves a cell's fractions unchanged.
    const bool mix_fractions = var.material_fractions && param.control.surface_process_option != 0;
    const int sediment = param.mat.mattype_sediment;
    const int nmat = param.mat.nmat;
#ifndef ACC
    #pragma omp parallel for default(none) \
        shared(var, volume, stress, strain, strain_rate, plstrain) \
        firstprivate(hydraulic, plane_strain, viscous, lagged, mix_porosity, sediment_phi, \
                     mix_fractions, sediment, nmat)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        firstprivate(hydraulic, plane_strain, viscous, lagged, mix_porosity, sediment_phi, \
                     mix_fractions, sediment, nmat)
    for (int i=0; i<var.ntop_elems; i++) {
        const int e = (*var.top_elems)[i];

        ConstArrayIndirectAccessor coord1 = var.coord->view_const((*var.connectivity)[e]);
        double new_volumes = compute_volume(coord1);
        double rdv =  new_volumes / volume[e];
        volume[e] = new_volumes;
        // Only volume added by the surface process contributes new pores and sediment.
        double added = 0;
        if (mix_porosity || mix_fractions) {
            const double growth = hydraulic ? rdv : new_volumes / (*var.etmp)[e];
            if (growth > 1) {
                added = (growth - 1) / growth;
                const double phi0 = var.porosity ? (*var.porosity)[e] : 0.;
                if (mix_porosity) {
                    double& phi = (*var.porosity)[e];
                    if (phi != sediment_phi) phi += (sediment_phi - phi) * added;
                }
                if (mix_fractions) {
                    // Fractions of the solid, which is the whole cell in a dry run, as in
                    // the remap: the retained solid (1 - phi0)(1 - added) and the deposited
                    // solid (1 - sediment_phi) added, per new volume.
                    const double kept = (hydraulic ? 1 - phi0 : 1.) * (1 - added);
                    const double deposited = (hydraulic ? 1 - sediment_phi : 1.) * added;
                    if (kept + deposited > 0) {
                        double* f = (*var.material_fractions)[e].data();
                        for (int m=0; m<nmat; ++m)
                            f[m] *= kept / (kept + deposited);
                        f[sediment] += deposited / (kept + deposited);
                    }
                }
            }
        }
        if (rdv <= 1.0) continue;

        // Dilute the element history when sedimentation adds volume.
        const bool porous = hydraulic && hydraulic_element(*var.mat, e);
        if (plane_strain && porous) (*var.stressyy)[e] /= rdv;
        plstrain[e] /= rdv;
        for (int j=0;j<NSTR;j++) {
            stress[e][j] /= rdv;
            strain[e][j] /= rdv;
            strain_rate[e][j] /= rdv;
        }
        if (viscous && porous) {
            // Viscous skeleton stress dilutes with strain and strain rate.
            // The pore load uses the retained pressure at the mechanical time.
            const auto p = element_pressure<false>(var, e, *var.ppressure, *var.dppressure,
                                                   lagged, true);
            const double shift = var.mat->alpha_biot(e) * (p.mean + p.increment) * added;
            for (int d = 0; d < NDIMS; ++d) stress[e][d] -= shift;
            if (plane_strain) (*var.stressyy)[e] -= shift;
        }
    }

}

void compute_surface_dh(const Param& param, const Variables& var, array_t& coord)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0;i<var.surfinfo.ntop;i++)
        (*var.surfinfo.dh)[i] = 0.;

    switch (param.control.surface_process_option) {
    case 0:
        // no surface process
        break;
    case 1:
        simple_diffusion(var);
        break;
#ifdef HAS_GOSPL_CPP_INTERFACE
    case 11:
        if (var.gospl_driver != nullptr) {
            use_gospl(param, var);
        } else {
            std::cerr << "Error: GoSPL driver not initialized for surface process option 11" << std::endl;
        }
        break;
#endif
    case 101:
        custom_surface_processes(var, coord);
        break;
    case 102:
#ifdef THREED
        die(EXIT_UNSUPPORTED_DIM, "3D deposition of sediment processes is not ready yet.");
#else
        simple_diffusion(var);
        if (var.steps != 0) {
            terrigenous_deposition(param, var);
            if (param.control.hemipelagic_sedimentation_rate > 0. || param.control.pelagic_sedimentation_rate > 0.)
                hemipelagic_deposition(param, var);
        }
#endif
        break;
    default:
        std::cout << "Error: unknown surface process option: " << param.control.surface_process_option << '\n';
        die(EXIT_CONFIG_VALUE);
    }
}

void apply_surface_dh(const Variables& var, array_t& coord, SurfaceInfo& surfinfo)
{
#ifndef ACC
    #pragma omp parallel default(none) shared(var, coord)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<var.surfinfo.ntop; i++) {
            // get global index of node
            // update coordinate via dh
            // update dhacc for marker correction
            int nt = (*var.surfinfo.top_nodes)[i];
            coord[nt][NDIMS-1] += (*var.surfinfo.dh)[i];
            (*var.surfinfo.dhacc)[nt] += (*var.surfinfo.dh)[i];
        }

        // update edvacc_surf of connected elements
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0;i<var.surfinfo.etop;i++) {
            double dh_e = 0.;

            for (int j=0;j<NDIMS;j++)
                dh_e += (*var.surfinfo.dh)[(*var.surfinfo.elem_and_nodes)[i][j]];

            ConstArrayIndirectAccessor coord_surf = var.coord->view_const((*var.connectivity_surface)[i]);
            double base = compute_area_facet(coord_surf);

            (*var.surfinfo.edvacc_surf)[i] += dh_e * base / NDIMS;
        }
    }

    // find max surface velocity
    double maxdh = 0.;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(max:maxdh)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(max:maxdh) async
    for (int i=0; i<var.surfinfo.ntop; ++i) {
        double tmp = fabs((*var.surfinfo.dh)[i]);

        if (maxdh < tmp)
            maxdh = tmp;
    }

    #pragma acc wait

    surfinfo.max_surf_vel = maxdh / var.dt;
}

void update_surface_topography(const Param& param, const Variables& var, array_t& coord,
                               SurfaceInfo& surfinfo, double_vec* volume_before)
{
    compute_surface_dh(param, var, coord);
    if (param.control.surface_process_option == 0) {
        #pragma acc wait
        surfinfo.max_surf_vel = 0;
        return;
    }
    if (volume_before) save_surface_element_volumes(var, *volume_before);
    apply_surface_dh(var, coord, surfinfo);
}

void surface_processes(const Param& param, const Variables& var, array_t& coord, tensor_t& stress, tensor_t& strain, \
                       tensor_t& strain_rate, double_vec& plstrain, double_vec& volume, \
                       SurfaceInfo& surfinfo, std::vector<MarkerSet*> &markersets, \
                       int_vec2D& elemmarkers, int_vec2D& markers_in_elem)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Surface, var, 0.0)) return;
#endif

    PROFILE_RANGE_DETAIL(__FUNCTION__);

    const bool topography_active = param.control.surface_process_option != 0;
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    // Measure pore-volume mixing from the geometry just before deposition.
    // Biot storage already accounts for material dilatation.
    double_vec* volume_before = hydraulic ? &volume :
        (var.porosity || var.material_fractions ? var.etmp : nullptr);
    update_surface_topography(param, var, coord, surfinfo, volume_before);

    if (!hydraulic || topography_active)
        correct_surface_element(param, var, volume, stress, strain, strain_rate, plstrain);

    // The main loop rebuilds the serpentinization grid on marker maintenance steps.
    if (var.steps != 0 && var.steps % param.mesh.quality_check_step_interval == 0) {
        const bool need_current_volume = hydraulic && !topography_active;
        double_vec& dhacc = *surfinfo.dhacc;
        double_vec& edvacc = *surfinfo.edvacc_surf;
        // Material motion preserves marker weights. A restart can carry pending
        // surface displacement and deposition even with surface processes off.
        const bool move_markers = !need_current_volume ||
            std::any_of(surfinfo.top_nodes->begin(), surfinfo.top_nodes->end(),
                        [&dhacc](int n) { return dhacc[n] != 0.; });
        const bool deposit_markers = !need_current_volume ||
            std::any_of(edvacc.begin(), edvacc.end(), [](double dv) { return dv != 0.; });
        if (need_current_volume && (move_markers || deposit_markers)) {
            save_surface_element_volumes(var, *var.etmp);
            if (!move_markers) {
                // Deposition reads the new volumes on the host.
                #pragma acc wait
            }
        }
        const double_vec& marker_volume = need_current_volume ? *var.etmp : volume;
        if (move_markers) {
            markersets[0]->correct_surface_marker(param, var, marker_volume, dhacc,
                                                  elemmarkers, markers_in_elem);

#ifndef ACC
            #pragma omp parallel for default(none) shared(var)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
            for (int i=0;i<var.surfinfo.ntop;i++)
                (*var.surfinfo.dhacc)[(*var.surfinfo.top_nodes)[i]] = 0.;
        }
        if (deposit_markers)
            markersets[0]->set_surface_marker(param, var, marker_volume, param.mat.mattype_sediment,
                                             edvacc, elemmarkers, markers_in_elem);
    }

#ifndef THREED
    if (!(var.steps % param.mesh.quality_check_step_interval &&  var.steps != 0))
        // correct the plastic strain of urface element for preventing surface landslide.
        surface_plstrain_diffusion(var,plstrain);

    if ( param.control.is_reporting_terrigenous_info && var.steps%10000 == 0 &&  var.steps != 0  ) {
        double max_dh = 0., min_dh = 0.;
        for (int i=0;i<var.surfinfo.ntop;i++) {
            max_dh = std::max(max_dh, (*var.surfinfo.dh)[i]);
            min_dh = std::min(min_dh, (*var.surfinfo.dh)[i]);
        }

        std::cout << "\tMax erosion / sedimentation rate (mm/yr):  "
                    << std::fixed << std::setprecision(3) << min_dh / var.dt * 1000. * YEAR2SEC << " / "
                    << std::fixed << std::setprecision(3) << max_dh / var.dt * 1000. * YEAR2SEC << '\n';

    }
#endif



}

static constexpr const char *platen_constraint_error =
    "A rigid top platen requires free vertical motion at every top node.";

void validate_platen_constraints(const Param& param, const Variables& var)
{
    for (int side = iboundn0; side <= iboundn3; ++side) {
        if (var.vbc_types[side] == 0) continue;
        VelocityConstraints constraints(var.nnode);
        build_velocity_constraints(param, var, constraints);
        return;
    }
    // An axis-aligned velocity BC fixes a component or leaves it free.
    // Only the vertical basis at the top is needed for the platen.
    array_t basis(var.nnode, 0.0);
    for (int n : *var.bnodes[iboundz1]) basis[n][NDIMS-1] = 1;
    apply_vbcs(param, var, basis, true, true);
    #pragma acc wait
    int constrained = 0;
    for (int n : *var.bnodes[iboundz1]) constrained |= basis[n][NDIMS-1] != 1;
    if (mpi_any(var, constrained)) die_together(EXIT_CONFIG_VALUE, platen_constraint_error);
}

void build_velocity_constraints(const Param& param, const Variables& var,
                                VelocityConstraints& constraints, bool homogeneous)
{
    // F(v)=Jv+b is the ordered BC map of apply_vbcs. Its admissible velocities solve
    // (I-J)v=b. Homogeneous calls give J without subtracting prescribed velocities,
    // avoiding cancellation when a load is large relative to a perturbation.
    #pragma acc wait
    const int nn = var.nnode;
    std::unique_ptr<array_t> basis_owner(new array_t(nn, 0.0));
    array_t& basis = *basis_owner;
    auto& p = constraints.projector;
    auto& offset = constraints.prescribed;
    // Under MPI only some ranks hold a boundary's nodes: the flags are made common
    // to all ranks, which then stop together with one report.
    int bad_normal = 0, bad_horizontal = 0;
    for (int ib=iboundn0; ib<=iboundn3; ++ib) {
        if (var.vbc_types[ib] == 0) continue;
        for (int n=0; n<nn; ++n) {
            if (!((*var.bcflag)[n] & (1U << ib))) continue;
            double norm2 = 0;
            for (int d=0; d<NDIMS; ++d) norm2 += (*var.bnormals)[ib][d]*(*var.bnormals)[ib][d];
            if (!std::isfinite(norm2) || std::abs(norm2-1) > 1e-10)
                bad_normal = 1;
            const double nz = (*var.bnormals)[ib][NDIMS-1];
            if ((var.vbc_types[ib] == 11 || var.vbc_types[ib] == 13) && !(1-nz*nz > 1e-14))
                bad_horizontal = 1;
        }
    }
    if (mpi_any(var, bad_normal))
        die_together(EXIT_CONFIG_VALUE, "An oblique velocity boundary requires a finite unit normal.");
    if (mpi_any(var, bad_horizontal))
        die_together(EXIT_CONFIG_VALUE, "A horizontal oblique velocity boundary requires a nonzero horizontal normal.");
    for (int n=0; n<nn; ++n)
        for (int d=0; d<NDIMS; ++d) offset[n][d] = 0;
    apply_vbcs(param, var, offset, homogeneous, true);
    for (int column=0; column<NDIMS; ++column) {
        for (int n=0; n<nn; ++n)
            for (int d=0; d<NDIMS; ++d) basis[n][d] = d == column ? 1 : 0;
        apply_vbcs(param, var, basis, true, true);
        for (int n=0; n<nn; ++n)
            for (int d=0; d<NDIMS; ++d)
                p[n][d*NDIMS+column] = (d == column ? 1.0 : 0.0) - basis[n][d];
    }
    // At most NDIMS rows: reorthogonalized elimination supplies both the minimum
    // norm affine solution and an orthogonal free-space projector, including edges.
    int inconsistent = 0;
    for (int n=0; n<nn; ++n) {
        double q[NDIMS][NDIMS] = {}, rhs[NDIMS] = {};
        int rank = 0;
        double scale = 0;
        for (int d=0; d<NDIMS; ++d) scale = std::max(scale, std::abs(offset[n][d]));
        for (int row=0; row<NDIMS; ++row) {
            double a[NDIMS], b = offset[n][row];
            for (int d=0; d<NDIMS; ++d) a[d] = p[n][row*NDIMS+d];
            for (int pass=0; pass<2; ++pass)
                for (int k=0; k<rank; ++k) {
                    double dot = 0;
                    for (int d=0; d<NDIMS; ++d) dot += a[d]*q[k][d];
                    for (int d=0; d<NDIMS; ++d) a[d] -= dot*q[k][d];
                    b -= dot*rhs[k];
                }
            double norm2 = 0;
            for (int d=0; d<NDIMS; ++d) norm2 += a[d]*a[d];
            if (norm2 <= 1e-24) {
                if (std::abs(b) > 1e-12*std::max(scale, std::numeric_limits<double>::min()))
                    inconsistent = 1;
                continue;
            }
            const double norm = std::sqrt(norm2);
            for (int d=0; d<NDIMS; ++d) q[rank][d] = a[d]/norm;
            rhs[rank++] = b/norm;
        }
        constraints.free_rank[n] = NDIMS-rank;
        for (int d=0; d<NDIMS; ++d) {
            offset[n][d] = 0;
            for (int k=0; k<rank; ++k) offset[n][d] += rhs[k]*q[k][d];
            for (int j=0; j<NDIMS; ++j) {
                p[n][d*NDIMS+j] = d == j ? 1 : 0;
                for (int k=0; k<rank; ++k) p[n][d*NDIMS+j] -= q[k][d]*q[k][j];
            }
        }
        // The platen supplies one shared vertical degree of freedom. A local
        // support that fixes a top corner would otherwise be overwritten by
        // the uniform-velocity projection.
        if (param.bc.vbc_z1 == 8 && ((*var.bcflag)[n] & BOUNDZ1))
            for (int d=0; d<NDIMS; ++d)
                if (std::abs(p[n][d*NDIMS+NDIMS-1] - (d == NDIMS-1)) > 1e-12)
                    die(EXIT_CONFIG_VALUE, platen_constraint_error);
    }
    if (mpi_any(var, inconsistent))
        die_together(EXIT_CONFIG_VALUE, "The velocity boundary constraints have no consistent fixed point.");
}

void project_free_vectors(const Variables& var, const VelocityConstraints& constraints,
                          array_t& vectors, bool include_prescribed)
{
    const int nn = mpi_node_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, constraints, vectors) firstprivate(include_prescribed, nn)
#endif
    #pragma acc parallel loop gang vector async firstprivate(nn)
    for (int n=0; n<nn; ++n) {
        double x[NDIMS];
        for (int d=0; d<NDIMS; ++d) x[d] = vectors[n][d];
        for (int d=0; d<NDIMS; ++d) {
            double value = include_prescribed ? constraints.prescribed[n][d] : 0;
            for (int j=0; j<NDIMS; ++j) value += constraints.projector[n][d*NDIMS+j]*x[j];
            vectors[n][d] = value;
        }
    }
    #pragma acc wait
}
