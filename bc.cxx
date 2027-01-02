#include <algorithm>
#if defined(ACC) && defined(_OPENACC)
#include <cuda_runtime.h>
#endif
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <type_traits>
#include <unordered_map>
#include <iomanip>
#include <math.h>
#include "constants.hpp"
#include "parameters.hpp"
#include "field_table.hpp"
#include "mpi_simulation.hpp"
#include "matprops.hpp"
#include "fields.hpp"
#include "hydraulics.hpp"
#include "markerset.hpp"
#include "remeshing.hpp"
#include "barycentric-fn.hpp"
#include "geometry.hpp"
#include "fields.hpp"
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

// Integrals of N_i*p over a unit-area P1 facet, with optional clipping at p=0.
#pragma acc routine seq
void facet_pressure_weights(const double *p, bool compression_only, double *weight)
{
    constexpr int m = NODES_PER_FACET;
    constexpr double mass = m*(m+1.);
    double sum = 0.;
    int positive = 0, high = 0, low = 0;
    for (int j=0; j<m; ++j) {
        sum += p[j];
        positive += p[j] > 0.;
        if (p[j] > p[high]) high = j;
        if (p[j] < p[low]) low = j;
    }
    const bool full = !compression_only || p[low] >= 0.;
    if (full || positive == 0) {
        for (int j=0; j<m; ++j) weight[j] = full ? (sum+p[j])/mass : 0.;
        return;
    }

#ifdef THREED
    if (positive == 2) {
        // Split the wet quadrilateral into two triangles. Direct integration
        // avoids cancellation when the isolated dry vertex is far above water.
        const int i = (low+1)%m, j = (low+2)%m;
        const double a = p[i]/(p[i]-p[low]), b = p[j]/(p[j]-p[low]);
        const double pa = p[i], pb = p[j], both = pa+pb;
        const double other = a*(1.-b)*pa;
        weight[i] = (b*(both+pa) + other*(3.-a))/mass;
        weight[j] = (b*((2.-b)*both+pb) + other*(1.-b))/mass;
        weight[low] = (b*b*both + other*(a+b))/mass;
        return;
    }
#endif

    // The wet simplex about the positive vertex ends at the zero-pressure edge intersections.
    double area = 1., corner_weight = m+1.;
    double edge[m] = {};
    for (int j=0; j<m; ++j) {
        if (j == high) continue;
        edge[j] = p[high]/(p[high]-p[j]);
        area *= edge[j];
        corner_weight -= edge[j];
    }
    edge[high] = corner_weight;
    for (int j=0; j<m; ++j)
        weight[j] = area*p[high]*edge[j]/mass;
}

}

#pragma acc routine seq
bool is_on_boundary(const uint_vec &bcflag, int node)
{
    uint flag = bcflag[node];
    return flag & BOUND_ANY;
}


namespace {
int held_component_count(const SideBC &s)
{
    return std::count(s.type, s.type + NDIMS, 'v');
}

bool normal_only(const SideBC &s)
{
    return s.type[0] == 'v' && held_component_count(s) == 1;
}

// Whether a side carries the support: where its normal is free ('f'), on z0 only with the
// Winkler foundation and on z1 only with water loading.
bool supported(const BC &bc, int i, bool free_normal)
{
    return (i == iboundz0) ? free_normal && bc.has_winkler_foundation
         : (i == iboundz1) ? free_normal && bc.has_water_loading : free_normal;
}
} // anonymous namespace


// Read the velocity and stress codes into one table per side, in the side's frame
// (see SideBC). Zeros on a negative axis are stored as -0.0, so that turning a value
// back into a global component gives +0.0.
void convert_bc_codes(Param &p)
{
    // What each code holds, per global component.
    // N is the normal value, which follows the period table; V the value; L the lateral
    // value; Z holds the component at 0; F leaves it free. Side walls list (normal,
    // lateral, z) in 3D and (x, z) in 2D; z sides list (x, y, z) or (x, z).
    enum { F, Z, N, V, L };
#ifdef THREED
    static const int wall_rows[8][NDIMS] = {{F, F, F}, {N, F, F}, {F, Z, Z}, {N, Z, Z},
                                            {F, V, Z}, {Z, V, Z}, {N, L, F}, {N, Z, F}};
    static const int z_rows[4][NDIMS] = {{F, F, F}, {F, F, V}, {Z, Z, F}, {Z, Z, V}};
#else
    static const int wall_rows[8][NDIMS] = {{F, F}, {N, F}, {F, Z}, {N, Z}, {Z, V}, {F, F}, {N, L}, {F, F}};
    static const int z_rows[5][NDIMS] = {{F, F}, {F, V}, {Z, F}, {Z, V}, {V, Z}};
#endif

    BC &bc = p.bc;
    for (int i=0; i<nbdrytypes; ++i) {
        SideBC &s = bc.side[i];
        s = SideBC{};
        for (int d=0; d<NDIMS; ++d) s.type[d] = 'f';
        s.release_time = (i == iboundz1) ? bc.vbc_val_z1_loading_period : std::numeric_limits<double>::max();
        s.stress_axis = -1;
        const int code = bc.*side_vbc_code[i];
        const double v = bc.*side_vbc_value[i];

        const std::string &text = bc.vbc_text[i];
        if (!text.empty()) {
            // Given by components: the values are already in the side's frame. A free normal
            // carries the support; a normal traction is the whole normal load, without it. Only
            // a held normal value follows the period table, and in 2D the depth profile and the
            // bottom shear zone of x0.
            for (int d=0; d<NDIMS; ++d) {
                if (text[d] == 'f') continue;
                s.type[d] = text[d];
                s.value[d] = bc.vbc_component_values[i][d];
                if (text[d] == 'v') s.max_speed = std::max(s.max_speed, std::fabs(s.value[d]));
            }
            const bool held_normal = (text[0] == 'v');
            s.support = supported(bc, i, text[0] == 'f');
            if (i < iboundz0) {
                s.normal_follows_period = held_normal;
                s.taper = (NDIMS == 2 && i == iboundx0 && held_normal);
            }
            continue;
        }

        if (i >= iboundn0) {
            // n0 to n3 accept 1, 3, 11 and 13 only (input.cxx checks). The frame is the
            // boundary's normal, or its horizontal part for 11 and 13.
            s.horizontal_normal = (code == 11 || code == 13);
            const bool all = (code == 3 || code == 13);
            for (int d=0; d<NDIMS; ++d) {
                if (d > 0 && !all) break;
                s.type[d] = 'v';
                s.value[d] = d ? 0. : v;
            }
            s.max_speed = std::fabs(v);
            continue;
        }

        // stress_bc_*: the global stress component k, applied on each facet as S n_k with the
        // facet's area-weighted normal n (input.cxx refuses what adds nothing).
        const int stress_code = bc.*side_stress_code[i];
        if (stress_code == 4) {
            s.stress_axis = SideBC::facet_normal_stress;
            s.stress_value = bc.*side_stress_value[i];
        }
        else if (stress_code >= 1 && stress_code <= 3) {
#ifdef THREED
            s.stress_axis = stress_code - 1;
#else
            if (stress_code != 2) s.stress_axis = (stress_code == 1) ? 0 : 1;
#endif
            s.stress_value = bc.*side_stress_value[i];
        }
#ifndef THREED
        if (i == iboundy0 || i == iboundy1) continue;
#endif

        const bool z_side = (i == iboundz0 || i == iboundz1);
        const int *row = nullptr;
        int global[NDIMS];  // the global axis of each row entry
        if (z_side) {
            if (code >= 0 && code < int(sizeof(z_rows) / sizeof(z_rows[0]))) row = z_rows[code];
            for (int d=0; d<NDIMS; ++d) global[d] = d;
        }
        else {
            // input.cxx refuses the codes that set nothing.
            if (code >= 0 && code < int(sizeof(wall_rows) / sizeof(wall_rows[0]))) row = wall_rows[code];
#ifdef THREED
            const int normal = (i < iboundy0) ? 0 : 1;
            global[0] = normal; global[1] = 1 - normal; global[2] = 2;
#else
            global[0] = 0; global[1] = 1;
#endif
            s.taper = (NDIMS == 2 && i == iboundx0 && code == 3);
            s.normal_follows_period = (row && row[0] == N);
        }
        if (!row) continue;

        for (int d=0; d<NDIMS; ++d) {
            const int axis = frame_axis(i, d);
            const double sign = frame_sign(i, d);
            int k = 0;
            while (global[k] != axis) ++k;
            if (row[k] == F) continue;
            const double held = (row[k] == Z) ? 0. : (row[k] == L) ? bc.*side_vbc_lateral[i] : v;
            s.type[d] = 'v';
            s.value[d] = sign * held;
            s.max_speed = std::max(s.max_speed, std::fabs(held));
        }
        s.support = supported(bc, i, s.type[0] == 'f');
    }
}


double find_max_vbc(const BC &bc)
{
    double max_vbc_val = 1e-12; // equal to 0.03 mm/yr
    for (int i=0; i<nbdrytypes; ++i)
        max_vbc_val = std::max(max_vbc_val, bc.side[i].max_speed);
    return max_vbc_val;
}


void create_boundary_normals(const Param &param, const Variables &var, array_t &bnormals,
                             double_vec& edge_vec, int* edge_slot)
{
    MARK_CALL(var);
    /* This subroutine finds the outward normal unit vectors of boundaries.
     * There are two types of boundaries: ibound{x,y,z}? and iboundn?.
     * The first type ibound{x,y,z}? has well defined "normal" direction
     * as their name implied. Thus they can be curved. (Ex. the top boundary
     * can have topography.)
     * The second type iboundn?, on the other hand, must be a plane so that
     * their vbc are well defined.
     *
     * The normals are those of the starting mesh: the run keeps them, and so do
     * its checkpoints, even where a boundary bends later. A side without
     * facets gets 0.
     */

    #pragma acc wait

    for (int i=0; i<nbdrytypes; i++) {
        double normal[NDIMS] = {0};
        if (var.bfacets[i]->size() == 0) {
            for (int d=0; d<NDIMS; d++) bnormals[i][d] = 0;
            continue;
        }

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
                    die_printed(EXIT_MESH_QUALITY, "boundary " + std::to_string(i) + " is curved.");
                }
            }
        }
    }

    create_boundary_edges(param, var, edge_vec, edge_slot);
}


void create_boundary_edges(const Param &param, const Variables &var, double_vec& edge_vec,
                           int* edge_slot)
{
    // The edge direction of each pair of boundaries, from var.bnormals.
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
}


namespace {
#pragma acc routine seq
// Adds the normal constraint of n boundary ib at a node where side ic, which holds only its
// normal, meets it, keeping the normal component ic fixed (the normalized basis of the PT
// solver; apply_vbcs uses set_normal_outside otherwise).
void project_boundary_intersection(const Variables& var, int ic, int ib,
                                   ConstArrayAccessor n, ArrayAccessor v,
                                   double prescribed_normal, bool horizontal_earlier,
                                   bool horizontal_current)
{
    // Add the new affine normal constraint while preserving the normal
    // component fixed by the earlier boundary. This retains imposed motion
    // at edges; projecting onto an edge through the origin would erase it.
    double earlier[NDIMS] = {}, current[NDIMS] = {};
    if (ic < iboundn0) {
        const int direction = ic <= iboundx1 ? 0 : (ic <= iboundy1 ? 1 : NDIMS-1);
        earlier[direction] = 1;
    } else {
        for (int d=0; d<NDIMS; ++d) earlier[d] = (*var.bnormals)[ic][d];
        if (horizontal_earlier) earlier[NDIMS-1] = 0;
    }
    double aa = 0, bb = 0;
    for (int d=0; d<NDIMS; ++d) {
        current[d] = (horizontal_current && d == NDIMS-1) ? 0 : n[d];
        aa += earlier[d]*earlier[d];
        bb += current[d]*current[d];
    }
    if (!(aa > 0 && bb > 0)) return; // invalid normals rejected before kernel
    const double earlier_length = std::sqrt(aa);
    const double current_length = std::sqrt(bb);
    double ab = 0, vn = 0;
    for (int d=0; d<NDIMS; ++d) {
        earlier[d] /= earlier_length;
        current[d] /= current_length;
        ab += earlier[d]*current[d];
        vn += v[d]*current[d];
    }
    const double determinant = 1-ab*ab;
    const double delta = prescribed_normal-vn;
    for (int d=0; d<NDIMS; ++d)
        v[d] += determinant > 1e-12
            ? delta*(current[d]-ab*earlier[d])/determinant
            : delta*current[d]; // parallel normals: later boundary wins
}
}

// Normal velocity apply_vbcs prescribes on side wall t (0 = x0, 1 = x1, 2 = y0, 3 = y1) at
// time_in_yr, along the global axis, before the 2D depth profile and homogeneous constraints:
// the wall's normal value times its period table; 0 unless that value follows the table.
namespace {
// Positive speeds point out of the domain in the side's frame.
double side_wall_normal_speed(const BC &bc, int t, double time_in_yr)
{
    const bool lo = (t % 2 == 0), y = (t >= 2);
    const SideBC &s = bc.side[t];
    if (!s.normal_follows_period) return 0.;
    const double_vec &time = y ? (lo ? bc.vbc_period_y0_time_in_yr : bc.vbc_period_y1_time_in_yr)
                               : (lo ? bc.vbc_period_x0_time_in_yr : bc.vbc_period_x1_time_in_yr);
    const double_vec &ratio = y ? (lo ? bc.vbc_period_y0_ratio : bc.vbc_period_y1_ratio)
                                : (lo ? bc.vbc_period_x0_ratio : bc.vbc_period_x1_ratio);
    return s.value[0] * period_value<true>(time, ratio, time_in_yr);
}

} // anonymous namespace

bool side_wall_vbc_is_inflow(const BC &bc, int t, double time_in_yr)
{
    return side_wall_normal_speed(bc, t, time_in_yr) < 0.;
}

bool side_wall_vbc_is_outflow(const BC &bc, int t, double time_in_yr)
{
    return side_wall_normal_speed(bc, t, time_in_yr) > 0.;
}

namespace {
// What apply_vbcs does to one global component of a side wall or z side.
enum { FREE, CONSTANT, PROFILED };  // PROFILED: a 2D normal value times the depth profile

// A side wall or z side in global components, for one apply_vbcs call.
struct WallBC {
    int mode[NDIMS];
    double value[NDIMS];
    bool taper;
};

// The z sides of the node set the components they hold.
#pragma acc routine seq
void apply_z_sides(const WallBC *walls, uint flag, ArrayAccessor v)
{
    for (int b=iboundz0; b<=iboundz1; ++b) {
        if (!(flag & (1U << b))) continue;
        for (int d=0; d<NDIMS; ++d)
            if (walls[b].mode[d] != FREE) v[d] = walls[b].value[d];
    }
}

// What a side is to an n boundary of code 1 or 11 that meets it: a side that holds no
// velocity, or no longer does, lets it set its normal; a side holding only its normal (11
// only when normalized) projects onto the edge. Where a side at the node holds other
// components, the n boundary instead sets its normal while keeping what the sides there
// hold, and does nothing where its normal lies in that.
enum { MEETS_FREE, MEETS_NORMAL, MEETS_HORIZONTAL_NORMAL, MEETS_HELD };

// The part of the n-boundary normal n (its horizontal part, for 11 and 13) in r.
#pragma acc routine seq
void normal_part(ConstArrayAccessor n, bool horizontal, double r[NDIMS])
{
    for (int d=0; d<NDIMS; ++d) r[d] = (horizontal && d == NDIMS-1) ? 0 : n[d];
}

// Correct the component along a unit normal, or along its horizontal part for code 11.
#pragma acc routine seq
void set_normal_velocity(ConstArrayAccessor n, ArrayAccessor v, int components, double speed,
                         double horizontal_scale, double horizontal_length2)
{
    double vn = 0;
    for (int d=0; d<components; ++d) vn += v[d] * n[d];
    if (components == NDIMS) {
        for (int d=0; d<NDIMS; ++d)
            v[d] += (speed - vn) * n[d];
    }
    else {
        for (int d=0; d<NDIMS-1; ++d)
            v[d] += (speed * horizontal_scale - vn) * n[d] / horizontal_length2;
    }
}

// Removes from r its parts along the first k vectors of the orthonormal basis, and puts r.r
// in left; returns whether more than tiny of r's own r.r (rounding, by default) is left. Where
// most of r went, what is left carries the rounding of r's size, so the parts are removed
// again (twice is enough; Daniel, Gragg, Kaufman and Stewart 1976).
#pragma acc routine seq
bool remove_parts(const double basis[NDIMS][NDIMS], int k, double r[NDIMS], double &left,
                  double tiny = 1e-12)
{
    double before = 0;
    for (int d=0; d<NDIMS; ++d) before += r[d] * r[d];
    left = before;
    for (int pass=0; pass<2; ++pass) {
        const double start = left;
        for (int j=0; j<k; ++j) {
            double rb = 0;
            for (int d=0; d<NDIMS; ++d) rb += r[d] * basis[j][d];
            for (int d=0; d<NDIMS; ++d) r[d] -= rb * basis[j][d];
        }
        left = 0;
        for (int d=0; d<NDIMS; ++d) left += r[d] * r[d];
        if (left >= 0.5 * start) break;
    }
    return left > tiny * before;
}

// Puts r, less its parts along the first k vectors of the orthonormal basis (remove_parts) and
// normalized, in basis[k] and counts it; false, leaving basis and k, where no more than tiny of r.r
// is left. r may be basis[k].
#pragma acc routine seq
bool add_to_basis(double basis[NDIMS][NDIMS], int &k, double r[NDIMS], double tiny = 1e-12)
{
    double left;
    if (!remove_parts(basis, k, r, left, tiny)) return false;
    for (int d=0; d<NDIMS; ++d) basis[k][d] = r[d] / std::sqrt(left);
    ++k;
    return true;
}

// Two wall normals count as one where what is left of one off the other (add_to_basis) is below
// this part of its squared length: the squared sine of 1e-12 rad between them, a heuristic.
constexpr double SAME_WALL_SIN2 = 1e-24;

// The unit vectors of the Cartesian components held at a node.
#pragma acc routine seq
int coordinate_basis(int axes, double basis[NDIMS][NDIMS])
{
    int k = 0;
    for (int d=0; d<NDIMS; ++d) {
        if (!(axes & (1 << d))) continue;
        for (int e=0; e<NDIMS; ++e) basis[k][e] = (e == d);
        ++k;
    }
    return k;
}

// Sets v.n of n boundary ib (over the horizontal components, for 11) to target by the
// smallest change that keeps the global components in axes and, before ib at the node, the
// normals (horizontal normals, for 11) of the n boundaries; nothing where n lies in what they
// keep. The z sides of the node, which apply their components last, give them first.
#pragma acc routine seq
void set_normal_outside(const Variables &var, int ib, uint flag, int axes, const int *meets,
                        const bool *horizontal, const WallBC *walls, ArrayAccessor v,
                        double target)
{
    if (horizontal[ib]) axes |= 1 << (NDIMS-1);
    // An orthonormal basis of what is kept, the axes first.
    double basis[NDIMS][NDIMS], left;
    int k = coordinate_basis(axes, basis);
    for (int ic=iboundn0; ic<ib && k<NDIMS; ++ic) {
        if (!(flag & (1U << ic)) || meets[ic] == MEETS_FREE) continue;
        double r[NDIMS];
        normal_part((*var.bnormals)[ic], horizontal[ic], r);
        add_to_basis(basis, k, r);  // nothing where it is kept already
    }
    double n[NDIMS], p[NDIMS];
    normal_part((*var.bnormals)[ib], horizontal[ib], n);
    for (int d=0; d<NDIMS; ++d) p[d] = n[d];
    if (!remove_parts(basis, k, p, left)) return;  // p: the part of n free to change
    apply_z_sides(walls, flag, v);
    double vn = 0;
    for (int d=0; d<NDIMS; ++d) vn += v[d] * n[d];
    for (int d=0; d<NDIMS; ++d)
        if (!(axes & (1 << d))) v[d] += (target - vn) * p[d] / left;
}

// What apply_vbcs applies on each side at a time, as a checkpoint records it (vbc_controls):
// the global components of the side walls and z sides (walls) and whether a z side holds one
// (any_z); for every side, how it meets an n boundary (meets) and the global axes it holds
// (held_axes); for an n boundary, what it holds (held, horizontal, full, n_value); in 2D, the
// depth profiles of x0 and x1 (division, ratio) and the bottom shear zone of a tapered one.
struct SideConditions {
    WallBC walls[nbdrytypes_hydro];
    bool any_z;
    int meets[nbdrytypes], held_axes[nbdrytypes];
    bool held[nbdrytypes], horizontal[nbdrytypes], full[nbdrytypes];
    double n_value[nbdrytypes];
    double_vec division[2], ratio[2];
    double thickness;
};

// The conditions at the current time. Each side's table (param.bc.side, in the side's frame) is
// turned back into global components for the side walls and z sides: the normal value of a
// side wall follows its period table, and a homogeneous call holds every component at 0.
void side_conditions(const Param &param, const Variables &var, bool homogeneous, SideConditions &c)
{
    const BC &bc = param.bc;
    const double t_now = var.time / YEAR2SEC;
    c.any_z = false;
    for (int i=0; i<nbdrytypes_hydro; ++i) {
        const SideBC &s = bc.side[i];
        WallBC &w = c.walls[i];
        w.taper = s.taper;
        for (int d=0; d<NDIMS; ++d) {
            w.mode[d] = FREE;
            w.value[d] = 0;
        }
        if (var.time > s.release_time) continue;
        for (int d=0; d<NDIMS; ++d) {
            if (s.type[d] != 'v') continue;
            const int axis = frame_axis(i, d);
            const double v = frame_sign(i, d) * s.value[d];
            w.mode[axis] = CONSTANT;
            if (d == 0 && s.normal_follows_period) {
                const double applied = homogeneous ? 0.0 : frame_sign(i, 0) * side_wall_normal_speed(bc, i, t_now);
                w.value[axis] = applied;
#ifndef THREED
                w.mode[axis] = PROFILED;
#endif
            }
            else
                w.value[axis] = homogeneous ? 0.0 : v;
            if (i == iboundz0 || i == iboundz1) c.any_z = true;
        }
    }

    for (int i=0; i<nbdrytypes; ++i) {
        const SideBC &s = bc.side[i];
        const int held_count = held_component_count(s);
        c.held[i] = (s.type[0] == 'v');
        c.horizontal[i] = s.horizontal_normal;
        c.full[i] = (held_count == NDIMS);
        c.n_value[i] = homogeneous ? 0.0 : s.value[0];
        const bool released = var.time > s.release_time;
        const bool holds_normal_only = c.held[i] && held_count == 1;
        c.meets[i] = (released || held_count == 0) ? MEETS_FREE : !holds_normal_only ? MEETS_HELD
                 : s.horizontal_normal ? MEETS_HORIZONTAL_NORMAL : MEETS_NORMAL;
        // The global axes a side wall or z side holds, and every axis for an n boundary that
        // holds every component; one holding its normal keeps that instead.
        c.held_axes[i] = (i >= iboundn0 && c.meets[i] == MEETS_HELD) ? (1 << NDIMS) - 1 : 0;
        for (int d=0; d<NDIMS && i < iboundn0; ++d)
            if (s.type[d] == 'v') c.held_axes[i] |= 1 << frame_axis(i, d);
    }
    c.division[0] = var.vbc_vertical_div_x0;
    c.division[1] = var.vbc_vertical_div_x1;
    c.ratio[0] = var.vbc_vertical_ratio_x0;
    c.ratio[1] = var.vbc_vertical_ratio_x1;
    c.thickness = bc.bottom_shear_zone_thickness;
}

// Every value of c, in the order of the record; put stores or reads it.
template <typename Put>
void each_value(SideConditions &c, Put put)
{
    for (WallBC &w : c.walls) {
        for (int d=0; d<NDIMS; ++d) {
            put(w.mode[d]);
            put(w.value[d]);
        }
        put(w.taper);
    }
    put(c.any_z);
    for (int i=0; i<nbdrytypes; ++i) {
        put(c.meets[i]);
        put(c.held_axes[i]);
        put(c.held[i]);
        put(c.horizontal[i]);
        put(c.full[i]);
        put(c.n_value[i]);
    }
    for (int k=0; k<2; ++k) {
        for (double &x : c.division[k]) put(x);
        for (double &x : c.ratio[k]) put(x);
    }
    put(c.thickness);
}

// Sets the velocity vel of the boundary nodes as the conditions c hold it.
void apply_conditions(const Variables &var, const SideConditions &c, array_t &vel, bool normalized)
{
    const WallBC *walls = c.walls;
    bool any_z = c.any_z;
    const int *meets = c.meets, *held_axes = c.held_axes;
    const bool *held = c.held, *horizontal = c.horizontal, *full = c.full;
    const double *n_value = c.n_value;

#ifndef THREED
    // The wall extents scale the depth profiles, and zmin locates the base of the taper.
    // Reduce on the device to keep the coordinates and boundary flags resident.
    const double big = std::numeric_limits<double>::max();
    double BOUNDX0_max = -big, BOUNDX0_min = big;
    double BOUNDX1_max = -big, BOUNDX1_min = big;
    double zmin = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) \
        reduction(max:BOUNDX0_max, BOUNDX1_max) reduction(min:BOUNDX0_min, BOUNDX1_min, zmin)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        reduction(max:BOUNDX0_max, BOUNDX1_max) reduction(min:BOUNDX0_min, BOUNDX1_min, zmin)
    for (int i=0; i<var.nnode; ++i) {
        const double z = (*var.coord)[i][1];
        const uint flag = (*var.bcflag)[i];
        if (z < zmin) zmin = z;
        if (flag & BOUNDX0) {
            if (z > BOUNDX0_max) BOUNDX0_max = z;
            if (z < BOUNDX0_min) BOUNDX0_min = z;
        } else if (flag & BOUNDX1) {
            if (z > BOUNDX1_max) BOUNDX1_max = z;
            if (z < BOUNDX1_min) BOUNDX1_min = z;
        }
    }
    #pragma acc wait
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        double extents[] = {-BOUNDX0_max, BOUNDX0_min, -BOUNDX1_max, BOUNDX1_min, zmin};
        var.mpi->minimum(extents, 5);
        BOUNDX0_max=-extents[0]; BOUNDX0_min=extents[1];
        BOUNDX1_max=-extents[2]; BOUNDX1_min=extents[3];
        zmin = extents[4];
    }
#endif
    if (BOUNDX0_max < BOUNDX0_min) { BOUNDX0_max = 0.; BOUNDX0_min = 0.; }
    if (BOUNDX1_max < BOUNDX1_min) { BOUNDX1_max = 0.; BOUNDX1_min = 0.; }
    double BOUNDX0_width = BOUNDX0_max - BOUNDX0_min;
    double BOUNDX1_width = BOUNDX1_max - BOUNDX1_min;

    const double_vec& vbc_vertical_ratios_x0 = c.ratio[0];
    const double_vec& vbc_vertical_ratios_x1 = c.ratio[1];

    double_vec vbc_vertical_divisions_x0(4,0.);
    double_vec vbc_vertical_divisions_x1(4,0.);
    for (int i=0;i<4;i++) {
        vbc_vertical_divisions_x0[i] = - (BOUNDX0_max - c.division[0][i] * BOUNDX0_width);
        vbc_vertical_divisions_x1[i] = - (BOUNDX1_max - c.division[1][i] * BOUNDX1_width);
    }
    double thickness = c.thickness;   // not const: named in shared(), gcc 8 rejects a const there
#endif
#ifndef ACC
#ifdef THREED
    #pragma omp parallel for default(none) \
        shared(var, vel, normalized, walls, any_z, meets, held_axes, held, horizontal, full, \
               n_value)
#else
    #pragma omp parallel for default(none) \
        shared(var, vel, normalized, walls, any_z, meets, held_axes, held, horizontal, full, \
        n_value, zmin, thickness, \
        vbc_vertical_divisions_x0, vbc_vertical_divisions_x1, \
        vbc_vertical_ratios_x0, vbc_vertical_ratios_x1)
#endif
#endif
#ifdef THREED
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        copyin(walls[0:nbdrytypes_hydro], meets[0:nbdrytypes], held_axes[0:nbdrytypes], \
               held[0:nbdrytypes], horizontal[0:nbdrytypes], full[0:nbdrytypes], n_value[0:nbdrytypes])
#else
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(zmin) \
        copyin(walls[0:nbdrytypes_hydro], meets[0:nbdrytypes], held_axes[0:nbdrytypes], \
               held[0:nbdrytypes], horizontal[0:nbdrytypes], full[0:nbdrytypes], n_value[0:nbdrytypes])
#endif
    for (int i=0; i<var.nnode; ++i) {

        // fast path: skip nodes not on boundary
        if (! is_on_boundary(*var.bcflag, i)) continue;

        uint flag = (*var.bcflag)[i];
        ArrayAccessor v = vel[i];

        //
        // Side walls, in the order x0, x1, y0, y1
        //
        for (int b=iboundx0; b<=iboundy1; ++b) {
            if (!(flag & (1U << b))) continue;
            const WallBC &w = walls[b];
            for (int d=0; d<NDIMS; ++d) {
                if (w.mode[d] == FREE) continue;
                v[d] = w.value[d];
#ifndef THREED
                if (w.mode[d] == PROFILED) {
                    ConstArrayAccessor x = (*var.coord)[i];
                    v[d] = w.value[d] * interp1(b == iboundx0 ? vbc_vertical_divisions_x0 : vbc_vertical_divisions_x1,
                                                b == iboundx0 ? vbc_vertical_ratios_x0 : vbc_vertical_ratios_x1, -x[1]);
                    if (w.taper && thickness > 0.) {
                        double dz = x[NDIMS-1] - zmin;
                        if (dz < thickness)
                            v[d] = v[d] * dz / thickness;
                    }
                }
#endif
            }
        }

        //
        // N
        //
        for (int ib=iboundn0; ib<=iboundn3; ++ib) {
            if (!(flag & (1U << ib)) || !held[ib]) continue;
            ConstArrayAccessor n = (*var.bnormals)[ib];
            const bool horizontal_normal = horizontal[ib];
            const double speed = n_value[ib];
            const double length2 = horizontal_normal ? 1 - n[NDIMS-1]*n[NDIMS-1] : 1.0;
            const double fac = horizontal_normal ? 1 / std::sqrt(length2) : 1.0;
            if (full[ib]) {
                if (horizontal_normal) {
                    for (int d=0; d<NDIMS-1; d++)
                        v[d] = speed * fac * n[d];
                    v[NDIMS-1] = 0;
                }
                else {
                    for (int d=0; d<NDIMS; ++d)
                        v[d] = speed * n[d];
                }
                continue;
            }

            const int components = horizontal_normal ? NDIMS-1 : NDIMS;
            // Code 11 sets the speed along the unit horizontal normal: the target speed |h| on
            // the horizontal part h of the normal, corrected along h / |h|^2.
            const double scale = horizontal_normal ? 1/fac : fac;
            const double divisor = length2;
            // The sides before this one at the node that hold a velocity. With none, this side
            // sets its normal, also where a later n side meets it: that one keeps it.
            int axes = 0;
            bool held_other = false, constrained = false;
            for (int ic=iboundx0; ic<ib; ++ic) {
                if (!(flag & (1U << ic)) || meets[ic] == MEETS_FREE) continue;
                axes |= held_axes[ic];
                held_other |= meets[ic] == MEETS_HELD;
                constrained = true;
            }
            if (!constrained) {
                set_normal_velocity(n, v, components, speed, scale, divisor);
                continue;
            }
            // Set the normal by the smallest change that keeps what the earlier sides hold,
            // their values included. (Projecting onto the edge they share, a line through the
            // origin, would drop any nonzero normal value of either side, and in 2D, where
            // two sides meet at a point, keep only the vertical velocity.)
            if (held_other || !normalized) {
                set_normal_outside(var, ib, flag, axes, meets, horizontal, walls, v,
                                   horizontal_normal ? speed / fac : speed);
                continue;
            }

            for (int ic=iboundx0; ic<ib; ++ic) {
                if (!(flag & (1U << ic))) continue;
                if (meets[ic] == MEETS_FREE)
                    set_normal_velocity(n, v, components, speed, scale, divisor);
                else if (meets[ic] == MEETS_NORMAL || (normalized && meets[ic] == MEETS_HORIZONTAL_NORMAL))
                    project_boundary_intersection(var, ic, ib, n, v, speed,
                                                  horizontal[ic], horizontal_normal);
            }
        }

        //
        // Z, must be dealt last
        //

        // fast path: vz is usually free in the models
        if (!any_z) continue;

        apply_z_sides(walls, flag, v);
    }
    #pragma acc wait
}
} // anonymous namespace


// Read compatibility for checkpoints carrying the original hydraulic branch's record.
double_vec legacy_vbc_controls(const Param &param, const Variables &var)
{
    const BC &bc = param.bc;
    const int top = var.time > bc.vbc_val_z1_loading_period ? 0 : bc.vbc_z1;
    double_vec controls = {static_cast<double>(top), bc.vbc_val_x0_l, bc.vbc_val_x1_l};
    for (int i=0; i<nbdrytypes; ++i) controls.push_back(bc.*side_vbc_code[i]);
    for (int i=0; i<nbdrytypes; ++i) controls.push_back(bc.*side_vbc_value[i]);
    for (int i=0; i<NSIDEWALL; ++i)
        controls.push_back(frame_sign(i, 0) * side_wall_normal_speed(bc, i, var.time / YEAR2SEC));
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


// The conditions apply_vbcs gives at the current time, value by value (each_value), which a
// checkpoint keeps for its restart.
double_vec vbc_controls(const Param &param, const Variables &var)
{
    SideConditions c;
    side_conditions(param, var, false, c);
    double_vec record;
    each_value(c, [&record](auto &x) { record.push_back(x); });
    return record;
}

// On restart, the run's conditions at the nodes where they differ from those of the checkpoint
// (saved by vbc_controls); a node where they are the same keeps its velocity vel, even where
// applying them moves it. At each node the conditions map its velocity affinely, so two are
// the same there if they give vel and vel plus each unit vector the same values. All of them
// if saved does not read as a record.
bool apply_changed_vbcs(const Param &param, const Variables &var, const double_vec &saved,
                        array_t &vel)
{
    SideConditions now;
    side_conditions(param, var, false, now);
    SideConditions then = now;
    std::size_t n = 0;
    bool same = true;
    each_value(then, [&saved, &n, &same](auto &x) {
        if (n < saved.size()) {
            same &= (x == saved[n]);
            x = static_cast<std::remove_reference_t<decltype(x)>>(saved[n]);
        }
        ++n;
    });
    if (n != saved.size()) {
        apply_conditions(var, now, vel, false);
        return true;
    }
    if (same) return false;
    std::vector<bool> differ(var.nnode, false);
    for (int unit=0; unit<=NDIMS; ++unit) {  // vel plus each unit vector, then vel
        array_t before(vel);
        for (int i=0; i<var.nnode && unit<NDIMS; ++i) before[i][unit] += 1;
        array_t after(before);
        apply_conditions(var, then, before, false);
        apply_conditions(var, now, after, false);
        for (int i=0; i<var.nnode; ++i)
            for (int d=0; d<NDIMS; ++d)
                if (before[i][d] != after[i][d]) differ[i] = true;
        if (unit < NDIMS) continue;
        for (int i=0; i<var.nnode; ++i)
            if (differ[i])
                for (int d=0; d<NDIMS; ++d) vel[i][d] = after[i][d];
    }
    return true;
}

void apply_vbcs(const Param &param, const Variables &var, array_t &vel, bool homogeneous, bool normalized)
{
    MARK_CALL_IF(&vel == var.vel, var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::VelocityBC, var, 0.0)) return;
#endif

    PROFILE_RANGE(__FUNCTION__);
    SideConditions c;
    side_conditions(param, var, homogeneous, c);
    apply_conditions(var, c, vel, normalized);
}

// At a node with a held oblique normal, remove the reaction in every held direction together.
// Componentwise damping (control.damping_option 1, 3 and 4) would otherwise turn part of it into a
// force along the directions left free.
void remove_slant_wall_normal_force(const Param& param, const Variables& var, array_t& force)
{
    const int option = param.control.damping_option;
    if (option == 0 || option == 2) return;
    uint normals = 0, horizontal = 0, oblique = 0;
    uint axis_sides[NDIMS] = {};
    for (int ib=0; ib<nbdrytypes; ++ib) {
#ifndef THREED
        if (ib == iboundy0 || ib == iboundy1) continue;
#endif
        const SideBC &s = param.bc.side[ib];
        if (var.time > s.release_time) continue;
        const uint side = 1U << ib;
        if (ib < iboundn0) {
            for (int d=0; d<NDIMS; ++d)
                if (s.type[d] == 'v') axis_sides[frame_axis(ib, d)] |= side;
        } else if (normal_only(s)) {
            normals |= side;
            if (s.horizontal_normal) {
                horizontal |= side;
#ifdef THREED
                // A horizontal normal can still couple both horizontal components.
                ConstArrayAccessor n = (*var.bnormals)[ib];
                if (n[0] != 0 && n[1] != 0) oblique |= side;
#endif
            } else {
                oblique |= side;
            }
        } else if (s.type[0] == 'v') {
            for (int d=0; d<NDIMS; ++d) axis_sides[d] |= side;
        }
    }
    if (!oblique) return;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force, axis_sides) \
        firstprivate(normals, horizontal, oblique)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        firstprivate(normals, horizontal, oblique) copyin(axis_sides[0:NDIMS])
    for (int i=0; i<var.nnode; ++i) {
        const uint flag = (*var.bcflag)[i];
        if (!(flag & oblique)) continue;
        int axes = 0;
        for (int d=0; d<NDIMS; ++d)
            if (flag & axis_sides[d]) axes |= 1 << d;
        const uint directions = flag & normals;
        const bool intersection = axes || (directions & (directions - 1));
        double basis[NDIMS][NDIMS];
        int k = coordinate_basis(axes, basis);
        ArrayAccessor f = force[i];
        for (int ib=iboundn0; ib<=iboundn3 && k<NDIMS; ++ib) {
            const uint side = 1U << ib;
            if (!(flag & normals & side)) continue;
            ConstArrayAccessor n = (*var.bnormals)[ib];
            const bool horizontal_normal = (horizontal & side) != 0;
            if (intersection || horizontal_normal) {
                double r[NDIMS];
                normal_part(n, horizontal_normal, r);
                add_to_basis(basis, k, r, SAME_WALL_SIN2);
            } else {
                set_normal_velocity(n, f, NDIMS, 0.0, 1.0, 1.0);
            }
        }
        for (int j=0; j<k; ++j)
            set_normal_velocity(ConstArrayAccessor(basis[j], 1), f, NDIMS, 0.0, 1.0, 1.0);
    }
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

    const bool consistent = param.bc.consistent_pressure_load;
    static_assert(FACETS_PER_ELEM*NDIMS <= NODES_PER_ELEM*3, "a row holds every facet");
    for (int i=0; i<nbdrytypes; i++) {
        // a free normal on a side wall, or on z0 with a Winkler foundation and z1 with water loading
        const bool supported = param.bc.side[i].support;
        const bool balance = !param.control.hydrostatic_density.empty();
        if (!supported && !balance) continue;
        if (supported && i != iboundz0 && i != iboundz1 && !var.side_reference)
            die(EXIT_INTERNAL_ASSERT, "A supported side wall under gravity has no side_reference.");

        // Plain host reads of two vector sizes: an `acc kernels` block here becomes a serial device
        // kernel plus a synchronization per boundary per step (nvc++).
        int bound = static_cast<int>(var.bfacets[i]->size());
        if (!bound) continue;
        int nbdry_nodes = static_cast<int>(var.bnodes[i]->size());

#ifndef ACC
        #pragma omp parallel default(none) \
            shared(param, var, force, i, NODE_OF_FACET, bound, nbdry_nodes, displacement_dt) firstprivate(consistent, balance, supported)
#endif
        {
            // loops over all bdry facets
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(consistent, balance, supported)
            for (int n=0; n<bound; ++n) {
                // this facet belongs to element e
                int e = (*var.bfacets[i])[n].first;
                // this facet is the f-th facet of e
                int f = (*var.bfacets[i])[n].second;
                ConstConnAccessor conn = (*var.connectivity)[e];

                int idx[NODES_PER_FACET];
                for (int j=0; j<NODES_PER_FACET; ++j)
                    idx[j] = conn[NODE_OF_FACET[f][j]];

                ConstArrayIndirectAccessor facet_coord = var.coord->view_const(idx);

                // Incremental PT uses reference facets but evaluates the support
                // pressure at the candidate height. Never move the actual mesh
                // or advance surface processes while testing a mechanical trial.
                const bool winkler = i==iboundz0 && param.bc.has_winkler_foundation;
                const bool water = i==iboundz1 && param.bc.has_water_loading;
                const double density = !winkler ? 0. : param.control.has_hydraulic_diffusion
                    ? hydraulic_bulk_density(*var.mat, e) : var.mat->rho(e);
                // c: a point of the facet, at its candidate height.
                const auto pressure = [&](const double* c) {
                    if (!supported) return 0.;
                    const double z = c[NDIMS-1];
                    if (winkler) return var.compensation_pressure - (density + param.bc.winkler_delta_rho) *
                        param.control.gravity * (z + param.mesh.zlength);
                    const double water_above = param.bc.sea_water_density * param.control.gravity *
                        (param.control.surf_base_level - z);
                    if (water) return water_above;
                    // A side wall: the reference below the initial surface, as the interior began.
                    // Above that surface, where it lay below the sea, only the water above c.
                    if (param.bc.has_water_loading) {
                        const double zs = var.side_reference->rock.elev(c);
                        if (z > zs && zs < param.control.surf_base_level) return water_above;
                    }
                    return var.side_reference->pressure(param, c);
                };
                if (n == 0 || (*var.bfacets[i])[n-1].first != e) (*var.etmp_int)[e] = n;
                ElemCacheAccessor tmp = (*var.tmp_result)[e];
                if (consistent) {
                    double p[NODES_PER_FACET], weights[NODES_PER_FACET];
                    for (int j=0; j<NODES_PER_FACET; ++j) {
                        double c[NDIMS];
                        for (int d=0; d<NDIMS; ++d) c[d] = facet_coord[j][d];
                        if (displacement_dt != 0.) c[NDIMS-1] += displacement_dt * (*var.vel)[idx[j]][NDIMS-1];
                        p[j] = pressure(c);
                    }
                    facet_pressure_weights(p, !winkler, weights);
                    if (balance) {
                        double reference[NODES_PER_FACET];
                        for (int j=0; j<NODES_PER_FACET; ++j)
                            p[j] = ref_pressure(param,facet_coord[j][NDIMS-1]);
                        facet_pressure_weights(p,false,reference);
                        for (int j=0; j<NODES_PER_FACET; ++j) weights[j] -= reference[j];
                    }
                    for (int j=0; j<NODES_PER_FACET; ++j) tmp[f*NODES_PER_FACET + j] = weights[j];
                } else {
                    double normal[NDIMS], zcenter;
                    normal_vector_of_facet(facet_coord, normal, zcenter);
                    const double reference_z = zcenter;
                    if (displacement_dt != 0) {
                        double vz = 0;
                        for (int j=0; j<NODES_PER_FACET; ++j) vz += (*var.vel)[idx[j]][NDIMS-1];
                        zcenter += displacement_dt * vz / NODES_PER_FACET;
                    }
                    double c[NDIMS];
                    for (int d=0; d<NDIMS-1; ++d) {
                        c[d] = 0;
                        for (int j=0; j<NODES_PER_FACET; ++j) c[d] += facet_coord[j][d];
                        c[d] /= NODES_PER_FACET;
                    }
                    c[NDIMS-1] = zcenter;
                    double p = pressure(c);
                    if (!winkler && p < 0.) p = 0.;
                    if (balance) p -= ref_pressure(param,reference_z);
                    for (int d=0; d<NDIMS; ++d) tmp[f*NDIMS + d] = p * normal[d] / NODES_PER_FACET;
                }
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(consistent, balance, supported)
            for (int j=0; j<nbdry_nodes; ++j) {
                const int n = (*var.bnodes[i])[j];
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                for (int k=0; k<npatch; ++k) {
                    int e = patch[k];
                    int first = (*var.etmp_int)[e];
                    if (first < 0) continue;  // not a boundary element

                    ConstConnAccessor conn = (*var.connectivity)[e];
                    // each of its facets on the side, in the order of the facet index
                    for (int g=0; g<FACETS_PER_ELEM; ++g) {
                        for (int ibound=first;
                             ibound<bound && (*var.bfacets[i])[ibound].first == e; ++ibound) {
                            const int f = (*var.bfacets[i])[ibound].second;  // facet index
                            if (f != g) continue;
                            for (int l=0; l<NODES_PER_FACET; ++l) {
                                if (n == conn[NODE_OF_FACET[f][l]]) {
                                    const auto tmp = (*var.tmp_result)[e];
                                    if (consistent) {
                                        int idx[NODES_PER_FACET];
                                        for (int j=0; j<NODES_PER_FACET; ++j) idx[j] = conn[NODE_OF_FACET[f][j]];
                                        double normal[NDIMS], z;
                                        normal_vector_of_facet(var.coord->view_const(idx), normal, z);
                                        const double p = tmp[f*NODES_PER_FACET + l];
                                        for (int d=0; d<NDIMS; ++d) force[n][d] -= p * normal[d];
                                    } else {
                                        for (int d=0; d<NDIMS; ++d) force[n][d] -= tmp[f*NDIMS + d];
                                    }
                                    break;  // found the node in the facet
                                }
                            }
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
                if (n == 0 || (*var.bfacets[i])[n-1].first != e) (*var.etmp_int)[e] = -1;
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
    const int end = mpi_node_end(var);
    double t = 0, m = 0;
    double low = std::numeric_limits<double>::max(), high = -low;
    #pragma acc parallel loop if(sums_in_parallel() && des_acc_offload_enabled()) gang vector reduction(+:t,m) reduction(min:low) reduction(max:high)
    for (int n=0; n<end; ++n) {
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
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        // Each top node contributes once, including at partition boundaries.
        double totals[] = {t, m};
        var.mpi->sum(totals, 2);
        t = totals[0];
        m = totals[1];
        if (weighted) {
            double extrema[] = {-low, high};
            var.mpi->maximum(extrema, 2);
            low = -extrema[0];
            high = extrema[1];
        }
    }
#endif
    if (!(m > 0 && std::isfinite(m)))
        die_together(EXIT_CONFIG_VALUE, "A rigid top platen requires top nodes with positive finite mass.");
    // A uniform velocity is already admissible. Preserve its exact value,
    // including when initialization reapplies the constraint after restart.
    return weighted && low == high ? low : t/m;
}

void apply_platen_velocity(const Param& param, const Variables& var, array_t& vel)
{
    if (param.bc.vbc_z1 != 8) return;
    const int end = mpi_node_end(var);
    const double v = platen_average(var, vel, true);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel) firstprivate(v,end)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int n=0; n<end; ++n)
        if ((*var.bcflag)[n] & BOUNDZ1) vel[n][NDIMS-1] = v;
}

void apply_platen_force(const Param& param, const Variables& var, array_t& force)
{
    if (param.bc.vbc_z1 != 8) return;
    const int end = mpi_node_end(var);
    const double a = platen_average(var, force, false);  // platen acceleration
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force) firstprivate(a,end)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int n=0; n<end; ++n)
        if ((*var.bcflag)[n] & BOUNDZ1) force[n][NDIMS-1] = (*var.mass)[n] * a;
}

namespace {
// The frame axes of side i in global components: a side wall's or z side's from side_frame,
// an n boundary's from its normal n as t_h = up x n / |up x n| (+x for a level n) and
// t_v = n x t_h; in 2D the in-plane t is t_v, or +x for a level n.
void side_axes(const Variables &var, int i, double axes[NDIMS][NDIMS])
{
    for (int c=0; c<NDIMS; ++c)
        for (int d=0; d<NDIMS; ++d) axes[c][d] = 0;
    if (i < iboundn0) {
        for (int c=0; c<NDIMS; ++c)
            axes[c][frame_axis(i, c)] = frame_sign(i, c);
        return;
    }
    ConstArrayAccessor n = (*var.bnormals)[i];
    for (int d=0; d<NDIMS; ++d) axes[0][d] = n[d];
#ifdef THREED
    const double h = std::sqrt(n[0]*n[0] + n[1]*n[1]);
    if (h < 1e-12) {
        axes[1][0] = 1;
    } else {
        axes[1][0] = -n[1] / h;
        axes[1][1] = n[0] / h;
    }
    axes[2][0] = n[1]*axes[1][2] - n[2]*axes[1][1];
    axes[2][1] = n[2]*axes[1][0] - n[0]*axes[1][2];
    axes[2][2] = n[0]*axes[1][1] - n[1]*axes[1][0];
#else
    if (std::fabs(n[0]) < 1e-12) {
        axes[1][0] = 1;
    } else {
        const double s = (n[0] < 0) ? -1. : 1.;
        axes[1][0] = -s * n[1];
        axes[1][1] = s * n[0];
    }
#endif
}

// Turns the frame axes of an n boundary by the smallest rotation that takes its starting
// normal axes[0] onto the unit facet normal nf, so that a traction follows the facet as the
// boundary bends while its tangents stay continuous; a facet still along the starting normal
// keeps the frame. Nothing where the facet has turned over (nf opposite the normal).
void turn_axes_to_facet(double axes[NDIMS][NDIMS], const double nf[NDIMS])
{
    double c = 0;
    for (int d=0; d<NDIMS; ++d) c += axes[0][d] * nf[d];
    if (c <= -1 + 1e-12) return;
#ifdef THREED
    // Rodrigues: R a = c a + k x a + k (k.a) / (1 + c), with k = n0 x nf.
    const double *n0 = axes[0];
    const double k[3] = {n0[1]*nf[2] - n0[2]*nf[1],
                         n0[2]*nf[0] - n0[0]*nf[2],
                         n0[0]*nf[1] - n0[1]*nf[0]};
    double turned[NDIMS][NDIMS];
    for (int j=0; j<NDIMS; ++j) {
        const double *a = axes[j];
        const double ka = k[0]*a[0] + k[1]*a[1] + k[2]*a[2];
        const double kxa[3] = {k[1]*a[2] - k[2]*a[1],
                               k[2]*a[0] - k[0]*a[2],
                               k[0]*a[1] - k[1]*a[0]};
        for (int d=0; d<NDIMS; ++d)
            turned[j][d] = c * a[d] + kxa[d] + k[d] * ka / (1 + c);
    }
    for (int j=0; j<NDIMS; ++j)
        for (int d=0; d<NDIMS; ++d) axes[j][d] = turned[j][d];
#else
    // A rotation in the x-z plane by the angle from n0 to nf.
    const double s = axes[0][0] * nf[1] - axes[0][1] * nf[0];
    for (int j=0; j<NDIMS; ++j) {
        const double a0 = axes[j][0], a1 = axes[j][1];
        axes[j][0] = c * a0 - s * a1;
        axes[j][1] = s * a0 + c * a1;
    }
#endif
}
} // anonymous namespace


void apply_stress_bcs_neumann(const Param& param, const Variables& var, array_t& force)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

    #pragma acc wait

    // stress_bc_* (codes only) loads each facet with S n_k on component k, n being the
    // facet's area-weighted normal. Code 4 loads every component of S n. A traction t
    // (letters only) loads it with T times
    // the facet area along the frame axis. On an n boundary the frame turns with each facet
    // (turn_axes_to_facet), so that a normal traction stays normal where the boundary bends;
    // a side wall or z side keeps its axes. The facet's nodes share the load.
    for (int i = 0; i < nbdrytypes; ++i) {
    const SideBC &side = param.bc.side[i];
    bool any = false;
    for (int c = 0; c < NDIMS; ++c) any = any || side.type[c] == 't';
    if ((!any && side.stress_axis < 0) || !var.bfacets[i] || var.bfacets[i]->empty()) continue;
    double stress[NDIMS] = {0.0}, traction[NDIMS] = {0.0};
    double axes[NDIMS][NDIMS];
    const bool follows_facet = any && i >= iboundn0;
    if (side.stress_axis == SideBC::facet_normal_stress) {
        for (double &value : stress) value = side.stress_value;
    }
    else if (side.stress_axis >= 0)
        stress[side.stress_axis] = side.stress_value;
    if (any) {
        side_axes(var, i, axes);
        for (int c = 0; c < NDIMS; ++c)
            if (side.type[c] == 't')
                for (int d = 0; d < NDIMS; ++d) traction[d] += side.value[c] * axes[c][d];
    }

    const auto& bdry = *(var.bfacets[i]);
    const int bound = static_cast<int>(bdry.size());

    for (int n = 0; n < bound; ++n) {
        int e = bdry[n].first;      // This facet belongs to element e
        int f = bdry[n].second;     // This facet is the f-th facet of element e
        ConstConnAccessor conn = (*var.connectivity)[e];  // Element connectivity

        // Outward-normal vector, whose length is the facet area, and z-center for the facet
        double normal[NDIMS] = {0.0}; 
        double zcenter = 0.0;

        int idx[NODES_PER_FACET];

        for (int j=0; j<NODES_PER_FACET; ++j)
            idx[j] = conn[NODE_OF_FACET[f][j]];

        ConstArrayIndirectAccessor facet_coord = var.coord->view_const(idx);

        normal_vector_of_facet(facet_coord, normal, zcenter);
        double area = 0;
        for (int d = 0; d < NDIMS; ++d) area += normal[d] * normal[d];
        area = std::sqrt(area);
        double facet_traction[NDIMS];
        for (int d = 0; d < NDIMS; ++d) facet_traction[d] = traction[d];
        if (follows_facet && area > 0) {
            double turned[NDIMS][NDIMS], nf[NDIMS];
            for (int c = 0; c < NDIMS; ++c)
                for (int d = 0; d < NDIMS; ++d) turned[c][d] = axes[c][d];
            for (int d = 0; d < NDIMS; ++d) nf[d] = normal[d] / area;
            turn_axes_to_facet(turned, nf);
            for (int d = 0; d < NDIMS; ++d) facet_traction[d] = 0;
            for (int c = 0; c < NDIMS; ++c)
                if (side.type[c] == 't')
                    for (int d = 0; d < NDIMS; ++d) facet_traction[d] += side.value[c] * turned[c][d];
        }
        double load[NDIMS];
        for (int d = 0; d < NDIMS; ++d)
            load[d] = (side.stress_axis >= 0) ? stress[d] * normal[d] : facet_traction[d] * area;

        // Apply the load to the boundary facet nodes
        for (int j = 0; j < NODES_PER_FACET; ++j) {
            int nn = conn[NODE_OF_FACET[f][j]];
            ArrayAccessor force_node = force[nn];      // Pointer to the force array for this node
            for (int d = 0; d < NDIMS; ++d)
                force_node[d] += load[d] / NODES_PER_FACET;
        }
    }
    }

}

#if defined(ACC) && defined(_OPENACC)
// Avoid racecheck warnings from NVHPC 25.7's generated OpenACC max reduction.
// Nonnegative doubles, including +infinity, sort in unsigned bit order.
__device__ void atomic_surface_max(double* maximum, double value)
{
    if (value > 0)
        atomicMax(reinterpret_cast<unsigned long long*>(maximum),
                  static_cast<unsigned long long>(__double_as_longlong(value)));
}
#endif

namespace {

#if defined(ACC) && defined(_OPENACC)
    #pragma acc routine seq bind(atomic_surface_max)
#endif
    inline void update_surface_max(double* maximum, double value)
    {
        *maximum = std::max(*maximum, value);
    }

    // The horizontal projection stays fixed throughout the surface update.
    // Bound the moved operator from the same projected gradients used
    // for the flux. Only owners contribute nodal extrema.
    double simple_diffusion(const Variables& var, int owned, double dt, bool first,
                            double& rate_bound)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        double peak = 0, bound = 0;
#ifndef ACC
        #pragma omp parallel default(none) shared(var) firstprivate(owned,dt,first) reduction(max:peak,bound) if(var.surfinfo.ntop >= min_threaded_loop)
#endif
        {
            const array_t& coord = *var.coord;
            const int_vec& top_nodes = *var.surfinfo.top_nodes;

            const int ntop = var.surfinfo.ntop;
            // 3D diffuses over the top facets, 2D over the segments between consecutive top
            // nodes: as many as the top facets on a whole mesh, not on an MPI rank's part.
#ifdef THREED
            const int nsurf = var.surfinfo.etop;
#else
            const int nsurf = std::max(0,ntop-1);
#endif

            double_vec& dh = *var.surfinfo.dh;

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector copy(bound) async firstprivate(first,owned)
            for (int i=0; i<nsurf; ++i) {
#ifdef THREED
                ConstArrayIndirectAccessor coord_f = var.coord->view_const((*var.connectivity_surface)[i]);
                const double x = coord_f[1][0]-coord_f[0][0], y = coord_f[1][1]-coord_f[0][1];
                const double u = coord_f[2][0]-coord_f[0][0], v = coord_f[2][1]-coord_f[0][1];
                const double projected_area = 0.5*(x*v-y*u);
                if (!(projected_area > 0)) {
                    update_surface_max(&bound, std::numeric_limits<double>::infinity());
                    (*var.etmp)[i] = 1;
                    for (int j=0; j<NODES_PER_FACET; ++j) (*var.tmp_result)[i][j] = 0;
                    continue;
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

                if (first) {
                    // In any direction the three projected gradients sum to zero.
                    // Their squared projections sum to at most twice the largest
                    // squared norm. The trace can be tighter on thin triangles.
                    const double trace = D[0][0] + D[1][1] + D[2][2];
                    const double largest = std::max(D[0][0], std::max(D[1][1], D[2][2]));
                    update_surface_max(&bound, std::min(trace, 2*largest));
                }
                double z[NODES_PER_FACET];
                for (int j=0; j<NODES_PER_FACET; ++j)
                    z[j] = coord_f[j][2] + (first ? 0. : dh[(*var.surfinfo.elem_and_nodes)[i][j]]);
                for (int j=0; j<NODES_PER_FACET; j++) {
                    double slope = 0;
                    for (int k=0; k<NODES_PER_FACET; k++)
                        slope += D[j][k] * z[k];
                    (*var.tmp_result)[i][j] = slope * projected_area;
                }
#else
                const int n0 = top_nodes[i], n1 = top_nodes[i+1];
                if (n0 >= owned && n1 >= owned) continue;
                const double dx = std::fabs(coord[n1][0] - coord[n0][0]);
                if (!(dx > 0)) {
                    update_surface_max(&bound, std::numeric_limits<double>::infinity());
                    (*var.etmp)[i] = 1;
                    for (int j=0; j<NODES_PER_FACET; ++j) (*var.tmp_result)[i][j] = 0;
                    continue;
                }
                if (first) update_surface_max(&bound, 2/(dx*dx));
                const double z0 = coord[n0][1] + (first ? 0. : dh[i]);
                const double z1 = coord[n1][1] + (first ? 0. : dh[i+1]);
                (*var.etmp)[i] = dx;
                (*var.tmp_result)[i][0] = -(z1-z0)/dx;
                (*var.tmp_result)[i][1] = (z1-z0)/dx;
#endif
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector copy(peak) async firstprivate(first,owned,dt)
            for (int i=0; i<ntop; ++i) {
                const int n = top_nodes[i];
                if (n >= owned) continue;
                double measure = 0, slope = 0;
#ifdef THREED
                const int count = var.surfinfo.support_surf.size(i);
                const int* patch = var.surfinfo.support_surf.patch(i);
                for (int j=0; j<count; ++j) {
                    const int k = patch[j];
                    measure += (*var.etmp)[k];
                    for (int m=0; m<NODES_PER_FACET; ++m) {
                        if ((*var.surfinfo.elem_and_nodes)[k][m] == i) {
                            slope += (*var.tmp_result)[k][m];
                            break;
                        }
                    }
                }
#else
                if (i > 0) {
                    measure += (*var.etmp)[i-1];
                    slope += (*var.tmp_result)[i-1][1];
                }
                if (i+1 < ntop) {
                    measure += (*var.etmp)[i];
                    slope += (*var.tmp_result)[i][0];
                }
#endif
                const double old = first ? 0. : dh[i];
                // Lump each projected facet equally among its vertices.
                const double nodal_measure = measure / NODES_PER_FACET;
                double conv = var.surfinfo.surf_diff * dt * slope / nodal_measure;
#ifndef THREED
                const double z = coord[n][1]+old;
                if (z > var.surfinfo.base_level && conv > 0.)
                    conv *= var.surfinfo.diff_ratio_terrig;
                else if (z <= var.surfinfo.base_level && conv < 0.)
                    conv *= var.surfinfo.diff_ratio_marine;
#endif
                dh[i] = old - conv;
                update_surface_max(&peak, std::fabs(dh[i]));
            }
        }
        #pragma acc wait
        rate_bound = NODES_PER_FACET * bound;
        return peak;
    }


    // Template for a user's own process: set surfinfo.dh, the change of each top node in this step.
    void custom_surface_processes(const Variables& var)
    {
        #pragma acc wait // here is not ACC parallelized yet

        const array_t& coord = *var.coord;
        const int_vec& top_nodes = *var.surfinfo.top_nodes;

        // loops over all top nodes
        for (int i=0; i<var.surfinfo.ntop; ++i) {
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

            (*var.surfinfo.dh)[i] = dh;
        }
    }

#ifdef HAS_GOSPL_CPP_INTERFACE
    // Returns the coupling interval that dh covers (s), 0 in a step without coupling.
    double use_gospl(const Param& param, const Variables& var)
    {
        if (!var.gospl_driver || !var.gospl_driver->is_initialized()) {
            std::cerr << "Error: GoSPL driver is not initialized" << std::endl;
            return 0;
        }

        // Accumulate time and steps since last coupling
        const double SEC_PER_YR = 3.1536e7;
        double dt_years = var.dt / SEC_PER_YR;
        GoSPLCoupling& coupling = *var.gospl_coupling;
        coupling.years += dt_years;
        coupling.steps++;

        // Check whether it's time to couple
        bool do_couple;
        if (var.gospl_driver->coupling_by_time)
            do_couple = (coupling.years >= var.gospl_driver->coupling_interval_in_yr);
        else
            do_couple = (coupling.steps >= var.gospl_driver->coupling_frequency);

        if (!do_couple)
            return 0;  // GoSPL idle this step

        // ===== COUPLING STEP =====
        double total_dt = coupling.years;
        coupling.years = 0.0;
        coupling.steps = 0;

        #pragma acc wait   // the host reads coord and writes dh below
        const int_vec& top_nodes = *var.surfinfo.top_nodes;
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

        // The top nodes in the order of their numbers. top_nodes is in the order of x at the start
        // of the run or at the last remesh, which a restart changes.
        int_vec by_number(ntop);
        std::iota(by_number.begin(), by_number.end(), 0);
        std::sort(by_number.begin(), by_number.end(), [&](int a, int b) { return top_nodes[a] < top_nodes[b]; });

        // Re-initialize GoSPL topography on the first coupling event of a run or a restart only.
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
        }

        // Pass all three DES surface velocity components to GoSPL.
        // Use time-averaged velocities (Δcoord/Δt over the coupling interval) when
        // available to filter out inertial (quasi-dynamic) oscillations in the
        // instantaneous DES velocity.  Fall back to instantaneous on the first
        // coupling event or after remeshing.
        if (var.gospl_driver->velocity_coupling) {
            std::vector<double> vx_yr(ntop), vy_yr(ntop), vz_yr(ntop);
            // A remesh renumbers the nodes (renumbering_mesh), so top_nodes[i] may name a different
            // node afterwards even when the surface node count is unchanged.
            bool use_time_avg = !coupling.surface.empty() &&
                                coupling.remeshes == var.nremesh_prior + var.nremesh;
            std::vector<double> surface_coords_start(use_time_avg ? coords.size() : 0);
            for (std::size_t i = 0; i < surface_coords_start.size(); ++i)
                surface_coords_start[by_number[i/3]*3 + i%3] = coupling.surface[i];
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
                const std::size_t nstart = coupling.surface.size() / 3;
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

        // Return dh of all DES surface nodes; the caller moves them.
        // net_erosion contains only erosion+diffusion (uplift stripped in Python);
        // tectonic uplift is already present in DES coords from the mechanical solver.
        // The GoSPL mesh is padded beyond the DES domain (gospl_mesh_padding),
        // so all DES nodes query interior GoSPL nodes, free of boundary artifacts.
        double min_dh = 0, max_dh = 0, sum_dh = 0;
        for (std::size_t i = 0; i < ntop; ++i) {
            double dh = net_erosion[i];
            min_dh = std::min(min_dh, dh);
            max_dh = std::max(max_dh, dh);
            sum_dh += dh;
            (*var.surfinfo.dh)[i] = dh;
            coords[i*3+NDIMS-1] += dh;  // keep coords in sync for recording below
        }

        // Record end-of-coupling surface coords for next interval's time-averaged velocity.
        coupling.surface.resize(coords.size());
        for (std::size_t i = 0; i < coords.size(); ++i)
            coupling.surface[i] = coords[by_number[i/3]*3 + i%3];
        coupling.remeshes = var.nremesh_prior + var.nremesh;

        var.gospl_driver->record_coupling(total_dt, min_dh, max_dh, sum_dh / ntop);
        if (log_event)
            std::cout << "GoSPL: dh [" << min_dh << ", " << max_dh << "]"
                      << " mean=" << sum_dh / ntop << std::endl;
        return total_dt * SEC_PER_YR;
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


    // Water depth (negative on land) below the sediment added so far, at the p-th surface
    // node counted from the side of the source (0: left, 1: right).
    #pragma acc routine seq
    inline double basin_depth(const double* top, const double* fill, int ntop, int side, int p)
    {
        const int i = side == 0 ? p : ntop-1-p;
        return top[i] - fill[i];
    }

    // How far (m) a filled node ends above the base level, so that it counts as land. Untuned.
    constexpr double basin_overfill = 1e-2;

    // Sediment enters from the left, then from the right. In each round a source fills the nearest
    // basin, a stretch of sea with land on both sides: to the top when the supply of the round
    // suffices, else by depth-dependent diffusion, which it does up to 10 times. A round needs the
    // result of the one before, so only the loops over nodes inside it can run in parallel. A CPU
    // build runs them on one thread: over a few hundred nodes, starting the threads for each loop
    // costs more than it saves.
    void terrigenous_deposition(const Param& param, const Variables& var)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        const int ntop = var.surfinfo.ntop;
        const int rounds = 10;
        const double dt = var.dt;
        const double base_level = var.surfinfo.base_level;
        const double S0 = param.control.terrig_sediment_area;
        const double C0 = param.control.terrig_sediment_diffusivity;
        const double C1 = param.control.terrig_depth_coefficient;
        const bool is_report = param.control.is_reporting_terrigenous_info && var.steps%10000 == 0;

        double_vec& work = *var.surfinfo.basin_work;
        if (work.size() != 4 * static_cast<std::size_t>(ntop)) {
            #pragma acc wait   // a kernel may still use the old array
            work.resize(4 * static_cast<std::size_t>(ntop));
        }
        double* x = work.data();    // x of the surface nodes, left to right
        double* top = x + ntop;     // water depth before this step's sediment
        double* fill = top + ntop;  // sediment added so far
        double* add = fill + ntop;  // sediment of this round
        // First and last node of the first basin of each source (-1: none), then whether
        // each source ran out of basins.
        int* report = var.surfinfo.basin_report->data();

        // One kernel holds all rounds. Outside the vector loops a single device thread runs;
        // each vector loop ends with a wait of all its threads, which a longer vector makes
        // dearer. Of 128, 256 and 1024, 256 is the fastest or within 11 % of it for 550 and
        // 1750 surface nodes, on an A5000 and an A100.
        #pragma acc parallel if(sums_in_parallel() && des_acc_offload_enabled()) num_gangs(1) num_workers(1) \
            vector_length(256) async firstprivate(ntop, rounds, dt, base_level, S0, C0, C1, is_report)
        {
            int found_basins[6] = {-1, -1, -1, -1, 0, 0};
            double max_depth = 0., min_depth = 0.;
            #pragma acc loop vector reduction(max:max_depth) reduction(min:min_depth)
            for (int i=0; i<ntop; ++i) {
                const int n = (*var.surfinfo.top_nodes)[i];
                x[i] = (*var.coord)[n][0];
                top[i] = base_level - (*var.coord)[n][1];
                fill[i] = 0.;
                max_depth = std::max(max_depth, top[i]);
                min_depth = std::min(min_depth, top[i]);
            }

            bool more = max_depth * min_depth < 0.;   // there is land and sea
            #pragma acc loop seq
            for (int side=0; side<2; ++side) {
                int itry = 0;
                // Where the search for a basin starts. Sediment lands only beyond the first
                // coast of the last basin, so no basin opens nearer to the source.
                int from = 0;
                double dt_next = 0.;
                bool filling = more;
                while (filling) {
                    // 1. The basin nearest to the source: nodes a+1 ... b, from its side
                    int a = ntop, b = ntop;
                    bool search = true, found = false;
                    while (search) {
                        a = ntop;                     // land, then sea
                        #pragma acc loop vector reduction(min:a)
                        for (int p=from; p<ntop-1; ++p) {
                            const double d = basin_depth(top, fill, ntop, side, p);
                            if (d < 0. && d * basin_depth(top, fill, ntop, side, p+1) <= 0.)
                                a = std::min(a, p);
                        }
                        b = ntop;                     // the next coast
                        const int after = a + 1;
                        #pragma acc loop vector reduction(min:b)
                        for (int p=after; p<ntop-1; ++p) {
                            if (basin_depth(top, fill, ntop, side, p) *
                                    basin_depth(top, fill, ntop, side, p+1) <= 0.)
                                b = std::min(b, p);
                        }
                        if (b == ntop)
                            search = false;           // no coast left
                        else if (basin_depth(top, fill, ntop, side, b+1) < 0.) {
                            found = true;             // land again: a basin
                            search = false;
                        } else
                            from = b;                 // no basin starts before b
                    }
                    if (!found) {
                        found_basins[4+side] = 1;
                        filling = false;
                        continue;
                    }
                    from = a;
                    const int b0 = side == 0 ? a+1 : ntop-1-b;   // first and last node, left to right
                    const int b1 = side == 0 ? b   : ntop-2-a;
                    if (found_basins[2*side] < 0) {
                        found_basins[2*side] = b0;
                        found_basins[2*side+1] = b1;
                    }

                    ++itry;
                    double dt_cycle = dt / rounds;
                    if (dt_next > 0.) {
                        dt_cycle = dt_next;
                        dt_next = 0.;
                    }
                    const double area_ref = S0 * dt_cycle;
                    const double coeff = dt_cycle * C0;

                    // 2. Its area. A device adds in its own order, so it rounds differently.
                    double area = 0.;
                    #pragma acc loop vector reduction(+:area)
                    for (int k=b0; k<=b1; ++k)
                        area += std::fabs(x[k+1] - x[k-1]) / 2. * (top[k] - fill[k] + basin_overfill);

                    // 3. The diffusion of this round, from the depths before it
                    #pragma acc loop vector
                    for (int k=b0; k<=b1; ++k) {
                        const double d = top[k] - fill[k];
                        const double dx = std::fabs(x[k+1] - x[k-1]) / 2.;

                        double left  = -(d - (top[k-1] - fill[k-1])) / (x[k] - x[k-1]);
                        double right = -((top[k+1] - fill[k+1]) - d) / (x[k+1] - x[k]);
                        if (side == 0 && k == b0) left = - S0 / C0;    // the supply enters here
                        if (side == 1 && k == b1) right = S0 / C0;
                        double dhk = coeff * portable::exp(-C1*d) * (right - left) / dx;
                        if (b1 > b0 && k == (side == 0 ? b1 : b0))
                            dhk = 0.;                 // the far coast
                        if (dhk < 0.)
                            dhk = 0.;                 // only deposition
                        else if (dhk > d)
                            dhk = d + basin_overfill; // no higher than a filled node
                        add[k] = dhk;
                    }

                    // 4. Fill, in a loop of its own: the loop above reads the neighbours' fill
                    const bool full = area <= area_ref;
                    #pragma acc loop vector
                    for (int k=b0; k<=b1; ++k)
                        fill[k] += full ? top[k] - fill[k] + basin_overfill : add[k];

                    if (full) {                       // not counted; go on with the rest of the time
                        --itry;
                        dt_next = dt_cycle * (1. - area/area_ref);
                    }
                    filling = itry < rounds;
                }
                // A left source that found no basin, or only filled basins to the top, also
                // stops the right one.
                if (itry == 0) more = false;
            }

            #pragma acc loop vector
            for (int i=0; i<ntop; ++i)
                (*var.surfinfo.dh)[i] += fill[i];

            // Written only for the report: a write moves the memory page to the GPU, and the host
            // reads other data of that page in every step.
            if (is_report) {
                #pragma acc loop seq
                for (int k=0; k<6; ++k)
                    report[k] = found_basins[k];
            }
        }

        if (is_report) {
            #pragma acc wait
            std::cout << "\t** Sedimentation report: \n";
            out_basin_info(double_vec(top, top + ntop));
            if (report[0] < 0 && !report[4])
                std::cout << "\tNo basin exist.\n";
            for (int side=0; side<2; ++side) {
                if (report[2*side] >= 0)
                    std::cout << "\tSource " << side << " : Basin at " << report[2*side]
                              << " " << report[2*side+1] << "\n";
                if (report[4+side])
                    std::cout << "\tSource " << side << " : No accommodation space.\n";
            }
        }
    }

    // Runs after terrigenous_deposition(), which has sized the scratch array.
    void hemipelagic_deposition(const Param& param, const Variables& var)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        const int ntop = var.surfinfo.ntop;
        const bool is_report = param.control.is_reporting_terrigenous_info && var.steps%10000 == 0;
        // hemipelagic and pelagic sedimentation (Emmerich et al., 2009): the maximum
        // accumulation rates (m/s) times dt
        const double dh_hemipelagic = param.control.hemipelagic_sedimentation_rate * var.dt;
        const double dh_pelagic = param.control.pelagic_sedimentation_rate * var.dt;
        const double base_level = var.surfinfo.base_level;
        const double depth_max = param.control.hemipelagic_max_depth;
        const double width = param.control.hemipelagic_width;
        const double pelagic_width = param.control.pelagic_increasing_width;
        double* dhs = var.surfinfo.basin_work->data();   // this step's sediment, for the report

#ifndef ACC
        #pragma omp parallel for if(ntop >= min_threaded_loop) default(none) shared(var) \
            firstprivate(ntop, dh_hemipelagic, dh_pelagic, base_level, depth_max, width, \
                         pelagic_width, dhs)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
            firstprivate(ntop, dh_hemipelagic, dh_pelagic, base_level, depth_max, width, \
                         pelagic_width)
        for (int i=0; i<ntop; ++i) {
            const double depth = base_level - (*var.coord)[(*var.surfinfo.top_nodes)[i]][1];
            double dhi = 0.;
            if (depth > 0.) {
                dhi = dh_hemipelagic * portable::exp(-portable::pow((depth - depth_max)/width, 2));
                dhi += dh_pelagic * (1. - portable::exp(-portable::pow(depth/pelagic_width, 2)));
                (*var.surfinfo.dh)[i] += dhi;
            }
            dhs[i] = dhi;
        }
        if (is_report) {
            #pragma acc wait
            const double max_dhi = ntop > 0 ? *std::max_element(dhs, dhs + ntop) : 0.;
            std::cout << "\tMax hemi/pelagic sedimentation rate (km/Myr): " << std::fixed
                      << std::setprecision(3) << max_dhi*YEAR2SEC*1e3/var.dt << std::endl;
        }
    }
}


// Writes the volume of each of the first N elements of ELEMS at the present coordinates into VOLUME. Before a
// boundary moves, volume_old holds it for boundary_growth: volume_old is free for
// this, as update_mesh swaps it into volume, which compute_volume fills.
void save_boundary_volumes(const Variables& var, const int_vec& elems, int n, double_vec& volume)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, elems, volume) firstprivate(n) if(n >= min_threaded_loop)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < n; ++i) {
        const int e = elems[i];
        volume[e] = compute_volume(var.coord->view_const((*var.connectivity)[e]));
    }
}

// update_mesh swaps volume into volume_old next, so the volume_old of ELEMS, which the
// checkpoint stores, is the volume that boundary_growth carried. No rheology reads
// volume/volume_old: the stress updates take the volume change from the strain increment.
void restore_boundary_volumes(const Variables& var, const int_vec& elems, int n, double_vec& volume)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, elems, volume) firstprivate(n) if(n >= min_threaded_loop)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<n; i++) {
        const int e = elems[i];
        volume[e] = (*var.volume_old)[e];
    }
    #pragma acc wait   // update_mesh swaps the pointers that these kernels read
}

// Finite-density surface transport has advanced the element volume before boundary correction.
static inline bool uses_updated_surface_volume(const Param& param, const Variables& var)
{
    return var.fixed_stress_buffer && var.porosity &&
           param.control.surface_process_option != 0 && var.steps != 0;
}

// The pores and materials of top element E, the I-th of top_elems, which the surface move
// scaled by RDV.
#pragma acc routine seq
static inline void mix_surface_sediment(const Variables& var, int i, int e, double rdv,
                                 double *pore_volume_fractions, bool mix_porosity, double sediment_phi,
                                 bool mix_fractions, int sediment, int nmat, bool hydraulic)
{
    // Only volume added by the surface process contributes new pores and sediment.
    const double added = rdv > 1. ? (rdv - 1.) / rdv : 0.;
    const double host_porosity = pore_volume_fractions ? var.mat->existing_porosity(e) :
        (var.porosity ? (*var.porosity)[e] : 0.);
    if (pore_volume_fractions) {
        // Newly created voids are separate corner volumes. Only host pores
        // enter the inverse for the pre-existing pore component.
        pore_volume_fractions[2*i] = host_porosity + (sediment_phi - host_porosity) * added;
        if (var.structural_porosity && added > 0.) {
            double &transport = (*var.structural_porosity)[e];
            transport += (sediment_phi-transport)*added;
        }
        const double recoverable = var.recoverable_dilation
            ? recovered_porosity(var.mat->phi0(e),var.mat->existing_biot(e),host_porosity,
                                 (*var.recoverable_dilation)[e])
            : 0.;
        pore_volume_fractions[2*i+1] = recoverable * (1. - added);
    }
    if (rdv > 1 && (mix_porosity || mix_fractions)) {
        if (mix_porosity && !pore_volume_fractions) {
            double& phi = (*var.porosity)[e];
            if (phi != sediment_phi) phi += (sediment_phi - phi) * added;
        }
        if (mix_fractions) {
            // Material fractions count solid only. Exclude both host and created
            // pores from the retained solid when a hydraulic pore inventory exists.
            const double porosity = pore_volume_fractions ? var.mat->phi(e) : host_porosity;
            const double kept = (hydraulic ? 1 - porosity : 1.) * (1 - added);
            const double deposited = (hydraulic ? 1 - sediment_phi : 1.) * added;
            if (kept + deposited > 0) {
                double* f = (*var.material_fractions)[e].data();
                double total = deposited;
                for (int m=0; m<nmat; ++m) {
                    f[m] *= kept;
                    total += f[m];
                }
                f[sediment] += deposited;
                for (int m=0; m<nmat; ++m) f[m] /= total;
            }
        }
    }
}

// Element E, the I-th that touches the bottom, whose volume restore_bottom_nodes scaled by RDV. The
// rock that left or entered was at the pressure of its depth, by the density that the Winkler
// traction takes (apply_stress_bcs), so the pressure follows the depth of the centroid; the
// deviatoric stress stays. The rock that entered is unstrained.
#pragma acc routine seq
static inline void correct_bottom_rock(const Variables& var, int i, int e, double rdv, double gravity,
                                       bool plane_strain, tensor_t& stress, tensor_t& strain, double_vec& plstrain)
{
    double rise = 0;    // of the centroid
    for (int k = 0; k < NODES_PER_ELEM; ++k) {
        const int n = (*var.connectivity)[e][k];
        if ((*var.bcflag)[n] & BOUNDZ0) rise += (*var.ntmp)[n] / NODES_PER_ELEM;
    }
    const double pressure_drop = var.mat->rho(e) * gravity * rise;
    for (int d = 0; d < NDIMS; ++d) stress[e][d] += pressure_drop;
    if (plane_strain) (*var.stressyy)[e] += pressure_drop;

    const double kept = rdv > 1. ? 1. / rdv : 1.;   // share of the volume
    plstrain[e] *= kept;
    (*var.plstrain_remesh)[e] *= kept;   // the remesh reads the growth since then
    for (int j = 0; j < NSTR; ++j) {
        const double before = strain[e][j];
        strain[e][j] *= kept;
        (*var.bottom_strain_jump)[i][j] = strain[e][j] - before;
    }
}

// The growth of boundary element E by the move of its boundary alone. VOLUME_OLD holds the volume
// before the move (save_boundary_volumes) and then carries the previous volume, scaled by the growth.
// With finite-density surface diffusion (USE_UPDATED_SURFACE_VOLUME) the material update has already
// swapped the two: VOLUME holds the volume before the move, and VOLUME_OLD the previous one.
#pragma acc routine seq
static inline double boundary_growth(const Variables& var, int e, double_vec& volume, bool use_updated_surface_volume)
{
    const double new_volume = compute_volume(var.coord->view_const((*var.connectivity)[e]));
    const double rdv = new_volume / (use_updated_surface_volume ? volume[e] : (*var.volume_old)[e]);
    (*var.volume_old)[e] = (use_updated_surface_volume ? (*var.volume_old)[e] : volume[e]) * rdv;
    volume[e] = new_volume;
    return rdv;
}

void correct_boundary_elements(const Param& param, const Variables& var, const int_vec& elems, double_vec& volume,
    tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain,
    double *pore_volume_fractions)
{
    const bool use_updated_surface_volume = uses_updated_surface_volume(param, var);
    MARK_CALL_IF(use_updated_surface_volume, var);
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // The pore index, the sediment mixing and the water load below hold for the top elements only.
    if (&elems != var.top_elems)
        die(EXIT_INTERNAL_ASSERT, "correct_boundary_elements() has no rule for elements other than top_elems.");
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    const bool plane_strain = NDIMS == 2 && param.mat.is_plane_strain;
    const bool viscous = hydraulic && param.mat.rheol_type == MatProps::rh_viscous;
    const bool lagged = !hydraulic_strain_form(param);
    const bool mix_porosity = var.porosity && param.control.surface_process_option != 0;
    const double sediment_phi = mix_porosity ? param.ic.porosity[param.mat.mattype_sediment] : 0;
    // Deposited solid is mattype_sediment; eroded volume leaves a cell's fractions unchanged.
    const bool mix_fractions = var.material_fractions && param.control.surface_process_option != 0;
    const int sediment = param.mat.mattype_sediment;
    const int nmat = param.mat.nmat;
    const bool water_load = param.bc.has_water_loading;
    const double sea_level = param.control.surf_base_level;
    const double water_weight = param.bc.sea_water_density * param.control.gravity;
    const int n = var.ntop_elems;
#ifndef ACC
    #pragma omp parallel for default(none) if(n >= min_threaded_loop) \
        shared(var, elems, volume, stress, strain, strain_rate, plstrain, pore_volume_fractions) \
        firstprivate(n, hydraulic, plane_strain, viscous, lagged, mix_porosity, sediment_phi, \
                     use_updated_surface_volume, \
                     water_load, sea_level, water_weight, mix_fractions, sediment, nmat)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        deviceptr(pore_volume_fractions) \
        firstprivate(n, hydraulic, plane_strain, viscous, lagged, mix_porosity, sediment_phi, \
                     use_updated_surface_volume, \
                     water_load, sea_level, water_weight, mix_fractions, sediment, nmat)
    for (int i=0; i<n; i++) {
        const int e = elems[i];

        const double rdv = boundary_growth(var, e, volume, use_updated_surface_volume);
        mix_surface_sediment(var, i, e, rdv, pore_volume_fractions, mix_porosity, sediment_phi,
                             mix_fractions, sediment, nmat, hydraulic);
        if (rdv <= 1.0) continue;

        // The element now holds its old material and the deposited share (rdv - 1)/rdv, which
        // settles unsheared and unstrained at the load of the surface: an isotropic stress
        // -load. Its stress, strain and plastic strain become the volume averages of the two.
        // A viscous element rebuilds its stress from its strain in each step, so there the load
        // lasts only as the pore load of a porous element.
        const bool porous = hydraulic && hydraulic_element(*var.mat, e);
        (*var.stressyy)[e] /= rdv;   // the out-of-plane stress of plane strain; else zero
        plstrain[e] /= rdv;
        if (var.plastic_pore_content) {
            (*var.plastic_pore_content)[e] /= rdv;
            (*var.pending_plastic_pore_content)[e] /= rdv;
        }
        for (int j=0;j<NSTR;j++) {
            stress[e][j] /= rdv;
            strain[e][j] /= rdv;
            strain_rate[e][j] /= rdv;
        }
        double load = 0;
        if (viscous && porous) {
            // The pore load, with the retained equivalent pore pressure at the mechanical time.
            const auto p = element_pressure<false>(var, e, *var.ppressure, *var.pending_pressure_drop,
                                                   lagged, true);
            load = var.mat->alpha_biot(e) * (p.equivalent + p.equivalent_increment);
        }
        else if (water_load) {
            // The water load at the element's top, as the top boundary carries it; every top
            // element has a node on the top boundary.
            double top = 0;
            int ntop = 0;
            #pragma acc loop seq
            for (int k=0; k<NODES_PER_ELEM; k++) {
                const int node = (*var.connectivity)[e][k];
                if ((*var.bcflag)[node] & BOUNDZ1) {
                    top += (*var.coord)[node][NDIMS-1];
                    ntop++;
                }
            }
            load = water_weight * std::max(sea_level - top / ntop, 0.0);
        }
        const double shift = load * ((rdv - 1) / rdv);   // the deposited share carries -load
        for (int d = 0; d < NDIMS; ++d) stress[e][d] -= shift;
        if (plane_strain) (*var.stressyy)[e] -= shift;
    }

}

void restore_surface_porosity(const Variables& var, const double_vec& surface_pores)
{
    MARK_CALL(var);
    // Encode the mixed pore fractions against the receiving material, after refreshing it.
    for (int i = 0; i < var.ntop_elems; ++i) {
        const int e = (*var.top_elems)[i];
        const double phi = surface_pores[2*i], recoverable = surface_pores[2*i+1];
        const double alpha = var.mat->existing_biot(e);
        restore_host_porosity(var,e,phi);
        if (var.recoverable_dilation) {
            const double gap = alpha-phi;
            double &dilation = (*var.recoverable_dilation)[e];
            const double ref = var.mat->phi0(e);
            if (recoverable != recovered_porosity(ref,alpha,phi,dilation)) {
                if (!(gap > 0. && recoverable < phi))
                    die(EXIT_RUNTIME_NAN, "Deposited recoverable pores require positive Biot pore capacity.");
                dilation = phi-recoverable >= pore_transition(ref,alpha)
                    ? portable::log1p(recoverable/gap)
                    : biot_pore_strain(ref,alpha,phi)-biot_pore_strain(ref,alpha,phi-recoverable);
            }
        }
    }
}

// For MPI, the master mesh may also execute this function on the host.
static double integrate_surface_diffusion(const Param& param, const Variables& var, bool distributed)
{
    const int owned = distributed ? mpi_node_end(var) : var.nnode;
    const double kappa = max_surface_diffusivity(param);
    double limits[2] = {};
    int steps = 1;
    for (int k=0; k<steps; ++k) {
        const bool first = k == 0;
        double bound = 0;
        limits[0] = simple_diffusion(var, owned, var.dt/steps, first, bound);
        limits[1] = bound;
#ifdef USEMPI
        if (distributed && (first || k+1 == steps))
            var.mpi->maximum(limits, first ? 2 : 1);
#endif
        if (first) {
            if (!std::isfinite(limits[1]))
                die(EXIT_MESH_QUALITY, "Invalid horizontal projection of a surface facet.");
            // The first pass already computed the full Euler increment.
            // Keep each Euler mode in [0,1]. At the stability endpoint
            // the shortest wave would alternate forever without decaying.
            if (limits[1] > 0 && kappa > 0)
                steps = explicit_substeps(var.dt, 1/(kappa*limits[1]),
                                          "Too many explicit surface diffusion steps.");
            if (steps > 1) {
#ifndef ACC
                #pragma omp parallel for default(none) shared(var) firstprivate(steps,owned)
#endif
                #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(steps,owned)
                for (int i=0; i<var.surfinfo.ntop; ++i)
                    if ((*var.surfinfo.top_nodes)[i] < owned) (*var.surfinfo.dh)[i] /= steps;
            }
        }
#ifdef USEMPI
        if (distributed) var.mpi->share_surface_dh();
#endif
    }
    return limits[0];
}

static double compute_surface_dh(const Param& param, const Variables& var)
{
    double dh_time = var.dt;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) if(var.surfinfo.ntop >= min_threaded_loop)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0;i<var.surfinfo.ntop;i++)
        (*var.surfinfo.dh)[i] = 0.;

    switch (param.control.surface_process_option) {
    case 0:
    case 1:
        return var.dt;
#ifdef HAS_GOSPL_CPP_INTERFACE
    case 11:
        dh_time = 0;
        if (var.gospl_driver != nullptr) {
            dh_time = use_gospl(param, var);
        } else {
            std::cerr << "Error: GoSPL driver not initialized for surface process option 11" << std::endl;
        }
        break;
#endif
    case 101:
        custom_surface_processes(var);
        break;
    case 102:
#ifdef THREED
        die(EXIT_UNSUPPORTED_DIM, "3D deposition of sediment processes is not ready yet.");
#else
        if (var.surfinfo.surf_diff > 0) integrate_surface_diffusion(param, var, false);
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
    return dh_time;
}

static void correct_boundary_nodes(const Variables& var, array_t& coord)
{
#ifndef ACC
    #pragma omp parallel default(none) shared(var, coord) if(var.surfinfo.ntop >= min_threaded_loop)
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
}

#pragma acc routine seq
static bool is_inverted(ConstArrayIndirectAccessor c)
{
#ifdef THREED
    return !(compute_volume(c) > 0);
#else   // compute_volume() has no sign in 2D
    return !((c[1][0] - c[0][0]) * (c[2][1] - c[0][1]) > (c[2][0] - c[0][0]) * (c[1][1] - c[0][1]));
#endif
}

// mesh.is_restoring_bottom_every_step: the bottom nodes go back to z = -zlength, and rock crosses the
// bottom. A node keeps its velocity, which is the rock's, and takes the reference position (coord0)
// and the temperature of the rock now at its place. With outflow they come from the element above the
// node; rock that enters has the node's displacement and temperature. An insulated bottom takes the
// temperature of a remesh instead (legacy_bottom_temperature). The moves go to var.ntmp, for this
// step's element correction, and to dhacc and bottom_inflow, for the markers. volume_old must hold the
// present volumes of the elements (save_boundary_volumes).
static void restore_bottom_nodes(const Param& param, const Variables& var)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    const double plane = -param.mesh.zlength;
    const bool reset_temperature = legacy_bottom_temperature(param);
    const int nbot = var.nbottom_nodes;
#ifndef ACC
    #pragma omp parallel default(none) shared(param, var) firstprivate(plane, reset_temperature, nbot) \
        if(nbot >= min_threaded_loop)
#endif
    {
        // The changes wait in tmp_result, as a node reads its neighbours.
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(plane, nbot)
        for (int i = 0; i < nbot; ++i) {
            const int n = (*var.bnodes[iboundz0])[i];
            const double move = plane - (*var.coord)[n][NDIMS-1];
            (*var.ntmp)[n] = move;
            ElemCacheAccessor change = (*var.tmp_result)[i];
            for (int d = 0; d <= NDIMS; ++d) change[d] = 0;
            change[NDIMS-1] = move;
            if (move <= 0) continue;

            // The element above the node: the one with the largest smallest dN/dz of its other nodes,
            // none of which is negative where it holds the vertical through the node.
            double dndz[NODES_PER_ELEM] = {}, largest = -std::numeric_limits<double>::max();
            int above = -1;
            #pragma acc loop seq
            for (int k = 0; k < var.support.size(n); ++k) {
                const int e = var.support.patch(n)[k];
                double gradient[NDIMS][NODES_PER_ELEM];
                get_shape_gradients(var, e, gradient);
                double smallest = std::numeric_limits<double>::max();
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    if ((*var.connectivity)[e][j] != n) smallest = std::min(smallest, gradient[NDIMS-1][j]);
                if (smallest <= largest) continue;
                largest = smallest;
                above = e;
                // get_shape_gradients() takes the volume at the start of the step.
                const double scale = (*var.volume)[e] / (*var.volume_old)[e];
                for (int j = 0; j < NODES_PER_ELEM; ++j) dndz[j] = gradient[NDIMS-1][j] * scale;
            }
            change[NDIMS-1] = 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                const int m = (*var.connectivity)[above][j];
                for (int d = 0; d < NDIMS; ++d) change[d] += move * dndz[j] * (*var.coord0)[m][d];
                change[NDIMS] += move * dndz[j] * (*var.temperature)[m];
            }
        }

#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(plane, reset_temperature, nbot)
        for (int i = 0; i < nbot; ++i) {
            const int n = (*var.bnodes[iboundz0])[i];
            ConstElemCacheAccessor change = (*var.tmp_result)[i];
            (*var.coord)[n][NDIMS-1] = plane;
            (*var.surfinfo.dhacc)[n] += (*var.ntmp)[n];
            // Rock that leaves takes the rock that entered last with it.
            (*var.bottom_inflow)[n] = std::max(0., (*var.bottom_inflow)[n] - (*var.ntmp)[n]);
            for (int d = 0; d < NDIMS; ++d) (*var.coord0)[n][d] += change[d];
            double fixed;
            if (prescribed_temperature(param, var, n, fixed)) continue;
            if (reset_temperature) (*var.temperature)[n] = var.bottom_temperature;
            else (*var.temperature)[n] += change[NDIMS];
        }
    }
}

static void stop_if_inverted(const Param& param, int elem)
{
    if (elem < 0) return;
    die_error(EXIT_MESH_QUALITY, "mesh.is_restoring_bottom_every_step: with the bottom back on z = ", -param.mesh.zlength,
              " m, element ", elem, " is inverted. Lower mesh.quality_check_step_interval or "
              "ic.isostasy_adjustment_time_in_yr, or restart from a frame whose bottom is closer to that plane.");
}

static void update_max_surface_speed(const Param& param, const Variables& var, double dh_time, SurfaceInfo& surfinfo)
{
    if (param.control.surface_process_option == 0) {
        #pragma acc wait
        surfinfo.max_surf_vel = 0;
        return;
    }
    if (dh_time == 0) {
        #pragma acc wait  // The host clears dh even on an idle GoSPL step.
        return;
    }

    double maxdh = 0.;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) reduction(max:maxdh) if(var.surfinfo.ntop >= min_threaded_loop)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(max:maxdh) async
    for (int i=0; i<var.surfinfo.ntop; ++i) {
        double tmp = fabs((*var.surfinfo.dh)[i]);

        if (maxdh < tmp)
            maxdh = tmp;
    }

    #pragma acc wait

    surfinfo.max_surf_vel = maxdh / dh_time;
}

void update_surface_topography(const Param& param, const Variables& var, array_t& coord,
                               SurfaceInfo& surfinfo, bool distributed)
{
    if (param.control.surface_process_option == 1 && surfinfo.surf_diff > 0) {
        // The diffusion steps already reduced the net displacement over all ranks.
        const double peak = integrate_surface_diffusion(param, var, distributed);
        correct_boundary_nodes(var, coord);
        #pragma acc wait
        surfinfo.max_surf_vel = peak / var.dt;
        return;
    }
    const double dh_time = compute_surface_dh(param, var);
    if (param.control.surface_process_option != 0) correct_boundary_nodes(var, coord);
    update_max_surface_speed(param, var, dh_time, surfinfo);
}

// The elements that touch a boundary whose nodes move apart from the rock.
static const int_vec& moved_elems(const Param& param, const Variables& var)
{
    return param.mesh.is_restoring_bottom_every_step ? *var.boundary_elems : *var.top_elems;
}

// Whether a boundary node has moved apart from the rock since the last mesh check. The moves of a restored
// bottom node can cancel, so its inflow counts too.
static bool boundary_moves_pending(const Variables& var)
{
    const double_vec& dhacc = *var.surfinfo.dhacc;
    const auto& top = *var.surfinfo.top_nodes;
    if (std::any_of(top.begin(), top.end(), [&](int n) { return dhacc[n] != 0.; })) return true;
    if (!var.bottom_inflow) return false;   // the bottom is not restored
    const auto& bottom = *var.bnodes[iboundz0];
    return std::any_of(bottom.begin(), bottom.end(),
                       [&](int n) { return dhacc[n] != 0. || (*var.bottom_inflow)[n] != 0.; });
}

// At a mesh check or before a remesh: puts the markers of the boundary elements back at their places
// in the rock, from the moves that dhacc accumulates, deletes those whose rock is or was outside, and
// adds markers for the new rock: sediment for the deposited volume, which edvacc_surf accumulates, and
// the inflow at the bottom (bottom_inflow).
static void correct_boundary_markers(const Param& param, const Variables& var, const int_vec& elems,
                                     const double_vec& volume, std::vector<MarkerSet*> &markersets,
                                     int_vec2D& elemmarkers, int_vec2D& markers_in_elem)
{
    const bool skip_idle = param.control.has_hydraulic_diffusion && param.control.surface_process_option == 0;
    double_vec& dhacc = *var.surfinfo.dhacc;
    double_vec& edvacc = *var.surfinfo.edvacc_surf;
    // Material motion preserves marker weights. A restart can carry pending
    // surface displacement and deposition even with surface processes off.
    const bool move_markers = !skip_idle || boundary_moves_pending(var);
    const bool deposit_markers = !skip_idle ||
        std::any_of(edvacc.begin(), edvacc.end(), [](double dv) { return dv != 0.; });
    if (deposit_markers && !move_markers) {
        // Deposition reads the new volumes on the host.
        #pragma acc wait
    }
    if (move_markers)
        markersets[0]->correct_boundary_marker(param, var, elems, volume, dhacc, elemmarkers, markers_in_elem);
    if (deposit_markers)
        markersets[0]->set_surface_marker(param, var, volume, param.mat.mattype_sediment,
                                         edvacc, elemmarkers, markers_in_elem);
    if (param.mesh.is_restoring_bottom_every_step) {
        markersets[0]->add_inflow_markers(var, volume, elemmarkers, markers_in_elem);
        // Not before: the rock that entered takes the marker density of its element.
        markersets[0]->replenish_boundary_markers(param, var, elems, var.ntop_elems, var.nboundary_elems);
    }
    if (move_markers) {
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, dhacc) if(var.nnode >= min_threaded_loop)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
        for (int n=0; n<var.nnode; n++) {
            dhacc[n] = 0.;
            if (var.bottom_inflow) (*var.bottom_inflow)[n] = 0.;
        }
    }
}

void correct_pending_markers(const Param& param, Variables& var)
{
    if (!var.surfinfo.dhacc || !var.surfinfo.top_nodes) return;
    #pragma acc wait
    if (!boundary_moves_pending(var)) return;
    // The new marker counts change the means of the elements, and must not change their pores.
    double_vec pores(var.pore_strain ? 2 * var.ntop_elems : 0);
    if (var.pore_strain)
        for (int i = 0; i < var.ntop_elems; ++i)
            mix_surface_sediment(var, i, (*var.top_elems)[i], 1., pores.data(), false, 0., false, 0, 0, true);
    correct_boundary_markers(param, var, moved_elems(param, var), *var.volume, var.markersets,
                             *var.elemmarkers, *var.markers_in_elem);
    refresh_materials(var);
    if (var.pore_strain) restore_surface_porosity(var, pores);
}

// All that follows from a boundary node that moves apart from the rock: the node itself and the
// elements that touch it every step, their markers at a mesh check.
static void correct_boundaries(const Param& param, const Variables& var, array_t& coord, SurfaceInfo& surfinfo,
                               tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain,
                               double_vec& volume, std::vector<MarkerSet*> &markersets,
                               int_vec2D& elemmarkers, int_vec2D& markers_in_elem,
                               double *pore_volume_fractions)
{
    const bool restore_bottom = param.mesh.is_restoring_bottom_every_step;
    const int_vec& elems = moved_elems(param, var);
    const int n = restore_bottom ? var.nboundary_elems : var.ntop_elems;
    const bool top_moves = param.control.surface_process_option != 0;
    const bool nodes_move = top_moves || restore_bottom;
    const bool marker_step = var.steps != 0 &&
                             var.steps % param.mesh.quality_check_step_interval == 0;
    // With no moving node the element correction changes nothing, but on a marker step it puts
    // the volume at the present coordinates in volume for the marker updates.
    const bool correct = nodes_move || marker_step;
    const bool use_updated_surface_volume = uses_updated_surface_volume(param, var);
    if (correct && !use_updated_surface_volume) save_boundary_volumes(var, elems, n, *var.volume_old);
    update_surface_topography(param, var, coord, surfinfo);
    if (restore_bottom) restore_bottom_nodes(param, var);
    if (correct)
        correct_boundary_elements(param, var, *var.top_elems, volume, stress, strain, strain_rate, plstrain,
                                  pore_volume_fractions);
    int inverted = -1;   // a bottom element; the device writes it by the next wait
    if (restore_bottom) {
        const int first = var.ntop_elems;
        const double gravity = param.control.gravity;
        const bool plane_strain = NDIMS == 2 && param.mat.is_plane_strain;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, elems, volume, stress, strain, plstrain) \
            firstprivate(first, n, gravity, plane_strain) reduction(max:inverted) if(n - first >= min_threaded_loop)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
            firstprivate(first, n, gravity, plane_strain) reduction(max:inverted)
        for (int i = first; i < n; ++i) {
            const int e = elems[i];
            const double rdv = boundary_growth(var, e, volume, false);
            correct_bottom_rock(var, i-first, e, rdv, gravity, plane_strain, stress, strain, plstrain);
            if (is_inverted(var.coord->view_const((*var.connectivity)[e]))) inverted = std::max(inverted, e);
        }
    }
    // The main loop rebuilds the serpentinization grid on marker maintenance steps.
    if (marker_step) {
        #pragma acc wait
        stop_if_inverted(param, inverted);
        correct_boundary_markers(param, var, elems, volume, markersets, elemmarkers, markers_in_elem);
    }
    // Last: the marker updates read the volume after the move. It waits for the device.
    if (correct && !use_updated_surface_volume) restore_boundary_volumes(var, elems, n, volume);
    if (use_updated_surface_volume) {
        #pragma acc wait   // The host reads the composition and pore targets.
    }
    stop_if_inverted(param, inverted);
}

#ifndef THREED
static void report_terrigenous_rates(const Variables& var)
{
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

void surface_processes(const Param& param, const Variables& var, array_t& coord, tensor_t& stress, tensor_t& strain, \
                       tensor_t& strain_rate, double_vec& plstrain, double_vec& volume, \
                       SurfaceInfo& surfinfo, std::vector<MarkerSet*> &markersets, \
                       int_vec2D& elemmarkers, int_vec2D& markers_in_elem,
                       double *pore_volume_fractions)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Surface, var, 0.0)) return;
#endif
    if (var.pore_strain && param.control.surface_process_option != 0)
        mark_stale(var, {CALL(restore_surface_porosity)});

    PROFILE_RANGE_DETAIL(__FUNCTION__);

    correct_boundaries(param, var, coord, surfinfo, stress, strain, strain_rate, plstrain, volume,
                       markersets, elemmarkers, markers_in_elem, pore_volume_fractions);
    // GoSPL's dh is the change of a whole coupling interval, not of this step: clear it, as the
    // remesh takes dh / dt for the speed of the surface.
    if (param.control.surface_process_option == 11)
        std::fill(surfinfo.dh->begin(), surfinfo.dh->end(), 0.);
#ifndef THREED
    if (param.control.is_reporting_terrigenous_info && var.steps%10000 == 0 && var.steps != 0)
        report_terrigenous_rates(var);
#endif
}

static constexpr const char *platen_constraint_error =
    "A rigid top platen requires free vertical motion at every top node.";

void validate_platen_constraints(const Param& param, const Variables& var)
{
    for (int side = iboundn0; side <= iboundn3; ++side) {
        if (param.bc.side[side].type[0] != 'v') continue;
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
        if (held_component_count(param.bc.side[ib]) == 0) continue;
        for (int n=0; n<nn; ++n) {
            if (!((*var.bcflag)[n] & (1U << ib))) continue;
            double norm2 = 0;
            for (int d=0; d<NDIMS; ++d) norm2 += (*var.bnormals)[ib][d]*(*var.bnormals)[ib][d];
            if (!std::isfinite(norm2) || std::abs(norm2-1) > 1e-10)
                bad_normal = 1;
            const double nz = (*var.bnormals)[ib][NDIMS-1];
            if (param.bc.side[ib].horizontal_normal && !(1-nz*nz > 1e-14))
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
        // Start with the longest row. Near a coordinate plane, normalizing
        // a tiny row of I-J first can turn roundoff into a second constraint.
        int pivot = 0;
        double largest = 0;
        for (int i=0; i<NDIMS; ++i) {
            double norm2 = 0;
            for (int d=0; d<NDIMS; ++d) {
                const double a = p[n][i*NDIMS+d];
                norm2 += a*a;
            }
            if (norm2 > largest) {
                pivot = i;
                largest = norm2;
            }
        }
        for (int i=0; i<NDIMS; ++i) {
            const int row = (pivot+i) % NDIMS;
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
