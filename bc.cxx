#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <memory>
#include <type_traits>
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
#include "fields.hpp"
#include "geometry.hpp"
#include "compaction_flow.hpp"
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


double find_max_vbc(const BC &bc, double vbc_fallback)
{
    double max_vbc_val = vbc_fallback;
    for (int i=0; i<nbdrytypes; ++i)
        max_vbc_val = std::max(max_vbc_val, bc.side[i].max_speed);
    return max_vbc_val;
}


void create_boundary_normals(const Param &param, const Variables &var, array_t &bnormals,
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
                    die(EXIT_MESH_QUALITY);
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

// Continuous datum reset (bc.datum_relax_steps = N > 0), called once per step after update_mesh:
// each base node moves 1/N of its deflection back to z = -zlength, the nodes above it the same
// fraction with a weight falling linearly from 1 at their column's base node to 0 at
// bc.datum_relax_depth above it. The continuous replacement of flatten_bottom's snap
// (doc/dev/winkler-datum-reset.md). Bookkeeping per moved element: (1) var.volume AND var.volume_old (update_mesh has already
// swapped and recomputed them this step; the next update_stress reads dv = volume/volume_old - 1)
// and the NMD reference volume are scaled by V_after/V_before, so neither dv nor the drift sees the
// move while var.volume stays the true geometry; (2) the stress and pf shift by the
// reference-pressure difference of the centroid move, the re-centring the remesh remap applies.
// What it is NOT: the remesh remap re-interpolates every field at fixed physical positions and
// deletes sub-floor material; here every field (T, plastic strain, deviatoric stress, phi, the
// barycentric markers) rides with its node, i.e. material inside the band is displaced upward by
// the base displacement times the weight. Confine that with bc.datum_relax_depth.
void relax_base_datum(const Param& param, const Variables& var)
{
    if (!param.bc.has_winkler_foundation || param.bc.datum_relax_steps <= 0) return;
    array_t& coord = *var.coord;
    double_vec& dz = *var.ntmp;        // per-node shift
    double_vec& vol_before = *var.etmp;
    int_vec& touched = *var.etmp_int;
    const int_vec& column = *var.datum_base_node;
    double inv_n = 1.0 / param.bc.datum_relax_steps;   // non-const: named in shared() (gcc-8)
    double zbase = -param.mesh.zlength;
    double band = param.bc.datum_relax_depth > 0 ? param.bc.datum_relax_depth : 3.0 * param.mesh.resolution;   // 0 = auto
    bool cflow = param.control.is_compaction_flow();
#ifndef ACC
    #pragma omp parallel default(none) shared(param, var, coord, dz, vol_before, touched, column, inv_n, zbase, band, cflow)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int n = 0; n < var.nnode; ++n) {
            const double defl = coord[column[n]][NDIMS-1] - zbase;          // the base under this node
            double w = 1.0 - (coord[n][NDIMS-1] - coord[column[n]][NDIMS-1]) / band;   // 1 at the column's base node, 0 at the band top and above
            if (w < 0.0) w = 0.0;
            dz[n] = -defl * w * inv_n;
        }
        // elements that move: volume before the shift
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int e = 0; e < var.nelem; ++e) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            int t = 0;
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                if (dz[conn[k]] != 0.0) t = 1;
            touched[e] = t;
            if (t) vol_before[e] = compute_volume(coord.view_const(conn));
        }
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int n = 0; n < var.nnode; ++n)
            coord[n][NDIMS-1] += dz[n];
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int e = 0; e < var.nelem; ++e) {
            if (!touched[e]) continue;
            ConstConnAccessor conn = (*var.connectivity)[e];
            const double ratio = compute_volume(coord.view_const(conn)) / vol_before[e];
            (*var.vol_ref)[e] *= ratio;
            (*var.volume)[e] *= ratio;
            (*var.volume_old)[e] *= ratio;
            if (cflow) (*var.porosity)[e] /= ratio;   // keeps phi*V, like every mesh move
            double dzc = 0.0, zc = 0.0;
            for (int k = 0; k < NODES_PER_ELEM; ++k) { dzc += dz[conn[k]]; zc += coord[conn[k]][NDIMS-1]; }
            dzc /= NODES_PER_ELEM; zc /= NODES_PER_ELEM;
            // compression-negative stress: shallower centroid -> smaller reference pressure
            // TODO: a raw-z difference; the remesh round trip shifts by SurfaceReference, which also
            // carries the attenuated relief and the water term.
            const double dp = ref_pressure(param, zc) - ref_pressure(param, zc - dzc);
            for (int i = 0; i < NDIMS; ++i) (*var.stress)[e][i] -= dp;
            if (var.mat->is_plane_strain) (*var.stressyy)[e] -= dp;
            if (cflow) (*var.fluid_pressure)[e] += dp;   // fluid_pressure is compression-positive
        }
    }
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
        if (!param.bc.side[i].support) continue;
        if (i != iboundz0 && i != iboundz1 && !var.side_reference)
            die(EXIT_INTERNAL_ASSERT, "A supported side wall under gravity has no side_reference.");

        // Plain host reads of two vector sizes: an `acc kernels` block here becomes a serial device
        // kernel plus a synchronization per boundary per step (nvc++).
        int bound = static_cast<int>(var.bfacets[i]->size());
        int nbdry_nodes = static_cast<int>(var.bnodes[i]->size());

#ifndef ACC
        #pragma omp parallel default(none) \
            shared(param, var, force, i, NODE_OF_FACET, bound, nbdry_nodes, displacement_dt) firstprivate(consistent)
#endif
        {
            // loops over all bdry facets
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(consistent)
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
                // rho_eff: the melt mixture under compaction flow, the saturated bulk under hydraulics.
                const double density = !winkler ? 0. : var.mat->rho_eff(e);
                // c: a point of the facet, at its candidate height.
                const auto pressure = [&](const double* c) {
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
                    for (int j=0; j<NODES_PER_FACET; ++j) tmp[f*NODES_PER_FACET + j] = weights[j];
                } else {
                    double normal[NDIMS], zcenter;
                    normal_vector_of_facet(facet_coord, normal, zcenter);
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
                    for (int d=0; d<NDIMS; ++d) tmp[f*NDIMS + d] = p * normal[d] / NODES_PER_FACET;
                }
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(consistent)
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

// Writes each top element's volume at the present coordinates into VOLUME. Before the
// surface move, volume_old holds it for correct_surface_element: volume_old is free for
// this, as update_mesh swaps it into volume, which compute_volume fills.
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

// update_mesh swaps volume into volume_old next, so the top elements' volume_old, which the
// checkpoint stores, is the volume that correct_surface_element carried. No rheology reads
// volume/volume_old: the stress updates take the volume change from the strain increment.
void restore_top_volumes(const Variables& var, double_vec& volume)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, volume)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<var.ntop_elems; i++) {
        const int e = (*var.top_elems)[i];
        volume[e] = (*var.volume_old)[e];
    }
    #pragma acc wait   // update_mesh swaps the pointers that these kernels read
}

void correct_surface_element(const Param& param, const Variables& var, double_vec& volume, \
    tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain,
    double *pore_volume_fractions)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    bool extrude = param.bc.surface_extrusion;            // non-const: g++ 8 rejects a const in shared()
    // Non-const as extrude above. Its fields stay on rank zero under MPI.
    bool cflow = param.control.is_compaction_flow();
    double voladv = 0.;   // .compaction ledger slot LED_VOLADV (led_voladv): the surface moves' melt, removed-sign
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    const bool plane_strain = NDIMS == 2 && param.mat.is_plane_strain;
    const bool viscous = hydraulic && param.mat.rheol_type == MatProps::rh_viscous;
    const bool lagged = !hydraulic_strain_form(param);
    const bool mix_porosity = param.has_porosity() && param.control.surface_process_option != 0;
    const double sediment_phi = mix_porosity ? param.ic.porosity[param.mat.mattype_sediment] : 0;
    // Deposited solid is mattype_sediment; eroded volume leaves a cell's fractions unchanged.
    const bool mix_fractions = var.material_fractions && param.control.surface_process_option != 0;
    const int sediment = param.mat.mattype_sediment;
    const int nmat = param.mat.nmat;
    const bool water_load = param.bc.has_water_loading;
    const double sea_level = param.control.surf_base_level;
    const double water_weight = param.bc.sea_water_density * param.control.gravity;
#ifndef ACC
    #pragma omp parallel for default(none) reduction(+:voladv) \
        shared(var, volume, stress, strain, strain_rate, plstrain, extrude, cflow, pore_volume_fractions) \
        firstprivate(hydraulic, plane_strain, viscous, lagged, mix_porosity, sediment_phi, \
                     water_load, sea_level, water_weight, mix_fractions, sediment, nmat)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(+:voladv) async \
        deviceptr(pore_volume_fractions) \
        firstprivate(hydraulic, plane_strain, viscous, lagged, mix_porosity, sediment_phi, \
                     water_load, sea_level, water_weight, mix_fractions, sediment, nmat)
    for (int i=0; i<var.ntop_elems; i++) {
        const int e = (*var.top_elems)[i];

        ConstArrayIndirectAccessor coord1 = var.coord->view_const((*var.connectivity)[e]);
        double new_volumes = compute_volume(coord1);
        // The growth by the surface move alone (volume_old holds the volume before it);
        // volume_old then carries the previous volume, scaled by that growth.
        double rdv =  new_volumes / (*var.volume_old)[e];
        (*var.volume_old)[e] = volume[e] * rdv;
        const double melt_prev = cflow ? (*var.porosity)[e] * volume[e] : 0.0;
        volume[e] = new_volumes;
        // Only volume added by the surface process contributes new pores and sediment.
        const double added = rdv > 1. ? (rdv - 1.) / rdv : 0.;
        const double phi0 = pore_volume_fractions ? var.mat->phi(e) : (*var.porosity)[e];
        if (pore_volume_fractions) {
            pore_volume_fractions[2*i] = phi0 + (sediment_phi - phi0) * added;
            if (var.plastic_porosity && added > 0.) {
                double &transport = (*var.plastic_porosity)[e];
                transport += (sediment_phi-transport)*added;
            }
            const double recoverable = var.pore_dilation
                ? recovered_porosity(var.mat->phi0(e),var.mat->existing_biot(e),phi0,(*var.pore_dilation)[e])
                : 0.;
            pore_volume_fractions[2*i+1] = recoverable * (1. - added);
        }
        if (rdv > 1 && (mix_porosity || mix_fractions)) {
            if (mix_porosity && !pore_volume_fractions) {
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
        // An extruded deposit carries no melt: dilute by the growth. Erosion (rdv < 1) keeps the
        // element's state, so it takes melt with the solid.
        if (extrude && rdv > 1.0) (*var.porosity)[e] /= rdv;
        // The surface move alone: cf_scale_porosity_by_volume keeps phi*V through the solid's own
        // deformation, which volume_old already excludes.
        if (cflow) voladv -= (*var.porosity)[e] * (*var.volume_old)[e] - melt_prev;
        if (rdv <= 1.0) continue;

        // The element now holds its old material and the deposited share (rdv - 1)/rdv, which
        // settles unsheared and unstrained at the load of the surface: an isotropic stress
        // -load. Its stress, strain and plastic strain become the volume averages of the two.
        // A viscous element rebuilds its stress from its strain in each step, so there the load
        // lasts only as the pore load of a porous element.
        const bool porous = hydraulic && hydraulic_element(*var.mat, e);
        (*var.stressyy)[e] /= rdv;   // the out-of-plane stress of plane strain; else zero
        plstrain[e] /= rdv;
        if (cflow) (*var.cf_damage)[e] /= rdv;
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
            const auto p = element_pressure<false>(var, e, *var.ppressure, *var.dppressure,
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
                const int n = (*var.connectivity)[e][k];
                if ((*var.bcflag)[n] & BOUNDZ1) {
                    top += (*var.coord)[n][NDIMS-1];
                    ntop++;
                }
            }
            load = water_weight * std::max(sea_level - top / ntop, 0.0);
        }
        const double shift = load * ((rdv - 1) / rdv);   // the deposited share carries -load
        for (int d = 0; d < NDIMS; ++d) stress[e][d] -= shift;
        if (plane_strain) (*var.stressyy)[e] -= shift;
    }
    #pragma acc wait   // the async reduction writes voladv, a local: wait before it goes out of scope
    if (param.control.is_compaction_flow())
        const_cast<Variables&>(var).cf_budget[LED_VOLADV] += voladv;

}

// The material of the extrusive deposit (bc.surface_extrusion).
static int extrusive_material(const Param& param)
{
    return (param.mat.mattype_extrusive >= 0) ? param.mat.mattype_extrusive : param.mat.mattype_sediment;
}

void restore_surface_porosity(const Variables& var, const double_vec& surface_pores)
{
    // Encode the mixed pore fractions against the receiving material, after refreshing it.
    for (int i = 0; i < var.ntop_elems; ++i) {
        const int e = (*var.top_elems)[i];
        const double phi = surface_pores[2*i], recoverable = surface_pores[2*i+1];
        const double alpha = var.mat->alpha_biot(e);
        restore_host_porosity(var,e,phi);
        if (var.pore_dilation) {
            const double gap = alpha-phi;
            double &dilation = (*var.pore_dilation)[e];
            const double ref = var.mat->phi0(e);
            if (recoverable != recovered_porosity(ref,alpha,phi,dilation)) {
                if (!(gap > 0. && recoverable < phi))
                    die(EXIT_RUNTIME_NAN, "Deposited recoverable pores require positive Biot pore capacity.");
                dilation = phi-recoverable >= pore_transition(ref,alpha)
                    ? std::log1p(recoverable/gap)
                    : biot_pore_strain(ref,alpha,phi)-biot_pore_strain(ref,alpha,phi-recoverable);
            }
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

    // Surface extrusion (bc.surface_extrusion): the melt height erupted this step
    // (surfinfo.hmelt_extr, filled per pf substep in update_porosity) becomes a solid deposit
    // dh_extr = h_melt*rho_f/rho_dep, added to dh so the existing chain moves the nodes and
    // corrects elements/markers. hmelt_extr is overwritten with dh_extr here and zeroed after
    // the facet loop; edvacc_surf receives dh - dh_extr (sediment only), edvacc_extr the
    // extrusive share (its own material in set_surface_marker below), erosion netted from it first.
    // (non-const locals: g++ 8 rejects a const in shared(); the acc kernels take them firstprivate)
    bool extrude = param.bc.surface_extrusion;
    int mat_x = extrusive_material(param);
    // Mass-conserving thickness: melt of density rho_f (mat.fluid_rho0) becomes solid of density rho0[mat_x].
    // A vesicular deposit is expressed as a low-rho0 material, NOT as a void factor here -- the
    // model has no void field for the deposit, so dividing by (1 - phi_v) would create mass.
    double ratio = extrude ? cf_rho_f(param) / param.mat.rho0[mat_x] : 0.0;
    if (extrude && param.control.compaction_facet_gate) {
        // update_porosity booked melt VOLUME per top node from the gated top-facet fluxes. Turn
        // it into a height with the node's horizontal share, the same base the ledger below
        // multiplies back (the node raise is vertical, so the base is unchanged by then): the
        // deposit is then exactly the melt the transport released.
        int nbad = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) reduction(+:nbad)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(+:nbad) async
        for (int i = 0; i < var.surfinfo.ntop; ++i) {
            const int nsup = var.surfinfo.support_surf.size(i);
            const int* sup = var.surfinfo.support_surf.patch(i);
            double A = 0.;
            for (int k = 0; k < nsup; ++k) {
                ConstArrayIndirectAccessor cs = var.coord->view_const((*var.connectivity_surface)[sup[k]]);
                A += compute_area_facet(cs) / NDIMS;
            }
            double& h = (*var.surfinfo.hmelt_extr)[(*var.surfinfo.top_nodes)[i]];
            if (A > 0.) h /= A;
            else if (h > 0.) ++nbad;
        }
        #pragma acc wait   // nbad is read on the host next
        if (nbad > 0) {
            die_error(EXIT_INTERNAL_ASSERT, nbad, " top node(s) erupted melt but have no horizontal "
                      "surface share (every adjacent top facet is vertical).");
        }
    }
    if (extrude) {
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, ratio)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i = 0; i < var.surfinfo.ntop; ++i) {
            const int nt = (*var.surfinfo.top_nodes)[i];
            (*var.surfinfo.hmelt_extr)[nt] *= ratio;          // now the deposit thickness
        }

        // LATERAL SPREADING (mat.extrusion_spread): conservative smoothing of the deposit over the
        // surface facet graph, so the pile flows out instead of standing where it erupted.
        //   dv_n = a * sum_f w_f * (mean_f(h) - h_n),   w_f = base_f/NDIMS,   h_n += dv_n / sum_f w_f
        // Summed over nodes the exchange telescopes to zero, so sum_n h_n*A_n -- the deposit volume
        // the ledger, the topography and the markers all derive from -- is conserved to round-off.
        // h_new = (1-a)h_n + a*(convex combination of h), so it cannot go negative or overshoot for
        // a <= 1; a per-sweep FRACTION, not a diffusivity, so it needs no CFL and cannot interact
        // with dt. Gathers over support_surf: race-free, and one kernel for 2D and 3D.
        // Exact, not second-order, because compute_area_facet is the HORIZONTAL projection: the
        // only coordinate change before the ledger reads the same base is the vertical node raise
        // below, so w_f here is bit-identical to w_f there.
        double alpha = param.mat.extrusion_spread;
        const int nsweep = (alpha > 0.0) ? param.mat.extrusion_spread_sweeps : 0;
        if (nsweep > 0) {
            // Hoisted: nothing inside the sweeps moves a node, so the NDIMS*nsweep evaluations
            // per facet collapse to one. Same coords, same expression -- w_f stays bit-identical.
#ifndef ACC
            #pragma omp parallel for default(none) shared(var)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int f = 0; f < var.surfinfo.etop; ++f) {
                ConstArrayIndirectAccessor cs = var.coord->view_const((*var.connectivity_surface)[f]);
                (*var.surfinfo.spread_wf)[f] = compute_area_facet(cs) / NDIMS;
            }
        }
        for (int sweep = 0; sweep < nsweep; ++sweep) {
#ifndef ACC
            #pragma omp parallel for default(none) shared(var, alpha)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i = 0; i < var.surfinfo.ntop; ++i) {
                const int nsup = var.surfinfo.support_surf.size(i);
                const int* sup = var.surfinfo.support_surf.patch(i);
                const double h_i = (*var.surfinfo.hmelt_extr)[(*var.surfinfo.top_nodes)[i]];
                double A = 0., S = 0.;
                for (int k = 0; k < nsup; ++k) {
                    const int f = sup[k];
                    const double w = (*var.surfinfo.spread_wf)[f];
                    double h_avg = 0.;
                    for (int j = 0; j < NDIMS; ++j)
                        h_avg += (*var.surfinfo.hmelt_extr)[(*var.connectivity_surface)[f][j]];
                    h_avg /= NDIMS;
                    A += w;
                    S += w * (h_avg - h_i);
                }
                // A == 0 is legal, not defensive: the projection vanishes for a node whose every
                // surface facet is vertical (a cliff step). Such a node keeps its own thickness.
                (*var.surfinfo.spread_dv)[i] = (A > 0.) ? alpha * S / A : 0.;
            }
#ifndef ACC
            #pragma omp parallel for default(none) shared(var)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i = 0; i < var.surfinfo.ntop; ++i)
                (*var.surfinfo.hmelt_extr)[(*var.surfinfo.top_nodes)[i]] += (*var.surfinfo.spread_dv)[i];
        }

#ifndef ACC
        #pragma omp parallel for default(none) shared(var)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i = 0; i < var.surfinfo.ntop; ++i)
            (*var.surfinfo.dh)[i] += (*var.surfinfo.hmelt_extr)[(*var.surfinfo.top_nodes)[i]];
        // var.etmp collects each top element's deposit VOLUME this step (element-sized scratch;
        // the zero pass covers top_elems while the facet loop writes top_facet_elems -- safe
        // because top_facet_elems is a SUBSET of top_elems, both deriving from bfacets[iboundz1]
        // and the support of the top nodes (mesh.cxx create_top_elems);
        // free here -- the option-1 diffusion above is done with it and nothing downstream reads it).
#ifndef ACC
        #pragma omp parallel for default(none) shared(var)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i = 0; i < var.ntop_elems; ++i)
            (*var.etmp)[(*var.top_elems)[i]] = 0.;
    }
}

// apply_surface_dh's NMD V_ref bracket for a step that does not move the surface. (V_ref/V)*V
// is not exact. MPI's idle surface step returns before this call, so an MPI run with NMD keeps
// V_ref unreseated where a serial run takes this round-off.
void reseat_top_vol_ref(const Variables& var)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < var.ntop_elems; ++i) {
        const int e = (*var.top_elems)[i];
        (*var.vol_ref)[e] /= compute_volume(var.coord->view_const((*var.connectivity)[e]));
    }
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < var.ntop_elems; ++i) {
        const int e = (*var.top_elems)[i];
        (*var.vol_ref)[e] *= compute_volume(var.coord->view_const((*var.connectivity)[e]));
    }
}

void apply_surface_dh(const Param& param, const Variables& var, array_t& coord, SurfaceInfo& surfinfo)
{
    // (non-const locals: g++ 8 rejects a const in shared(); the acc kernels take them firstprivate)
    bool extrude = param.bc.surface_extrusion;
    double depo = 0.;   // extrusive solid volume added this step (ledger)

#ifndef ACC
    #pragma omp parallel default(none) \
        shared(var, coord, extrude, depo)
#endif
    {
        // NMD V_ref absorbs the dh step, the volume_old idiom (the rule: the drift block in
        // dynearthsol.cxx). Options 11/101 move coord upstream of this bracket and stay priced.
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i = 0; i < var.ntop_elems; ++i) {
            const int e = (*var.top_elems)[i];
            (*var.vol_ref)[e] /= compute_volume(var.coord->view_const((*var.connectivity)[e]));
        }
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
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i = 0; i < var.ntop_elems; ++i) {
            const int e = (*var.top_elems)[i];
            (*var.vol_ref)[e] *= compute_volume(var.coord->view_const((*var.connectivity)[e]));
        }

        // update edvacc_surf of connected elements (and the extrusive share + its ledger)
        // nvc++ rejects this loop's atomic unless BOTH the target and its subscript are
        // plain (NVC++-S-0155): a std::vector::operator[] call is unacceptable in either
        // position here (nvc++ 25.7), though both forms compile in isolation. Managed memory makes
        // the host pointer valid on the device, as for every other field in these kernels, and
        // const Variables& still yields a writable double* (only the pointer is const).
        double *etmp_p = var.etmp->data();
#ifndef ACC
        #pragma omp for reduction(+:depo)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(+:depo) async
        for (int i=0;i<var.surfinfo.etop;i++) {
            double dh_e = 0.;

            for (int j=0;j<NDIMS;j++)
                dh_e += (*var.surfinfo.dh)[(*var.surfinfo.elem_and_nodes)[i][j]];

            ConstArrayIndirectAccessor coord_surf = var.coord->view_const((*var.connectivity_surface)[i]);
            double base = compute_area_facet(coord_surf);

            double dh_x = 0.;   // extrusive share of dh_e (0 when the feature is off)
            if (extrude)
                for (int j=0;j<NDIMS;j++)
                    dh_x += (*var.surfinfo.hmelt_extr)[(*var.connectivity_surface)[i][j]];
            (*var.surfinfo.edvacc_surf)[i] += (dh_e - dh_x) * base / NDIMS;
            if (extrude) {
                const double dV = dh_x * base / NDIMS;
                double& acc_x = (*var.surfinfo.edvacc_extr)[i];
                double& acc_s = (*var.surfinfo.edvacc_surf)[i];
                acc_x += dV;
                // Erosion (acc_s < 0) removes the fresh deposit first, so markers follow the facet's
                // NET growth as sediment's do. Gross booking compounds through set_surface_marker's
                // V/n: where erosion keeps V from growing, n/V grows exponentially.
                if (acc_s < 0.) {
                    const double t = std::min(acc_x, -acc_s);
                    acc_x -= t;
                    acc_s += t;
                }
                depo += dV;
                // An element can own TWO top facets (a spike in 2D, two BOUNDZ1 faces in 3D), so
                // sum atomically and do the per-element work once, below.
                // Summation order is therefore unspecified for such an element: the last bits of
                // dV are not run-to-run reproducible there.
                const int te = (*var.surfinfo.top_facet_elems)[i];
#ifndef ACC
                #pragma omp atomic update
#endif
                #pragma acc atomic update
                etmp_p[te] += dV;
            }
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
    if (extrude) {
        // Ledger (.compaction led_extruded / led_deposit) after the wait: the facet kernel above
        // finished reading hmelt_extr.
        const double ratio = cf_rho_f(param) / param.mat.rho0[extrusive_material(param)];
        Variables& mvar = const_cast<Variables&>(var);
        mvar.cf_depo_extruded += depo;
        mvar.cf_melt_extruded += depo / ratio;
    }
}

void update_surface_topography(const Param& param, const Variables& var, array_t& coord,
                               SurfaceInfo& surfinfo)
{
    compute_surface_dh(param, var, coord);
    if (param.control.surface_process_option == 0) {
        // No top node moves, but the NMD V_ref bracket of apply_surface_dh keeps its round-off.
        reseat_top_vol_ref(var);
        #pragma acc wait
        surfinfo.max_surf_vel = 0;
        return;
    }
    apply_surface_dh(param, var, coord, surfinfo);
}

void surface_processes(const Param& param, const Variables& var, array_t& coord, tensor_t& stress, tensor_t& strain, \
                       tensor_t& strain_rate, double_vec& plstrain, double_vec& volume, \
                       SurfaceInfo& surfinfo, std::vector<MarkerSet*> &markersets, \
                       int_vec2D& elemmarkers, int_vec2D& markers_in_elem,
                       double *pore_volume_fractions)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Surface, var, 0.0)) return;
#endif

    PROFILE_RANGE_DETAIL(__FUNCTION__);

    const bool topography_active = param.control.surface_process_option != 0;
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    const bool marker_step = var.steps != 0 &&
                             var.steps % param.mesh.quality_check_step_interval == 0;
    // Without a surface process no top node moves and the correction changes nothing, but on a
    // marker step it puts the volume at the present coordinates in volume for the marker updates.
    // Compaction flow books the melt change of the top elements (correct_surface_element) in
    // each step.
    const bool correct = topography_active || marker_step ||
                         param.control.is_compaction_flow();
    if (correct) save_surface_element_volumes(var, *var.volume_old);
    update_surface_topography(param, var, coord, surfinfo);

    // (non-const locals: g++ 8 rejects a const in shared(); the acc kernels take them firstprivate)
    bool extrude = param.bc.surface_extrusion;
    int mat_x = extrusive_material(param);
    // Erupted melt solidifies like consolidated melt, so its markers carry the same depletion
    // (rock_melt_solid_depletion, melting.cxx); 0 = fertile when either flag is off.
    double fmelt_x = (param.bc.melting_law == cf_melting_katz && param.mat.rock_melt_depletion)
                     ? param.mat.rock_melt_solid_depletion : 0.0;

    if (extrude) {
        // ONE pass per top element (var.etmp holds its deposit volume, summed atomically above;
        // correct_surface_element, below, makes the deposit melt-free): the erupted mass releases
        // mat.extrusion_latent_heat and equilibrates from mat.extrusion_temperature to the
        // element's own T. etmp is left holding that element's per-node energy share for the
        // nodal gather below. Identically 0 at the defaults (latent 0, temperature < 0 = host T).
        double t_dep = param.mat.extrusion_temperature;
        double lat   = param.mat.extrusion_latent_heat;
        double rho_x = param.mat.rho0[mat_x];
        // cp of the DEPOSIT, not of the receiving element: the sensible term is the erupted
        // material's own heat content change, so it pairs with rho_x. mat->cp(e) is the host's
        // marker average, which also drifts as extrusive markers accumulate.
        double cp_x = param.mat.heat_capacity[mat_x];
        bool  thermal = (lat != 0.0 || t_dep >= 0.0);
        double heat = 0.;
        int nskip = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, param, t_dep, lat, rho_x, cp_x, thermal) \
            reduction(+:heat, nskip)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(+:heat, nskip) async
        for (int i=0;i<var.ntop_elems;i++) {
            const int e = (*var.top_elems)[i];
            const double dV = (*var.etmp)[e];
            (*var.etmp)[e] = 0.;              // reused below as the per-node energy share
            if (dV <= 0. || !thermal) continue;
            ConstConnAccessor conn = (*var.connectivity)[e];
            // Te is the mean over the nodes the energy is DELIVERED to, not over all of them.
            // Averaging the pinned nodes in too makes the source non-saturating: with 2 of 3 nodes
            // held at bc.surface_temperature the sensible term vanishes only at
            // T_free = 3*t_dep - 2*T_s, so the deposit keeps injecting however hot the receiving
            // node gets -- a max-principle violation. Referencing the receiving nodes makes it
            // vanish at t_dep.
            double Te = 0.;
            int m = 0;
            for (int j=0;j<NODES_PER_ELEM;j++) {
                if (is_temperature_dirichlet(param, (*var.bcflag)[conn[j]])) continue;
                Te += (*var.temperature)[conn[j]];
                ++m;
            }
            if (m == 0) { ++nskip; continue; }
            Te /= m;
            const double E = dV * rho_x * (lat + cp_x * ((t_dep < 0.) ? 0. : (t_dep - Te)));
            (*var.etmp)[e] = E / m;
            heat += E;
        }
        if (thermal) {
            // Gather the energy onto the nodes update_temperature actually integrates, skipping
            // its Dirichlet set (is_temperature_dirichlet): a dT on a pinned row would be frozen
            // in. sum_n tmass[n]*dT_n == sum_e E_e exactly, since m counted these same nodes.
#ifndef ACC
            #pragma omp parallel for default(none) shared(var, param)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int n=0;n<var.nnode;n++) {
                if (is_temperature_dirichlet(param, (*var.bcflag)[n])) continue;
                double Esum = 0.;
                const int nsup = var.support.size(n);
                const int* sup = var.support.patch(n);
                for (int k=0;k<nsup;k++)
                    if ((*var.is_top_elem)[sup[k]]) Esum += (*var.etmp)[sup[k]];
                if (Esum != 0. && (*var.tmass)[n] > 0.)
                    (*var.temperature)[n] += Esum / (*var.tmass)[n];
            }
            #pragma acc wait
            Variables& hvar = const_cast<Variables&>(var);
            hvar.cf_heat_extruded += heat;
            if (nskip > 0 && !var.cf_extr_warned) {
                hvar.cf_extr_warned = true;
                std::cerr << "Warning: mat.extrusion_latent_heat/extrusion_temperature: " << nskip
                          << " top element(s) have every node on a Dirichlet z-boundary, so their "
                          << "eruption heat was dropped (domain one element thick?).\n";
            }
        }
        std::fill(surfinfo.hmelt_extr->begin(), surfinfo.hmelt_extr->end(), 0.0);
    }

    if (correct)
        correct_surface_element(param, var, volume, stress, strain, strain_rate, plstrain,
                                pore_volume_fractions);

    // The main loop rebuilds the serpentinization grid on marker maintenance steps.
    if (marker_step) {
        const bool skip_idle = hydraulic && !topography_active;
        double_vec& dhacc = *surfinfo.dhacc;
        double_vec& edvacc = *surfinfo.edvacc_surf;
        // Material motion preserves marker weights. A restart can carry pending
        // surface displacement and deposition even with surface processes off.
        const bool move_markers = !skip_idle ||
            std::any_of(surfinfo.top_nodes->begin(), surfinfo.top_nodes->end(),
                        [&dhacc](int n) { return dhacc[n] != 0.; });
        const bool deposit_markers = !skip_idle ||
            std::any_of(edvacc.begin(), edvacc.end(), [](double dv) { return dv != 0.; });
        if (deposit_markers && !move_markers) {
            // Deposition reads the new volumes on the host.
            #pragma acc wait
        }
        if (move_markers) {
            markersets[0]->correct_surface_marker(param, var, volume, dhacc,
                                                  elemmarkers, markers_in_elem);

#ifndef ACC
            #pragma omp parallel for default(none) shared(var)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
            for (int i=0;i<var.surfinfo.ntop;i++)
                (*var.surfinfo.dhacc)[(*var.surfinfo.top_nodes)[i]] = 0.;
        }
        if (deposit_markers) {
            markersets[0]->set_surface_marker(param, var, volume, param.mat.mattype_sediment, 0.0,
                                             edvacc, elemmarkers, markers_in_elem);
            // The extrusive deposit, with its own accumulator and material.
            if (extrude)
                markersets[0]->set_surface_marker(param, var, volume, mat_x, fmelt_x,
                                                 *surfinfo.edvacc_extr, elemmarkers, markers_in_elem);
        }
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

    // Last: the marker updates above read the volume after the move.
    if (correct) restore_top_volumes(var, volume);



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
