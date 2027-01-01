#include <algorithm>
#include <array>
#include <climits>
#include <cstdio>
#include <cstring>
#include <functional>
#include <iostream>
#include <numeric>
#include <limits>
#include <map>
#include <memory>
#include <optional>

#include "constants.hpp"
#include "parameters.hpp"
#include "field_table.hpp"
#include "monitor.hpp"
#include "mpi_simulation.hpp"

#include "barycentric-fn.hpp"
#include "bc.hpp"
#include "brc-interpolation.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "hydraulics.hpp"
#include "point_sources.hpp"
#include "matprops.hpp"
#include "mesh.hpp"
#include "mmg_utils.hpp"
#include "nn-interpolation.hpp"
#include "phasechanges.hpp"
#include "utils.hpp"
#include "markerset.hpp"
#include "thermal-remap.hpp"
#include "remeshing.hpp"
#include "remesh-scratch.hpp"
#include "output.hpp"
#include "rheology.hpp"

#ifdef THREED
#include "mmg/mmg3d/libmmg3d.h"
#else
#include "mmg/mmg2d/libmmg2d.h"
#endif

#ifdef ACC
#include "knn_bvh.hpp"
#endif

namespace { // anonymous namespace


// equilateral triangle area = 0.433*s^2, equilateral tetrahedron volume = 0.118*s^3
#ifdef THREED
const double sizefactor = 0.118;
#else
const double sizefactor = 0.433;
#endif

// Size floors from mesh.smallest_size, in mesh units: every remesh size test built on
// smallest_size reads them here, except MMG's edge floor: mmg_adapt (mmg_utils.cxx) derives
// MMG's hmin/hmax itself, hmin raised by mmg_remesh_defensive_tiny_ratio. Keep the two in step.
struct RefineFloors {
    double hmin;          // trigger edge length  = smallest_size^(1/NDIMS) * resolution
    double smallest_vol;  // min element measure  = smallest_size * sizefactor * resolution^NDIMS
    double min_dist;      // boundary-merge dist  = (smallest_size*sizefactor)^(1/NDIMS) * resolution
};
RefineFloors refine_floors(const Mesh &m)
{
    RefineFloors f;
    f.hmin         = portable::pow(m.smallest_size, 1.0/NDIMS) * m.resolution;
    f.smallest_vol = m.smallest_size * sizefactor * portable::pow(m.resolution, NDIMS);
    f.min_dist     = portable::pow(m.smallest_size * sizefactor, 1.0/NDIMS) * m.resolution;
    return f;
}


bool is_boundary(uint flag)
{
    return flag & BOUND_ANY;
}


#pragma acc routine seq
bool is_bottom(uint flag)
{
    return flag & BOUNDZ0;
}


#pragma acc routine seq
bool is_x0(uint flag)
{
    return flag & BOUNDX0;
}


#pragma acc routine seq
bool is_x1(uint flag)
{
    return flag & BOUNDX1;
}


#pragma acc routine seq
bool is_y0(uint flag)
{
    return flag & BOUNDY0;
}


#pragma acc routine seq
bool is_y1(uint flag)
{
    return flag & BOUNDY1;
}

bool is_corner(uint flag)
{
    uint f = flag & BOUND_ANY;
    if (!f) return 0;

    // A corner node will have multiple bits (2 in 2D; 3 or more in 3D) set in its flag.
    int nbits = 0;
    for (int j=0; j<nbdrytypes; j++) {
        // counting how many bits are set
        if (f & (1<<j)) nbits++;
    }

#ifdef THREED
    return (nbits >= NDIMS);
#else
    return (nbits == NDIMS);
#endif
}


void flatten_bottom(const uint_vec &old_bcflag, double *qcoord,
                    double bottom, int_vec &points_to_delete, const RefineFloors &floors)
{
    // find old nodes that are on or close to the bottom boundary

    for (std::size_t i=0; i<old_bcflag.size(); ++i) {
        uint flag = old_bcflag[i];
        if (is_bottom(flag)) {
            // restore edge nodes to initial depth
            qcoord[i*NDIMS + NDIMS-1] = bottom;
        }
        else if (flag & BOUNDZ1 && qcoord[i*NDIMS + NDIMS-1] < bottom + floors.hmin) {
            // A top node within hmin of (or below) the restored bottom: the domain has necked
            // through. Stop: MMG could keep tiny elements there and remesh at every quality check,
            // and within min_dist the collapse would weld the free surface onto the floor (NaN).
            die_error(EXIT_MESH_QUALITY, "top-surface node ", i, " (z = ", qcoord[i*NDIMS + NDIMS-1],
                      ") is within ", floors.hmin, " m (smallest_size^(1/NDIMS) * resolution) of, or"
                      " below, the bottom boundary (z = ", bottom, ").\n       The model domain has"
                      " necked through; the mesh can no longer represent the model. Stopping.");
        }
        else if (qcoord[i*NDIMS + NDIMS-1] < bottom + floors.min_dist) {
            // Delete every non-bottom node within min_dist of (or below) the bottom: an interior
            // one inverts its elements once the bottom snaps back up, a side-wall one below the
            // corner degenerates the corner elements. The MMG collapse removes it.
            points_to_delete.push_back(i);
        }
    }
}

void flatten_x0(const uint_vec &old_bcflag, double *qcoord,
                int_vec &points_to_delete, double min_dist, double plane = 0.)
{
    for (std::size_t i=0; i<old_bcflag.size(); ++i) {
        uint flag = old_bcflag[i];
        if (is_x0(flag))
            qcoord[i*NDIMS] = plane;
        // Delete any non-x0 node within min_dist of (or past) the plane, a top or bottom node
        // carried past the corner too (skipping boundary nodes leaves an orphan wedge there).
        // flatten_x1/y0/y1 do the same.
        else if (! is_x0(flag))
            if (qcoord[i*NDIMS] < plane + min_dist)
                points_to_delete.push_back(i);
    }
}

void flatten_x1(const uint_vec &old_bcflag, double *qcoord,
                double side, int_vec &points_to_delete, double min_dist)
{
    for (std::size_t i=0; i<old_bcflag.size(); ++i) {
        uint flag = old_bcflag[i];
        if (is_x1(flag))
            qcoord[i*NDIMS] = side;
        else if (! is_x1(flag))
            if (qcoord[i*NDIMS] > (side - min_dist))
                points_to_delete.push_back(i);
    }
}

void flatten_y0(const uint_vec &old_bcflag, double *qcoord,
                    int_vec &points_to_delete, double min_dist)
{
    for (std::size_t i=0; i<old_bcflag.size(); ++i) {
        uint flag = old_bcflag[i];
        if (is_y0(flag))
            qcoord[i*NDIMS + 1] = 0.;
        else if (! is_y0(flag))
            if ( qcoord[i*NDIMS + 1] < min_dist)
                points_to_delete.push_back(i);
    }
}

// remeshing_option 12: make the x0 wall vertical again at the x of its top corner (x0 and top),
// for a wall whose foot lags or leads its top (a push tapered toward a fixed bottom). Nodes left
// outside, within min_dist of the new wall or past it, are marked as flatten_x0 marks them.
// Returns the new wall position.
double flatten_x0_corner(const uint_vec &old_bcflag, double *qcoord,
                         int_vec &points_to_delete, double min_dist)
{
    double plane = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t i=0; i<old_bcflag.size(); ++i)
        if (is_x0(old_bcflag[i]) && (old_bcflag[i] & BOUNDZ1)) {
            plane = qcoord[i*NDIMS];
            break;
        }
    if (std::isnan(plane))
        die(EXIT_INTERNAL_ASSERT, "flatten_x0_corner: the x0 wall has no top-corner node");
    std::cout << "      [flatten] x0 wall restored to vertical at x = " << plane << " m.\n";
    flatten_x0(old_bcflag, qcoord, points_to_delete, min_dist, plane);
    return plane;
}

void flatten_y1(const uint_vec &old_bcflag, double *qcoord,
                double side, int_vec &points_to_delete, double min_dist)
{
    // Mirror of flatten_x1 for y-direction
    for (std::size_t i=0; i<old_bcflag.size(); ++i) {
        uint flag = old_bcflag[i];
        if (is_y1(flag))
            qcoord[i*NDIMS + 1] = side;
        else if (! is_y1(flag))
            if (qcoord[i*NDIMS + 1] > (side - min_dist))
                points_to_delete.push_back(i);
    }
}


// Drift state of the restored side walls (remeshing_option 13), measured on the OLD mesh. A side
// RECEIVES material when its wall moved inward off its plane since the last remesh, and drifted
// OUTWARD when it moved out (flatten_* snaps it back, which narrows the column beside it).
// - Receiving: the R4 strip, field restore, aniso metric, division relocation, band marker
//   correction, and in 2D required interface edges unless it also drifted outward.
// - Outward: the R4 strip, in its outward form (rule_side_strip).
// - Every restored wall: the wall metric clamp, R3 pinning and R5's wall target clamp. R5 skips
//   the elements beside the wall of a side not receiving.
// prepare_side_inflow() and restore_side_fields' wall_shift also read the state.
struct SideInflowState {
    double pos_in[NSIDEWALL];   // inward extent of the old wall along its axis (lower: max; upper: min)
    double pos_out[NSIDEWALL];  // outward extent of the old wall along its axis (lower: min; upper: max)
    bool   in[NSIDEWALL];       // wall moved inward since the last remesh = receiving material
    bool   out[NSIDEWALL];      // wall moved outward since the last remesh = column snapped narrower
    SideInflowState() {
        for (int t = 0; t < NSIDEWALL; ++t) { pos_in[t] = pos_out[t] = 0.; in[t] = out[t] = false; }
    }
};

SideInflowState side_inflow_state(const Param &param, double time_in_yr, int nnode,
                                  const array_t &coord, const uint_vec &bcflag)
{
    SideInflowState s;
    for (int t = 0; t < NSIDEWALL; ++t) s.pos_in[t] = s.pos_out[t] = side_wall_plane(param.mesh, t);
    for (int n = 0; n < nnode; ++n) {
        const uint f = bcflag[n];
        for (int t = 0; t < NSIDEWALL; ++t) {
            if (!(f & SIDEWALL_FLAG[t])) continue;
            const double c = coord[n][SIDEWALL_AXIS[t]];
            s.pos_in[t]  = (t % 2 == 0) ? std::max(s.pos_in[t], c)  : std::min(s.pos_in[t], c);
            s.pos_out[t] = (t % 2 == 0) ? std::min(s.pos_out[t], c) : std::max(s.pos_out[t], c);
        }
    }
    // A wall with an inflow vbc receives at ANY inward drift: flatten_* snaps it back at every
    // remesh, so a slow wall remeshed often stays below any fixed tolerance. Any other wall
    // receives past tol: 1e-3 * resolution, an admitted guess above a static wall's round-off,
    // lowered to bad_mesh_quality's side-check distance so a drift that fires that check counts.
    // Outward drift mirrors this; an outflow vbc counts any drift (the narrowing adds up).
    const double tol = std::min(1e-3, param.mesh.max_boundary_distortion) * param.mesh.resolution;
    for (int t = 0; t < NSIDEWALL; ++t) {
        const double plane = side_wall_plane(param.mesh, t);
        const double tol_t = side_wall_vbc_is_inflow(param.bc, t, time_in_yr) ? 0. : tol;
        s.in[t] = (t % 2 == 0) ? (s.pos_in[t] > plane + tol_t) : (s.pos_in[t] < plane - tol_t);
        const double tol_o = side_wall_vbc_is_outflow(param.bc, t, time_in_yr) ? 0. : tol;
        s.out[t] = (t % 2 == 0) ? (s.pos_out[t] < plane - tol_o) : (s.pos_out[t] > plane + tol_o);
    }
    return s;
}


// Linear interpolation along a 2D polyline: set the secondary coordinate of each output point
// at its primary coordinate. The input is monotonic in the primary coordinate, ascending or
// descending, and the output runs in the same direction. A target past an end of the input
// extrapolates from the end segment.
void interpolate_curve(const array_t &input_points, array_t &output_points, int primary_index) {
    const int np = input_points.size();
    const int np_out = output_points.size();
    const int secondary_index = 1 - primary_index;

    // Walk a descending curve from its end, so one ascending scan serves both directions.
    const bool reverse = input_points[0][primary_index] > input_points[np - 1][primary_index];
    if (reverse != (output_points[0][primary_index] > output_points[np_out - 1][primary_index]))
        die(EXIT_INTERNAL_ASSERT,
            "interpolate_curve: the input and the output run in opposite directions");
    auto in = [&](int k) { return reverse ? np - 1 - k : k; };
    auto out = [&](int k) { return reverse ? np_out - 1 - k : k; };

    for (int i = 0, j = 0; i < np_out; ++i) {
        const double target = output_points[out(i)][primary_index];
        while (j < np - 2 && target > input_points[in(j + 1)][primary_index])
            j++;

        const double x0 = input_points[in(j)][primary_index];
        const double x1 = input_points[in(j + 1)][primary_index];
        const double t = (target - x0) / (x1 - x0);
        output_points[out(i)][secondary_index] = (1 - t) * input_points[in(j)][secondary_index]
                                                 + t * input_points[in(j + 1)][secondary_index];
    }
}


// use linear interpolation to calculate uniformly distributed 2D curve points
void interpolate_uniform_curve(const Param &param,const array_t &input_points,
                               array_t &output_points, int primary_index) {
    int np = input_points.size();

    double min_val = input_points[0][primary_index];
    double max_val = input_points[(np - 1)][primary_index];

    bool reverse = false;
    if (min_val > max_val) {
        std::swap(min_val, max_val);
        reverse = true;
    }
    switch (param.mesh.remeshing_option)
    {
    case 1:
        if (primary_index == (NDIMS - 1))
            min_val = -param.mesh.zlength;
        break;
    case 13:
        if (primary_index == (NDIMS - 1))
            min_val = -param.mesh.zlength;
        else if (primary_index == 0) {
            min_val = 0;
            max_val = param.mesh.xlength;
#ifdef THREED
        } else if (primary_index == 1) {
            min_val = 0;
            max_val = param.mesh.ylength;
#endif
        }
        break;
    default:
        break;
    }

    double step = (max_val - min_val) / (np - 1);

    int ind;
    for (int i = 0, j = 0; i < np; ++i) {
        if (reverse)
            ind = np - 1 - i;
        else
            ind = i;
        double target = min_val + i * step;
        output_points[ind][primary_index] = target;

        while (j < np - 2 && target > input_points[(j + 1)][primary_index]) {
            j++;
        }

        double t = (target - input_points[j][primary_index]) /
                   (input_points[j + 1][primary_index] - input_points[j][primary_index]);

        for (int k = 0; k < NDIMS; k++) {
            if (k != primary_index) {
                output_points[ind][k] =
                    (1 - t) * input_points[j][k] +
                    t * input_points[(j + 1)][k];
            }
        }
    }
}


double quadraticInterpolation(double x,
                              double x0, double x1, double x2,
                              double y0, double y1, double y2) {
    return y0 * ((x - x1) * (x - x2)) / ((x0 - x1) * (x0 - x2)) +
           y1 * ((x - x0) * (x - x2)) / ((x1 - x0) * (x1 - x2)) +
           y2 * ((x - x0) * (x - x1)) / ((x2 - x0) * (x2 - x1));
}


void new_equilateral_info(const Param& param, const Variables& var, double xlength, int *nx, int *nz, int *nnode, int *nelem, int *nseg) {

    double sqrt3_to_2 = 2./std::sqrt(3.0);

    double x_mid = xlength / 2;
    *nx = int((x_mid-0.5*param.mesh.resolution) / param.mesh.resolution)*2 + 2;
    *nz = int(param.mesh.zlength*sqrt3_to_2 / param.mesh.resolution) + 1;
    *nnode = (*nx)*((int)(((*nz)-1)/2)+1) + ((*nx)+1)*(int(((*nz)-1)/2)+(1-(*nz)%2));
    *nelem = (2*(*nx)-1) * ((*nz)-1);
    *nseg = 2*((*nz)+(*nx)-2) + 1 - (*nz)%2;
}

void get_side_nodes(const Variables& var, const segflag_t& old_segflag, const segment_t &old_segment, int side, int* side_tips) {
    int ind = 0;
    for (int i = 0; i < var.nseg; ++i) {
        if(old_segflag[i][0] == side) {
            if (ind==0) {
                side_tips[ind] = old_segment[i][0];
                ind++;
                side_tips[ind] = old_segment[i][1];
                ind++;
            } else {
                side_tips[ind] = old_segment[i][1];
                ind++;
            }
        }
    }
}


void new_uniformed_equilateral_mesh(const Param &param, Variables &var,
              const array_t &old_coord, const conn_t &old_conn,
              const segment_t &old_segment, const segflag_t &old_segflag)
{
    int nx_new, nz_new, nnode_new, nelem_new, nseg_new;

    // find sides
    int_vec side_top(var.nx), side_bottom(var.nx+1-var.nz%2), side_left(var.nz), side_right(var.nz);

    get_side_nodes(var, old_segflag, old_segment, BOUNDZ1, side_top.data());
    get_side_nodes(var, old_segflag, old_segment, BOUNDZ0, side_bottom.data());
    get_side_nodes(var, old_segflag, old_segment, BOUNDX0, side_left.data());
    get_side_nodes(var, old_segflag, old_segment, BOUNDX1, side_right.data());

    double xlength = old_coord[side_top[var.nx-1]][0] - old_coord[side_top[0]][0];

    new_equilateral_info(param, var, xlength, &nx_new, &nz_new, &nnode_new, &nelem_new, &nseg_new);

    array_t inz(var.nz);
    array_t outz(nz_new);

    double dx = param.mesh.resolution;
    double dz = -param.mesh.resolution * std::sqrt(3.0) / 2.;

    *var.coord = array_t(nnode_new);

    int istart_n2 = nx_new * (int(nz_new/2)+nz_new%2);

    // interpolate left side
    for (int j = 0; j < var.nz; ++j) {
        ConstArrayAccessor p = old_coord[side_left[j]];
        inz[j][0] = p[0];
        inz[j][1] = p[1];
    }
    // give assign z value to the new mesh
    double ddz = (old_coord[side_left[0]][1] - 0.)/(nz_new-1);

    for (int j=0; j<nz_new; ++j) {
        if (j == nz_new-1) {
            outz[j][1] = -param.mesh.zlength;
        } else {
            outz[j][1] = j * dz + old_coord[side_left[0]][1] + ddz*j;
        }
    }

    interpolate_curve(inz, outz, 1);
    for (int j = 0; j < nz_new; ++j) {
        int inc = j%2;
        int idx;
        if (inc) {
            idx = istart_n2 + int(j/2)*(nx_new+1);
        } else {
            idx = int(j/2)*nx_new;
        }
        ArrayAccessor p = (*var.coord)[idx];
        p[0] = outz[j][0];
        p[1] = outz[j][1];
    }

    // interpolate right side
    for (int j = 0; j < var.nz; ++j) {
        ConstArrayAccessor p = old_coord[side_right[j]];
        inz[j][0] = p[0];
        inz[j][1] = p[1];
    }

    // give assign z value to the new mesh
    ddz = (old_coord[side_right[0]][1] - 0.)/(nz_new-1);
    for (int j=0; j<nz_new; ++j) {
        if (j == nz_new-1) {
            outz[j][1] = -param.mesh.zlength;
        } else {
            outz[j][1] = j * dz + old_coord[side_right[0]][1] + ddz*j;;
        }
    }
    interpolate_curve(inz, outz, 1);
    for (int j = 0; j < nz_new; ++j) {
        int inc = j%2;
        int idx;
        if (inc) {
            idx = istart_n2 + (int(j/2)+1)*(nx_new+1)-1;
        } else {
            idx = (int(j/2)+1)*nx_new-1;
        }
        ArrayAccessor p = (*var.coord)[idx];
        p[0] = outz[j][0];
        p[1] = outz[j][1];
    }

    array_t inx_top(var.nx);
    array_t outx_top(nx_new);

    // interpolate top side
    for (int i = 0; i < var.nx; ++i) {
        ConstArrayAccessor p = old_coord[side_top[i]];
        inx_top[i][0] = p[0];
        inx_top[i][1] = p[1];
    }

    double bdy_dx = (xlength - (nx_new-1)*dx) / 2.;
    double bdy_dz = param.mesh.zlength - (nz_new-1)*dz;

    outx_top[0][0] = old_coord[side_top[0]][0];
    for (int i=1; i <nx_new-1; ++i)
        outx_top[i][0] = i * dx + bdy_dx + old_coord[side_top[0]][0];
    outx_top[nx_new-1][0] = old_coord[side_top[var.nx-1]][0];

    interpolate_curve(inx_top, outx_top, 0);
    for (int i = 0; i <nx_new; ++i) {
        ArrayAccessor p = (*var.coord)[i];
        p[0] = outx_top[i][0];
        p[1] = outx_top[i][1];
    }

    array_t inx_bot(var.nx+1-var.nz%2);
    array_t outx_bot(nx_new+1-nz_new%2);

    // interpolate top side
    for (int i = 0; i < var.nx+1-var.nz%2; ++i) {
        ConstArrayAccessor p = old_coord[side_bottom[i]];
        inx_bot[i][0] = p[0];
        switch (param.mesh.remeshing_option) {
        case 1:
            inx_bot[i][1] = -param.mesh.zlength;
            break;
        default:
            inx_bot[i][1] = p[1];
        }
    }
    int nbot = nx_new + 1-nz_new%2;

    outx_bot[0][0] = old_coord[side_bottom[0]][0];
    for (int i=1; i <nx_new-nz_new%2; ++i)
        outx_bot[i][0] = (i+(nz_new%2-1)+0.5*(1-nz_new%2)) * dx + bdy_dx + old_coord[side_bottom[0]][0];
    outx_bot[nx_new-nz_new%2][0] = old_coord[side_bottom[var.nx-var.nz%2]][0];

    interpolate_curve(inx_bot, outx_bot, 0);
    int bot_node0;
    if (nz_new % 2 == 0) {
        // last odd row
        bot_node0 = nnode_new - nbot;
    } else {
        // last even row
        bot_node0 = int(nz_new/2) * nx_new;
    }
    for (int i = 0; i < nbot; ++i) {
        ArrayAccessor p = (*var.coord)[bot_node0 + i];
        p[0] = outx_bot[i][0];
        p[1] = outx_bot[i][1];
    }

    // interpolate the x with left and right side nodes
    for (int j = 1; j < int(nz_new/2)+nz_new%2; ++j) {
        double xi = (*var.coord)[j*nx_new][0];
        double xe = (*var.coord)[(j+1)*nx_new-1][0];
        for (int i = 1; i < nx_new-1; ++i)
            (*var.coord)[i + j*nx_new][0] = xi + bdy_dx + i * dx;
    }
    for (int j = 0; j < int(nz_new/2)-1+nz_new%2; ++j) {
        double xi = (*var.coord)[istart_n2+j*(nx_new+1)][0];
        double xe = (*var.coord)[istart_n2+(j+1)*(nx_new+1)-1][0];
        for (int i = 1; i < nx_new; ++i)
            (*var.coord)[istart_n2 + i + j*(nx_new+1)][0] = xi + bdy_dx + (i-0.5) * dx;
    }

    array_t outx_top_fine(nx_new*2-1);
    array_t outx_bot_fine(nx_new*2-1);

    outx_top_fine[0][0] = old_coord[side_top[0]][0];
    for (int i=1; i <nx_new*2-2; ++i)
        outx_top_fine[i][0] = i * dx/2 + bdy_dx + old_coord[side_top[0]][0];
    outx_top_fine[nx_new*2-2][0] = old_coord[side_top[var.nx-1]][0];

    interpolate_curve(inx_top, outx_top_fine, 0);

    outx_bot_fine[0][0] = old_coord[side_bottom[0]][0];
    for (int i=1; i <nx_new*2-2; ++i)
        outx_bot_fine[i][0] = i * dx/2. + bdy_dx + old_coord[side_bottom[0]][0];
    outx_bot_fine[nx_new*2-2][0] = old_coord[side_bottom[var.nx-var.nz%2]][0];

    interpolate_curve(inx_bot, outx_bot_fine, 0);

    bdy_dz = param.mesh.zlength - (nz_new-2)*dz;
    dz = -param.mesh.resolution * std::sqrt(3.0) / 2.;

    double zi, ze;
    // interpolate the z with bottom and top side nodes
    for (int i = 1; i < nx_new-1; i++) {
        zi = outx_top_fine[i*2][1];
        ze = outx_bot_fine[i*2][1];
        ddz = ((zi - ze) - dz*(nz_new-2)-bdy_dz)/(nz_new-1);
        for (int j = 1; j < int(nz_new/2); j++) {
            (*var.coord)[i + j*nx_new][1] = zi + (j*2)*dz - (j*2)*ddz;
        }
    }

    for (int i = 1; i < nx_new; i++) {
        zi = outx_top_fine[i*2-1][1];
        ze = outx_bot_fine[i*2-1][1];
        ddz = ((zi - ze) - dz*(nz_new-2)-bdy_dz)/(nz_new-1);
        for (int j = 0; j < int(nz_new/2)-1+nz_new%2; j++) {
            (*var.coord)[istart_n2 + i + j*(nx_new+1)][1] = zi + (j*2+1)*dz - (j*2+1)*ddz;
        }
    }

    var.nx = nx_new;
    var.nz = nz_new;
    var.nnode = nnode_new;
    var.nelem = nelem_new;
    var.nseg = nseg_new;

    int_vec qconn, qsegment, qsegflag;
    create_equilateral_elem(var, qconn);
    create_equilateral_segments(var, qsegment, qsegflag);

    var.connectivity->load_from_buffer(qconn.data(), nelem_new);
    var.segment->load_from_buffer(qsegment.data(), nseg_new);
    var.segflag->load_from_buffer(qsegflag.data(), nseg_new);
}


using GridIndex = std::array<int,NDIMS>;

int grid_node(const GridIndex &size, const GridIndex &index)
{
#ifdef THREED
    return (index[0]*size[1]+index[1])*size[2]+index[2];
#else
    return index[0]*size[1]+index[1];
#endif
}

int grid_stride(const GridIndex &size, int axis)
{
    int stride = 1;
    for (int d=axis+1; d<NDIMS; ++d) stride *= size[d];
    return stride;
}

bool prescribed_grid_coordinate(const Mesh &mesh, int axis, int side, double &value)
{
    if (axis == NDIMS-1) {
        if (side || (mesh.remeshing_option != 1 && mesh.remeshing_option != 13)) return false;
        value = -mesh.zlength;
    } else {
        if (mesh.remeshing_option != 13) return false;
        value = side ? (axis == 0 ? mesh.xlength : mesh.ylength) : 0.;
    }
    return true;
}

// The vertical edges precede the horizontal ones, which own the corners.
void redistribute_grid_edges(const Param &param, array_t &coord, const array_t &old_coord,
                             const GridIndex &size)
{
    const int edges_per_axis = 1 << (NDIMS-1);
    for (int axis=NDIMS-1; axis>=0; --axis) {
#ifdef THREED
        #pragma omp parallel for default(none) shared(param,coord,old_coord,size) firstprivate(axis,edges_per_axis)
#endif
        for (int edge=0; edge<edges_per_axis; ++edge) {
            GridIndex index{};
            int mask = edge;
            for (int d=0; d<NDIMS; ++d) {
                if (d == axis) continue;
                index[d] = (mask & 1)*(size[d]-1);
                mask >>= 1;
            }
            const int first = grid_node(size,index);
            const int stride = grid_stride(size,axis);
            array_t in(size[axis]), out(size[axis]);
            for (int d=0; d<NDIMS; ++d) {
                double value;
                if (d != axis && prescribed_grid_coordinate(param.mesh,d,index[d]!=0,value)) {
                    for (int j=0; j<size[axis]; ++j) in[j][d] = value;
                } else {
                    for (int j=0; j<size[axis]; ++j) in[j][d] = old_coord[first+j*stride][d];
                }
            }
            interpolate_uniform_curve(param,in,out,axis);
            for (int j=0; j<size[axis]; ++j)
                for (int d=0; d<NDIMS; ++d) coord[first+j*stride][d] = out[j][d];
        }
    }
}

void interpolate_grid_line(array_t &coord, const GridIndex &size, GridIndex index, int axis)
{
    index[axis] = 0;
    const int first = grid_node(size,index);
    const int stride = grid_stride(size,axis);
    const int last = first+(size[axis]-1)*stride;
    const double start = coord[first][axis];
    const double step = (coord[last][axis]-start)/(size[axis]-1);
    for (int j=1; j<size[axis]-1; ++j) coord[first+j*stride][axis] = start+j*step;
}

#ifdef THREED
// Center a three-point stencil on the first point above the target.
int grid_stencil(const array_t &coord, const GridIndex &size, GridIndex index, int axis)
{
    const int n = grid_node(size,index);
    const double target = coord[n][axis];
    const int stride = grid_stride(size,axis);
    const int first = n-index[axis]*stride;
    for (int j=0; j<size[axis]; ++j) {
        if (coord[first+j*stride][axis] > target)
            return std::clamp(j,1,size[axis]-2);
    }
    return size[axis]-2;
}

double grid_face_height(const array_t &coord, const array_t &old_coord, const GridIndex &size,
                        GridIndex index, int a, int b, int normal)
{
    const int n = grid_node(size,index);
    const int i = grid_stencil(coord,size,index,a);
    const int j = grid_stencil(coord,size,index,b);
    const int da = grid_stride(size,a), db = grid_stride(size,b);
    const int center = n+(i-index[a])*da+(j-index[b])*db;
    double x[3], height[3];
    for (int row=0; row<3; ++row) {
        const int m = center+(row-1)*da;
        const auto low = old_coord[m-db];
        const auto mid = old_coord[m];
        const auto high = old_coord[m+db];
        x[row] = mid[a];
        height[row] = quadraticInterpolation(coord[n][b], low[b],mid[b],high[b],
                                             low[normal],mid[normal],high[normal]);
    }
    return quadraticInterpolation(coord[n][a],x[0],x[1],x[2],height[0],height[1],height[2]);
}

void interpolate_grid_faces(const Mesh &mesh, array_t &coord, const array_t &old_coord,
                            const GridIndex &size)
{
    #pragma omp parallel default(none) shared(mesh,coord,old_coord,size)
    {
        for (int normal=NDIMS-1; normal>=0; --normal) {
            const int a = normal == 0 ? 1 : 0;
            const int b = normal == NDIMS-1 ? 1 : NDIMS-1;
            for (int side=0; side<2; ++side) {
                GridIndex index{};
                index[normal] = side*(size[normal]-1);
                // Both tangential components read only the fixed edges.
                #pragma omp for nowait
                for (int i=1; i<size[a]-1; ++i) {
                    index[a] = i;
                    interpolate_grid_line(coord,size,index,b);
                }
                #pragma omp for
                for (int j=1; j<size[b]-1; ++j) {
                    index[b] = j;
                    interpolate_grid_line(coord,size,index,a);
                }

                double value = 0.;
                const bool prescribed = prescribed_grid_coordinate(mesh,normal,side,value);
                // Stencils need both components. Adjacent faces share only read-only edges.
                #pragma omp for collapse(2) nowait
                for (int i=1; i<size[a]-1; ++i) {
                    for (int j=1; j<size[b]-1; ++j) {
                        index[a] = i;
                        index[b] = j;
                        coord[grid_node(size,index)][normal] = prescribed ? value :
                            grid_face_height(coord,old_coord,size,index,a,b,normal);
                    }
                }
            }
        }
    }
}
#endif

void interpolate_grid_interior(array_t &coord, const GridIndex &size)
{
    for (int axis=0; axis<NDIMS; ++axis) {
        const int a = axis == 0 ? 1 : 0;
#ifdef THREED
        const int b = axis == NDIMS-1 ? 1 : NDIMS-1;
        #pragma omp parallel for default(none) shared(coord,size) firstprivate(axis,a,b)
#endif
        for (int i=1; i<size[a]-1; ++i) {
            GridIndex index{};
            index[a] = i;
#ifdef THREED
            for (int j=1; j<size[b]-1; ++j) {
                index[b] = j;
                interpolate_grid_line(coord,size,index,axis);
            }
#else
            interpolate_grid_line(coord,size,index,axis);
#endif
        }
    }
}

void copy_grid_topology(Variables &var, const conn_t &old_conn, const segment_t &old_segment,
                        const segflag_t &old_segflag)
{
    *var.coord = array_t(var.nnode);
    *var.connectivity = conn_t(var.nelem);
    *var.segment = segment_t(var.nseg);
    *var.segflag = segflag_t(var.nseg);

    #pragma omp parallel for default(none) shared(var,old_conn)
    for (int i = 0; i < var.nelem; ++i) {
        for (int j=0; j<NODES_PER_ELEM; ++j) (*var.connectivity)[i][j] = old_conn[i][j];
    }
    #pragma omp parallel for default(none) shared(var,old_segment,old_segflag)
    for (int i = 0; i < var.nseg; ++i) {
        for (int j=0; j<NODES_PER_FACET; ++j) (*var.segment)[i][j] = old_segment[i][j];
        (*var.segflag)[i][0] = old_segflag[i][0];
    }
}

void new_uniformed_regular_mesh(const Param &param, Variables &var,
              const array_t &old_coord, const conn_t &old_conn,
              const segment_t &old_segment, const segflag_t &old_segflag)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    copy_grid_topology(var,old_conn,old_segment,old_segflag);
#ifdef THREED
    const GridIndex size = {var.nx,var.ny,var.nz};
#else
    const GridIndex size = {var.nx,var.nz};
#endif
    redistribute_grid_edges(param,*var.coord,old_coord,size);
#ifdef THREED
    interpolate_grid_faces(param.mesh,*var.coord,old_coord,size);
#endif
    interpolate_grid_interior(*var.coord,size);
}

// ----------------------------------------------------------------------------
//  Packed-coords element measure / quality (MMG policy and collapse; option-13 snap)
// ----------------------------------------------------------------------------

// Signed measure of an element (2x area in 2D, 6x volume in 3D) from packed node coords.
double signed_elem_measure(const double *coord, const int *elem)
{
#ifdef THREED
    const double *a = coord + elem[0]*3, *b = coord + elem[1]*3;
    const double *c = coord + elem[2]*3, *d = coord + elem[3]*3;
    double bx=b[0]-a[0], by=b[1]-a[1], bz=b[2]-a[2];
    double cx=c[0]-a[0], cy=c[1]-a[1], cz=c[2]-a[2];
    double dx=d[0]-a[0], dy=d[1]-a[1], dz=d[2]-a[2];
    return bx*(cy*dz-cz*dy) - by*(cx*dz-cz*dx) + bz*(cx*dy-cy*dx);
#else
    const double *a = coord + elem[0]*2, *b = coord + elem[1]*2, *c = coord + elem[2]*2;
    return (b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1]);
#endif
}
// elem_quality on packed coords (0..1, equilateral = 1), measured from THESE coords instead of
// var.volume so it can judge an element after flatten_* moved its nodes; <= 0 = degenerate/inverted.
double packed_elem_quality(const double *coord, const int *elem, double m)
{
#ifdef THREED
    if (m <= 0.0) return m;
    const double vol = m / 6.0;
    double area_sum = 0.0;
    static const int faces[4][3] = {{0,1,2},{0,1,3},{2,3,0},{2,3,1}};
    for (int f = 0; f < 4; ++f) {
        const double *a = coord + elem[faces[f][0]]*3;
        const double *b = coord + elem[faces[f][1]]*3;
        const double *c = coord + elem[faces[f][2]]*3;
        double ux=b[0]-a[0], uy=b[1]-a[1], uz=b[2]-a[2];
        double vx=c[0]-a[0], vy=c[1]-a[1], vz=c[2]-a[2];
        double nx=uy*vz-uz*vy, ny=uz*vx-ux*vz, nz=ux*vy-uy*vx;
        area_sum += 0.5 * std::sqrt(nx*nx + ny*ny + nz*nz);
    }
    return 216.0 * std::sqrt(3.0) * vol * vol / (area_sum * area_sum * area_sum);
#else
    if (m <= 0.0) return m;
    const double area = 0.5 * m;
    double d2_sum = 0.0;
    for (int k = 0; k < 3; ++k) {
        const double *a = coord + elem[k]*2, *b = coord + elem[(k+1)%3]*2;
        double dx=b[0]-a[0], dy=b[1]-a[1];
        d2_sum += dx*dx + dy*dy;
    }
    return 4.0 * std::sqrt(3.0) * area / d2_sum;
#endif
}

double packed_elem_quality(const double *coord, const int *elem)
{
    return packed_elem_quality(coord, elem, signed_elem_measure(coord, elem));
}

// Shared by check_mesh_tangle() and the bottom-fold repair in optimize_mesh_2d().
namespace {

// The tolerance of the fold test: an element's signed measure counts only beyond
// tangle_rel() * maxedge^NDIMS. Round-off in it is ~1e-15 of maxedge^NDIMS, a fold is O(1), so
// 1e-9 (not tuned) ignores noise and leaves anything flatter to the tiny/quality triggers.
double tangle_rel() { return 1e-9; }

// The fold test of check_mesh_tangle(), shared with the bottom-fold repair in optimize_mesh_2d()
// so both read one predicate: the first element wound against the majority orientation, counting
// only elements beyond their tolerance, or -1. measure(e, m, tol) gives element e's signed
// measure and tangle_rel() * its longest edge^NDIMS.
template <typename Measure>
int first_folded_element(int nelem, const Measure &measure)
{
    int npos = 0, nneg = 0;
    for (int e = 0; e < nelem; ++e) {
        double m, tol; measure(e, m, tol);
        if (m >  tol) ++npos;
        else if (m < -tol) ++nneg;
    }
    const double ref = (npos >= nneg) ? 1.0 : -1.0;   // majority winding is the "correct" one
    for (int e = 0; e < nelem; ++e) {
        double m, tol; measure(e, m, tol);
        if (std::fabs(m) > tol && m * ref < 0.0) return e;
    }
    return -1;
}

} // anonymous namespace

// A node's plastic-strain size target: init_elem_size_n * (patch-volume-weighted mean of
// 1/(1 + coeff*plstrain))^(1/NDIMS), before the top-element inflation, the floor and the wall cap.
// compute_metric_field's aggregation and refine_initial_weak_zone (mesh.cxx, on the raw initial
// mesh) repeat the formula: keep them equal.
static double plastic_size_target(const Variables &var, double coeff, int n)
{
    double vol_ratio = 0.0;
    const int npatch = var.support.size(n);
    const int* patch = var.support.patch(n);
    for (int i=0; i<npatch; ++i)
        vol_ratio += (*var.volume)[patch[i]] / (1.0 + coeff * (*var.plstrain)[patch[i]]);
    vol_ratio /= (*var.volume_n)[n];
#ifdef THREED
    return (*var.init_elem_size_n)[n] * portable::cbrt(vol_ratio);
#else
    return (*var.init_elem_size_n)[n] * std::sqrt(vol_ratio);
#endif
}

// Absolute lengths on the old mesh, recomputed at each remesh. Neither
// transient field limits nor the coarsening guard enter the plastic history.
struct FieldSizeLimits {
    double_vec target;
    double_vec density_recovery_limit;
};

void limit_nodal_target_size(ConstConnAccessor conn, double target, double_vec &size)
{
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        size[conn[i]] = std::min(size[conn[i]], target);
}

void limit_size_by_temperature_gradient(const Variables &var, double max_difference, double_vec &size)
{
    const auto &temperature = *var.temperature;
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double gradient[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, gradient);
        double norm2 = 0;
        for (int d = 0; d < NDIMS; ++d) {
            double derivative = 0;
            for (int i = 1; i < NODES_PER_ELEM; ++i)
                derivative += gradient[d][i] * (temperature[conn[i]] - temperature[conn[0]]);
            norm2 += derivative * derivative;
        }
        if (!std::isfinite(norm2))
            die(EXIT_RUNTIME_NAN, "MMG refinement requires finite temperature gradients.");
        if (norm2 > 0)
            limit_nodal_target_size(conn, max_difference / std::sqrt(norm2), size);
    }
}

// Find the node across a facet, rejecting cells touching only a vertex or edge.
int opposite_node(ConstConnAccessor conn, int facet, ConstConnAccessor other)
{
    int opposite = -1;
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        int i = 0;
        while (i < NODES_PER_FACET && other[j] != conn[NODE_OF_FACET[facet][i]]) ++i;
        if (i < NODES_PER_FACET) continue;
        if (opposite >= 0) return -1;
        opposite = other[j];
    }
    return opposite;
}

// Each facet belongs to at most two cells. The ascending support rows let
// the lower-numbered cell visit the pair once without an adjacency table.
int higher_index_facet_neighbor(const Variables &var, int e, int facet, int &opposite)
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    // Every neighbor shares all facet nodes. Search the shortest row.
    int n = conn[NODE_OF_FACET[facet][0]];
    for (int j = 1; j < NODES_PER_FACET; ++j) {
        const int candidate = conn[NODE_OF_FACET[facet][j]];
        if (var.support.size(candidate) < var.support.size(n)) n = candidate;
    }
    const int *patch = var.support.patch(n);
    for (int i = var.support.size(n) - 1; i >= 0 && patch[i] > e; --i) {
        opposite = opposite_node(conn, facet, (*var.connectivity)[patch[i]]);
        if (opposite >= 0) return patch[i];
    }
    return -1;
}

void limit_size_by_density_contrast(const Param &param, const Variables &var, FieldSizeLimits &size)
{
    // The MMG mesh is on the host. Evaluate each cell once, even if all
    // its faces meet the threshold. No face search is needed at uniform density.
    const bool partial = param.control.has_hydraulic_diffusion && var.mat->has_partial_saturation && !var.fixed_stress_buffer;
    double_vec density(var.nelem);
    double lowest = std::numeric_limits<double>::infinity(), highest = 0;
    #pragma omp parallel for default(none) shared(param,var,density) firstprivate(partial) \
        reduction(min:lowest) reduction(max:highest)
    for (int e = 0; e < var.nelem; ++e) {
        const double rho = element_bulk_density(param, var, e, partial);
        density[e] = rho;
        lowest = std::min(lowest, rho > 0 && std::isfinite(rho) ? rho : 0.);
        highest = std::max(highest, rho);
    }
    if (lowest == 0)
        die(EXIT_RUNTIME_NAN, "MMG refinement requires finite positive bulk densities.");
    if (lowest == highest) return;
    const double target = param.mesh.mmg_density_target_size;
    if (param.mesh.mmg_remesh_size_recovery_ratio > 0)
        size.density_recovery_limit.assign(var.nnode, std::numeric_limits<double>::infinity());
    const array_t &coord = *var.coord;
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        for (int f = 0; f < FACETS_PER_ELEM; ++f) {
            int across;
            const int other = higher_index_facet_neighbor(var, e, f, across);
            if (other < 0 || density[e] == density[other]) continue;
            ConstConnAccessor neighbor = (*var.connectivity)[other];
            const double mean = 0.5 * density[e] + 0.5 * density[other];
            const double threshold = param.mesh.mmg_min_density_contrast * mean;
            const double jump = std::abs(density[e] - density[other]);
            if (jump >= threshold) {
                limit_nodal_target_size(conn, target, size.target);
                limit_nodal_target_size(neighbor, target, size.target);
            } else if (!size.density_recovery_limit.empty()) {
                // The centroid separation is the opposite-node distance
                // divided by NODES_PER_ELEM. With recovered edges of length
                // h it can reach 2h/NODES_PER_ELEM. Project the measured
                // slope to that separation before permitting coarsening.
                const double distance = std::sqrt(dist2(coord[conn[f]], coord[across]));
                const double allowed = 0.5 * distance * (threshold / jump);
                limit_nodal_target_size(conn, allowed, size.density_recovery_limit);
                limit_nodal_target_size(neighbor, allowed, size.density_recovery_limit);
            }
        }
    }
}

FieldSizeLimits compute_field_size_limits(const Param &param, const Variables &var)
{
    const Mesh &mesh = param.mesh;
    if (mesh.mmg_refinement_criteria == refine_plastic_strain) return {};
    FieldSizeLimits size;
    size.target.assign(var.nnode, std::numeric_limits<double>::infinity());
    if (mesh.mmg_refinement_criteria & refine_temperature_difference)
        limit_size_by_temperature_gradient(var, mesh.mmg_max_temperature_difference, size.target);
    if (mesh.mmg_refinement_criteria & refine_density_contrast)
        limit_size_by_density_contrast(param, var, size);
    const double metric_floor = mmg_metric_floor(mesh);
    for (double &h : size.target) h = std::max(h, metric_floor);
    return size;
}

void compute_metric_field(const Param &param, const Variables &var, double_vec &metric, double_vec &etmp,
                          double_vec &refined_size, const FieldSizeLimits &field_size,
                          const array_t &old_coord, const conn_t &old_connectivity)
{
    /* Desired element size (nodal metric = edge length) for MMG remeshing.
     * Its base, init_elem_size_n, is fixed at t = 0, so sizes are MAINTAINED
     * away from any trigger. Do not re-anchor the base to the CURRENT size (at coeff = 0 the band
     * stays coarse, at coeff > 0 the element count ratchets), and do not scale the edge by the
     * volume ratio itself (~NDIMS times too aggressive).
     * old_coord / old_connectivity must be the PRE-remesh mesh: *var.coord and *var.connectivity
     * are empty (moved out) here, so never read them (nor pass them to side_inflow_state).
     */
    // Not const-qualified on purpose: a const scalar is predetermined-shared in OpenMP and
    // may not appear in a shared() clause on some toolchains -- a plain local sidesteps that.
    bool plastic = param.mesh.mmg_refinement_criteria & refine_plastic_strain;
    double coeff = plastic ? param.mesh.mmg_metric_refine_coeff : 0.0;

    // Do not inflate interior targets by exp(-div u * tau): no measurable effect (the top elements
    // keep it, below).

    // plastic-strain-reduced element volumes, aggregated to nodes below
    #pragma omp parallel for default(none) shared(var, etmp, coeff)
    for (int e = 0; e < var.nelem; e++)
        etmp[e] = (*var.volume)[e] / (1.0 + coeff * (*var.plstrain)[e]);

    // SURFACE-MOTION ANTICIPATION: inflate each shrinking top element's target volume by its volume
    // loss expected over one remesh interval, so it is rebuilt with room to be crushed.
    //   rate    = d(ln measure)/dt under the nodal motion u + dh/dt e_z (shoelace in 2D, 6V
    //             gradient in 3D; exact). u's part is the element's div u: compaction inflates;
    //             translation, rotation, shear and isochoric slides give 0.
    //   inflate = min(cap, exp(-rate * tau)) for rate < 0, tau = time since the last remesh.
    // dh is the last surface-process step's (bc.cxx): zero right after a remesh, restored on a
    // restart. A repeat remesh within one step (tau = 0) gets no inflation.
    const double tau = var.time - var.last_remesh_time;
    if (var.top_elems && var.surfinfo.dh && var.dt > 0.0 && tau > 0.0) {
        // global node id -> last step's surface-process rate dh/dt (m/s)
        std::vector<double> dhdt(var.nnode, 0.0);
        for (int i = 0; i < var.surfinfo.ntop; ++i)
            dhdt[(*var.surfinfo.top_nodes)[i]] = (*var.surfinfo.dh)[i] / var.dt;
        int n_inflated = 0;
        double max_inflate = 1.0;   // largest volume factor applied, for the log
        for (int k = 0; k < var.ntop_elems; ++k) {
            const int e = (*var.top_elems)[k];
            ConstConnAccessor conn = old_connectivity[e];
            double rate;   // signed d(lnV)/dt of the element under the nodal motion rates
#ifdef THREED
            // 6V = (b-a).((c-a)x(d-a)); d(6V)/dt = sum_i grad_i(6V).u_i with
            // grad_b = (c-a)x(d-a), grad_c = (d-a)x(b-a), grad_d = (b-a)x(c-a), grad_a = -(sum).
            // The array u[] here holds the full motion rate u + dh/dt e_z of each node.
            double ea[3][3], u[4][3];
            for (int i = 0; i < 3; ++i)
                for (int d = 0; d < 3; ++d)
                    ea[i][d] = old_coord[conn[i+1]][d] - old_coord[conn[0]][d];
            for (int i = 0; i < 4; ++i) {
                const int n = conn[i];
                for (int d = 0; d < 3; ++d) u[i][d] = (*var.vel)[n][d];
                u[i][2] += dhdt[n];
            }
            auto cross = [](const double *p, const double *q, double *r) {
                r[0] = p[1]*q[2] - p[2]*q[1]; r[1] = p[2]*q[0] - p[0]*q[2]; r[2] = p[0]*q[1] - p[1]*q[0];
            };
            double gb[3], gc[3], gd[3];
            cross(ea[1], ea[2], gb); cross(ea[2], ea[0], gc); cross(ea[0], ea[1], gd);
            const double vol6 = ea[0][0]*gb[0] + ea[0][1]*gb[1] + ea[0][2]*gb[2];
            double dvol6dt = 0.0;
            for (int d = 0; d < 3; ++d)
                dvol6dt += gb[d]*(u[1][d] - u[0][d]) + gc[d]*(u[2][d] - u[0][d]) + gd[d]*(u[3][d] - u[0][d]);
            rate = dvol6dt / vol6;
#else
            const double xa = old_coord[conn[0]][0], za = old_coord[conn[0]][1];
            const double xb = old_coord[conn[1]][0], zb = old_coord[conn[1]][1];
            const double xc = old_coord[conn[2]][0], zc = old_coord[conn[2]][1];
            const double area2 = (xb - xa) * (zc - za) - (xc - xa) * (zb - za);
            // nodal motion rates: velocity + surface process (vertical)
            double ux[3], uz[3];
            for (int i = 0; i < 3; ++i) {
                const int n = conn[i];
                ux[i] = (*var.vel)[n][0];
                uz[i] = (*var.vel)[n][NDIMS-1] + dhdt[n];
            }
            // d(2A)/dt of the shoelace with moving vertices (exact for linear motion)
            const double dA2dt = ux[0]*(zb - zc) + ux[1]*(zc - za) + ux[2]*(za - zb)
                               + uz[0]*(xc - xb) + uz[1]*(xa - xc) + uz[2]*(xb - xa);
            rate = dA2dt / area2;
#endif
            if (rate < 0.0) {
                // cap 8x volume (~2.8x edge in 2D, 2x in 3D): an untuned heuristic bound
                const double inflate = std::min(8.0, portable::exp(-rate * tau));
                etmp[e] *= inflate;
                max_inflate = std::max(max_inflate, inflate);
                ++n_inflated;
            }
        }
        // printf, not cout: earlier log lines leave cout in fixed or scientific format
        if (n_inflated && param.mesh.meshing_verbosity >= 0)
            std::printf("      [metric] surface-motion anticipation: inflated the target of %d "
                        "shrinking top element(s) (largest volume factor %.6f).\n",
                        n_inflated, max_inflate);
    }

    // KEPT REFINEMENT: refined_size records each node's pre-inflation target t (the floor and wall
    // cap stay per-remesh). With mmg_metric_refine_recover = no it is the finest t the node had at
    // a remesh, and a node with t > refined_size is scaled by refined_size/t. With yes it is this
    // remesh's t, so a restart that switches to no keeps the refinement from that remesh on.
    if ((int)refined_size.size() != var.nnode)
        die(EXIT_INTERNAL_ASSERT, "compute_metric_field: refined_elem_size_n is not per node");
    bool keep = !param.mesh.mmg_metric_refine_recover;   // not const: see coeff
    int n_kept = 0;
    double min_ratio = 1.0;   // smallest refined_size/t, for the log
    #pragma omp parallel for default(none) shared(var, metric, etmp, refined_size, coeff, keep, plastic) \
        reduction(+:n_kept) reduction(min:min_ratio)
    for (int n = 0; n < var.nnode; n++) {
        double vol_ratio = 0.0;
        const int npatch = var.support.size(n);
        const int* patch = var.support.patch(n);
        for (int i=0; i<npatch; ++i)
            vol_ratio += etmp[patch[i]];
        vol_ratio /= (*var.volume_n)[n];
#ifdef THREED
        metric[n] = (*var.init_elem_size_n)[n] * portable::cbrt(vol_ratio);
#else
        metric[n] = (*var.init_elem_size_n)[n] * std::sqrt(vol_ratio);
#endif
        if (!plastic) continue;
        const double t = plastic_size_target(var, coeff, n);   // metric[n] without the inflation
        if (!keep || t <= refined_size[n]) { refined_size[n] = t; continue; }
        const double r = refined_size[n] / t;   // < 1; the inflation factor stays on top
        metric[n] *= r;
        ++n_kept;
        min_ratio = std::min(min_ratio, r);
    }
    // printf, as above
    if (n_kept && param.mesh.meshing_verbosity >= 0)
        std::printf("      [metric] kept refinement at %d node(s), the finest at %.3f of its "
                    "current plastic-strain target.\n", n_kept, min_ratio);
    // FLOOR (mmg_metric_floor): a target at MMG's hmin puts the band where MMG's output scatter
    // reaches the tiny-element trigger, and every remesh re-fires.
    {
        double metric_floor = mmg_metric_floor(param.mesh);
        #pragma omp parallel for default(none) shared(var, metric, metric_floor, field_size)
        for (int n = 0; n < var.nnode; n++) {
            if (!field_size.target.empty()) metric[n] = std::min(metric[n], field_size.target[n]);
            metric[n] = std::max(metric[n], metric_floor);
        }
    }

    // RESTORED side walls (remeshing_option 13): clamp the metric at every restored wall node to
    // resolution, for the reason refine_initial_side_walls gives.
    if (param.mesh.remeshing_option == 13) {
        uint side_bits = BOUNDX0 | BOUNDX1;
#ifdef THREED
        side_bits |= BOUNDY0 | BOUNDY1;
#endif
        double res = param.mesh.resolution;
        #pragma omp parallel for default(none) shared(var, metric, side_bits, res)
        for (int n = 0; n < var.nnode; n++)
            if ((*var.bcflag)[n] & side_bits)
                metric[n] = std::min(metric[n], res);
    }
}

// ============================================================================
//  FREEZE / REQUIRED POLICY
// ============================================================================
// Pin quiet regions during MMG adaptation to limit interpolation of fields
// such as localized plastic strain. derive_required maps the grades to MMG.
//
// Each rule may only increase the freedom allowed for a node or element.
// R1/R2 rule_repair_and_refine, R3 rule_boundary_nodes, R4 rule_side_strip,
// R5 rule_size_recovery. detect_flatten_broken supplies the R6 flags.
// mark_quiet_required applies R6 and combines it with R7 on the collapse path.
// mmg_adapt_quality_gated checks the result. Initial refinement in mesh.cxx
// uses the same gate.
// ============================================================================


// ----------------------------------------------------------------------------
//  Freedom masks + rules R1-R5 (the OLD-mesh part of the policy)
// ----------------------------------------------------------------------------

// FREE permits splits, collapses and swaps. SPLIT permits refinement and
// retains the node grades set by other rules. MMG may collapse an edge of a
// SPLIT element if the node it would remove is movable.
// Edges shared with a required element stay intact.
// FROZEN elements become required when all their nodes are pinned.
enum ElemGrade : char { ELEM_FROZEN = 0, ELEM_SPLIT = 1, ELEM_FREE = 2 };

// node_rule codes are the rule numbers: 0 = not freed by R1-R5, else 1, 3, 4 or 5 (R2 frees no
// node). An array indexed by node_rule has NODE_RULE_CODES entries.
constexpr int NODE_RULE_CODES = 6;

// Per-rule attribution, filled by compute_active_mask as the rules run, reported by
// report_freeze_summary.
struct FreezeCounts {
    int n_r1_free  = 0;               // R1 repair: low-quality / tiny
    int n_r4_free  = 0;               // R4 side strip
    int n_r5_free  = 0;               // R5 size recovery (fossil-fine / oversized)
    // Movable-NODE attribution by node_rule (R3 grades nodes, not elements, so it only shows here).
    int n_mv[NODE_RULE_CODES] = {};
};

struct FreezeMask {
    bool needs_adaptation = false;
    // MOVABLE (1) lets MMG move the node. PINNED (0) marks it required and
    // keeps its nodal fields verbatim through remapping.
    std::vector<char> node_movable;
    std::vector<char> node_rule;      // first rule that made the node movable (compute_active_mask)
    std::vector<char> elem_grade;     // ElemGrade
    FreezeCounts counts;
};

// R1-R5 make a node movable only through this. The mask only goes 0 -> 1, so node_rule records the
// first rule that freed the node: the one source of every movable-node attribution.
void free_node(FreezeMask &m, int n, char rule)
{
    if (m.node_movable[n]) return;
    m.node_movable[n] = 1;
    m.node_rule[n] = rule;
}

// Wall-band ring growth for R4, R5's fixed-side band and build_interface_req_edges (mesh.cxx keeps
// its own, size-gated copy): pass 0 marks every element with a seed node, passes 1..nrings add
// one connectivity ring each. band_node is in/out (seed it with the wall nodes); band_elem
// receives the marked elements. Returns their number.
// Array2D is SoA: never row-index .data() (conn.data() + e*NODES_PER_ELEM reads a transposed
// triangle of valid node ids); use the accessors.
int free_wall_band(int nnode, int nelem, const conn_t &conn, int nrings,
                   std::vector<char> &band_node, std::vector<char> &band_elem)
{
    int n_freed = 0;
    for (int r = 0; r <= nrings; ++r) {
        std::vector<char> next(nnode, 0);
        for (int e = 0; e < nelem; ++e) {
            if (band_elem[e]) continue;
            ConstConnAccessor el = conn[e];
            bool touch = false;
            for (int k = 0; k < NODES_PER_ELEM && !touch; ++k) touch = band_node[el[k]];
            if (!touch) continue;
            band_elem[e] = 1; ++n_freed;
            for (int k = 0; k < NODES_PER_ELEM; ++k) next[el[k]] = 1;
        }
        for (int n = 0; n < nnode; ++n)
            if (next[n]) band_node[n] = 1;
    }
    return n_freed;
}

// Release every simplex incident on an edge that needs splitting. A single
// required neighbour would otherwise prevent MMG from inserting a node.
bool needs_field_split(const array_t &coord, ConstConnAccessor conn, const double_vec &size)
{
    for (int i = 1; i < NODES_PER_ELEM; ++i) {
        const int a = conn[i];
        if (!std::isfinite(size[a])) continue;
        for (int j = 0; j < i; ++j) {
            const int b = conn[j];
            const double target = std::max(size[a], size[b]);
            if (dist2(coord[a], coord[b]) > target * target) return true;
        }
    }
    return false;
}

// R1 REPAIR + R2 REFINE (one pass):
//   REPAIR: quality < min_quality * mmg_remesh_defensive_quality_ratio, or volume below MMG's
//           floor -> FREE. The tiny term frees every node (bad_mesh_quality's return 3 is a hard
//           failure); the quality term keeps a node pinned where disjoint material bodies meet,
//           since moving it drags the boundary.
//   REFINE: active plastic strain or an edge above its field target -> SPLIT.
void rule_repair_and_refine(const Param &param, const Variables &var,
                            const array_t &coord, const conn_t &connectivity,
                            int nelem, const FieldSizeLimits &field_size, FreezeMask &m)
{
    const bool plastic = param.mesh.mmg_refinement_criteria & refine_plastic_strain;
    const double q_thr = param.mesh.min_quality * param.mesh.mmg_remesh_defensive_quality_ratio;
    // Use MMG's volume floor to avoid freeing nodes pinned by the refinement rule.
    const double repair_vol = refine_floors(param.mesh).smallest_vol
                              * param.mesh.mmg_remesh_defensive_tiny_ratio;
    const double pls_thr = param.mesh.mmg_remesh_active_plstrain;

    // Marker-material bitmask per element (mattypes >= 63 share the top bit): two elements
    // are disjoint bodies iff the masks do not intersect; a markerless element counts as disjoint.
    std::vector<uint64_t> mat_mask(nelem, 0);
    for (int e = 0; e < nelem; ++e) {
        const int_vec &em = (*var.elemmarkers)[e];
        for (int t = 0; t < (int)em.size(); ++t)
            if (em[t] > 0) mat_mask[e] |= 1ULL << std::min(t, 63);
    }

    int n_iface_pinned = 0;
    for (int e = 0; e < nelem; ++e) {
        // q^(1/3) in 3D, as bad_mesh_quality: the freeze test and the trigger use one scale
        double q = elem_quality(coord, connectivity, *var.volume, e);
#ifdef THREED
        q = portable::pow(q, 1.0 / 3);
#endif
        const bool low_q = q < q_thr;
        const bool tiny  = (*var.volume)[e] < repair_vol;
        const bool refine = (plastic && (*var.plstrain)[e] - (*var.plstrain_remesh)[e] > pls_thr)
                         || (!field_size.target.empty() &&
                             needs_field_split(coord, connectivity[e], field_size.target));
        m.needs_adaptation |= refine;
        // Distortion can require node motion. SPLIT alone can leave those nodes
        // pinned and push the repair to the quality gate's wider unfreeze.
        m.elem_grade[e] = (low_q || tiny) ? ELEM_FREE
                                          : (refine ? ELEM_SPLIT : ELEM_FROZEN);
        if (tiny) {                        // every node
            ConstConnAccessor conn = connectivity[e];
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                free_node(m, conn[i], 1);
        } else if (low_q) {
            // every node except one shared with an element of no common mattype
            ConstConnAccessor conn = connectivity[e];
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                const int n = conn[i];
                bool disjoint_nbr = false;
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                for (int k = 0; k < npatch; ++k) {
                    const int ne = patch[k];
                    if (ne != e && (mat_mask[ne] & mat_mask[e]) == 0) {
                        disjoint_nbr = true;
                        break;
                    }
                }
                if (disjoint_nbr) { ++n_iface_pinned; continue; }
                free_node(m, n, 1);
            }
        }
    }
    if (n_iface_pinned && param.mesh.meshing_verbosity >= 0)
        std::cout << "      [freeze] repair: " << n_iface_pinned
                  << " material-interface node ref(s) of low-quality elements not freed by the "
                     "quality term (the interface must not move during the repair).\n";
}

// R3 BOUNDARY. Pinned by default: quiet LID nodes (top nodes on no boundary but a restored wall), the pure
// wall nodes of restored sides (clamp_side_bits) and the bottom nodes (R4 frees some of them in an
// outward side's band). Movable: every other boundary node. A lid node is ACTIVE (2D only) when the
// last surface-process dh, as a rate over one remesh interval, moves it more than 1% of resolution.
// The pinned lid is validated only in 2D with remeshing_option 1.
void rule_boundary_nodes(const Param &param, const Variables &var, int nnode,
                         uint clamp_side_bits, FreezeMask &m)
{
    // activity = |dh|/dt * tau (dh: see SURFACE-MOTION ANTICIPATION); zero, so the lid stays pinned,
    // without dh (surface_process_option 0 or 11), at tau = 0 and while dh = 0 after a remesh.
    std::vector<char> top_active(nnode, 0);
#ifndef THREED
    const double tau = var.time - var.last_remesh_time;
    if (var.surfinfo.dh && var.dt > 0.0 && tau > 0.0) {
        // 1% of resolution per remesh interval: heuristic static/active split, untuned
        const double tol = 0.01 * param.mesh.resolution;
        for (int i = 0; i < var.surfinfo.ntop; ++i) {
            const int n = (*var.surfinfo.top_nodes)[i];
            if (std::abs((*var.surfinfo.dh)[i]) / var.dt * tau > tol)
                top_active[n] = 1;
        }
    }
#endif

    for (int n = 0; n < nnode; ++n) {
        const uint f = (*var.bcflag)[n];
        if (!f) continue;
        const uint boundary = f & BOUND_ANY;
        if (!param.mesh.mmg_remesh_pin_surface && (boundary == BOUNDZ1 || boundary == BOUNDZ0)) {
            free_node(m, n, 3);
            continue;
        }
        // Quiet lid nodes stay pinned: no flatten_* restores the free surface, a collapse removes
        // top nodes only in R7's region, and R1 frees a broken surface element's nodes. Freed,
        // they let MMG re-tessellate the whole top row at every remesh (field diffusion, topography
        // noise within hausd); a movable top corner on a restored wall lets MMG flip the corner
        // elements.
        if ((f & BOUNDZ1) && !(f & (BOUND_ANY & ~(BOUNDZ1 | clamp_side_bits)))
            && !top_active[n]) continue;
        // Pure wall nodes of a restored side stay pinned: flatten_* places them on the plane.
        if ((f & clamp_side_bits) && !(f & ~clamp_side_bits)) continue;

        // Bottom nodes (corners included) stay pinned: the boundary outline already places the
        // row (options 1 and 13 snap it, 12 slides its x0 end).
        if (f & BOUNDZ0) continue;
        free_node(m, n, 3);                 // active lid, unrestored-wall and slant nodes: movable
    }
}

// R4 SIDE STRIP (option 13): free every element touching a wall node of side_bits (receiving or
// drifted outward, SideInflowState) + ONE connectivity ring.
//   receiving: the wall band is held at ~resolution while its material advects inland; frozen,
//              it would stay fine off the wall and widen by the advection distance per remesh.
//              Its non-interface INTERIOR nodes become movable, so MMG merges the off-wall
//              elements into their coarse neighbours.
//   outward:   flatten_* snaps the wall back, which narrows a frozen band by the drift. EVERY band
//              node off that wall becomes movable (interface nodes, the top and bottom rows, in 3D
//              the adjacent walls): only moving them restores the edges the snap shortened.
// Wall connectivity sets the strip width for both cases.
void rule_side_strip(const Param &param, const Variables &var, const conn_t &connectivity,
                     int nnode, int nelem, const SideInflowState &sis, uint side_bits,
                     FreezeMask &m)
{
    std::vector<char> band_node(nnode, 0), band_elem(nelem, 0);
    for (int n = 0; n < nnode; ++n)
        if ((*var.bcflag)[n] & side_bits)
            band_node[n] = 1;                       // ring 0 grows from the wall nodes
    const int nrings = 1;
    const int n_freed = free_wall_band(nnode, nelem, connectivity, nrings, band_node, band_elem);
    // The band of the OUTWARD sides alone (a subset of band_elem), for their off-wall nodes.
    uint out_bits = 0;
    for (int t = 0; t < NSIDEWALL; ++t)
        if ((side_bits & SIDEWALL_FLAG[t]) && sis.out[t]) out_bits |= SIDEWALL_FLAG[t];
    std::vector<char> out_elem(nelem, 0);
    if (out_bits) {
        std::vector<char> out_node(nnode, 0);
        for (int n = 0; n < nnode; ++n)
            if ((*var.bcflag)[n] & out_bits) out_node[n] = 1;
        free_wall_band(nnode, nelem, connectivity, nrings, out_node, out_elem);
    }
    for (int e = 0; e < nelem; ++e) {
        if (!band_elem[e]) continue;
        m.elem_grade[e] = ELEM_FREE;
        ConstConnAccessor conn = connectivity[e];

        if (out_elem[e]) {
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                if (!((*var.bcflag)[conn[i]] & out_bits))
                    free_node(m, conn[i], 4);       // off the outward wall: movable
            continue;
        }

        const int mattype = dominant_material((*var.elemmarkers)[e]);

        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int npatch = var.support.size(conn[i]);
            const int* patch = var.support.patch(conn[i]);
            bool is_iface = false;
            for (int j = 0; j < npatch; ++j) {
                if (dominant_material((*var.elemmarkers)[patch[j]]) != mattype) {
                    is_iface = true;  // mark as interface node
                    break;
                }
            }
            if (is_iface) continue;

            if (!is_boundary((*var.bcflag)[conn[i]]))
                free_node(m, conn[i], 4);
        }
    }
    if (n_freed && param.mesh.meshing_verbosity >= 0) {
        std::cout << "      [unfreeze] side strip:";
        const char *sep = " ";
        for (int t = 0; t < NSIDEWALL; ++t) {
            if (!(side_bits & SIDEWALL_FLAG[t])) continue;
            std::cout << sep << SIDEWALL_NAME[t];
            if (sis.in[t]) std::cout << " receiving";
            if (sis.out[t])
                std::cout << (sis.in[t] ? " and" : "") << " drifted "
                          << std::abs(sis.pos_out[t] - side_wall_plane(param.mesh, t))
                          << " m outward";
            sep = ", ";
        }
        std::cout << " -- " << n_freed << " band element(s) free (wall band + " << nrings
                  << " connectivity ring(s), R1 repairs included) so MMG re-sizes the band"
                     " beside the restored wall.\n";
    }
}

#ifndef THREED
// Required MATERIAL-INTERFACE edges of the inflow band (option 13; 2D only, see mmg_adapt): the
// edges shared by two band elements of different dominant mattype, re-derived from the markers at
// every remesh. Required, they keep the interface conforming, and MMG cannot coarsen an element
// across a thin layer. Returns 0-based OLD-mesh node pairs; the collapse path translates them.
std::vector<int> build_interface_req_edges(const Variables &var, const conn_t &connectivity,
                                           int nnode, int nelem, uint inflow_side_bits)
{
    if (inflow_side_bits == 0) return {};
    std::vector<char> band_node(nnode, 0), band_elem(nelem, 0);
    for (int n = 0; n < nnode; ++n)
        if ((*var.bcflag)[n] & inflow_side_bits) band_node[n] = 1;
    free_wall_band(nnode, nelem, connectivity, 1, band_node, band_elem);

    // An interior edge is shared by exactly two triangles; emit it once, on the second share,
    // when the two dominant mattypes differ.
    std::map<std::pair<int,int>, int> first_mat;      // edge -> dominant mattype of its first elem
    std::vector<int> out;
    for (int e = 0; e < nelem; ++e) {
        if (!band_elem[e]) continue;
        const int mt = dominant_material((*var.elemmarkers)[e]);
        ConstConnAccessor el = connectivity[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int j = i + 1; j < NODES_PER_ELEM; ++j) {
                std::pair<int,int> key(std::min(el[i], el[j]), std::max(el[i], el[j]));
                auto res = first_mat.emplace(key, mt);
                if (!res.second && res.first->second != mt) {
                    out.push_back(key.first);
                    out.push_back(key.second);
                }
            }
    }
    return out;
}

} // anonymous namespace

// Bisect each over-long required interface edge at its midpoint before MMG (2D only), since MMG
// cannot split a required edge; a required edge is the only tag that reliably keeps an internal
// line (opnbdy or ref edges let MMG curve or cross it). The two adjacent triangles are split, and
// the midpoint and half-edges are marked required. A pass halves an edge at most once and splits
// a triangle at most once (tri_consumed), so an edge can need several passes: remeshes, or
// repeated calls at init. Grows coord, conn, metric, reqn, reqe (and elem_ref when non-null) in
// place and rewrites `iface`.
void presubdivide_interface_edges(std::vector<double> &coord, std::vector<int> &conn,
                                  std::vector<double> &metric, std::vector<char> &reqn,
                                  std::vector<char> &reqe, std::vector<int> &iface,
                                  int &nn, int &ne, std::vector<int> *elem_ref, bool pull_down,
                                  bool verbose)
{
    if (iface.empty()) return;
    const double FACTOR = 1.41;   // ~MMG2D's split threshold (MMG2D_LOPTL = 1.4); pre-do it here
    auto keyof = [](int a, int b){ return std::pair(std::min(a,b), std::max(a,b)); };
    std::map<std::pair<int,int>, int> ifmap;                             // iface-edge membership
    for (std::size_t k = 0; k + 1 < iface.size(); k += 2) ifmap[keyof(iface[k], iface[k+1])] = 1;
    std::map<std::pair<int,int>, std::vector<std::pair<int,int>>> adj;   // iface edge -> [(tri, opp node)]
    for (int e = 0; e < ne; ++e) {
        const int n0 = conn[e*3], n1 = conn[e*3+1], n2 = conn[e*3+2];
        const int ed[3][2] = {{n0,n1},{n1,n2},{n2,n0}}; const int opp[3] = {n2,n0,n1};
        for (int s = 0; s < 3; ++s) {
            auto k = keyof(ed[s][0], ed[s][1]);
            if (ifmap.count(k)) adj[k].push_back({e, opp[s]});
        }
    }
    std::vector<char> tri_consumed(ne, 0);
    std::vector<int> out; out.reserve(iface.size() * 2);
    int nsplit = 0;
    for (std::size_t k = 0; k + 1 < iface.size(); k += 2) {
        const int a = iface[k], b = iface[k+1];
        const double dx = coord[a*2] - coord[b*2], dz = coord[a*2+1] - coord[b*2+1];
        const double L = std::sqrt(dx*dx + dz*dz);
        const double tgt = std::min(metric[a], metric[b]);
        auto &tris = adj[keyof(a,b)];
        const bool ok = (L > FACTOR * tgt) && tris.size() == 2
                        && !tri_consumed[tris[0].first] && !tri_consumed[tris[1].first];
        if (!ok) { out.push_back(a); out.push_back(b); continue; }
        ++nsplit;
        const int m = nn++;
        coord.push_back(0.5*(coord[a*2]   + coord[b*2]));
        coord.push_back(0.5*(coord[a*2+1] + coord[b*2+1]));
        // Size the midpoint to the smallest target of the endpoints and the two apexes. At a remesh
        // (pull_down) those nodes take it too, to carry the fine wall size along the interface as
        // it advects inland (min only, so compute_metric_field's floor holds). Where mmg_adapt's
        // required-edge size applies (always at the midpoint) it replaces this size. The pull-down
        // changes the scalar metric only; the mmg_aniso_wall_ratio tensor keeps the old sizes.
        const int c0 = tris[0].second, c1 = tris[1].second;
        const double h = std::min({metric[a], metric[b], metric[c0], metric[c1]});
        if (!(h > 0.0))   // positive: compute_metric_field's output, mesh.cxx's graded wall size
            die(EXIT_INTERNAL_ASSERT, "presubdivide_interface_edges: non-positive metric");
        metric.push_back(h);
        if (pull_down) { metric[a] = h; metric[b] = h; metric[c0] = h; metric[c1] = h; }
        reqn.push_back(1);
        for (auto &tc : tris) {
            const int e = tc.first, c = tc.second;
            tri_consumed[e] = 1;
            // Children keep the parent's winding (m lies on ab), so the mesh handed to MMG stays
            // consistently oriented: (a,m,c),(m,b,c) if the parent runs a->b, else (a,c,m),(m,c,b).
            const int p0 = conn[e*3], p1 = conn[e*3+1], p2 = conn[e*3+2];
            const bool fwd = (p0 == a && p1 == b) || (p1 == a && p2 == b) || (p2 == a && p0 == b);
            conn[e*3] = a; conn[e*3+1] = fwd ? m : c; conn[e*3+2] = fwd ? c : m;   // reuse slot e
            conn.push_back(m); conn.push_back(fwd ? b : c); conn.push_back(fwd ? c : b);   // append
            reqe.push_back(reqe[e]); ++ne;                               // child inherits requiredness
            if (elem_ref) elem_ref->push_back((*elem_ref)[e]);           // ... and the reference
        }
        out.push_back(a); out.push_back(m); out.push_back(m); out.push_back(b);
    }
    iface.swap(out);
    if (nsplit && verbose)
        std::cout << "      [require] pre-subdivided " << nsplit
                  << " over-long interface edge(s) at their midpoints "
                     "(MMG cannot split a required edge itself).\n";
}

namespace {
#endif  // !THREED

// R5 SIZE RECOVERY: free a quiet element whose size left the range MMG would build. The wall clamp
// (option 13) and the plastic-strain refinement make elements finer than init_elem_size_n; frozen
// once quiet, the fine area could only grow (with mmg_metric_refine_recover = no the refinement is
// kept on purpose, so only what is finer than the kept size is freed).
//   1. t(n): plastic_size_targets (init_elem_size_n reduced by the plastic strain), times
//      compute_metric_field's kept factor, with the field targets, floor and restored-wall clamp;
//   2. achievable(n) = min over nodes s of t(s) * hgrad^rings(n,s): the gradation envelope;
//   3. FOSSIL-FINE: esize * ratio < achievable at all its nodes -> FREE to coarsen;
//   4. OVERSIZED: esize >= 2 x the largest t of its nodes (r5_oversized) -> FREE to split, since
//      MMG cannot split a required element.
// ratio = mmg_remesh_size_recovery_ratio > 1 (the hysteresis); 0 disables both branches. Elements
// on the envelope (the band and its hgrad transition) are never freed. Skipped: R2 elements,
// top-surface-connected elements, material-interface elements and the wall band + 4 rings of a
// side that does not receive. A freed element's restored-wall and bottom nodes stay pinned.
void rule_size_recovery(const Param &param, const Variables &var,
                        const conn_t &connectivity,
                        int nnode, int nelem, uint clamp_side_bits,
                        uint fixed_side_bits, const FieldSizeLimits &field_size, FreezeMask &m)
{
    const double ratio = param.mesh.mmg_remesh_size_recovery_ratio;
    if (ratio <= 0.0) return;                                    // disabled

    // Band of a side that does not receive: carried verbatim (static wall) or re-sized by R4
    // alone (outward drift).
    std::vector<char> fixed_band_elem(nelem, 0);
    if (fixed_side_bits) {
        std::vector<char> fixed_band_node(nnode, 0);
        for (int n = 0; n < nnode; ++n)
            if ((*var.bcflag)[n] & fixed_side_bits)
                fixed_band_node[n] = 1;
        free_wall_band(nnode, nelem, connectivity, 4, fixed_band_node, fixed_band_elem);
    }

    const double hgrad = 1.3;   // MMG's default gradation; mmg_adapt does not override it
    const bool plastic = param.mesh.mmg_refinement_criteria & refine_plastic_strain;
    const double coeff = plastic ? param.mesh.mmg_metric_refine_coeff : 0.0;
    const double metric_floor = mmg_metric_floor(param.mesh);

    // (1) per-node fine target
    std::vector<double> achievable, esize;
    plastic_size_targets(coeff, connectivity, *var.volume, *var.plstrain, *var.init_elem_size_n,
                         nnode, nelem, esize, achievable);
    const bool keep = plastic && !param.mesh.mmg_metric_refine_recover;
    for (int n = 0; n < nnode; ++n) {
        if (keep) {   // the kept factor compute_metric_field applied to this node's metric
            const double t = plastic_size_target(var, coeff, n);
            if (t > (*var.refined_elem_size_n)[n])
                achievable[n] *= (*var.refined_elem_size_n)[n] / t;
        }
        if ((*var.bcflag)[n] & clamp_side_bits)
            achievable[n] = std::min(achievable[n], param.mesh.resolution);  // wall clamp
        if (!field_size.target.empty()) achievable[n] = std::min(achievable[n], field_size.target[n]);
        achievable[n] = std::max(achievable[n], metric_floor);
    }

    // Targets before the gradation sweep: OVERSIZED compares an element with its own target, not
    // with an envelope a fine neighbour graded down.
    std::vector<double> target_raw = achievable;
    // MMG will aim for the full target. If that would recreate a density
    // jump, protect this band from coarsening without requesting a split.
    if (!field_size.density_recovery_limit.empty()) {
        const double target = std::max(param.mesh.mmg_density_target_size, metric_floor);
        for (int n = 0; n < nnode; ++n)
            if (achievable[n] >= field_size.density_recovery_limit[n])
                achievable[n] = std::min(achievable[n], target);
    }

    // (2) gradation envelope: fixpoint of achievable(n) <= min(elem neighbours) * hgrad.
    //     Sweeps needed = mesh diameter in rings; 512 is a heuristic cap on that diameter.
    bool converged = false;
    for (int sweep = 0; sweep < 512 && !converged; ++sweep) {
        bool changed = false;
        for (int e = 0; e < nelem; ++e) {
            ConstConnAccessor conn = connectivity[e];
            double amin = achievable[conn[0]];
            for (int i = 1; i < NODES_PER_ELEM; ++i)
                amin = std::min(amin, achievable[conn[i]]);
            const double lim = amin * hgrad;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                if (achievable[conn[i]] > lim) { achievable[conn[i]] = lim; changed = true; }
        }
        converged = !changed;
    }
    if (!converged)
        std::cout << "      [freeze] WARNING: R5 gradation envelope not converged in 512 sweeps; "
                     "size recovery may free transition elements.\n";

    // By default, skip an element on a top-surface node (var.top_elems), whose freeing would
    // unpin quiet lid nodes R3 pinned. R3's activity gate (2D only) still frees active surface
    // spots.
    const bool pin_surface = param.mesh.mmg_remesh_pin_surface;
    std::vector<char> is_top_elem;
    if (pin_surface) {
        is_top_elem.resize(nelem);
        for (int i = 0; i < var.ntop_elems; ++i)
            is_top_elem[(*var.top_elems)[i]] = 1;
    }

    // Interface guard: skip an element unless it and every element sharing its nodes have the same
    // single mattype (elem_mat: -1 if mixed or markerless). Freeing a straddling element lets MMG
    // move or coarsen across the interface, which remaps its markers; interface edges are
    // required only in an option-13 inflow band, which R4 already freed.
    std::vector<int> elem_mat(nelem, -1);
    for (int e = 0; e < nelem; ++e) {
        const int_vec &em = (*var.elemmarkers)[e];
        int mt = -1;
        for (int t = 0; t < (int)em.size(); ++t) {
            if (em[t] <= 0) continue;
            if (mt >= 0) { mt = -1; break; }   // second mattype -> mixed
            mt = t;
        }
        elem_mat[e] = mt;
    }
    // Test for fossil-fine elements against the gradation envelope to preserve
    // MMG's hgrad transition. Restrict recovery to qualifying elements.
    int n_freed = 0, n_oversized = 0, n_top_skipped = 0, n_mat_skipped = 0, n_fixed_skipped = 0;
    for (int e = 0; e < nelem; ++e) {
        if (m.elem_grade[e] == ELEM_SPLIT) continue;   // R2 growing band: nodes stay pinned
        ConstConnAccessor conn = connectivity[e];
        double ach = achievable[conn[0]], tgt = target_raw[conn[0]];
        for (int i = 1; i < NODES_PER_ELEM; ++i) {
            ach = std::min(ach, achievable[conn[i]]);
            tgt = std::max(tgt, target_raw[conn[i]]);
        }
        const bool fossil_fine = (esize[e] * ratio < ach);   // finer than envelope -> coarsen
        const bool oversized   = r5_oversized(esize[e], tgt);  // >= 2x its target -> split
        if (!fossil_fine && !oversized) continue;             // within the legal size band
        if (pin_surface && is_top_elem[e]) { ++n_top_skipped; continue; }
        if (fixed_band_elem[e]) { ++n_fixed_skipped; continue; }  // wall + 4 rings of a fixed side
        bool on_interface = (elem_mat[e] < 0);
        for (int i = 0; i < NODES_PER_ELEM && !on_interface; ++i) {
            const int npatch = var.support.size(conn[i]);
            const int* patch = var.support.patch(conn[i]);
            for (int k = 0; k < npatch; ++k)
                if (elem_mat[patch[k]] != elem_mat[e]) { on_interface = true; break; }
        }
        if (on_interface) { ++n_mat_skipped; continue; }
        m.needs_adaptation = true;
        if (m.elem_grade[e] != ELEM_FREE) { if (fossil_fine) ++n_freed; else ++n_oversized; }
        m.elem_grade[e] = ELEM_FREE;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const uint f = (*var.bcflag)[conn[i]];
            const bool pinned_bottom = (f & BOUNDZ0) && (pin_surface || (f & BOUND_ANY) != BOUNDZ0);
            if (!(f & clamp_side_bits) && !pinned_bottom)
                free_node(m, conn[i], 5);
        }
    }
    const bool verbose = param.mesh.meshing_verbosity >= 0;
    if ((n_freed || n_oversized || n_top_skipped || n_mat_skipped || n_fixed_skipped) && verbose)
        std::cout << "      [unfreeze] size recovery: freed " << n_freed
                  << " fossil-fine + " << n_oversized << " oversized(>=2x) elem(s) (skipped "
                  << n_top_skipped << " top-surface, "
                  << n_mat_skipped << " iface, "
                  << n_fixed_skipped << " fixed-side band).\n";
}


// R1-R5 on the OLD mesh; mark_quiet_required adds R6/R7 and derives MMG's required arrays.
FreezeMask compute_active_mask(const Param &param, const Variables &var,
                               const array_t &coord, const conn_t &connectivity,
                               int nnode, int nelem, const FieldSizeLimits &field_size)
{
    FreezeMask m;
    m.node_movable.assign(nnode, 0);
    m.node_rule.assign(nnode, 0);
    m.elem_grade.assign(nelem, ELEM_FROZEN);

    rule_repair_and_refine(param, var, coord, connectivity, nelem, field_size, m);   // R1 + R2

    // per-rule element attribution: count each rule's newly freed elements as it runs
    auto count_grade = [&m, nelem](char g) {
        int c = 0;
        for (int e = 0; e < nelem; ++e) if (m.elem_grade[e] == g) ++c;
        return c;
    };
    m.counts.n_r1_free = count_grade(ELEM_FREE);

    // Restored-wall masks (option 13); SideInflowState says which rule reads each.
    SideInflowState sis;
    uint  clamp_side_bits = 0, fixed_side_bits = 0, strip_side_bits = 0;
    if (param.mesh.remeshing_option == 13) {
        sis = side_inflow_state(param, var.time / YEAR2SEC, nnode, coord, *var.bcflag);
        for (int t = 0; t < NSIDEWALL; ++t) {
            clamp_side_bits |= SIDEWALL_FLAG[t];
            if (!sis.in[t]) fixed_side_bits |= SIDEWALL_FLAG[t];
            if (sis.in[t] || sis.out[t]) strip_side_bits |= SIDEWALL_FLAG[t];
        }
    }

    rule_boundary_nodes(param, var, nnode, clamp_side_bits, m);          // R3

    m.needs_adaptation |= strip_side_bits != 0;
    if (strip_side_bits)
        rule_side_strip(param, var, connectivity, nnode, nelem, sis, strip_side_bits, m);  // R4
    m.counts.n_r4_free = count_grade(ELEM_FREE) - m.counts.n_r1_free;

    // Surface-churn alarm, before R5 so it reports R1-R4: when more than CHURN_ALARM_FRAC of the
    // top nodes are movable, say which rule freed them (node_rule) and which top elements stay
    // required (as derive_required decides).
    {
        int tn = 0, tmv = 0;
        int t_mv[NODE_RULE_CODES] = {}, blk[NODE_RULE_CODES] = {};   // per node_rule
        for (int n = 0; n < nnode; ++n) {
            if (!((*var.bcflag)[n] & BOUNDZ1)) continue;
            ++tn;
            if (!m.node_movable[n]) continue;
            ++tmv;
            ++t_mv[(int)m.node_rule[n]];
        }
        int te = 0, n_free = 0, n_split = 0, n_frozen = 0, n_req = 0;
        for (int e = 0; e < nelem; ++e) {
            ConstConnAccessor conn = connectivity[e];
            bool top = false;
            for (int i = 0; i < NODES_PER_ELEM && !top; ++i)
                top = ((*var.bcflag)[conn[i]] & BOUNDZ1) != 0;
            if (!top) continue;
            ++te;
            if (m.elem_grade[e] == ELEM_FREE) { ++n_free; continue; }
            if (m.elem_grade[e] == ELEM_SPLIT) { ++n_split; continue; }
            ++n_frozen;
            bool all_fixed = true;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                if (m.node_movable[conn[i]]) all_fixed = false;
            if (all_fixed) { ++n_req; continue; }
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                if (m.node_movable[conn[i]]) ++blk[(int)m.node_rule[conn[i]]];
        }
        const double CHURN_ALARM_FRAC = 0.3;   // heuristic
        if (tmv > CHURN_ALARM_FRAC * tn)
            std::cout << "      [freeze] WARNING: surface churn -- " << tmv << "/" << tn
                      << " top-bdry nodes movable (R1=" << t_mv[1] << " R3=" << t_mv[3]
                      << " R4=" << t_mv[4] << "), MMG may re-tessellate the free surface"
                      << " and diffuse the topography.\n"
                      << "      [freeze] top-row elems: total=" << te
                      << " free(R1/R4)=" << n_free << " split(R2)=" << n_split
                      << " frozen=" << n_frozen << " -> required=" << n_req
                      << "; blocking movable-node refs: R1=" << blk[1]
                      << " R3=" << blk[3] << " R4=" << blk[4] << "\n";
    }

    rule_size_recovery(param, var, connectivity, nnode, nelem, clamp_side_bits,
                       fixed_side_bits, field_size, m);  // R5
    m.counts.n_r5_free = count_grade(ELEM_FREE) - m.counts.n_r1_free - m.counts.n_r4_free;

    // movable-node attribution for the [freeze] summary
    for (int n = 0; n < nnode; ++n)
        if (m.node_movable[n]) ++m.counts.n_mv[(int)m.node_rule[n]];
    return m;
}

// Map the freedom grades to MMG. split_node identifies nodes of SPLIT elements
// that keep their metric on required edges. See apply_required_edge_size().
void derive_required(const FreezeMask &m, int mnode, int melem, const int *conn,
                     std::vector<char> &required_node, std::vector<char> &required_elem,
                     std::vector<char> &split_node, int &n_req_node, int &n_req_elem)
{
    required_node.assign(mnode, 0);
    required_elem.assign(melem, 0);
    split_node.assign(mnode, 0);
    n_req_node = n_req_elem = 0;
    for (int e = 0; e < melem; ++e) {
        if (m.elem_grade[e] != ELEM_SPLIT) continue;
        const int *el = conn + (std::size_t)e*NODES_PER_ELEM;
        for (int i = 0; i < NODES_PER_ELEM; ++i) split_node[el[i]] = 1;
    }
    for (int n = 0; n < mnode; ++n)
        if (!m.node_movable[n]) { required_node[n] = 1; ++n_req_node; }
    // Keep small required islands to limit bad outputs and retries. Movable
    // nodes define the hinge elements. An extra ring had no effect.
    for (int e = 0; e < melem; ++e) {
        if (m.elem_grade[e] != ELEM_FROZEN) continue;   // repair/refine element: MMG may split/remesh it
        const int *el = conn + (std::size_t)e*NODES_PER_ELEM;
        bool all_fixed = true;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            if (m.node_movable[el[i]]) { all_fixed = false; break; }
        if (all_fixed) { required_elem[e] = 1; ++n_req_elem; }
    }
}


// ----------------------------------------------------------------------------
//  R6 input: what did flatten_* break?
// ----------------------------------------------------------------------------
// Elements flatten_* broke: a boundary node was snapped onto its restored plane (qcoord !=
// original_coord) and the post-flatten quality fell below min_quality. Also flags the moved and
// the deleted old nodes in affected_old_node. OLD ids throughout: qcoord and qconn are the
// flattened old mesh, not the collapse path's c_* arrays, and points_to_delete lists old nodes.
std::vector<char> detect_flatten_broken(const Param &param, std::vector<char> &affected_old_node,
                                        const array_t &original_coord,
                                        const double *qcoord, const int *qconn,
                                        int old_nnode, int old_nelem,
                                        const int_vec &points_to_delete)
{
    if ((int)affected_old_node.size() != old_nnode)
        die(EXIT_INTERNAL_ASSERT, "detect_flatten_broken: affected_old_node not sized to the old mesh");
    std::vector<char> displaced(old_nnode, 0);
    for (int n = 0; n < old_nnode; ++n)
        for (int d = 0; d < NDIMS; ++d)
            if (qcoord[n*NDIMS + d] != original_coord[n][d]) {
                displaced[n] = affected_old_node[n] = 1;
                break;
            }
    for (int n : points_to_delete) {
        if (n < 0 || n >= old_nnode)
            die(EXIT_INTERNAL_ASSERT, "detect_flatten_broken: deleted node is not an old node");
        affected_old_node[n] = 1;
    }
    std::vector<char> flatten_broken(old_nelem, 0);
    for (int e = 0; e < old_nelem; ++e) {
        const int *el = qconn + e*NODES_PER_ELEM;
        bool touched = false;
        for (int i = 0; i < NODES_PER_ELEM; ++i) if (displaced[el[i]]) { touched = true; break; }
        if (!touched) continue;
        double q = packed_elem_quality(qcoord, el);
#ifdef THREED
        if (q > 0.0) q = portable::cbrt(q);   // match rule_repair_and_refine's normalization
#endif
        if (q < param.mesh.min_quality) flatten_broken[e] = 1;
    }
    return flatten_broken;
}


// ----------------------------------------------------------------------------
//  R6/R7 + derived required: the required arrays handed to MMG
// ----------------------------------------------------------------------------

// Renumbering of the collapse path, where collapse_outside_nodes and/or
// collapse_short_boundary_segments_2d (maps composed) rebuilt the mesh handed to MMG. The maps
// index the NEW mesh; collapsed_pts lists the OLD nodes marked for the collapse (merged away
// unless no target keeps their elements oriented).
struct CollapseRemap {
    const int_vec *new_to_old_node;   // [mnode] -> old node id
    const int_vec *new_to_old_elem;   // [melem] -> old elem id
    const int_vec *collapsed_pts;     // old node ids marked for the collapse
};

// One [freeze] report per remesh: grade totals and, per grade, which rule acted and why.
static void report_freeze_summary(const char *path, const FreezeCounts &c,
                                  const std::vector<char> &elem_grade, int extra_free,
                                  const char *extra_label, const char *note,
                                  int mnode, int n_req_node, int n_req_elem)
{
    const int melem = (int)elem_grade.size();
    int n_free = 0, n_split = 0;
    for (int e = 0; e < melem; ++e) {
        if (elem_grade[e] == ELEM_FREE) ++n_free;
        else if (elem_grade[e] == ELEM_SPLIT) ++n_split;
    }
    const int n_frozen = melem - n_free - n_split;
    // frozen = required (carried verbatim) + hinge (a movable node, so MMG may reshape it)
    std::cout << "      [freeze] conservative remesh (" << path << "): " << melem
              << " elements -> " << n_free << " free + " << n_split << " split + "
              << n_frozen << " frozen (" << n_req_elem << " required verbatim + "
              << n_frozen - n_req_elem << " hinge with movable nodes); "
              << n_req_node << "/" << mnode << " nodes pinned.\n";
    if (n_free) {
        std::cout << "      [freeze]   free :";
        const char *sep = " ";
        if (c.n_r1_free) { std::cout << sep << c.n_r1_free << " R1 repair (low-quality/tiny)"; sep = ", "; }
        if (c.n_r4_free) { std::cout << sep << c.n_r4_free << " R4 side strip"; sep = ", "; }
        if (c.n_r5_free) { std::cout << sep << c.n_r5_free << " R5 size recovery"; sep = ", "; }
        if (extra_free)  { std::cout << sep << extra_free << " " << extra_label; }
        std::cout << note << ".\n";
    }
    if (n_split)
        std::cout << "      [freeze]   split: " << n_split
                  << " R2 refinement (nodes pinned).\n";
    const int n_movable = mnode - n_req_node;
    if (n_movable) {
        std::cout << "      [freeze]   nodes: " << n_movable << "/" << mnode << " movable --";
        const char *sep = " ";
        if (c.n_mv[1]) { std::cout << sep << c.n_mv[1] << " R1 repair"; sep = ", "; }
        if (c.n_mv[3]) { std::cout << sep << c.n_mv[3] << " R3 boundary"; sep = ", "; }
        if (c.n_mv[4]) { std::cout << sep << c.n_mv[4] << " R4 side band"; sep = ", "; }
        if (c.n_mv[5]) { std::cout << sep << c.n_mv[5] << " R5 size recovery"; sep = ", "; }
        const int rest = n_movable - c.n_mv[1] - c.n_mv[3] - c.n_mv[4] - c.n_mv[5];
        if (rest != 0) std::cout << sep << rest << " " << extra_label;
        std::cout << note << ".\n";
    }
}

// MMG treats any nonzero marker as required. A hydraulic interface
// remains required on quality retries that free nearby quiet elements.
constexpr char sealed_front = 2;

// Conservative remeshing: mark the QUIET part of the mesh MMG-required, so MMG mostly remeshes the
// active region. Active = plastic strain still GROWING (R2, against plstrain_remesh), not
// accumulated: every re-adapted element is re-interpolated, so keying on the accumulated strain
// would smear the whole band at every remesh. A fossil band is carried verbatim (is_changed == 0).
// The collapse path (remap non-null) renumbers the mesh: steps (1)-(4) below. R6 is needed
// because flatten_* may squash elements after R1-R5 judged them. The collapse region carries the
// init-size metric, so MMG re-refines it.
bool mark_quiet_required(const Param &param, const Variables &var,
                         const array_t &old_coord, const conn_t &old_connectivity,
                         int mnode, int melem,
                         const int *mconn,   // mnode/melem mesh, 0-based row-major (conn_t is SoA)
                         const FieldSizeLimits &field_size, const std::vector<char> &flatten_broken,
                         const CollapseRemap *remap,
                         std::vector<char> &required_node, std::vector<char> &required_elem,
                         std::vector<char> &split_node)
{
    const int old_nnode = old_coord.size();
    const int old_nelem = old_connectivity.size();

    // (1) R1-R5 on the OLD mesh (var's fields match old ids exactly).
    FreezeMask m = compute_active_mask(param, var, old_coord, old_connectivity,
                                       old_nnode, old_nelem, field_size);

    int n_req_node = 0, n_req_elem = 0;
    if (!remap) {
        // Direct path: old and MMG ids match 1:1 (mnode == old_nnode, melem == old_nelem).
        if (mnode != old_nnode || melem != old_nelem)
            die(EXIT_INTERNAL_ASSERT, "mark_quiet_required: direct-path mesh is not the old mesh");
        // R6 frees the damaged elements and their nodes. Widening that region
        // on the direct path produced NaNs.
        int n_r6_free = 0;
        for (int e = 0; e < melem; ++e) {
            if (!flatten_broken[e]) continue;
            if (m.elem_grade[e] != ELEM_FREE) ++n_r6_free;
            m.elem_grade[e] = ELEM_FREE;
            ConstConnAccessor conn = old_connectivity[e];
            for (int i = 0; i < NODES_PER_ELEM; ++i) m.node_movable[conn[i]] = 1;
        }
        derive_required(m, mnode, melem, mconn,
                        required_node, required_elem, split_node, n_req_node, n_req_elem);
        if (param.mesh.meshing_verbosity >= 0)
            report_freeze_summary("direct path", m.counts, m.elem_grade, n_r6_free,
                                  "R6 flatten-broken", "", mnode, n_req_node, n_req_elem);
    }
    else {
        // (2) OLD masks -> NEW masks. t.node_rule stays unallocated and t.counts zero: R6/R7
        //     write node_movable directly, and the report reads m.counts.
        FreezeMask t;
        t.node_movable.assign(mnode, 0);
        t.elem_grade.assign(melem, ELEM_FROZEN);
        for (int n = 0; n < mnode; ++n) t.node_movable[n] = m.node_movable[(*remap->new_to_old_node)[n]];
        for (int e = 0; e < melem; ++e) t.elem_grade[e]   = m.elem_grade[(*remap->new_to_old_elem)[e]];

        // (3) R7 + R6: free the elements whose old element touched a collapsed node or was
        //     flatten-broken, their nodes and one ring: with those interior nodes pinned MMG
        //     cannot repair the flat band along the restored boundary.
        std::vector<char> is_pts(old_nnode, 0);
        for (std::size_t i = 0; i < remap->collapsed_pts->size(); ++i)
            is_pts[(*remap->collapsed_pts)[i]] = 1;
        std::vector<char> collapse_node(mnode, 0);
        int n_r67_free = 0;
        for (int e = 0; e < melem; ++e) {
            const int old_e = (*remap->new_to_old_elem)[e];
            ConstConnAccessor oc = old_connectivity[old_e];
            bool touched = flatten_broken[old_e] != 0;
            for (int i = 0; i < NODES_PER_ELEM && !touched; ++i)
                if (is_pts[oc[i]]) touched = true;
            if (!touched) continue;
            if (t.elem_grade[e] != ELEM_FREE) ++n_r67_free;
            t.elem_grade[e] = ELEM_FREE;
            for (int i = 0; i < NODES_PER_ELEM; ++i) { int nn = mconn[e*NODES_PER_ELEM + i]; t.node_movable[nn] = 1; collapse_node[nn] = 1; }
        }
        for (int e = 0; e < melem; ++e) {
            bool touch = false;
            for (int i = 0; i < NODES_PER_ELEM; ++i) if (collapse_node[mconn[e*NODES_PER_ELEM + i]]) { touch = true; break; }
            if (!touch) continue;
            if (t.elem_grade[e] != ELEM_FREE) ++n_r67_free;
            t.elem_grade[e] = ELEM_FREE;
            for (int i = 0; i < NODES_PER_ELEM; ++i) t.node_movable[mconn[e*NODES_PER_ELEM + i]] = 1;
        }
        // (4) derive required on the NEW connectivity
        derive_required(t, mnode, melem, mconn,
                        required_node, required_elem, split_node, n_req_node, n_req_elem);
        // R1-R5 attribution was counted on the pre-collapse mesh (m); the totals are the
        // translated mask actually handed to MMG.
        if (param.mesh.meshing_verbosity >= 0)
            report_freeze_summary("collapse path", m.counts, t.elem_grade, n_r67_free,
                                  "R6/R7 flatten-broken + collapse region",
                                  " (R1-R5 counted pre-collapse)",
                                  mnode, n_req_node, n_req_elem);
    }

    // At zero intrinsic permeability a wet/dry discontinuity moves with
    // the solid. Preserve its corner supports: projecting a single P1
    // filling fraction onto a straddling patch would mix isolated water.
    // Leave collapsed, flattened and undersized cells available for repair.
    if (!var.new_porosity_at_vertex || std::find(param.mat.hydraulic_perm.begin(),
            param.mat.hydraulic_perm.end(),0.) == param.mat.hydraulic_perm.end()) return m.needs_adaptation;
    const double floor = refine_floors(param.mesh).smallest_vol;
    for (int e = 0; e < melem; ++e) {
        const int old = remap ? (*remap->new_to_old_elem)[e] : e;
        if (flatten_broken[old] || (*var.volume)[old] < floor) continue;
        const auto conn = old_connectivity[old];
        bool wet = false, dry = false, intact = true;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int n = mconn[e*NODES_PER_ELEM+i];
            if (remap && (*remap->new_to_old_node)[n] != conn[i]) intact = false;
            if ((*var.new_porosity_at_vertex)[old*NODES_PER_ELEM+i] == 0) continue;
            if ((*var.water_saturation_in_new_pores)[conn[i]] > 0) wet = true;
            else dry = true;
        }
        if (!intact || !wet || !dry) continue;
        for (int j = 0; j < param.mat.nmat; ++j) {
            if (param.mat.hydraulic_perm[j] != 0) continue;
            const bool present = var.material_fractions ? (*var.material_fractions)[old][j] > 0
                                                        : (*var.elemmarkers)[old][j] > 0;
            if (!present) continue;
            required_elem[e] = sealed_front;
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                const int n = mconn[e*NODES_PER_ELEM+i];
                required_node[n] = sealed_front;
                split_node[n] = 0;
            }
            break;
        }
    }
    return m.needs_adaptation;
}


// ----------------------------------------------------------------------------
//  Post-output quality gate (retry with graded unfreeze)
// ----------------------------------------------------------------------------

// Centroid + longest-edge length of a packed-coords element (locality scale for the
// post-remesh unfreeze below).
void elem_centroid_scale(const double *coord, const int *elem, double *centroid, double &scale)
{
    for (int d = 0; d < NDIMS; ++d) centroid[d] = 0.0;
    scale = 0.0;
    for (int k = 0; k < NODES_PER_ELEM; ++k) {
        const double *a = coord + (std::size_t)elem[k]*NDIMS;
        for (int d = 0; d < NDIMS; ++d) centroid[d] += a[d];
        for (int j = 0; j < k; ++j) {
            const double *b = coord + (std::size_t)elem[j]*NDIMS;
            double d2 = 0.0;
            for (int d = 0; d < NDIMS; ++d) { double dd = a[d]-b[d]; d2 += dd*dd; }
            if (d2 > scale) scale = d2;
        }
    }
    for (int d = 0; d < NDIMS; ++d) centroid[d] /= NODES_PER_ELEM;
    scale = std::sqrt(scale);
}

double mmg_output_volume_floor(const Mesh &mesh)
{
    // Geometric mean of the remesh trigger and MMG's defensive size floor.
    return refine_floors(mesh).smallest_vol * std::sqrt(mesh.mmg_remesh_defensive_tiny_ratio);
}

// Compare and report the same area/volume and user-facing shape score.
std::pair<double, double> mmg_output_volume_quality(const MMGOutput &out, int e)
{
    const int *el = out.conn.data() + std::size_t(e)*NODES_PER_ELEM;
    const double m = signed_elem_measure(out.coord.data(), el);
    double q = packed_elem_quality(out.coord.data(), el, m);
#ifdef THREED
    if (q > 0.) q = portable::cbrt(q);
#endif
    return {m / (NDIMS == 3 ? 6. : 2.), q};
}

int_vec collect_bad_output(const Mesh &mesh, const MMGOutput &out)
{
    const double min_volume = mmg_output_volume_floor(mesh);
    int_vec bad;
    for (int e = 0; e < out.nelem; ++e) {
        const auto [vol, q] = mmg_output_volume_quality(out, e);
        if (!(q >= mesh.min_quality && vol >= min_volume)) bad.push_back(e);
    }
    return bad;
}

void warn_bad_output_without_frozen(int nbad)
{
    std::cout << "      [quality] WARNING: MMG output has " << nbad
              << " below-min_quality/tiny element(s) and nothing frozen in reach; keeping this "
                 "mesh (a tiny element where the free surface meets a wall can need a larger "
                 "mmg_hausd_factor).\n";
}

// Post-output gate: around each MMG output element that collect_bad_output flags (MMG repaired
// the trigger element, frozen neighbours blocked the fix, the badness moved next door), unfreeze
// the still-required input entities with GRADED freedom:
//   CORE  -- the bad element's input pre-image grown to frozen contact (capped) + `attempt` rings,
//            so a persistent failure gets more room each retry: req_elem AND req_node freed;
//   HINGE -- the next ring: req_elem freed, req_node kept (nodal fields carried verbatim).
// Returns the number freed, or zero if nothing frozen is in reach.
int unfreeze_near_bad_output(const Param &param, const MMGOutput &out,
                             const int_vec &bad,
                             int mnode, int melem, const double *mcoord, const int *mconn,
                             int attempt,
                             std::vector<char> &req_node, std::vector<char> &req_elem)
{
    const int nbad = static_cast<int>(bad.size());
    const auto required = [](char flag) { return flag != 0; };
    if (std::none_of(req_node.begin(), req_node.end(), required)
        && std::none_of(req_elem.begin(), req_elem.end(), required)) {
        warn_bad_output_without_frozen(nbad);
        return 0;
    }

    std::vector<double> bad_c(std::size_t(nbad)*NDIMS), bad_r(nbad);
    for (int j = 0; j < nbad; ++j) {
        const int *el = out.conn.data() + std::size_t(bad[j])*NODES_PER_ELEM;
        elem_centroid_scale(out.coord.data(), el, &bad_c[std::size_t(j)*NDIMS], bad_r[j]);
    }

    // Node -> element support of the MMG INPUT mesh, built locally: on the collapse path the mesh
    // is renumbered and var.support does not match mconn. Centroids/radii are cached alongside.
    std::vector<std::vector<int>> node_elems(mnode);
    std::vector<double> ic((std::size_t)melem * NDIMS);   // input-element centroids
    std::vector<double> ir(melem);                        // input-element radii (longest edge)
    for (int e = 0; e < melem; ++e) {
        const int *el = mconn + (std::size_t)e*NODES_PER_ELEM;
        elem_centroid_scale(mcoord, el, &ic[(std::size_t)e*NDIMS], ir[e]);
        for (int k = 0; k < NODES_PER_ELEM; ++k) node_elems[el[k]].push_back(e);
    }

    // Seed: input elements overlapping a bad output element (centroids within the summed radii),
    // plus each bad element's single nearest input element so the seed is never empty.
    std::vector<char> region(melem, 0);
    std::vector<int> frontier;
    std::vector<int> nearest(nbad, -1);
    std::vector<double> nearest_d2(nbad, std::numeric_limits<double>::max());
    for (int e = 0; e < melem; ++e) {
        const double *c = &ic[(std::size_t)e*NDIMS];
        for (int j = 0; j < nbad; ++j) {
            double d2 = 0.0;
            for (int d = 0; d < NDIMS; ++d) { double dd = c[d] - bad_c[(std::size_t)j*NDIMS + d]; d2 += dd*dd; }
            if (d2 < (bad_r[j] + ir[e]) * (bad_r[j] + ir[e]) && !region[e]) { region[e] = 1; frontier.push_back(e); }
            if (d2 < nearest_d2[j]) { nearest_d2[j] = d2; nearest[j] = e; }
        }
    }
    for (int j = 0; j < nbad; ++j)
        if (nearest[j] >= 0 && !region[nearest[j]]) { region[nearest[j]] = 1; frontier.push_back(nearest[j]); }

    // Does the current region touch any frozen (still-required) entity?
    auto region_has_frozen = [&]() {
        for (int e = 0; e < melem; ++e) {
            if (!region[e]) continue;
            if (req_elem[e]) return true;
            const int *el = mconn + (std::size_t)e*NODES_PER_ELEM;
            for (int k = 0; k < NODES_PER_ELEM; ++k) if (req_node[el[k]]) return true;
        }
        return false;
    };

    // Grow one node-support ring: every element sharing a node with the current frontier.
    auto grow_ring = [&](std::vector<int> &fr) {
        std::vector<int> next;
        for (int e : fr) {
            const int *el = mconn + (std::size_t)e*NODES_PER_ELEM;
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                for (int nb : node_elems[el[k]])
                    if (!region[nb]) { region[nb] = 1; next.push_back(nb); }
        }
        fr.swap(next);
    };

    // CORE growth. Phase A: grow to the first frozen entity (capped), so a blocking frozen band a
    // few elements away is reached. Phase B: `attempt` extra rings per retry.
    const int max_contact_rings = 3;   // matches brc-interpolation's BFS layer cap
    int rings = 0;
    while (!frontier.empty() && rings < max_contact_rings && !region_has_frozen()) {
        grow_ring(frontier);
        ++rings;
    }
    for (int r = 0; r < attempt && !frontier.empty(); ++r) {
        grow_ring(frontier);
        ++rings;
    }

    // Free the CORE: both entity kinds -- full repair freedom.
    int nfreed_core = 0;
    for (int e = 0; e < melem; ++e) {
        if (!region[e]) continue;
        const int *el = mconn + (std::size_t)e*NODES_PER_ELEM;
        if (req_elem[e] && req_elem[e] != sealed_front) { req_elem[e] = 0; ++nfreed_core; }
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            if (req_node[el[k]] && req_node[el[k]] != sealed_front) { req_node[el[k]] = 0; ++nfreed_core; }
    }

    // The hinge ring: a required element that touches the core loses its required status
    // (mmg_adapt's contract); req_node stays.
    int nfreed_hinge = 0;
    for (int e = 0; e < melem; ++e) {
        if (!req_elem[e]) continue;
        const int *el = mconn + (std::size_t)e*NODES_PER_ELEM;
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            if (!req_node[el[k]]) { req_elem[e] = 0; ++nfreed_hinge; break; }
    }
    const int nfreed = nfreed_core + nfreed_hinge;
    if (!nfreed) warn_bad_output_without_frozen(nbad);
    else {
        const double min_volume = mmg_output_volume_floor(param.mesh);
        // each bad element: low quality and/or tiny volume, and where, so a spot that
        // fails at every remesh is recognisable
        std::cout << "    MMG attempt " << attempt + 2 << "/4: " << nbad << " bad output element(s):";
        for (int j = 0; j < nbad; ++j) {
            const auto [vol, q] = mmg_output_volume_quality(out, bad[j]);
            const double ratio = vol / min_volume;
            const bool lowq = q < param.mesh.min_quality, tiny = ratio < 1.0;
            std::cout << (j ? ", " : " ");
            if (lowq) std::cout << "q " << q;
            if (lowq && tiny) std::cout << " and ";
            if (tiny) std::cout << "tiny " << ratio << "x";
            std::cout << " at (";
            for (int d = 0; d < NDIMS; ++d)
                std::cout << (d ? ", " : "") << bad_c[(std::size_t)j*NDIMS + d];
            std::cout << ")";
        }
        std::cout << "; unfroze " << nfreed_core << " core entities within " << rings
                  << " ring(s) + " << nfreed_hinge << " hinge element(s)\n";
    }
    return nfreed;
}

} // anonymous namespace

// MMG metric floor: one mmg_remesh_defensive_tiny_ratio step (in measure) above MMG's hmin, two
// above the tiny-element trigger; at most MMG's hmax (largest_size).
double mmg_metric_floor(const Mesh &m)
{
    const double r = m.mmg_remesh_defensive_tiny_ratio;
    return std::min(refine_floors(m).hmin * portable::pow(r, 2.0 / NDIMS),
                    portable::pow(m.largest_size, 1.0 / NDIMS) * m.resolution);
}

// esize[e] = the edge of an equilateral element of e's volume; target[n] = min over n's elements
// of init_size[n] * (1/(1 + coeff*plstrain[e]))^(1/NDIMS).
void plastic_size_targets(double coeff, const conn_t &connectivity, const double_vec &volume,
                          const double_vec &plstrain, const double_vec &init_size,
                          int nnode, int nelem, double_vec &esize, double_vec &target)
{
    target.assign(nnode, std::numeric_limits<double>::max());
    esize.resize(nelem);
    for (int e = 0; e < nelem; ++e) {
        ConstConnAccessor conn = connectivity[e];
#ifdef THREED
        esize[e] = portable::cbrt(volume[e] / sizefactor);
        const double red = portable::cbrt(1.0 / (1.0 + coeff * plstrain[e]));
#else
        esize[e] = std::sqrt(volume[e] / sizefactor);
        const double red = std::sqrt(1.0 / (1.0 + coeff * plstrain[e]));
#endif
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int n = conn[i];
            const double t = init_size[n] * red;
            if (t < target[n]) target[n] = t;
        }
    }
}

// Only tetrahedra store the cube of the user's quality score.
double to_internal_quality(double q)
{
    return NDIMS == 3 ? q*q*q : q;
}

double to_user_quality(double q)
{
    return NDIMS == 3 ? portable::cbrt(q) : q;
}


struct RepairLimits {
    double min_signed_measure, min_quality, target_quality;
};

RepairLimits repair_limits(const Mesh &mesh, double min_volume)
{
    const double measure = (NDIMS == 3 ? 6. : 2.) * min_volume;
    const double quality = to_internal_quality(mesh.min_quality);
    const double upper = to_internal_quality(std::min(1.,mesh.min_quality*mesh.mmg_remesh_defensive_quality_ratio));
    return {measure,quality,std::sqrt(quality*upper)};
}

RepairLimits repair_limits(const Mesh &mesh)
{
    return repair_limits(mesh, refine_floors(mesh).smallest_vol);
}

#ifdef THREED
// Twice the area vector of the face opposite corner i. Multiplying by
// the alternating orientation gives the gradient of six times the volume.
void opposite_face_normal(const double *x, const int *c, int i, double *normal)
{
    const double *a = x + NDIMS*c[(i+1)%NODES_PER_ELEM];
    const double *b = x + NDIMS*c[(i+2)%NODES_PER_ELEM];
    const double *d = x + NDIMS*c[(i+3)%NODES_PER_ELEM];
    for (int k=0; k<NDIMS; ++k) {
        const int j = (k+1)%NDIMS, l = (k+2)%NDIMS;
        normal[k] = (b[j]-a[j])*(d[l]-a[l]) - (b[l]-a[l])*(d[j]-a[j]);
    }
}

// For a fixed base with inradius r and perimeter P, the least surface
// area at height h is P*(r + hypot(r,h))/2, attained above the incentre.
// V^2 / area^3 there is largest at h = sqrt(8)*r.
void quality_apex(const double *x, const int *c, int i, double *trial)
{
    const double *a = x + NDIMS*c[(i+1)%NODES_PER_ELEM];
    const double *b = x + NDIMS*c[(i+2)%NODES_PER_ELEM];
    const double *d = x + NDIMS*c[(i+3)%NODES_PER_ELEM];
    const auto length = [](const double *u, const double *v) {
        double s = 0.;
        for (int k=0; k<NDIMS; ++k) s += (u[k]-v[k])*(u[k]-v[k]);
        return std::sqrt(s);
    };
    const double wa = length(b,d), wb = length(d,a), wd = length(a,b);
    const double side = (i%2 ? 1. : -1.)*std::sqrt(8.);
    double normal[NDIMS];
    opposite_face_normal(x,c,i,normal);
    for (int k=0; k<NDIMS; ++k)
        trial[k] = (wa*a[k]+wb*b[k]+wd*d[k]+side*normal[k])/(wa+wb+wd);
}

// For Q proportional to V^(2/3)/S, the gradient of log(V) at a vertex
// is the gradient of its shape function. Its projection onto a face
// is the gradient of log(face area), zero on the opposite face.
bool shape_direction(const double *x, const int *c, int i, double *g)
{
    double normal[NODES_PER_ELEM][NDIMS], area[NODES_PER_ELEM], sum = 0.;
    for (int f=0; f<NODES_PER_ELEM; ++f) {
        opposite_face_normal(x,c,f,normal[f]);
        const double norm = std::inner_product(normal[f],normal[f]+NDIMS,normal[f],0.);
        if (!(norm > 0.)) return false;
        sum += area[f] = std::sqrt(norm);
    }
    for (int k=0; k<NDIMS; ++k) g[k] = -normal[i][k]/3.;
    for (int f=0; f<NODES_PER_ELEM; ++f) {
        double dot = 0.;
        for (int k=0; k<NDIMS; ++k) dot += normal[i][k]*normal[f][k];
        for (int k=0; k<NDIMS; ++k) g[k] += normal[f][k]*(dot/(area[f]*sum));
    }
    return true;
}

#endif
void measure_gradient(const double *x, const int *c, int i, double *gradient)
{
#ifdef THREED
    opposite_face_normal(x,c,i,gradient);
    if (i%2 == 0)
        for (int d=0; d<NDIMS; ++d) gradient[d] = -gradient[d];
#else
    const double *a = x+NDIMS*c[(i+1)%3];
    const double *b = x+NDIMS*c[(i+2)%3];
    gradient[0] = a[1]-b[1];
    gradient[1] = b[0]-a[0];
#endif
}

// A vertex on a material interface cannot be moved on the strength
// of a geometric improvement alone. Include minority marker phases.
bool single_material_star(const Variables &var, int n, int material = -1)
{
    const int *patch = var.support.patch(n);
    for (int j=0; j<var.support.size(n); ++j) {
        const int e = patch[j];
        const auto &counts = (*var.elemmarkers)[e];
        bool found = false;
        for (int t=0; t<int(counts.size()); ++t) {
            if (!counts[t] && !(var.material_fractions && (*var.material_fractions)[e][t] > 0.)) continue;
            if (material >= 0 && t != material) return false;
            material = t;
            found = true;
        }
        if (!found) return false;
    }
    return true;
}

bool log_quality_gradient(const double *x, const int *c, int i, double *gradient)
{
#ifdef THREED
    if (!shape_direction(x,c,i,gradient)) return false;
    const double sign = i%2 ? 1. : -1.;
    const double scale = sign/signed_elem_measure(x,c);
    for (int k=0; k<NDIMS; ++k) gradient[k] *= scale;
#else
    // Triangle quality is proportional to signed area / sum(edge length squared).
    const double measure = signed_elem_measure(x,c);
    const double sum = 2.*std::sqrt(3.)*measure/packed_elem_quality(x,c);
    measure_gradient(x,c,i,gradient);
    for (int d=0; d<NDIMS; ++d) {
        const double laplace = 2*x[NDIMS*c[i]+d]-x[NDIMS*c[(i+1)%3]+d]-x[NDIMS*c[(i+2)%3]+d];
        gradient[d] = gradient[d]/measure-2.*laplace/sum;
    }
#endif
    return true;
}

// MMG renumbers vertices. Link each output corner to the other corners
// at its vertex, so the next sweep only visits cells touched by a move.
struct OutputStars {
    std::vector<std::size_t> first, next;
    std::vector<char> boundary;
};

OutputStars build_vertex_stars(const MMGOutput &out)
{
    OutputStars stars;
    stars.boundary.assign(out.nnode,0);
    for (std::size_t i=0; i<std::size_t(out.nseg)*NODES_PER_FACET; ++i)
        stars.boundary[out.seg[i]] = 1;
    stars.first.assign(out.nnode,out.conn.size());
    stars.next.resize(out.conn.size());
    for (std::size_t k=0; k<out.conn.size(); ++k) {
        auto &head = stars.first[out.conn[k]];
        stars.next[k] = head;
        head = k;
    }
    return stars;
}

// A simplex measure is affine in one vertex. Retain at least half of
// each incident altitude per step, including cells outside the patch.
double limit_vertex_step(const MMGOutput &out, const OutputStars &stars, const double_vec &x,
                         int n, const double *direction, double step)
{
    for (auto k=stars.first[n]; k<stars.next.size(); k=stars.next[k]) {
        const int corner = k%NODES_PER_ELEM;
        const int *c = out.conn.data()+k-corner;
        double gradient[NDIMS];
        measure_gradient(x.data(),c,corner,gradient);
        const double slope = std::inner_product(gradient,gradient+NDIMS,direction,0.);
        if (slope < 0.) step = std::min(step,-.5*signed_elem_measure(x.data(),c)/slope);
    }
    return step;
}

enum class CellConstraint { measure, quality, altitude };

// h_i = V / |grad_i V| for either signed simplex measure. The derivative
// with respect to corner j is the normal projection of grad_j V / |grad_i V|.
double shortest_altitude(const double *x, const int *c, int &apex)
{
    double largest = 0.;
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        double normal[NDIMS];
        measure_gradient(x,c,i,normal);
        const double norm2 = std::inner_product(normal,normal+NDIMS,normal,0.);
        if (norm2 > largest) { largest = norm2; apex = i; }
    }
    return signed_elem_measure(x,c)/std::sqrt(largest);
}

// Minimum-norm projection of a linearized inequality. Start at free
// corners and admit quiet interior neighbours only where needed.
// A fixed boundary preserves total signed area or volume exactly.
bool project_cell(const MMGOutput &out, const OutputStars &stars, double_vec &x,
                  const int *c, CellConstraint constraint, double deficit,
                  int_vec &moved, int apex = -1)
{
    double g[NODES_PER_ELEM][NDIMS] = {}, norm2 = 0.;
    double normal[NDIMS], face = 0.;
    if (constraint == CellConstraint::altitude) {
        measure_gradient(x.data(),c,apex,normal);
        face = std::sqrt(std::inner_product(normal,normal+NDIMS,normal,0.));
        if (!(face > 0.)) return false;
        for (double &v : normal) v /= face;
    }
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        if (stars.boundary[c[i]]) continue;
        if (constraint == CellConstraint::quality) {
            if (!log_quality_gradient(x.data(),c,i,g[i])) return false;
        } else {
            measure_gradient(x.data(),c,i,g[i]);
            if (constraint == CellConstraint::altitude) {
                const double slope = std::inner_product(g[i],g[i]+NDIMS,normal,0.)/face;
                for (int d=0; d<NDIMS; ++d) g[i][d] = slope*normal[d];
            }
        }
        for (double v : g[i]) norm2 += v*v;
    }
    if (!(norm2 > 0.)) return false;
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        if (std::all_of(g[i],g[i]+NDIMS,[](double v) { return v == 0.; })) continue;
        const int n = c[i];
        const double step = limit_vertex_step(out,stars,x,n,g[i],deficit/norm2);
        for (int d=0; d<NDIMS; ++d) x[std::size_t(n)*NDIMS+d] += step*g[i][d];
        moved.push_back(n);
    }
    return true;
}

void collect_moved_stars(const OutputStars &stars, const int_vec &moved,
                         std::vector<char> &pending, int_vec &active)
{
    active.clear();
    for (int n : moved)
        for (auto k=stars.first[n]; k<stars.next.size(); k=stars.next[k]) {
            const int e = k/NODES_PER_ELEM;
            if (pending[e]) continue;
            pending[e] = 1;
            active.push_back(e);
        }
    for (int e : active) pending[e] = 0;
}

// With a single free apex, quality is maximal over the base incentre.
// If the size floor requires more height, the optimum is on that floor.
double fixed_face_quality_bound(const double *x, const int *c, int apex, double min_measure)
{
    double trial[NODES_PER_ELEM*NDIMS];
    int nodes[NODES_PER_ELEM];
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        nodes[i] = i;
        std::copy_n(x+std::size_t(c[i])*NDIMS,NDIMS,trial+i*NDIMS);
    }
    double normal[NDIMS];
    measure_gradient(trial,nodes,apex,normal);
    const double norm2 = std::inner_product(normal,normal+NDIMS,normal,0.);
    if (!(norm2 > 0.)) return 0.;
    double *point = trial+apex*NDIMS;
#ifdef THREED
    quality_apex(trial,nodes,apex,point);
#else
    const double *a = trial+((apex+1)%3)*NDIMS, *b = trial+((apex+2)%3)*NDIMS;
    for (int d=0; d<NDIMS; ++d) point[d] = .5*(a[d]+b[d]+std::sqrt(3.)*normal[d]);
#endif
    const double shift = std::max(0.,min_measure-signed_elem_measure(trial,nodes))/norm2;
    for (int d=0; d<NDIMS; ++d) point[d] += shift*normal[d];
    return packed_elem_quality(trial,nodes);
}

enum class ProjectionResult { success, fixed_boundary, stalled };

ProjectionResult project_cell_constraints(const MMGOutput &out, const OutputStars &stars, double_vec &x,
                                          const int *nodes, const RepairLimits &limits, double target_measure,
                                          bool preventive, bool expand, int_vec &moved)
{
    const double measure = signed_elem_measure(x.data(),nodes);
    if (!(measure > 0.)) return ProjectionResult::stalled;
    double quality = packed_elem_quality(x.data(),nodes,measure);
    if (!std::isfinite(quality)) return ProjectionResult::stalled;
    const bool too_small = measure < limits.min_signed_measure;
    const bool required = too_small || quality < limits.min_quality;
    const double goal = preventive ? limits.target_quality : limits.min_quality;
    if (!required && (expand || !preventive || quality >= goal)) return ProjectionResult::success;

    int interior = 0, apex = -1;
    for (int i=0; i<NODES_PER_ELEM; ++i)
        if (!stars.boundary[nodes[i]]) { ++interior; apex = i; }
    if (!interior) return required ? ProjectionResult::fixed_boundary : ProjectionResult::success;
    if (interior == 1 && required &&
        fixed_face_quality_bound(x.data(),nodes,apex,limits.min_signed_measure) < limits.min_quality)
        return ProjectionResult::fixed_boundary;

    if (too_small) {
        if (!project_cell(out,stars,x,nodes,CellConstraint::measure,target_measure-measure,moved))
            return ProjectionResult::stalled;
        quality = packed_elem_quality(x.data(),nodes);
    }
    if (!(quality > 0.)) return ProjectionResult::stalled;
    if (quality < goal && !project_cell(out,stars,x,nodes,CellConstraint::quality,
                                       to_user_quality(goal/quality)-1.,moved))
        return ProjectionResult::stalled;
    return ProjectionResult::success;
}

ProjectionResult project_patch_constraints(const MMGOutput &out, const OutputStars &stars, double_vec &x,
                                           const int_vec &weak, const RepairLimits &limits,
                                           double target_measure, bool preventive)
{
    int_vec active = weak, moved;
    std::vector<char> pending(out.nelem,0);
    for (int pass=0; pass<std::numeric_limits<double>::digits; ++pass) {
        moved.clear();
        for (int e : active) {
            const int *nodes = out.conn.data()+std::size_t(e)*NODES_PER_ELEM;
            const auto result = project_cell_constraints(out,stars,x,nodes,limits,target_measure,
                                                         preventive,pass > 0,moved);
            if (result != ProjectionResult::success) return result;
        }
        if (moved.empty()) return ProjectionResult::success;
        collect_moved_stars(stars,moved,pending,active);
    }
    return ProjectionResult::stalled;
}

// A physical shape correction must not undo directional sizing.
bool directional_metric(const MMGInput &in, int n)
{
    const auto *m = in.metric_aniso + std::size_t(n)*NDIMS*(NDIMS+1)/2;
    int k = 0;
    for (int i=0; i<NDIMS; ++i)
        for (int j=i; j<NDIMS; ++j)
            if (m[k++] != (i == j ? m[0] : 0.)) return true;
    return false;
}

void fix_reference_interfaces(OutputStars &stars, const int *reference)
{
    for (int n=0; n<int(stars.boundary.size()); ++n) {
        const auto head = stars.first[n];
        for (auto k=head; k<stars.next.size(); k=stars.next[k])
            if (reference[k/NODES_PER_ELEM] != reference[head/NODES_PER_ELEM]) {
                stars.boundary[n] = 1;
                break;
            }
    }
}

void protect_input_vertices(const MMGInput &in, const Variables &var, OutputStars &stars)
{
    for (int n=0; n<in.nnode; ++n)
        if ((in.required_node && in.required_node[n]) || (in.corner_node && in.corner_node[n]) ||
            !single_material_star(var,n)) stars.boundary[n] = 1;
    for (int k=0; k<2*in.n_req_edges; ++k) stars.boundary[in.req_edges[k]] = 1;
    if (in.elem_ref) fix_reference_interfaces(stars,in.elem_ref);
    if (!in.metric_aniso) return;
    for (int n=0; n<in.nnode; ++n) {
        if (!directional_metric(in,n)) continue;
        for (auto k=stars.first[n]; k<stars.next.size(); k=stars.next[k]) {
            const int *cell = in.conn + k/NODES_PER_ELEM*NODES_PER_ELEM;
            for (int i=0; i<NODES_PER_ELEM; ++i) stars.boundary[cell[i]] = 1;
        }
    }
}

// Revisit the affected stars only. A rejected proposal never touches the input.
bool repair_mesh_patches(const Mesh &mesh, const RepairLimits &limits, MMGOutput &out,
                         const int_vec &weak, const OutputStars &stars)
{
    auto x = out.coord;
    const double target = limits.min_signed_measure*std::sqrt(mesh.mmg_remesh_defensive_tiny_ratio);
    auto result = project_patch_constraints(out,stars,x,weak,limits,target,true);
    if (result != ProjectionResult::success) {
        x = out.coord;
        result = project_patch_constraints(out,stars,x,weak,limits,target,false);
    }
    if (result != ProjectionResult::success) return false;
    out.coord.swap(x);
    return true;
}

int_vec cells_below_mesh_limits(const RepairLimits &limits, const double *x, const int *conn, int count)
{
    int_vec weak;
    for (int e=0; e<count; ++e) {
        const int *c = conn+std::size_t(e)*NODES_PER_ELEM;
        const double measure = signed_elem_measure(x,c);
        if (!(measure >= limits.min_signed_measure &&
              packed_elem_quality(x,c,measure) >= limits.min_quality)) weak.push_back(e);
    }
    return weak;
}

bool try_local_mesh_repair(const Param &param, const Variables &var, const MMGInput &in, MMGOutput &out)
{
    if (in.nnode != var.nnode || in.nelem != var.nelem) return false;
    const auto limits = repair_limits(param.mesh);
    const auto weak = cells_below_mesh_limits(limits,in.coord,in.conn,in.nelem);
    if (weak.empty()) return false;
    MMGOutput trial;
    trial.nnode = in.nnode;
    trial.nelem = in.nelem;
    trial.nseg = in.nseg;
    trial.coord.assign(in.coord,in.coord+std::size_t(in.nnode)*NDIMS);
    trial.conn.assign(in.conn,in.conn+std::size_t(in.nelem)*NODES_PER_ELEM);
    trial.seg.assign(in.seg,in.seg+std::size_t(in.nseg)*NODES_PER_FACET);
    auto stars = build_vertex_stars(trial);
    protect_input_vertices(in,var,stars);
    if (!repair_mesh_patches(param.mesh,limits,trial,weak,stars)) return false;
    if (in.elem_ref) trial.elem_ref.assign(in.elem_ref,in.elem_ref+in.nelem);
    trial.segflag.assign(in.segflag,in.segflag+in.nseg);
    out = std::move(trial);
    if (param.mesh.meshing_verbosity >= 0)
        std::cout << "    Local mesh repair: " << weak.size() << " initial cells, same connectivity.\n";
    return true;
}

// MMG renumbers vertices. Transfer physical constraints by position,
// without carrying the temporary MMG freeze of quiet elements into DES.
void protect_adapted_stars(const MMGInput &in, const MMGOutput &out, const Variables &var,
                           const int_vec *old_nodes, const Param &param, OutputStars &stars)
{
    const bool mixtures = param.mat.nmat > 1;
    const auto &mesh = param.mesh;
    const double tolerance = 32*std::numeric_limits<double>::epsilon()*
                             std::max({mesh.xlength,mesh.ylength,mesh.zlength});
    std::vector<char> fixed(in.nnode);
    for (int n=0; n<in.nnode; ++n) {
        // Interface subdivision can append nodes after a collapse.
        const int old = old_nodes ? (n < int(old_nodes->size()) ? (*old_nodes)[n] : -1) : n;
        fixed[n] = in.required_node[n] == sealed_front || (in.corner_node && in.corner_node[n]) ||
                   (mixtures && (old < 0 || old >= var.nnode || !single_material_star(var,old)));
    }
    for (int k=0; k<2*in.n_req_edges; ++k) fixed[in.req_edges[k]] = 1;
    if (!in.metric_aniso && std::find(fixed.begin(),fixed.end(),1) == fixed.end()) return;

    CentroidCloud points(out.coord.data(),out.nnode);
    CentroidKDTree tree(NDIMS,points);
    struct FixVertices {
        std::vector<char> &fixed;
        std::size_t count = 0;
        bool addPoint(double, std::size_t n) {
            fixed[n] = 1;
            ++count;
            return true;
        }
        std::size_t size() const { return count; }
    };
    for (int e=0; e<in.nelem; ++e) {
        const auto *cell = in.conn + std::size_t(e)*NODES_PER_ELEM;
        bool directional = false;
        if (in.metric_aniso)
            for (int i=0; i<NODES_PER_ELEM; ++i)
                directional |= directional_metric(in,cell[i]);

        // Enclose the constrained face (the entire cell for mixtures
        // or directional sizing), including new vertices on that face.
        CentroidKDTree::BoundingBox box;
        bool found = false;
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            if (!directional && !fixed[cell[i]]) continue;
            const auto *x = in.coord + std::size_t(cell[i])*NDIMS;
            for (int d=0; d<NDIMS; ++d) {
                box[d].low = found ? std::min(box[d].low,x[d]) : x[d];
                box[d].high = found ? std::max(box[d].high,x[d]) : x[d];
            }
            found = true;
        }
        if (!found) continue;
        // MMG scales the whole mesh and then restores physical coordinates.
        for (auto &axis : box) {
            axis.low -= tolerance;
            axis.high += tolerance;
        }
        FixVertices result{stars.boundary};
        tree.findWithinBox(result,box);
    }
}

bool recover_patch_altitudes(const Mesh &mesh, MMGOutput &out, const int_vec &weak, double target,
                             OutputStars &stars)
{
    const auto limits = repair_limits(mesh, mmg_output_volume_floor(mesh));
    const auto cell = [&](int e) { return out.conn.data()+std::size_t(e)*NODES_PER_ELEM; };
    std::vector<char> selected(out.nnode);
    int_vec free;
    for (int e : weak)
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            const int n = cell(e)[i];
            if (stars.boundary[n] || selected[n]) continue;
            free.push_back(n);
            selected[n] = 1;
        }
    if (free.empty()) return false;
    for (int n=0; n<out.nnode; ++n) stars.boundary[n] = !selected[n];
    const double max_move = .5*refine_floors(mesh).hmin;
    const double hmax = std::pow(mesh.largest_size,1./NDIMS)*mesh.resolution;
    int_vec patch, moved;
    std::vector<char> pending(out.nelem,0);
    collect_moved_stars(stars,free,pending,patch);
    auto x = out.coord;
    double min_quality = limits.target_quality;
    for (int e : patch)
        min_quality = std::min(min_quality,packed_elem_quality(x.data(),cell(e)));
    const double tolerance = std::sqrt(std::numeric_limits<double>::epsilon());
    for (int pass=0; pass<std::numeric_limits<double>::digits; ++pass) {
        moved.clear();
        for (int e : patch) {
            const int *c = cell(e);
            int apex = -1;
            const double h = shortest_altitude(x.data(),c,apex);
            if (!(h > 0.)) return false;
            if (h < target*(1.-tolerance) &&
                !project_cell(out,stars,x,c,CellConstraint::altitude,target-h,moved,apex)) return false;
            const double floor = std::min(limits.min_signed_measure,signed_elem_measure(out.coord.data(),c));
            const double measure = signed_elem_measure(x.data(),c);
            if (measure < floor &&
                !project_cell(out,stars,x,c,CellConstraint::measure,floor*(1.+tolerance)-measure,moved))
                return false;
            const double quality = packed_elem_quality(x.data(),c);
            if (!(quality > 0.)) return false;
            if (quality < min_quality &&
                !project_cell(out,stars,x,c,CellConstraint::quality,
                              to_user_quality(min_quality/quality)-1.+tolerance,moved)) return false;
        }
        if (!moved.empty()) continue;
        for (int n : free) {
            const auto offset = std::size_t(n)*NDIMS;
            if (dist2(x.data()+offset,out.coord.data()+offset) > max_move*max_move) return false;
        }
        for (int e : patch) {
            double centre[NDIMS], before, after;
            elem_centroid_scale(x.data(),cell(e),centre,after);
            if (after <= hmax) continue;
            elem_centroid_scale(out.coord.data(),cell(e),centre,before);
            if (after > before) return false;
        }
        out.coord.swap(x);
        return true;
    }
    return false;
}

template<class GetStars>
void recover_remesh_altitudes(const Mesh &mesh, const MMGInput &in, MMGOutput &out, GetStars get_stars)
{
    double target = std::numeric_limits<double>::max();
    int apex;
    for (int e=0; e<in.nelem; ++e)
        target = std::min(target,shortest_altitude(in.coord,in.conn+std::size_t(e)*NODES_PER_ELEM,apex));
    if (!(target > 0.)) return;
    int_vec weak;
    for (int e=0; e<out.nelem; ++e) {
        const auto *c = out.conn.data()+std::size_t(e)*NODES_PER_ELEM;
        if (shortest_altitude(out.coord.data(),c,apex) < target) weak.push_back(e);
    }
    if (weak.empty()) return;
    const bool recovered = recover_patch_altitudes(mesh,out,weak,target,get_stars());
    if (mesh.meshing_verbosity >= 0)
        std::cout << "    MMG minimum altitude: target " << target << " m, "
                  << (recovered ? "recovered" : "unchanged") << ".\n";
}

// Build adjacency only when a repair has work, once per MMG output.
int_vec repair_adapted_mesh(const Param &param, const MMGInput &in, MMGOutput &out,
                            const Variables &var, const int_vec *old_nodes, bool last_attempt)
{
    const auto &mesh = param.mesh;
    OutputStars stars;
    auto get_stars = [&]() -> OutputStars& {
        if (stars.first.empty()) {
            stars = build_vertex_stars(out);
            if (!out.elem_ref.empty()) fix_reference_interfaces(stars,out.elem_ref.data());
            if (in.metric_aniso || param.mat.nmat > 1 || in.n_req_edges || in.corner_node ||
                std::find(in.required_node,in.required_node+in.nnode,sealed_front) != in.required_node+in.nnode)
                protect_adapted_stars(in,out,var,old_nodes,param,stars);
        }
        return stars;
    };
    auto bad = collect_bad_output(mesh,out);
    if (!bad.empty()) {
        const auto limits = repair_limits(mesh,mmg_output_volume_floor(mesh));
        if (repair_mesh_patches(mesh,limits,out,bad,get_stars())) {
            if (mesh.meshing_verbosity >= 0)
                std::cout << "    Local mesh repair after MMG: " << bad.size() << " initial cells.\n";
            bad.clear();
        }
    }
    if (mesh.mmg_recover_altitude && (bad.empty() || last_attempt))
        recover_remesh_altitudes(mesh,in,out,get_stars);
    return bad;
}

// mmg_adapt under the post-output gate: while the output has an element that would re-trigger
// remeshing, unfreeze around it (unfreeze_near_bad_output) and re-run MMG on the same input; the
// last mesh is kept (req_node / req_elem contract: remeshing.hpp).
void mmg_adapt_quality_gated(const Param &param, const MMGInput &in, MMGOutput &out,
                             std::vector<char> &req_node, std::vector<char> &req_elem,
                             const Variables *donor, const int_vec *old_nodes)
{
    if (in.required_node != req_node.data() || in.required_elem != req_elem.data())
        die(EXIT_INTERNAL_ASSERT, "mmg_adapt_quality_gated: in must point into req_*");
    const bool repair = param.mesh.repair_after_mmg && donor && !in.tolerate_low_failure;
    constexpr int last_attempt = 3;
    for (int attempt = 0; ; ++attempt) {
        mmg_adapt(param.mesh, in, out);
        const auto bad = repair ? repair_adapted_mesh(param,in,out,*donor,old_nodes,attempt == last_attempt)
                                : collect_bad_output(param.mesh, out);
        if (bad.empty()) break;
        if (attempt >= last_attempt) {   // 4 MMG passes: heuristic cap, untuned
            // Retries exhausted: keep the last mesh, but say so when it is still bad --
            // a silent bad element re-triggers remeshing a few steps later.
            std::cout << "      [quality] WARNING: retries exhausted; keeping a mesh with "
                      << bad.size() << " below-min_quality/tiny element(s) "
                         "(will re-trigger remeshing shortly; a tiny one where the free "
                         "surface meets a wall can need a larger mmg_hausd_factor).\n";
            break;
        }
        if (unfreeze_near_bad_output(param, out, bad, in.nnode, in.nelem,
                                     in.coord, in.conn, attempt, req_node, req_elem) == 0) break;
    }
}

// ======================= end FREEZE / REQUIRED POLICY =======================

namespace {

// Orientation + scale reference for a flat/inverted-element test: the measure of the first element
// `pristine` accepts that is wound like the majority. Not simply the first: flatten_* can turn an
// untouched element inside out, which would invert the whole test.
template <typename Pristine, typename Measure>
static double majority_reference(int nelem, const Pristine &pristine, const Measure &measure)
{
    double first_pos = 0.0, first_neg = 0.0;
    int npos = 0, nneg = 0;
    for (int e = 0; e < nelem; ++e) {
        if (!pristine(e)) continue;
        const double m = measure(e);
        if (m > 0.0) { if (npos++ == 0) first_pos = m; }
        else if (m < 0.0) { if (nneg++ == 0) first_neg = m; }
    }
    return (npos >= nneg) ? first_pos : first_neg;
}

// The fold stop of the collapses; x = a node of the fold (of the exposed face, or of the dropped
// element that exposed it).
[[noreturn]] static void die_collapse_fold(const double *x)
{
    std::ostringstream at;
    for (int d = 0; d < NDIMS; ++d) at << (d ? ", " : "") << x[d];
    die_error(EXIT_MESH_QUALITY, "a collapse before MMG left the mesh folded at (", at.str(),
              "): a face exposed by a dropped flat/inverted element lies on no single boundary.");
}

// Rebuild a collapsed mesh's boundary segments to match its surviving elements (nconn, new ids):
// drop a segment collapsed to a point and a flagged one that is no longer the face of exactly one
// survivor. A face exposed by a dropped flat/inverted element gets the one boundary its nodes share
// (unflagged, MMG would re-add it with ref 0: a hole in the boundary). A face on no single boundary
// means the dropped element was a fold, not a sliver on a wall: stop, or with `fold` append the
// face (new ids) and leave the outputs incomplete for the caller to repair.
template <typename Remap>
static void rebuild_collapsed_segments(int nseg, const int *segment, const int *segflag,
                                       const Remap &remap, int ne, const int_vec &nconn,
                                       const int_vec &new_to_old_node, const uint_vec &bcflag,
                                       const double_vec &ncoord,
                                       int_vec &nsegment, int_vec &nsegflag, int &ns,
                                       bool verbose, int_vec *fold = nullptr)
{
    // faces of the surviving elements: sorted node set -> {owner count, the owner's node order}
    using Facet = std::array<int, NODES_PER_FACET>;
    std::map<Facet, std::pair<int, Facet>> faces;
    for (int e = 0; e < ne; ++e)
        for (int f = 0; f < FACETS_PER_ELEM; ++f) {
            Facet v, key;
            for (int k = 0; k < NODES_PER_FACET; ++k) v[k] = nconn[e*NODES_PER_ELEM + NODE_OF_FACET[f][k]];
            key = v;
            std::sort(key.begin(), key.end());
            auto &fc = faces[key];
            ++fc.first;
            fc.second = v;
        }

    nsegment.clear(); nsegflag.clear();
    ns = 0;
    int n_orphan = 0, n_exposed = 0;
    for (int s = 0; s < nseg; ++s) {
        int v[NODES_PER_FACET];
        bool degenerate = false;
        for (int k = 0; k < NODES_PER_FACET; ++k) {
            v[k] = remap(segment[s*NODES_PER_FACET + k]);
            for (int j = 0; j < k; ++j) if (v[j] == v[k]) degenerate = true;
        }
        if (degenerate) continue;
        if (segflag[s] != 0) {
            Facet key;
            std::copy(v, v + NODES_PER_FACET, key.begin());
            std::sort(key.begin(), key.end());
            auto it = faces.find(key);
            if (it == faces.end() || it->second.first != 1) { ++n_orphan; continue; }
            it->second.first = 0;   // covered
        }
        for (int k = 0; k < NODES_PER_FACET; ++k) nsegment.push_back(v[k]);
        nsegflag.push_back(segflag[s]);
        ++ns;
    }

    for (const auto &kv : faces) {
        if (kv.second.first != 1) continue;
        uint flag = BOUND_ANY;
        for (int n : kv.first) flag &= bcflag[new_to_old_node[n]];
        const uint wall = flag & ~BOUNDZ1;   // every node on a wall's top edge: the face lies in the
        if ((flag & BOUNDZ1) && wall && !(wall & (wall - 1))) flag = wall;   // wall (the top is no plane)
        if (flag == 0 || (flag & (flag - 1)) != 0) {
            if (!fold) die_collapse_fold(&ncoord[kv.first[0]*NDIMS]);
            fold->insert(fold->end(), kv.first.begin(), kv.first.end());
            continue;
        }
        for (int n : kv.second.second) nsegment.push_back(n);
        nsegflag.push_back(flag);
        ++ns;
        ++n_exposed;
    }
    if (fold && !fold->empty()) return;   // the caller repairs the fold and redoes the collapse
    if ((n_orphan || n_exposed) && verbose)
        std::cout << "      [collapse] boundary: dropped " << n_orphan << " orphan segment(s), flagged "
                  << n_exposed << " exposed face(s).\n";
}

// Remove material that moved OUTSIDE a restored boundary: each node s in `pts` (past, or within
// min_dist of, a plane that flatten_* restored) merges by edge collapse only onto a boundary node m
// with bcflag[m] & crossed[s], never onto a top-surface-only node. Builds fresh 0-indexed outputs,
// survivors in order (the metric maps by renumbering). On a FOLD (see collapse_outside_nodes) `fold`
// returns the old ids of each dropped folded element's surviving nodes; the outputs are incomplete.
static void collapse_outside_pass(const int_vec &pts, const std::vector<uint> &crossed,
                                  int nnode, int nelem, int nseg,
                                  const double *coord, const uint_vec &bcflag,
                                  const int *conn, const int *segment, const int *segflag,
                                  const double_vec &metric,
                                  double_vec &ncoord, int_vec &nconn,
                                  int_vec &nsegment, int_vec &nsegflag, double_vec &nmetric,
                                  int_vec &new_to_old_node, int_vec &new_to_old_elem,
                                  int &nn, int &ne, int &ns, int_vec &fold, bool verbose)
{
    // merged_to[n] = the node n was collapsed onto, or -1 if alive. Peel and stalemate never merge
    // onto an outside node (merges apply after the scan: a cycle could close); the stranded pass can
    // merge a node others were merged onto, so resolve() follows the chain to its alive end.
    int_vec merged_to(nnode, -1);
    auto alive   = [&](int n) { return merged_to[n] < 0; };
    auto resolve = [&](int n) {
        for (int hops = 0; merged_to[n] >= 0; n = merged_to[n])
            if (++hops > nnode) die(EXIT_INTERNAL_ASSERT, "collapse_outside_nodes: merge cycle");
        return n;
    };

    auto dist2 = [&](int s, int m) {
        double d2 = 0.0;
        for (int d = 0; d < NDIMS; ++d) { double dd = coord[s*NDIMS+d] - coord[m*NDIMS+d]; d2 += dd*dd; }
        return d2;
    };
    // an element no outside and no merged node touches: its shape is the pre-collapse one
    auto pristine = [&](int e) {
        const int *el = conn + e*NODES_PER_ELEM;
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            if (crossed[el[k]] || !alive(el[k])) return false;
        return true;
    };

    // A merge must not invert an element: the nearest crossed-plane node can lie beyond the element's
    // far face (a wall corner above the subsided free surface), and the rebuild would drop it and
    // leave a fold. An element the snap already inverted does not count. An outside node's elements
    // are its original ones (no node merges onto an outside node).
    int_vec slot(nnode, -1);
    for (std::size_t i = 0; i < pts.size(); ++i) slot[pts[i]] = (int)i;
    std::vector<int_vec> elems_of(pts.size());
    for (int e = 0; e < nelem; ++e)
        for (int k = 0; k < NODES_PER_ELEM; ++k) {
            const int i = slot[conn[e*NODES_PER_ELEM + k]];
            if (i >= 0) elems_of[i].push_back(e);
        }
    const double refp = majority_reference(nelem, pristine, [&](int e) {
        return signed_elem_measure(coord, conn + e*NODES_PER_ELEM); });
    std::vector<char> passed_over(pts.size(), 0);   // the nearest target would have inverted
    auto keeps_orientation = [&](int s, int m) {   // merging s onto m inverts none of s's elements
        for (int e : elems_of[slot[s]]) {
            int r[NODES_PER_ELEM], q[NODES_PER_ELEM];
            bool degen = false;
            for (int k = 0; k < NODES_PER_ELEM; ++k) {
                r[k] = resolve(conn[e*NODES_PER_ELEM + k]);
                q[k] = (r[k] == s) ? m : r[k];
                for (int j = 0; j < k; ++j) if (q[j] == q[k]) degen = true;
            }
            if (degen) continue;   // collapses with the merged edge, as intended
            // refuse a real inversion only: a merge that leaves the element flat passes, and the
            // rebuild's flat cut (m/ref <= 1e-6) then drops it, as the collapse intends
            if (signed_elem_measure(coord, r) * refp > 0.0 &&
                signed_elem_measure(coord, q) * refp < -1e-6 * refp * refp)
                return false;
        }
        return true;
    };

    // PEEL: each pass merges every outside node touching a boundary node of a crossed plane onto the
    // nearest such node that keeps its elements oriented (one the re-check below rejects waits a
    // pass), one layer at a time: mapping a deep node straight to the boundary tangles the mesh.
    for (int pass = 0; pass < nnode; ++pass) {
        int_vec    tgt(nnode, -1);
        double_vec best(nnode, std::numeric_limits<double>::max()), nearest(best);
        for (int e = 0; e < nelem; ++e) {
            const int *el = conn + e*NODES_PER_ELEM;
            for (int a = 0; a < NODES_PER_ELEM; ++a) {
                int s = resolve(el[a]);
                if (!crossed[s]) continue;                       // only still-outside nodes
                for (int b = 0; b < NODES_PER_ELEM; ++b) {
                    int m = resolve(el[b]);
                    if (m == s || crossed[m]) continue;          // never onto an outside node
                    if (is_boundary(bcflag[m]) && (bcflag[m] & crossed[s])) {  // on a crossed plane
                        double d2 = dist2(s, m);
                        nearest[s] = std::min(nearest[s], d2);
                        if (d2 < best[s] && keeps_orientation(s, m)) { best[s] = d2; tgt[s] = m; }
                    }
                }
            }
        }
        // applied one by one, each re-checked against this pass's earlier merges: two outside nodes
        // of one element can each keep it oriented alone and invert it together
        bool progress = false;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            int s = pts[i];
            if (!alive(s) || !crossed[s]) continue;
            if (tgt[s] >= 0 && !keeps_orientation(s, tgt[s])) { tgt[s] = -1; passed_over[slot[s]] = 1; }
            if (nearest[s] < best[s]) passed_over[slot[s]] = 1;
            if (tgt[s] >= 0) { merged_to[s] = tgt[s]; progress = true; }
        }
        if (!progress) break;
    }

    // STALEMATE: an outside node the peel could not reach merges onto the nearest orientation-keeping
    // boundary node of a crossed plane, searched globally (rare); sweep again while a sweep merges (a
    // merge can make a target valid for a node passed before). With none it stays (logged).
    for (bool again = true; again; ) {
        again = false;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            int s = pts[i];
            if (!alive(s) || !crossed[s]) continue;
            double best = std::numeric_limits<double>::max(), nearest = best; int tg = -1;
            for (int m = 0; m < nnode; ++m) {
                if (!alive(m) || crossed[m] || !is_boundary(bcflag[m]) || !(bcflag[m] & crossed[s]))
                    continue;
                double d2 = dist2(s, m);
                nearest = std::min(nearest, d2);
                if (d2 < best && keeps_orientation(s, m)) { best = d2; tg = m; }
            }
            if (nearest < best) passed_over[slot[s]] = 1;
            if (tg >= 0) { merged_to[s] = tg; again = true; }
        }
    }
    int n_passed = 0, n_left = 0;
    for (char c : passed_over) n_passed += c;
    for (int n = 0; n < nnode; ++n) n_left += (crossed[n] && alive(n));
    if (n_passed && verbose)
        std::cout << "      [collapse] " << n_passed << " outside node(s) deferred or redirected a merge "
                     "that would invert an element; " << n_left
                  << " left unmerged by the crossed-plane passes.\n";

    // STRANDED: a node alive but with no surviving element, outside or not. A sunk blob collapsing
    // onto its plane can leave a boundary node whose elements all degenerate while its segments
    // survive; MMG would keep it as an isolated 0-mass vertex -> NaN. Merge each onto its nearest
    // well-connected node, ignoring `crossed` (the dangling segment collapses with it); iterate,
    // since absorbing one node can strand the next.
    {
        // refp still holds: the peel and the stalemate merge only crossed nodes, which `pristine`
        // already excludes.
        for (int pass = 0; pass < nnode; ++pass) {
            int_vec live_deg(nnode, 0);
            std::vector<char> in_mesh(nnode, 0);
            for (int e = 0; e < nelem; ++e) {
                const int *el = conn + e*NODES_PER_ELEM;
                int r[NODES_PER_ELEM];
                bool degen = false;
                for (int k = 0; k < NODES_PER_ELEM; ++k) {
                    r[k] = resolve(el[k]);
                    in_mesh[el[k]] = 1;
                    for (int j = 0; j < k; ++j) if (r[j] == r[k]) degen = true;
                }
                if (degen) continue;
                double m = signed_elem_measure(coord, r);
                // same flat/inverted cut as the rebuild below (reason there)
                if (refp != 0.0 && m*refp <= 1e-6*refp*refp) continue;   // flat/inverted -> dropped
                for (int k = 0; k < NODES_PER_ELEM; ++k) live_deg[r[k]]++;
            }
            bool progress = false;
            for (int s = 0; s < nnode; ++s) {
                if (!alive(s) || !in_mesh[s] || live_deg[s] > 0) continue;   // stranded node
                const uint sflag = bcflag[s];
                double best = std::numeric_limits<double>::max(); int tg = -1;
                for (int m = 0; m < nnode; ++m) {
                    if (m == s || !alive(m) || live_deg[m] == 0) continue;   // target must be well-connected
                    // keep boundary continuity: a boundary node merges only onto a node sharing a plane.
                    if (is_boundary(sflag) && !(is_boundary(bcflag[m]) && (bcflag[m] & sflag))) continue;
                    double d2 = dist2(s, m);
                    if (d2 < best) { best = d2; tg = m; }
                }
                if (tg >= 0) { merged_to[s] = tg; progress = true; }
            }
            if (!progress) break;
        }
    }

    // renumber survivors, rebuild coord + metric. new_to_old_node[new] = the survivor's old id,
    // so the caller can look up per-node old-mesh state (bcflag, freeze masks) after renumbering.
    int_vec node_map(nnode, -1);
    ncoord.clear(); nmetric.clear(); new_to_old_node.clear();
    nn = 0;
    for (int n = 0; n < nnode; ++n) {
        if (!alive(n)) continue;
        node_map[n] = nn++;
        new_to_old_node.push_back(n);
        for (int d = 0; d < NDIMS; ++d) ncoord.push_back(coord[n*NDIMS + d]);
        nmetric.push_back(metric[n]);
    }
    auto remap = [&](int n) { return node_map[resolve(n)]; };

    // reference orientation/scale from the pristine elements, after the stranded pass
    const double ref = majority_reference(nelem, pristine, [&](int e) {
        int v[NODES_PER_ELEM];
        for (int k = 0; k < NODES_PER_ELEM; ++k) v[k] = node_map[conn[e*NODES_PER_ELEM + k]];
        return signed_elem_measure(ncoord.data(), v); });

    // rebuild connectivity, dropping elements that collapse onto a boundary: a repeated node,
    // OR near-null / inverted measure (all nodes land on the flat boundary, or orientation flip).
    // new_to_old_elem[new] = the surviving element's old id (same map purpose as new_to_old_node).
    nconn.clear(); new_to_old_elem.clear();
    ne = 0;
    int_vec dropped;   // the flat/inverted ones (old ids), for a FOLD
    for (int e = 0; e < nelem; ++e) {
        const int *el = conn + e*NODES_PER_ELEM;
        int v[NODES_PER_ELEM];
        bool degenerate = false;
        for (int k = 0; k < NODES_PER_ELEM; ++k) {
            v[k] = remap(el[k]);
            for (int j = 0; j < k; ++j) if (v[j] == v[k]) degenerate = true;
        }
        if (degenerate) continue;
        double m = signed_elem_measure(ncoord.data(), v);
        // Flat/inverted: m/ref <= 1e-6 (ref = a pristine element's measure). An element flattened
        // onto an axis-aligned restored plane measures exactly 0, and 1e-6 stays below the
        // tiny-element trigger up to largest_size/smallest_size ~1e5: no valid element is dropped.
        if (ref != 0.0 && m * ref <= 1e-6 * ref * ref) { dropped.push_back(e); continue; }
        for (int k = 0; k < NODES_PER_ELEM; ++k) nconn.push_back(v[k]);
        new_to_old_elem.push_back(e);
        ++ne;
    }

    int_vec fold_faces;
    rebuild_collapsed_segments(nseg, segment, segflag, remap, ne, nconn, new_to_old_node, bcflag, ncoord,
                               nsegment, nsegflag, ns, verbose, &fold_faces);
    // the dropped elements that own each fold face (FOLD: see collapse_outside_nodes)
    for (std::size_t f = 0; f < fold_faces.size(); f += NODES_PER_FACET) {
        bool owned = false;
        for (int e : dropped) {
            int v[NODES_PER_ELEM];
            for (int k = 0; k < NODES_PER_ELEM; ++k) v[k] = remap(conn[e*NODES_PER_ELEM + k]);
            bool has_face = true;
            for (int j = 0; j < NODES_PER_FACET; ++j)
                if (std::find(v, v + NODES_PER_ELEM, fold_faces[f + j]) == v + NODES_PER_ELEM)
                    has_face = false;
            if (!has_face) continue;
            owned = true;
            for (int k = 0; k < NODES_PER_ELEM; ++k) fold.push_back(new_to_old_node[v[k]]);
        }
        if (!owned) die_collapse_fold(&ncoord[fold_faces[f]*NDIMS]);
    }
}

// collapse_outside_pass on the nodes flatten_* marked (`pts`), redone while it reports a FOLD: a
// bottom node snapped up past its element's far face (the bottom sank deeper than the element layer
// above it is high) inverts the element while some of its nodes stay above the plane; if the merges
// leave it inverted, dropping it exposes faces on no single boundary. Each redo also marks the
// nodes off the bottom of every fold element that has a bottom node after the merges: at least one
// more node per redo, so it ends.
// A fold the marking cannot remove still stops (die_collapse_fold): one with no bottom node left,
// or whose only unmarked nodes are on the top or on two side walls. `pts` returns with the marked
// nodes appended, for R7 and RemeshScratch::affected_old_node.
void collapse_outside_nodes(int_vec &pts, int nnode, int nelem, int nseg,
                            const double *coord, const uint_vec &bcflag,
                            const int *conn, const int *segment, const int *segflag,
                            const double_vec &metric,
                            double zlen, double xlen, double ylen, double min_dist, double x0plane,
                            double_vec &ncoord, int_vec &nconn,
                            int_vec &nsegment, int_vec &nsegflag, double_vec &nmetric,
                            int_vec &new_to_old_node, int_vec &new_to_old_elem,
                            int &nn, int &ne, int &ns, bool verbose)
{
    // the planes node s is past or within min_dist of (BOUND* bitmask)
    auto planes_near = [&](int s) {
        const double *p = coord + s*NDIMS;
        uint c = 0;
        if (p[0]       <  x0plane + min_dist) c |= BOUNDX0;
        if (p[0]       >  xlen - min_dist) c |= BOUNDX1;
#ifdef THREED
        if (p[1]       <  0.0  + min_dist) c |= BOUNDY0;
        if (p[1]       >  ylen - min_dist) c |= BOUNDY1;
#endif
        if (p[NDIMS-1] < -zlen + min_dist) c |= BOUNDZ0;
        return c;
    };
    std::vector<uint> crossed(nnode, 0);
    for (int s : pts) {
        crossed[s] = planes_near(s);
        // flatten_* marks a node only past or within min_dist of a restored plane (these tests)
        if (!crossed[s])
            die(EXIT_INTERNAL_ASSERT, "collapse_outside_nodes: marked node crossed no plane");
    }
    for (;;) {
        int_vec fold;
        collapse_outside_pass(pts, crossed, nnode, nelem, nseg, coord, bcflag, conn, segment, segflag,
                              metric, ncoord, nconn, nsegment, nsegflag, nmetric,
                              new_to_old_node, new_to_old_elem, nn, ne, ns, fold, verbose);
        if (fold.empty()) return;
        int added = 0;
        for (std::size_t i = 0; i < fold.size(); i += NODES_PER_ELEM) {
            const int *el = &fold[i];
            bool on_bottom = false;
            for (int k = 0; k < NODES_PER_ELEM; ++k) on_bottom |= is_bottom(bcflag[el[k]]);
            if (!on_bottom) continue;
            for (int k = 0; k < NODES_PER_ELEM; ++k) {
                const int n = el[k];
                if (crossed[n] || is_bottom(bcflag[n]) || (bcflag[n] & BOUNDZ1)) continue;
                const uint wall = bcflag[n] & BOUND_ANY;   // side walls only: n is off bottom and top
                if (wall & (wall - 1)) continue;           // a merge along one wall pulls it off the other
                // a side-wall node merges only along its wall (options 1 and 11 never restore a wall:
                // a merge onto a bottom node would dent it); an interior one gets the bottom and
                // the planes near it
                crossed[n] = wall ? wall : (BOUNDZ0 | planes_near(n));
                pts.push_back(n);
                ++added;
            }
        }
        if (!added) die_collapse_fold(coord + fold[0]*NDIMS);
        if (verbose)
            std::cout << "      [collapse] fold: marking " << added << " node(s) of dropped flat/inverted "
                         "element(s) above the restored bottom as outside too; redoing the collapse.\n";
    }
}

// Collapse every boundary segment shorter than min_len BEFORE MMG by merging its removable endpoint
// onto its segment partner.
// Why: strong convergence piles the free surface into a short near-vertical "cliff"; MMG pins both
// ends as corners (a turn above its default 45-degree ridge angle) and never collapses it, so the
// sliver re-fires the tiny-element trigger forever.
// Rules: a domain corner is never removed; each node joins at most one collapse per call; the
// rebuild drops degenerate elements and backs out (returns 0) if an element with a merged or
// repositioned node would be flat or inverted (a fold); an element flatten_* already left flat or
// inverted is kept for MMG, as on the direct path; rebuild_collapsed_segments redoes the segments.
// AREA CONSERVATION: a plain snap sweeps the triangle (p, rem, keep) out of or into the domain, so
// on a pure TOP collapse the target moves along n = rot90(q - p):
//     keep' = keep + (2 * signed_area(p, rem, keep) / |q - p|^2) * n
// and p->keep'->q has the shoelace area of p->rem->keep->q. Plain snap otherwise: a corner, a
// non-top segment, a degenerate chord or chain, or a p or q an earlier collapse in this call uses
// (on a straight boundary a plain snap moves no area). 2D only. Returns the number of nodes
// collapsed (0: ignore the outputs); new_to_old_{node,elem}[new] = old id.
#ifndef THREED
int collapse_short_boundary_segments_2d(int nnode, int nelem, int nseg,
        const double *coord, const uint_vec &bcflag,
        const int *conn, const int *segment, const int *segflag, const double_vec &metric,
        double min_len,
        double_vec &ncoord, int_vec &nconn, int_vec &nsegment, int_vec &nsegflag, double_vec &nmetric,
        int_vec &new_to_old_node, int_vec &new_to_old_elem, int_vec &removed_old_nodes,
        int &nn, int &ne, int &ns, bool verbose)
{
    // node -> boundary-segment adjacency (a simple boundary chain has exactly 2 per node),
    // for locating the collapse neighbours p and q of the area-preserving reposition.
    int_vec nadj_of(nnode, 0), adj(2*nnode, -1);
    for (int s = 0; s < nseg; ++s) {
        if (segflag[s] == 0)
            die(EXIT_INTERNAL_ASSERT, "collapse_short_boundary_segments_2d: a segment has no "
                "boundary flag; var.segment must hold boundary facets only (see "
                "keep_boundary_facets)");
        for (int k = 0; k < NODES_PER_FACET; ++k) {
            const int n = segment[s*NODES_PER_FACET + k];
            if (nadj_of[n] < 2) adj[2*n + nadj_of[n]] = s;
            ++nadj_of[n];
        }
    }
    // other endpoint of boundary node n's OTHER segment (not segment s); -1 if not a chain
    auto chain_nbr = [&](int n, int s) {
        if (nadj_of[n] != 2) return -1;
        const int o = (adj[2*n] == s) ? adj[2*n + 1] : adj[2*n];
        const int e0 = segment[o*NODES_PER_FACET], e1 = segment[o*NODES_PER_FACET + 1];
        return e0 == n ? e1 : e0;
    };

    int_vec merged_to(nnode, -1);
    std::vector<char> touched(nnode, 0), moved(nnode, 0);
    double_vec moved_pos(2*nnode, 0.0);
    const double thr2 = min_len * min_len;
    int ncoll = 0, nadjusted = 0;
    double a_conserved = 0.0;
    for (int s = 0; s < nseg; ++s) {
        const int a = segment[s*NODES_PER_FACET], b = segment[s*NODES_PER_FACET + 1];
        if (touched[a] || touched[b]) continue;                 // keep every collapse independent
        double d2 = 0.0;
        for (int d = 0; d < NDIMS; ++d) { double dd = coord[a*NDIMS+d] - coord[b*NDIMS+d]; d2 += dd*dd; }
        if (d2 >= thr2) continue;
        const bool ca = is_corner(bcflag[a]), cb = is_corner(bcflag[b]);
        if (ca && cb) continue;                                 // never collapse between two corners
        const int rem = ca ? b : a, keep = ca ? a : b;          // keep the corner if there is one

        // area-preserving reposition of the merge target (pure top-surface chains only)
        const bool keep_pure_top =
            (bcflag[keep] & BOUNDZ1) && !(bcflag[keep] & (BOUND_ANY & ~BOUNDZ1));
        const uint sflag = static_cast<uint>(segflag[s]);
        if (keep_pure_top && (sflag & BOUNDZ1) && !(sflag & (BOUND_ANY & ~BOUNDZ1))) {
            const int p = chain_nbr(rem, s), q = chain_nbr(keep, s);
            if (p >= 0 && q >= 0 && p != q && p != keep && q != rem &&
                !touched[p] && !touched[q]) {
                const double *P = coord + p*NDIMS,   *R = coord + rem*NDIMS;
                const double *K = coord + keep*NDIMS, *Q = coord + q*NDIMS;
                // 2 * signed area of the triangle a plain snap would sweep
                const double A2 = (P[0]*R[1] - P[1]*R[0])
                                + (R[0]*K[1] - R[1]*K[0])
                                + (K[0]*P[1] - K[1]*P[0]);
                const double nx = Q[1] - P[1], ny = P[0] - Q[0];   // rot90(q - p)
                const double L2 = nx*nx + ny*ny;
                // chord |q - p| under 1e-3 min_len (degeneracy guard, untuned): t = A2 / L2
                // would blow up, so the merge stays plain
                if (L2 > 1e-6 * thr2) {
                    const double t = A2 / L2;
                    moved[keep] = 1;
                    moved_pos[2*keep]     = K[0] + t*nx;
                    moved_pos[2*keep + 1] = K[1] + t*ny;
                    touched[p] = touched[q] = 1;   // a chained collapse would shift the chord
                    a_conserved += std::fabs(0.5 * A2);
                    ++nadjusted;
                }
            }
        }

        merged_to[rem] = keep;
        touched[a] = touched[b] = 1;
        removed_old_nodes.push_back(rem);
        ++ncoll;
    }
    if (ncoll == 0) { nn = ne = ns = 0; return 0; }
    auto resolve = [&](int n) { return merged_to[n] >= 0 ? merged_to[n] : n; };

    // renumber survivors, rebuild coord + metric (repositioned merge targets get their
    // area-conserving coordinates)
    int_vec node_map(nnode, -1);
    ncoord.clear(); nmetric.clear(); new_to_old_node.clear(); nn = 0;
    for (int n = 0; n < nnode; ++n) {
        if (merged_to[n] >= 0) continue;                        // removed -> merged onto its partner
        node_map[n] = nn++;
        new_to_old_node.push_back(n);
        for (int d = 0; d < NDIMS; ++d)
            ncoord.push_back(moved[n] ? moved_pos[n*NDIMS + d] : coord[n*NDIMS + d]);
        nmetric.push_back(metric[n]);
    }
    auto remap = [&](int n) { return node_map[resolve(n)]; };

    // reference orientation/scale from the pristine elements (no merged or repositioned node),
    // to detect flips
    auto pristine = [&](int e) {
        for (int k = 0; k < NODES_PER_ELEM; ++k) {
            const int n = conn[e*NODES_PER_ELEM + k];
            if (merged_to[n] >= 0 || moved[n]) return false;
        }
        return true;
    };
    const double ref = majority_reference(nelem, pristine,
        [&](int e) {
            int v[NODES_PER_ELEM];
            for (int k = 0; k < NODES_PER_ELEM; ++k) v[k] = node_map[conn[e*NODES_PER_ELEM + k]];
            return signed_elem_measure(ncoord.data(), v); });

    // rebuild connectivity, dropping repeated-node elements
    nconn.clear(); new_to_old_elem.clear(); ne = 0;
    for (int e = 0; e < nelem; ++e) {
        const int *el = conn + e*NODES_PER_ELEM;
        int v[NODES_PER_ELEM];
        bool degenerate = false;
        for (int k = 0; k < NODES_PER_ELEM; ++k) {
            v[k] = remap(el[k]);
            for (int j = 0; j < k; ++j) if (v[j] == v[k]) degenerate = true;
        }
        if (degenerate) continue;
        double m = signed_elem_measure(ncoord.data(), v);
        // same flat/inverted cut as collapse_outside_pass (reason there), on a reshaped element
        // only (Rules above)
        if (!pristine(e) && ref != 0.0 && m * ref <= 1e-6 * ref * ref) {
            std::cout << "      [collapse] WARNING: boundary segments below hmin: skipped, it would "
                         "leave a flat or inverted element.\n";
            nn = ne = ns = 0;
            return 0;
        }
        for (int k = 0; k < NODES_PER_ELEM; ++k) nconn.push_back(v[k]);
        new_to_old_elem.push_back(e);
        ++ne;
    }

    rebuild_collapsed_segments(nseg, segment, segflag, remap, ne, nconn, new_to_old_node, bcflag, ncoord,
                               nsegment, nsegflag, ns, verbose);
    if (nadjusted && verbose)   // logged only for a collapse that went through
        std::cout << "      [collapse] area-preserving merge: repositioned " << nadjusted
                  << " top-surface merge target(s), conserving " << a_conserved
                  << " m^2 of domain area a plain snap would have swept.\n";
    return ncoll;
}
#endif
// Per-node ANISOTROPIC (tensor) metric for MMG from the scalar target: diag(1/h^2), except at a node
// on an INFLOW restored wall (option 13, sides in `sis`; membership by COORDINATE, collapse-safe):
// h tangentially, h*ratio wall-normal, so the incoming column is carried by thin wide elements.
// Only the normal axis: R3 pins the wall nodes and R4 frees the band, so inland is the only
// direction with movable nodes, and wide wall elements absorb the incoming advection slowly;
// coarsening along the wall lengthens the transition and degrades the profile's sampling.
// Limitation: a wide wall element's centroid lies inland of the band, so restore_side_fields does
// not re-impose its ELEMENT fields (it does re-impose the nodal temperature; deep-wall element
// fields are ~0). `aniso` is nnode*NT (2D: m11,m12,m22; 3D: m11,m12,m13,m22,m23,m33).
static void build_wall_anisotropic_metric(const Param &param, const SideInflowState &sis,
                                          int nnode, const double *coord, const double *scalar,
                                          double tol, double_vec &aniso)
{
    const int NT = (NDIMS == 2) ? 3 : 6;
    const double ratio = param.mesh.mmg_aniso_wall_ratio;    // >= 1; coarsening normal to the wall
    const Mesh &mesh = param.mesh;
    aniso.assign((std::size_t)nnode * NT, 0.0);
    for (int n = 0; n < nnode; ++n) {
        const double *p = coord + (std::size_t)n * NDIMS;
        const double h = scalar[n];
        double hax[NDIMS];                 // per-axis target; default isotropic (non-wall nodes)
        for (int d = 0; d < NDIMS; ++d) hax[d] = h;
        for (int t = 0; t < NSIDEWALL; ++t) {
            if (!sis.in[t]) continue;
            const int a = SIDEWALL_AXIS[t];
            const double plane = side_wall_plane(mesh, t);
            const bool on_wall = (t % 2 == 0) ? (p[a] < plane + tol) : (p[a] > plane - tol);
            if (on_wall) hax[a] = h * ratio;
        }
        double *m = &aniso[(std::size_t)n * NT];
#ifdef THREED
        // (m11,m12,m13,m22,m23,m33) = diag(1/hx^2, 1/hy^2, 1/hz^2)
        m[0] = 1.0/(hax[0]*hax[0]); m[1] = 0.0; m[2] = 0.0;
        m[3] = 1.0/(hax[1]*hax[1]); m[4] = 0.0;
        m[5] = 1.0/(hax[2]*hax[2]);
#else
        // (m11,m12,m22) = diag(1/hx^2, 1/hz^2)  (2D coords are (x, z))
        m[0] = 1.0/(hax[0]*hax[0]); m[1] = 0.0; m[2] = 1.0/(hax[1]*hax[1]);
#endif
    }
}


const char *repair_or_adapt_mesh(const Param &param, const Variables &var, bool needs_adaptation,
                                 const int_vec *old_nodes,
                                 const MMGInput &in, MMGOutput &out,
                                 std::vector<char> &req_node, std::vector<char> &req_elem)
{
    if (param.mesh.mmg_local_repair && !needs_adaptation && try_local_mesh_repair(param,var,in,out))
        return "local repair";

    mmg_adapt_quality_gated(param, in, out, req_node, req_elem, &var, old_nodes);
    return "MMG";
}

void load_adapted_mesh(Variables &var, MMGOutput &mmg_out)
{
    var.nnode = mmg_out.nnode;
    var.nelem = mmg_out.nelem;
    var.nseg  = mmg_out.nseg;

    array_t   new_coord(var.nnode);
    conn_t    new_connectivity(var.nelem);
    segment_t new_segment(var.nseg);
    segflag_t new_segflag(var.nseg);
    new_coord.load_from_buffer(mmg_out.coord.data(), var.nnode);
    new_connectivity.load_from_buffer(mmg_out.conn.data(), var.nelem);
    new_segment.load_from_buffer(mmg_out.seg.data(), var.nseg);
    new_segflag.load_from_buffer(mmg_out.segflag.data(), var.nseg);
    *var.coord = std::move(new_coord);
    *var.connectivity = std::move(new_connectivity);
    *var.segment = std::move(new_segment);
    *var.segflag = std::move(new_segflag);
}

#ifdef THREED
void prepare_adapt_boundary(const Param &param, const uint_vec &old_bcflag, double *qcoord,
                            int_vec &points_to_delete, const RefineFloors &floors)
{
    const double min_dist = floors.min_dist;
    switch (param.mesh.remeshing_option) {
    case 0:
        // DO NOT change the boundary
        break;
    case 1:
        flatten_bottom(old_bcflag, qcoord, -param.mesh.zlength,
                       points_to_delete, floors);
        break;
    case 13:
        flatten_bottom(old_bcflag, qcoord, -param.mesh.zlength,
                       points_to_delete, floors);
        flatten_x0(old_bcflag, qcoord, points_to_delete, min_dist);
        flatten_x1(old_bcflag, qcoord, param.mesh.xlength, points_to_delete, min_dist);
        flatten_y0(old_bcflag, qcoord, points_to_delete, min_dist);
        flatten_y1(old_bcflag, qcoord, param.mesh.ylength, points_to_delete, min_dist);
        break;
    default:
        die_error(EXIT_CONFIG_VALUE, "unknown remeshing_option: ", param.mesh.remeshing_option);
    }
}

const char *optimize_mesh(const Param &param, Variables &var, int bad_quality,
                          const array_t &original_coord, const conn_t &original_connectivity,
                          const segment_t &original_segment, const segflag_t &original_segflag,
                          std::vector<char> &affected_old_node, const FieldSizeLimits &field_size)
{
    const RefineFloors floors = refine_floors(param.mesh);
    const double min_dist = floors.min_dist;

    // create a copy of original_coord and original_segment
    double_vec qcoord_vec;
    int_vec qconn_vec, qsegment_vec, qconn_to_mmg_vec, qsegment_to_mmg_vec, qsegflag_vec;

    original_coord.pack_to(qcoord_vec);
    original_connectivity.pack_to(qconn_vec);
    original_segment.pack_to(qsegment_vec);
    original_connectivity.pack_to(qconn_to_mmg_vec);
    original_segment.pack_to(qsegment_to_mmg_vec);
    original_segflag.pack_to(qsegflag_vec);

    double *qcoord = qcoord_vec.data();
    int *qconn = qconn_vec.data();
    int *qsegment = qsegment_vec.data();
    int *qconn_to_mmg = qconn_to_mmg_vec.data();
    int *qsegment_to_mmg = qsegment_to_mmg_vec.data();
    int *qsegflag = qsegflag_vec.data();

    int old_nnode = original_coord.size();
    int old_nelem = original_connectivity.size();
    int old_nseg = original_segment.size();

    // copy
    double_vec old_volume(*var.volume);
    uint_vec old_bcflag(*var.bcflag);
    int_vec old_bnodes[nbdrytypes];
    for (int i=0; i<nbdrytypes; ++i) {
        old_bnodes[i] = *(var.bnodes[i]);
    }

    int_vec points_to_delete;
    double x0plane = 0.;   // where flatten_* puts the x0 wall; remeshing_option 12 moves it

    prepare_adapt_boundary(param, old_bcflag, qcoord, points_to_delete, floors);

    // --- Prepare the mesh + metric handed to MMG ---------------------------------
    // Compute the nodal metric (target element size) on the current mesh.
    compute_metric_field(param, var, *var.ntmp, *var.etmp, *var.refined_elem_size_n,
                         field_size, original_coord, original_connectivity);

    // By default MMG adapts the current mesh in place.
    int   mnode = old_nnode, melem = old_nelem, mseg = old_nseg;
    double *mcoord   = qcoord;
    int    *mconn1   = qconn_to_mmg;      // 0-indexed; mmg_adapt 1-indexes internally
    int    *mseg1    = qsegment_to_mmg;   // 0-indexed; mmg_adapt 1-indexes internally
    int    *msegflag = qsegflag;
    double *mmetric  = (*var.ntmp).data();

    // Material outside a restored boundary (below the bottom; with option 13 past a side wall too)
    // would leave inverted elements MMG cannot adapt: collapse_outside_nodes removes it first.
    double_vec c_coord, c_metric;
    int_vec c_conn, c_seg, c_segflag;
    int_vec c_new_to_old_node, c_new_to_old_elem;   // collapse renumbering maps (new id -> old id)
    // flatten_* marked nodes past or within min_dist of a restored plane
    bool outside_material = !points_to_delete.empty();
    bool collapse_needed = outside_material;
    const bool verbose = param.mesh.meshing_verbosity >= 0;
    if (outside_material) {
        if (verbose)
            std::cout << "      [collapse] material past, or within " << min_dist
                      << " m of, a restored boundary; collapsing it onto the boundary plane "
                         "before MMG (collapse path).\n";
        int cn = 0, ce = 0, cs = 0;
        collapse_outside_nodes(points_to_delete, old_nnode, old_nelem, old_nseg,
                               qcoord, old_bcflag, qconn, qsegment, qsegflag, *var.ntmp,
                               param.mesh.zlength, param.mesh.xlength, param.mesh.ylength, min_dist, x0plane,
                               c_coord, c_conn, c_seg, c_segflag, c_metric,
                               c_new_to_old_node, c_new_to_old_elem, cn, ce, cs, verbose);
        mnode = cn; melem = ce; mseg = cs;
        mcoord = c_coord.data();
        mconn1 = c_conn.data();
        mseg1 = c_seg.data();
        msegflag = c_segflag.data();
        mmetric = c_metric.data();
    }

    // The freeze masks and the gated MMG run: FREEZE / REQUIRED POLICY.
    std::vector<char> flatten_broken =
        detect_flatten_broken(param, affected_old_node, original_coord, qcoord, qconn,
                              old_nnode, old_nelem, points_to_delete);
    std::vector<char> req_node, req_elem, split_node;
    CollapseRemap remap = { &c_new_to_old_node, &c_new_to_old_elem, &points_to_delete };
    const bool adapt = mark_quiet_required(param, var, original_coord, original_connectivity, mnode, melem, mconn1,
                        field_size, flatten_broken, collapse_needed ? &remap : nullptr,
                        req_node, req_elem, split_node);
    const char *rn = req_node.data();
    const char *re = req_elem.data();

    // Optional anisotropic wall metric (nullptr => scalar path). Built from the post-collapse
    // metric/coords handed to MMG; the gate never rescales the metric, so once is valid for all retries.
    double_vec wall_aniso;
    const double *mmetric_aniso = nullptr;
    if (param.mesh.remeshing_option == 13 && param.mesh.mmg_aniso_wall_ratio > 0.0) {
        SideInflowState sis = side_inflow_state(param, var.time / YEAR2SEC, old_nnode,
                                                original_coord, old_bcflag);
        build_wall_anisotropic_metric(param, sis, mnode, mcoord, mmetric, min_dist, wall_aniso);
        mmetric_aniso = wall_aniso.data();
    }

    MMGInput  mmg_in = { mnode, melem, mseg, mcoord, mconn1, mseg1, msegflag, mmetric, rn, re, false, mmetric_aniso, nullptr, 0, split_node.data() };
    MMGOutput mmg_out;
    const char *engine = repair_or_adapt_mesh(param, var, adapt || collapse_needed,
                                              collapse_needed ? remap.new_to_old_node : nullptr,
                                              mmg_in, mmg_out, req_node, req_elem);

    load_adapted_mesh(var, mmg_out);
    return engine;
}

#else

namespace {

// Twice the signed area of triangle e (nodes in conn[3e..3e+2], coordinates xz).
double tri_measure(const double *xz, const int *conn, int e)
{
    const double *a = &xz[conn[3*e]*2], *b = &xz[conn[3*e+1]*2], *c = &xz[conn[3*e+2]*2];
    return (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
}

// +1 or -1: the orientation most triangles share.
int majority_sign(const double *xz, const int *conn, int ne)
{
    int npos = 0;
    for (int e = 0; e < ne; ++e) npos += tri_measure(xz, conn, e) > 0.0;
    return (2 * npos >= ne) ? 1 : -1;
}

// Fallback when flatten_bottom() inverts 2D triangles. Lift interior nodes
// upward to preserve clearance above the restored bottom. The signed area is
// linear in the lifted coordinate. Return the number of nodes lifted (0: nothing
// inverted), or -1 if a triangle cannot be unfolded or the pass limit is reached.
// TODO: Remove this fallback if mesh.is_restoring_bottom_every_step becomes the only way to restore
// the bottom: flatten_bottom() then moves nothing.
int lift_to_unfold(double *xz, const int *conn, int nn, int ne, const int *seg, int ns,
                   double &max_lift)
{
    const double FRAC = 0.05;      // target measure / longest edge^2: a sliver MMG can improve; untuned
    const int MAX_PASSES = 10;     // a lift inverts at most a few neighbours; untuned
    const int s = majority_sign(xz, conn, ne);
    std::vector<char> on_boundary(nn, 0);
    for (int i = 0; i < 2 * ns; ++i) on_boundary[seg[i]] = 1;
    std::vector<char> lifted(nn, 0);
    max_lift = 0.0;
    for (int pass = 0; pass < MAX_PASSES; ++pass) {
        int ninverted = 0;
        for (int e = 0; e < ne; ++e) {
            const double m = s * tri_measure(xz, conn, e);
            if (m > 0.0) continue;
            ++ninverted;
            double edge2 = 0.0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < i; ++j) {
                    const double dx = xz[conn[3*e+i]*2] - xz[conn[3*e+j]*2];
                    const double dz = xz[conn[3*e+i]*2+1] - xz[conn[3*e+j]*2+1];
                    edge2 = std::max(edge2, dx*dx + dz*dz);
                }
            // The least upward lift among the interior nodes that unfolds e.
            int best = -1;
            double best_dz = std::numeric_limits<double>::max();
            for (int i = 0; i < 3; ++i) {
                const int n = conn[3*e+i];
                if (on_boundary[n]) continue;
                // d(measure)/dz of node n: x of the node after next minus x of the next one
                // (tri_measure's cofactor), times s for the majority orientation.
                const double *p = &xz[conn[3*e+(i+1)%3]*2], *q = &xz[conn[3*e+(i+2)%3]*2];
                const double g = s * (q[0] - p[0]);
                if (g <= 0.0) continue;   // lifting n would not unfold e
                const double dz = (FRAC * edge2 - m) / g;
                if (dz < best_dz) { best_dz = dz; best = n; }
            }
            if (best < 0) return -1;
            xz[best*2+1] += best_dz;
            lifted[best] = 1;
            max_lift = std::max(max_lift, best_dz);
        }
        if (ninverted == 0) {
            int nlifted = 0;
            for (char l : lifted) nlifted += l;
            return nlifted;
        }
    }
    return -1;
}

} // anonymous namespace

const char *optimize_mesh_2d(const Param &param, Variables &var, int bad_quality,
                             const array_t &original_coord, const conn_t &original_connectivity,
                             const segment_t &original_segment, const segflag_t &original_segflag,
                             std::vector<char> &affected_old_node, const FieldSizeLimits &field_size)
{
    const RefineFloors floors = refine_floors(param.mesh);
    const double min_dist = floors.min_dist;

    // create a copy of original_coord and original_segment
    double_vec qcoord_vec;
    int_vec qconn_vec, qsegment_vec, qconn_to_mmg_vec, qsegment_to_mmg_vec, qsegflag_vec;

    original_coord.pack_to(qcoord_vec);
    original_connectivity.pack_to(qconn_vec);
    original_segment.pack_to(qsegment_vec);
    original_connectivity.pack_to(qconn_to_mmg_vec);
    original_segment.pack_to(qsegment_to_mmg_vec);
    original_segflag.pack_to(qsegflag_vec);

    double *qcoord = qcoord_vec.data();
    int *qconn = qconn_vec.data();
    int *qsegment = qsegment_vec.data();
    int *qconn_to_mmg = qconn_to_mmg_vec.data();
    int *qsegment_to_mmg = qsegment_to_mmg_vec.data();
    int *qsegflag = qsegflag_vec.data();

    int old_nnode = original_coord.size();
    int old_nelem = original_connectivity.size();
    int old_nseg = original_segment.size();

    // copy
    double_vec old_volume(*var.volume);
    uint_vec old_bcflag(*var.bcflag);
    int_vec old_bnodes[nbdrytypes];
    for (int i=0; i<nbdrytypes; ++i) {
        old_bnodes[i] = *(var.bnodes[i]);
    }

    int_vec points_to_delete;
    double x0plane = 0.;   // where flatten_* puts the x0 wall; remeshing_option 12 moves it

    /* choosing which way to remesh the boundary */
    switch (param.mesh.remeshing_option) {
    case 0:
        // DO NOT change the boundary
        break;
    case 1:
        flatten_bottom(old_bcflag, qcoord, -param.mesh.zlength,
                       points_to_delete, floors);
        break;
    case 12:
        x0plane = flatten_x0_corner(old_bcflag, qcoord, points_to_delete, min_dist);
        break;
    case 13:
        // restore the bottom AND both side walls to their initial planes
        flatten_bottom(old_bcflag, qcoord, -param.mesh.zlength,
                       points_to_delete, floors);
        flatten_x0(old_bcflag, qcoord, points_to_delete, min_dist);
        flatten_x1(old_bcflag, qcoord, param.mesh.xlength, points_to_delete, min_dist);
        break;
    default:
        die_error(EXIT_CONFIG_VALUE, "unknown remeshing_option: ", param.mesh.remeshing_option);
    }

    // --- Prepare the mesh + metric handed to MMG ---------------------------------
    // Compute the nodal metric (target element size) on the current mesh.
    compute_metric_field(param, var, *var.ntmp, *var.etmp, *var.refined_elem_size_n,
                         field_size, original_coord, original_connectivity);

    // By default MMG adapts the current mesh in place.
    int   mnode = old_nnode, melem = old_nelem, mseg = old_nseg;
    double *mcoord   = qcoord;
    int    *mconn1   = qconn_to_mmg;      // 0-indexed; mmg_adapt 1-indexes internally
    int    *mseg1    = qsegment_to_mmg;   // 0-indexed; mmg_adapt 1-indexes internally
    int    *msegflag = qsegflag;
    double *mmetric  = (*var.ntmp).data();

    // Material outside a restored boundary (below the bottom; with option 13 past a side wall too)
    // would leave inverted elements MMG cannot adapt: collapse_outside_nodes removes it first.
    double_vec c_coord, c_metric;
    int_vec c_conn, c_seg, c_segflag;
    int_vec c_new_to_old_node, c_new_to_old_elem;   // collapse renumbering maps (new id -> old id)
    // flatten_* marked nodes past or within min_dist of a restored plane
    bool outside_material = !points_to_delete.empty();
    bool collapse_needed = outside_material;
    const bool verbose = param.mesh.meshing_verbosity >= 0;
    if (outside_material) {
        if (verbose)
            std::cout << "      [collapse] material past, or within " << min_dist
                      << " m of, a restored boundary; collapsing it onto the boundary plane "
                         "before MMG (collapse path).\n";
        int cn = 0, ce = 0, cs = 0;
        collapse_outside_nodes(points_to_delete, old_nnode, old_nelem, old_nseg,
                               qcoord, old_bcflag, qconn, qsegment, qsegflag, *var.ntmp,
                               param.mesh.zlength, param.mesh.xlength, param.mesh.ylength, min_dist, x0plane,
                               c_coord, c_conn, c_seg, c_segflag, c_metric,
                               c_new_to_old_node, c_new_to_old_elem, cn, ce, cs, verbose);
        mnode = cn; melem = ce; mseg = cs;
        mcoord = c_coord.data();
        mconn1 = c_conn.data();
        mseg1 = c_seg.data();
        msegflag = c_segflag.data();
        mmetric = c_metric.data();
    }
    // Then, on either path, collapse_short_boundary_segments_2d; on the collapse path it runs on
    // that output, so the two renumberings compose (new -> old id).
    {
        // collapse_outside_nodes' node flags, built as create_boundary_flags2 builds old_bcflag:
        // a merge target also carries the segments re-pointed onto it
        uint_vec c_bcflag;
        if (outside_material) {
            c_bcflag.assign(mnode, 0);
            for (int s = 0; s < mseg; ++s)
                for (int k = 0; k < NODES_PER_FACET; ++k)
                    c_bcflag[mseg1[s*NODES_PER_FACET + k]] |= static_cast<uint>(msegflag[s]);
        }
        double_vec s_coord, s_metric;
        int_vec s_conn, s_seg, s_segflag, s_new_to_old_node, s_new_to_old_elem, removed;
        int sn = 0, se = 0, ss = 0;
        // Collapse at hmin, not at the metric floor: the more aggressive collapse perturbed the
        // hausd-constrained surface and produced more bad outputs.
        int n_surf = collapse_short_boundary_segments_2d(mnode, melem, mseg, mcoord,
                         outside_material ? c_bcflag : old_bcflag, mconn1, mseg1, msegflag,
                         outside_material ? c_metric : *var.ntmp, floors.hmin,
                         s_coord, s_conn, s_seg, s_segflag, s_metric,
                         s_new_to_old_node, s_new_to_old_elem, removed, sn, se, ss, verbose);
        if (n_surf > 0) {
            if (verbose)
                std::cout << "      [collapse] boundary segments below hmin: collapsing " << n_surf
                          << " node(s) before MMG (collapse path).\n";
            if (outside_material) {   // old id = c_new_to_old[s_new_to_old[id]]
                for (int &n : s_new_to_old_node) n = c_new_to_old_node[n];
                for (int &e : s_new_to_old_elem) e = c_new_to_old_elem[e];
                for (int &n : removed) n = c_new_to_old_node[n];
            }
            c_coord.swap(s_coord); c_conn.swap(s_conn); c_seg.swap(s_seg);
            c_segflag.swap(s_segflag); c_metric.swap(s_metric);
            c_new_to_old_node.swap(s_new_to_old_node); c_new_to_old_elem.swap(s_new_to_old_elem);
            mnode = sn; melem = se; mseg = ss;
            mcoord = c_coord.data();
            mconn1 = c_conn.data();
            mseg1 = c_seg.data();
            msegflag = c_segflag.data();
            mmetric = c_metric.data();
            for (int n : removed) points_to_delete.push_back(n);   // for RemeshScratch::affected_old_node and R7
            collapse_needed = true;
        }
    }

    // The freeze masks and the gated MMG run: FREEZE / REQUIRED POLICY.
    std::vector<char> flatten_broken =
        detect_flatten_broken(param, affected_old_node, original_coord, qcoord, qconn,
                              old_nnode, old_nelem, points_to_delete);
    std::vector<char> req_node, req_elem, split_node;
    CollapseRemap remap = { &c_new_to_old_node, &c_new_to_old_elem, &points_to_delete };
    const bool adapt = mark_quiet_required(param, var, original_coord, original_connectivity, mnode, melem, mconn1,
                        field_size, flatten_broken, collapse_needed ? &remap : nullptr,
                        req_node, req_elem, split_node);
    const char *rn = req_node.data();
    const char *re = req_elem.data();

    // Optional anisotropic wall metric (nullptr => scalar path). Built from the post-collapse
    // metric/coords handed to MMG; the gate never rescales the metric, so once is valid for all retries.
    double_vec wall_aniso;
    const double *mmetric_aniso = nullptr;
    if (param.mesh.remeshing_option == 13 && param.mesh.mmg_aniso_wall_ratio > 0.0) {
        SideInflowState sis = side_inflow_state(param, var.time / YEAR2SEC, old_nnode,
                                                original_coord, old_bcflag);
        build_wall_anisotropic_metric(param, sis, mnode, mcoord, mmetric, min_dist, wall_aniso);
        mmetric_aniso = wall_aniso.data();
    }

    // Front tracking (option 13): required interface edges at a receiving wall that did not also
    // drift outward (an outward band frees its interface nodes, rule_side_strip, which a required
    // edge would pin). The collapse path drops an edge whose endpoint was collapsed away.
    std::vector<int> iface_edges;
    const int *ie_ptr = nullptr; int n_ie = 0;
    std::vector<double> aug_coord, aug_metric;   // augmented mmg-input mesh (interface pre-subdivision)
    std::vector<int>    aug_conn;                // kept alive through the quality-gate retries below
    if (param.mesh.remeshing_option == 13) {
        SideInflowState sis_ie = side_inflow_state(param, var.time / YEAR2SEC, old_nnode,
                                                   original_coord, old_bcflag);
        uint inflow_bits = 0;
        for (int t = 0; t < NSIDEWALL; ++t)
            if (sis_ie.in[t] && !sis_ie.out[t]) inflow_bits |= SIDEWALL_FLAG[t];
        iface_edges = build_interface_req_edges(var, original_connectivity, old_nnode, old_nelem, inflow_bits);
        if (collapse_needed && !iface_edges.empty()) {
            std::vector<int> old_to_new(old_nnode, -1);
            for (int n = 0; n < mnode; ++n) old_to_new[(*remap.new_to_old_node)[n]] = n;
            std::vector<int> tr; tr.reserve(iface_edges.size());
            for (std::size_t k = 0; k + 1 < iface_edges.size(); k += 2) {
                const int a = old_to_new[iface_edges[k]], b = old_to_new[iface_edges[k+1]];
                if (a >= 0 && b >= 0) { tr.push_back(a); tr.push_back(b); }
            }
            iface_edges.swap(tr);
        }
        // Both paths: every remesh's flatten_x0/x1 stretch a wall-attached edge back out to the
        // wall, so presubdivide_interface_edges splits the over-long ones here. The mesh buffers,
        // the required and SPLIT-node masks and the aniso tensor grow; the MMG input is repointed.
        if (!iface_edges.empty()) {
            const int mnode0 = mnode;
            aug_coord.assign(mcoord, mcoord + (std::size_t)mnode*NDIMS);
            aug_conn.assign(mconn1, mconn1 + (std::size_t)melem*NODES_PER_ELEM);
            aug_metric.assign(mmetric, mmetric + mnode);
            int nn = mnode, ne = melem;
            presubdivide_interface_edges(aug_coord, aug_conn, aug_metric, req_node, req_elem,
                                         iface_edges, nn, ne, nullptr, true, verbose);
            if (nn != mnode0) {
                if (mmetric_aniso) {   // extend the aniso tensor for the new interior nodes (isotropic)
                    for (int i = mnode0; i < nn; ++i) {
                        // h > 0: presubdivide_interface_edges asserts it for every new midpoint
                        const double h = aug_metric[i]; const double inv = 1.0/(h*h);
                        wall_aniso.push_back(inv); wall_aniso.push_back(0.0); wall_aniso.push_back(inv);
                    }
                    mmetric_aniso = wall_aniso.data();
                }
                split_node.resize(nn, 0);   // a new midpoint is no SPLIT element's node
                mnode = nn; melem = ne;
                mcoord = aug_coord.data(); mconn1 = aug_conn.data(); mmetric = aug_metric.data();
                rn = req_node.data(); re = req_elem.data();
            }
        }
        if (!iface_edges.empty()) {
            ie_ptr = iface_edges.data(); n_ie = (int)iface_edges.size() / 2;
            if (verbose)
                std::cout << "      [require] " << n_ie << " material-interface edge(s) handed to "
                         "MMG as required (front tracking of the inflow-band layering).\n";
        }
    }

    MMGInput  mmg_in = { mnode, melem, mseg, mcoord, mconn1, mseg1, msegflag, mmetric, rn, re, false, mmetric_aniso, ie_ptr, n_ie, split_node.data() };
    MMGOutput mmg_out;
    const char *engine = repair_or_adapt_mesh(param, var, adapt || collapse_needed,
                                              collapse_needed ? remap.new_to_old_node : nullptr,
                                              mmg_in, mmg_out, req_node, req_elem);
    // Use the same fold test as check_mesh_tangle() before calling lift_to_unfold().
    auto out_measure = [&](int e, double &m, double &tol) {
        const double *x = mmg_out.coord.data();
        const int *cn = &mmg_out.conn[3*e];
        double maxedge2 = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < i; ++j) {
                const double dx = x[cn[i]*2] - x[cn[j]*2], dz = x[cn[i]*2+1] - x[cn[j]*2+1];
                maxedge2 = std::max(maxedge2, dx*dx + dz*dz);
            }
        m = tri_measure(x, mmg_out.conn.data(), e);
        tol = tangle_rel() * maxedge2;
    };
    if (first_folded_element(mmg_out.nelem, out_measure) >= 0) {
        double max_lift;
        const int nlifted = lift_to_unfold(mcoord, mconn1, mnode, melem, mseg1, mseg, max_lift);
        if (nlifted > 0) {
            std::cout << "      [fold] " << engine << " returned a folded mesh; lifted " << nlifted
                      << " interior node(s) of the inverted input triangle(s), by up to "
                      << max_lift << " m, and re-ran MMG.\n";
            mmg_adapt_quality_gated(param, mmg_in, mmg_out, req_node, req_elem, &var,
                                    collapse_needed ? remap.new_to_old_node : nullptr);
            engine = "MMG";
        }
        else
            std::cout << "      [fold] " << engine << " returned a folded mesh, and "
                      << (nlifted == 0 ? "the input has no inverted triangle"
                                       : "no interior node lift unfolds the input, or the "
                                         "passes ran out") << ".\n";
    }

    load_adapted_mesh(var, mmg_out);
    return engine;
}
#endif  // end of if THREED

} // anonymous namespace


void initialize_elem_size_n(const Variables &var, double_vec &init_elem_size_n)
{
    /* Compute and freeze the initial nodal element size distribution.
     * Called once at step 0 to capture the mesh refinement zones defined
     * in the input file. This frozen field is subsequently interpolated
     * to new nodes during remeshing to prevent refinement zones from
     * diffusing away.
     */
    if (init_elem_size_n.size() > 0) return;

#ifndef ACC
#ifdef GPP1X
    // for Apple clang version 17.0.0
    // future version of clang might fix this problem
    #pragma omp parallel for default(none) shared(var, sizefactor)
#else
    #pragma omp parallel for default(none) shared(var)
#endif
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; e++) {
#ifdef THREED
        double elem_size = portable::cbrt((*var.volume)[e] / sizefactor);
#else
        double elem_size = std::sqrt((*var.volume)[e] / sizefactor);
#endif
        (*var.etmp)[e] = elem_size * (*var.volume)[e];
    }

    // The node loop below divides by var.volume_n, which compute_mass fills (a call before
    // compute_mass gives +inf sizes;
    // the size test also catches a fill from a smaller nnode). compute_mass leaves its node kernel
    // async: without the wait this host read sees the pre-kernel zeros.
    #pragma acc wait
    if (var.volume_n->size() != std::size_t(var.nnode) || (*var.volume_n)[0] <= 0.)
        die(EXIT_INTERNAL_ASSERT, "initialize_elem_size_n ran before compute_mass filled volume_n.");

    init_elem_size_n.resize(var.nnode);
    std::fill_n(init_elem_size_n.begin(), var.nnode, 0);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, init_elem_size_n)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; n++) {
        const int npatch = var.support.size(n);
        const int* patch = var.support.patch(n);
        for (int i=0; i<npatch; ++i)
            init_elem_size_n[n] += (*var.etmp)[patch[i]];
        init_elem_size_n[n] /= (*var.volume_n)[n];
    }
}


int bad_mesh_quality(const Param &param, const Variables &var, int &index, double &min_quality)
{
#ifdef USEMPI
    if (var.mpi) var.mpi->geometry(var);
#endif
    PROFILE_RANGE(__FUNCTION__);
    /* Check the quality of the mesh, return 0 if the mesh quality (by several
     * measures) is good. Non-zero returned values indicate --
     * 1: an element has bad quality (too acute / narrow / flat).
     * 2: a bottom node has moved too far away from the flat bottom.
     * 3: an element is smaller than (mesh.smallest_size * [volume of a equilateral triangle/tetrahedron
     *    of side = mesh.resolution]).
     */

    // check tiny elements
    double smallest_vol = refine_floors(param.mesh).smallest_vol;
    // Device scans (a host loop would pull volume/coord/bcflag off the device on every quality
    // check); each reports the FIRST offender = the minimum index.
    int tiny = INT_MAX;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, smallest_vol) reduction(min:tiny)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:tiny) async
    for (int e=0; e<var.nelem; e++)
        if ((*var.volume)[e] < smallest_vol && e < tiny) tiny = e;
    #pragma acc wait
    if (tiny < INT_MAX) {
        {
            const int e = tiny;
            index = e;
            // report location + the nodes' boundary flags, so a chronic re-trigger spot
            // is identifiable (interior vs which boundary it is pinned to)
            double cent[NDIMS] = {0.};
            ConstConnAccessor conn = (*var.connectivity)[e];
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                for (int d = 0; d < NDIMS; ++d)
                    cent[d] += (*var.coord)[conn[k]][d] / NODES_PER_ELEM;
            std::cout << "    The size of element #" << index << " is too small at (";
            for (int d = 0; d < NDIMS; ++d)
                std::cout << (d ? ", " : "") << cent[d];
            std::cout << "), node bcflags:";
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                std::cout << ' ' << (*var.bcflag)[conn[k]];
            std::cout << ".\n";
            return 3;
        }
    }

    // check if any bottom node is too far away from the bottom depth
    if (param.mesh.remeshing_option == 1 ||
        param.mesh.remeshing_option == 13) {
        double bottom = - param.mesh.zlength;
        double dist = param.mesh.max_boundary_distortion * param.mesh.resolution;
        int far = INT_MAX;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, bottom, dist) reduction(min:far)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:far) async
        for (int i=0; i<var.nnode; ++i) {
            if (is_bottom((*var.bcflag)[i]) && i < far) {
                double z = (*var.coord)[i][NDIMS-1];
                if (std::fabs(z - bottom) > dist) far = i;
            }
        }
        #pragma acc wait
        if (far < INT_MAX) {
            {
                const int i = far;
                {
                    double z = (*var.coord)[i][NDIMS-1];
                    index = i;
                    std::cout << "    Node #" << i << " is too far from the bottom: z = " << z
                              << " (plane z = " << bottom << ", limit +-" << dist << ")\n";
                    return 2;
                }
            }
        }
    }
    // check if any side node is too far away from the side
    if (param.mesh.remeshing_option == 13) {
        index = -1;
        double dist = param.mesh.max_boundary_distortion * param.mesh.resolution;
        double xlen = param.mesh.xlength;
#ifdef THREED
        double ylen = param.mesh.ylength;
#endif
        int side = INT_MAX;
#ifndef ACC
#ifdef THREED
        #pragma omp parallel for default(none) shared(var, dist, xlen, ylen) reduction(min:side)
#else
        #pragma omp parallel for default(none) shared(var, dist, xlen) reduction(min:side)
#endif
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:side) async
        for (int i=0; i<var.nnode; ++i) {
            if (i >= side) continue;
            const uint f = (*var.bcflag)[i];
            bool bad = false;
            if (is_x0(f))      bad = std::fabs((*var.coord)[i][0]) > dist;
            else if (is_x1(f)) bad = std::fabs((*var.coord)[i][0] - xlen) > dist;
#ifdef THREED
            else if (is_y0(f)) bad = std::fabs((*var.coord)[i][1]) > dist;
            else if (is_y1(f)) bad = std::fabs((*var.coord)[i][1] - ylen) > dist;
#endif
            if (bad) side = i;
        }
        #pragma acc wait
        for (int i = side; i < var.nnode && i == side; ++i) {   // at most the one offender
            if (is_x0((*var.bcflag)[i])) {
                double x = (*var.coord)[i][0];
                if (std::fabs(x) > dist) {
                    index = i;
                    std::cout << "    Node #" << i << " is too far from the x0 side: x = " << x
                              << " (plane x = 0, limit +-" << dist << ")\n";
                }
            } else if (is_x1((*var.bcflag)[i])) {
                double x = (*var.coord)[i][0];
                if (std::fabs(x - param.mesh.xlength) > dist) {
                    index = i;
                    std::cout << "    Node #" << i << " is too far from the x1 side: x = " << x
                              << " (plane x = " << param.mesh.xlength << ", limit +-" << dist << ")\n";
                }
#ifdef THREED
            } else if (is_y0((*var.bcflag)[i])) {
                double y = (*var.coord)[i][1];
                if (std::fabs(y) > dist) {
                    index = i;
                    std::cout << "    Node #" << i << " is too far from the y0 side: y = " << y
                              << " (plane y = 0, limit +-" << dist << ")\n";
                }
            } else if (is_y1((*var.bcflag)[i])) {
                double y = (*var.coord)[i][1];
                if (std::fabs(y - param.mesh.ylength) > dist) {
                    index = i;
                    std::cout << "    Node #" << i << " is too far from the y1 side: y = " << y
                              << " (plane y = " << param.mesh.ylength << ", limit +-" << dist << ")\n";
                }
#endif
            }
            if (index >= 0) break;
        }
        if (index >= 0) {
            return 2;
        }
    }

    // check element distortion
    int worst_elem;
    double q = worst_elem_quality(*var.coord, *var.connectivity,
                                  *var.volume, worst_elem);
#ifdef THREED
    // normalizing q so that its magnitude is about the same in 2D and 3D
    q = portable::pow(q, 1.0/3);
#endif
    min_quality = q;
    if (q < param.mesh.min_quality) {
        index = worst_elem;
        // same format as the too-small trigger above: centroid + the nodes' boundary flags
        double cent[NDIMS] = {0.};
        ConstConnAccessor conn = (*var.connectivity)[worst_elem];
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            for (int d = 0; d < NDIMS; ++d)
                cent[d] += (*var.coord)[conn[k]][d] / NODES_PER_ELEM;
        std::cout << "    The quality of element #" << worst_elem << " is too low (" << q
                  << ") at (";
        for (int d = 0; d < NDIMS; ++d)
            std::cout << (d ? ", " : "") << cent[d];
        std::cout << "), node bcflags:";
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            std::cout << ' ' << (*var.bcflag)[conn[k]];
        std::cout << ".\n";
        return 1;
    }
    return 0;
}

static double tangle_orient2d(const double *a, const double *b, const double *c)
{
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
}

// Fail-fast guard against a TANGLED mesh, a self-collapsed free surface no remesh can repair: (1) a
// FOLDED element, signed measure opposite to the mesh's dominant sign (only after a uniform mesher:
// Triangle/TetGen orient every element alike, and MMG reorients an inverted one); (2, 2D only) two
// boundary segments that share no node and cross, which MMG does not split. Prints the offending
// geometry and dies with the mesh error code; `when` labels the call site.
void check_mesh_tangle(const char *when, const array_t &coord, const conn_t &connectivity,
                       int nelem, const segment_t &segment, const segflag_t &segflag, int nseg)
{
    // Signed measure of element e (2x area in 2D / 6x volume in 3D) and its tolerance.
    const double REL = tangle_rel();
    auto elem_measure = [&](int e, double &m, double &tol) {
        const auto &cn = connectivity[e];
        double maxedge2 = 0.0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int j = 0; j < i; ++j) {
                double d2 = 0.0;
                for (int k = 0; k < NDIMS; ++k) { double dd = coord[cn[i]][k] - coord[cn[j]][k]; d2 += dd*dd; }
                if (d2 > maxedge2) maxedge2 = d2;
            }
#ifdef THREED
        double bx=coord[cn[1]][0]-coord[cn[0]][0], by=coord[cn[1]][1]-coord[cn[0]][1], bz=coord[cn[1]][2]-coord[cn[0]][2];
        double cx=coord[cn[2]][0]-coord[cn[0]][0], cy=coord[cn[2]][1]-coord[cn[0]][1], cz=coord[cn[2]][2]-coord[cn[0]][2];
        double dx=coord[cn[3]][0]-coord[cn[0]][0], dy=coord[cn[3]][1]-coord[cn[0]][1], dz=coord[cn[3]][2]-coord[cn[0]][2];
        m = bx*(cy*dz-cz*dy) - by*(cx*dz-cz*dx) + bz*(cx*dy-cy*dx);
        tol = REL * maxedge2 * std::sqrt(maxedge2);   // measure ~ length^3
#else
        double ax=coord[cn[0]][0], ay=coord[cn[0]][1];
        m = (coord[cn[1]][0]-ax)*(coord[cn[2]][1]-ay) - (coord[cn[2]][0]-ax)*(coord[cn[1]][1]-ay);
        tol = REL * maxedge2;                          // measure ~ length^2
#endif
    };

    // (1) folded element -- opposite orientation to the mesh's dominant sign.
    {
        const int e = first_folded_element(nelem, elem_measure);
        if (e >= 0) {
            double m, tol; elem_measure(e, m, tol);
            const auto &cn = connectivity[e];
            std::ostringstream nodes;
            for (int k=0;k<NODES_PER_ELEM;++k) {
                nodes << " (";
                for (int dd=0; dd<NDIMS; ++dd) nodes << coord[cn[k]][dd] << (dd<NDIMS-1?",":"");
                nodes << ")";
            }
            die_error(EXIT_MESH_QUALITY, "tangled mesh (", when, "): element #", e,
                      " is folded (signed measure = ", m, ", opposite the mesh's orientation). nodes",
                      nodes.str(), "\n       The mesh has folded over itself (typically a self-collapsed"
                      " free surface) and can no longer be repaired by remeshing. Stopping.");
        }
    }

#ifndef THREED
    // (2) self-intersecting boundary (2D), O(nseg^2), remesh time only. Read coords through the
    // Array2D accessor (SoA: components are not adjacent). A per-segment tolerance requires each
    // endpoint clearly on one side, so exact collinearity is never a crossing.
    auto pt = [&](int n, double p[2]) { p[0] = coord[n][0]; p[1] = coord[n][1]; };
    auto seg_len2 = [&](const double p[2], const double q[2]) {
        double dx=q[0]-p[0], dy=q[1]-p[1]; return dx*dx+dy*dy;
    };
    for (int s = 0; s < nseg; ++s) {
        const int a0 = segment[s][0], a1 = segment[s][1];
        double p1[2], p2[2]; pt(a0, p1); pt(a1, p2);
        const double tolA = REL * seg_len2(p1, p2);   // scale of orient() about segment A
        for (int t = s + 1; t < nseg; ++t) {
            const int b0 = segment[t][0], b1 = segment[t][1];
            if (a0==b0 || a0==b1 || a1==b0 || a1==b1) continue;   // share a node -> not a crossing
            double p3[2], p4[2]; pt(b0, p3); pt(b1, p4);
            const double tolB = REL * seg_len2(p3, p4);
            double d1 = tangle_orient2d(p3, p4, p1);   // p1,p2 sides of segment B
            double d2 = tangle_orient2d(p3, p4, p2);
            double d3 = tangle_orient2d(p1, p2, p3);   // p3,p4 sides of segment A
            double d4 = tangle_orient2d(p1, p2, p4);
            bool oppB = (d1 >  tolB && d2 < -tolB) || (d1 < -tolB && d2 >  tolB);
            bool oppA = (d3 >  tolA && d4 < -tolA) || (d3 < -tolA && d4 >  tolA);
            if (oppA && oppB) {
                die_error(EXIT_MESH_QUALITY, "tangled mesh (", when, "): boundary segments #", s,
                          " [flag ", segflag[s][0], "] (", p1[0], ",", p1[1], ")-(", p2[0], ",",
                          p2[1], ") and #", t, " [flag ", segflag[t][0], "] (", p3[0], ",", p3[1],
                          ")-(", p4[0], ",", p4[1],
                          ") cross.\n       The boundary has crossed itself; the mesh can no "
                             "longer be repaired by remeshing. Stopping.");
            }
        }
    }
#endif
}

// Top point of restored side wall t (SIDEWALL_* order): the highest z of its nodes, or
// -numeric_limits<double>::max() for a wall without nodes. A device reduction, async so that it
// runs after the pending kernels: update_mesh calls it every step, and a host scan would migrate
// coord and bcflag each time. max is order-independent.
double side_wall_top_z(const Variables &var, int t)
{
    uint flag = SIDEWALL_FLAG[t];
    double top_z = -std::numeric_limits<double>::max();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(flag) reduction(max:top_z)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(flag) reduction(max:top_z) async
    for (int n = 0; n < var.nnode; ++n) {
        if (!((*var.bcflag)[n] & flag)) continue;
        const double z = (*var.coord)[n][NDIMS-1];
        if (z > top_z) top_z = z;
    }
    #pragma acc wait
    return top_z;
}

// Record var.side_profile[t] (SideProfile) for each restored wall in side_bits. Called at run start
// for the walls with an inflow vbc (dynearthsol.cxx) and by prepare_side_inflow() when
// a wall starts receiving.
void detect_side_profile(const Param& param, Variables& var, uint side_bits)
{
    #pragma acc wait   // init_elem_size_n, temperature and coord0 come from async kernels
    for (int si = 0; si < NSIDEWALL; ++si) {
        if (!(side_bits & SIDEWALL_FLAG[si])) continue;   // only the requested (incoming) sides
        const uint F = SIDEWALL_FLAG[si];
        SideProfile &prof = var.side_profile[si];
        prof.clear_column();   // a re-detection continues the wall's entry reference

        // top point of this side = highest node on the wall (clear_column reset top_rise to 0)
        const double top_z = side_wall_top_z(var, si);

        // wall nodes sorted top -> bottom (ties -- a constant-depth row in 3D -- broken by
        // the remaining coordinates for a deterministic order)
        std::vector<int> wnode;
        for (int n = 0; n < var.nnode; ++n)
            if ((*var.bcflag)[n] & F)
                wnode.push_back(n);
        if (wnode.size() < 2) continue;
        std::sort(wnode.begin(), wnode.end(), [&](int a, int b) {
            double da = top_z - (*var.coord)[a][NDIMS-1];
            double db = top_z - (*var.coord)[b][NDIMS-1];
            if (da != db) return da < db;
            for (int d = 0; d < NDIMS-1; ++d)
                if ((*var.coord)[a][d] != (*var.coord)[b][d])
                    return (*var.coord)[a][d] < (*var.coord)[b][d];
            return a < b;
        });

        // wall elements (see SideProfile), ascending; e2l maps global -> local profile index
        std::vector<int> welem;
#ifdef THREED
        for (const auto &ef : *var.bfacets[SIDEWALL_BDRY[si]])
            welem.push_back(ef.first);
#else
        for (int n : wnode) {
            const int npatch = var.support.size(n);
            const int* patch = var.support.patch(n);
            for (int k = 0; k < npatch; ++k)
                welem.push_back(patch[k]);
        }
#endif
        std::sort(welem.begin(), welem.end());
        welem.erase(std::unique(welem.begin(), welem.end()), welem.end());
        std::map<int,int> e2l;
        for (std::size_t le = 0; le < welem.size(); ++le)
            e2l[welem[le]] = static_cast<int>(le);

#ifndef THREED
        prof.node_support_idx.push_back(0);
#endif
        for (int n : wnode) {
            prof.node_reldepth.push_back(top_z - (*var.coord)[n][NDIMS-1]);
            prof.node_coord0_z.push_back((*var.coord0)[n][NDIMS-1]);
            prof.node_temperature.push_back((*var.temperature)[n]);
            prof.node_init_elem_size.push_back((*var.init_elem_size_n)[n]);
#ifdef THREED
            prof.node_strike.push_back(side_wall_strike((*var.coord)[n], si));
#else
            const int npatch = var.support.size(n);
            const int* patch = var.support.patch(n);
            for (int k = 0; k < npatch; ++k)
                prof.node_support_arr.push_back(e2l[patch[k]]);
            prof.node_support_idx.push_back(static_cast<int>(prof.node_support_arr.size()));
#endif
        }
#ifdef THREED
        // the wall face's triangulation
        {
            int_vec n2l(var.nnode, -1);
            for (std::size_t k = 0; k < wnode.size(); ++k) n2l[wnode[k]] = static_cast<int>(k);
            for (const auto &ef : *var.bfacets[SIDEWALL_BDRY[si]]) {
                ConstConnAccessor conn = (*var.connectivity)[ef.first];
                for (int k = 0; k < NODES_PER_FACET; ++k) {
                    const int l = n2l[conn[NODE_OF_FACET[ef.second][k]]];
                    if (l < 0)
                        die(EXIT_INTERNAL_ASSERT,
                            "detect_side_profile: a wall facet node lacks the wall flag");
                    prof.facet_node.push_back(l);
                }
                prof.facet_elem.push_back(e2l[ef.first]);
            }
        }
#endif
        // per wall element: dominant marker material and radiogenic source
        std::vector<std::pair<double,int>> col;   // (centroid depth, material) for the log
        for (int e : welem) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double cz = 0;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                cz += (*var.coord)[conn[i]][NDIMS-1];
            cz /= NODES_PER_ELEM;
#ifndef THREED
            prof.elem_reldepth.push_back(top_z - cz);
#endif
            const int mt = dominant_material(var, e);
            prof.elem_mattype.push_back(mt);
            prof.elem_radiogenic_source.push_back((*var.radiogenic_source)[e]);
            col.emplace_back(top_z - cz, mt);
        }
        side_profile_index_elems(prof);

        // log the layering top -> bottom (3D: over the whole face), consecutive repeats collapsed
        std::sort(col.begin(), col.end());
        std::cout << "  Incoming profile at side " << SIDEWALL_NAME[si]
                  << " (top z=" << top_z << "): " << prof.nnode() << " nodes, "
                  << prof.nelem() << " elements, T "
                  << prof.node_temperature.front() << " -> "
                  << prof.node_temperature.back() << ", mattype";
        for (std::size_t i = 0; i < col.size(); ++i)
            if (i == 0 || col[i].second != col[i-1].second)
                std::cout << " " << col[i].second;
        std::cout << "\n";
    }
}


namespace {

// A point (s, rel) located on a recorded SideProfile by side_profile_locate (s and rel: see
// remeshing.hpp). 2D: linear between the wall nodes bracketing rel, clamped at the ends; the
// element is the one between the nodes bracketing the clamped rel. 3D: barycentric in the wall
// facet containing (s, rel) in the (along-strike, depth) plane; a point off the face (a deposit
// included) takes the nearest facet, the point clamped onto it.
struct SideProfileAt {
    int    node[NODES_PER_FACET];   // profile nodes: 2D the bracketing pair, 3D the facet's
    double w[NODES_PER_FACET];      // their weights (2D: w[1] = fraction toward node[1])
    int    elem;                    // local profile element
};

#ifdef THREED
// Cell of coordinate x along one axis of a side profile's facet grid (n cells of size dx from x0),
// clamped to the grid.
int side_profile_cell(double x, double x0, double dx, int n)
{
    return static_cast<int>(std::clamp((x - x0) / dx, 0., n - 1.));
}

// Twice the signed area of wall facet f in the (along-strike, depth) plane.
double side_profile_facet_area2(const SideProfile &p, int f)
{
    const int *fn = &p.facet_node[f * NODES_PER_FACET];
    const double_vec &s = p.node_strike, &r = p.node_reldepth;
    return (s[fn[1]] - s[fn[0]]) * (r[fn[2]] - r[fn[0]])
         - (s[fn[2]] - s[fn[0]]) * (r[fn[1]] - r[fn[0]]);
}

// Squared distance from (qs, qr) to wall facet f in the (along-strike, depth) plane; w gets the
// barycentric weights of the facet point nearest to it (the point itself when inside).
double side_profile_facet_closest(const SideProfile &p, int f, double qs, double qr,
                                  double w[NODES_PER_FACET])
{
    const int *fn = &p.facet_node[f * NODES_PER_FACET];
    double s[NODES_PER_FACET], r[NODES_PER_FACET];
    for (int k = 0; k < NODES_PER_FACET; ++k) {
        s[k] = p.node_strike[fn[k]];
        r[k] = p.node_reldepth[fn[k]];
    }
    const double a = side_profile_facet_area2(p, f);   // != 0 (side_profile_index_elems)
    bool inside = true;
    for (int k = 0; k < NODES_PER_FACET; ++k) {
        const int i = (k + 1) % NODES_PER_FACET, j = (k + 2) % NODES_PER_FACET;
        w[k] = ((s[i] - qs) * (r[j] - qr) - (s[j] - qs) * (r[i] - qr)) / a;
        inside = inside && w[k] >= 0.;
    }
    if (inside) return 0.;
    // outside: the nearest point on the edges
    double best = -1.;
    for (int i = 0; i < NODES_PER_FACET; ++i) {
        const int j = (i + 1) % NODES_PER_FACET, o = (i + 2) % NODES_PER_FACET;
        const double es = s[j] - s[i], er = r[j] - r[i];
        const double t = std::clamp(((qs - s[i]) * es + (qr - r[i]) * er) / (es * es + er * er),
                                    0., 1.);
        const double ds = s[i] + t * es - qs, dr = r[i] + t * er - qr;
        const double d2 = ds * ds + dr * dr;
        if (best < 0. || d2 < best) {
            best = d2;
            w[i] = 1. - t;
            w[j] = t;
            w[o] = 0.;
        }
    }
    return best;
}

// Depth range [rmin, rmax] where the vertical line at along-strike s crosses wall facet f; false
// if it misses the facet.
bool side_profile_facet_depths_at(const SideProfile &p, int f, double s,
                                  double &rmin, double &rmax)
{
    const int *fn = &p.facet_node[f * NODES_PER_FACET];
    bool hit = false;
    for (int k = 0; k < NODES_PER_FACET; ++k) {
        const int a = fn[k], b = fn[(k + 1) % NODES_PER_FACET];
        const double sa = p.node_strike[a], sb = p.node_strike[b];
        if (s < std::min(sa, sb) || s > std::max(sa, sb)) continue;
        const double ra = p.node_reldepth[a], rb = p.node_reldepth[b];
        // the edge's depths at s: both ends where it runs along the line
        const double r0 = (sa == sb) ? ra : ra + (s - sa) / (sb - sa) * (rb - ra);
        const double r1 = (sa == sb) ? rb : r0;
        if (!hit) { rmin = r0; rmax = r0; hit = true; }
        rmin = std::min({rmin, r0, r1});
        rmax = std::max({rmax, r0, r1});
    }
    return hit;
}

void side_profile_locate(const SideProfile &p, double s, double rel, SideProfileAt &at)
{
    // the grid exists exactly when a column is recorded (side_profile_index_elems)
    if (p.grid_idx.empty())
        die(EXIT_INTERNAL_ASSERT, "side_profile_locate: profile without a recorded column");
    if (std::isnan(s) || std::isnan(rel))
        die(EXIT_RUNTIME_NAN, "side_profile_locate: NaN query point");
    // The nearest facet, lowest index on a tie, searched over rings of grid cells around the cell
    // of the query clamped into the grid box. A facet outside the rings searched lies in cells
    // beyond them, at least ring * hmin from the clamped query; the clamp is the projection onto
    // the box, which holds every facet, so that facet's squared distance to the query is at least
    // off2 + (ring * hmin)^2. A query on a facet finds every facet containing it in its own cell.
    const double cs = std::clamp(s, p.grid_s0, p.grid_s1);
    const double cr = std::clamp(rel, p.grid_r0, p.grid_r1);
    const double off2 = (s - cs) * (s - cs) + (rel - cr) * (rel - cr);
    const int ci = side_profile_cell(cs, p.grid_s0, p.grid_ds, p.grid_ns);
    const int cj = side_profile_cell(cr, p.grid_r0, p.grid_dr, p.grid_nr);
    const double hmin = std::min(p.grid_ds, p.grid_dr);
    int best = -1;
    double best_d2 = 0., w[NODES_PER_FACET];
    for (int ring = 0; ; ++ring) {
        for (int j = std::max(cj - ring, 0); j <= std::min(cj + ring, p.grid_nr - 1); ++j)
            for (int i = std::max(ci - ring, 0); i <= std::min(ci + ring, p.grid_ns - 1); ++i) {
                if (std::max(std::abs(i - ci), std::abs(j - cj)) != ring) continue;   // inner ring
                const int c = i + p.grid_ns * j;
                for (int k = p.grid_idx[c]; k < p.grid_idx[c+1]; ++k) {
                    const int f = p.grid_arr[k];
                    const double d2 = side_profile_facet_closest(p, f, s, rel, w);
                    if (best < 0 || d2 < best_d2 || (d2 == best_d2 && f < best)) {
                        best = f;
                        best_d2 = d2;
                        for (int m = 0; m < NODES_PER_FACET; ++m) at.w[m] = w[m];
                    }
                }
            }
        if (best >= 0 && (best_d2 == 0. || best_d2 < off2 + (ring * hmin) * (ring * hmin)))
            break;
        if (ring >= std::max(p.grid_ns, p.grid_nr)) break;   // every cell searched
    }
    // Every facet is in a cell and a recorded face has one (side_profile_index_elems), so only a
    // NaN query finds none: under -ffinite-math-only the std::isnan test above is folded away.
    if (best < 0)
        die(EXIT_RUNTIME_NAN, "side_profile_locate: no wall facet found for the query point");
    for (int m = 0; m < NODES_PER_FACET; ++m)
        at.node[m] = p.facet_node[best * NODES_PER_FACET + m];
    at.elem = p.facet_elem[best];
}
#else
// s is unused: a 2D wall is a line.
void side_profile_locate(const SideProfile &p, [[maybe_unused]] double s, double rel,
                         SideProfileAt &at)
{
    if (p.empty())
        die(EXIT_INTERNAL_ASSERT, "side_profile_locate: profile without a recorded column");
    if (std::isnan(rel)) die(EXIT_RUNTIME_NAN, "side_profile_locate: NaN query depth");
    const double_vec &d = p.node_reldepth;
    if (rel <= d.front()) {
        at.node[0] = at.node[1] = 0;
        at.w[1] = 0.;
    } else if (rel >= d.back()) {
        at.node[0] = at.node[1] = p.nnode() - 1;
        at.w[1] = 0.;
    } else {
        // d[i-1] <= rel < d[i]
        const int i = std::upper_bound(d.begin(), d.end(), rel) - d.begin();
        at.node[0] = i - 1;
        at.node[1] = i;
        at.w[1] = (rel - d[i-1]) / (d[i] - d[i-1]);
    }
    at.w[0] = 1. - at.w[1];
    // element: consecutive wall nodes are joined by a wall edge, so they share exactly its element
    const double r = std::clamp(rel, d.front(), d.back());
    std::size_t i = std::upper_bound(d.begin(), d.end(), r) - d.begin();   // >= 1: r >= d.front()
    if (i == d.size()) --i;                 // r == d.back()
    int nshared = 0;
    for (int a = p.node_support_idx[i-1]; a < p.node_support_idx[i]; ++a)
        for (int b = p.node_support_idx[i]; b < p.node_support_idx[i+1]; ++b)
            if (p.node_support_arr[a] == p.node_support_arr[b]) {
                at.elem = p.node_support_arr[a];
                ++nshared;
            }
    if (nshared != 1)
        die(EXIT_INTERNAL_ASSERT,
            "side_profile_locate: consecutive wall nodes do not share exactly one element");
}
#endif

// Nodal value at a located point; v holds one value per profile node (node_temperature,
// node_coord0_z, node_init_elem_size).
double side_profile_value(const SideProfileAt &at, const double_vec &v)
{
#ifdef THREED
    double x = 0.;
    for (int k = 0; k < NODES_PER_FACET; ++k)
        x += at.w[k] * v[at.node[k]];
    return x;
#else
    // this form returns a clamped end's value exactly
    return v[at.node[0]] + at.w[1] * (v[at.node[1]] - v[at.node[0]]);
#endif
}

} // anonymous namespace

int side_profile_mattype_at(const SideProfile &p, double s, double rel)
{
    SideProfileAt at;
    side_profile_locate(p, s, rel, at);
    return p.elem_mattype[at.elem];
}

// Marks the materials at both ends and all inside the window, so a layer thinner than the
// window is not missed. 2D: the material of each wall-node interval (its element's centroid can
// lie outside the window) and of each recorded centroid in the window. 3D: the material of each
// facet that the vertical segment at s crosses in the window.
void side_profile_mattypes_within(const SideProfile &p, double s, double lo, double hi,
                                  std::vector<char> &in_win)
{
    in_win[side_profile_mattype_at(p, s, lo)] = 1;
    in_win[side_profile_mattype_at(p, s, hi)] = 1;
#ifdef THREED
    // a segment off the face crosses no facet
    if (s < p.grid_s0 || s > p.grid_s1 || hi < p.grid_r0 || lo > p.grid_r1) return;
    const int i = side_profile_cell(s, p.grid_s0, p.grid_ds, p.grid_ns);
    const int j0 = side_profile_cell(std::max(lo, p.grid_r0), p.grid_r0, p.grid_dr, p.grid_nr);
    const int j1 = side_profile_cell(std::min(hi, p.grid_r1), p.grid_r0, p.grid_dr, p.grid_nr);
    for (int j = j0; j <= j1; ++j) {
        const int c = i + p.grid_ns * j;
        for (int k = p.grid_idx[c]; k < p.grid_idx[c+1]; ++k) {
            const int f = p.grid_arr[k];
            double rmin, rmax;
            if (side_profile_facet_depths_at(p, f, s, rmin, rmax) && rmax >= lo && rmin <= hi)
                in_win[p.elem_mattype[p.facet_elem[f]]] = 1;
        }
    }
#else
    const double_vec &d = p.node_reldepth;   // ascending
    for (std::size_t k = std::lower_bound(d.begin(), d.end(), lo) - d.begin();
         k + 1 < d.size() && d[k+1] <= hi; ++k)
        in_win[side_profile_mattype_at(p, s, 0.5 * (d[k] + d[k+1]))] = 1;
    const double_vec &ed = p.elem_reldepth;
    const int_vec &by_depth = p.elem_by_depth;
    if (by_depth.size() != ed.size())
        die(EXIT_INTERNAL_ASSERT, "side_profile_mattypes_within: elem_by_depth not built");
    auto it = std::lower_bound(by_depth.begin(), by_depth.end(), lo,
                               [&ed](int c, double v) { return ed[c] < v; });
    for (; it != by_depth.end() && ed[*it] <= hi; ++it)
        in_win[p.elem_mattype[*it]] = 1;
#endif
}

void side_profile_index_elems(SideProfile &p)
{
#ifdef THREED
    const int nf = p.nfacet();
    if (nf == 0) die(EXIT_INTERNAL_ASSERT, "side_profile_index_elems: wall face without facets");
    const double_vec &s = p.node_strike, &r = p.node_reldepth;
    for (int i = 0; i < p.nnode(); ++i)   // the cell indices need comparable coordinates
        if (std::isnan(s[i]) || std::isnan(r[i]))
            die(EXIT_RUNTIME_NAN, "side_profile_index_elems: NaN wall-node coordinate");
    for (int f = 0; f < nf; ++f)   // the barycentric weights divide by it
        if (!(std::fabs(side_profile_facet_area2(p, f)) > 0.))
            die(EXIT_INTERNAL_ASSERT, "side_profile_index_elems: wall facet without area in the "
                "(along-strike, depth) plane");
    p.grid_s0 = *std::min_element(s.begin(), s.end());
    p.grid_s1 = *std::max_element(s.begin(), s.end());
    p.grid_r0 = *std::min_element(r.begin(), r.end());
    p.grid_r1 = *std::max_element(r.begin(), r.end());
    // About one facet per cell, a sizing choice: a lookup then tests the facets of a few cells.
    // ls, lr > 0: the facets have area.
    const double ls = p.grid_s1 - p.grid_s0, lr = p.grid_r1 - p.grid_r0;
    const double h = std::sqrt(ls * lr / nf);
    p.grid_ns = std::max(1, static_cast<int>(std::ceil(ls / h)));
    p.grid_nr = std::max(1, static_cast<int>(std::ceil(lr / h)));
    p.grid_ds = ls / p.grid_ns;
    p.grid_dr = lr / p.grid_nr;
    // CSR of the facets whose bounding box meets each cell, ascending per cell
    int_vec box(4 * nf);   // per facet: its first and last cell along s, then along depth
    for (int f = 0; f < nf; ++f) {
        const int *fn = &p.facet_node[f * NODES_PER_FACET];
        double smin = s[fn[0]], smax = smin, rmin = r[fn[0]], rmax = rmin;
        for (int k = 1; k < NODES_PER_FACET; ++k) {
            smin = std::min(smin, s[fn[k]]);
            smax = std::max(smax, s[fn[k]]);
            rmin = std::min(rmin, r[fn[k]]);
            rmax = std::max(rmax, r[fn[k]]);
        }
        box[4*f]   = side_profile_cell(smin, p.grid_s0, p.grid_ds, p.grid_ns);
        box[4*f+1] = side_profile_cell(smax, p.grid_s0, p.grid_ds, p.grid_ns);
        box[4*f+2] = side_profile_cell(rmin, p.grid_r0, p.grid_dr, p.grid_nr);
        box[4*f+3] = side_profile_cell(rmax, p.grid_r0, p.grid_dr, p.grid_nr);
    }
    p.grid_idx.assign(p.grid_ns * p.grid_nr + 1, 0);
    for (int f = 0; f < nf; ++f)
        for (int j = box[4*f+2]; j <= box[4*f+3]; ++j)
            for (int i = box[4*f]; i <= box[4*f+1]; ++i)
                ++p.grid_idx[i + p.grid_ns * j + 1];
    for (std::size_t c = 1; c < p.grid_idx.size(); ++c)
        p.grid_idx[c] += p.grid_idx[c-1];
    p.grid_arr.resize(p.grid_idx.back());
    int_vec next(p.grid_idx.begin(), p.grid_idx.end() - 1);
    for (int f = 0; f < nf; ++f)
        for (int j = box[4*f+2]; j <= box[4*f+3]; ++j)
            for (int i = box[4*f]; i <= box[4*f+1]; ++i)
                p.grid_arr[next[i + p.grid_ns * j]++] = f;
#else
    const double_vec &ed = p.elem_reldepth;
    for (double x : ed)   // the order needs comparable depths: with a NaN std::sort is undefined
        if (std::isnan(x)) die(EXIT_RUNTIME_NAN, "side_profile_index_elems: NaN element depth");
    p.elem_by_depth.resize(ed.size());
    std::iota(p.elem_by_depth.begin(), p.elem_by_depth.end(), 0);
    std::sort(p.elem_by_depth.begin(), p.elem_by_depth.end(), [&ed](int a, int b) {
        return ed[a] < ed[b] || (ed[a] == ed[b] && a < b);
    });
#endif
}

bool legacy_bottom_temperature(const Param &param)
{
    return (param.mesh.remeshing_option == 1 || param.mesh.remeshing_option == 13) &&
        (!param.mesh.conservative_temperature_remap || !std::isfinite(param.mesh.remesh_bottom_temperature)) &&
        param.bc.tbc[iboundz0] == 0 && param.ic.temperature_option != 4 && param.ic.temperature_option != 5;
}

namespace {

// The node of n's element patch (var.support) nearest n over the first nd coordinates, among
// those use(p) accepts, n itself never; -1 if use accepts none.
template <class Use>
int nearest_patch_node(const Variables &var, int n, int nd, Use use)
{
    int m = -1;
    double best = std::numeric_limits<double>::max();
    const int npatch = var.support.size(n);
    const int *patch = var.support.patch(n);
    for (int k = 0; k < npatch; ++k) {
        ConstConnAccessor conn = (*var.connectivity)[patch[k]];
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            const int p = conn[j];
            if (p == n || !use(p)) continue;
            double d2 = 0;
            for (int d = 0; d < nd; ++d) {
                const double dd = (*var.coord)[p][d] - (*var.coord)[n][d];
                d2 += dd*dd;
            }
            if (d2 < best) { best = d2; m = p; }
        }
    }
    return m;
}

struct InflowCounts {
    int nodes = 0, elements = 0;
    int strike = 0, restored_strike = 0;
    int top = 0, restored_top = 0, bottom = 0, restored_bottom = 0, other = 0;
};

void restore_inflow_profiles(const Param &param, Variables &var, const SideInflowState &sis,
                             const std::vector<char> &node_outside, AveragedFields *averages,
                             std::vector<char> &node_done, InflowCounts &counts)
{
    // in-band tolerance = the flatten_* deletion distance (min_dist)
    const double tol = refine_floors(param.mesh).min_dist;
    std::vector<char> elem_done(var.nelem, 0);
    for (int t = 0; t < NSIDEWALL; ++t) {
        if (!sis.in[t]) continue;   // no incoming material at this side
        SideProfile &prof = var.side_profile[t];
        if (prof.empty()) continue;
        const int    axis   = SIDEWALL_AXIS[t];
        const double plane  = side_wall_plane(param.mesh, t);
        const double old_in = sis.pos_in[t];           // inward extent of the old wall
        const bool   lower  = (t % 2 == 0);

        const double entry = plane + prof.wall_shift;   // wall-normal Lagrangian entry reference

        // column top (SideProfile)
        const double top_z = side_wall_top_z(var, t);
        if (top_z == -std::numeric_limits<double>::max())   // option 13 rebuilds every wall
            die(EXIT_INTERNAL_ASSERT, "restore_side_fields: receiving wall without nodes");
        const double ref_z = top_z - prof.top_rise;

        SideProfileAt at;
        for (int n = 0; n < var.nnode; ++n) {
            if (!node_outside[n]) continue;
            const double c = (*var.coord)[n][axis];
            const bool in_band = lower ? (c <= old_in + tol) : (c >= old_in - tol);
            if (!in_band) continue;
            // above the column top (rel < 0): clamped onto the profile top (side_profile_locate)
            const double rel = ref_z - (*var.coord)[n][NDIMS-1];
            side_profile_locate(prof, side_wall_strike((*var.coord)[n], t), rel, at);
            (*var.temperature)[n] = side_profile_value(at, prof.node_temperature);
            (*var.coord0)[n][axis] = entry;
            (*var.coord0)[n][NDIMS-1] = side_profile_value(at, prof.node_coord0_z);
            (*var.init_elem_size_n)[n] = side_profile_value(at, prof.node_init_elem_size);
            (*var.refined_elem_size_n)[n] = (*var.init_elem_size_n)[n];   // pristine: unrefined
            if (!node_done[n]) ++counts.nodes;
            node_done[n] |= 1 << axis;   // bit = the horizontal component this band set
        }

        // Re-pin init_elem_size_n on the whole wall: a wall node inside the old mesh (the wall did
        // not move inward there, e.g. a depth-varying velocity zero at its depth) still holds the
        // remapped value. A band node gets the same value again.
        for (int n = 0; n < var.nnode; ++n) {
            if (!((*var.bcflag)[n] & SIDEWALL_FLAG[t])) continue;
            const double rel = ref_z - (*var.coord)[n][NDIMS-1];
            side_profile_locate(prof, side_wall_strike((*var.coord)[n], t), rel, at);
            const double old_init = (*var.init_elem_size_n)[n];
            (*var.init_elem_size_n)[n] = side_profile_value(at, prof.node_init_elem_size);
            // the same refined fraction of the re-pinned base: 1 for the band set above
            (*var.refined_elem_size_n)[n] = (*var.init_elem_size_n)[n]
                                            * ((*var.refined_elem_size_n)[n] / old_init);
        }

        for (int e = 0; e < var.nelem; ++e) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            bool any_outside = false;
            double cw = 0, cs = 0, cz = 0;   // centroid: wall-normal, along-strike, depth
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                int n = conn[i];
                if (node_outside[n]) any_outside = true;
                cw += (*var.coord)[n][axis];
                cs += side_wall_strike((*var.coord)[n], t);
                cz += (*var.coord)[n][NDIMS-1];
            }
            if (!any_outside) continue;
            cw /= NODES_PER_ELEM;
            cs /= NODES_PER_ELEM;
            cz /= NODES_PER_ELEM;
            const bool in_band = lower ? (cw <= old_in + tol) : (cw >= old_in - tol);
            if (!in_band) continue;
            // Overlap transfer already assigns zero strain to the incoming part of the cell.
            if (!param.mesh.conservative_plstrain_remap)
                (*var.plstrain)[e] = 0.;
            (*var.delta_plstrain)[e] = 0.;
            if (averages) averages->plastic_strain_rate[e] = 0.;
            for (int d = 0; d < NSTR; ++d)
                (*var.strain)[e][d] = 0.;
            // radiogenic source of the recorded wall element at this position
            side_profile_locate(prof, cs, ref_z - cz, at);
            (*var.radiogenic_source)[e] = prof.elem_radiogenic_source[at.elem];
            if (!elem_done[e]) { elem_done[e] = 1; ++counts.elements; }
        }
    }
}

void restore_inflow_strike(Variables &var, const std::vector<char> &node_outside,
                           const std::vector<char> &node_done, InflowCounts &counts)
{
    // 3D: no band sets the along-strike coord0, so it is the fallback's copy, up to a wall spacing
    // off. Take the displacement (coord - coord0) of the nearest connected node inside the old mesh.
    // A 2D band sets every horizontal component.
    const char all_horizontal = (1 << (NDIMS-1)) - 1;   // node_done if bands set every one
    auto inside_old = [&node_outside](int p) { return !node_outside[p]; };
    for (int n = 0; n < var.nnode; ++n) {
        if (!node_done[n] || node_done[n] == all_horizontal) continue;
        ++counts.strike;
        const int m = nearest_patch_node(var, n, NDIMS, inside_old);
        if (m < 0) continue;   // keeps the copy; the log below counts it
        for (int d = 0; d < NDIMS-1; ++d)
            if (!(node_done[n] & (1 << d)))
                (*var.coord0)[n][d] = (*var.coord)[n][d] - ((*var.coord)[m][d] - (*var.coord0)[m][d]);
        ++counts.restored_strike;
    }
}

void restore_outside_reference(Variables &var, const std::vector<char> &node_outside,
                               const std::vector<char> &node_done, InflowCounts &counts)
{
    // Outside TOP and side-wall BOTTOM nodes beyond every band: a regenerated top or bottom can run
    // just outside the old one, so the fallback copied coord0 from the nearest old node, up to an
    // element away. Re-seat the horizontal components from the displacement of the nearest
    // connected node whose coord0 is no such copy: a top node for a top node, a node above the
    // floor for a bottom one (remesh() does the same for the pure-bottom nodes). The top's vertical
    // reference comes from the surface trace; remesh() resets the bottom's vertical reference, unless
    // restore_bottom_nodes() keeps it.
    // The error left is |grad u| x one spacing. Only coord0 needs this:
    // a smooth field is off only by its change over that distance, and update_temperature
    // re-imposes the top temperature. The other outside nodes (mid-wall, interior) keep the copy,
    // with a warning.
    auto not_copy = [&node_outside, &node_done](int p) { return !node_outside[p] || node_done[p]; };
    auto top_source = [&var, &not_copy](int p) { return ((*var.bcflag)[p] & BOUNDZ1) && not_copy(p); };
    auto above_floor = [&var, &not_copy](int p) { return !((*var.bcflag)[p] & BOUNDZ0) && not_copy(p); };
    for (int n = 0; n < var.nnode; ++n) {
        if (!node_outside[n] || node_done[n]) continue;
        const uint f = (*var.bcflag)[n];
        const bool top = f & BOUNDZ1;
        bool wall_bottom = false;
        if (!top && (f & BOUNDZ0))
            for (int t = 0; t < NSIDEWALL; ++t)
                if (f & SIDEWALL_FLAG[t]) wall_bottom = true;
        int m;
        if (top) {
            ++counts.top;
            m = nearest_patch_node(var, n, NDIMS-1, top_source);
        } else if (wall_bottom) {
            ++counts.bottom;
            m = nearest_patch_node(var, n, NDIMS-1, above_floor);
        } else {
            if (!(f & BOUNDZ0)) ++counts.other;
            continue;
        }
        if (m < 0) continue;   // keeps the copy; the log below counts it
        for (int d = 0; d < NDIMS-1; ++d)
            (*var.coord0)[n][d] = (*var.coord)[n][d] - ((*var.coord)[m][d] - (*var.coord0)[m][d]);
        if (top) ++counts.restored_top;
        else ++counts.restored_bottom;
    }
}

void report_inflow(const Param &param, const Variables &var, const SideInflowState &sis,
                   const InflowCounts &counts)
{
    if (param.mesh.meshing_verbosity >= 0) {
        if (counts.nodes || counts.elements) {
            // the RECEIVING walls' cumulative shift and top rise only -- a static wall's is noise
            std::cout << "      [restore] " << counts.nodes << " node(s), " << counts.elements
                      << " element(s) in through";
            const char *sep = " ";
            for (int t = 0; t < NSIDEWALL; ++t) {
                if (!sis.in[t]) continue;
                std::cout << sep << SIDEWALL_NAME[t];
                sep = ", ";
            }
            std::cout << "; wall shift";
            sep = " ";
            for (int t = 0; t < NSIDEWALL; ++t) {
                if (!sis.in[t]) continue;
                std::cout << sep << SIDEWALL_NAME[t] << ' ' << var.side_profile[t].wall_shift;
                sep = ", ";
            }
            std::cout << " m; top rise";
            sep = " ";
            for (int t = 0; t < NSIDEWALL; ++t) {
                if (!sis.in[t]) continue;
                std::cout << sep << var.side_profile[t].top_rise;
                sep = ", ";
            }
            std::cout << " m\n";
        }
        if (counts.strike || counts.top || counts.bottom) {
            std::cout << "      [restore] re-seated coord0: ";
            if (counts.strike) std::cout << counts.restored_strike << "/" << counts.strike << " along-strike, ";
            std::cout << counts.restored_top << "/" << counts.top << " top, "
                      << counts.restored_bottom << "/" << counts.bottom << " side-wall bottom node(s)\n";
        }
    }
    if (counts.other)
        std::cout << "      [restore] WARNING: " << counts.other << " node(s) outside the old mesh off the "
                     "top and bottom and beyond any inflow band keep the coord0 copied from the "
                     "nearest old node, up to an element away.\n";
}

// Re-impose the recorded profile (SideProfile) on the material that entered through each
// receiving restored wall (sis.in) since the last remesh. The band's new nodes outside the old mesh
// (node_outside, RemeshScratch) get temperature, init_elem_size_n and the coord0 depth from the profile
// at their position, the wall-normal coord0 from SideProfile::wall_shift and, in 3D, the
// along-strike coord0 from a neighbour. The band's elements get zero strain and the profile
// radiogenic source; stress and RSF keep their remap. Then, inflow or not, the coord0 that the
// nearest-node fallback copied at the other outside top and side-wall bottom nodes is re-seated horizontally.
// MUST run before the plstrain_remesh snapshot, so the zeroed plstrain seeds the freeze baseline.
// averages: the averaged fields on the new mesh, or null; a band element's plastic rate is 0 too.
void restore_side_fields(const Param &param, Variables &var,
                         const SideInflowState &sis, const std::vector<char> &node_outside,
                         AveragedFields *averages)
{
    if (param.mesh.remeshing_option != 13) return;
    MARK_CALL(var);

    // Accumulate each profiled wall's signed shift back to its plane.
    // prepare_side_inflow() kept only receiving walls and prescribed inlets.
    // A stationary inlet adds zero.
    for (int t = 0; t < NSIDEWALL; ++t) {
        SideProfile &prof = var.side_profile[t];
        if (!prof.empty()) prof.wall_shift += side_wall_plane(param.mesh, t) - sis.pos_in[t];
    }
    // barycentric_node_interpolation recorded it for every new node
    if ((int)node_outside.size() != var.nnode)
        die(EXIT_INTERNAL_ASSERT, "restore_side_fields: node_outside is not per new node");

    InflowCounts counts;
    std::vector<char> node_done(var.nnode, 0);
    restore_inflow_profiles(param, var, sis, node_outside, averages, node_done, counts);
    restore_inflow_strike(var, node_outside, node_done, counts);
    restore_outside_reference(var, node_outside, node_done, counts);
    report_inflow(param, var, sis, counts);
}

#ifndef THREED
// Same-depth tolerance of the 2D division snap (division levels, the "already there" test). A
// degeneracy guard, untuned: 1e-6 x resolution is far above coordinate round-off (~1e-16 x domain
// size) and far below any node spacing, and the snap does not depend on it in that range.
double side_profile_depth_tol(const Param &param) { return 1e-6 * param.mesh.resolution; }

// Material-division depths of a recorded side profile, below the column top: the wall-NODE depths
// where side_profile_mattype_at switches material, so they match the recorded layers by
// construction. Do not use the centroid midpoints of the sorted element column: the second-ring
// centroids interleave, and the O(element size) bias thickens the incoming layer at every remesh.
void side_profile_division_depths(const SideProfile &prof, double tol, double_vec &div)
{
    div.clear();
    // distinct node-depth levels, ascending (same-depth nodes merged)
    double_vec levels;
    for (double r : prof.node_reldepth)
        if (levels.empty() || r - levels.back() > tol)
            levels.push_back(r);
    int prev_mt = -1;
    for (std::size_t i = 0; i + 1 < levels.size(); ++i) {
        // material of the interval below levels[i]: the lookup at its midpoint
        double rel = 0.5 * (levels[i] + levels[i+1]);
        int mt = side_profile_mattype_at(prof, 0., rel);
        if (i > 0 && mt != prev_mt && (div.empty() || levels[i] - div.back() > tol))
            div.push_back(levels[i]);
        prev_mt = mt;
    }
}

// True if moving node n by dz along z leaves every element around it with a positive measure and
// quality >= min(its quality before, min_quality), in bad_mesh_quality's scale. var.support still
// describes the old mesh (the nodal remap reads it), so the elements are scanned.
bool snap_keeps_quality(const Param &param, const Variables &var, int n, double dz)
{
    double xyz[NODES_PER_ELEM*NDIMS];
    int loc[NODES_PER_ELEM];
    for (int i = 0; i < NODES_PER_ELEM; ++i) loc[i] = i;
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        int k = 0;
        while (k < NODES_PER_ELEM && conn[k] != n) ++k;
        if (k == NODES_PER_ELEM) continue;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int d = 0; d < NDIMS; ++d) xyz[i*NDIMS + d] = (*var.coord)[conn[i]][d];
        double q0 = packed_elem_quality(xyz, loc);
        xyz[k*NDIMS + NDIMS-1] += dz;
        double q1 = packed_elem_quality(xyz, loc);
        if (q1 <= 0.0 || q1 < std::min(q0, param.mesh.min_quality)) return false;
    }
    return true;
}

// Snap the wall node nearest to each recorded division of a receiving wall (sis.in) onto the
// division's depth, so no wall edge straddles one (incoming markers take their element centroid's
// material). On the NEW mesh, after its boundary flags exist and BEFORE the field/marker remap.
// 2D only: in 3D a division is a line across the wall face, which single node moves cannot align.
// A node moves only along the wall, by less than half the gap to its nearest distinct-depth wall
// neighbour (keeps the wall ordered), and only if snap_keeps_quality; else the division waits for
// the next remesh. The top and bottom corner nodes never move.
void relocate_wall_division_nodes(const Param &param, Variables &var,
                                  const SideInflowState &sis)
{
    const double depth_tol = side_profile_depth_tol(param);
    int count = 0, ndiv = 0, deferred = 0;
    double_vec div;
    for (int t = 0; t < NSIDEWALL; ++t) {
        if (!sis.in[t]) continue;
        const SideProfile &prof = var.side_profile[t];
        if (prof.empty()) continue;
        side_profile_division_depths(prof, depth_tol, div);
        if (div.empty()) continue;
        ndiv += (int)div.size();

        // movable wall nodes (not the top surface / bottom corners) and their depths below the
        // column top
        int_vec wnode;
        for (int n = 0; n < var.nnode; ++n) {
            if (!((*var.bcflag)[n] & SIDEWALL_FLAG[t])) continue;
            if ((*var.bcflag)[n] & (BOUNDZ0 | BOUNDZ1)) continue;
            wnode.push_back(n);
        }
        if (wnode.empty()) continue;
        const double ref_z = side_wall_top_z(var, t) - prof.top_rise;

        // distinct depth levels of ALL wall nodes (corners included -- they bound the
        // movable nodes' gaps), for the half-gap move limit
        double_vec levels;
        for (int n = 0; n < var.nnode; ++n)
            if ((*var.bcflag)[n] & SIDEWALL_FLAG[t])
                levels.push_back(ref_z - (*var.coord)[n][NDIMS-1]);
        std::sort(levels.begin(), levels.end());
        levels.erase(std::unique(levels.begin(), levels.end(),
                                 [&](double a, double b) { return b - a < depth_tol; }),
                     levels.end());
        for (int n : wnode) {
            double rel = ref_z - (*var.coord)[n][NDIMS-1];
            // nearest division
            double best = div[0];
            for (double d : div)
                if (std::abs(d - rel) < std::abs(best - rel)) best = d;
            double dz = best - rel;
            if (std::abs(dz) < depth_tol) continue;      // already there
            // gap to the nearest distinct-depth wall neighbor
            auto hi = std::lower_bound(levels.begin(), levels.end(), rel + depth_tol);
            auto lo = std::lower_bound(levels.begin(), levels.end(), rel - depth_tol);
            double gap = std::numeric_limits<double>::max();
            if (hi != levels.end())     gap = std::min(gap, *hi - rel);
            if (lo != levels.begin())   gap = std::min(gap, rel - *(lo - 1));
            if (std::abs(dz) > 0.49 * gap) continue;     // out of reach -- next remesh
            if (!snap_keeps_quality(param, var, n, -dz)) { ++deferred; continue; }   // next remesh
            (*var.coord)[n][NDIMS-1] -= dz;              // deeper rel = smaller z
            ++count;
        }
    }
    if ((count || deferred) && param.mesh.meshing_verbosity >= 0) {
        std::cout << "      [restore] relocated " << count << " inflow-wall node(s) onto their "
                     "side-profile material division (" << ndiv << " division(s) in all)";
        if (deferred)
            std::cout << "; " << deferred << " move(s) deferred (would invert or degrade a neighbour)";
        std::cout << "\n";
    }
}
#endif  // !THREED


// Fraction of a simplex on the positive side of a plane, given the vertices'
// signed distances. Split at the crossing on an edge joining opposite signs.
// Child volumes scale with their edge lengths, and each child has one fewer
// strictly signed vertex. Shape moments, when requested, are divided by the
// volume of the full simplex and expressed in its original nodal basis.
// An optional second plane clips each remaining child in its own basis.
double simplex_positive_fraction(SimplexValues values, SimplexValues *moments = nullptr,
                                 const SimplexValues *second = nullptr)
{
    const auto [lower, upper] = std::minmax_element(values.begin(), values.end());
    if (*upper <= 0.) {
        if (moments) moments->fill(0.);
        return 0.;
    }
    if (*lower >= 0.) {
        if (second) return simplex_positive_fraction(*second, moments);
        if (moments) moments->fill(1. / NODES_PER_ELEM);
        return 1.;
    }
    const double positive = *upper;
    const double negative = -*lower;
    const double span = positive + negative;
    const double positive_fraction = positive / span;
    const double negative_fraction = negative / span;
    const int p = upper - values.begin();
    const int n = lower - values.begin();
    SimplexValues child_second;
    double second_at_edge = 0.;
    if (second) {
        child_second = *second;
        second_at_edge = negative_fraction * (*second)[p] + positive_fraction * (*second)[n];
        child_second[n] = second_at_edge;
    }
    SimplexValues positive_moments, negative_moments;
    *lower = 0.;
    const double keep_positive = simplex_positive_fraction(values, moments ? &positive_moments : nullptr,
                                                           second ? &child_second : nullptr);
    *lower = -negative;
    *upper = 0.;
    if (second) {
        child_second[n] = (*second)[n];
        child_second[p] = second_at_edge;
    }
    const double keep_negative = simplex_positive_fraction(values, moments ? &negative_moments : nullptr,
                                                           second ? &child_second : nullptr);
    if (moments) {
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            (*moments)[i] = positive_fraction * positive_moments[i] + negative_fraction * negative_moments[i];
        // The edge intersection takes the replaced vertex's place in each
        // child. Distribute its integral to the two original edge endpoints.
        const double crossing = positive_fraction * positive_moments[n] +
                                negative_fraction * negative_moments[p];
        (*moments)[p] = positive_fraction * positive_moments[p] + negative_fraction * crossing;
        (*moments)[n] = negative_fraction * negative_moments[n] + positive_fraction * crossing;
    }
    return positive_fraction * keep_positive + negative_fraction * keep_negative;
}

struct InletPlane {
    int axis = -1;
    double position = 0.;
    double sign = -1.;
};

struct PrescribedInlet {
    InletPlane plane;
    int material = -1;
    double temperature = 0.;
    std::optional<double> density;
    std::optional<double> radiogenic_power;
    std::optional<double> sensible_heat;
    double temperature_reference_depth = 0.;
    double adiabatic_gradient = 0.;
    bool swept = false;
};

double inlet_temperature(const PrescribedInlet &inlet, double z)
{
    return adiabatic_temperature(inlet.temperature,inlet.temperature_reference_depth,inlet.adiabatic_gradient,z);
}

// Density of one material at a temperature, as MatProps::rho evaluates it:
// mat.rho0 applies at 273 K and mat.alpha is the volumetric thermal expansivity.
double material_density(const Param &param, int material, double temperature)
{
    return param.mat.rho0[material] * (1. - param.mat.alpha[material] * (temperature - sensible_heat_reference));
}

// Convert specific heating to power per bulk volume in the heat equation.
double radiogenic_mass_density(const MatProps &mat, int e)
{
    const double rock_density = mat.rho(e);
    if (!(rock_density > 0.) || !std::isfinite(rock_density))
        die(EXIT_RUNTIME_NAN, "Radiogenic remapping requires finite positive rock density.");
    return mat.use_saturated_heat_capacity ? (1. - mat.phi(e)) * rock_density : rock_density;
}

PrescribedInlet prescribed_inlet(const Param &param, InletPlane plane, int material, double temperature,
                                 bool uniform_temperature, std::optional<double> specific_heating)
{
    PrescribedInlet inlet{plane, material, temperature, {}, {}, {}};
    // A uniform inlet temperature, or a material without thermal expansion, fixes the inflow density.
    if (uniform_temperature || param.mat.alpha[material] == 0.)
        inlet.density = material_density(param, material, temperature);
    if (param.mesh.conservative_temperature_remap && uniform_temperature) {
        const double capacity = *inlet.density * param.mat.heat_capacity[material];
        inlet.sensible_heat = capacity * (temperature - sensible_heat_reference);
        if (!(capacity > 0.) || !std::isfinite(*inlet.sensible_heat))
            die(EXIT_RUNTIME_NAN, "Temperature inflow requires finite heat and positive heat capacity.");
    }
    if (param.mesh.conservative_radiogenic_remap && specific_heating && inlet.density) {
        const double density = *inlet.density;
        inlet.radiogenic_power = *specific_heating * density;
        if (!(density > 0.) || !std::isfinite(density) || !std::isfinite(*inlet.radiogenic_power))
            die(EXIT_RUNTIME_NAN, "Radiogenic inflow requires finite heating and positive material density.");
    }
    return inlet;
}

template<class T>
bool uniform_side_values(const std::vector<T> &values, T value)
{
    return std::all_of(values.begin(), values.end(), [=](T v) { return v == value; });
}

// The region beyond a single flat receiving wall with prescribed material.
PrescribedInlet prescribed_side_inlet(const Param &param, const Variables &var,
                                      const array_t &old_coord, const SideInflowState &inflow)
{
    if (std::count(inflow.in, inflow.in + NSIDEWALL, true) != 1) return {};
    const int wall = std::find(inflow.in, inflow.in + NSIDEWALL, true) - inflow.in;
    const auto &profile = var.side_profile[wall];
    if (profile.empty()) return {};
    const int material = profile.elem_mattype.front();
    if (material < 0 || material >= param.mat.nmat)
        die(EXIT_CONFIG_VALUE, "Conservative inflow requires a valid wall material.");
    if (!uniform_side_values(profile.elem_mattype, material)) return {};

    const int axis = SIDEWALL_AXIS[wall];
    const bool lower = wall % 2 == 0;
    double plane = inflow.pos_in[wall];
    for (std::size_t n = 0; n < old_coord.size(); ++n)
        plane = lower ? std::min(plane, old_coord[n][axis]) : std::max(plane, old_coord[n][axis]);
    if (std::abs(plane - inflow.pos_in[wall]) > 1e-10 * param.mesh.resolution)
        return {};
    const int face = wall < 2 ? iboundx0 + wall : iboundy0 + wall - 2;
    const bool prescribed = param.bc.tbc[face] == 1;
    const double temperature = prescribed ? thermal_boundary_value(param, face) : profile.node_temperature.front();
    const double heating = profile.elem_radiogenic_source.front();
    std::optional<double> source;
    if (uniform_side_values(profile.elem_radiogenic_source, heating))
        source = heating;
    auto inlet = prescribed_inlet(param, {axis, plane, lower ? -1. : 1.}, material, temperature,
                                  prescribed || uniform_side_values(profile.node_temperature, temperature), source);
    if (prescribed) {
        inlet.temperature_reference_depth = param.bc.tbc_reference_depth[face];
        if (param.bc.tbc_adiabatic[face])
            inlet.adiabatic_gradient = adiabatic_gradient(param.mat.alpha[material], param.control.gravity,
                                                          param.mat.heat_capacity[material]);
    }
    return inlet;
}

PrescribedInlet prescribed_bottom_inlet(const Param &param, const Variables &var, const array_t &old_coord)
{
    const int material = param.mesh.remesh_bottom_material;
    if (material < 0 || (param.mesh.remeshing_option != 1 && param.mesh.remeshing_option != 13)) return {};
    const auto &nodes = *var.bnodes[iboundz0];
    if (nodes.empty()) return {};

    const int axis = NDIMS - 1;
    double plane = old_coord[nodes.front()][axis];
    for (std::size_t n = 0; n < old_coord.size(); ++n)
        plane = std::min(plane, old_coord[n][axis]);
    const double tolerance = 1e-10 * param.mesh.resolution;
    const bool flat = std::all_of(nodes.begin(), nodes.end(),
                                   [&](int n) { return old_coord[n][axis] - plane <= tolerance; });
    if (!param.mesh.conservative_temperature_remap) {
        if (!flat || plane <= -param.mesh.zlength) return {};
        return prescribed_inlet(param, {axis, plane, -1.}, material, var.bottom_temperature, true,
                                param.mat.radiogenic_heat_prod[material]);
    }
    const bool specified = std::isfinite(param.mesh.remesh_bottom_temperature);
    const bool fixed_face = param.bc.tbc[iboundz0] == 1;
    const bool legacy = legacy_bottom_temperature(param);
    if (flat ? plane <= -param.mesh.zlength : !specified) return {};
    const double temperature = specified ? param.mesh.remesh_bottom_temperature :
        legacy ? var.bottom_temperature : thermal_boundary_value(param, iboundz0);
    auto inlet = prescribed_inlet(param, {axis, plane, -1.}, material, temperature, specified || fixed_face || legacy,
                                  param.mat.radiogenic_heat_prod[material]);
    inlet.swept = !flat;
    if (std::isfinite(param.mesh.remesh_bottom_reference_depth)) {
        inlet.temperature_reference_depth = param.mesh.remesh_bottom_reference_depth;
        // d(log T)/d(depth) = alpha*g/Cp for a reversible adiabat at constant material properties.
        inlet.adiabatic_gradient = adiabatic_gradient(param.mat.alpha[material], param.control.gravity,
                                                      param.mat.heat_capacity[material]);
    } else if (!specified && fixed_face && param.bc.tbc_adiabatic[iboundz0]) {
        inlet.temperature_reference_depth = param.bc.tbc_reference_depth[iboundz0];
        inlet.adiabatic_gradient = adiabatic_gradient(param.mat.alpha[material], param.control.gravity,
                                                      param.mat.heat_capacity[material]);
    }
    return inlet;
}

// Extrude the old floor downward. Each vertical prism is tiled by simplices
// along the same vertex order at shared edges. Its overlap with the new mesh
// is the added basal region, including where a tilted floor crosses the new one.
std::pair<array_t,conn_t> basal_sweep(const Param &param, const Variables &var,
                                     const array_t &coord, const conn_t &connectivity, double minimum_z)
{
    const auto &nodes = *var.bnodes[iboundz0];
    const auto &facets = *var.bfacets[iboundz0];
    const int count = nodes.size(), z = NDIMS-1;
    const double lower = std::min(minimum_z,-param.mesh.zlength);
    int_vec index(coord.size(),-1);
    array_t points(2*count);
    for (int n=0; n<count; ++n) {
        index[nodes[n]] = n;
        for (int d=0; d<NDIMS; ++d) points[n][d] = points[n+count][d] = coord[nodes[n]][d];
        points[n+count][z] = lower;
    }
    conn_t cells(facets.size()*NODES_PER_FACET);
    int ncell = 0;
    for (const auto &[e,f] : facets) {
        int face[NODES_PER_FACET];
        for (int j=0; j<NODES_PER_FACET; ++j) face[j] = index[connectivity[e][NODE_OF_FACET[f][j]]];
        std::sort(face,face+NODES_PER_FACET);
        for (int split=0; split<NODES_PER_FACET; ++split) {
            auto cell = cells[ncell];
            for (int j=0; j<=split; ++j) cell[j] = face[j];
            for (int j=split; j<NODES_PER_FACET; ++j) cell[j+1] = face[j]+count;
            if (std::fabs(compute_volume(points.view_const(cell))) > 0.) ++ncell;
        }
    }
    cells.resize(ncell);
    return {std::move(points),std::move(cells)};
}

SimplexValues beyond_inlet_plane(const Variables &var, ConstConnAccessor conn, const InletPlane &plane)
{
    SimplexValues values;
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        values[i] = plane.sign * ((*var.coord)[conn[i]][plane.axis] - plane.position);
    return values;
}

// Each region is wholly outside the old mesh. Clip the bottom inlet to
// the inside of a prescribed side plane to assign the corner only once.
std::pair<double, double> inlet_fractions(const Variables &var, ConstConnAccessor conn,
                                          const InletPlane *side, const InletPlane *bottom,
                                          SimplexValues *side_moments = nullptr,
                                          SimplexValues *bottom_moments = nullptr)
{
    double side_fraction = 0., bottom_fraction = 0.;
    SimplexValues inside_side;
    if (side) {
        const auto beyond = beyond_inlet_plane(var, conn, *side);
        side_fraction = simplex_positive_fraction(beyond, side_moments);
        if (bottom)
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                inside_side[i] = -beyond[i];
    }
    if (bottom)
        bottom_fraction = simplex_positive_fraction(beyond_inlet_plane(var, conn, *bottom), bottom_moments,
                                                    side ? &inside_side : nullptr);
    return {side_fraction, bottom_fraction};
}

double inlet_density_fraction(const Param &param, const Variables &var, ConstConnAccessor conn,
                              const PrescribedInlet &inlet, const SimplexValues &moments, double fraction)
{
    if (inlet.adiabatic_gradient == 0.) return fraction;
    double weighted = 0.;
    for (int j=0; j<NODES_PER_ELEM; ++j) {
        if (moments[j] == 0.) continue;
        const double t = inlet_temperature(inlet,(*var.coord)[conn[j]][NDIMS-1]);
        const double density = material_density(param,inlet.material,t);
        if (!(t > 0. && density > 0.) || !std::isfinite(density))
            die(EXIT_RUNTIME_NAN,"Adiabatic inflow requires finite positive temperature and density.");
        weighted += moments[j]*density / *inlet.density;
    }
    return weighted;
}

// Heat is in J in 3D, or J per metre out of plane in 2D.
void temperature_overlap(TemperatureCell &cell, const std::vector<CellOverlap> &overlaps,
                         const array_t &old_coord, const conn_t &old_connectivity,
                         ConstArrayIndirectAccessor coordinate, const double_vec &old_temperature,
                         const double_vec &old_capacity, double volume)
{
    // A surviving simplex can still share a corrected node with a replaced one.
    const int old = matching_cell_donor(overlaps,coordinate,old_coord,old_connectivity);
    if (old >= 0) {
        const auto conn = old_connectivity[old];
        const auto vertices = old_coord.view_const(conn);
        const long double weight = static_cast<long double>(old_capacity[old]) *
                                   compute_volume(vertices) / NODES_PER_ELEM;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            cell.overlap_sensible_heat += weight * (old_temperature[conn[i]] - sensible_heat_reference);
        return;
    }

    cell.changed = true;
    cell.exterior.fill(volume / NODES_PER_ELEM);
    for (const auto &[old, intersection] : overlaps) {
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            cell.exterior[j] -= intersection.target_moment[j];
            const double t = old_temperature[old_connectivity[old][j]];
            cell.overlap_sensible_heat += static_cast<long double>(intersection.donor_moment[j]) *
                                  old_capacity[old] * (t - sensible_heat_reference);
            cell.lower = std::min(cell.lower, t);
            cell.upper = std::max(cell.upper, t);
        }
    }
    for (double &moment : cell.exterior) {
        if (moment < -1e-9 * volume)
            die(EXIT_MESH_QUALITY, "Excess donor shape weight in temperature remapping.");
        if (moment < 1e-12 * volume) moment = 0;
    }
}

long double temperature_cell_target(const Param &param, const Variables &var, int e, const TemperatureCell &cell,
                                    const PrescribedInlet &side, const PrescribedInlet &bottom,
                                    const SimplexValues *swept_bottom,
                                    double_vec &lower_bound, double_vec &upper_bound,
                                    double *mass_target)
{
    const auto conn = (*var.connectivity)[e];
    const auto &temperature = *var.temperature;
    const double volume = (*var.volume)[e];
    long double target = cell.overlap_sensible_heat;
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        lower_bound[n] = std::min(lower_bound[n], cell.lower);
        upper_bound[n] = std::max(upper_bound[n], cell.upper);
    }
    if (std::none_of(cell.exterior.begin(), cell.exterior.end(), [](double moment) { return moment > 0.; }))
        return target;

    const auto *bottom_plane = bottom.sensible_heat && !swept_bottom ? &bottom.plane : nullptr;
    // The side inlet owns the corner even when its heat uses the fallback.
    const auto *side_plane = (side.sensible_heat || (bottom_plane && side.material >= 0)) ?
        &side.plane : nullptr;
    SimplexValues side_moments{}, bottom_moments{}, other_moments{};
    if (side_plane || bottom_plane)
        inlet_fractions(var, conn, side_plane, bottom_plane,
                        side.sensible_heat ? &side_moments : nullptr, &bottom_moments);
    if (swept_bottom && bottom.sensible_heat) bottom_moments = *swept_bottom;
    double incoming_lower = std::numeric_limits<double>::infinity();
    double incoming_upper = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        const double side_volume = volume * side_moments[i];
        const double bottom_volume = volume * bottom_moments[i];
        const auto add_inlet = [&](double supplied, const PrescribedInlet &inlet) {
            if (supplied <= 0.) return;
            double t = inlet.temperature, heat = *inlet.sensible_heat;
            if (inlet.adiabatic_gradient != 0.) {
                // Integrate the P1 representation of incoming energy over the clipped volume.
                t = inlet_temperature(inlet, (*var.coord)[n][NDIMS-1]);
                const int material = inlet.material;
                double capacity = material_density(param, material, t) * param.mat.heat_capacity[material];
                if (var.mat->use_saturated_heat_capacity) {
                    const double phi = param.ic.porosity[material];
                    capacity = (1. - phi) * capacity + phi * param.mat.fluid_rho0 * param.mat.fluid_heat_capacity;
                }
                heat = capacity * (t - sensible_heat_reference);
                if (!(t > 0. && capacity > 0.) || !std::isfinite(heat))
                    die(EXIT_RUNTIME_NAN, "Adiabatic inflow requires finite heat and positive temperature and capacity.");
            }
            if (mass_target) {
                const double rho = inlet.adiabatic_gradient == 0. ? *inlet.density
                    : material_density(param,inlet.material,t);
                *mass_target += supplied*rho;
            }
            target += static_cast<long double>(heat) * supplied;
            lower_bound[n] = std::min(lower_bound[n], t);
            upper_bound[n] = std::max(upper_bound[n], t);
        };
        add_inlet(side_volume, side);
        add_inlet(bottom_volume, bottom);
        // Any remaining exterior uses the P1 field restored at the boundary.
        const double other = cell.exterior[i] - side_volume - bottom_volume;
        if (other < -1e-9 * volume)
            die(EXIT_MESH_QUALITY, "Inlet heat moments exceed the uncovered shape weights.");
        if (other >= 1e-12 * volume) {
            other_moments[i] = other;
            incoming_lower = std::min(incoming_lower, temperature[n]);
            incoming_upper = std::max(incoming_upper, temperature[n]);
        }
    }
    if (incoming_lower <= incoming_upper) {
        const double capacity = checked_heat_capacity(*var.mat, e);
        const double density = mass_target ? var.mat->rho(e) : 0.;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            if (other_moments[i] == 0.) continue;
            const int n = conn[i];
            if (mass_target) *mass_target += density*other_moments[i];
            target += static_cast<long double>(capacity) * other_moments[i] *
                      (temperature[n] - sensible_heat_reference);
            lower_bound[n] = std::min(lower_bound[n], incoming_lower);
            upper_bound[n] = std::max(upper_bound[n], incoming_upper);
        }
    }
    return target;
}

DryCell dry_cell_mass_and_capacity(const Param &param, const Variables &var, int e)
{
    const auto &mat = param.mat;
    const double volume = (*var.volume)[e];
    if (!var.material_fractions) {
        const double mass = mat.rho0[0]*volume;
        const double capacity = mass*mat.heat_capacity[0];
        return {mass, mass*mat.alpha[0], capacity, capacity*mat.alpha[0]};
    }
    DryCell cell = {};
    double total = 0.;
    for (int m=0; m<mat.nmat; ++m) {
        const double fraction = var.mat->material_weight(e,m);
        if (fraction == 0.) continue;
        const double mass = fraction*mat.rho0[m];
        const double capacity = mass*mat.heat_capacity[m];
        total += fraction;
        cell.mass += mass;
        cell.mass_slope += mass*mat.alpha[m];
        cell.capacity += capacity;
        cell.capacity_slope += capacity*mat.alpha[m];
    }
    if (!(total > 0.)) die(EXIT_MESH_QUALITY, "Missing material in a thermal repair patch.");
    const double scale = volume/total;
    return {cell.mass*scale, cell.mass_slope*scale, cell.capacity*scale, cell.capacity_slope*scale};
}

struct HeatDonors {
    const std::vector<TemperatureCell> &cells;
    const int_vec &changed;
    const PrescribedInlet &side, &bottom;
    const std::vector<SimplexValues> &swept;
    bool restore_floor;
};

void activate_thermal_cell(const Param &param, Variables &var, const HeatDonors &donor, int e,
                           HeatTargets &heat, double_vec &cell_mass_target)
{
    const auto conn = (*var.connectivity)[e];
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        double value;
        if (prescribed_temperature(param, var, n, value))
            (*var.temperature)[n] = value;
        else if (!donor.restore_floor || !((*var.bcflag)[n] & BOUNDZ0))
            heat.fixed[n] = false;
    }
    heat.target[e] = temperature_cell_target(param,var,e,donor.cells[e],donor.side,donor.bottom,
        donor.swept.empty() ? nullptr : &donor.swept[e],heat.lower,heat.upper,
        cell_mass_target.empty() ? nullptr : &cell_mass_target[e]);
}

// Keep element order for the heat sums. Sort a sparse patch; for a
// larger one, scanning its marks takes fewer comparisons than k log2(k).
void order_thermal_cells(const int_vec &marked, int_vec &cells)
{
    const size_t count = cells.size();
    if (count < 2) return;
    if (count == marked.size()) {
        std::iota(cells.begin(),cells.end(),0);
    } else if (count*std::log2(count) < marked.size()) {
        std::sort(cells.begin(),cells.end());
    } else {
        cells.clear();
        for (size_t e=0; e<marked.size(); ++e)
            if (marked[e]) cells.push_back(e);
    }
}

void append_thermal_neighbors(const Variables &var, int n, int_vec &marked, int_vec &cells)
{
    const int *incident = var.support.patch(n);
    for (int i=0; i<var.support.size(n); ++i) {
        const int e = incident[i];
        if (marked[e]) continue;
        marked[e] = 1;
        cells.push_back(e);
    }
}

// Include surviving cells incident on a free vertex. The changed cells
// themselves contribute even if every vertex has a prescribed temperature.
void collect_thermal_cells(const Variables &var, const HeatDonors &donor,
                           HeatTargets &heat, int_vec &marked)
{
    heat.cells = donor.changed;
    if (heat.cells.size() == donor.cells.size() || heat.free_nodes.empty()) return;

    marked.assign(var.nelem,0);
    for (int e : donor.changed) marked[e] = 1;
    for (int n : heat.free_nodes) append_thermal_neighbors(var,n,marked,heat.cells);
    if (heat.cells.size() == donor.changed.size()) return;
    for (size_t i=donor.changed.size(); i<heat.cells.size(); ++i) {
        const int e = heat.cells[i];
        heat.target[e] = donor.cells[e].overlap_sensible_heat;
    }
    order_thermal_cells(marked,heat.cells);
}

void prepare_dry_cells(const Param &param, const Variables &var, HeatTargets &heat)
{
    // Fixed composition makes both slopes constant for the duration
    // of the patch solve. Only active cells need material sums.
    heat.index.resize(var.nelem);
    heat.laws.reserve(heat.cells.size());
    for (int e : heat.cells) {
        heat.index[e] = heat.laws.size();
        heat.laws.push_back(dry_cell_mass_and_capacity(param,var,e));
    }
}

void prepare_heat_targets(const Param &param, Variables &var, const HeatDonors &donor,
                          double_vec &cell_mass_target, HeatTargets &heat)
{
    const auto &temperature = *var.temperature;
    heat.fixed.assign(var.nnode,true);
    heat.lower.assign(var.nnode,std::numeric_limits<double>::infinity());
    heat.upper.assign(var.nnode,-std::numeric_limits<double>::infinity());
    heat.target.resize(var.nelem);
    for (int e : donor.changed) activate_thermal_cell(param,var,donor,e,heat,cell_mass_target);

    heat.free_nodes.reserve(std::min(size_t(var.nnode), donor.changed.size()*NODES_PER_ELEM));
    heat.base = temperature;
    for (int n = 0; n < var.nnode; ++n) {
        if (!std::isfinite(temperature[n]))
            die(EXIT_RUNTIME_NAN, "Temperature remapping requires finite nodal temperature.");
        if (heat.fixed[n]) continue;
        heat.free_nodes.push_back(n);
        if (heat.lower[n] > heat.upper[n]) heat.lower[n] = heat.upper[n] = temperature[n];
        heat.base[n] = std::clamp(temperature[n],heat.lower[n],heat.upper[n]);
    }
    int_vec marked;
    collect_thermal_cells(var,donor,heat,marked);
    if (!cell_mass_target.empty()) {
        heat.index = std::move(marked);
        prepare_dry_cells(param,var,heat);
    }
}


// Initialize the composition from the same marker weights used by legacy
// material properties. Each row represents the element's full volume.
void add_marker_fractions(const int_vec &counts, double volume, double_vec &fractions)
{
    const auto count = std::accumulate(counts.begin(), counts.end(), 0);
    if (count <= 0)
        die(EXIT_INTERNAL_ASSERT, "No markers to initialize material volume fractions.");
    for (std::size_t m = 0; m < counts.size(); ++m)
        fractions[m] += volume * counts[m] / count;
}

// Cells around each node and the cell centroids, for least-squares fraction gradients.
struct FractionStencil {
    int_vec start;   // per node and one past the last, into around
    int_vec around;
    array_t center;  // per cell
};

FractionStencil fraction_stencil(const array_t &coord, const conn_t &connectivity)
{
    const int nelem = connectivity.size();
    const int nnode = coord.size();
    int_vec start(nnode + 1, 0);
    for (int e = 0; e < nelem; ++e)
        for (int i = 0; i < NODES_PER_ELEM; ++i) ++start[connectivity[e][i] + 1];
    std::partial_sum(start.begin(), start.end(), start.begin());
    int_vec around(start[nnode]);
    {
        int_vec next(start.begin(), start.end() - 1);
        for (int e = 0; e < nelem; ++e)
            for (int i = 0; i < NODES_PER_ELEM; ++i) around[next[connectivity[e][i]]++] = e;
    }
    array_t center(nelem);
    for (int e = 0; e < nelem; ++e)
        for (int d = 0; d < NDIMS; ++d) {
            center[e][d] = 0;
            for (int i = 0; i < NODES_PER_ELEM; ++i) center[e][d] += coord[connectivity[e][i]][d] / NODES_PER_ELEM;
        }
    return {std::move(start), std::move(around), std::move(center)};
}

// Least-squares gradient of each material's fraction over the cells that share a vertex with
// cell e, as gradient[d * nmat + m]; a cell that shares k vertices counts k times. Returns false
// when those cells lie along a line or a plane, which leaves the gradient undetermined.
bool fraction_gradient(const FractionStencil &stencil, const conn_t &connectivity,
                       const double_vec2D &fractions, int e, double_vec &rhs, double_vec &gradient)
{
    const int nmat = fractions[e].size();
    const auto conn = connectivity[e];
    const auto &center = stencil.center;
    // Normal equations.
    double a[NDIMS][NDIMS] = {};
    std::fill(rhs.begin(), rhs.end(), 0.);
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        for (int k = stencil.start[n]; k < stencil.start[n + 1]; ++k) {
            const int c = stencil.around[k];
            if (c == e) continue;
            double dx[NDIMS];
            for (int d = 0; d < NDIMS; ++d) dx[d] = center[c][d] - center[e][d];
            for (int d = 0; d < NDIMS; ++d) {
                for (int s = 0; s < NDIMS; ++s) a[d][s] += dx[d] * dx[s];
                for (int m = 0; m < nmat; ++m) rhs[d * nmat + m] += dx[d] * (fractions[c][m] - fractions[e][m]);
            }
        }
    }
    double inverse[NDIMS][NDIMS];
#ifdef THREED
    inverse[0][0] = a[1][1] * a[2][2] - a[1][2] * a[2][1];
    inverse[0][1] = a[0][2] * a[2][1] - a[0][1] * a[2][2];
    inverse[0][2] = a[0][1] * a[1][2] - a[0][2] * a[1][1];
    inverse[1][0] = a[1][2] * a[2][0] - a[1][0] * a[2][2];
    inverse[1][1] = a[0][0] * a[2][2] - a[0][2] * a[2][0];
    inverse[1][2] = a[0][2] * a[1][0] - a[0][0] * a[1][2];
    inverse[2][0] = a[1][0] * a[2][1] - a[1][1] * a[2][0];
    inverse[2][1] = a[0][1] * a[2][0] - a[0][0] * a[2][1];
    inverse[2][2] = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    const double det = a[0][0] * inverse[0][0] + a[0][1] * inverse[1][0] + a[0][2] * inverse[2][0];
    const double scale = a[0][0] + a[1][1] + a[2][2];
#else
    inverse[0][0] = a[1][1];
    inverse[0][1] = -a[0][1];
    inverse[1][0] = -a[1][0];
    inverse[1][1] = a[0][0];
    const double det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    const double scale = a[0][0] + a[1][1];
#endif
    if (!(det > 1e-12 * portable::pow(scale / NDIMS, NDIMS))) return false;
    for (int d = 0; d < NDIMS; ++d)
        for (int m = 0; m < nmat; ++m) {
            double g = 0;
            for (int s = 0; s < NDIMS; ++s) g += inverse[d][s] * rhs[s * nmat + m];
            gradient[d * nmat + m] = g / det;
        }
    return true;
}

// One material's region of a donor cell in a piecewise-linear interface reconstruction.
struct InterfaceRegion {
    int material;
    HalfSpace plane;  // the material's side of its cut; unused in a cell's last region
    double scale;     // the material's volume over the region's volume; unused in a cell's last region
};

// The regions of each donor cell in cutting order. A cell with fewer than two regions keeps
// constant fractions.
struct FractionInterfaces {
    const array_t *coord = nullptr;
    const conn_t *connectivity = nullptr;
    int_vec first;  // per donor cell and one past the last, into region
    std::vector<InterfaceRegion> region;
};

HalfSpace complement(const HalfSpace &half_space)
{
    HalfSpace other = half_space;
    for (int d = 0; d < NDIMS; ++d) other.normal[d] = -half_space.normal[d];
    other.offset = -half_space.offset;
    return other;
}

// A material whose fraction in a cell does not exceed this is spread through the cell.
constexpr double interface_fraction_floor = 1e-9;

// A convex part of a cell as simplices with their volumes.
struct CellPieces {
    using Points = std::array<std::array<double, NDIMS>, NODES_PER_ELEM>;
    std::vector<Points> simplex;
    double_vec volume;

    void add(const Points &x)
    {
        double a[NDIMS][NDIMS];
        for (int i = 0; i < NDIMS; ++i)
            for (int d = 0; d < NDIMS; ++d) a[i][d] = x[i + 1][d] - x[0][d];
#ifdef THREED
        const double det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
                         + a[0][1] * (a[1][2] * a[2][0] - a[1][0] * a[2][2])
                         + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
        volume.push_back(std::abs(det) / 6);
#else
        volume.push_back(std::abs(a[0][0] * a[1][1] - a[0][1] * a[1][0]) / 2);
#endif
        simplex.push_back(x);
    }
    // Adds the part of x where the linear function with these vertex values is negative. Each
    // split is at the zero on the edge between the extreme values, as in
    // simplex_positive_fraction() and simplex_share().
    void add_negative(Points x, SimplexValues values)
    {
        const auto [lower, upper] = std::minmax_element(values.begin(), values.end());
        if (*lower >= 0.) return;
        if (*upper <= 0.) {
            add(x);
            return;
        }
        const int p = upper - values.begin();
        const int n = lower - values.begin();
        const double t = values[p] / (values[p] - values[n]);
        std::array<double, NDIMS> crossing;
        for (int d = 0; d < NDIMS; ++d) crossing[d] = x[p][d] + t * (x[n][d] - x[p][d]);
        const auto keep_p = x[p];
        const double value_p = values[p];
        x[p] = crossing;
        values[p] = 0.;
        add_negative(x, values);
        x[p] = keep_p;
        values[p] = value_p;
        x[n] = crossing;
        values[n] = 0.;
        add_negative(x, values);
    }
};

// Fraction of a simplex where the linear function with these vertex values is positive, as
// simplex_positive_fraction() gives it, in closed form from the sorted values v: the share
// below a level is piecewise polynomial in the level.
double simplex_share(SimplexValues v)
{
    std::sort(v.begin(), v.end());
    if (v[NDIMS] <= 0.) return 0.;
    if (v[0] >= 0.) return 1.;
#ifdef THREED
    if (v[1] >= 0.) return 1. + v[0] * v[0] * v[0] / ((v[1] - v[0]) * (v[2] - v[0]) * (v[3] - v[0]));
    if (v[2] <= 0.) return v[3] * v[3] * v[3] / ((v[3] - v[0]) * (v[3] - v[1]) * (v[3] - v[2]));
    // The plane cuts a quadrilateral; w is the level of the zero above v[1].
    const double a = v[1] - v[0], b = v[2] - v[0], c = v[3] - v[0], w = -v[1];
    return 1. - (a * a + w * (3 * a + w * (3 + w * (a - b - c) / ((b - a) * (c - a))))) / (b * c);
#else
    if (v[1] >= 0.) return 1. - v[0] * v[0] / ((v[1] - v[0]) * (v[2] - v[0]));
    return v[2] * v[2] / ((v[2] - v[0]) * (v[2] - v[1]));
#endif
}

// The offset c at which the fraction of a simplex where c + height is positive equals share, the
// inverse of simplex_share() from the sorted heights h. The share below the level
// -c grows as a power of the level from h[0] and from h[NDIMS]; in 3D the cubic between h[1] and
// h[2], where the plane cuts a quadrilateral, takes safeguarded Newton steps.
double simplex_offset(SimplexValues h, double share)
{
    std::sort(h.begin(), h.end());
    const double below = 1. - share;
#ifdef THREED
    const double a = h[1] - h[0], b = h[2] - h[0], c = h[3] - h[0];
    const double below_1 = a > 0. ? a * a / (b * c) : 0.;
    const double below_2 = h[3] > h[2] ? 1. - (c - b) * (c - b) / (c * (c - a)) : 1.;
    if (below <= below_1) return -(h[0] + portable::cbrt(below * a * b * c));
    if (below >= below_2) return -(h[3] - portable::cbrt(share * c * (c - a) * (c - b)));
    const double cubic = (a - b - c) / ((b - a) * (c - a));
    double lower = 0., upper = b - a;
    double w = (below - below_1) / (below_2 - below_1) * upper;
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double excess = (a * a + w * (3 * a + w * (3 + w * cubic))) / (b * c) - below;
        if (std::abs(excess) <= 4 * std::numeric_limits<double>::epsilon()) break;
        if (excess < 0) lower = w;
        else upper = w;
        const double slope = (3 * a + w * (6 + 3 * cubic * w)) / (b * c);
        double next = slope > 0 ? w - excess / slope : .5 * (lower + upper);
        if (!(next > lower && next < upper)) next = .5 * (lower + upper);
        const bool settled = std::abs(next - w) <= 4 * std::numeric_limits<double>::epsilon() * (b - a);
        w = next;
        if (settled) break;
    }
    return -(h[1] + w);
#else
    const double below_1 = (h[1] - h[0]) / (h[2] - h[0]);
    if (below <= below_1) return -(h[0] + std::sqrt(below * (h[1] - h[0]) * (h[2] - h[0])));
    return -(h[2] - std::sqrt(share * (h[2] - h[0]) * (h[2] - h[1])));
#endif
}

// Places the plane, whose origin and normal are set, so that its side of the pieces has the
// target volume, with the volume on its side from the pieces' vertex heights. A single piece
// takes the offset from simplex_offset(); several take Illinois regula falsi between the offsets
// that leave none and all of them on its side. Returns that volume, or 0 when the pieces do not
// exceed the target.
double place_plane(const CellPieces &pieces, HalfSpace &plane, double target, double cell_volume,
                   std::vector<SimplexValues> &heights)
{
    double lowest = std::numeric_limits<double>::infinity();
    double highest = -lowest;
    heights.resize(pieces.simplex.size());
    for (std::size_t k = 0; k < pieces.simplex.size(); ++k)
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            double height = 0;
            for (int d = 0; d < NDIMS; ++d) height += plane.normal[d] * (pieces.simplex[k][i][d] - plane.origin[d]);
            heights[k][i] = height;
            lowest = std::min(lowest, height);
            highest = std::max(highest, height);
        }
    if (pieces.simplex.size() == 1) {
        if (!(pieces.volume[0] > target && highest > lowest)) return 0;
        plane.offset = simplex_offset(heights[0], target / pieces.volume[0]);
        SimplexValues values;
        for (int i = 0; i < NODES_PER_ELEM; ++i) values[i] = plane.offset + heights[0][i];
        return pieces.volume[0] * simplex_share(values);
    }
    const auto excess = [&](double offset) {
        plane.offset = offset;
        double volume = 0;
        for (std::size_t k = 0; k < heights.size(); ++k) {
            SimplexValues values;
            for (int i = 0; i < NODES_PER_ELEM; ++i) values[i] = offset + heights[k][i];
            volume += pieces.volume[k] * simplex_share(values);
        }
        return volume - target;
    };
    double below = -highest, above = -lowest;
    double below_excess = -target, above_excess = excess(above);
    if (!(above_excess > 0)) return 0;
    double offset = above;
    int side = 0;
    for (int iteration = 0; iteration < 100; ++iteration) {
        offset = (below * above_excess - above * below_excess) / (above_excess - below_excess);
        if (!(offset > below && offset < above)) offset = .5 * (below + above);
        const double value = excess(offset);
        if (std::abs(value) <= 1e-13 * cell_volume || above - below <= 1e-13 * (highest - lowest))
            break;
        if (value < 0) {
            below = offset;
            below_excess = value;
            if (side < 0) above_excess *= .5;
            side = -1;
        } else {
            above = offset;
            above_excess = value;
            if (side > 0) below_excess *= .5;
            side = 1;
        }
    }
    return excess(offset) + target;
}

// LVIRA (Puckett 1991): turns the plane normal to minimize the sum over the neighbor cells of
// the squared difference between a neighbor's fraction of the material and its share on the
// plane's side, with the plane placed in the pieces of the cell by place_plane(). Gauss-Newton
// steps with Levenberg-Marquardt damping, in the plane tangent to the current normal, start from
// the given normal and keep only steps that lower the sum. They stop when a step lowers the sum
// by less than a millionth of it.
void fit_interface_normal(const CellPieces &pieces, HalfSpace &plane, double target, double cell_volume,
                          const array_t &coord, const conn_t &connectivity, const int_vec &neighbors,
                          const double_vec2D &fractions, int material, std::vector<SimplexValues> &heights)
{
    constexpr int P = NDIMS - 1;
    constexpr double step = 1e-6;  // finite-difference turn of the normal
    const int rows = neighbors.size();
    if (rows < NDIMS) return;
    const auto residuals = [&](const double *normal, double *r) {
        std::copy_n(normal, NDIMS, plane.normal);
        if (!(place_plane(pieces, plane, target, cell_volume, heights) > 0)) return false;
        for (int i = 0; i < rows; ++i) {
            const auto conn = connectivity[neighbors[i]];
            SimplexValues values;
            for (int j = 0; j < NODES_PER_ELEM; ++j) {
                double value = plane.offset;
                for (int d = 0; d < NDIMS; ++d) value += plane.normal[d] * (coord[conn[j]][d] - plane.origin[d]);
                values[j] = value;
            }
            r[i] = simplex_share(values) - fractions[neighbors[i]][material];
        }
        return true;
    };
    const auto turned = [](const double *normal, const double (*tangent)[NDIMS], const double *angle,
                           double *result) {
        double norm2 = 0;
        for (int d = 0; d < NDIMS; ++d) {
            result[d] = normal[d];
            for (int p = 0; p < P; ++p) result[d] += angle[p] * tangent[p][d];
            norm2 += result[d] * result[d];
        }
        for (int d = 0; d < NDIMS; ++d) result[d] /= std::sqrt(norm2);
    };
    const auto sum_squares = [rows](const double_vec &r) {
        double sum = 0;
        for (int i = 0; i < rows; ++i) sum += r[i] * r[i];
        return sum;
    };

    double normal[NDIMS];
    std::copy_n(plane.normal, NDIMS, normal);
    double_vec r(rows), trial(rows), jacobian(std::size_t(rows) * P);
    if (!residuals(normal, r.data())) {
        std::copy_n(normal, NDIMS, plane.normal);
        return;
    }
    double error = sum_squares(r);
    double damping = 1e-3;
    for (int iteration = 0; iteration < 30 && error > 0; ++iteration) {
        double tangent[P][NDIMS];
#ifdef THREED
        int axis = 0;
        for (int d = 1; d < NDIMS; ++d)
            if (std::abs(normal[d]) < std::abs(normal[axis])) axis = d;
        double norm2 = 0;
        for (int d = 0; d < NDIMS; ++d) {
            // normal x unit vector of the axis
            tangent[0][d] = (d == (axis + 1) % 3 ? normal[(axis + 2) % 3] :
                             d == (axis + 2) % 3 ? -normal[(axis + 1) % 3] : 0.);
            norm2 += tangent[0][d] * tangent[0][d];
        }
        for (int d = 0; d < NDIMS; ++d) tangent[0][d] /= std::sqrt(norm2);
        for (int d = 0; d < NDIMS; ++d)
            tangent[1][d] = normal[(d + 1) % 3] * tangent[0][(d + 2) % 3] - normal[(d + 2) % 3] * tangent[0][(d + 1) % 3];
#else
        tangent[0][0] = -normal[1];
        tangent[0][1] = normal[0];
#endif
        bool differentiable = true;
        for (int p = 0; p < P && differentiable; ++p) {
            double angle[P] = {}, shifted[NDIMS];
            angle[p] = step;
            turned(normal, tangent, angle, shifted);
            differentiable = residuals(shifted, trial.data());
            for (int i = 0; i < rows; ++i) jacobian[std::size_t(i) * P + p] = (trial[i] - r[i]) / step;
        }
        if (!differentiable) break;
        double a[P][P] = {}, g[P] = {};
        for (int i = 0; i < rows; ++i)
            for (int p = 0; p < P; ++p) {
                g[p] += jacobian[std::size_t(i) * P + p] * r[i];
                for (int q = 0; q < P; ++q) a[p][q] += jacobian[std::size_t(i) * P + p] * jacobian[std::size_t(i) * P + q];
            }
        bool sensitive = true;
        for (int p = 0; p < P; ++p) sensitive = sensitive && a[p][p] > 0;
        if (!sensitive) break;
        bool improved = false;
        const double previous = error;
        double length = 0;
        for (int attempt = 0; attempt < 10 && !improved; ++attempt) {
            double b[P][P], angle[P], candidate[NDIMS];
            for (int p = 0; p < P; ++p)
                for (int q = 0; q < P; ++q) b[p][q] = a[p][q] + (p == q ? damping * a[p][p] : 0.);
#ifdef THREED
            const double det = b[0][0] * b[1][1] - b[0][1] * b[1][0];
            angle[0] = -(b[1][1] * g[0] - b[0][1] * g[1]) / det;
            angle[1] = -(b[0][0] * g[1] - b[1][0] * g[0]) / det;
#else
            angle[0] = -g[0] / b[0][0];
#endif
            length = 0;
            for (int p = 0; p < P; ++p) length += angle[p] * angle[p];
            length = std::sqrt(length);
            turned(normal, tangent, angle, candidate);
            if (residuals(candidate, trial.data())) {
                const double candidate_error = sum_squares(trial);
                if (candidate_error < error) {
                    std::copy_n(candidate, NDIMS, normal);
                    std::swap(r, trial);
                    error = candidate_error;
                    damping = std::max(damping / 4, 1e-12);
                    improved = true;
                    continue;
                }
            }
            damping *= 4;
        }
        if (!improved || length < 1e-10 || previous - error <= 1e-6 * previous) break;
    }
    std::copy_n(normal, NDIMS, plane.normal);
}

// A donor repeated by the new mesh needs no material interface reconstruction.
std::vector<char> repeated_cells(const array_t &old_coord, const conn_t &old_connectivity,
                                 const array_t &new_coord, const conn_t &new_connectivity)
{
    const int nold = old_connectivity.size();
    array_t centers(nold);
    for (int e = 0; e < nold; ++e)
        for (int d = 0; d < NDIMS; ++d) {
            centers[e][d] = 0;
            for (int i = 0; i < NODES_PER_ELEM; ++i) centers[e][d] += old_coord[old_connectivity[e][i]][d] / NODES_PER_ELEM;
        }
    PointCloud cloud(centers);
    NANOKDTree tree(NDIMS, cloud);
    std::vector<char> repeated(nold, 0);
    for (std::size_t e = 0; e < new_connectivity.size(); ++e) {
        const auto cell = new_coord.view_const(new_connectivity[e]);
        double center[NDIMS] = {};
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int d = 0; d < NDIMS; ++d) center[d] += cell[i][d] / NODES_PER_ELEM;
        std::uint32_t nearest;
        double center_distance2;
        tree.knnSearch(center, 1, &nearest, &center_distance2);
        const auto donor = old_coord.view_const(old_connectivity[nearest]);
        if (match_simplex_vertices(donor,cell)) repeated[nearest] = 1;
    }
    return repeated;
}

// Piecewise-linear interface reconstruction (Youngs 1982) by nested dissection (Benson 2002):
// one material after another takes the side of a plane, placed so that this side of what remains
// of the cell has the material's volume, and the last material takes the rest. Each normal
// starts from the least-squares gradient of the material's fraction and turns to fit the
// neighbor fractions (LVIRA). Materials with stronger gradients are cut first. The
// MAX_OVERLAP_HALF_SPACES + 1 largest fractions above interface_fraction_floor share the cell
// in proportion to their fractions; any others are spread through the cell. A cell marked in
// skip keeps constant fractions.
FractionInterfaces fraction_interfaces(const array_t &coord, const conn_t &connectivity,
                                       const double_vec2D &fractions, const std::vector<char> &skip)
{
    const int nelem = connectivity.size();
    const int nmat = nelem > 0 ? fractions[0].size() : 0;
    const FractionStencil stencil = fraction_stencil(coord, connectivity);
    FractionInterfaces interfaces{&coord, &connectivity, int_vec(nelem + 1, 0), {}};
    double_vec rhs(NDIMS * nmat), gradient(NDIMS * nmat), magnitude(nmat);
    int_vec cut, neighbors;
    CellPieces remaining, rest;
    std::vector<SimplexValues> heights;
    for (int e = 0; e < nelem; ++e) {
        const std::size_t begin = interfaces.region.size();
        const auto &f = fractions[e];
        cut.clear();
        for (int m = 0; m < nmat; ++m)
            if (f[m] > interface_fraction_floor) cut.push_back(m);
        if (cut.size() > 1 && !skip[e] && fraction_gradient(stencil, connectivity, fractions, e, rhs, gradient)) {
            std::stable_sort(cut.begin(), cut.end(), [&](int a, int b) { return f[a] > f[b]; });
            if (cut.size() > MAX_OVERLAP_HALF_SPACES + 1) cut.resize(MAX_OVERLAP_HALF_SPACES + 1);
            double share = 0;
            for (int m : cut) {
                double norm2 = 0;
                for (int d = 0; d < NDIMS; ++d) norm2 += gradient[d * nmat + m] * gradient[d * nmat + m];
                magnitude[m] = std::sqrt(norm2);
                share += f[m];
            }
            std::stable_sort(cut.begin(), cut.end(), [&](int a, int b) { return magnitude[a] > magnitude[b]; });
            const auto cell = coord.view_const(connectivity[e]);
            CellPieces::Points corners;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                for (int d = 0; d < NDIMS; ++d) corners[i][d] = cell[i][d];
            remaining = {};
            remaining.add(corners);
            const double cell_volume = remaining.volume[0];
            const double length = portable::pow(cell_volume, 1. / NDIMS);
            neighbors.clear();
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                const int n = connectivity[e][i];
                for (int j = stencil.start[n]; j < stencil.start[n + 1]; ++j)
                    if (stencil.around[j] != e) neighbors.push_back(stencil.around[j]);
            }
            std::sort(neighbors.begin(), neighbors.end());
            neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
            bool complete = true;
            for (std::size_t k = 0; k + 1 < cut.size() && complete; ++k) {
                const int m = cut[k];
                // A fraction without a direction leaves the cell constant.
                if (!(magnitude[m] * length > interface_fraction_floor)) {
                    complete = false;
                    break;
                }
                HalfSpace plane;
                for (int d = 0; d < NDIMS; ++d) {
                    plane.origin[d] = stencil.center[e][d];
                    plane.normal[d] = gradient[d * nmat + m] / magnitude[m];
                }
                const double target = f[m] / share * cell_volume;
                fit_interface_normal(remaining, plane, target, cell_volume, coord, connectivity,
                                     neighbors, fractions, m, heights);
                const double region_volume = place_plane(remaining, plane, target, cell_volume, heights);
                if (!(region_volume > 0)) {
                    complete = false;
                    break;
                }
                interfaces.region.push_back({m, plane, f[m] * cell_volume / region_volume});
                // The next material divides what this plane leaves.
                rest = {};
                for (std::size_t j = 0; j < remaining.simplex.size(); ++j) {
                    SimplexValues values;
                    for (int i = 0; i < NODES_PER_ELEM; ++i) {
                        values[i] = plane.offset;
                        for (int d = 0; d < NDIMS; ++d)
                            values[i] += plane.normal[d] * (remaining.simplex[j][i][d] - plane.origin[d]);
                    }
                    rest.add_negative(remaining.simplex[j], values);
                }
                std::swap(remaining, rest);
            }
            if (complete)
                interfaces.region.push_back({cut.back(), {}, 0.});
            else
                interfaces.region.resize(begin);
        }
        interfaces.first[e + 1] = interfaces.region.size();
    }
    return interfaces;
}

std::optional<double> transfer_material_fractions(
    const Param &param, const Variables &var, int e, const double_vec2D &donors,
    const FractionInterfaces &interfaces, const std::vector<CellOverlap> &overlaps,
    const double_vec &old_porosity, double uncovered,
    const PrescribedInlet &side, const PrescribedInlet &bottom, const SimplexValues *swept_bottom,
    const double_vec2D &bulk_fractions, const ContentRemap &remap,
    std::vector<ContentRemap::PoreOverlap> &pores)
{
    auto &fractions = (*var.material_fractions)[e];
    const int nmat = fractions.size();
    const bool hydraulic = param.control.has_hydraulic_diffusion;
    // A cell that repeats an old cell takes that cell's fractions and porosity.
    const auto target = var.coord->view_const((*var.connectivity)[e]);
    const int whole = matching_cell_donor(overlaps,target,*interfaces.coord,*interfaces.connectivity);
    if (whole >= 0) {
        fractions = donors[whole];
        if (!hydraulic) return std::nullopt;
        return old_porosity.empty() ? param.ic.porosity.front() : old_porosity[whole];
    }
    double pore_volume = 0.;
    const bool coupled = !bulk_fractions.empty();
    double_vec material_volume(coupled ? nmat : 0);
    if (coupled) pores.resize(overlaps.size());
    HalfSpace half_spaces[MAX_OVERLAP_HALF_SPACES];
    for (std::size_t o = 0; o < overlaps.size(); ++o) {
        const auto &[old, intersection] = overlaps[o];
        // The overlap pass omits the porosity buffer for a uniform seed.
        const double phi = coupled || !hydraulic ? 0. : old_porosity.empty() ?
            param.ic.porosity.front() : old_porosity[old];
        const double volume = intersection.volume;
        const auto &shares = coupled ? bulk_fractions[old] : donors[old];
        auto &destination = coupled ? material_volume : fractions;
        if (coupled) std::fill(material_volume.begin(), material_volume.end(), 0.);
        pore_volume += volume * phi;
        for (int m = 0; m < nmat; ++m)
            destination[m] += volume * (1. - phi) * shares[m];
        const int begin = interfaces.first[old];
        const int end = interfaces.first[old + 1];
        // Each region but the last gives its material in proportion to the region's part of the
        // overlap, and the last material gives up what that adds to the constant transfer above.
        if (end - begin >= 2) {
            const auto donor = interfaces.coord->view_const((*interfaces.connectivity)[old]);
            const int last = interfaces.region[end - 1].material;
            double moved = 0;
            for (int k = 0; k + 1 < end - begin; ++k) {
                const auto &region = interfaces.region[begin + k];
                half_spaces[k] = region.plane;
                const double inside = clipped_simplex_volume(donor, target, half_spaces, k + 1,
                                       nullptr, intersection.pad_faces);
                const double change = (1. - phi) * (region.scale * inside - volume * shares[region.material]);
                // Coupled transfer has a separate buffer per overlap. Use
                // the measured region directly so an empty cut stays empty.
                if (coupled) destination[region.material] = region.scale * inside;
                else destination[region.material] += change;
                moved += change;
                half_spaces[k] = complement(region.plane);
                if (coupled && remap.pore_group(param,region.material) != remap.pore_group(param,last))
                    pores[o].reconstructed = true;
            }
            destination[last] -= moved;
            // Subtraction can leave a positive residue on the empty side
            // of a cut, 1e-14 of the new cell at 4000 cell sizes from the
            // origin. A trace of intact solid would carry a filling
            // history. Check its support before moving any water.
            const double cell_volume = (*var.volume)[e];
            if (coupled && destination[last] > 0. && destination[last] <= 1e-12 * cell_volume &&
                clipped_simplex_volume(donor, target, half_spaces, end - begin - 1,
                                       nullptr, intersection.pad_faces) <=
                    64 * std::numeric_limits<double>::epsilon() * cell_volume)
                destination[last] = 0.;
        }
        if (coupled) {
            for (int m = 0; m < nmat; ++m) {
                const double material = std::max(0.,material_volume[m]);
                const auto group = remap.pore_group(param,m);
                const double pore = material*remap.pore_fraction(old,group);
                pores[o].volume[group] += material;
                pore_volume += pore;
                fractions[m] += material-pore;
            }
        }
    }
    // The last region of a cell meets its overlap only to roundoff.
    for (double &f : fractions) f = std::max(f, 0.);

    const double volume = (*var.volume)[e];
    const auto *side_plane = side.material >= 0 ? &side.plane : nullptr;
    const auto *bottom_plane = bottom.material >= 0 && !swept_bottom ? &bottom.plane : nullptr;
    if (side_plane || bottom.material >= 0) {
        auto [side_fraction, bottom_fraction] =
            inlet_fractions(var, (*var.connectivity)[e], side_plane, bottom_plane);
        if (swept_bottom)
            bottom_fraction = std::accumulate(swept_bottom->begin(),swept_bottom->end(),0.);
        const auto add_inlet = [&](double fraction, int material) {
            if (fraction <= 0.) return;
            const double phi = hydraulic ? param.ic.porosity[material] : 0.;
            pore_volume += volume * fraction * phi;
            fractions[material] += volume * fraction * (1. - phi);
        };
        add_inlet(side_fraction, side.material);
        add_inlet(bottom_fraction, bottom.material);
        uncovered -= volume * (side_fraction + bottom_fraction);
        if (uncovered < -1e-9 * volume)
            die(EXIT_MESH_QUALITY, "Material inlets exceed the uncovered volume.");
    }
    const auto &markers = (*var.elemmarkers)[e];
    if (uncovered >= 1e-12 * volume) {
        const double phi = hydraulic ? initial_porosity(param.ic, markers) : 0.;
        pore_volume += uncovered * phi;
        add_marker_fractions(markers, uncovered * (1. - phi), fractions);
    }

    const double solid_volume = std::accumulate(fractions.begin(), fractions.end(), 0.);
    const double total = solid_volume + pore_volume;
    if (!(total > 0.) || !std::isfinite(total) || pore_volume < 0. || solid_volume < 0.)
        die(EXIT_MESH_QUALITY, "Missing or invalid volume in material remapping.");
    if (solid_volume > 0.) {
        double &largest = *std::max_element(fractions.begin(),fractions.end());
        // Apply the same resolution limit as interface reconstruction. Keep
        // the total solid volume by returning unresolved shares to the largest region.
        const double unresolved = coupled ? 0. : interface_fraction_floor*solid_volume;
        for (double &f : fractions)
            if (&f != &largest && f <= unresolved) {
                largest += f;
                f = 0;
            }
        for (double &f : fractions) f /= solid_volume;
    } else {
        // A pore-only cell has no solid inventory. Keep its constitutive
        // material label available from the replenished markers.
        add_marker_fractions(markers, 1., fractions);
    }
    if (hydraulic) return pore_volume / total;
    return std::nullopt;
}

// A componentwise mask cannot represent the tangent plane of a curved boundary.
void project_onto_free_directions(const VelocityConstraints &constraints, int n, double *v)
{
    const auto P = constraints.projector[n];
    double x[NDIMS] = {};
    for (int a = 0; a < NDIMS; ++a)
        for (int b = 0; b < NDIMS; ++b) x[a] += P[a*NDIMS+b] * v[b];
    std::copy(x, x + NDIMS, v);
}

std::unique_ptr<array_t> donor_stress_acceleration(const Param &param, Variables &var,
                                                  double &platen_acceleration)
{
    update_force(param, var, *var.force, *var.force_residual, *var.tmp_result, nullptr, 0., false);

    if (param.bc.vbc_z1 == 8 && !var.bnodes[iboundz1]->empty()) {
        const int n = var.bnodes[iboundz1]->front();
        platen_acceleration = (*var.force)[n][NDIMS-1] / (*var.mass)[n];
    }

    auto acceleration = std::make_unique<array_t>(var.nnode, 0.);
    VelocityConstraints constraints(var.nnode);
    build_velocity_constraints(param, var, constraints, true);
    int_vec free_nodes, boundary_nodes;
    for (int n = 0; n < var.nnode; ++n) {
        double a[NDIMS];
        for (int d = 0; d < NDIMS; ++d) a[d] = (*var.force)[n][d] / (*var.mass)[n];
        if (constraints.free_rank[n] == NDIMS)
            free_nodes.push_back(n);
        else {
            project_onto_free_directions(constraints, n, a);
            boundary_nodes.push_back(n);
        }
        for (int d = 0; d < NDIMS; ++d) (*acceleration)[n][d] = a[d];
    }
    if (free_nodes.empty() || boundary_nodes.empty()) return acceleration;

    // Extend only the constrained part from the nearest interior node. Together
    // with the free part this reproduces constant acceleration under P1 transfer.
    array_t points(free_nodes.size());
    for (std::size_t i = 0; i < free_nodes.size(); ++i)
        for (int d = 0; d < NDIMS; ++d)
            points[i][d] = (*var.coord)[free_nodes[i]][d];
    PointCloud cloud(points);
    NANOKDTree interior_tree(NDIMS, cloud);
    for (int n : boundary_nodes) {
        double position[NDIMS];
        for (int d = 0; d < NDIMS; ++d) position[d] = (*var.coord)[n][d];
        std::uint32_t neighbor;
        double distance2;
        interior_tree.knnSearch(position, 1, &neighbor, &distance2);
        const auto a = (*acceleration)[free_nodes[neighbor]];
        const auto P = constraints.projector[n];
        for (int d = 0; d < NDIMS; ++d)
            for (int k = 0; k < NDIMS; ++k)
                (*acceleration)[n][d] += ((d == k) - P[d*NDIMS+k]) * a[k];
    }
    return acceleration;
}

// Orthogonal projection onto the platen's shared vertical displacement.
void project_platen_components(const int_vec &nodes, double_vec &v)
{
    double mean = 0.;
    for (int n : nodes) mean += v[n*NDIMS + NDIMS - 1];
    mean /= nodes.size();
    for (int n : nodes) v[n*NDIMS + NDIMS - 1] = mean;
}

// Rebuilt cells that share a node form a patch; a patch's correction touches only its cells.
// Patches share no node and no cell.
struct StressPatches {
    std::vector<int_vec> cells;     // per patch, ascending
    std::vector<int_vec> nodes;     // per patch, ascending
    std::vector<int_vec> constrained; // nodes requiring projection at every CG step
    std::vector<int_vec> platen;    // per patch, its platen nodes in the platen's order
};

int find_root(int_vec &parent, int i)
{
    while (parent[i] != i) i = parent[i] = parent[parent[i]];
    return i;
}

// Orthonormal nodal motions that leave every rebuilt cell rigid and meet the velocity
// constraints, patch by patch. Rebuilt cells that share a facet move as one rigid part; parts
// agree where they share a node, and the platen's nodes in a patch share one vertical motion.
// These motions change no rebuilt cell's strain, so a patch's force mismatch along them is out
// of reach of its stress.
std::vector<std::vector<double_vec>> patch_rigid_motions(const Variables &var, const VelocityConstraints &constraints,
                                                          const std::vector<char> &rebuilt,
                                                          const StressPatches &patches)
{
    constexpr int count = NDIMS * (NDIMS + 1) / 2;
    const array_t &x = *var.coord;
    int_vec part(var.nelem);
    for (int e = 0; e < var.nelem; ++e) part[e] = e;
    for (const int_vec &nodes : patches.nodes)
        for (int n : nodes) {
            const int *support = var.support.patch(n);
            for (int i = 0; i < var.support.size(n); ++i) {
                const int a = support[i];
                if (!rebuilt[a]) continue;
                const auto ca = (*var.connectivity)[a];
                for (int j = i + 1; j < var.support.size(n); ++j) {
                    const int b = support[j];
                    if (!rebuilt[b]) continue;
                    const auto cb = (*var.connectivity)[b];
                    int shared = 0;
                    for (int p = 0; p < NODES_PER_ELEM; ++p)
                        for (int q = 0; q < NODES_PER_ELEM; ++q) shared += ca[p] == cb[q];
                    if (shared == NDIMS) part[find_root(part, a)] = find_root(part, b);
                }
            }
        }

    const auto orthogonalize = [](auto &v, const auto &basis) {
        for (const auto &u : basis) {
            const double component = std::inner_product(v.begin(), v.end(), u.begin(), 0.);
            for (std::size_t i = 0; i < v.size(); ++i) v[i] -= component * u[i];
        }
    };
    constexpr double rank_tolerance = 1e-12;
    std::vector<std::vector<double_vec>> motions(patches.nodes.size());
    for (std::size_t p = 0; p < patches.nodes.size(); ++p) {
        const int_vec &nodes = patches.nodes[p];
        // The parts of each patch node, numbered within the patch in order of first appearance.
        std::vector<int_vec> node_parts(nodes.size());
        int_vec roots;
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            const int *support = var.support.patch(nodes[i]);
            for (int k = 0; k < var.support.size(nodes[i]); ++k) {
                if (!rebuilt[support[k]]) continue;
                const int root = find_root(part, support[k]);
                const auto at = std::find(roots.begin(), roots.end(), root);
                const int slot = at - roots.begin();
                if (at == roots.end()) roots.push_back(root);
                if (std::find(node_parts[i].begin(), node_parts[i].end(), slot) == node_parts[i].end())
                    node_parts[i].push_back(slot);
            }
            std::sort(node_parts[i].begin(), node_parts[i].end());
        }
        const int size = count * int(roots.size());
        const auto origin = x[nodes.front()];
        double length = 0.;
        for (int n : nodes)
            for (int d = 0; d < NDIMS; ++d)
                length = std::max(length, std::fabs(x[n][d] - origin[d]));

        // The rigid motion of one part at node n, direction d.
        using Row = std::array<double, count>;
        const auto row = [&](int n, int d) {
            Row v = {};
            v[d] = 1.;
            int rotation = NDIMS;
            for (int a = 0; a < NDIMS; ++a)
                for (int b = a + 1; b < NDIMS; ++b, ++rotation) {
                    if (d == a) v[rotation] = -(x[n][b] - origin[b]) / length;
                    if (d == b) v[rotation] =  (x[n][a] - origin[a]) / length;
                }
            return v;
        };
        const auto constrain = [&](auto v, auto &basis) {
            orthogonalize(v, basis);
            orthogonalize(v, basis);
            const double norm = std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.));
            if (norm <= rank_tolerance) return;
            for (double &value : v) value /= norm;
            basis.push_back(std::move(v));
        };
        // Reduce (I-P)u = 0 within each rigid part before joining the parts.
        // A shared node needs the constraint only once, on its first part.
        std::vector<std::vector<Row>> rows(roots.size());
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            const int n = nodes[i];
            if (constraints.free_rank[n] == NDIMS) continue;
            const auto P = constraints.projector[n];
            for (int d = 0; d < NDIMS; ++d) {
                Row v = {};
                for (int a = 0; a < NDIMS; ++a) {
                    const double weight = (d == a) - P[d*NDIMS+a];
                    const Row r = row(n, a);
                    for (int k = 0; k < count; ++k) v[k] += weight * r[k];
                }
                rows[node_parts[i][0]].push_back(v);
            }
        }
        std::vector<double_vec> constrained;
        for (std::size_t j = 0; j < rows.size(); ++j) {
            // Pivot before normalizing. Nearly parallel boundary normals can
            // otherwise turn roundoff into a constraint on a rigid rotation.
            std::vector<Row> basis;
            while (basis.size() < count) {
                Row pivot = {};
                double largest = rank_tolerance * rank_tolerance;
                for (Row &v : rows[j]) {
                    if (!basis.empty()) {
                        const Row &q = basis.back();
                        const double dot = std::inner_product(v.begin(), v.end(), q.begin(), 0.);
                        for (int k = 0; k < count; ++k) v[k] -= dot * q[k];
                    }
                    const double norm2 = std::inner_product(v.begin(), v.end(), v.begin(), 0.);
                    if (norm2 > largest) {
                        largest = norm2;
                        pivot = v;
                    }
                }
                const auto rank = basis.size();
                constrain(pivot, basis);
                if (basis.size() == rank) break;
                constrained.emplace_back(size, 0.);
                std::copy(basis.back().begin(), basis.back().end(), constrained.back().begin() + count*j);
            }
        }
        const auto full = [&] { return int(constrained.size()) == size; };
        const auto part_row = [&](int n, int d, int slot) {
            double_vec v(size, 0.);
            const Row r = row(n, d);
            std::copy(r.begin(), r.end(), v.begin() + count*slot);
            return v;
        };
        for (std::size_t i = 0; i < nodes.size() && !full(); ++i)
            for (std::size_t j = 1; j < node_parts[i].size(); ++j)
                for (int d = 0; d < NDIMS && !full(); ++d) {
                    double_vec v = part_row(nodes[i], d, node_parts[i][0]);
                    const double_vec other = part_row(nodes[i], d, node_parts[i][j]);
                    for (int k = 0; k < size; ++k) v[k] -= other[k];
                    constrain(std::move(v), constrained);
                }
        const auto local_node = [&](int n) {
            return std::lower_bound(nodes.begin(), nodes.end(), n) - nodes.begin();
        };
        const int_vec &platen = patches.platen[p];
        if (!platen.empty() && !full()) {
            const double_vec base = part_row(platen.front(), NDIMS - 1, node_parts[local_node(platen.front())][0]);
            for (int n : platen) {
                double_vec v = part_row(n, NDIMS - 1, node_parts[local_node(n)][0]);
                for (int k = 0; k < size; ++k) v[k] -= base[k];
                constrain(std::move(v), constrained);
                if (full()) break;
            }
        }
        if (full()) continue;

        auto &modes = motions[p];
        auto basis = std::move(constrained);
        // The diagonal of the remaining coefficient-space projector gives
        // the squared norm of each projected coordinate axis. Pivot on its
        // largest entry so a nearly dependent axis cannot amplify roundoff
        // and displace a true rigid mode after mapping to nodal values.
        double_vec axis_norm2(size, 1.);
        for (const double_vec &direction : basis)
            for (int k = 0; k < size; ++k) axis_norm2[k] -= direction[k] * direction[k];
        for (int k = 0; k < size && int(basis.size()) < size; ++k) {
            const auto pivot = std::max_element(axis_norm2.begin(), axis_norm2.end());
            if (*pivot <= rank_tolerance * rank_tolerance) break;
            double_vec coefficients(size, 0.);
            coefficients[pivot - axis_norm2.begin()] = 1.;
            *pivot = 0.;
            orthogonalize(coefficients, basis);
            orthogonalize(coefficients, basis);
            const double coefficient_norm = std::sqrt(std::inner_product(
                coefficients.begin(), coefficients.end(), coefficients.begin(), 0.));
            if (coefficient_norm <= rank_tolerance) continue;
            for (int i = 0; i < size; ++i) {
                coefficients[i] /= coefficient_norm;
                axis_norm2[i] -= coefficients[i] * coefficients[i];
            }
            double_vec mode(nodes.size()*NDIMS);
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                const int n = nodes[i];
                const auto part = coefficients.begin() + count*node_parts[i][0];
                for (int d = 0; d < NDIMS; ++d) {
                    const Row r = row(n, d);
                    mode[i*NDIMS+d] = std::inner_product(r.begin(), r.end(), part, 0.);
                }
                if (constraints.free_rank[n] < NDIMS) project_onto_free_directions(constraints, n, &mode[i*NDIMS]);
            }
            basis.push_back(std::move(coefficients));
            if (!platen.empty()) {
                // The platen's shared vertical motion, the mean of its nodes' vertical components.
                double mean = 0.;
                for (int n : platen)
                    mean += mode[local_node(n)*NDIMS + NDIMS - 1];
                mean /= platen.size();
                for (int n : platen)
                    mode[local_node(n)*NDIMS + NDIMS - 1] = mean;
            }
            orthogonalize(mode, modes);
            orthogonalize(mode, modes);
            const double norm = std::sqrt(std::inner_product(mode.begin(), mode.end(), mode.begin(), 0.));
            if (norm <= rank_tolerance * std::sqrt(double(nodes.size()))) continue;
            for (double &value : mode) value /= norm;
            modes.push_back(std::move(mode));
        }
    }
    return motions;
}

// Calls body(i) for each i in [0, n) on the OpenMP threads, for a loop inside a lambda. Compilers
// mishandle a lambda's captured variables in the clauses of a default(none) loop: g++ 8.3 refuses
// them, and nvc++ 25.7 can compile a nested lambda's loop into wrong code. A body writes only to
// entries of its own i and to its own variables.
template <class Body>
void parallel_for(int n, const Body &body)
{
    #pragma omp parallel for default(none) shared(body) firstprivate(n)
    for (int i = 0; i < n; ++i) body(i);
}

// The force solve works with the Frobenius projection onto the yield surface.
// G is the symmetric gradient; the trial stress is P(sigma0 + G lambda).
// The same tensor metric defines both the objective and the yield projection.
struct StressRemapSolver {
    // A patch can expand to three layers of adjacent cells when its nonlinear
    // force target is unmet. The CG budget also grows with the patch dimension.
    static constexpr int max_rings = 3;
    static constexpr int max_newton_steps = 50;
    static constexpr std::size_t min_cg_iterations = 2000;
    // Relative force tolerance and floor for cancellation of large cell loads.
    static constexpr double relative_tolerance = 1e-10;
    static constexpr double roundoff_tolerance = 1e-14;
    // Start with this share of the identity in the yield derivative.
    static constexpr double initial_regularization = 1e-3;

    enum class SolveResult { matched, unmet, cg_failed };
    using Gradients = double[NDIMS][NODES_PER_ELEM];
    static constexpr int width = NSTR + 1;
    using Cell = std::array<double, width>;

    Variables &var;
    const array_t &acceleration;
    const std::vector<char> &rebuilt;
    const double platen_acceleration;
    const bool has_platen, has_yield, plane_strain;
    const int component_count;
    VelocityConstraints constraints;
    std::unique_ptr<Gradients[]> gradient;
    std::vector<char> active_cells;
    std::vector<Cell> overlap_stress, corrected_stress;
    std::vector<MatProps::Strength> strength;
    std::vector<YieldProjection> projection;
    std::vector<std::array<double, NODES_PER_ELEM * NDIMS>> element_force;
    double_vec cell_objective, inverse_diagonal, force_target, load_scale;
    StressPatches patches;
    std::vector<std::vector<double_vec>> modes;
    std::vector<int_vec> dofs;
    int free_nodes = 0;

    double regularization = initial_regularization;
    double_vec cg_residual, direction, applied, rigid_components;
    double_vec multiplier, residual, trial, delta, trial_residual;
    int cg_iterations = 0;

    StressRemapSolver(const Param &param, Variables &var_, const array_t &acceleration_,
                      const std::vector<char> &rebuilt_, double platen_acceleration_)
        : var(var_), acceleration(acceleration_), rebuilt(rebuilt_), platen_acceleration(platen_acceleration_),
          has_platen(param.bc.vbc_z1 == 8), has_yield((param.mat.rheol_type & MatProps::rh_plastic) != 0),
          plane_strain(param.mat.is_plane_strain), component_count(var.nnode * NDIMS),
          constraints(var.nnode), gradient(std::make_unique<Gradients[]>(var.nelem)),
          active_cells(rebuilt), overlap_stress(var.nelem), corrected_stress(var.nelem),
          strength(has_yield ? var.nelem : 0), projection(has_yield ? var.nelem : 0),
          element_force(var.nelem), cell_objective(var.nelem), cg_residual(component_count, 0.),
          direction(component_count, 0.), applied(component_count, 0.), multiplier(component_count, 0.),
          residual(component_count, 0.), trial(component_count, 0.), delta(component_count, 0.),
          trial_residual(component_count, 0.)
    {
        build_velocity_constraints(param, var, constraints, true);
        for (int e = 0; e < var.nelem; ++e) get_shape_gradients(var, e, gradient[e]);
        // A rate-and-state cell keeps its transferred friction coefficient, its strength at the
        // last step.
        const bool rate_state = (param.mat.rheol_type & MatProps::rh_rsf) != 0;
        for (int e = 0; e < var.nelem; ++e) {
            for (int i = 0; i < NSTR; ++i) overlap_stress[e][i] = (*var.stress)[e][i];
            overlap_stress[e][NSTR] = plane_strain ? (*var.stressyy)[e] : 0.;
            corrected_stress[e] = overlap_stress[e];
            if (!has_yield) continue;
            const double pls = (*var.plstrain)[e];
            strength[e] = rate_state
                ? var.mat->rsf_strength_piece(e, pls, 0., (*var.state_variable)[e], (*var.dyn_fric_coeff)[e],
                                              param.mat.state_var_model, true).strength
                : var.mat->strength_here(e, pls).strength;
            if (param.control.has_hydraulic_diffusion && hydraulic_element(*var.mat, e)) {
                const auto pressure = element_pressure<false>(var,e,*var.ppressure,*var.pending_pressure_drop,
                                                               false,true);
                double pore_pressure = var.mat->failure_pressure_coeff(e)*pressure.equivalent;
                if (var.mat->has_opening_material_fraction(e)) {
                    const double b = var.mat->pore_frame(e).plastic;
                    double filled_pressure = 0.;
                    for (int i = 0; i < NODES_PER_ELEM; ++i) {
                        const int n = (*var.connectivity)[e][i];
                        filled_pressure += (*var.ppressure)[n] *
                            (*var.water_saturation_in_new_pores)[n] / NODES_PER_ELEM;
                    }
                    pore_pressure += b*(filled_pressure-pressure.equivalent);
                }
                apply_pore_pressure_to_strength(strength[e],pore_pressure);
            }
        }
    }

    // Count each shear component twice in the flattened tensor inner product.
    static double frobenius(const double *a, const double *b)
    {
        double sum = 0.;
        for (int i = 0; i < width; ++i) sum += (i >= NDIMS && i < NSTR ? 2. : 1.) * a[i] * b[i];
        return sum;
    }

    // h = G u on cell e, including the out-of-plane slot.
    void symmetric_gradient(int e, const double_vec &u, double *h) const
    {
        const auto conn = (*var.connectivity)[e];
        const auto &g = gradient[e];
        int shear = NDIMS;
        for (int a = 0; a < NDIMS; ++a)
            for (int b = a; b < NDIMS; ++b) {
                double component = 0.;
                for (int i = 0; i < NODES_PER_ELEM; ++i)
                    component += u[conn[i]*NDIMS+a]*g[b][i] + u[conn[i]*NDIMS+b]*g[a][i];
                h[a == b ? a : shear++] = .5 * component;
            }
        h[NSTR] = 0.;
    }

    // Compute the nodal forces of cell e and store them in element order.
    void element_load(int e, const double *h, double scale)
    {
        const auto &g = gradient[e];
        double t[NDIMS][NDIMS];
        int shear = NDIMS;
        for (int a = 0; a < NDIMS; ++a)
            for (int b = a; b < NDIMS; ++b) t[a][b] = t[b][a] = h[a == b ? a : shear++];
        const double factor = scale * (*var.volume)[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int a = 0; a < NDIMS; ++a) {
                double component = 0.;
                for (int b = 0; b < NDIMS; ++b) component += t[a][b] * g[b][i];
                element_force[e][i*NDIMS+a] = factor * component;
            }
    }

    double dot(int p, const double_vec &a, const double_vec &b) const
    {
        double sum = 0.;
        for (int i : dofs[p]) sum += a[i] * b[i];
        return sum;
    }

    double project_constraints(int p, double_vec &r)
    {
        for (int n : patches.constrained[p]) project_onto_free_directions(constraints, n, &r[n*NDIMS]);
        // Pair the sum of a patch's top vertical forces with one platen displacement.
        if (!patches.platen[p].empty()) project_platen_components(patches.platen[p], r);
        // The modes are orthonormal. Compute their coefficients independently,
        // then subtract them in a fixed order on disjoint ranges of the patch.
        const auto &basis = modes[p];
        if (basis.empty()) return 0.;
        const auto &index = dofs[p];
        rigid_components.resize(basis.size());
        parallel_for(basis.size(), [&](int j) {
            double component = 0.;
            for (std::size_t k = 0; k < index.size(); ++k) component += r[index[k]] * basis[j][k];
            rigid_components[j] = component;
        });
        parallel_for(basis.size(), [&](int block) {
            const std::size_t begin = index.size()*block / basis.size();
            const std::size_t end = index.size()*(block+1) / basis.size();
            for (std::size_t j = 0; j < basis.size(); ++j)
                for (std::size_t k = begin; k < end; ++k)
                    r[index[k]] -= rigid_components[j] * basis[j][k];
        });
        return std::inner_product(rigid_components.begin(), rigid_components.end(), rigid_components.begin(), 0.);
    }

    // Sum the cell contributions in the same order at every thread count.
    void gather_force(int p, double_vec &out) const
    {
        const int_vec &nodes = patches.nodes[p];
        const int nnodes = nodes.size();
        parallel_for(nnodes, [&](int j) {
            const int n = nodes[j];
            const int npatch = var.support.size(n);
            const int *patch = var.support.patch(n);
            const int *local = var.support.local(n);
            for (int a = 0; a < NDIMS; ++a) {
                double sum = 0.;
                for (int k = 0; k < npatch; ++k) sum += element_force[patch[k]][local[k]*NDIMS+a];
                out[n*NDIMS+a] = sum;
            }
        });
    }

    // Build the connected patches, set their force targets and return the
    // squared component of the target along the patches' rigid modes.
    double build_patches()
    {
        std::vector<char> patch_node(var.nnode, 0);
        for (int e = 0; e < var.nelem; ++e)
            if (active_cells[e])
                for (int i = 0; i < NODES_PER_ELEM; ++i) patch_node[(*var.connectivity)[e][i]] = 1;
        inverse_diagonal.assign(component_count, 0.);
        force_target.assign(component_count, 0.);
        for (int e = 0; e < var.nelem; ++e) {
            if (!active_cells[e]) continue;
            const auto conn = (*var.connectivity)[e];
            const double volume = (*var.volume)[e];
            const auto &g = gradient[e];
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                double norm2 = 0.;
                for (int d = 0; d < NDIMS; ++d) norm2 += g[d][i] * g[d][i];
                for (int d = 0; d < NDIMS; ++d)
                    inverse_diagonal[conn[i]*NDIMS+d] += .5 * volume * (norm2 + g[d][i] * g[d][i]);
            }
        }
        // Patches: the cells in active_cells joined through shared nodes.
        patches = StressPatches();
        int_vec parent(var.nelem);
        for (int e = 0; e < var.nelem; ++e) parent[e] = e;
        for (int n = 0; n < var.nnode; ++n) {
            if (!patch_node[n]) continue;
            const int *support = var.support.patch(n);
            int first = -1;
            for (int k = 0; k < var.support.size(n); ++k) {
                if (!active_cells[support[k]]) continue;
                if (first < 0) first = support[k];
                else parent[find_root(parent, support[k])] = find_root(parent, first);
            }
        }
        // The platen has one vertical DOF shared by all its active cells.
        // Join their solve supports without adding untouched cells.
        if (has_platen) {
            int plate_cell = -1;
            for (int n : *var.bnodes[iboundz1]) {
                const int *support = var.support.patch(n);
                for (int k = 0; k < var.support.size(n); ++k) {
                    const int e = support[k];
                    if (!active_cells[e]) continue;
                    if (plate_cell < 0) plate_cell = e;
                    else parent[find_root(parent,e)] = find_root(parent,plate_cell);
                }
            }
        }
        int_vec patch_of_root(var.nelem, -1), node_patch(var.nnode, -1);
        for (int n = 0; n < var.nnode; ++n) {
            if (!patch_node[n]) continue;
            const int *support = var.support.patch(n);
            int root = -1;
            for (int k = 0; k < var.support.size(n) && root < 0; ++k)
                if (active_cells[support[k]]) root = find_root(parent, support[k]);
            if (patch_of_root[root] < 0) {
                patch_of_root[root] = patches.nodes.size();
                patches.cells.emplace_back();
                patches.nodes.emplace_back();
                patches.constrained.emplace_back();
                patches.platen.emplace_back();
            }
            node_patch[n] = patch_of_root[root];
            patches.nodes[node_patch[n]].push_back(n);
            if (constraints.free_rank[n] < NDIMS) patches.constrained[node_patch[n]].push_back(n);
        }
        for (int e = 0; e < var.nelem; ++e)
            if (active_cells[e]) patches.cells[node_patch[(*var.connectivity)[e][0]]].push_back(e);
        if (has_platen)
            for (int n : *var.bnodes[iboundz1])
                if (patch_node[n]) patches.platen[node_patch[n]].push_back(n);

        free_nodes = 0;
        for (int n = 0; n < var.nnode; ++n) {
            if (!patch_node[n]) continue;
            const bool free = constraints.free_rank[n] != 0;
            free_nodes += free;
            for (int d = 0; d < NDIMS; ++d) {
                const int i = n*NDIMS+d;
                inverse_diagonal[i] = free ? 1. / inverse_diagonal[i] : 0.;
                if (free) force_target[i] = (*var.force)[n][d] - (*var.mass)[n] * acceleration[n][d];
            }
        }
        if (has_platen) {
            double plate_residual = 0;
            for (int n : *var.bnodes[iboundz1])
                plate_residual += (*var.force)[n][NDIMS-1] - (*var.mass)[n]*platen_acceleration;
            for (const int_vec &plate : patches.platen)
                if (!plate.empty())
                    for (int n : plate) force_target[n*NDIMS+NDIMS-1] = plate_residual/plate.size();
        }
        // Symmetric stress does no work on a rigid motion. Retain only the part
        // of the transferred force target that stress can change.
        modes = patch_rigid_motions(var, constraints, active_cells, patches);
        // Each patch is a separate problem on its own nodal components, ascending.
        const int npatches = patches.nodes.size();
        dofs.assign(npatches, int_vec());
        for (int p = 0; p < npatches; ++p)
            for (int n : patches.nodes[p])
                for (int d = 0; d < NDIMS; ++d) dofs[p].push_back(n*NDIMS+d);
        double rigid_mismatch2 = 0.;
        for (int p = 0; p < npatches; ++p) {
            rigid_mismatch2 += project_constraints(p, force_target);
            if (!std::isfinite(dot(p, force_target, force_target)) || !std::isfinite(rigid_mismatch2))
                die(EXIT_RUNTIME_NAN, "Invalid force target in conservative stress remapping.");
        }
        // Scale the rounding floor before cell loads cancel, as they can in equilibrium. The
        // floor counts every cell element_load on a patch node; the cells outside active_cells then carry no
        // contribution, since their stress stays fixed.
        parallel_for(var.nelem, [&](int e) {
            element_load(e, overlap_stress[e].data(), 1.);
            for (double &component : element_force[e]) component = std::abs(component);
        });
        double_vec magnitude(component_count, 0.);
        load_scale.assign(npatches, 0.);
        for (int p = 0; p < npatches; ++p) {
            gather_force(p, magnitude);
            for (int n : patches.nodes[p])
                for (int d = 0; d < NDIMS; ++d)
                    if (constraints.projector[n][d*NDIMS+d] == 0.) magnitude[n*NDIMS+d] = 0.;
            load_scale[p] = std::sqrt(dot(p, magnitude, magnitude));
        }
        for (int e = 0; e < var.nelem; ++e)
            if (!active_cells[e]) element_force[e].fill(0.);
        return rigid_mismatch2;
    }

    // Project the trial stress and assemble the dual value and residual.
    double evaluate_dual(int p, const double_vec &multiplier, double_vec &patch_residual, int &moved)
    {
        const int_vec &cells = patches.cells[p];
        const int ncells = cells.size();
        parallel_for(ncells, [&](int c) {
            const int e = cells[c];
            double w[width], v[width], z[width], change[width];
            symmetric_gradient(e, multiplier, w);
            for (int i = 0; i < width; ++i) z[i] = v[i] = overlap_stress[e][i] + w[i];
            if (has_yield)
                project_to_yield(strength[e], z, plane_strain ? z + NSTR : nullptr, &projection[e]);
            for (int i = 0; i < width; ++i) {
                corrected_stress[e][i] = z[i];
                change[i] = z[i] - v[i];
            }
            cell_objective[e] = .5 * (*var.volume)[e] * (frobenius(change, change) - frobenius(w, w));
            for (int i = 0; i < width; ++i) change[i] = z[i] - overlap_stress[e][i];
            element_load(e, change, -1.);
        });
        gather_force(p, patch_residual);
        for (int i : dofs[p]) patch_residual[i] += force_target[i];
        project_constraints(p, patch_residual);
        moved = 0;
        double objective = dot(p, multiplier, force_target);
        for (int e : cells) {
            if (has_yield) moved += projection[e].moved;
            objective += cell_objective[e];
        }
        return objective;
    }

    // Apply G^T W P' G with a regularized yield derivative.
    void apply_operator(int p, const double_vec &u, double_vec &out)
    {
        const int_vec &cells = patches.cells[p];
        const int ncells = cells.size();
        parallel_for(ncells, [&](int c) {
            const int e = cells[c];
            double h[width];
            symmetric_gradient(e, u, h);
            if (has_yield && projection[e].moved) {
                double d[width];
                std::copy(h, h + width, d);
                apply_yield_derivative(projection[e], d, plane_strain ? d + NSTR : nullptr);
                for (int i = 0; i < NSTR; ++i) h[i] = (1 - regularization) * d[i] + regularization * h[i];
            }
            element_load(e, h, 1.);
        });
        gather_force(p, out);
        project_constraints(p, out);
    }

    // Jacobi-preconditioned conjugate gradients on the constrained patch.
    bool solve_cg(int p, const double_vec &rhs, double_vec &x, double tolerance)
    {
        const std::size_t max_iterations = std::max(min_cg_iterations, dofs[p].size());
        for (int i : dofs[p]) {
            cg_residual[i] = rhs[i];
            x[i] = 0.;
            direction[i] = inverse_diagonal[i] * cg_residual[i];
        }
        // Project the Jacobi step too: diagonal scaling need not preserve a
        // tangent plane or orthogonality to the patch's rigid motions.
        project_constraints(p, direction);
        double product = dot(p, cg_residual, direction), error = dot(p, cg_residual, cg_residual);
        for (std::size_t iterations = 0; error > tolerance * tolerance; ++iterations) {
            if (iterations == max_iterations) return false;
            ++cg_iterations;
            apply_operator(p, direction, applied);
            const double curvature = dot(p, direction, applied);
            if (!(curvature > 0.) || !std::isfinite(curvature)) return false;
            const double step = product / curvature;
            error = 0.;
            for (int i : dofs[p]) {
                if (inverse_diagonal[i] == 0.) continue;
                x[i] += step * direction[i];
                cg_residual[i] -= step * applied[i];
                error += cg_residual[i] * cg_residual[i];
            }
            for (int i : dofs[p]) applied[i] = inverse_diagonal[i] * cg_residual[i];
            project_constraints(p, applied);
            const double next = dot(p, cg_residual, applied);
            const double beta = next / product;
            for (int i : dofs[p]) direction[i] = applied[i] + beta * direction[i];
            product = next;
            if (!std::isfinite(error)) return false;
        }
        return std::isfinite(error);
    }

    SolveResult solve_newton(int p, double objective, double tolerance, int &moved, int &steps)
    {
        double norm = std::sqrt(dot(p, residual, residual));
        const double first = norm;
        for (int k = 0; norm > tolerance; ++k, ++steps) {
            if (k == max_newton_steps) return SolveResult::unmet;
            // Inexact Newton: a loose linear solve while the yield limits still change the step.
            const double forcing = moved ? std::min(.1, std::sqrt(norm / first)) * norm : .5 * tolerance;
            if (!solve_cg(p, residual, delta, std::max(forcing, .5 * tolerance))) return SolveResult::cg_failed;
            const double slope = dot(p, residual, delta);
            // A step counts when the dual objective rises enough or, where rounding hides that
            // rise, when the force mismatch falls enough.
            double t = 1.;
            int trial_moved = 0;
            bool accepted = false;
            for (int halvings = 0; !accepted && halvings <= 30; ++halvings) {
                if (halvings) t *= .5;
                for (int i : dofs[p]) trial[i] = multiplier[i] + t * delta[i];
                const double next = evaluate_dual(p, trial, trial_residual, trial_moved);
                if (next >= objective + 1e-4 * t * slope ||
                    std::sqrt(dot(p, trial_residual, trial_residual)) <= (1 - 1e-4 * t) * norm) {
                    objective = next;
                    accepted = true;
                }
            }
            if (!accepted) return SolveResult::unmet;
            regularization = t == 1. ? std::max(regularization / 10, 1e-6) : std::min(regularization * 10, 1.);
            multiplier.swap(trial);
            residual.swap(trial_residual);
            moved = trial_moved;
            norm = std::sqrt(dot(p, residual, residual));
        }
        return SolveResult::matched;
    }

    void run(const Param &param)
    {
        double rigid_mismatch2 = build_patches();
        // Without a force constraint the plastic solve reduces to the initial
        // cellwise yield projection.
        if (free_nodes == 0 && !has_yield) return;
        int rings = 0, steps_max = 0, moved_first = 0, moved_last = 0;
        double start2 = 0., final2 = 0.;
        int unresolved = 0, unresolved_cells = 0, cg_fallbacks = 0;
        double unresolved2 = 0.;
        std::vector<SolveResult> results;
        for (;; ++rings) {
            const int npatches = patches.nodes.size();
            results.resize(npatches);
            start2 = final2 = 0.;
            steps_max = moved_first = moved_last = 0;
            unresolved = unresolved_cells = cg_fallbacks = 0;
            unresolved2 = 0.;
            for (int p = 0; p < npatches; ++p) {
                for (int i : dofs[p]) multiplier[i] = 0.;
                regularization = initial_regularization;
                int moved = 0, steps = 0;
                const double objective = evaluate_dual(p, multiplier, residual, moved);
                const double start = std::sqrt(dot(p, residual, residual));
                const double tolerance = relative_tolerance * std::max(std::sqrt(dot(p, force_target, force_target)), start) + roundoff_tolerance * load_scale[p];
                moved_first += moved;
                results[p] = solve_newton(p, objective, tolerance, moved, steps);
                double finish = std::sqrt(dot(p, residual, residual));
                if (results[p] != SolveResult::matched) {
                    // A rejected trial may have overwritten corrected_stress. Restore the last
                    // accepted multiplier, or use the yield-limited overlap state
                    // if it has a smaller mismatch or the linear solve failed.
                    const bool cg_failed = results[p] == SolveResult::cg_failed;
                    if (cg_failed || finish > start) {
                        for (int i : dofs[p]) multiplier[i] = 0.;
                        finish = start;
                    }
                    evaluate_dual(p, multiplier, residual, moved);
                    cg_fallbacks += cg_failed;
                    ++unresolved;
                    unresolved_cells += patches.cells[p].size();
                    unresolved2 += finish * finish;
                }
                start2 += start * start;
                final2 += finish * finish;
                steps_max = std::max(steps_max, steps);
                moved_last += moved;
            }
            if (rings == max_rings) break;
            bool grew = false;
            // A failed linear solve says nothing about the feasibility of the
            // force target. Do not change the patch support on that account.
            for (int p = 0; p < npatches; ++p)
                if (results[p] == SolveResult::unmet)
                    for (int n : patches.nodes[p])
                        for (int k = 0; k < var.support.size(n); ++k) {
                            auto &cell = active_cells[var.support.patch(n)[k]];
                            grew = grew || !cell;
                            cell = 1;
                        }
            if (!grew) break;
            for (int e = 0; e < var.nelem; ++e) corrected_stress[e] = overlap_stress[e];
            rigid_mismatch2 = build_patches();
        }

        int rebuilt_cells = 0, ring_cells = 0;
        for (const int_vec &cells : patches.cells)
            for (int e : cells) {
                (rebuilt[e] ? rebuilt_cells : ring_cells) += 1;
                for (int i = 0; i < NSTR; ++i) (*var.stress)[e][i] = corrected_stress[e][i];
                if (plane_strain) (*var.stressyy)[e] = corrected_stress[e][NSTR];
            }
        const double rms_nodes = std::max(free_nodes, 1);
        std::cout << "      Stress remap (" << steps_max << " Newton steps, " << cg_iterations << " CG iterations): "
                  << "initial force mismatch RMS " << std::sqrt(start2 / rms_nodes)
                  << ", final RMS " << std::sqrt(final2 / rms_nodes)
                  << ", removed rigid-mode RMS " << std::sqrt(rigid_mismatch2 / rms_nodes) << ", "
                  << moved_first << " cells beyond the yield limits, " << moved_last << " cells held at them\n"
                  << "      Stress remap cells: " << rebuilt_cells << " rebuilt";
        if (rings) std::cout << " and " << ring_cells << " kept within " << rings << " rings of them";
        std::cout << ", in " << patches.nodes.size() << " patches with " << free_nodes << " free nodes\n";
        if (has_platen) {
            update_force(param,var,*var.force,*var.force_residual,*var.tmp_result,nullptr,0.,false);
            double plate_residual = 0;
            for (int n : *var.bnodes[iboundz1])
                plate_residual += (*var.force)[n][NDIMS-1] - (*var.mass)[n]*platen_acceleration;
            std::cout << "      Stress remap platen resultant residual: " << plate_residual << "\n";
        }
        if (cg_fallbacks)
            std::cout << "      Stress remap: CG did not solve " << cg_fallbacks
                      << " patches. Retained the yield-limited overlap stress there.\n";
        if (unresolved)
            std::cout << "      Stress remap: " << unresolved << " patches (" << unresolved_cells
                      << " cells) did not match their force target. Their mismatch RMS "
                      << std::sqrt(unresolved2 / rms_nodes) << "\n";
    }
};

void correct_remapped_stress(const Param &param, Variables &var, const array_t &acceleration,
                             const std::vector<char> &rebuilt, double platen_acceleration)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    mark_carried(var, {FIELD(stress), FIELD(stressyy)});
    if (std::none_of(rebuilt.begin(), rebuilt.end(), [](char cell) { return cell != 0; })) return;
    update_force(param, var, *var.force, *var.force_residual, *var.tmp_result, nullptr, 0., false);
    StressRemapSolver solver(param, var, acceleration, rebuilt, platen_acceleration);
    solver.run(param);
}

// The mesh before a remesh, moved out of var: var's arrays are empty until the meshing fills them.
struct OldMesh {
    array_t coord;
    conn_t connectivity;
    conn_t connectivity_surface;
    segment_t segment;
    segflag_t segflag;

    explicit OldMesh(Variables &var) :
        coord(std::move(*var.coord)),
        connectivity(std::move(*var.connectivity)),
        connectivity_surface(std::move(*var.connectivity_surface)),
        segment(std::move(*var.segment)),
        segflag(std::move(*var.segflag))
    {}
};

} // anonymous namespace

void seed_material_fractions(const Param &param, const Variables &var, double_vec2D &fractions)
{
    fractions.assign(var.nelem, double_vec(param.mat.nmat, 0.));
    for (int e = 0; e < var.nelem; ++e)
        add_marker_fractions((*var.elemmarkers)[e], 1., fractions[e]);
}

void validate_stress_remap_boundaries(const Param &param, const Variables &var)
{
    if (!param.mesh.force_balanced_stress_remap) return;
    for (int face = iboundn0; face <= iboundn3; ++face) {
        const auto &type = param.bc.side[face].type;
        if (!var.bnodes[face]->empty() &&
            !std::all_of(std::begin(type), std::end(type), [](char component) { return component == 'v'; }))
            die(EXIT_CONFIG_VALUE, "Conservative stress remapping requires fully prescribed velocities on angled boundaries.");
    }
}



// center_stress_to_ref for the averaged stress: the reference pressure it added to the stress.
static void center_averaged_stress(const Variables &var, const RemeshScratch &rs)
{
    tensor_t &stress = rs.averages->stress;
    const double_vec &p_ref = *rs.spr_p_ref_old;
    #pragma omp parallel for default(none) shared(var, stress, p_ref)
    for (int e = 0; e < var.nelem; ++e)
        for (int d = 0; d < NDIMS; ++d) stress[e][d] += p_ref[e];
}


static void record_basal_saturation(const Param &param, const Variables &var, RemeshScratch &rs)
{
    if ((param.mesh.remeshing_option == 1 || param.mesh.remeshing_option == 13) &&
        param.control.has_hydraulic_diffusion && param.control.gravity > 0 && var.mat->has_partial_saturation) {
        using Donor = RemeshScratch::BasalDonor;
        rs.basal_donor.assign(var.nnode, Donor::none);
        for (const auto &face : *var.bfacets[iboundz0]) {
            const int e = face.first;
            if (!hydraulic_element(*var.mat, e)) continue;
            const auto conn = (*var.connectivity)[e];
            for (int j = 0; j < NODES_PER_FACET; ++j) {
                const int n = conn[NODE_OF_FACET[face.second][j]];
                auto &donor = rs.basal_donor[n];
                if (element_effective_saturation(*var.mat,e,(*var.ppressure)[n]) < 1)
                    donor = Donor::unsaturated;
                else if (donor == Donor::none)
                    donor = Donor::saturated;
            }
        }
    }
}

static void report_material_remap(const Variables &var)
{
    double total = 0., different = 0.;
    for (int e = 0; e < var.nelem; ++e) {
        const auto &fractions = (*var.material_fractions)[e];
        const auto &markers = (*var.elemmarkers)[e];
        const auto fraction_material = std::max_element(fractions.begin(),fractions.end()) - fractions.begin();
        const auto marker_material = std::max_element(markers.begin(),markers.end()) - markers.begin();
        const double volume = (*var.volume)[e];
        total += volume;
        if (fraction_material != marker_material) different += volume;
    }
    std::cout << "    Material remap: marker and fraction dominant materials differ in "
              << 100.*different/total << "% of the domain volume\n";
}

namespace {

// Donor arrays live until the overlap traversal finishes. Only the target
// integrals and boundary data survive the change of mesh.
struct RemapDonors {
    double_vec surface_area, temperature, heat_capacity, density, radiogenic_power;
    double_vec2D seed_fractions;
    std::pair<array_t,conn_t> bottom_geometry;
    bool saturated_heat = false;
};

struct RemapTargets {
    PrescribedInlet side, bottom;
    std::vector<SimplexValues> swept_bottom;
    std::vector<TemperatureCell> heat;
    int_vec changed_thermal_cells;
    double_vec mass;
    double_vec radiogenic_power, uncovered_fraction;
    std::vector<char> stress_rebuilt;
};

void report_remesh_memory(const Param &param, const char *stage)
{
#ifdef ACC
    if (param.mesh.meshing_verbosity >= 0) {
        size_t free_bytes, total_bytes;
        knn_bvh_mem_info(&free_bytes, &total_bytes);
        std::cout << "      [GPU mem] " << stage << " free="
                  << free_bytes/(1<<20) << " MB / total=" << total_bytes/(1<<20) << " MB\n";
    }
#endif
}

// Keep the column while a wall receives material or prescribes inflow.
// Clearing an idle column preserves wall_shift. Sample a missing column on
// the old mesh when the wall starts receiving material.
SideInflowState prepare_side_inflow(const Param &param, Variables &var)
{
    SideInflowState side_inflow;
    if (param.mesh.remeshing_option == 13) {
        const double t_now = var.time / YEAR2SEC;
        side_inflow = side_inflow_state(param, t_now, var.nnode, *var.coord, *var.bcflag);
        uint late = 0;
        for (int t = 0; t < NSIDEWALL; ++t) {
            // Use prescribed inflow even if the accepted velocity is stationary.
            const bool inflow_bc = side_wall_vbc_is_inflow(param.bc, t, t_now);
            SideProfile &prof = var.side_profile[t];
            if (!side_inflow.in[t] && !inflow_bc && !prof.empty()) {
                prof.clear_column();
                std::cout << "  Erased the side profile at " << SIDEWALL_NAME[t]
                          << " (no longer receiving material).\n";
            }
            if (side_inflow.in[t] && prof.empty()) late |= SIDEWALL_FLAG[t];
        }
        if (late)
            detect_side_profile(param, var, late);
    }
    return side_inflow;
}

void compute_surface_areas(Variables &var, double_vec &area)
{
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,area)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<var.surfinfo.etop; ++i) {
        ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity_surface)[i]);
        area[i] = compute_area_facet(coord);
    }
}

void prepare_interpolation(Variables &var, double_vec &old_surface_area)
{
    old_surface_area.resize(var.surfinfo.etop);
    compute_surface_areas(var, old_surface_area);

    // convert value field to average field
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,old_surface_area)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<var.surfinfo.etop; i++) {
        double inv_volume = 1.0 / old_surface_area[i];
        (*var.surfinfo.edvacc_surf)[i] *= inv_volume;
    }

    // convert volume_old to dv = volume/volume_old - 1 for NN interpolation.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e)
        (*var.volume_old)[e] = (*var.volume)[e] / (*var.volume_old)[e] - 1.0;
}

void prepare_remap_stress(const Param &param, Variables &var, RemeshScratch &rs)
{
    rs.conservative_plstrain_remap = param.mesh.conservative_plstrain_remap;

    const bool remap_stress = param.mesh.force_balanced_stress_remap;
    rs.force_balanced_stress_remap = remap_stress;
    if (remap_stress)
        rs.stress_remap_acceleration = donor_stress_acceleration(param,var,rs.stress_remap_platen_acceleration);

    // Without viscosity the Maxwell time is infinite. The high-De limit
    // keeps the nearest element stress, so there is no need for SPR.
    const bool spr_stress = !remap_stress && (var.mat->rheol_type & MatProps::rh_viscous) != 0;
    if (spr_stress) {
        rs.stress_n = std::make_unique<tensor_t>(var.nnode);
        if (param.mat.is_plane_strain)
            rs.stressyy_n = std::make_unique<double_vec>(var.nnode);
        rs.spr_blend_weight = std::make_unique<double_vec>(var.nelem);
    }
    rs.spr_p_ref_old = std::make_unique<double_vec>(var.nelem);
    // Output's held averages of this step, which only the frame after the remesh writes: carried
    // to the new mesh, or else dropped, as they are of the old mesh. Here, not in the caller, so
    // that rank zero's remesh inside the MPI op does the same.
    AveragedFields *averages = param.sim.has_output_during_remeshing
                               ? var.output->held_averages(var.steps) : nullptr;
    if (!averages) var.output->drop_held_averages();
    rs.averages = averages;
    if (averages && spr_stress)
        rs.avg_stress_n = std::make_unique<tensor_t>(var.nnode);

    {
        SurfaceReference surface_old;
        surface_old.build(param, var);   // old mesh: coord/bnodes still pre-remesh here
        if (spr_stress)
            compute_spr_blend_weight(param, var, rs);   // before centering: visc() reads the trace
        center_stress_to_ref(param, var, surface_old, rs);
        if (averages)
            center_averaged_stress(var, rs);
        if (spr_stress) {
            spr_elem_to_node(param, var, *var.stress,
                             param.mat.is_plane_strain ? var.stressyy : nullptr,
                             rs.stress_n.get(), rs.stressyy_n.get());
            if (averages)
                spr_elem_to_node(param, var, averages->stress, nullptr, rs.avg_stress_n.get(),
                                 nullptr);
        }
    }
}

void capture_donor_fields(const Param &param, Variables &var, RemeshScratch &rs, RemapDonors &donor)
{
    const bool remap_material = param.mesh.conservative_material_remap && param.mat.nmat > 1;
    if (remap_material && !var.material_fractions)
        seed_material_fractions(param, var, donor.seed_fractions);
    donor.saturated_heat = var.mat->use_saturated_heat_capacity;
    record_basal_saturation(param, var, rs);
    if (param.mesh.conservative_radiogenic_remap) {
        donor.radiogenic_power.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e)
            donor.radiogenic_power[e] = radiogenic_mass_density(*var.mat, e) * (*var.radiogenic_source)[e];
    }
    if (param.mesh.conservative_temperature_remap) {
        donor.temperature = *var.temperature;
        if (!std::all_of(donor.temperature.begin(), donor.temperature.end(),
                         [](double t) { return std::isfinite(t); }))
            die(EXIT_RUNTIME_NAN, "Temperature remapping requires finite donor temperature.");
        donor.heat_capacity.resize(var.nelem);
        const auto &cp = param.mat.heat_capacity;
        if (param.mesh.conservative_mass_remap && has_thermal_expansion(param.mat.alpha) &&
            std::adjacent_find(cp.begin(),cp.end(),std::not_equal_to<double>()) != cp.end())
            donor.density.resize(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            donor.heat_capacity[e] = checked_heat_capacity(*var.mat,e);
            if (!donor.density.empty()) donor.density[e] = var.mat->rho(e);
        }
    }
}

void prepare_inlets(const Param &param, Variables &var, const OldMesh &old, const SideInflowState &side_inflow,
                    RemapDonors &donor, RemapTargets &target)
{
    const bool remap_material = param.mesh.conservative_material_remap && param.mat.nmat > 1;
    if (param.mesh.conservative_temperature_remap || remap_material || !donor.radiogenic_power.empty()) {
        target.side = prescribed_side_inlet(param, var, old.coord, side_inflow);
        target.bottom = prescribed_bottom_inlet(param, var, old.coord);
        if (target.bottom.swept && (target.bottom.sensible_heat || target.bottom.radiogenic_power))
            donor.bottom_geometry = basal_sweep(param,var,old.coord,old.connectivity,target.bottom.plane.position);
        if (donor.saturated_heat) {
            for (auto *inlet : {&target.side, &target.bottom}) {
                if (inlet->material < 0) continue;
                const int material = inlet->material;
                const double pore = param.ic.porosity[material];
                if (inlet->radiogenic_power) *inlet->radiogenic_power *= 1. - pore;
                if (inlet->sensible_heat) {
                    const double fluid = param.mat.fluid_rho0 * param.mat.fluid_heat_capacity;
                    *inlet->sensible_heat = (1. - pore) * *inlet->sensible_heat +
                        pore * fluid * (inlet->temperature - sensible_heat_reference);
                }
            }
        }
    }
}

void adapt_geometry(const Param &param, Variables &var, RemeshScratch &rs, const OldMesh &old,
                    int bad_quality, const FieldSizeLimits &field_size)
{
    const int old_nnode = old.coord.size();
    const int old_nelem = old.connectivity.size();
    const int old_nseg  = old.segment.size();
    const char *remesh_engine = "?";

    // filled by the meshing routine (detect_flatten_broken)
    rs.affected_old_node.assign(old_nnode, 0);
#ifdef THREED
    if (param.mesh.meshing_elem_shape == 0) {
        remesh_engine = optimize_mesh(param, var, bad_quality, old.coord, old.connectivity,
                                      old.segment, old.segflag, rs.affected_old_node, field_size);
    } else if (param.mesh.meshing_elem_shape == 1) {
        remesh_engine = "uniform regular";
        new_uniformed_regular_mesh(param, var, old.coord, old.connectivity,
                old.segment, old.segflag);
    } else {
        die_error(EXIT_CONFIG_VALUE, "unknown meshing_elem_shape: ",
                  param.mesh.meshing_elem_shape);
    }
#else  // if 2d
    if (param.mesh.meshing_elem_shape == 0) {
        remesh_engine = optimize_mesh_2d(param, var, bad_quality, old.coord, old.connectivity,
                                         old.segment, old.segflag, rs.affected_old_node, field_size);
    } else if (param.mesh.meshing_elem_shape == 1) {
        remesh_engine = "uniform regular";
        new_uniformed_regular_mesh(param, var, old.coord, old.connectivity,
            old.segment, old.segflag);
    } else if (param.mesh.meshing_elem_shape == 2) {
        remesh_engine = "uniform equilateral";
        new_uniformed_equilateral_mesh(param, var, old.coord, old.connectivity,
            old.segment, old.segflag);
    } else {
        die_error(EXIT_CONFIG_VALUE, "unknown meshing_elem_shape: ",
                  param.mesh.meshing_elem_shape);
    }
#endif

    // Per-engine remesh report, with the free-surface (BOUNDZ1) facet count.
    int old_ntop_facets = 0;
    for (int i=0; i<old_nseg; ++i)
        if (static_cast<uint>(old.segflag[i][0]) & BOUNDZ1) ++old_ntop_facets;
    int new_ntop_facets = 0;
    for (int i=0; i<var.nseg; ++i)
        if (static_cast<uint>((*var.segflag)[i][0]) & BOUNDZ1) ++new_ntop_facets;
    std::cout << "    New mesh (" << remesh_engine << "): nodes " << old_nnode << " -> " << var.nnode
              << ", elements " << old_nelem << " -> " << var.nelem
              << ", top surface facets " << old_ntop_facets << " -> " << new_ntop_facets << "\n";
    // Fail fast on a tangled mesh before interpolating onto it.
    check_mesh_tangle("post-remesh", *var.coord, *var.connectivity, var.nelem,
                      *var.segment, *var.segflag, var.nseg);
}

void rebuild_mesh_topology(const Param &param, Variables &var, RemeshScratch &rs, const SideInflowState &side_inflow)
{
    // Finish device work before freeing temporary arrays so CUDA can reclaim migrated pages.
    #pragma acc wait
    report_remesh_memory(param, "before reallocate_tmp:");
    reallocate_tmp(param, var);

    // Per-NEW-element is_changed mapping, filled by the element NN pass
    // and consumed by spr_node_to_elem and restore_stress_from_ref.
    rs.remesh_is_changed = std::make_unique<int_vec>(var.nelem);

    if (param.mesh.meshing_elem_shape == 0) {
        // renumbering mesh
        renumbering_mesh(param, *var.coord, *var.connectivity, *var.segment, nullptr);
    }

    mark_remesh_fields_stale(var);
    create_boundary_flags(var);
    for (int i=0; i<nbdrytypes; ++i)
        var.bfacets[i]->clear();
    create_boundary_facets(var);

#ifndef THREED
    // before the field/marker remap (see relocate_wall_division_nodes)
    if (param.mesh.remeshing_option == 13)
        relocate_wall_division_nodes(param, var, side_inflow);
#endif
}

void interpolate_mesh_fields(const Param &param, Variables &var, RemeshScratch &rs, const OldMesh &old, double_vec &old_surface_area)
{
    Barycentric_transformation bary(old.coord, old.connectivity, *var.volume);

    // interpolating fields defined on elements
    nearest_neighbor_interpolation(var, bary, old.coord, old.connectivity, rs);

    Barycentric_transformation bary_surface(old.coord, old.connectivity_surface, old_surface_area, true);

    // interpolating fields defined on surface elements
    nearest_neighbor_interpolation(var, bary_surface, old.coord, old.connectivity_surface,
                                   rs, true);

    // interpolating fields defined on nodes
    barycentric_node_interpolation(param, var, bary, old.coord, old.connectivity, old.connectivity_surface, rs);
}

void transfer_markers_and_inflow(const Param &param, Variables &var, RemeshScratch &rs,
                                 const OldMesh &old, const SideInflowState &side_inflow)
{
    create_support(var);
    // remap markers. elemmarkers and markers_in_elem are updated here, too.
    remap_markers(param, var, old.coord, old.connectivity, rs.split_parent);

    // reset stray marker mattypes in the inflow band before they advect inland
    correct_inflow_band_marker_mattype(param, var, side_inflow.in);

    #pragma acc wait
    restore_side_fields(param, var, side_inflow, rs.node_outside, rs.averages);
    var.volume->resize(var.nelem);
    update_volume(var);
    // The host needs the new cell volumes to integrate heat and power over swept cells.
    #pragma acc wait
}

void prepare_cell_targets(const Param &param, Variables &var, const RemapDonors &donor, RemapTargets &target)
{
    if (target.bottom.swept && (target.bottom.sensible_heat || target.bottom.radiogenic_power)) {
        target.swept_bottom.resize(var.nelem);
        visit_cell_overlaps(donor.bottom_geometry.first,donor.bottom_geometry.second,*var.coord,*var.connectivity,false,true,
            [&](int e, const std::vector<CellOverlap> &overlaps, double) {
                const double volume = (*var.volume)[e];
                for (const auto &overlap : overlaps)
                    for (int j=0; j<NODES_PER_ELEM; ++j)
                        target.swept_bottom[e][j] += overlap.intersection.target_moment[j]/volume;
            });
    }
    if (!donor.radiogenic_power.empty()) {
        target.radiogenic_power.resize(var.nelem);
        target.uncovered_fraction.resize(var.nelem);
    }
    if (param.mesh.conservative_temperature_remap) target.heat.resize(var.nelem);
    if (param.mesh.conservative_mass_remap && has_thermal_expansion(param.mat.alpha))
        target.mass.resize(var.nelem);
}

void project_centered_stress(const Param &param, Variables &var, RemeshScratch &rs, int e,
                             const std::vector<CellOverlap> &overlaps, double covered, double uncovered)
{
    // The overlap mean of the old stress, with the injected stress on the part
    // of the cell that no old cell covers. A kept cell keeps the old cell's
    // stress from the nearest-neighbor pass.
    std::array<double, NSTR> integral{};
    for (const auto &row : overlaps) {
        const auto donor = (*rs.old_centered_stress)[row.donor];
        for (int d = 0; d < NSTR; ++d)
            integral[d] += row.intersection.volume * donor[d];
    }
    auto stress = (*var.stress)[e];
    for (int d = 0; d < NSTR; ++d)
        stress[d] = (integral[d] + uncovered * stress[d]) / (covered + uncovered);
    if (param.mat.is_plane_strain)
        (*var.stressyy)[e] = project_cell_average(overlaps, *rs.old_centered_stressyy, covered,
                                                  uncovered, (*var.stressyy)[e]);
}

void project_radiogenic_power(const Param &param, Variables &var, int e, const RemapDonors &donor,
                              RemapTargets &target, const std::vector<CellOverlap> &overlaps,
                              double covered, double uncovered, const InletPlane *side_plane,
                              const InletPlane *bottom_plane)
{
    const double volume = covered + uncovered;
    target.radiogenic_power[e] = project_cell_average(overlaps, donor.radiogenic_power,
                                                         covered, uncovered, 0);
    double unassigned = uncovered;
    if ((uncovered > 0. && side_plane) || target.bottom.radiogenic_power) {
        const auto conn = (*var.connectivity)[e];
        SimplexValues side_moments{}, bottom_moments{};
        auto [side, bottom] = inlet_fractions(var,conn,side_plane,bottom_plane,
            target.side.adiabatic_gradient != 0. ? &side_moments : nullptr,
            target.bottom.adiabatic_gradient != 0. ? &bottom_moments : nullptr);
        if (!target.swept_bottom.empty() && target.bottom.radiogenic_power) {
            bottom_moments = target.swept_bottom[e];
            bottom = std::accumulate(bottom_moments.begin(),bottom_moments.end(),0.);
        }
        if (side > 0. && target.side.radiogenic_power) {
            const double supplied = std::min(uncovered, volume * side);
            target.radiogenic_power[e] += inlet_density_fraction(param,var,conn,target.side,
                side_moments,supplied/volume) * *target.side.radiogenic_power;
            unassigned -= supplied;
        }
        if (bottom > 0.) {
            const double supplied = (*var.volume)[e] * bottom;
            target.radiogenic_power[e] += inlet_density_fraction(param,var,conn,target.bottom,
                bottom_moments,supplied/volume) * *target.bottom.radiogenic_power;
            if (unassigned - supplied < -1e-9 * volume)
                die(EXIT_MESH_QUALITY, "Bottom inflow exceeds the uncovered volume.");
            unassigned = std::max(0., unassigned - supplied);
        }
    }
    target.uncovered_fraction[e] = unassigned / volume;
}

void transfer_cell_integrals(const Param &param, Variables &var, RemeshScratch &rs, ContentRemap &fluid_remap,
                             const OldMesh &old, const RemapDonors &donor, RemapTargets &target)
{
    const bool remap_material = param.mesh.conservative_material_remap && param.mat.nmat > 1;
    std::unique_ptr<double_vec2D> old_fractions;
    if (remap_material) {
        old_fractions.reset(var.material_fractions);
        var.material_fractions = new double_vec2D(var.nelem, double_vec(param.mat.nmat, 0.));
    }
    const auto &donors = old_fractions ? *old_fractions : donor.seed_fractions;
    const double_vec2D bulk = remap_material && var.new_porosity_at_vertex
        ? fluid_remap.bulk_fractions(param,donors) : double_vec2D{};
    const FractionInterfaces interfaces = remap_material
        ? fraction_interfaces(old.coord, old.connectivity, bulk.empty() ? donors : bulk,
                              repeated_cells(old.coord, old.connectivity, *var.coord, *var.connectivity))
        : FractionInterfaces{};
    ContentRemap::CellTransfer transfer_cells;
    if (rs.force_balanced_stress_remap) target.stress_rebuilt.assign(var.nelem, 1);
    if (remap_material || rs.old_plstrain || !donor.radiogenic_power.empty() ||
        param.mesh.conservative_temperature_remap || rs.force_balanced_stress_remap) {
        const auto *bottom_plane = target.bottom.radiogenic_power && target.swept_bottom.empty() ? &target.bottom.plane : nullptr;
        const auto *side_plane = (target.side.radiogenic_power || (bottom_plane && target.side.material >= 0)) ?
            &target.side.plane : nullptr;
        transfer_cells = [&, side_plane, bottom_plane](int e, const std::vector<CellOverlap> &overlaps,
                             double covered, double uncovered, const double_vec &old_porosity,
                             std::vector<ContentRemap::PoreOverlap> &pores) {
            if (rs.force_balanced_stress_remap) {
                target.stress_rebuilt[e] = matching_cell_donor(overlaps, var.coord->view_const((*var.connectivity)[e]),
                                                    old.coord, old.connectivity) < 0;
            }
            if (rs.force_balanced_stress_remap && target.stress_rebuilt[e])
                project_centered_stress(param, var, rs, e, overlaps, covered, uncovered);
            std::optional<double> porosity;
            if (remap_material)
                porosity = transfer_material_fractions(
                    param, var, e, donors, interfaces, overlaps, old_porosity,
                    uncovered, target.side, target.bottom, target.swept_bottom.empty() ? nullptr : &target.swept_bottom[e],
                    bulk, fluid_remap, pores);
            if (rs.old_plstrain)
                (*var.plstrain)[e] = project_cell_average(overlaps, *rs.old_plstrain, covered, uncovered, 0);
            if (!donor.radiogenic_power.empty())
                project_radiogenic_power(param, var, e, donor, target, overlaps, covered, uncovered,
                                         side_plane, bottom_plane);
            if (!target.mass.empty()) {
                const bool common_cp = donor.density.empty();
                const auto &weight = common_cp ? donor.heat_capacity : donor.density;
                double sum = 0.;
                for (const auto &row : overlaps)
                    sum += weight[row.donor] * row.intersection.volume;
                target.mass[e] = common_cp ? sum / param.mat.heat_capacity[0] : sum;
            }
            if (param.mesh.conservative_temperature_remap)
                temperature_overlap(target.heat[e], overlaps, old.coord, old.connectivity,
                                    var.coord->view_const((*var.connectivity)[e]), donor.temperature,
                                    donor.heat_capacity, (*var.volume)[e]);
            return porosity;
        };
    }
    // Temperature and centered stress already copy a matching donor.
    // Other inventories need every intersection, including thin slivers.
    const bool allow_match = !remap_material && !rs.old_plstrain && donor.radiogenic_power.empty() &&
                             target.mass.empty() && transfer_cells;
    fluid_remap.transfer(param, var, old.coord, old.connectivity,
                         param.mesh.conservative_temperature_remap, transfer_cells,
                         allow_match ? &rs.nearest_old_cell : nullptr);
    mark_carried(var, {FIELD(plstrain), FIELD(material_fractions)});
    int_vec().swap(rs.nearest_old_cell);
    // Overlap callbacks can run concurrently. Keep a deterministic cell order.
    for (size_t e = 0; e < target.heat.size(); ++e)
        if (target.heat[e].changed) target.changed_thermal_cells.push_back(e);
    if (remap_material) report_material_remap(var);
}

void transfer_to_new_mesh(const Param &param, Variables &var, RemeshScratch &rs, ContentRemap &fluid_remap,
                          RemapTargets &target, int bad_quality)
{
    const auto side_inflow = prepare_side_inflow(param, var);
    report_remesh_memory(param, "remesh start:");
    RemapDonors donor;
    prepare_interpolation(var, donor.surface_area);
    prepare_remap_stress(param, var, rs);

    // Finish device reads before moving the fields referenced by MatProps.
    #pragma acc wait
    capture_donor_fields(param, var, rs, donor);
    const FieldSizeLimits field_size = compute_field_size_limits(param, var);
    // MatProps refers to the old fields. Do not read it until
    // reallocate_variables() rebuilds it on the new mesh.
    delete var.mat;
    var.mat = nullptr;
    OldMesh old(var);
    prepare_inlets(param, var, old, side_inflow, donor, target);
    adapt_geometry(param, var, rs, old, bad_quality, field_size);
    rebuild_mesh_topology(param, var, rs, side_inflow);
    interpolate_mesh_fields(param, var, rs, old, donor.surface_area);
    transfer_markers_and_inflow(param, var, rs, old, side_inflow);
    prepare_cell_targets(param, var, donor, target);
    transfer_cell_integrals(param, var, rs, fluid_remap, old, donor, target);
    rs.old_plstrain.reset();
    rs.old_centered_stress.reset();
    rs.old_centered_stressyy.reset();
}

void rebuild_mesh_fields(const Param &param, Variables &var)
{
    // Finish interpolation before reallocating fields on the new mesh.
    #pragma acc wait
    report_remesh_memory(param, "before reallocate_variables:");
    reallocate_variables(param, var);

    // updating other arrays
    for (int i=0; i<nbdrytypes; ++i)
        var.bnodes[i]->clear();
    create_boundary_nodes(var);
    validate_stress_remap_boundaries(param, var);

    create_top_elems(var);
    create_boundary_elems(param, var);

    update_surface_info(var, var.surfinfo);
}

void restore_stress_and_reference_pressure(const Param &param, Variables &var, RemeshScratch &rs)
{
    SurfaceReference surface_new;
    surface_new.build(param, var);   // new mesh: create_boundary_nodes already ran
    double_vec *stressyy = param.mat.is_plane_strain ? var.stressyy : nullptr;
    restore_stress_from_ref(param, var, surface_new, rs, var.stress, stressyy);
    if (rs.averages)
        restore_stress_from_ref(param, var, surface_new, rs, &rs.averages->stress, nullptr, true);
    update_ref_pressure_e(param, var, surface_new, *var.ref_pressure_e);
}

void restore_interpolated_volumes(Variables &var)
{
    double_vec surface_area(var.surfinfo.etop);
    compute_surface_areas(var, surface_area);
    // Restore the extensive surface field after interpolation.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,surface_area)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i=0; i<var.surfinfo.etop; i++) {
        (*var.surfinfo.edvacc_surf)[i] *= surface_area[i];
    }
    mark_carried(var, {FIELD(surfinfo.edvacc_surf)});

    // convert dv back to actual old volume using the new mesh volumes.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e=0; e<var.nelem; ++e)
        (*var.volume_old)[e] = (*var.volume)[e] / (1.0 + (*var.volume_old)[e]);
    mark_carried(var, {FIELD(volume_old)});

    #pragma acc wait
}

void restore_bottom_conditions(const Param &param, Variables &var)
{
    PROFILE_RANGE_DETAIL("reset boundary condition");

    if (param.mesh.remeshing_option==1 ||
        param.mesh.remeshing_option==13) {
        /* Reset coord0 of the bottom nodes, unless restore_bottom_nodes() keeps it */
        const bool reset_reference = !param.mesh.is_restoring_bottom_every_step;
        const bool reset_bottom_temperature = legacy_bottom_temperature(param);
        int nbot = static_cast<int>(var.bnodes[iboundz0]->size());
#ifndef ACC
        #pragma omp parallel for default(none) shared(param, var, nbot) firstprivate(reset_reference, reset_bottom_temperature)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(reset_reference, reset_bottom_temperature)
        for (int i=0; i<nbot; ++i) {
            int n = (*var.bnodes[iboundz0])[i];
            if (reset_reference) (*var.coord0)[n][NDIMS-1] = -param.mesh.zlength;
            if (reset_bottom_temperature) (*var.temperature)[n] = var.bottom_temperature;
        }
    }

    // Option 13: re-seat the HORIZONTAL coord0 of the pure-bottom nodes. The bottom is
    // re-discretized every remesh, and the interpolation re-samples the OLD bottom, which never gets
    // the wall shift: a spurious coord0 jump at the inflow bottom corner. Copy the displacement
    // (coord - coord0) of the nearest connected node above the floor. Side-wall bottom nodes are
    // skipped: restore_side_fields re-seats those outside the old mesh, the others keep their remap.
    if (param.mesh.remeshing_option==13) {
        int nbot13 = static_cast<int>(var.bnodes[iboundz0]->size());   // not const: named in shared(), gcc 8 rejects a const there
        auto above_floor = [&var](int p) { return !((*var.bcflag)[p] & BOUNDZ0); };
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, nbot13, above_floor)
#endif
        for (int i=0; i<nbot13; ++i) {
            const int n = (*var.bnodes[iboundz0])[i];
            const uint f = (*var.bcflag)[n];
            if (is_x0(f) || is_x1(f)
#ifdef THREED
                || is_y0(f) || is_y1(f)
#endif
               ) continue;                       // on a side wall: see above
            const int m = nearest_patch_node(var, n, NDIMS-1, above_floor);
            if (m < 0) continue;
            for (int d=0; d<NDIMS-1; ++d)
                (*var.coord0)[n][d] =
                    (*var.coord)[n][d] - ((*var.coord)[m][d] - (*var.coord0)[m][d]);
        }
    }
    #pragma acc wait
}

void restore_remesh_boundaries(const Param &param, Variables &var, const SourcePositions &sources)
{
    validate_hydraulic_boundaries(param, var);
    place_sources(param, var, &sources);
    restore_interpolated_volumes(var);
    restore_bottom_conditions(param, var);
}

void restore_sensible_heat(const Param &param, Variables &var, RemapTargets &target)
{
    mark_carried(var, {FIELD(temperature)});
    const HeatDonors donor{target.heat,target.changed_thermal_cells,target.side,target.bottom,
                           target.swept_bottom,legacy_bottom_temperature(param)};
    HeatTargets heat;
    prepare_heat_targets(param,var,donor,target.mass,heat);
    if (!heat.cells.empty()) balance_remapped_heat(param,var,heat,target.heat,target.mass);
}

void restore_pore_volume_and_temperature(const Param &param, Variables &var, ContentRemap &fluid_remap,
                                         RemapTargets &target)
{
    // Thermal capacity and the next diffusion limit use the remapped pore geometry.
    if (var.pore_strain) fluid_remap.restore_pore_volume(var);
    validate_temperature_bcs(param, var, var.temperature);
    if (param.mesh.conservative_temperature_remap) {
        #pragma acc wait
        restore_sensible_heat(param, var, target);
    }
}

void restore_fluid_and_inertia(const Param &param, Variables &var, RemeshScratch &rs, ContentRemap &fluid_remap)
{
    // A refined mesh needs its smaller dt now, not at the next slow update. compute_mass reads
    // compute_dt's max_global_vel_mag and the thermal mass uses the restored temperature.
    if (var.fixed_stress_buffer) fluid_remap.restore(param, var, *var.ntmp, rs.inlet_pressure);
    // A new mesh may lower the CFL ceiling. The last accepted step
    // still supplies the coupling limit until the next physical update.
    const double limit = compute_dt(param, var);
    var.dt = hydraulic_coupling_control(param,var) ? std::min(var.dt,limit) : limit;
    compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass, *var.nodal_pressure_storage, *var.ymass, *var.tmp_result);

    if (!var.fixed_stress_buffer) {
        // After compute_mass(), whose pressure storage it reads.
        fluid_remap.restore(param, var, *var.ntmp, rs.inlet_pressure);
        // With inertia, the mass of partly saturated pores follows the restored pressure.
        if (!param.control.is_quasi_static && any_partial_saturation(param))
            compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass, *var.nodal_pressure_storage,
                         *var.ymass, *var.tmp_result, /*rebuild_hydraulics=*/false);
    }
}

void restore_remesh_output(const Param &param, Variables &var)
{
    if (writes_after_remesh(param)) {
        update_strain_rate(var, *var.strain_rate);
        if (param.mat.rheol_type & MatProps::rh_viscous) update_viscosity(var, *var.viscosity);
        update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
    }

    #pragma acc wait
}

void restore_radiogenic_source(Variables &var, const RemapTargets &target)
{
    if (!target.radiogenic_power.empty()) {
        // Recover H using the projected porosity and the restored temperatures.
        for (int e = 0; e < var.nelem; ++e) {
            const double density = radiogenic_mass_density(*var.mat, e);
            if (density == 0.) {
                if (target.radiogenic_power[e] != 0.)
                    die(EXIT_RUNTIME_NAN, "Radiogenic remapping assigns power to a cell without solid mass.");
                continue;
            }
            double &source = (*var.radiogenic_source)[e];
            source = target.radiogenic_power[e] / density + target.uncovered_fraction[e] * source;
        }
    }
    mark_carried(var, {FIELD(radiogenic_source)});
}

} // anonymous namespace


void remesh(const Param &param, Variables &var, int bad_quality)
{
    ScopedTimer timer(var.func_time.remesh_time);
#ifdef USEMPI
    // The time of the whole op, the gather to rank zero and the repartitioning
    // included, replaces what the remesh on rank zero's mesh inside it adds.
    if (var.mpi && var.mpi->dispatch(MpiOp::Remesh, var, bad_quality)) {
        timer.exclusive();
        return;
    }
#endif

    PROFILE_RANGE(__FUNCTION__);
    mark_due(field_table::REMESH, param, var);
    correct_pending_markers(param, var);
    // Where the sources sit in the material, to place them again on the new mesh.
    const SourcePositions sources = source_positions(var);

    if (var.fluid_pressure_consumed) {
        #pragma acc wait
        std::fill(var.pending_pressure_drop->begin(),var.pending_pressure_drop->end(),0.0);
        var.fluid_pressure_consumed = false;
    }
    ContentRemap fluid_remap(param,var);

    std::cout << "  Remeshing starts (#" << var.nremesh_prior + var.nremesh + 1
              << ", step " << var.steps << ", t = " << var.time / YEAR2SEC << " yr)...\n";

    RemeshScratch rs;
    RemapTargets target;
    transfer_to_new_mesh(param, var, rs, fluid_remap, target, bad_quality);
    rebuild_mesh_fields(param, var);
    fluid_remap.prepare_inlet(var, rs.inlet_pressure);
    restore_stress_and_reference_pressure(param, var, rs);
    var.last_remesh_time = var.time;
    renew(var.plstrain_remesh, *var.plstrain);

    restore_remesh_boundaries(param, var, sources);
    restore_pore_volume_and_temperature(param, var, fluid_remap, target);
    if (rs.force_balanced_stress_remap) apply_vbcs(param, var, *var.vel);
    restore_fluid_and_inertia(param, var, rs, fluid_remap);

    if (rs.force_balanced_stress_remap)
        correct_remapped_stress(param,var,*rs.stress_remap_acceleration,target.stress_rebuilt,
                               rs.stress_remap_platen_acceleration);
    restore_remesh_output(param, var);
    restore_radiogenic_source(var, target);
    report_remesh_memory(param, "remesh end:  ");
    std::cout << "  Remeshing finished.\n";

    if (param.control.has_PT && param.control.PT_use_running_scale)
        var.PT_skip_scale_update = true;
    // Marker positions and population changed wholesale; rebuild the
    // serpentinization grid (mat.phase_change_option 3 with
    // mat.has_serpentinization) from the new mesh.
    build_serpentinization_grid(param, var);

    var.nremesh += 1;
    check_remesh(param, var);
}
